#!/usr/bin/env python3
"""Calculate chromosome completeness from CHM13 or GRCh38 primary pangenome GFA/ODGI.

Extract embedded sample-haplotype graph paths with odgi, align them to the matching
reference FASTA with minimap2 (-c), merge genuinely aligned reference intervals
(M/= /X; not D/N) per sample/haplotype/chromosome, and report percent coverage.

Dependencies: Python standard library, odgi, minimap2, samtools.
WARNING: This quantifies graph-embedded paths, not assembly sequence absent from
its graph. Use the same filters and denominator for cross-reference comparisons.

Example:
  python 07_chromosome_completeness.py \
    --reference-name CHM13 \
    --graph /path/to/chm13.primary.og \
    --reference /path/to/chm13v2.0.fa \
    --output /path/to/chm13_chromosome_completeness.tsv \
    --threads 40 --min-mapq 5 --denominator full

For a GRCh38 run, set --reference-name GRCh38 and supply the matching
GRCh38 graph and FASTA. --workdir is optional and --output accepts a path.

IMPORTANT: For Cactus GFAv1.1 containing W records, check whether the installed odgi
version can extract W paths directly. If it cannot, first convert W to P using
vg convert -W, then build a .og file using odgi build. Inspect paths with:
  odgi paths -i graph.og -L | head
"""
from __future__ import annotations
import argparse
import csv
import glob
import gzip
import re
import shutil
import subprocess
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
SAMPLE_RE = re.compile(r"RWGS[-_]F\d+[-_]\d+", re.IGNORECASE)
HAP_AFTER_RE = re.compile(r"^[#|._:/-](?:hap|h)?([12])(?=$|[#|._:/-])", re.IGNORECASE)
QNAME_RE = re.compile(r"^(RWGS-F\d+-\d+)__H([12])__P(\d+)$")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def log(message):
    print(message, file=sys.stderr, flush=True)


def canonical_chrom(name):
    """Map UCSC, GRCh38 RefSeq, CHM13 RefSeq, and GRCh38 GenBank names to chr*."""
    s = name.strip()
    m = re.fullmatch(r"(?:chr)?(\d+|X|Y)", s, re.IGNORECASE)
    if m:
        x = m.group(1).upper()
        if x in ("X", "Y"):
            return "chr" + x
        i = int(x)
        return f"chr{i}" if 1 <= i <= 22 else None
    m = re.fullmatch(r"NC_0*(\d+)\.\d+", s, re.IGNORECASE)
    if m:
        accession = int(m.group(1))
        # GRCh38 chromosome accessions NC_000001.11 to NC_000024.10
        if 1 <= accession <= 24:
            idx = accession
        # CHM13v2.0 (with HG002 Y) NC_060925.1 to NC_060948.1
        elif 60925 <= accession <= 60948:
            idx = accession - 60924
        else:
            return None
        return f"chr{idx}" if idx <= 22 else "chrX" if idx == 23 else "chrY"
    m = re.fullmatch(r"CM(\d+)\.\d+", s, re.IGNORECASE)
    if m:
        i = int(m.group(1)) - 662
        return f"chr{i}" if 1 <= i <= 22 else "chrX" if i == 23 else "chrY" if i == 24 else None
    return None


def require_tool(name):
    if shutil.which(name) is None:
        raise SystemExit(f"Missing executable: {name}. Install the required executable and add it to PATH.")


def read_primary_fai(fasta, reference_name):
    fai = Path(str(fasta) + ".fai")
    if not fai.is_file():
        require_tool("samtools")
        log(f"Indexing {reference_name} FASTA with samtools faidx: {fasta}")
        subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    result = {}
    with fai.open() as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            key = canonical_chrom(fields[0])
            if key:
                if key in result:
                    raise ValueError(f"Multiple {reference_name} reference sequences for {key}: {result[key][0]}, {fields[0]}")
                result[key] = (fields[0], int(fields[1]))
    missing = sorted(set(CHROMS) - set(result))
    if missing:
        raise ValueError(f"{reference_name} FASTA is missing primary chromosomes: {missing}")
    return result


def make_primary_reference(fasta, primary, out, reference_name):
    """Extract 24 primary reference chromosomes only, excluding alt/random contigs."""
    if out.exists() and out.stat().st_size > 0:
        return out
    require_tool("samtools")
    names = [primary[c][0] for c in CHROMS]
    log(f"Creating {reference_name} primary-only reference FASTA: {out}")
    with out.open("wb") as dest:
        subprocess.run(["samtools", "faidx", str(fasta), *names], stdout=dest, check=True)
    subprocess.run(["samtools", "faidx", str(out)], check=True)
    return out


def expand_graphs(items):
    found = []
    for entry in items:
        matches = sorted(glob.glob(entry)) if glob.has_magic(entry) else [entry]
        for match in matches:
            p = Path(match).expanduser().resolve()
            if not p.is_file():
                raise FileNotFoundError(f"Graph does not exist: {p}")
            if p not in found:
                found.append(p)
    if not found:
        raise ValueError("No graphs matched --graph arguments")
    return found


def parse_path_name(header):
    """Recognize odgi W/P sample names such as RWGS-F52-90#1#ctg1:0-1000."""
    token = header.split()[0]
    m = SAMPLE_RE.search(token)
    if not m:
        return None
    sample = m.group().upper().replace("_", "-")
    h = HAP_AFTER_RE.match(token[m.end():])
    if not h:
        return None
    return sample, int(h.group(1))


def stream_query_paths(graphs, mm_stdin, map_file, odgi_threads):
    """Filter odgi FASTA by sample/haplotype while never writing giant FASTA files."""
    path_count = Counter()
    accepted = 0
    unparsed_examples = []
    with map_file.open("w", newline="") as mf:
        writer = csv.writer(mf, delimiter="\t")
        writer.writerow(["query_id", "sample_id", "haplotype", "original_path", "graph_file"])
        for graph in graphs:
            log(f"Extracting sample walks from: {graph.name}")
            with (map_file.parent / (graph.name.replace("/", "_") + ".odgi.log")).open("wb") as err:
                proc = subprocess.Popen(
                    ["odgi", "paths", "-i", str(graph), "-f", "-t", str(odgi_threads)],
                    stdout=subprocess.PIPE, stderr=err,
                )
                if proc.stdout is None:
                    raise RuntimeError("odgi stdout missing")
                keep = False
                seq_seen = False
                for line in proc.stdout:
                    if line.startswith(b">"):
                        header = line[1:].decode("utf-8", "replace").strip()
                        parsed = parse_path_name(header)
                        if parsed is None:
                            keep = False
                            if len(unparsed_examples) < 8:
                                unparsed_examples.append(header[:150])
                            continue
                        sample, hap = parsed
                        accepted += 1
                        qid = f"{sample}__H{hap}__P{accepted:09d}"
                        writer.writerow([qid, sample, f"hap{hap}", header, str(graph)])
                        path_count[(sample, hap)] += 1
                        keep = True
                        seq_seen = False
                        mm_stdin.write(f">{qid}\n".encode())
                    elif keep:
                        # odgi outputs complete path sequence; copy raw nucleotides.
                        # Stream sequence without retaining it in memory or on disk.
                        if line.strip():
                            seq_seen = True
                            mm_stdin.write(line)
                proc.stdout.close()
                rc = proc.wait()
                if rc != 0:
                    raise RuntimeError(
                        f"odgi paths failed for {graph} (exit {rc}); inspect *.odgi.log. "
                        "Some older odgi builds require W-to-P conversion using vg convert -W."
                    )
    if not accepted:
        raise RuntimeError(
            "No patient haplotype paths recognized. Check `odgi paths -i GRAPH -L | head` "
            f"and update parse_path_name() to match the input path headers. Examples: {unparsed_examples}"
        )
    log(f"Streamed {accepted:,} GFA paths covering {len(path_count)} sample/haplotype pairs")
    return path_count


def run_alignment(graphs, target, workdir, threads, odgi_threads, preset, index_size, path_map, paf_out):
    require_tool("odgi")
    require_tool("minimap2")
    cmd = ["minimap2", "-x", preset, "-c", "--secondary=no", "-I", index_size,
           "-t", str(threads), str(target), "-"]
    log("Mapping graph-embedded haplotype paths with: " + " ".join(cmd))
    with paf_out.open("wb") as paf, (workdir / "minimap2.log").open("wb") as err:
        mm = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=paf, stderr=err)
        assert mm.stdin is not None
        try:
            paths_count = stream_query_paths(graphs, mm.stdin, path_map, odgi_threads)
            mm.stdin.close()
            if mm.wait() != 0:
                raise RuntimeError("minimap2 failed; see minimap2.log")
        except BaseException:
            try:
                mm.stdin.close()
            except Exception:
                pass
            mm.kill()
            mm.wait()
            raise
    return paths_count


def read_path_map(path):
    if not path.is_file():
        raise FileNotFoundError(f"Missing path map: {path}")
    d = {}
    counts = Counter()
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            qid = row["query_id"]
            sample = row["sample_id"]
            hap = int(str(row["haplotype"]).replace("hap", ""))
            d[qid] = (sample, hap)
            counts[(sample, hap)] += 1
    return d, counts


def cigar_aligned_ref(cigar, ref_start, target_len):
    """CIGAR reference positions genuinely aligned through M/= /X, not D/N."""
    refpos = ref_start
    covered = []
    position = 0
    for m in CIGAR_RE.finditer(cigar):
        if m.start() != position:
            raise ValueError(f"Malformed CIGAR near {cigar[position:m.start()]!r}")
        n = int(m.group(1))
        op = m.group(2)
        position = m.end()
        if op in ("M", "=", "X"):
            if n:
                covered.append((max(0, refpos), min(target_len, refpos + n)))
            refpos += n
        elif op in ("D", "N"):
            refpos += n
        # I,S,H,P consume no reference coordinate.
    if position != len(cigar):
        raise ValueError(f"Invalid remainder in CIGAR: {cigar[position:position+30]}")
    return [(a,b) for a,b in covered if b > a]


def read_paf(paf_path, path_map, primary, min_mapq, min_aln):
    intervals = defaultdict(list)
    aligned_queries = defaultdict(set)
    stats = Counter()
    lengths = {k: v[1] for k,v in primary.items()}
    openfn = gzip.open if paf_path.suffix == ".gz" else open
    with openfn(paf_path, "rt") as f:
        for line_no, line in enumerate(f, 1):
            if not line.strip():
                continue
            stats["all_paf_records"] += 1
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                raise ValueError(f"Malformed PAF at {paf_path}:{line_no}")
            qname = cols[0]
            identity = path_map.get(qname)
            if identity is None:
                stats["unknown_queries"] += 1
                continue
            chrom = canonical_chrom(cols[5])
            if chrom not in lengths:
                stats["nonprimary_targets"] += 1
                continue
            if int(cols[11]) < min_mapq:
                stats["low_mapq"] += 1
                continue
            if int(cols[10]) < min_aln:
                stats["short_alignments"] += 1
                continue
            cg = next((x[5:] for x in cols[12:] if x.startswith("cg:Z:")), None)
            if cg is None:
                raise ValueError(f"PAF is missing cg:Z: tag at line {line_no}; use minimap2 -c")
            sam, hap = identity
            target_start = int(cols[7])
            covered = cigar_aligned_ref(cg, target_start, lengths[chrom])
            intervals[(sam,hap,chrom)].extend(covered)
            aligned_queries[(sam,hap,chrom)].add(qname)
            stats["accepted_alignments"] += 1
    return intervals, aligned_queries, stats


def merged(intervals):
    if not intervals:
        return []
    arr = sorted(intervals)
    out = []
    s,e = arr[0]
    for a,b in arr[1:]:
        if a <= e:
            e = max(e,b)
        else:
            out.append((s,e))
            s,e = a,b
    out.append((s,e))
    return out


def bases(intervals):
    return sum(b-a for a,b in intervals)


def subtract_intervals(a, b):
    """Subtract sorted, merged b from sorted, merged a."""
    if not b:
        return a
    result = []
    j = 0
    for s,e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        k = j
        p = s
        while k < len(b) and b[k][0] < e:
            x,y = b[k]
            if x > p:
                result.append((p, min(e,x)))
            p = max(p,y)
            if p >= e:
                break
            k += 1
        if p < e:
            result.append((p,e))
    return result


def detect_reference_Ns(fasta, primary):
    """Find reference N runs for optional non-N normalization."""
    require_tool("samtools")
    result = {}
    for chrom in CHROMS:
        refname, length = primary[chrom]
        proc = subprocess.Popen(["samtools","faidx",str(fasta),refname], stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        n_runs = []
        pos = 0
        current = None
        for line in proc.stdout:
            if line.startswith(">"):
                continue
            for x in line.strip():
                if x in "Nn":
                    if current is None:
                        current = pos
                elif current is not None:
                    n_runs.append((current, pos))
                    current = None
                pos += 1
        if current is not None:
            n_runs.append((current,pos))
        err = proc.stderr.read() if proc.stderr else ""
        if proc.wait() != 0:
            raise RuntimeError(f"samtools faidx failed for {chrom}: {err}")
        if pos != length:
            raise ValueError(f"FASTA length mismatch for {chrom}: {pos} != {length}")
        result[chrom] = n_runs
    return result


def read_cohort_zip(path):
    if not path:
        return set()
    with zipfile.ZipFile(path) as z:
        names = [n for n in z.namelist() if n.endswith("graph_primary_sample_haplotype_presence.tsv")]
        if len(names) != 1:
            raise ValueError("Cannot find unique graph_primary_sample_haplotype_presence.tsv in cohort ZIP")
        with z.open(names[0]) as f:
            r = csv.DictReader((x.decode() for x in f), delimiter="\t")
            return {row["sample"] for row in r}


def read_sample_file(path):
    if path is None:
        return set()
    with path.open() as f:
        return {line.strip().split("\t")[0] for line in f if line.strip() and not line.startswith("#") and line.strip() != "sample_id"}


def read_na_rows(path):
    result = set()
    if path is None:
        return result
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sam = row["sample_id"]
            chrom = canonical_chrom(row["chromosome"])
            if chrom is None:
                raise ValueError(f"Bad chromosome in --na-rows: {row['chromosome']}")
            h = row.get("haplotype", "").strip().lower()
            if not h or h in ("both", "all"):
                for n in (1,2):
                    result.add((sam,n,chrom))
            else:
                n = int(h.replace("hap", "").replace("h", ""))
                if n not in (1,2):
                    raise ValueError(f"Bad haplotype in --na-rows: {h}")
                result.add((sam,n,chrom))
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--graph", nargs="+", help="One GFA/ODGI file or multiple per-chromosome files; supports quoted globs")
    ap.add_argument("--reference", required=True, type=Path, help="Matching reference FASTA, primary or full; .fai is created if missing")
    ap.add_argument("--reference-name", choices=["GRCh38", "CHM13"], required=True,
                    help="Reference identity: controls output labels and intermediate paths")
    ap.add_argument("--cohort-zip", type=Path, help="Optional cohort ZIP to reserve expected samples")
    ap.add_argument("--samples-file", type=Path, help="Optional one-column sample_id file to reserve samples")
    ap.add_argument("--na-rows", type=Path, help="Optional TSV: sample_id chromosome haplotype, mark nonapplicable/missing")
    ap.add_argument("--output", type=Path, default=None, help="Output TSV path; default: <reference>_chromosome_completeness.tsv")
    ap.add_argument("--workdir", type=Path, default=None, help="Working directory; default: ./<reference>_gfa_completeness_work")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--odgi-threads", type=int, default=8)
    ap.add_argument("--preset", default="asm20", help="minimap2 preset; asm20 usually suitable for assemblies")
    ap.add_argument("--index-size", default="4G", help="minimap2 -I to avoid splitting primary genome index")
    ap.add_argument("--min-mapq", type=int, default=5)
    ap.add_argument("--min-aln-bp", type=int, default=1000)
    ap.add_argument("--denominator", choices=["full","nonN"], default="full")
    ap.add_argument("--existing-paf", type=Path, help="Skip extraction/alignment, re-read existing PAF")
    ap.add_argument("--path-map", type=Path, help="Required with --existing-paf: extracted_paths.tsv")
    args = ap.parse_args()

    if args.output is None:
        args.output = Path(args.reference_name.lower() + "_chromosome_completeness.tsv")
    if args.workdir is None:
        args.workdir = Path(args.reference_name.lower() + "_gfa_completeness_work")
    args.reference = args.reference.expanduser().resolve()
    if not args.reference.is_file():
        raise SystemExit(f"{args.reference_name} reference FASTA not found: {args.reference}")
    args.workdir = args.workdir.expanduser().resolve()
    args.workdir.mkdir(parents=True,exist_ok=True)
    args.output = args.output.expanduser().resolve()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    primary = read_primary_fai(args.reference, args.reference_name)
    require_tool("samtools") if args.denominator == "nonN" else None

    if args.existing_paf:
        paf_path = args.existing_paf.expanduser().resolve()
        map_path = args.path_map.expanduser().resolve() if args.path_map else args.workdir / "extracted_paths.tsv"
    else:
        if not args.graph:
            ap.error("--graph is required unless --existing-paf is provided")
        graphs = expand_graphs(args.graph)
        primary_fasta = make_primary_reference(args.reference, primary,
                                               args.workdir / f"{args.reference_name}.primary.fa", args.reference_name)
        map_path = args.workdir / "extracted_paths.tsv"
        paf_path = args.workdir / f"all_paths.{args.reference_name.lower()}.paf"
        run_alignment(graphs, primary_fasta, args.workdir, args.threads, args.odgi_threads,
                      args.preset, args.index_size, map_path, paf_path)

    path_map, observed_paths = read_path_map(map_path)
    if not path_map:
        raise RuntimeError("No graph paths were extracted; check GFA W/P paths and sample naming")
    expected = read_cohort_zip(args.cohort_zip) | read_sample_file(args.samples_file)
    if not expected:
        expected = {x[0] for x in observed_paths}
    extras = {x[0] for x in observed_paths} - expected
    if extras:
        log(f"Adding {len(extras)} observed samples not listed in manifest: {sorted(extras)}")
    expected |= extras
    sample_order = sorted(expected, key=lambda s: int(re.search(r"-F(\d+)",s).group(1)) if re.search(r"-F(\d+)",s) else 99999)

    raw, queries, paf_stats = read_paf(paf_path, path_map, primary, args.min_mapq, args.min_aln_bp)
    log("PAF filtering statistics: " + ", ".join(f"{k}={v:,}" for k,v in sorted(paf_stats.items())))
    if not paf_stats.get("accepted_alignments", 0):
        raise RuntimeError("No passing reference alignments; inspect chromosome names, PAF, MAPQ and the graph/FASTA pairing")
    n_masks = detect_reference_Ns(args.reference,primary) if args.denominator == "nonN" else {c:[] for c in CHROMS}
    excluded = {c:bases(n_masks[c]) for c in CHROMS}
    do_not_assess = read_na_rows(args.na_rows)
    fields = ["sample_id","haplotype","chromosome","reference","reference_chr_len","denominator_bp",
              "excluded_reference_bp","covered_bp","n_merged_intervals","n_contigs","n_graph_paths",
              "completeness_pct","status","method","source_file"]
    n_nonmissing = 0
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for sam in sample_order:
            for hap in (1,2):
                present = observed_paths.get((sam,hap),0)
                for chrom in CHROMS:
                    k=(sam,hap,chrom)
                    reflen=primary[chrom][1]
                    den=reflen-excluded[chrom]
                    if den <= 0:
                        raise ValueError(f"Nonpositive reference denominator for {chrom}")
                    if k in do_not_assess:
                        status="not_applicable"
                    elif not present:
                        status="not_in_gfa"
                    else:
                        status="measured"
                    if status == "measured":
                        covered_segments=merged(raw.get(k,[]))
                        if n_masks[chrom]:
                            covered_segments=subtract_intervals(covered_segments,n_masks[chrom])
                        n_cov=bases(covered_segments)
                        if n_cov > den:
                            raise ValueError(f"Covered bp > denominator for {k}")
                        pct=100*n_cov/den
                        n_intervals=len(covered_segments)
                        n_contigs=len(queries.get(k,set()))
                        n_nonmissing += 1
                    else:
                        n_cov=n_intervals=n_contigs=None
                        pct=None
                    writer.writerow({
                        "sample_id":sam,"haplotype":f"hap{hap}","chromosome":chrom,
                        "reference":args.reference_name,"reference_chr_len":reflen,"denominator_bp":den,
                        "excluded_reference_bp":excluded[chrom],"covered_bp":n_cov,
                        "n_merged_intervals":n_intervals,"n_contigs":n_contigs,"n_graph_paths":present,
                        "completeness_pct":f"{pct:.8f}" if pct is not None else "",
                        "status":status,"method":"GFA_W_paths_to_minimap2_PAF_CIGAR_ref_union",
                        "source_file":str(paf_path),
                    })
    log(f"Wrote {args.output} ({len(sample_order)} samples x 2 haplotypes x 24 chromosomes; {n_nonmissing} numeric rows)")
    log("CAUTION: completeness of graph-embedded W/P path sequences, not necessarily original assembly FASTAs.")


if __name__ == "__main__":
    main()
