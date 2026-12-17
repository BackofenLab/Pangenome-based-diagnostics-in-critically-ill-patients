#!/usr/bin/env python3
"""Assembly and graph-walk retention; reference-coordinate annotation coverage.

Gene overlap derives from minimap2 assembly-to-reference alignments; it is not a
measurement of which nodes each sample traverses in its pangenome GBZ/GFA.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

CHROMS = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}


def opn(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path, 'rt')


def write_tsv(path, records, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)


def parse_manifest(path):
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        if not {'sample', 'hap', 'fasta'}.issubset(reader.fieldnames or []):
            raise ValueError('Manifest needs sample, hap, fasta columns')
        records = list(reader)
    if len({(r['sample'], r['hap']) for r in records}) != len(records):
        raise ValueError('Duplicate sample/hap rows in manifest')
    for r in records:
        if not Path(r['fasta']).is_file():
            raise FileNotFoundError(r['fasta'])
    return records


def fasta_lengths(path):
    fai = Path(str(path) + '.fai')
    if fai.exists():
        out = {}
        with open(fai) as f:
            for line in f:
                fields = line.rstrip('\n').split('\t')
                if fields[0] in out:
                    raise ValueError(f'Duplicate FASTA seqid in .fai: {fields[0]}')
                out[fields[0]] = int(fields[1])
        return out
    out = {}
    key = None
    n = 0
    with opn(path) as f:
        for line in f:
            if line.startswith('>'):
                if key is not None:
                    if key in out:
                        raise ValueError(f'Duplicate FASTA seqid: {key} in {path}')
                    out[key] = n
                key = line[1:].strip().split()[0]
                n = 0
            elif key is not None:
                n += len(line.strip())
        if key is not None:
            if key in out:
                raise ValueError(f'Duplicate FASTA seqid: {key} in {path}')
            out[key] = n
    return out


def merge_intervals(regions):
    if not regions:
        return []
    ordered = sorted(regions)
    merged = []
    a, b = ordered[0]
    for x, y in ordered[1:]:
        if x <= b:
            b = max(b, y)
        else:
            merged.append((a, b))
            a, b = x, y
    merged.append((a, b))
    return merged


def retention(args):
    manifest = parse_manifest(args.manifest)
    pairs = {(r['sample'], str(r['hap'])) for r in manifest}
    path_by_pair = {}
    for ref, file in [('CHM13', args.chm13_w), ('GRCh38', args.grch38_w)]:
        walks_by_pair = defaultdict(lambda: defaultdict(list))
        with open(file) as f:
            for line_num, line in enumerate(f, 1):
                a = line.rstrip('\n').split('\t')
                if len(a) < 5:
                    raise ValueError(f'{file}:{line_num}: expected 5 columns')
                sam, hap, contig, beg, end = a[:5]
                if (sam, hap) not in pairs:
                    continue
                beg, end = int(beg), int(end)
                if beg < 0 or end < beg:
                    raise ValueError(f'{file}:{line_num}: invalid W interval')
                walks_by_pair[(sam, hap)][contig].append((beg, end))
        path_by_pair[ref] = walks_by_pair
    p = Path(args.output)
    outrows, issues = [], []
    for rec in manifest:
        sample, hap = rec['sample'], str(rec['hap'])
        lengths = fasta_lengths(rec['fasta'])
        total = sum(lengths.values())
        for ref in ['CHM13', 'GRCh38']:
            walks = path_by_pair[ref].get((sample, hap), {})
            common = lengths.keys() & walks.keys()
            unknown = walks.keys() - lengths.keys()
            bp, full, invalid = 0, 0, 0
            for seq in common:
                ranges = walks[seq]
                if any(e > lengths[seq] for b, e in ranges):
                    invalid += 1
                    issues.append((ref, sample, hap, seq, 'W end exceeds input FASTA contig length'))
                    continue
                cov = sum(b - a for a, b in merge_intervals(ranges))
                bp += cov
                full += int(cov == lengths[seq])
            for seq in sorted(unknown):
                issues.append((ref, sample, hap, seq, 'W seqid missing from FASTA'))
            outrows.append(dict(graph=ref, sample=sample, hap=hap,
                                assembly_contigs=len(lengths), assembly_bp=total,
                                retained_contigs=len(common), fully_retained_contigs=full,
                                retained_contig_fraction=round(len(common)/len(lengths), 6) if lengths else 0,
                                retained_W_interval_bp=bp,
                                retained_W_interval_bp_fraction=round(bp/total, 6) if total else 0,
                                unmatched_W_seqids=len(unknown), invalid_W_intervals=invalid,
                                W_records=sum(map(len, walks.values()))))
    write_tsv(p, outrows, list(outrows[0]) if outrows else ['graph', 'sample', 'hap'])
    with open(p.with_name(p.stem + '.issues.tsv'), 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['graph', 'sample', 'hap', 'seqid', 'issue'])
        writer.writerows(issues)
    print(f'[retention] {len(outrows)} rows, {len(issues)} issues: {p}', flush=True)


def attrs_gtf(s):
    return dict(re.findall(r'([\w.\-]+)\s+"([^"]*)"', s))


def attrs_gff3(s):
    result = {}
    for part in s.strip().split(';'):
        if '=' in part:
            k, v = part.split('=', 1)
            result[k] = unquote(v)
    return result


def safe_txt(s):
    return str(s or 'NA').replace('\t', ' ').replace('\r', ' ').replace('\n', ' ')


def unversion(s):
    return re.sub(r'\.\d+$', '', s)


def parse_annotation(path, only_coding=False, strip_version=False):
    """Parse reference-specific GFF3 or GTF and preserve source biotype labels.

    Memory use scales with total exon/CDS intervals. Primary chromosomes only.
    """
    genes = {}
    transcripts = {}
    features = []
    skipped_outside_primary = Counter()
    fmt = None
    with opn(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('#'):
                continue
            a = line.rstrip('\n').split('\t')
            if len(a) < 9:
                continue
            chrom, source, kind, start_str, end_str, score, strand, phase, attrs = a[:9]
            if chrom not in CHROMS:
                skipped_outside_primary[kind] += 1
                continue
            # GTF has gene_id "..."; GFF3 uses ID=...; do not confuse by quotes in text.
            if fmt is None:
                fmt = 'gtf' if re.search(r'\bgene_id\s+"', attrs) else 'gff3'
            meta = attrs_gtf(attrs) if fmt == 'gtf' else attrs_gff3(attrs)
            try:
                start, end = int(start_str) - 1, int(end_str)
            except ValueError:
                continue
            if start < 0 or end <= start:
                continue
            gene_id = meta.get('gene_id') if fmt == 'gtf' else (meta.get('ID') if kind == 'gene' else None)
            if gene_id and strip_version:
                gene_id = unversion(gene_id)
            if kind == 'gene':
                if not gene_id:
                    continue
                gt = meta.get('gene_biotype') or meta.get('gene_type') or meta.get('biotype') or 'NA'
                if only_coding and gt != 'protein_coding':
                    continue
                name = meta.get('gene_name') or meta.get('gene') or meta.get('Name') or gene_id
                geneid_ref = re.search(r'(?:^|,)GeneID:(\d+)', meta.get('db_xref', ''))
                new = dict(chrom=chrom, start=start, end=end, strand=strand,
                           id=gene_id, name=safe_txt(name), biotype=safe_txt(gt),
                           ncbi_geneid=geneid_ref.group(1) if geneid_ref else 'NA',
                           annotation_source=safe_txt(source))
                if gene_id in genes and genes[gene_id] != new:
                    raise ValueError(f'Duplicate gene ID with different coordinates: {gene_id}')
                genes[gene_id] = new
            elif kind.lower() in {'transcript', 'mrna', 'ncrna', 'lnc_rna', 'trna', 'rrna',
                                  'snrna', 'snorna', 'mirna', 'scrna', 'srp_rna', 'rnase_p_rna',
                                  'rnase_mrp_rna', 'telomerase_rna', 'guide_rna', 'pirna',
                                  'vault_rna', 'pseudogenic_transcript'}:
                tid = meta.get('transcript_id') if fmt == 'gtf' else meta.get('ID')
                parent = meta.get('gene_id') if fmt == 'gtf' else meta.get('Parent', '').split(',')[0]
                if not tid or not parent:
                    continue
                if strip_version:
                    tid = unversion(tid)
                    parent = unversion(parent)
                tb = meta.get('transcript_biotype') or meta.get('transcript_type') or meta.get('biotype')
                tb_source = ('transcript_biotype' if 'transcript_biotype' in meta else
                             'transcript_type' if 'transcript_type' in meta else
                             'biotype' if 'biotype' in meta else 'not_provided')
                transcripts[tid] = dict(id=tid, gene_id=parent, chrom=chrom, start=start,
                                        end=end, strand=strand, biotype=safe_txt(tb),
                                        biotype_source=tb_source)
            elif kind in {'exon', 'CDS'}:
                # Keep raw parents; resolve after parsing all transcripts.
                if fmt == 'gtf':
                    gid, tid = meta.get('gene_id'), meta.get('transcript_id')
                    if gid and strip_version:
                        gid = unversion(gid)
                    if tid and strip_version:
                        tid = unversion(tid)
                    if gid:
                        features.append((kind, gid, chrom, start, end, (tid,) if tid else ()))
                else:
                    parent_ids = tuple(unversion(x) if strip_version else x
                                       for x in meta.get('Parent', '').split(',') if x)
                    if parent_ids:
                        features.append((kind, None, chrom, start, end, parent_ids))
    if not genes:
        raise ValueError(f'No primary-chromosome genes found in {path}')
    tx_by_gene = defaultdict(list)
    for tx in transcripts.values():
        if tx['gene_id'] in genes:
            tx_by_gene[tx['gene_id']].append(tx)
    exons, cdss = defaultdict(list), defaultdict(list)
    unmapped_features = 0
    for kind, gid, chrom, start, end, parents in features:
        gids = {gid} if gid else {transcripts[p]['gene_id'] if p in transcripts else p for p in parents}
        gids = {g for g in gids if g in genes and genes[g]['chrom'] == chrom}
        if not gids:
            unmapped_features += 1
            continue
        for geneid in gids:
            (exons if kind == 'exon' else cdss)[geneid].append((start, end))
    for g in genes.values():
        txs = tx_by_gene[g['id']]
        g['transcript_biotypes'] = '|'.join(sorted({t['biotype'] for t in txs})) if txs else 'NA'
        g['n_transcripts'] = len(txs)
    stats = dict(annotation_format=fmt, gene_count=len(genes),
                 transcript_count=sum(len(v) for v in tx_by_gene.values()),
                 exon_source_records=sum(1 for f in features if f[0] == 'exon'),
                 cds_source_records=sum(1 for f in features if f[0] == 'CDS'),
                 exon_cds_without_mapped_gene=unmapped_features,
                 skipped_nonprimary_records=sum(skipped_outside_primary.values()))
    return genes, tx_by_gene, exons, cdss, stats


def build_annotation(args):
    genes, tx_by_gene, exons, cdss, stats = parse_annotation(
        args.annotation, args.protein_coding_only, args.strip_version)
    prefix = Path(args.prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    gene_file = Path(str(prefix) + '.genes.bed')
    exon_file = Path(str(prefix) + '.exon_union.bed')
    cds_file = Path(str(prefix) + '.cds_union.bed')
    tx_file = Path(str(prefix) + '.transcripts.bed')
    gene_attrs_file = Path(str(prefix) + '.gene_metadata.tsv')
    tx_attrs_file = Path(str(prefix) + '.transcript_metadata.tsv')

    chrom_order = {f'chr{i}':i for i in range(1,23)} | {'chrX':23, 'chrY':24}
    ordered = sorted(genes.values(), key=lambda g: (chrom_order[g['chrom']], g['start'], g['end'], g['id']))
    gene_attrs, tx_attrs = [], []
    with open(gene_file, 'w') as gene_out, open(exon_file, 'w') as exon_out, \
         open(cds_file, 'w') as cds_out, open(tx_file, 'w') as tx_out:
        for g in ordered:
            fields = [g['chrom'], g['start'], g['end'], g['id'], g['name'], g['biotype'],
                      g['transcript_biotypes'], g['n_transcripts']]
            gene_out.write('\t'.join(map(str, fields)) + '\n')
            gene_attrs.append(dict(gene_id=g['id'], gene_name=g['name'], gene_biotype=g['biotype'],
                                   transcript_biotypes=g['transcript_biotypes'],
                                   n_transcripts=g['n_transcripts'], ncbi_geneid=g['ncbi_geneid'],
                                   chrom=g['chrom'], start0=g['start'], end=g['end'],
                                   annotation_source=g['annotation_source']))
            for kind, data, output in [('exon', exons, exon_out), ('cds', cdss, cds_out)]:
                for i, (start, end) in enumerate(merge_intervals(data.get(g['id'], [])), 1):
                    output.write('\t'.join(map(str, [g['chrom'], start, end, g['id'],
                                                       g['name'], g['biotype'],
                                                       g['transcript_biotypes'], g['n_transcripts'], i])) + '\n')
            for tx in sorted(tx_by_gene[g['id']], key=lambda x: (x['start'], x['id'])):
                tx_out.write('\t'.join(map(str, [tx['chrom'], tx['start'], tx['end'], tx['id'],
                                                   g['id'], g['name'], g['biotype'],
                                                   tx['biotype'], tx['biotype_source'], tx['strand']])) + '\n')
                tx_attrs.append(dict(transcript_id=tx['id'], gene_id=g['id'], gene_name=g['name'],
                                     gene_biotype=g['biotype'], transcript_biotype=tx['biotype'],
                                     transcript_biotype_source=tx['biotype_source'],
                                     chrom=tx['chrom'], start0=tx['start'], end=tx['end'],
                                     strand=tx['strand']))

    write_tsv(gene_attrs_file, gene_attrs,
              ['gene_id','gene_name','gene_biotype','transcript_biotypes','n_transcripts',
               'ncbi_geneid','chrom','start0','end','annotation_source'])
    write_tsv(tx_attrs_file, tx_attrs,
              ['transcript_id','gene_id','gene_name','gene_biotype','transcript_biotype',
               'transcript_biotype_source','chrom','start0','end','strand'])
    write_tsv(str(prefix) + '.annotation_qc.tsv',
              [{'metric': k, 'value': v} for k, v in stats.items()], ['metric', 'value'])
    for attr, rows in [('gene_biotype', gene_attrs), ('transcript_biotype', tx_attrs)]:
        col = attr if attr == 'gene_biotype' else 'transcript_biotype'
        counts = Counter(row[col] for row in rows)
        write_tsv(str(prefix) + '.' + attr + '_counts.tsv',
                  [{'biotype': b, 'count': n} for b, n in sorted(counts.items(), key=lambda x: (-x[1], x[0]))],
                  ['biotype', 'count'])
    print(f'[annotation] {args.annotation}', flush=True)
    print(f'  genes={len(genes):,}, transcripts={len(tx_attrs):,}, unmapped exon/CDS records={stats["exon_cds_without_mapped_gene"]:,}', flush=True)
    for path in (gene_file, exon_file, cds_file, tx_file, gene_attrs_file, tx_attrs_file):
        print(f'  {path}', flush=True)


def gene_bed(args):
    # Backward-compatible BED6 from the same comprehensive GFF3/GTF parser.
    class Opt: pass
    a = Opt()
    a.annotation, a.prefix = args.annotation, str(Path(args.output).with_suffix('')) + '.annotation_tmp'
    a.protein_coding_only, a.strip_version = args.protein_coding_only, args.strip_version
    genes, _, _, _, _ = parse_annotation(a.annotation, a.protein_coding_only, a.strip_version)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w') as fh:
        for g in sorted(genes.values(), key=lambda x:(x['chrom'], x['start'])):
            fh.write(f"{g['chrom']}\t{g['start']}\t{g['end']}\t{g['id']}\t{g['name']}\t{g['biotype']}\n")
    print(f'Wrote {len(genes)} genes: {out}')


def read_bedtools_coverage(path, feature):
    """Read bedtools coverage A fields + 4 appended fields; aggregate merged pieces."""
    results = {}
    with open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            cols = line.rstrip('\n').split('\t')
            minimum = 14 if feature == 'transcript' else (13 if feature in ('exon','cds') else 12)
            if len(cols) < minimum:
                raise ValueError(f'{path}:{lineno}: expected {minimum} columns, got {len(cols)}')
            ident = cols[3]
            covered, length = int(cols[-3]), int(cols[-2])
            if covered > length:
                raise ValueError(f'{path}:{lineno}: covered bases exceed feature length')
            if feature in ('exon','cds'):
                row = results.setdefault(ident, {'bp': 0, 'covered_bp': 0, 'pieces': 0})
                row['bp'] += length
                row['covered_bp'] += covered
                row['pieces'] += 1
            else:
                if ident in results:
                    raise ValueError(f'{path}:{lineno}: repeated ID {ident} for {feature}')
                results[ident] = {'bp': length, 'covered_bp': covered, 'pieces': 1,
                                  'cols': cols[:-4]}
    return results


def ratio(covered, total):
    return round(covered / total, 6) if total else 'NA'


def cov_stats(d):
    if d is None:
        return ('NA','NA','NA')
    return (d['bp'], d['covered_bp'], ratio(d['covered_bp'], d['bp']))


def threshold(frac, t):
    return isinstance(frac, (int, float)) and frac >= t


def summarize_annotation(args):
    g_cov = read_bedtools_coverage(args.gene_coverage, 'gene')
    ex_cov = read_bedtools_coverage(args.exon_coverage, 'exon')
    cd_cov = read_bedtools_coverage(args.cds_coverage, 'cds')
    tx_cov = read_bedtools_coverage(args.transcript_coverage, 'transcript')
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    allgenes = []
    bt_rows = []
    for geneid, row in g_cov.items():
        fields = row['cols']
        if len(fields) != 8:
            raise ValueError(f'{args.gene_coverage}: expected BED8 records')
        chrom, start0, end, gid, name, biotype, tx_biotypes, n_tx = fields
        gene_len, gene_cov, gene_frac = cov_stats(row)
        exon_len, exon_cov, exon_frac = cov_stats(ex_cov.get(geneid))
        cds_len, cds_cov, cds_frac = cov_stats(cd_cov.get(geneid))
        allgenes.append(dict(graph=args.graph, sample=args.sample, hap=args.hap,
                             gene_id=gid, gene_name=name, gene_biotype=biotype,
                             transcript_biotypes=tx_biotypes, n_transcripts=n_tx,
                             chrom=chrom, start0=start0, end=end,
                             gene_body_bp=gene_len, gene_body_covered_bp=gene_cov,
                             gene_body_coverage_fraction=gene_frac,
                             exon_union_bp=exon_len, exon_covered_bp=exon_cov,
                             exon_coverage_fraction=exon_frac,
                             cds_union_bp=cds_len, cds_covered_bp=cds_cov,
                             cds_coverage_fraction=cds_frac,
                             gene_body_ge90pct=int(threshold(gene_frac, .90)),
                             exon_ge90pct=int(threshold(exon_frac, .90)),
                             cds_ge90pct=int(threshold(cds_frac, .90))))
    for tid, row in tx_cov.items():
        fields = row['cols']
        if len(fields) != 10:
            raise ValueError(f'{args.transcript_coverage}: expected BED10 records')
        chrom, start0, end, tid, gid, name, gene_biotype, tx_biotype, tb_src, strand = fields
        bp, covered, frac = cov_stats(row)
        bt_rows.append(dict(graph=args.graph, sample=args.sample, hap=args.hap,
                            transcript_id=tid, gene_id=gid, gene_name=name,
                            gene_biotype=gene_biotype, transcript_biotype=tx_biotype,
                            transcript_biotype_source=tb_src, chrom=chrom, start0=start0,
                            end=end, strand=strand, transcript_body_bp=bp,
                            transcript_body_covered_bp=covered, transcript_body_coverage_fraction=frac,
                            transcript_body_ge90pct=int(threshold(frac, .9))))
    gene_fields = list(allgenes[0]) if allgenes else ['graph','sample','hap','gene_id']
    tx_fields = list(bt_rows[0]) if bt_rows else ['graph','sample','hap','transcript_id']
    write_tsv(str(prefix) + '.per_gene.tsv', allgenes, gene_fields)
    write_tsv(str(prefix) + '.per_transcript.tsv', bt_rows, tx_fields)

    summary = []
    for label, rows, metric, btype in [('gene_biotype', allgenes, 'gene_body_coverage_fraction', 'gene_biotype'),
                                        ('transcript_biotype', bt_rows, 'transcript_body_coverage_fraction', 'transcript_biotype')]:
        groups = defaultdict(list)
        for row in rows:
            groups[row[btype]].append(row)
        for group, items in sorted(groups.items()):
            nums = [item[metric] for item in items]
            frac_count = sum(isinstance(v, (int,float)) for v in nums)
            frac_ge50 = sum(threshold(v, .50) for v in nums)
            frac_ge90 = sum(threshold(v, .90) for v in nums)
            frac_ge99 = sum(threshold(v, .99) for v in nums)
            summary.append(dict(graph=args.graph, sample=args.sample, hap=args.hap,
                                group_type=label, biotype=group, n_features=len(items),
                                n_with_fraction=frac_count,
                                n_any_overlap=sum(isinstance(v, (int,float)) and v > 0 for v in nums),
                                n_ge50pct=frac_ge50, n_ge90pct=frac_ge90, n_ge99pct=frac_ge99))
    write_tsv(str(prefix) + '.by_biotype.tsv', summary,
              ['graph','sample','hap','group_type','biotype','n_features','n_with_fraction',
               'n_any_overlap','n_ge50pct','n_ge90pct','n_ge99pct'])
    coding = [r for r in allgenes if r['gene_biotype'] == 'protein_coding']
    def sumover(rows, field):
        return sum(threshold(r[field], .99) for r in rows)
    agg = dict(graph=args.graph, sample=args.sample, hap=args.hap,
               total_genes=len(allgenes), genes_any_overlap=sum(r['gene_body_covered_bp']>0 for r in allgenes),
               genes_body_ge90pct=sum(threshold(r['gene_body_coverage_fraction'], .90) for r in allgenes),
               genes_body_ge99pct=sumover(allgenes, 'gene_body_coverage_fraction'),
               n_protein_coding_genes=len(coding),
               protein_coding_genes_body_ge99pct=sumover(coding, 'gene_body_coverage_fraction'),
               protein_coding_genes_cds_ge99pct=sumover(coding, 'cds_coverage_fraction'),
               protein_coding_genes_without_cds=sum(r['cds_union_bp']=='NA' for r in coding),
               total_transcripts=len(bt_rows), transcript_body_ge99pct=sumover(bt_rows, 'transcript_body_coverage_fraction'))
    write_tsv(str(prefix) + '.summary.tsv', [agg], list(agg))
    print(f'[gene QC] {args.graph} {args.sample} hap{args.hap}: {len(allgenes):,} genes, {len(bt_rows):,} transcripts', flush=True)


def summarize_gene(args):
    # Summarize BED6 records extended by four bedtools coverage fields.
    n, partial, ge50, ge90, ge99, totalbp, coveredbp = 0,0,0,0,0,0,0
    with open(args.coverage) as inp:
        for line in inp:
            a=line.rstrip('\n').split('\t')
            if len(a)<10:
                raise ValueError('Expected BED6 + 4 bedtools coverage fields')
            n+=1; frac=float(a[-1]); totalbp+=int(a[-2]); coveredbp+=int(a[-3])
            partial+=int(frac>0); ge50+=int(frac>=.5);ge90+=int(frac>=.9);ge99+=int(frac>=.99)
    write_tsv(args.output, [dict(graph=args.graph, sample=args.sample, hap=args.hap,
                                total_genes=n, genes_any_overlap=partial, genes_ge50pct=ge50,
                                genes_ge90pct=ge90, genes_ge99pct=ge99,
                                gene_body_bp_covered_fraction=round(coveredbp/totalbp,6) if totalbp else 0)],
              ['graph','sample','hap','total_genes','genes_any_overlap',
               'genes_ge50pct','genes_ge90pct','genes_ge99pct','gene_body_bp_covered_fraction'])



def aggregate(args):
    """Combine light-weight per-haplotype summary and biotype tables across references."""
    root = Path(args.results) / 'genes'
    if not root.is_dir():
        raise FileNotFoundError(root)
    outputs = [('summary.tsv', 'sample_haplotype_summary.tsv'),
               ('by_biotype.tsv', 'sample_haplotype_biotype_summary.tsv')]
    for suffix, destination in outputs:
        files = sorted(root.glob(f'*/*.{suffix}'))
        rows = []
        fields = None
        for file in files:
            with open(file, newline='') as handle:
                reader = csv.DictReader(handle, delimiter='\t')
                if fields is None:
                    fields = reader.fieldnames
                elif reader.fieldnames != fields:
                    raise ValueError(f'Columns differ in {file}')
                rows.extend(reader)
        if not rows:
            raise ValueError(f'No {suffix} found under {root}')
        outpath = Path(args.output) / destination
        write_tsv(outpath, rows, fields)
        print(f'[aggregate] {len(files)} files, {len(rows)} rows: {outpath}', flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    r=sub.add_parser('retention',help='W-based contig length retention')
    r.add_argument('--manifest',required=True)
    r.add_argument('--chm13-w',required=True)
    r.add_argument('--grch38-w',required=True)
    r.add_argument('--output',required=True)
    a=sub.add_parser('annotation-bed',help='GFF3/GTF -> gene, transcript, exon union, CDS union BEDs')
    a.add_argument('--annotation',required=True)
    a.add_argument('--prefix',required=True)
    a.add_argument('--protein-coding-only',action='store_true')
    a.add_argument('--strip-version',action='store_true',
                   help='Strip Ensembl version suffix; leave OFF by default to preserve source IDs')
    g=sub.add_parser('gene-bed',help='Gene BED6 output')
    g.add_argument('--annotation',required=True)
    g.add_argument('--output',required=True)
    g.add_argument('--protein-coding-only',action='store_true')
    g.add_argument('--strip-version',action='store_true')
    s=sub.add_parser('summarize-annotation',help='Join 4 bedtools coverage tables; preserve biotypes')
    for opt in ('graph','sample','hap','gene-coverage','exon-coverage','cds-coverage',
                'transcript-coverage','output-prefix'):
        s.add_argument('--'+opt,required=True)
    old=sub.add_parser('summarize-gene',help='BED6 coverage summary')
    for opt in ('graph','sample','hap','coverage','output'):
        old.add_argument('--'+opt,required=True)
    agg=sub.add_parser('aggregate',help='Combine per-sample biotype and gene summary tables')
    agg.add_argument('--results',required=True)
    agg.add_argument('--output',required=True)
    args=p.parse_args()
    {'retention': retention, 'annotation-bed': build_annotation,
     'gene-bed': gene_bed, 'summarize-annotation': summarize_annotation,
     'summarize-gene': summarize_gene, 'aggregate': aggregate}[args.command](args)


if __name__=='__main__':
    main()
