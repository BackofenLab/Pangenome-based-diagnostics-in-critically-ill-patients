#!/usr/bin/env python3
"""Per-sample / haplotype QC for the CHM13 and GRCh38 primary pangenomes.

FAST MODE (from stage-2 W metadata):
    python 06_per_sample_qc.py \
      --input /path/to/results/06_metadata \
      --output /path/to/QC_per_sample

OPTIONAL DEEP SEQUENCE MODE (trace GFA W walks onto S node sequences):
    python 06_per_sample_qc.py \
      --input /path/to/results/06_metadata \
      --chm13-gfa /path/to/CHM13.primary.normalized.gfa.gz \
      --grch38-gfa /path/to/GRCh38.primary.normalized.gfa.gz \
      --output /path/to/QC_per_sample \
      --scratch /path/to/large_fast_scratch

Requires: Python 3.9+, numpy, pandas, matplotlib.

IMPORTANT DEFINITIONS:
  * W_span_* measures intervals from GFA W coordinates. Summing spans counts
    overlaps and is NOT equal to unique graph sequence or aligned coverage.
  * The optional per-sample graph_bp, ACGT_bp, N_bp, segment_N50 are computed
    from the UNION of unique S nodes VISITED by that sample's W paths. A node
    shared by both haplotypes is counted once at sample level; nodes shared
    among different samples are counted once PER sample.
  * Global graph L-link totals cannot be divided per sample. This script does
    not label unrelated link edges as sample-specific.
  * W metadata does not say which reference chromosome a contig maps to.
  * Deep mode scans each GFA twice (first S then W) because chromosome-GFA
    concatenation interleaves S and W records; a dense node-ID index is kept on
    disk with a configurable maximum size.
"""
from __future__ import annotations
import argparse
import gzip
import re
import struct
import mmap
import tempfile
import os
from pathlib import Path
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FuncFormatter

REFS = ("CHM13", "GRCh38")
BLUE, ORANGE = "#2878AD", "#E48A4A"
GRAYS = ("#DCE3E9", "#7C8B98")
NODE_DTYPE = np.dtype([("bp", "<u4"), ("N", "<u4"), ("other", "<u4"), ("mask", "<u8")])
WALK_ID = re.compile(rb"[><](\d+)")


def natural(s):
    return [int(t) if t.isdigit() else t.casefold() for t in re.split(r"(\d+)", str(s))]


def locate_meta(folder, ref):
    matches = [folder / f"{ref}.W.metadata.tsv"]
    matches += list(folder.glob(f"{ref}.W.metadata(*).tsv"))
    matches = [x for x in matches if x.is_file()]
    if not matches:
        raise FileNotFoundError(f"No {ref}.W.metadata.tsv found under {folder}")
    return matches[0]


def nxx(lengths, frac):
    """Nxx from interval lengths: sum of lengths >= Nxx spans frac of total bp."""
    v = np.asarray(lengths, dtype=np.int64)
    v = v[v > 0]
    if not len(v):
        return (0, 0)
    ordered = np.sort(v)[::-1]
    idx = int(np.searchsorted(np.cumsum(ordered, dtype=np.int64),
                              np.sum(ordered, dtype=np.int64) * frac, side="left"))
    return int(ordered[idx]), idx + 1


def nxx_hist(hist, total_bp, frac):
    if total_bp <= 0:
        return 0, 0
    acc_bp = acc_segments = 0
    threshold = total_bp * frac
    for bp in sorted(hist, reverse=True):
        ct = hist[bp]
        if acc_bp + ct * bp >= threshold:
            number_to_reach = int(np.ceil((threshold - acc_bp) / bp))
            return int(bp), int(acc_segments + max(1, number_to_reach))
        acc_bp += ct * bp
        acc_segments += ct
    raise AssertionError("Unexpected histogram total")


def load_metadata(path, ref):
    dat = pd.read_csv(path, sep="\t", header=None,
                      names=["sample", "hap", "seqid", "start", "end"],
                      dtype={"sample": "string", "hap": "string", "seqid": "string"})
    for c in ("start", "end"):
        dat[c] = pd.to_numeric(dat[c], errors="raise").astype("int64")
    if dat[["sample", "hap", "seqid"]].isna().any().any():
        raise ValueError(f"{ref}: missing sample/hap/seqid in W metadata")
    dat["W_span_bp"] = dat.end - dat.start
    dat["bad_coords"] = (dat.start < 0) | (dat.W_span_bp <= 0)
    if dat.duplicated(["sample", "hap", "seqid"]).any():
        raise ValueError(f"{ref}: repeated (sample,haplotype,seqid) metadata keys; use the interval-union analysis in stage 04 instead")
    rwgs = dat[dat["sample"].str.startswith("RWGS-")].copy()
    if not rwgs.empty and not set(rwgs.hap.unique()) <= {"1", "2"}:
        raise ValueError(f"{ref}: RWGS hap labels aren't exclusively 1 or 2")
    return dat, rwgs


def summarize_group(gr):
    vals = gr["W_span_bp"].to_numpy(dtype=np.int64)
    good = vals[vals > 0]
    n50, l50 = nxx(good, .5)
    n90, l90 = nxx(good, .9)
    return {
        "W_records": int(len(gr)),
        "unique_seqids": int(gr.seqid.nunique()),
        "W_span_total_bp": int(good.sum()),
        "W_span_mean_bp": float(good.mean()) if len(good) else np.nan,
        "W_span_median_bp": float(np.median(good)) if len(good) else np.nan,
        "W_span_N50": n50, "W_span_L50": l50,
        "W_span_N90": n90, "W_span_L90": l90,
        "W_span_max_bp": int(good.max()) if len(good) else 0,
        "invalid_W_intervals": int(gr.bad_coords.sum()),
        "W_start_nonzero": int((gr.start != 0).sum()),
    }


def make_metadata_stats(rwgs):
    rows = []
    for ref in REFS:
        frame = rwgs[ref]
        for sample, grp in frame.groupby("sample", sort=False):
            rows.append({"graph": ref, "sample": str(sample), "hap": "both",
                         "level": "sample", **summarize_group(grp)})
        for (sample, hap), grp in frame.groupby(["sample", "hap"], sort=False):
            rows.append({"graph": ref, "sample": str(sample), "hap": str(hap),
                         "level": "haplotype", **summarize_group(grp)})
    out = pd.DataFrame(rows)
    if not len(out):
        raise ValueError("No RWGS W metadata found")
    return out


def make_retention(rwgs):
    sets = {}
    for ref in REFS:
        for (sample, hap), g in rwgs[ref].groupby(["sample", "hap"]):
            sets[ref, str(sample), str(hap)] = {
                str(s): int(span) for s, span in zip(g.seqid, g.W_span_bp)
            }
    rows = []
    pairs = sorted({(k[1], k[2]) for k in sets}, key=lambda x: (natural(x[0]), x[1]))
    for sample, hap in pairs:
        c = sets.get(("CHM13", sample, hap), {})
        g = sets.get(("GRCh38", sample, hap), {})
        shared = c.keys() & g.keys()
        changed = sum(c[k] != g[k] for k in shared)
        rows.append({"sample": sample, "hap": hap,
                     "shared_seqids": len(shared), "CHM13_only_seqids": len(c.keys() - g.keys()),
                     "GRCh38_only_seqids": len(g.keys() - c.keys()),
                     "shared_span_mismatches": changed,
                     "union_seqids": len(c.keys() | g.keys()),
                     "shared_fraction_of_union": len(shared) / max(1, len(c.keys() | g.keys()))})
    return pd.DataFrame(rows)


class GrowableNodeArray:
    """Disk-backed typed array indexed by integer graph node ID.

    Approximate disk use: 20 bytes * highest node ID. Scratch-space friendly,
    avoids 70-million-entry Python dictionaries and a per-sample node table.
    """
    def __init__(self, path, initial, max_gb):
        self.path = path
        self.capacity = int(initial)
        self.max_gb = float(max_gb)
        self.fh = open(path, "w+b")
        self.fh.truncate(self.capacity * NODE_DTYPE.itemsize)
        self.mm = mmap.mmap(self.fh.fileno(), 0)

    def ensure(self, id_):
        if id_ < self.capacity:
            return
        newcap = max(id_ + 1, int(self.capacity * 1.5))
        gb = newcap * NODE_DTYPE.itemsize / (1024**3)
        if gb > self.max_gb:
            raise RuntimeError(
                f"Node ID {id_:,} needs ~{gb:.2f} GiB of scratch index. "
                f"Increase --max-index-gb if capacity permits, or run W-only mode.")
        self.mm.flush()
        self.mm.close()
        self.fh.truncate(newcap * NODE_DTYPE.itemsize)
        self.fh.flush()
        self.mm = mmap.mmap(self.fh.fileno(), 0)
        self.capacity = newcap

    def view(self):
        return np.ndarray((self.capacity,), dtype=NODE_DTYPE, buffer=self.mm)

    def close(self):
        self.mm.flush()
        self.mm.close()
        self.fh.close()


def _index_all_segments(ref, path, idx):
    """PASS 1: index all S records, irrespective of chromosome/record order.

    Primary GFAs concatenate chromosome components; consequently,
    the next chromosome's S records appear after the previous chromosome's W.
    An S-before-W assumption therefore does not hold globally.
    """
    s_count = 0
    print(f"[{ref}] PASS 1/2: Indexing all S records from {path}", flush=True)
    with gzip.open(path, "rb") as f:
        for line in f:
            if not line.startswith(b"S\t"):
                continue
            fields = line.rstrip(b"\r\n").split(b"\t", 3)
            if len(fields) < 3:
                raise ValueError(f"{ref}: malformed S record")
            if not fields[1].isdigit():
                raise ValueError(f"{ref}: non-numeric S node ID: {fields[1][:80]!r}")
            node = int(fields[1])
            idx.ensure(node)
            off = node * NODE_DTYPE.itemsize
            # Detect collisions that could arise when combining chromosome GFAs.
            if struct.unpack_from("<I", idx.mm, off)[0] != 0:
                raise ValueError(f"{ref}: duplicate S node ID {node} in combined GFA")
            seq = fields[2]
            if seq == b"*":
                raise ValueError(f"{ref}: '*' sequence at node {node}; cannot calculate sequence QC")
            bp = len(seq)
            if bp == 0 or bp > np.iinfo(np.uint32).max:
                raise ValueError(f"{ref}: invalid S sequence length {bp} for node {node}")
            n = seq.count(b"N") + seq.count(b"n")
            acgt = sum(seq.count(bytes([b])) for b in b"ACGTacgt")
            other = bp - n - acgt
            # Mask is initially 0; PASS 2 updates it after S index is complete.
            struct.pack_into("<IIIQ", idx.mm, off, bp, n, other, 0)
            s_count += 1
            if s_count % 10_000_000 == 0:
                print(f"[{ref}] Indexed {s_count:,} S records", flush=True)
    print(f"[{ref}] PASS 1/2 complete: {s_count:,} unique S nodes; "
          f"node array capacity {idx.capacity:,}; "
          f"scratch {idx.capacity * NODE_DTYPE.itemsize / 1024**3:.2f} GiB", flush=True)
    if s_count == 0:
        raise ValueError(f"{ref}: no S records in GFA")
    return s_count


def _accumulate_cohort_walks(ref, path, idx, pair_bit, expected_w):
    """PASS 2: annotate S-node index with RWGS haplotype bitmasks.

    Reads W records only. All referenced nodes can now be looked up irrespective
    of which chromosome's S records originally preceded/followed the W records.
    """
    w_count = walked_occurrences = 0
    step_counts = defaultdict(int)
    print(f"[{ref}] PASS 2/2: Annotating RWGS walks from {path}", flush=True)
    ar = idx.view()
    try:
        masks = ar["mask"]
        bp_values = ar["bp"]
        with gzip.open(path, "rb") as f:
            for line in f:
                if not line.startswith(b"W\t"):
                    continue
                fields = line.rstrip(b"\r\n").split(b"\t", 7)
                if len(fields) < 7:
                    raise ValueError(f"{ref}: malformed W record")
                sample, hap = fields[1].decode(), fields[2].decode()
                if (sample, hap) not in pair_bit:
                    continue  # e.g. reference walks
                key = (sample, hap, fields[3].decode(), int(fields[4]), int(fields[5]))
                if key not in expected_w:
                    raise ValueError(f"{ref}: W record missing from Stage 2 metadata or repeated: {key}")
                expected_w.remove(key)
                walk = fields[6]
                matches = list(WALK_ID.finditer(walk))
                if not matches or matches[0].start() != 0 or matches[-1].end() != len(walk):
                    raise ValueError(f"{ref}: invalid W walk grammar for {sample}/{hap}")
                if any(matches[j].end() != matches[j+1].start() for j in range(len(matches)-1)):
                    raise ValueError(f"{ref}: invalid W separator in {sample}/{hap}")
                nodeids = np.unique(np.fromiter((int(m.group(1)) for m in matches),
                                                    dtype=np.int64, count=len(matches)))
                if int(nodeids[-1]) >= idx.capacity:
                    raise ValueError(f"{ref}: W references S node ID outside indexed range: {nodeids[-1]}")
                if (bp_values[nodeids] == 0).any():
                    bad = nodeids[bp_values[nodeids] == 0][:5].tolist()
                    raise ValueError(f"{ref}: W references missing or zero-length S nodes: {bad}")
                masks[nodeids] |= np.uint64(pair_bit[sample, hap])
                step_counts[sample, hap] += len(matches)
                walked_occurrences += len(matches)
                w_count += 1
                if w_count % 30_000 == 0:
                    print(f"[{ref}] Parsed {w_count:,} RWGS W records", flush=True)
        if expected_w:
            raise ValueError(f"{ref}: {len(expected_w)} Stage 2 RWGS walks missing from the GFA")
    finally:
        # Keep array views scoped to this function so the caller can close mmap.
        del ar
    print(f"[{ref}] PASS 2/2 complete: {w_count:,} RWGS W records, "
          f"{walked_occurrences:,} node steps including repeats", flush=True)
    return step_counts


def _summarize_node_index(ref, idx, samples, pair_bit, step_counts, chunk_millions):
    """Reduce per-haplotype and per-sample unique visited node sequence QC."""
    group_masks = {(s, h, "haplotype"): pair_bit[s, h]
                   for s in samples for h in ("1", "2")}
    group_masks.update({(s, "both", "sample"): pair_bit[s, "1"] | pair_bit[s, "2"]
                        for s in samples})
    chunk = max(50_000, int(chunk_millions * 1_000_000))
    counters = {k: {"segments": 0, "graph_bp": 0, "N_bp": 0, "other_bp": 0,
                    "all_N_segments": 0, "n_rich_segments_ge50pct": 0,
                    "len_hist": Counter()} for k in group_masks}
    ar = idx.view()
    for begin in range(0, idx.capacity, chunk):
        sub = ar[begin:begin + chunk]
        node_masks = sub["mask"]
        for k, bits in group_masks.items():
            take = (node_masks & np.uint64(bits)) != 0
            if not take.any():
                continue
            spans = sub["bp"][take]
            ns = sub["N"][take]
            other = sub["other"][take]
            ct = counters[k]
            ct["segments"] += len(spans)
            ct["graph_bp"] += int(spans.sum(dtype=np.int64))
            ct["N_bp"] += int(ns.sum(dtype=np.int64))
            ct["other_bp"] += int(other.sum(dtype=np.int64))
            ct["all_N_segments"] += int(np.count_nonzero(ns == spans))
            ct["n_rich_segments_ge50pct"] += int(np.count_nonzero(ns.astype(np.uint64) * 2 >= spans))
            u, freq = np.unique(spans, return_counts=True)
            ct["len_hist"].update({int(length): int(n) for length, n in zip(u, freq)})
        if begin and begin % 10_000_000 < chunk:
            print(f"[{ref}] Reduced {begin + len(sub):,} node slots", flush=True)
    rows = []
    for (sample, hap, level), ct in counters.items():
        bp = ct["graph_bp"]
        n50, l50 = nxx_hist(ct["len_hist"], bp, .5)
        n90, l90 = nxx_hist(ct["len_hist"], bp, .9)
        rows.append({"graph": ref, "sample": sample, "hap": hap, "level": level,
                     "unique_visited_segments": ct["segments"],
                     "unique_visited_graph_bp": bp,
                     "unique_visited_ACGT_bp": bp - ct["N_bp"] - ct["other_bp"],
                     "unique_visited_N_bp": ct["N_bp"],
                     "unique_visited_other_bp": ct["other_bp"],
                     "unique_visited_N_fraction": ct["N_bp"] / bp if bp else np.nan,
                     "unique_visited_segment_N50": n50,
                     "unique_visited_segment_L50": l50,
                     "unique_visited_segment_N90": n90,
                     "unique_visited_segment_L90": l90,
                     "unique_visited_all_N_segments": ct["all_N_segments"],
                     "unique_visited_N_rich_segments_ge50pct": ct["n_rich_segments_ge50pct"],
                     "W_walk_node_steps_with_repeats":
                     sum(step_counts[sample, h] for h in ("1", "2"))
                     if level == "sample" else step_counts[sample, hap]})
    return pd.DataFrame(rows)


def deep_sequence_for_graph(ref, path, rwgs, scratch, max_index_gb, chunk_millions):
    """Compute per-sample unique S-node content via a GFA-order-safe two-pass scan."""
    samples = sorted(rwgs["sample"].dropna().astype(str).unique(), key=natural)
    pairs = [(s, h) for s in samples for h in ("1", "2")]
    if len(pairs) > 63:
        raise ValueError("More than 63 sample/haplotype groups cannot fit in uint64 mask")
    pair_bit = {pair: 1 << bit for bit, pair in enumerate(pairs)}
    expected_w = {(str(s), str(h), str(q), int(st), int(en))
                  for s, h, q, st, en in zip(rwgs["sample"], rwgs["hap"],
                                             rwgs["seqid"], rwgs["start"], rwgs["end"])}
    scratch.mkdir(parents=True, exist_ok=True)
    tmp = scratch / f"{ref}.node_index.tmp.bin"
    if tmp.exists():
        raise FileExistsError(f"Temporary node index already exists: {tmp}. "
                              "Check no other job is running before removing it.")
    idx = GrowableNodeArray(tmp, initial=2_000_000, max_gb=max_index_gb)
    try:
        _index_all_segments(ref, path, idx)
        step_counts = _accumulate_cohort_walks(ref, path, idx, pair_bit, expected_w)
        return _summarize_node_index(ref, idx, samples, pair_bit,
                                     step_counts, chunk_millions)
    finally:
        # Release ndarray views before unmapping the file.
        idx.close()
        tmp.unlink(missing_ok=True)


def save(fig, folder, name):
    fig.savefig(folder / f"{name}.png", dpi=350, bbox_inches="tight", facecolor="white")
    fig.savefig(folder / f"{name}.svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def dual_bar(frame, metric, folder, outname, title, ylabel, scale=1, pct=False):
    df = frame[frame.level == "sample"].pivot(index="sample", columns="graph", values=metric)
    df = df.reindex(sorted(df.index, key=natural)).fillna(0)
    x = np.arange(len(df))
    fig, ax = plt.subplots(figsize=(max(12, len(df)*.58), 5.8), constrained_layout=True)
    if pct:
        ax.plot(x, df["CHM13"], "o-", lw=1.7, ms=4, color=BLUE, label="CHM13")
        ax.plot(x, df["GRCh38"], "s-", lw=1.7, ms=4, color=ORANGE, label="GRCh38")
    else:
        ax.bar(x-.2, df["CHM13"]/scale, .4, color=BLUE, label="CHM13")
        ax.bar(x+.2, df["GRCh38"]/scale, .4, color=ORANGE, label="GRCh38")
    ax.set_xticks(x, [s.replace("RWGS-", "") for s in df.index], rotation=60, ha="right")
    ax.set_title(title, weight="bold")
    ax.set_ylabel(ylabel)
    ax.legend(frameon=False, ncol=2)
    ax.grid(axis="y", alpha=.15)
    ax.set_axisbelow(True)
    save(fig, folder, outname)


def difference_heatmap(frame, metric, folder, outname, title, unit):
    df = frame[frame.level == "haplotype"].pivot_table(
        index=["sample", "hap"], columns="graph", values=metric, aggfunc="first")
    df["pct_diff"] = 100*(df["CHM13"]/df["GRCh38"]-1).replace([np.inf,-np.inf], np.nan)
    heat = df["pct_diff"].unstack("hap").reindex(columns=["1", "2"])
    heat = heat.reindex(sorted(heat.index, key=natural))
    vals = heat.to_numpy(dtype=float)
    absmax = max(1., np.nanpercentile(abs(vals), 99)) if np.isfinite(vals).any() else 1.
    fig, ax = plt.subplots(figsize=(7.3, max(6, len(heat)*.36)), constrained_layout=True)
    im = ax.imshow(vals, aspect="auto", cmap="RdBu_r", vmin=-absmax, vmax=absmax)
    ax.set_xticks([0,1], ["Haplotype 1", "Haplotype 2"])
    ax.set_yticks(np.arange(len(heat)), [s.replace("RWGS-", "") for s in heat.index])
    ax.set_title(title, weight="bold")
    for i in range(len(heat)):
        for j in range(2):
            v = vals[i,j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.1f}", ha="center", va="center", fontsize=8,
                        color="white" if abs(v)>absmax*.7 else "#26364A")
    fig.colorbar(im, ax=ax, fraction=.04, pad=.05, label=f"CHM13 vs GRCh38 (%; {unit})")
    save(fig, folder, outname)


def plot_retention(ret, folder):
    samples = sorted(ret["sample"].unique(), key=natural)
    a = ret.groupby("sample")[["shared_seqids", "CHM13_only_seqids", "GRCh38_only_seqids"]].sum().reindex(samples)
    xx = np.arange(len(a))
    fig, ax = plt.subplots(figsize=(max(12, len(a)*.57), 5.8), constrained_layout=True)
    bottom = np.zeros(len(a))
    for col, color, label in [
        ("shared_seqids", "#9AA4B2", "Shared"),
        ("CHM13_only_seqids", BLUE, "CHM13-only"),
        ("GRCh38_only_seqids", ORANGE, "GRCh38-only")]:
        vals = a[col].to_numpy()
        ax.bar(xx, vals, bottom=bottom, width=.69, color=color, label=label)
        bottom += vals
    ax.set_xticks(xx, [s.replace("RWGS-", "") for s in samples], rotation=60, ha="right")
    ax.set_ylabel("Distinct (sample, haplotype, seqid) keys")
    ax.set_title("Assembly-contig walk retention (union between graphs)", weight="bold")
    ax.legend(frameon=False, ncol=3)
    ax.grid(axis="y", alpha=.15)
    ax.set_axisbelow(True)
    save(fig, folder, "04_contig_retention_by_sample")


def plot_presence(meta, folder):
    samples = sorted(set(meta[meta.level=="sample"]["sample"]), key=natural)
    vals = np.zeros((len(samples), 4), dtype=int)
    for i, s in enumerate(samples):
        for j, ref in enumerate(REFS):
            for h in ("1", "2"):
                vals[i, 2*j+int(h)-1] = int(((meta["sample"] == s) & (meta["hap"] == h) & (meta["graph"] == ref)).any())
    from matplotlib.colors import ListedColormap
    fig, ax = plt.subplots(figsize=(8.8, max(6, len(samples)*.37)), constrained_layout=True)
    im = ax.imshow(vals, aspect="auto", vmin=0, vmax=1,
                   cmap=ListedColormap(["#E3E6E9", "#4BAE92"]))
    ax.set_xticks(range(4), ["CHM13 H1", "CHM13 H2", "GRCh38 H1", "GRCh38 H2"])
    ax.set_yticks(range(len(samples)), [s.replace("RWGS-", "") for s in samples])
    ax.set_title("Presence of cohort haplotypes in whole-graph W records", weight="bold")
    for i in range(len(samples)):
        for j in range(4):
            ax.text(j, i, "✓" if vals[i,j] else "×", ha="center", va="center",
                    fontsize=9, color="white" if vals[i,j] else "#933")
    save(fig, folder, "01_haplotype_presence")


def main():
    pa = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    pa.add_argument("--input", type=Path, required=True, help="Directory with CHM13.W.metadata.tsv and GRCh38.W.metadata.tsv")
    pa.add_argument("--output", type=Path, default=Path("QC_per_sample"))
    pa.add_argument("--chm13-gfa", type=Path, help="Optional full CHM13 GFA.gz for node/sequence QC")
    pa.add_argument("--grch38-gfa", type=Path, help="Optional full GRCh38 GFA.gz for node/sequence QC")
    pa.add_argument("--scratch", type=Path, help="Large scratch space for temporary node indices, deep mode only")
    pa.add_argument("--max-index-gb", type=float, default=16, help="Safety cap for each temporary graph node index, GiB (default 16)")
    pa.add_argument("--chunk-millions", type=float, default=1., help="Node reduction chunk size in millions (default 1)")
    args = pa.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "svg.fonttype": "none"})

    raw, rwgs = {}, {}
    for ref in REFS:
        raw[ref], rwgs[ref] = load_metadata(locate_meta(args.input, ref), ref)
    sample_set = {ref: set(rwgs[ref]["sample"].astype(str)) for ref in REFS}
    if sample_set["CHM13"] != sample_set["GRCh38"]:
        print("WARNING: cohort sample sets differ between graphs")
    metrics = make_metadata_stats(rwgs)
    retention = make_retention(rwgs)
    metadata_out = args.output / "per_sample_haplotype_W_QC.tsv"
    metrics.to_csv(metadata_out, sep="\t", index=False)
    retention.to_csv(args.output / "per_haplotype_contig_retention.tsv", sep="\t", index=False)
    retention.groupby("sample", as_index=False)[["shared_seqids", "CHM13_only_seqids", "GRCh38_only_seqids", "shared_span_mismatches"]].sum().to_csv(
        args.output / "per_sample_contig_retention.tsv", sep="\t", index=False)

    plot_presence(metrics, args.output)
    dual_bar(metrics, "W_records", args.output, "02_W_records_per_sample",
             "Assembly-contig W record counts by sample", "W records")
    dual_bar(metrics, "W_span_total_bp", args.output, "03_W_span_sum_per_sample",
             "W interval-span sum by sample (not unique sequence)", "Sum of W intervals (Gb)", scale=1e9)
    plot_retention(retention, args.output)
    dual_bar(metrics, "W_span_N50", args.output, "05_W_span_N50_by_sample",
             "W interval length N50 by sample", "W-span N50 (Mb)", scale=1e6)
    difference_heatmap(metrics, "W_records", args.output, "06_haplotype_W_counts_percent_change",
                       "Haplotype-specific difference in W record counts", "W records")
    difference_heatmap(metrics, "W_span_total_bp", args.output, "07_haplotype_W_span_percent_change",
                       "Haplotype-specific difference in W interval sums", "W span")

    deep_mode = args.chm13_gfa is not None or args.grch38_gfa is not None
    if deep_mode:
        if args.chm13_gfa is None or args.grch38_gfa is None:
            pa.error("To do deep sequence QC, provide BOTH --chm13-gfa and --grch38-gfa")
        scratch = args.scratch or args.output
        deep = []
        for ref, file in (("CHM13", args.chm13_gfa), ("GRCh38", args.grch38_gfa)):
            if not file.is_file():
                raise FileNotFoundError(file)
            deep.append(deep_sequence_for_graph(ref, file, rwgs[ref], scratch,
                                                args.max_index_gb, args.chunk_millions))
        deep = pd.concat(deep, ignore_index=True)
        deep.to_csv(args.output / "per_sample_haplotype_unique_node_sequence_QC.tsv", sep="\t", index=False)
        merged = metrics.merge(deep, on=["graph", "sample", "hap", "level"], how="left", validate="one_to_one")
        merged.to_csv(args.output / "per_sample_haplotype_ALL_QC.tsv", sep="\t", index=False)
        dual_bar(deep, "unique_visited_graph_bp", args.output,
                 "08_unique_visited_sequence_bp_per_sample",
                 "Unique W-visited node sequence by sample", "Unique visited node sequence (Gb)", scale=1e9)
        dual_bar(deep, "unique_visited_N_fraction", args.output,
                 "09_unique_visited_N_fraction_per_sample",
                 "N fraction of W-visited node sequence by sample", "N fraction")
        dual_bar(deep, "unique_visited_segment_N50", args.output,
                 "10_unique_visited_segment_N50_per_sample",
                 "N50 of unique W-visited graph segments", "Segment N50 (bp)")
        difference_heatmap(deep, "unique_visited_ACGT_bp", args.output,
                           "11_haplotype_ACGT_bp_percent_change",
                           "Haplotype-specific difference in unique visited ACGT", "ACGT bp")
    else:
        print("W-metadata mode only; add both --*-gfa arguments for per-sample segment, ACGT/N and N50 QC")

    print(f"Created QC plots and tables in {args.output}")
    print(f"CHM13: {len(sample_set['CHM13'])} samples; "
          f"GRCh38: {len(sample_set['GRCh38'])} samples")
    if retention.shared_span_mismatches.sum():
        print(f"WARNING: {retention.shared_span_mismatches.sum()} shared seqids had unequal spans")

if __name__ == "__main__":
    main()

