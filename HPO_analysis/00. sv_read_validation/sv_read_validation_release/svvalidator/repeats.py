import gzip
import pickle
from pathlib import Path

import numpy as np

from .utils import normalize_chrom


REPEAT_COLUMNS = [
    "bin", "swScore", "milliDiv", "milliDel", "milliIns",
    "genoName", "genoStart", "genoEnd", "genoLeft", "strand",
    "repName", "repClass", "repFamily", "repStart", "repEnd",
    "repLeft", "id"
]


class RepeatIndex:
    """
    Per-chromosome RepeatMasker index with exact interval lookup.

    RepeatMasker genoStart/genoEnd are treated as 0-based, half-open UCSC
    coordinates. AnnotSV/SWave positions are converted before intersection.
    """

    def __init__(self):
        self.by_chrom = {}

    @classmethod
    def from_tsv(cls, path: Path, cache_path: Path = None):
        if cache_path and cache_path.exists():
            with open(cache_path, "rb") as fh:
                return pickle.load(fh)

        obj = cls()
        tmp = {}
        opener = gzip.open if str(path).endswith(".gz") else open

        with opener(path, "rt") as fh:
            header = fh.readline().rstrip("\n").lstrip("#").split("\t")
            idx = {name: i for i, name in enumerate(header)}
            needed = [
                "genoName", "genoStart", "genoEnd", "strand",
                "repName", "repClass", "repFamily"
            ]
            if not all(x in idx for x in needed):
                idx = {name: i for i, name in enumerate(REPEAT_COLUMNS)}

            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                try:
                    chrom = normalize_chrom(f[idx["genoName"]])
                    start = int(f[idx["genoStart"]])
                    end = int(f[idx["genoEnd"]])
                    rec = (
                        start, end,
                        f[idx["repName"]],
                        f[idx["repClass"]],
                        f[idx["repFamily"]],
                        f[idx["strand"]],
                    )
                except Exception:
                    continue
                tmp.setdefault(chrom, []).append(rec)

        for chrom, recs in tmp.items():
            recs.sort(key=lambda x: x[0])
            starts = np.asarray([r[0] for r in recs], dtype=np.int64)
            ends = np.asarray([r[1] for r in recs], dtype=np.int64)
            prefix_max_end = np.maximum.accumulate(ends)
            obj.by_chrom[chrom] = (starts, prefix_max_end, recs)

        if cache_path:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            with open(cache_path, "wb") as fh:
                pickle.dump(obj, fh, protocol=pickle.HIGHEST_PROTOCOL)

        return obj

    def query(self, chrom: str, start0: int, end0: int):
        chrom = normalize_chrom(chrom)
        if chrom not in self.by_chrom:
            return []

        starts, prefix_max_end, recs = self.by_chrom[chrom]
        hi = int(np.searchsorted(starts, end0, side="left"))
        if hi <= 0:
            return []

        # All records before lo have max end <= start0 and cannot overlap.
        lo = int(np.searchsorted(prefix_max_end[:hi], start0, side="right"))

        out = []
        for rec in recs[lo:hi]:
            s, e = rec[0], rec[1]
            if e > start0 and s < end0:
                out.append(rec)
        return out

    def annotate_sv(self, chrom: str, sv_start1: int, sv_end1: int, sv_type: str):
        start0 = max(0, int(sv_start1) - 1)
        end0 = max(start0 + 1, int(sv_end1))

        if str(sv_type).upper() == "INS":
            interval_start, interval_end = start0, start0 + 1
        else:
            interval_start, interval_end = start0, end0

        overlaps = self.query(chrom, interval_start, interval_end)
        interval_len = max(1, interval_end - interval_start)

        covered_segments = []
        names, classes, families = [], [], []
        for s, e, name, cls, fam, strand in overlaps:
            os = max(interval_start, s)
            oe = min(interval_end, e)
            if oe > os:
                covered_segments.append((os, oe))
                names.append(name)
                classes.append(cls)
                families.append(fam)

        covered = 0
        if covered_segments:
            covered_segments.sort()
            cs, ce = covered_segments[0]
            for s, e in covered_segments[1:]:
                if s <= ce:
                    ce = max(ce, e)
                else:
                    covered += ce - cs
                    cs, ce = s, e
            covered += ce - cs

        repeat_fraction = min(1.0, covered / interval_len)

        bp1_hits = self.query(chrom, start0, start0 + 1)
        bp2_pos0 = start0 if str(sv_type).upper() == "INS" else max(start0, end0 - 1)
        bp2_hits = self.query(chrom, bp2_pos0, bp2_pos0 + 1)

        def summarize_hits(hits):
            if not hits:
                return False, "", "", ""
            return (
                True,
                ";".join(sorted(set(h[2] for h in hits))),
                ";".join(sorted(set(h[3] for h in hits))),
                ";".join(sorted(set(h[4] for h in hits))),
            )

        bp1_rep, bp1_name, bp1_class, bp1_family = summarize_hits(bp1_hits)
        bp2_rep, bp2_name, bp2_class, bp2_family = summarize_hits(bp2_hits)

        def repeat_depth(pos0, hits):
            d = []
            for s, e, *_ in hits:
                if s <= pos0 < e:
                    d.append(min(pos0 - s + 1, e - pos0))
            return min(d) if d else 0

        return {
            "repeat_fraction": float(repeat_fraction),
            "repeat_name": ";".join(sorted(set(names))) if names else "",
            "repeat_class": ";".join(sorted(set(classes))) if classes else "",
            "repeat_family": ";".join(sorted(set(families))) if families else "",
            "bp1_repeat": bool(bp1_rep),
            "bp2_repeat": bool(bp2_rep),
            "bp1_repeat_name": bp1_name,
            "bp2_repeat_name": bp2_name,
            "bp1_repeat_class": bp1_class,
            "bp2_repeat_class": bp2_class,
            "bp1_repeat_family": bp1_family,
            "bp2_repeat_family": bp2_family,
            "bp1_repeat_depth_bp": int(repeat_depth(start0, bp1_hits)),
            "bp2_repeat_depth_bp": int(repeat_depth(bp2_pos0, bp2_hits)),
        }
