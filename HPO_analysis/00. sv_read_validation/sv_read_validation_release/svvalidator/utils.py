import math
import re
import numpy as np


def clip01(x):
    if x is None or not np.isfinite(x):
        return 0.0
    return float(min(1.0, max(0.0, x)))


def median_or_nan(values):
    vals = [float(v) for v in values if v is not None and np.isfinite(v)]
    return float(np.median(vals)) if vals else np.nan


def mad(values):
    vals = np.asarray(
        [float(v) for v in values if v is not None and np.isfinite(v)],
        dtype=float,
    )
    if len(vals) == 0:
        return np.nan
    med = np.median(vals)
    return float(np.median(np.abs(vals - med)))


def normalize_chrom(chrom):
    s = str(chrom)
    if s.startswith("chr"):
        return s
    if s in {"X", "Y", "M", "MT"} or s.isdigit():
        return "chr" + ("M" if s == "MT" else s)
    return s


def genotype_is_alt(gt):
    if gt is None:
        return False
    s = str(gt).strip()
    if not s or s == ".":
        return False
    alleles = re.split(r"[|/]", s.split(":")[0])
    return any(a not in {"0", ".", ""} for a in alleles)


def strand_balance(strands):
    if not strands:
        return np.nan
    plus = sum(1 for s in strands if s == "+")
    minus = sum(1 for s in strands if s == "-")
    total = plus + minus
    if total == 0:
        return np.nan
    return float(2 * min(plus, minus) / total)


def exp_consistency(mad_value, scale):
    if mad_value is None or not np.isfinite(mad_value):
        return 0.0
    scale = max(float(scale), 1e-6)
    return float(math.exp(-float(mad_value) / scale))
