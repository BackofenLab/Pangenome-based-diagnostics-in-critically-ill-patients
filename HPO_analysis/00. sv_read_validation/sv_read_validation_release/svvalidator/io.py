from pathlib import Path
import pandas as pd

from .utils import genotype_is_alt, normalize_chrom


REQUIRED_SV_COLS = {
    "AnnotSV_ID", "SV_chrom", "SV_start", "SV_end", "SV_length",
    "SV_type", "Samples_ID"
}


def load_sv_table(path: Path, sample_ids):
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)

    missing = REQUIRED_SV_COLS - set(df.columns)
    if missing:
        raise ValueError(f"SV TSV is missing required columns: {sorted(missing)}")

    sample_cols = [
        c for c in df.columns
        if c in sample_ids
    ]

    df["SV_start"] = pd.to_numeric(df["SV_start"], errors="coerce")
    df["SV_end"] = pd.to_numeric(df["SV_end"], errors="coerce")
    df["SV_length"] = pd.to_numeric(df["SV_length"], errors="coerce")
    df["SV_chrom"] = df["SV_chrom"].map(normalize_chrom)
    df["SV_type"] = df["SV_type"].astype(str).str.upper()

    df = df.dropna(subset=["SV_start", "SV_end", "SV_length"]).copy()
    df["SV_start"] = df["SV_start"].astype(int)
    df["SV_end"] = df["SV_end"].astype(int)
    df["SV_length"] = df["SV_length"].abs().astype(int)

    def caller_carriers(row):
        carriers = set()
        raw = str(row.get("Samples_ID", "") or "")
        for x in raw.split(","):
            x = x.strip()
            if x and x != "nan":
                carriers.add(x)
        for s in sample_cols:
            if genotype_is_alt(row.get(s)):
                carriers.add(s)
        return ",".join(sorted(carriers))

    df["caller_carriers"] = df.apply(caller_carriers, axis=1)

    key_cols = [
        "AnnotSV_ID", "SV_chrom", "SV_start", "SV_end",
        "SV_type", "SV_length"
    ]
    unique = (
        df.sort_values(key_cols)
        .drop_duplicates(key_cols, keep="first")
        .reset_index(drop=True)
    )

    unique["sv_uid"] = [
        f"{r.AnnotSV_ID}|{r.SV_chrom}:{r.SV_start}-{r.SV_end}|"
        f"{r.SV_type}|{r.SV_length}"
        for r in unique.itertuples(index=False)
    ]
    return unique, sample_cols


def discover_bams(bam_root: Path, bam_suffix: str):
    bams = {}
    for p in sorted(bam_root.glob(f"*/*{bam_suffix}")):
        sample = p.parent.name
        expected = p.parent / f"{sample}{bam_suffix}"
        if p == expected:
            bams[sample] = p
    return bams


def check_inputs(sv_path: Path, fasta: Path, repeats: Path, bam_root: Path, bam_suffix: str):
    problems = []
    if not sv_path.exists():
        problems.append(f"Missing SV TSV: {sv_path}")
    if not fasta.exists():
        problems.append(f"Missing FASTA: {fasta}")
    if not repeats.exists():
        problems.append(f"Missing repeat TSV: {repeats}")
    if not bam_root.exists():
        problems.append(f"Missing BAM root: {bam_root}")

    bams = discover_bams(bam_root, bam_suffix) if bam_root.exists() else {}
    if not bams:
        problems.append(f"No BAMs found under {bam_root}")

    for sample, bam in bams.items():
        bai1 = Path(str(bam) + ".bai")
        bai2 = bam.with_suffix(".bai")
        if not bai1.exists() and not bai2.exists():
            problems.append(f"Missing BAM index for {sample}: {bam}")

    fai = Path(str(fasta) + ".fai")
    if fasta.exists() and not fai.exists():
        problems.append(f"Missing FASTA index: {fai}")

    return problems, bams
