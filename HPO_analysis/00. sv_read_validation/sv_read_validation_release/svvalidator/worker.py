from pathlib import Path
from .evidence import analyze_sv_in_bam


def analyze_sample_task(task):
    sample, bam_path, sv_records, kwargs = task
    sample_rows = []
    read_rows = []

    for sv in sv_records:
        carriers = set(
            x for x in str(sv.get("caller_carriers", "")).split(",") if x
        )
        row, reads = analyze_sv_in_bam(
            Path(bam_path),
            sample,
            sv,
            sample in carriers,
            **kwargs,
        )
        sample_rows.append(row)
        read_rows.extend(reads)

    return sample_rows, read_rows
