#!/usr/bin/env python3
"""Construct a compatible SAM header for concatenating unaligned ONT BAMs."""

import argparse
import subprocess
from pathlib import Path


def record_fields(line):
    return dict(field.split(":", 1) for field in line.split("\t")[1:])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bam_list", type=Path)
    parser.add_argument("output_header", type=Path)
    args = parser.parse_args()

    bams = args.bam_list.read_text().splitlines()
    if not bams:
        raise SystemExit("No input BAM files.")

    hd = "@HD\tVN:1.6\tSO:unknown"
    sequence_dictionary = None
    groups = {}
    programs = {}
    comments = {}
    for bam in bams:
        header = subprocess.check_output(
            ["samtools", "view", "-H", "--no-PG", bam], text=True
        ).splitlines()
        sq = [line for line in header if line.startswith("@SQ\t")]
        if sequence_dictionary is None:
            sequence_dictionary = sq
        elif sequence_dictionary != sq:
            raise SystemExit(f"Incompatible sequence dictionaries: {bam}")
        for line in header:
            tag = line.split("\t", 1)[0]
            if tag in ("@RG", "@PG"):
                fields = record_fields(line)
                key = fields.get("ID")
                if not key:
                    raise SystemExit(f"Missing {tag} ID: {bam}")
                records = groups if tag == "@RG" else programs
                if key in records and record_fields(records[key]) != fields:
                    raise SystemExit(f"Conflicting {tag} ID {key}: {bam}")
                records.setdefault(key, line)
            elif tag == "@CO":
                comments.setdefault(line, None)

    lines = [hd, *(sequence_dictionary or []), *groups.values(),
             *programs.values(), *comments]
    args.output_header.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
