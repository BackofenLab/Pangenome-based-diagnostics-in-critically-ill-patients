#!/usr/bin/env python3
"""Synthetic source compilation and coordinate-mapping fixtures."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from compile_master_gene_phenotypes import compile_master, DATABASES


HERE = Path(__file__).resolve().parent


def tsv(path, fields, records):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(records)


class TestCatalogue(unittest.TestCase):
    def fixture(self, root):
        src = root / "sources"
        src.mkdir()
        tsv(src / "ClinGen_VCEP_erepo-tabbed_pathogenecity.tsv",
            ["HGNC Gene Symbol", "Disease", "Summary of interpretation", "Assertion"],
            [("GENE1", "Condition A; Condition B", "Synthetic evidence", "Benign"),
             ("GENE1", "Condition A", "Synthetic evidence", "Pathogenic")])
        tsv(src / "DDG2P.tsv", ["Gene Symbol", "Phenotypes", "Description"],
            [("OLD2", "Condition C", "Synthetic description")])
        tsv(src / "sysndd_entity_table_tab.tsv",
            ["symbol", "disease_ontology_name", "synopsis"],
            [("GENE3", "Condition D", "Synthetic synopsis")])
        (src / "ClinGen_gene_curation_list_GRCh38.tsv").write_text(
            "# Synthetic metadata\n"
            "#Gene Symbol\tLoss phenotype OMIM ID\tTriplosensitive phenotype OMIM ID\t"
            "Haploinsufficiency Description\tTriplosensitivity Description\n"
            "GENE1\t100001\t\tNot used when an identifier exists\t\n"
            "GENE4\t\t\tSynthetic dosage description\t\n",
            encoding="utf-8",
        )
        tsv(src / "OMIM_gene_phenotype.tsv", ["Gene", "Phenotype"],
            [("AMBIG", "Condition E"), ("GENE5", "Condition F")])
        # A legacy source must not be read by the compiler.
        (src / "HGMD_merged_V1.tsv").write_text("EXCLUDED\tSynthetic condition\n")
        return src

    def test_missing_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            src = self.fixture(d)
            (src / "DDG2P.tsv").unlink()
            with self.assertRaises(FileNotFoundError):
                compile_master(src, d / "master.tsv", aggregate=True)
            self.assertFalse((d / "master.tsv").exists())

    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            src = self.fixture(d)
            master = d / "master.tsv"
            compile_master(src, master, aggregate=True)
            records = pd.read_csv(master, sep="\t", dtype=str)
            self.assertEqual(set(records.database_name), set(DATABASES.values()))
            self.assertEqual(len(records), 7)
            self.assertNotIn("EXCLUDED", set(records.Gene_name))
            self.assertIn("Condition A; Condition B; Synthetic evidence",
                          records.clinical_phenotypes.tolist())
            manifest = json.loads((d / "master.tsv.manifest.json").read_text())
            self.assertEqual(manifest["output_rows"], 7)
            self.assertTrue(manifest["aggregate_by_gene_and_source"])

            # The downstream builder also excludes HGMD from a legacy master.
            with master.open("a", encoding="utf-8") as handle:
                handle.write("EXCLUDED\tSynthetic condition\tHGMD\n")
            hgnc = d / "hgnc_complete_set.txt"
            tsv(hgnc, ["symbol", "alias_symbol", "prev_symbol", "status", "ensembl_gene_id"],
                [("GENE1", "", "", "Approved", "ENSG00000000001"),
                 ("GENE2", "AMBIG", "OLD2", "Approved", "ENSG00000000002"),
                 ("GENE3", "AMBIG", "", "Approved", "ENSG00000000003"),
                 ("GENE4", "", "", "Approved", "ENSG00000000004"),
                 ("GENE5", "", "", "Approved", "ENSG00000000005")])
            for ref in ("GRCh38", "CHM13"):
                (d / f"{ref}.fa.fai").write_text(
                    "".join(f"chr{i}\t1000000\t0\t0\t0\n" for i in range(1, 23)))
                lines = []
                for i in range(1, 23):
                    if ref == "CHM13" and i == 5:
                        # Keep a canonical annotation on the chromosome but no match for GENE5.
                        sid = "ENSG00000000099"
                        symbol = "OTHER5"
                    else:
                        sid = f"ENSG{i:011d}"
                        symbol = f"GENE{i}"
                    start = 1001 if ref == "GRCh38" else 2001
                    end = start + 999
                    lines.append(
                        f'chr{i}\tsynthetic\tgene\t{start}\t{end}\t.\t+\t.\t'
                        f'gene_id "{sid}.1"; gene_name "{symbol}"; gene_type "protein_coding";\n'
                    )
                (d / f"{ref}.gtf").write_text("".join(lines))
            out = d / "catalogue"
            subprocess.run(
                [sys.executable, str(HERE / "build_disease_gene_catalogue.py"),
                 "--input", str(master), "--grch38", str(d / "GRCh38.gtf"),
                 "--chm13", str(d / "CHM13.gtf"), "--grch38-fai", str(d / "GRCh38.fa.fai"),
                 "--chm13-fai", str(d / "CHM13.fa.fai"), "--hgnc", str(hgnc), "--out", str(out)],
                check=True,
            )
            run = json.loads((out / "run_manifest.json").read_text())
            self.assertEqual(run["summary"]["cleanup"]["excluded_HGMD"], 1)
            self.assertEqual(run["summary"]["paired_autosomal_stable_ids"], 4)
            self.assertEqual(run["summary"]["mapping_status"]["identifier_ambiguous"], 1)
            self.assertEqual(run["summary"]["mapping_status"]["GRCh38_only"], 1)
            self.assertEqual(run["inputs"]["hgnc"]["filename"], hgnc.name)
            audit = pd.read_csv(out / "03_mapping_audit/gene_mapping_audit.tsv", sep="\t")
            self.assertEqual(audit.loc[audit.original_gene == "OLD2", "resolved_symbol"].iloc[0], "GENE2")
            genes = pd.read_csv(out / "04_database/master_disease_gene_coordinates.tsv", sep="\t")
            self.assertEqual(int(genes.loc[genes.gene_symbol == "GENE1", "GRCh38_start0"].iloc[0]), 1000)
            for ref in ("GRCh38", "CHM13"):
                bed = pd.read_csv(out / f"05_bed/{ref}.paired_autosomes.bed", sep="\t", header=None)
                self.assertEqual(len(bed), 4)


if __name__ == "__main__":
    unittest.main()
