#!/usr/bin/env python3
"""Synthetic interval and reciprocal-chain tests."""
import tempfile
import unittest
from pathlib import Path
import numpy as np
from analyze_roh import (
    CHROMS, bp, intersect, merge, unique_mask, build_map,
    project_hs, map_h_to_c, map_c_to_h, sample_key,
)


class TestConcordance(unittest.TestCase):
    def test_intervals(self):
        self.assertEqual(merge([[0, 5], [3, 10], [12, 14]]).tolist(), [[0, 10], [12, 14]])
        self.assertEqual(intersect(np.array([[0, 10], [12, 14]]), np.array([[3, 13]])).tolist(), [[3, 10], [12, 13]])
        self.assertEqual(unique_mask(np.array([0, 5]), np.array([10, 15])).tolist(), [[0, 5], [10, 15]])

    def test_reverse_mapping(self):
        self.assertEqual(map_h_to_c(10, 20, -1, 100), (80, 90))
        self.assertEqual(map_c_to_h(80, 90, -1, 100), (10, 20))

    def test_chain_reciprocity(self):
        # Synthetic blocks with native chromosome 1 lengths for build validation.
        h = 248956422
        c = 248387328
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            f = d / "forward.chain"
            r = d / "reverse.chain"
            f.write_text(
                f"chain 100 chr1 {h} + 0 100 chr1 {c} + 100 200 1\n100\n\n"
                f"chain 100 chr1 {h} + 200 300 chr1 {c} - {c-400} {c-300} 2\n100\n"
            )
            r.write_text(
                f"chain 100 chr1 {c} + 100 200 chr1 {h} + 0 100 1\n100\n\n"
                f"chain 100 chr1 {c} + 300 400 chr1 {h} - {h-300} {h-200} 2\n100\n"
            )
            maps, sizes, mapped = build_map(f, r, d)
            self.assertEqual(mapped, 200)
            self.assertEqual(sizes["GRCh38"]["chr1"], h)
            mask = {chrom: np.empty((0, 2), dtype=np.int64) for chrom in CHROMS}
            mask["chr1"] = np.array([[110, 150], [310, 340]])
            self.assertEqual(project_hs(mask, maps)["chr1"].tolist(), [[10, 50], [260, 290]])
            self.assertEqual(bp(project_hs(mask, maps)["chr1"]), 70)

    def test_sample_ordering(self):
        self.assertEqual(sorted(["SAMPLE_002", "SAMPLE_001"], key=sample_key), ["SAMPLE_001", "SAMPLE_002"])
        self.assertEqual(sorted(["STUDY-F10-1", "STUDY-F2-1"], key=sample_key), ["STUDY-F2-1", "STUDY-F10-1"])


if __name__ == "__main__":
    unittest.main()
