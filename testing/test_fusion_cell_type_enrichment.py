#!/usr/bin/env python3

import csv
import subprocess
import tempfile
import unittest
from itertools import product
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "util" / "sc" / "fusion_cell_type_enrichment.py"

# 100 distinct barcodes, none being the reverse complement of another: 20 tumor, 80 normal
BARCODES = ["AAAA" + "".join(x) + "CCCC" for x in product("ACGT", repeat=4)][:100]
TUMOR, NORMAL = BARCODES[:20], BARCODES[20:]


def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class FusionCellTypeEnrichmentTest(unittest.TestCase):

    def run_enrichment(self, fusion_to_cells, *extra_args, labels=None, expect_error=None, num_umis=1):
        if labels is None:
            labels = [(cb + "-1", "tumor") for cb in TUMOR] + [(cb + "-1", "normal") for cb in NORMAL]
        with tempfile.TemporaryDirectory() as tmpdir:
            tmpdir = Path(tmpdir)
            with open(tmpdir / "counts.tsv", "wt") as ofh:
                ofh.write("FusionName\tcell_barcode\tnum_LR\tnum_UMIs_exact\tnum_UMIs\n")
                for fusion, cells in fusion_to_cells.items():
                    for cb in cells:
                        ofh.write(f"{fusion}\t{cb}\t9\t9\t{num_umis}\n")
            with open(tmpdir / "labels.csv", "wt") as ofh:
                ofh.write('"barcode","celltype"\n')
                for cb, label in labels:
                    ofh.write(f'"{cb}","{label}"\n')
            result = subprocess.run(
                ["python3", str(SCRIPT), "--cell_fusion_counts", str(tmpdir / "counts.tsv"),
                 "--cell_labels", str(tmpdir / "labels.csv"), "--tumor_labels", "tumor",
                 "--output", str(tmpdir / "out.tsv"), *extra_args],
                capture_output=True, text=True)
            if expect_error is not None:
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expect_error, result.stderr)
                return None
            self.assertEqual(result.returncode, 0, result.stderr)
            with open(tmpdir / "out.tsv", newline="") as fh:
                return {row["FusionName"]: row for row in csv.DictReader(fh, delimiter="\t")}

    def test_enriched_vs_ubiquitous_vs_rare(self):
        rows = self.run_enrichment({
            "A--B": TUMOR[:8],
            "C--D": TUMOR[:5] + NORMAL[:20],
            "E--F": TUMOR[:3],
        })
        self.assertEqual(rows["A--B"]["tumor_enriched"], "True")
        self.assertEqual(rows["A--B"]["odds_ratio"], "inf")
        # C(20,8)/C(100,8)
        self.assertAlmostEqual(float(rows["A--B"]["p_value"]), 6.77e-07, delta=0.01e-07)
        self.assertEqual(rows["C--D"]["tumor_enriched"], "False")
        self.assertEqual(rows["C--D"]["cells_by_label"], "normal:20,tumor:5")
        self.assertEqual(rows["E--F"]["p_value"], "NA")
        self.assertEqual(rows["E--F"]["tumor_enriched"], "False")

    def test_mostly_tumor_sample_needs_more_than_fraction(self):
        # 90% of cells are tumor, so all 5 fusion cells being tumor is unremarkable
        labels = [(cb, "tumor") for cb in BARCODES[:90]] + [(cb, "normal") for cb in BARCODES[90:]]
        rows = self.run_enrichment({"A--B": BARCODES[:5]}, labels=labels)
        self.assertEqual(rows["A--B"]["frac_fusion_cells_tumor"], "1.000")
        self.assertEqual(rows["A--B"]["tumor_enriched"], "False")

    def test_revcomp_barcodes(self):
        cells = [revcomp(cb) for cb in TUMOR[:8]]
        self.run_enrichment({"A--B": cells}, expect_error="--revcomp_barcodes")
        rows = self.run_enrichment({"A--B": cells}, "--revcomp_barcodes")
        self.assertEqual(rows["A--B"]["tumor_cells_w_fusion"], "8")

    def test_no_matching_barcodes(self):
        self.run_enrichment({"A--B": ["GATTACA"]}, expect_error="no fusion cell barcodes match")

    def test_uncalled_cells_and_low_umi_cells_ignored(self):
        rows = self.run_enrichment({"A--B": TUMOR[:8] + ["GATTACA"]})
        self.assertEqual(rows["A--B"]["nontumor_cells_w_fusion"], "0")
        self.assertEqual(self.run_enrichment({"A--B": TUMOR[:8]}, "--min_UMIs", "2"), {})

    def test_exclude_labels(self):
        labels = ([(cb, "tumor") for cb in TUMOR] + [(cb, "normal") for cb in NORMAL[:70]]
                  + [(cb, "doublet") for cb in NORMAL[70:]])
        rows = self.run_enrichment({"A--B": TUMOR[:8] + NORMAL[70:]}, "--exclude_labels", "doublet", labels=labels)
        self.assertEqual(rows["A--B"]["nontumor_cells_w_fusion"], "0")

    def test_bad_labels(self):
        self.run_enrichment({"A--B": TUMOR[:8]}, "--exclude_labels", "nope", expect_error="label 'nope' not found")
        labels = [(TUMOR[0], "tumor"), (TUMOR[0] + "-1", "normal")]
        self.run_enrichment({"A--B": TUMOR[:8]}, labels=labels, expect_error="listed more than once")


if __name__ == "__main__":
    unittest.main()
