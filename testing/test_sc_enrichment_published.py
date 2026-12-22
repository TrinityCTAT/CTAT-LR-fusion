#!/usr/bin/env python3

# Verifies that util/sc/fusion_cell_type_enrichment.py reproduces the tumor-enriched fusions published in the
# CTAT-LR-Fusion paper for the ovarian cancer and melanoma samples. See sc_enrichment_data/README.md

import csv
import subprocess
import tempfile
import unittest
from pathlib import Path


TEST_DIR = Path(__file__).resolve().parent
DATA_DIR = TEST_DIR / "sc_enrichment_data"
SCRIPT = TEST_DIR.parent / "util" / "sc" / "fusion_cell_type_enrichment.py"


class PublishedEnrichmentTest(unittest.TestCase):

    def run_script(self, sample, *args):
        with tempfile.TemporaryDirectory() as tmpdir:
            output = Path(tmpdir) / "out.tsv"
            result = subprocess.run(
                ["python3", str(SCRIPT),
                 "--cell_fusion_counts", str(DATA_DIR / f"{sample}.cell_fusion_counts.tsv.gz"),
                 "--cell_labels", str(DATA_DIR / f"{sample}.cell_labels.tsv.gz"),
                 "--output", str(output), *args],
                capture_output=True, text=True)
            if result.returncode != 0:
                return result, None
            with output.open(newline="") as fh:
                return result, list(csv.DictReader(fh, delimiter="\t"))

    def test_ovarian(self):
        published = {}
        with open(DATA_DIR / "ovarian.published.tsv", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                published.setdefault(row["sample"], {})[row["FusionName"]] = row["tumor_cells_w_fusion"]
        self.assertEqual({s: len(f) for s, f in published.items()}, {"ovarian_1": 4, "ovarian_2": 17, "ovarian_3": 2})

        for sample, expected in published.items():
            with self.subTest(sample=sample):
                # the long read barcodes are reverse complemented relative to the labels, as in the original data
                result, _ = self.run_script(sample, "--tumor_labels", "HGSOC")
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Rerun with --revcomp_barcodes", result.stderr)

                result, rows = self.run_script(sample, "--tumor_labels", "HGSOC", "--revcomp_barcodes")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual({r["FusionName"]: r["tumor_cells_w_fusion"] for r in rows
                                  if r["tumor_enriched"] == "True"}, expected)

    def test_melanoma(self):
        result, rows = self.run_script("melanoma", "--tumor_labels", "cluster_4", "cluster_7")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("-701 tumor cells and 6231 non-tumor cells", result.stderr)

        # the paper reports the fusions found in more than 1% of the tumor or normal cells, and there is only one
        over_1pct = [r for r in rows if max(float(r["frac_tumor_cells_w_fusion"]),
                                            float(r["frac_nontumor_cells_w_fusion"])) > 0.01]
        self.assertEqual([r["FusionName"] for r in over_1pct], ["NUTM2A-AS1--RP11-203L2.4"])
        self.assertEqual(over_1pct[0]["tumor_cells_w_fusion"], "265")
        self.assertEqual(over_1pct[0]["nontumor_cells_w_fusion"], "3")
        self.assertEqual(over_1pct[0]["tumor_enriched"], "True")


if __name__ == "__main__":
    unittest.main()
