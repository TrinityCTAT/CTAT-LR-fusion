#!/usr/bin/env python3

import csv
import subprocess
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "util" / "identify_prelim_fusion_transcript_candidates.pl"


class PrelimFusionCandidatesTest(unittest.TestCase):

    def run_script(self, fusion_to_reads):
        """ fusion_to_reads: fusion name -> [(deltaA, deltaB, transcript breakpoint distance), ...] """
        with tempfile.TemporaryDirectory() as tmpdir:
            chims = Path(tmpdir) / "chims_described"
            with chims.open("wt") as ofh:
                ofh.write("#transcript\tnum_alignments\talign_descr(s)\t[chim_annot_mapping]\n")
                for fusion, reads in fusion_to_reads.items():
                    geneA, geneB = fusion.split("--")
                    for i, (deltaA, deltaB, brkpt_dist) in enumerate(reads):
                        info = [geneA, deltaA, 100, "chr1:1000", geneB, deltaB, 100 + brkpt_dist, "chr2:2000", fusion, ""]
                        ofh.write(f"{fusion}_read{i}\t2\tNA\t{';'.join(map(str, info))}\n")
            prefix = Path(tmpdir) / "out"
            result = subprocess.run(
                ["perl", str(SCRIPT), "--chims_described", str(chims), "--output_prefix", str(prefix),
                 "--max_exon_delta", "50", "--num_total_reads", "1000", "--min_FFPM", "0", "--min_num_LR", "1"],
                capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            tables = []
            for suffix in ("", ".read_support_filtered"):
                with open(f"{prefix}.preliminary_candidates_info_from_chims_described{suffix}", newline="") as fh:
                    tables.append({row["#FusionName"]: row for row in csv.DictReader(fh, delimiter="\t")})
            return tables

    def test_medians_do_not_depend_on_read_order(self):
        all_candidates, _ = self.run_script({
            "A--B": [(9, 100, 7), (1, 20, 0), (2, 3, 5)],          # odd, unsorted. 100 vs. 20: must be a numeric sort
            "C--D": [(40, 1, 1), (2, 1, 1), (10, 1, 1), (4, 1, 1)],  # even: mean of 4 and 10
            "E--F": [(6, 8, 2)],
        })
        medians = {f: (r["median_deltaA"], r["median_deltaB"], r["median_trans_brkpt_delta"]) for f, r in all_candidates.items()}
        self.assertEqual(medians, {"A--B": ("2", "20", "5"), "C--D": ("7", "1", "1"), "E--F": ("6", "8", "2")})
        self.assertEqual((all_candidates["A--B"]["min_deltaA"], all_candidates["A--B"]["min_deltaB"]), ("1", "3"))

    def test_filtering_uses_min_deltas(self):
        _, passed = self.run_script({
            "A--B": [(900, 900, 0), (900, 900, 0), (0, 0, 0)],  # high medians, but one precise read
            "C--D": [(0, 500, 0), (0, 500, 0)],                 # one side imprecise, multiple reads
            "E--F": [(0, 500, 0)],                              # one side imprecise, single read
        })
        self.assertEqual(set(passed), {"A--B", "C--D"})


if __name__ == "__main__":
    unittest.main()
