#!/usr/bin/env python3

# Identifies fusions enriched in tumor cells (or any other cell type of interest) from single-cell ctat-LR-fusion results.
#
# Inputs:
#   --cell_fusion_counts   {prefix}.cell_fusion_counts.tsv from fusion_cell_umi_summary.py (or the WDL sc_cell_fusion_counts output)
#   --cell_labels          table of ALL called cells with a barcode and a label (cell type, cluster, ...), INCLUDING
#                          the cells without fusions, since these define the background.
#
# For each fusion, cells are counted by presence/absence of the fusion among tumor and non-tumor cells, and tested
# for tumor enrichment with a one-sided Fisher's exact test. Benjamini-Hochberg FDRs are computed across those fusions
# found in at least --min_cells labeled cells (tumor or not); other fusions are reported with p_value and FDR as NA.
#
# A fusion is called tumor_enriched if:
#    - found in at least --min_cells tumor cells
#    - at least --min_frac_tumor of the cells having the fusion are tumor cells
#    - FDR <= --max_FDR
# (the first two are the criteria used for the HGSOC samples in the CTAT-LR-Fusion paper)

import sys
import csv
import gzip
import re
import argparse
import logging
from math import lgamma, exp, inf
from collections import defaultdict, Counter

logging.basicConfig(stream=sys.stderr, level=logging.INFO)
logger = logging.getLogger(__name__)

csv.field_size_limit(sys.maxsize)

# below this fraction of fusion-containing cell barcodes found among the labeled cells, warn.
LOW_BARCODE_MATCH_FRAC = 0.1


def main():

    parser = argparse.ArgumentParser(
        description="identify tumor cell-enriched fusions from single-cell ctat-LR-fusion results",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--cell_fusion_counts", type=str, required=True,
                        help="cell_fusion_counts.tsv(.gz) from fusion_cell_umi_summary.py")
    parser.add_argument("--cell_labels", type=str, required=True,
                        help="tab- or comma-delimited table (optionally .gz) with a header, listing ALL cells with their labels, including cells without fusions")
    parser.add_argument("--tumor_labels", type=str, required=True, nargs="+",
                        help="label(s) that designate the tumor cells, eg. HGSOC, or cluster ids: 4 7")
    parser.add_argument("--output", type=str, required=True, help="output tsv filename")
    parser.add_argument("--barcode_col", type=str, default=None, help="cell barcode column name in --cell_labels (default: first column)")
    parser.add_argument("--label_col", type=str, default=None, help="label column name in --cell_labels (default: second column)")
    parser.add_argument("--exclude_labels", type=str, nargs="+", default=[],
                        help="label(s) of cells to leave out entirely, eg. uncertain, doublet")
    parser.add_argument("--revcomp_barcodes", action="store_true",
                        help="reverse complement the --cell_fusion_counts barcodes before matching them to --cell_labels")
    parser.add_argument("--min_UMIs", type=int, default=1, help="min num_UMIs for a cell to count as having the fusion")
    parser.add_argument("--min_cells", type=int, default=5, help="min tumor cells having the fusion")
    parser.add_argument("--min_frac_tumor", type=float, default=0.8, help="min fraction of the cells having the fusion that are tumor cells")
    parser.add_argument("--max_FDR", type=float, default=0.05, help="max FDR")
    args = parser.parse_args()

    cell_to_label = parse_cell_labels(args.cell_labels, args.barcode_col, args.label_col)

    label_counts = Counter(cell_to_label.values())
    for label in args.tumor_labels + args.exclude_labels:
        if label not in label_counts:
            raise RuntimeError("Error, label '{}' not found in {}. Labels: {}".format(
                label, args.cell_labels, ", ".join(sorted(label_counts))))
    if set(args.tumor_labels) & set(args.exclude_labels):
        raise RuntimeError("Error, --tumor_labels and --exclude_labels overlap")

    key_header, fusion_to_cells = parse_cell_fusion_counts(args.cell_fusion_counts, args.min_UMIs)

    if args.revcomp_barcodes:
        fusion_to_cells = {key: {revcomp(cb) for cb in cells} for key, cells in fusion_to_cells.items()}

    check_barcode_matches(fusion_to_cells, cell_to_label, args.revcomp_barcodes)

    cell_to_label = {cb: label for cb, label in cell_to_label.items() if label not in args.exclude_labels}
    tumor_cells = {cb for cb, label in cell_to_label.items() if label in args.tumor_labels}
    num_tumor = len(tumor_cells)
    num_normal = len(cell_to_label) - num_tumor
    if num_normal == 0:
        raise RuntimeError("Error, no non-tumor cells to compare to")
    logger.info("-{} tumor cells and {} non-tumor cells".format(num_tumor, num_normal))

    results = []
    for key, cells in fusion_to_cells.items():
        cells = cells & cell_to_label.keys()
        if not cells:
            continue
        tumor_w_fusion = len(cells & tumor_cells)
        normal_w_fusion = len(cells) - tumor_w_fusion
        label_breakdown = Counter(cell_to_label[cb] for cb in cells)
        results.append({
            "key": key,
            "tumor": tumor_w_fusion,
            "normal": normal_w_fusion,
            "frac_tumor": tumor_w_fusion / len(cells),
            "odds_ratio": odds_ratio(tumor_w_fusion, num_tumor, normal_w_fusion, num_normal),
            # filtering on the total is independent of how the cells split into tumor and non-tumor
            "p": (fisher_exact_greater(tumor_w_fusion, num_tumor, normal_w_fusion, num_normal)
                  if len(cells) >= args.min_cells else None),
            "breakdown": ",".join("{}:{}".format(label, n) for label, n in
                                  sorted(label_breakdown.items(), key=lambda x: (-x[1], x[0]))),
        })

    tested = [r for r in results if r["p"] is not None]
    for r, fdr in zip(tested, benjamini_hochberg([r["p"] for r in tested])):
        r["fdr"] = fdr

    for r in results:
        r["enriched"] = (r["p"] is not None
                         and r["tumor"] >= args.min_cells
                         and r["frac_tumor"] >= args.min_frac_tumor
                         and r["fdr"] <= args.max_FDR)

    results.sort(key=lambda r: (not r["enriched"], r["p"] if r["p"] is not None else 2, -r["tumor"], r["key"]))

    with open(args.output, "wt") as ofh:
        print("\t".join(key_header + ["tumor_cells_w_fusion", "nontumor_cells_w_fusion",
                                      "frac_tumor_cells_w_fusion", "frac_nontumor_cells_w_fusion",
                                      "frac_fusion_cells_tumor", "odds_ratio", "p_value", "FDR",
                                      "tumor_enriched", "cells_by_label"]), file=ofh)
        for r in results:
            print("\t".join(list(r["key"]) + [
                str(r["tumor"]), str(r["normal"]),
                "{:.4g}".format(r["tumor"] / num_tumor), "{:.4g}".format(r["normal"] / num_normal),
                "{:.3f}".format(r["frac_tumor"]), "{:.4g}".format(r["odds_ratio"]),
                "NA" if r["p"] is None else "{:.3g}".format(r["p"]),
                "NA" if r["p"] is None else "{:.3g}".format(r["fdr"]),
                str(r["enriched"]), r["breakdown"]]), file=ofh)

    logger.info("-done. {} fusion entries in labeled cells, {} tested, {} tumor-enriched. Wrote {}".format(
        len(results), len(tested), sum(r["enriched"] for r in results), args.output))


def open_text(filename):
    return gzip.open(filename, "rt", newline="") if filename.endswith(".gz") else open(filename, "rt", newline="")


def normalize_barcode(barcode):
    # ctat-LR-fusion trims the cellranger '-1' suffix
    return re.sub("-1$", "", barcode)


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def parse_cell_labels(filename, barcode_col, label_col):

    with open_text(filename) as fh:
        header_line = fh.readline()
        fh.seek(0)
        reader = csv.reader(fh, delimiter="\t" if "\t" in header_line else ",")
        header = next(reader, [])

        if len(header) < 2:
            raise RuntimeError("Error, {} must have at least two tab- or comma-delimited columns".format(filename))
        for col in (barcode_col, label_col):
            if col is not None and col not in header:
                raise RuntimeError("Error, column '{}' not found in {}. Columns: {}".format(col, filename, ", ".join(header)))

        barcode_idx = 0 if barcode_col is None else header.index(barcode_col)
        label_idx = 1 if label_col is None else header.index(label_col)
        if barcode_idx == label_idx:
            raise RuntimeError("Error, the barcode and label columns are the same: {}".format(header[label_idx]))

        cell_to_label = dict()
        for row in reader:
            if not row:
                continue
            if len(row) != len(header):
                raise RuntimeError("Error, {} line {} has {} columns but the header has {}. ".format(
                    filename, reader.line_num, len(row), len(header))
                    + "(R's write.table with row names omits their header: use row.names=FALSE or col.names=NA)")
            barcode = normalize_barcode(row[barcode_idx])
            if barcode in cell_to_label:
                raise RuntimeError("Error, cell barcode {} is listed more than once in {}. Run each sample separately.".format(
                    barcode, filename))
            cell_to_label[barcode] = row[label_idx]

    return cell_to_label


def parse_cell_fusion_counts(filename, min_umis):
    """ returns key column names, and dict: key -> set of cell barcodes """

    fusion_to_cells = defaultdict(set)

    with open_text(filename) as fh:
        reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        for col in ("FusionName", "cell_barcode", "num_UMIs"):
            if col not in header:
                raise RuntimeError("Error, missing column {} in {}. Use the cell_fusion_counts.tsv from fusion_cell_umi_summary.py".format(
                    col, filename))
        # the fusion, plus breakpoint columns if generated using --by_breakpoint
        barcode_idx = header.index("cell_barcode")
        umis_idx = header.index("num_UMIs")

        for row in reader:
            if int(row[umis_idx]) >= min_umis:
                fusion_to_cells[tuple(row[:barcode_idx])].add(normalize_barcode(row[barcode_idx]))

    return header[:barcode_idx], fusion_to_cells


def check_barcode_matches(fusion_to_cells, cell_to_label, is_revcomp):

    fusion_cells = set().union(*fusion_to_cells.values())
    if not fusion_cells:
        logger.warning("-no cells with fusions to evaluate")
        return

    num_match = len(fusion_cells & cell_to_label.keys())
    num_match_rc = len({revcomp(cb) for cb in fusion_cells} & cell_to_label.keys())

    logger.info("-{} of {} cell barcodes with fusions are among the {} labeled cells".format(
        num_match, len(fusion_cells), len(cell_to_label)))

    if num_match_rc > num_match:
        raise RuntimeError(
            "Error, more barcodes match --cell_labels in the opposite orientation ({} vs. {}). {} --revcomp_barcodes".format(
                num_match_rc, num_match, "Remove" if is_revcomp else "Rerun with"))
    if num_match == 0:
        raise RuntimeError("Error, no fusion cell barcodes match --cell_labels in either orientation, eg. {} vs. {}".format(
            min(fusion_cells), min(cell_to_label)))
    if num_match / len(fusion_cells) < LOW_BARCODE_MATCH_FRAC:
        logger.warning("-few of the barcodes with fusions are labeled cells. Barcodes of uncalled cells are expected, but do verify the sample and barcode format match")


def odds_ratio(tumor_w, num_tumor, normal_w, num_normal):
    numerator = tumor_w * (num_normal - normal_w)
    denominator = normal_w * (num_tumor - tumor_w)
    if denominator == 0:
        return inf if numerator > 0 else float("nan")
    return numerator / denominator


def fisher_exact_greater(tumor_w, num_tumor, normal_w, num_normal):
    """ one-sided Fisher's exact test: P(at least tumor_w of the cells with the fusion are tumor cells) """

    def log_choose(n, k):
        return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)

    num_w = tumor_w + normal_w
    log_denominator = log_choose(num_tumor + num_normal, num_w)
    return min(1.0, sum(exp(log_choose(num_tumor, k) + log_choose(num_normal, num_w - k) - log_denominator)
                        for k in range(max(tumor_w, num_w - num_normal), min(num_tumor, num_w) + 1)))


def benjamini_hochberg(pvals):

    fdrs = [None] * len(pvals)
    running_min = 1.0
    for rank, i in sorted(enumerate(sorted(range(len(pvals)), key=lambda i: pvals[i]), 1), reverse=True):
        running_min = min(running_min, pvals[i] * len(pvals) / rank)
        fdrs[i] = running_min
    return fdrs


if __name__ == "__main__":
    main()
