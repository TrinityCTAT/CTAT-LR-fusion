# Single-cell tumor enrichment test data

Used by `../test_sc_enrichment_published.py` to verify that `util/sc/fusion_cell_type_enrichment.py` reproduces the
tumor-enriched fusions reported in the CTAT-LR-Fusion paper (Qin et al., Genome Research 2025).

Derived from the processed result tables that are public at https://github.com/broadinstitute/CTAT-LRF-Paper
(`4.SingleCellFusions`): `ovarian_1`, `ovarian_2`, `ovarian_3` are the HGSOC tumor samples, `melanoma` is the melanoma sample.

- `*.cell_labels.tsv.gz` : every labeled cell, with its cell type (ovarian) or cluster (melanoma; tumor = clusters 4 and 7)
- `*.cell_fusion_counts.tsv.gz` : which cells have which fusions, in the `fusion_cell_umi_summary.py` output format
- `ovarian.published.tsv` : the published tumor-enriched fusions and their tumor cell counts

There are no reads, sequences, read names, UMIs, breakpoints, or expression values here. Each cell barcode was replaced
by a random one, with no mapping kept, and rows are sorted by the random barcodes. The read and UMI counts are
placeholders set to 1. Only fusions found in at least 5 labeled cells are included.
Do not add read-level data from these samples: it is controlled access.
