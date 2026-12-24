# Source tables copied into the repo

`cap_te_classes_20261224.tsv`: Piotr's CAP TE summary (sent 24 Dec 2026, `20261224_union_bp_TE_summary.zip`, md5 d0d4e72dce430a84447dd57ef23be152). It stacks his 325 `<species_id>_CAP_TE_classes.csv` files with a `species_id` column added. `bp` is the union of intervals (overlaps merged, records contained in another dropped); `pct_of_chromosome_length` = 100·bp / chromosome length. Levels: `class` (CAP classes 1–13 are TEs, 14 likely not TEs, 15 satellites), `group` (5 TE groups), `total` (`all TEs (CAP classes 1-13)` → `te_mb` / `te_pct`). Unclassified homology hits are classed from their library names. **Source of the atlas TE values since 24 Dec 2026.**


`zenodo_24087910_te_gene.tsv`: per-genome transposon and gene content from the centromere-atlas annotation bundles on Zenodo (doi:10.5281/zenodo.24087910): filtered EDTA v2 transposons and Helixer v0.3 genes for 325 genomes. It's a column subset of `analysis/results/annotations_zenodo/per_genome.tsv` in the kplexity repo (made by `analysis/scripts/zenodo_annotations.py`, commit 805e0d3; md5 of the full table cf2ae1938f4a69348aa599cc2b8b286a).

- `fai_bp`: total length of the bundle's chromosome-level sequences (the denominator).
- `te_bp`: **union** of all EDTA features, with overlaps merged. The atlas uses this.
- `te_bp_sum`: old-style sum of feature lengths. It counts nested features (an intact LTR element, its region and its two LTRs) more than once. It's kept only for comparison.
- `gene_bp`: union of Helixer genes, introns included.

`refresh_from_authoritative.py` now takes only the gene values from this table (`te_bp` is kept for comparison with the CAP summary): `gene_mb` = gene_bp/1e6 and `gene_pct` = 100·gene_bp/fai_bp. Species are matched by ToLID prefix, the same way as Piotr's satellite tables. Every tree tip (paper_325sp_v1.1) is the bundle assembly, so IDs match exactly.
