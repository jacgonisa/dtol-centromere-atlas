# Source tables copied into the repo

`zenodo_24087910_te_gene.tsv`: per-genome transposon and gene content from the centromere-atlas annotation bundles on Zenodo (doi:10.5281/zenodo.24087910): filtered EDTA v2 transposons and Helixer v0.3 genes for 325 genomes. It's a column subset of `analysis/results/annotations_zenodo/per_genome.tsv` in the kplexity repo (made by `analysis/scripts/zenodo_annotations.py`, commit 805e0d3; md5 of the full table cf2ae1938f4a69348aa599cc2b8b286a).

- `fai_bp`: total length of the bundle's chromosome-level sequences (the denominator).
- `te_bp`: **union** of all EDTA features, with overlaps merged. The atlas uses this.
- `te_bp_sum`: old-style sum of feature lengths. It counts nested features (an intact LTR element, its region and its two LTRs) more than once. It's kept only for comparison.
- `gene_bp`: union of Helixer genes, introns included.

`refresh_from_authoritative.py` sets `te_mb` = te_bp/1e6, `te_pct` = 100·te_bp/fai_bp, `gene_mb` = gene_bp/1e6 and `gene_pct` = 100·gene_bp/fai_bp. Species are matched by ToLID prefix, the same way as Piotr's satellite tables. Some bundles hold a later assembly version than the tree tip; see the list in the refresh script.
