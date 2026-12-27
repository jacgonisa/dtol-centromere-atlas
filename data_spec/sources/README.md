# Source tables copied into the repo

`cap_te_classes_20261224.tsv`: Piotr's CAP TE summary (sent 24 Dec 2026, `20261224_union_bp_TE_summary.zip`, md5 d0d4e72dce430a84447dd57ef23be152). It stacks his 325 `<species_id>_CAP_TE_classes.csv` files with a `species_id` column added. `bp` is the union of intervals (overlaps merged, records contained in another dropped); `pct_of_chromosome_length` = 100·bp / chromosome length. Levels: `class` (CAP classes 1–13 are TEs, 14 likely not TEs, 15 satellites), `group` (5 TE groups), `total` (`all TEs (CAP classes 1-13)` → `te_mb` / `te_pct`). Unclassified homology hits are classed from their library names. **Source of the atlas TE values since 24 Dec 2026.**


`zenodo_25415517_te_gene.tsv`: the same columns as the table below, from the annotation bundles in Zenodo record 25415517 (concept doi:10.5281/zenodo.24087909) after Piotr re-uploaded `data_bundles_annotations.tar.gz` on 26 Dec 2026 (md5 4a0f87457c56862cc096929964ffc1db, 10,952,949,779 bytes; the 19 Dec upload was identical to record 24087910's). The new archive fills in chromosomes whose annotations were missing. It was made with `bundle_union.py` here (same union rules as the kplexity script), and the table's md5 is fa5fdd6919c2b21824f670cd615becad. Compared with the 24087910 table, only 8 genomes change:
- TEs: ilEmmMono1.1, ipIsoGram3.1, iyNomFabr1.1.
- Genes: bGalGal1.GRCg7b, bTaeGut1.4, ipIsoGram3.1, iyNomFabr1.1, mDicBic1.1, mEleMax1.1, qqMetBour1.1.

Chromosome lengths and assembly names are unchanged. Every sequence now has TE features. Every sequence has genes except four small ones of 0.04–2.3 Mb: bLagMut1.1 chr_36, idProAzur1.1 chr_Y, ilWatBina1.1 chr_31 and mLemCat1.1 chr_27. Piotr's CAP "all TEs" totals are never above this table's `te_bp`. **Source of the atlas gene values since 27 Dec 2026.**

`zenodo_24087910_te_gene.tsv` (superseded, kept for provenance): per-genome transposon and gene content from the centromere-atlas annotation bundles on Zenodo (doi:10.5281/zenodo.24087910): filtered EDTA v2 transposons and Helixer v0.3 genes for 325 genomes. It's a column subset of `analysis/results/annotations_zenodo/per_genome.tsv` in the kplexity repo (made by `analysis/scripts/zenodo_annotations.py`, commit 805e0d3; md5 of the full table cf2ae1938f4a69348aa599cc2b8b286a).

- `fai_bp`: total length of the bundle's chromosome-level sequences (the denominator).
- `te_bp`: **union** of all EDTA features, with overlaps merged. The atlas uses this.
- `te_bp_sum`: old-style sum of feature lengths. It counts nested features (an intact LTR element, its region and its two LTRs) more than once. It's kept only for comparison.
- `gene_bp`: union of Helixer genes, introns included.

`refresh_from_authoritative.py` takes only the gene values from the current table (`zenodo_25415517_te_gene.tsv`) (`te_bp` is kept for comparison with the CAP summary): `gene_mb` = gene_bp/1e6 and `gene_pct` = 100·gene_bp/fai_bp. Species are matched by ToLID prefix, the same way as Piotr's satellite tables. Every tree tip (paper_325sp_v1.1) is the bundle assembly, so IDs match exactly.
