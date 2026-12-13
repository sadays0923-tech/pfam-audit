# Reproducing manuscript values

This folder contains two minimal reproducibility checks that run against the Zenodo
archive (`Zenodo_Grass_Family_Audit.zip`) without any additional downloads.

## 1. Reproduce Table S14, L. perenne G1 T3

```bash
# after unzipping Zenodo_Grass_Family_Audit.zip into $DATA
Rscript reproduce_S14_Lp_G1_T3.R $DATA reproduced_S14.csv
diff <(cut -d, -f2- reproduced_S14.csv) <(cut -d, -f2- expected_S14_Lp_G1_T3.csv)
```

Expected: identical `NGenes`, `Direction`, and `FDR` columns for both `inter.gene.cor`
settings (small numerical differences may appear in `PValue` across limma builds).
The contrast shows the manuscript's point directly: ARF and SAUR are significant at the
package default (FDR 0.00995 both), whereas neither survives with
`inter.gene.cor = NA` (FDR 0.54 and 0.54).

## 2. Reproduce the permutation/VIF family table with the CLI

```bash
pfam-audit test \
  --counts $DATA/data_Lper/counts/gene_counts_G1.csv \
  --de $DATA/data_Lper/deseq2/deseq2_G1.csv \
  --families $DATA/data_Lper/pfam/Lper_family_assignment.csv \
  --out cli_out --permutations 2000 \
  --group-a $(head -1 $DATA/data_Lper/counts/gene_counts_G1.csv | cut -d, -f2-4) \
  --group-b $(head -1 $DATA/data_Lper/counts/gene_counts_G1.csv | cut -d, -f5-7)
```

Expected: the `ARF` row has a positive `mean_log2FC` (~0.39), `sign_consensus` ~0.68,
and a VIF above 3; `SAUR` has a negative mean and similar VIF. The CLI covers the
permutation and VIF components only; the official limma::camera values come from the R
script above.
