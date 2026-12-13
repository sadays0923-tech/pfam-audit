# pfam-audit

A small, dependency-light command-line tool for auditing **Pfam-defined gene-group
inference** in plant RNA-seq data. It implements the downstream audit procedure used in
Wu, Xu & Han (2026) *"The procedure transfers, q values do not"*:

1. load a gene-level count matrix and a DE table;
2. restrict to Pfam families with at least `--min-members` expressed members;
3. run a competitive permutation test under two nulls (unstratified and abundance-matched);
4. run an approximate correlation-aware VIF test;
5. emit a tidy CSV plus a Markdown report with the six-item reporting checklist.

Official `limma::camera` is **not** implemented in the package; the companion script
`scripts/camera_limma.R` runs it under both `inter.gene.cor = 0.01` and `NA` (plus a
synthetic positive control) for side-by-side comparison.

## Install

```bash
pip install .
pfam-audit --help
```

No R, no HMMER and no network access are required for the audit itself. Family assignments
are supplied as a two-column CSV (`gene_id`, `family`); HMMER-based assignment is outside the
scope of this release.

## Quick start

```bash
pfam-audit test \
  --counts examples/counts.csv \
  --de examples/de.csv \
  --families examples/families.csv \
  --out results/
```

Inputs
- `counts.csv`: rows = genes, columns = libraries, first column = gene_id
- `de.csv`: columns `gene_id`, `log2FC`, `baseMean` (optionally `padj`)
- `families.csv`: columns `gene_id`, `family`

Outputs
- `results/pfam_audit_cells.csv`: one row per family with family mean, permutation P/q,
  VIF, VIF-adjusted P/q and member sign consensus
- `results/pfam_audit_report.md`: the audit summary plus the six reporting items

## What the tool does and does not claim

- The permutation test is a **competitive** gene-sampling test; a non-significant q value
  does not mean that the group is unchanged, only that it is not distinguishable from the
  expressed background at the chosen specification.
- The VIF test is an **approximate** correlation-aware sensitivity analysis using
  `VIF = max(1, 1 + (n-1) rho_bar)`; it is not a full covariance model and is reported as
  an exploratory bound.

## Reproducing manuscript values

`reproduce/` contains a script that reproduces Table S14 for one contrast
(`reproduce_S14_Lp_G1_T3.R`) together with its expected output, and a README describing the
commands. The Zenodo archive additionally ships a self-contained synthetic example
(`example/run_example.sh`) that runs in a few seconds.

## License

MIT (code). Data derived from public BioProjects retain their original licenses.
