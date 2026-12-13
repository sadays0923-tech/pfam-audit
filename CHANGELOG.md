# Changelog

## 1.0.0 (2026-12-13)
- First public release.
- `pfam-audit test`: competitive permutation audit under abundance-matched and unstratified
  nulls, Benjamini-Hochberg correction, member sign consensus, and an approximate VIF-adjusted
  competitive test when a count matrix and two library groups are supplied.
- Markdown report with the six-item reporting checklist.
- Synthetic example dataset and smoke tests (`python -m unittest discover -s tests`).
- `scripts/camera_limma.R`: helper to run the standard `limma::camera` on the same inputs, so
  results can be compared with the tool's own approximation.
