# Publishing this folder to GitHub

```bash
cd pfam-audit-github
git init -b main
git add .
git commit -m "pfam-audit v1.0.1: Pfam-group audit CLI with permutation, VIF and camera helper"
git remote add origin https://github.com/<your-account>/pfam-audit.git
git push -u origin main
```

## Linking GitHub to Zenodo (optional but recommended)

1. Zenodo → Settings → GitHub → toggle ON for the `pfam-audit` repository.
2. Create a GitHub **release** tagged `v1.0.1`.
3. Zenodo automatically mints a DOI for that release and shows it in the repository README.
4. Add the repository URL to the manuscript's Data/Code availability statement.

## Repository contents

- `pfam_audit/` — CLI package (permutation, VIF, reporting checklist)
- `reproduce/` — quick reproduction of Table S14 (L. perenne G1 T3) and the CLI demo
- `scripts/camera_limma.R` — official limma::camera helper (0.01 vs NA)
- `tests/` — smoke tests; `examples/` — synthetic dataset
