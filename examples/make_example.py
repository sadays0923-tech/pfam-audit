# -*- coding: utf-8 -*-
"""Generate a small synthetic example dataset for the pfam-audit release."""
import numpy as np
import pandas as pd
from pathlib import Path

rng = np.random.default_rng(7)
EX = Path(__file__).resolve().parent
EX.mkdir(parents=True, exist_ok=True)

n_genes, n_lib = 400, 6
libs = [f"ctrl_{i}" for i in range(1, 4)] + [f"case_{i}" for i in range(1, 4)]
base = rng.lognormal(mean=6.0, sigma=0.8, size=n_genes).astype(int) + 10
counts = np.zeros((n_genes, n_lib), dtype=int)
for j in range(n_lib):
    counts[:, j] = rng.negative_binomial(10, 10 / (10 + base))

fams = {}
for name, idx in (("SAUR", range(0, 14)), ("PP2C", range(14, 27)), ("NULLFAM", range(27, 40))):
    for i in idx:
        fams[f"gene_{i:04d}"] = name

# effect: SAUR down, PP2C up, NULLFAM unchanged (3 case libraries)
counts[list(range(0, 14)), 3:] = (counts[list(range(0, 14)), 3:] * 0.5).astype(int)
counts[list(range(14, 27)), 3:] = (counts[list(range(14, 27)), 3:] * 2.0).astype(int)

genes = [f"gene_{i:04d}" for i in range(n_genes)]
cdf = pd.DataFrame(counts, index=genes, columns=libs)
cdf.index.name = "gene_id"
cdf.to_csv(EX / "counts.csv")

cpm = cdf.div(cdf.sum(axis=0), axis=1) * 1e6
logcpm = np.log2(cpm + 1)
lfc = logcpm[libs[3:]].mean(axis=1) - logcpm[libs[:3]].mean(axis=1)
de = pd.DataFrame({"gene_id": genes, "log2FC": lfc.values,
                   "baseMean": cpm.mean(axis=1).values})
de.to_csv(EX / "de.csv", index=False)

pd.DataFrame({"gene_id": list(fams.keys()), "family": list(fams.values())}).to_csv(
    EX / "families.csv", index=False)
print("examples written:", sorted(p.name for p in EX.glob("*.csv")))
