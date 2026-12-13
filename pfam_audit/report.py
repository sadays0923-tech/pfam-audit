"""Markdown report with the six-item reporting checklist."""
from __future__ import annotations

import pandas as pd

CHECKLIST = [
    ("Genotype and stage", "Name every genotype and stress stage; do not generalise across them."),
    ("Member count and domain retention", "Report n entering the test at the chosen coverage, and retention across thresholds."),
    ("Direction and member consensus", "Report the family mean together with the share of members sharing its sign."),
    ("Test paradigm, null model, BH scope", "State competitive vs self-contained, the null construction, and where BH was applied."),
    ("Statistical power boundary", "Interpret non-significant calls against the power available at that family size."),
    ("Generalisation scope", "Report direction across all assayed genotypes before claiming a family-level effect."),
]


def write_report(path, cells: pd.DataFrame, params: dict) -> None:
    lines = ["# pfam-audit report", ""]
    lines.append("## Run parameters")
    for k, v in params.items():
        lines.append(f"- **{k}**: {v}")
    lines += ["", "## Family-level results", ""]
    cols = [c for c in ["family", "n", "mean_log2FC", "P_matched", "q_matched",
                        "P_unstratified", "q_unstratified", "VIF", "P_vif", "q_vif",
                        "sign_consensus"] if c in cells.columns]
    lines.append("| " + " | ".join(cols) + " |")
    lines.append("|" + "|".join(["---"] * len(cols)) + "|")
    for _, r in cells.sort_values(cols[0]).iterrows():
        vals = []
        for c in cols:
            v = r[c]
            vals.append(f"{v:.3g}" if isinstance(v, float) else str(v))
        lines.append("| " + " | ".join(vals) + " |")
    lines += ["", "## Reporting checklist", ""]
    for i, (item, text) in enumerate(CHECKLIST, 1):
        lines.append(f"{i}. **{item}** — {text}")
    lines += ["", "## Interpretation boundary", "",
              "Permutation P values are competitive gene-sampling tests. A non-significant q value",
              "does not mean the group is unchanged; it means the group is not distinguishable from",
              "the expressed background at this specification. The VIF test is an approximate",
              "correlation-aware sensitivity analysis, not a full covariance model.",
              ""]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
