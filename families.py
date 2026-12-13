"""Family-set handling."""
from __future__ import annotations

import pandas as pd


def family_sets(families: pd.DataFrame, de_genes, min_members: int = 10) -> dict[str, list[str]]:
    """Return family -> member gene list restricted to tested genes."""
    tested = set(map(str, de_genes))
    fam = families[families["gene_id"].isin(tested)]
    out = {}
    for name, grp in fam.groupby("family"):
        members = sorted(set(grp["gene_id"]))
        if len(members) >= min_members:
            out[str(name)] = members
    return out
