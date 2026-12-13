"""Command-line interface."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .families import family_sets
from .io import log_cpm, read_counts, read_de, read_families
from .report import write_report
from .stats import (bh, empirical_p, matched_null, sign_consensus,
                    unstratified_null, vif_from_rho, vif_test)


def _paired_rho(logcpm: pd.DataFrame, members: list[str], group_a: list[str],
                group_b: list[str]) -> float:
    """Mean pairwise Pearson correlation of member residuals (two-group model)."""
    cols = [c for c in group_a + group_b if c in logcpm.columns]
    if len(cols) < 6 or not all(m in logcpm.index for m in members) or len(members) < 2:
        return float("nan")
    x = logcpm.loc[members, cols]
    a = [c for c in group_a if c in cols]
    b = [c for c in group_b if c in cols]
    resid = x.copy()
    resid[a] = x[a].sub(x[a].mean(axis=1), axis=0)
    resid[b] = x[b].sub(x[b].mean(axis=1), axis=0)
    corr = np.corrcoef(resid.to_numpy())
    iu = np.triu_indices_from(corr, k=1)
    vals = corr[iu]
    vals = vals[np.isfinite(vals)]
    return float(vals.mean()) if vals.size else float("nan")


def cmd_test(args) -> int:
    counts = read_counts(args.counts) if args.counts else None
    de = read_de(args.de)
    fam = read_families(args.families)

    de = de.dropna(subset=["log2FC"]).reset_index(drop=True)
    sets = family_sets(fam, de["gene_id"], min_members=args.min_members)
    if not sets:
        raise SystemExit("no family has enough tested members")

    universe = de[["gene_id", "log2FC", "baseMean"]].copy()
    universe["decile"] = pd.qcut(universe["baseMean"].rank(method="first"),
                                 args.deciles, labels=False, duplicates="drop")
    pools = {d: g["log2FC"].to_numpy() for d, g in universe.groupby("decile")}
    all_fc = universe["log2FC"].to_numpy()
    fc = dict(zip(universe.gene_id, universe.log2FC))
    dec = dict(zip(universe.gene_id, universe.decile))

    rng = np.random.default_rng(args.seed)
    logcpm = log_cpm(counts) if counts is not None else None
    df_resid = None
    if counts is not None and args.group_a and args.group_b:
        n_lib = len(args.group_a) + len(args.group_b)
        df_resid = max(1, n_lib - 2)

    rows = []
    for name, members in sets.items():
        vals = np.array([fc[g] for g in members])
        obs = float(vals.mean())
        md = {int(dec[g]): sum(1 for h in members if dec[h] == dec[g]) for g in members}
        matched = matched_null(md, pools, args.permutations, rng)
        unstrat = unstratified_null(all_fc, len(members), args.permutations, rng)
        row = dict(family=name, n=len(members), mean_log2FC=round(obs, 4),
                   P_matched=empirical_p(matched, obs), null_mean_matched=round(float(matched.mean()), 4),
                   P_unstratified=empirical_p(unstrat, obs), null_mean_unstratified=round(float(unstrat.mean()), 4),
                   sign_consensus=round(sign_consensus(vals), 3))
        if logcpm is not None and df_resid:
            rho = _paired_rho(logcpm, members, args.group_a, args.group_b)
            if np.isfinite(rho):
                vif = vif_from_rho(rho, len(members))
                outside = np.array([fc[g] for g in fc if g not in set(members)])
                t, p = vif_test(obs, float(outside.mean()), float(vals.var(ddof=1)),
                                float(outside.var(ddof=1)), len(members), len(outside),
                                vif, df_resid)
                row.update(rho_bar=round(rho, 4), VIF=round(vif, 3),
                           P_vif=(round(p, 6) if np.isfinite(p) else np.nan))
        rows.append(row)

    cells = pd.DataFrame(rows)
    for col in ("P_matched", "P_unstratified", "P_vif"):
        if col in cells.columns:
            cells[col.replace("P_", "q_")] = bh(cells[col].to_numpy())

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cells.to_csv(out / "pfam_audit_cells.csv", index=False)
    write_report(out / "pfam_audit_report.md", cells, {
        "pfam-audit": __version__,
        "permutations": args.permutations,
        "seed": args.seed,
        "min_members": args.min_members,
        "nulls": "abundance-matched and unstratified",
        "counts": str(args.counts) if args.counts else "not provided (VIF skipped)",
    })
    print(f"wrote {out/'pfam_audit_cells.csv'} and {out/'pfam_audit_report.md'}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="pfam-audit", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="command", required=True)

    t = sub.add_parser("test", help="run the family-level audit")
    t.add_argument("--counts", help="gene-level count matrix (CSV, genes x libraries)")
    t.add_argument("--de", required=True, help="DE table (gene_id, log2FC, baseMean)")
    t.add_argument("--families", required=True, help="gene_id, family table")
    t.add_argument("--out", required=True, help="output directory")
    t.add_argument("--min-members", type=int, default=10)
    t.add_argument("--permutations", type=int, default=20000)
    t.add_argument("--seed", type=int, default=20261202)
    t.add_argument("--deciles", type=int, default=10, help="abundance deciles for the matched null")
    t.add_argument("--group-a", nargs="*", default=[], help="library names in group A")
    t.add_argument("--group-b", nargs="*", default=[], help="library names in group B")
    t.set_defaults(func=cmd_test)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
