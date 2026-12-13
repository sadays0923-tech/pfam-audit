"""Statistical core: BH correction, permutation nulls, VIF-adjusted tests."""
from __future__ import annotations

import numpy as np


def bh(pvals) -> np.ndarray:
    """Benjamini-Hochberg adjusted q values (NaN-safe, monotone)."""
    p = np.asarray(pvals, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    adj = np.empty(m)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        prev = min(prev, pv[idx] * m / (rank + 1))
        adj[idx] = prev
    q[ok] = np.clip(adj, 0.0, 1.0)
    return q


def empirical_p(null_draws, observed, plus_one=True) -> float:
    """Two-sided empirical P value from permutation null draws."""
    draws = np.asarray(null_draws, dtype=float)
    b = draws.size
    ge = int((draws >= observed).sum())
    le = int((draws <= observed).sum())
    if plus_one:
        return min(1.0, 2.0 * min(ge + 1, le + 1) / (b + 1))
    return min(1.0, 2.0 * min(ge, le) / b)


def matched_null(member_deciles, decile_pools, n_perm, rng):
    """Abundance-matched null: draw per decile, then average members."""
    draws = np.zeros(n_perm)
    for dec, count in member_deciles.items():
        pool = decile_pools.get(dec)
        if pool is None or len(pool) == 0:
            continue
        draws += rng.choice(pool, size=(n_perm, int(count)), replace=True).mean(axis=1) * count
    total = sum(member_deciles.values())
    return draws / total if total else draws


def unstratified_null(pool, n_members, n_perm, rng):
    return rng.choice(pool, size=(n_perm, int(n_members)), replace=True).mean(axis=1)


def vif_from_rho(rho, n_members) -> float:
    return max(1.0, 1.0 + (n_members - 1) * float(rho))


def vif_test(mean_in, mean_out, var_in, var_out, n_in, n_out, vif, df):
    """Competitive VIF-adjusted two-sample t test (approximate)."""
    if n_in < 2 or n_out < 2:
        return float("nan"), float("nan")
    sp2 = ((n_in - 1) * var_in + (n_out - 1) * var_out) / (n_in + n_out - 2)
    se = np.sqrt(sp2 * (vif / n_in + 1.0 / n_out))
    if not np.isfinite(se) or se == 0:
        return float("nan"), float("nan")
    t = (mean_in - mean_out) / se
    from scipy import stats

    p = 2.0 * stats.t.sf(abs(t), df=df)
    return float(t), float(p)


def sign_consensus(values) -> float:
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan")
    s = np.sign(v)
    return float(max((s > 0).mean(), (s < 0).mean()))
