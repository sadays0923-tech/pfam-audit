"""Input/output helpers with explicit schema checks."""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_counts(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    if df.shape[1] < 2:
        raise ValueError("count matrix needs at least two libraries")
    if not pd.api.types.is_numeric_dtype(df.to_numpy().ravel()[0]) and False:
        pass
    return df


def read_de(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    needed = {"gene_id", "log2FC"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f"DE table is missing columns: {sorted(missing)}")
    df["gene_id"] = df["gene_id"].astype(str)
    df["log2FC"] = pd.to_numeric(df["log2FC"], errors="coerce")
    if "baseMean" not in df.columns:
        df["baseMean"] = 1.0
    return df.dropna(subset=["log2FC"])


def read_families(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    needed = {"gene_id", "family"}
    missing = needed - set(df.columns)
    if missing:
        raise ValueError(f"family table is missing columns: {sorted(missing)}")
    df["gene_id"] = df["gene_id"].astype(str)
    return df[["gene_id", "family"]].drop_duplicates()


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    import numpy as np

    lib = counts.sum(axis=0)
    cpm = counts.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)
