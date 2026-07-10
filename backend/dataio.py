"""Low-level access to the 16 GB .h5ad file.

The file is ~99% six dense (33,983 x 10,282) statistic matrices; the `obs`
metadata that drives browsing is only a few MB and is loaded fully into RAM
once. Reading a single knockdown's profile is fast because the matrices are
stored contiguous row-major — one perturbation is one contiguous slice.
"""
from __future__ import annotations

import math
import threading
from functools import lru_cache
from typing import Optional

import h5py
import numpy as np
import pandas as pd

import config

# h5py isn't guaranteed thread-safe; serialize matrix reads behind a lock so
# the FastAPI worker threads don't corrupt each other's seeks.
_LOCK = threading.Lock()
_FILE: Optional[h5py.File] = None


def _file() -> h5py.File:
    global _FILE
    if _FILE is None:
        if not config.H5AD.exists():
            raise FileNotFoundError(f"Data file not found: {config.H5AD}")
        _FILE = h5py.File(config.H5AD, "r")
    return _FILE


def _decode(arr) -> np.ndarray:
    """Decode an HDF5 object (bytes) array to python str."""
    return np.array([x.decode() if isinstance(x, (bytes, bytearray)) else x for x in arr])


def _read_categorical(group: h5py.Group, key: str) -> np.ndarray:
    """Rebuild a pandas-style categorical (categories + codes) into strings."""
    g = group[key]
    cats = _decode(g["categories"][:])
    codes = g["codes"][:]
    out = np.empty(len(codes), dtype=object)
    valid = codes >= 0
    out[valid] = cats[codes[valid]]
    out[~valid] = None
    return out


# ---------------------------------------------------------------------------
# Metadata (loaded once, cached)
# ---------------------------------------------------------------------------
_NUM_COLS = [
    "n_up_genes", "n_down_genes", "n_total_de_genes", "n_downstream",
    "ontarget_effect_size", "target_baseMean", "n_cells_target", "n_guides",
    "donor_correlation_all_mean", "donor_correlation_all_min",
    "donor_correlation_hits_mean", "donor_correlation_hits_min",
    "guide_correlation_all", "guide_correlation_signif",
]
_BOOL_COLS = [
    "ontarget_significant", "low_target_gex", "distal_offtarget_flag",
    "neighboring_gene_KD", "single_guide_estimate",
]


@lru_cache(maxsize=1)
def obs() -> pd.DataFrame:
    """The full per-knockdown metadata table (33,983 rows), decoded."""
    f = _file()
    o = f["obs"]
    df = pd.DataFrame({
        "pid": _decode(o["index"][:]),
        "target": _read_categorical(o, "target_contrast_gene_name"),
        "target_ensembl": _read_categorical(o, "target_contrast"),
        "condition": _read_categorical(o, "culture_condition"),
        "de_category": _read_categorical(o, "n_total_genes_category"),
    })
    for c in _NUM_COLS:
        if c in o:
            df[c] = o[c][:]
    for c in _BOOL_COLS:
        if c in o:
            df[c] = o[c][:].astype(bool)
    df["row"] = np.arange(len(df))
    return df


@lru_cache(maxsize=1)
def var() -> pd.DataFrame:
    """The 10,282 measured (readout) genes."""
    f = _file()
    v = f["var"]
    return pd.DataFrame({
        "gene_name": _decode(v["gene_name"][:]),
        "gene_id": _decode(v["gene_ids"][:]),
    })


@lru_cache(maxsize=1)
def _var_index() -> dict:
    return {g: i for i, g in enumerate(var()["gene_name"].values)}


@lru_cache(maxsize=1)
def _row_lookup() -> dict:
    """(target, condition) -> matrix row index."""
    df = obs()
    return {(t, c): r for t, c, r in zip(df["target"], df["condition"], df["row"])}


def dataset_summary() -> dict:
    df = obs()
    return {
        "n_perturbations": int(len(df)),
        "n_targets": int(df["target"].nunique()),
        "n_measured_genes": int(len(var())),
        "conditions": config.CONDITIONS,
        "n_donors": 4,
        "median_de_genes": int(df["n_total_de_genes"].median()),
        "file_size_gb": round(config.H5AD.stat().st_size / 1e9, 1),
    }


def target_options(limit: int = 0) -> list:
    """Sorted unique target genes with how many conditions each was tested in."""
    df = obs()
    counts = df.groupby("target")["row"].count()
    items = sorted(counts.index.tolist())
    if limit:
        items = items[:limit]
    return items


# ---------------------------------------------------------------------------
# Single-knockdown profile → volcano payload
# ---------------------------------------------------------------------------
def _row_slice(row: int, layer: str) -> np.ndarray:
    with _LOCK:
        return _file()[f"layers/{layer}"][row, :].astype(np.float64)


def build_volcano(target: str, condition: str, sig_adj_p: float,
                  min_abs_lfc: float = 0.0, bg_sample: int = 300,
                  sig_cap: int = 0) -> dict:
    """Assemble the real differential-expression profile for one knockdown."""
    row = _row_lookup().get((target, condition))
    if row is None:
        return {"error": f"No data for {target} @ {condition}"}

    lfc = _row_slice(row, "log_fc")
    adj = _row_slice(row, "adj_p_value")
    genes = var()["gene_name"].values
    finite = np.isfinite(lfc) & np.isfinite(adj)
    adj_c = np.clip(np.where(finite, adj, 1.0), 1e-300, 1.0)
    nlp = np.clip(-np.log10(adj_c), 0, 60)

    sig_mask = finite & (adj < sig_adj_p) & (np.abs(lfc) >= min_abs_lfc)
    sig_idx = np.where(sig_mask)[0]
    # Order by significance so a preview cap keeps the most important points.
    sig_idx = sig_idx[np.argsort(nlp[sig_idx])[::-1]]
    n_sig = int(len(sig_idx))
    if sig_cap and len(sig_idx) > sig_cap:
        sig_idx = sig_idx[:sig_cap]

    sig = [{"g": str(genes[i]), "x": round(float(lfc[i]), 2),
            "y": round(float(nlp[i]), 1), "d": 1 if lfc[i] > 0 else -1}
           for i in sig_idx]

    bg = []
    if bg_sample:
        non = np.where(finite & ~sig_mask)[0]
        if len(non) > bg_sample:
            stride = len(non) // bg_sample
            non = non[::stride][:bg_sample]
        bg = [[round(float(lfc[i]), 2), round(float(nlp[i]), 1)] for i in non]

    self_i = _var_index().get(target)
    self_pt = None
    if self_i is not None and finite[self_i]:
        self_pt = {"g": target, "x": round(float(lfc[self_i]), 2),
                   "y": round(float(nlp[self_i]), 1)}

    return {
        "gene": target, "cond": condition,
        "nTot": int(finite.sum()), "nSig": n_sig,
        "self": self_pt, "sig": sig, "bg": bg,
    }


def iter_row_chunks(layers, chunk_rows: int):
    """Yield (start, stop, {layer: ndarray}) blocks across the whole matrix."""
    f = _file()
    n = obs().shape[0]
    dsets = {L: f[f"layers/{L}"] for L in layers}
    for a in range(0, n, chunk_rows):
        b = min(a + chunk_rows, n)
        with _LOCK:
            block = {L: dsets[L][a:b, :].astype(np.float64) for L in layers}
        yield a, b, block
