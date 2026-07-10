"""The one-time batch export: 16 GB .h5ad -> a compact, annotated store.

Outputs (into config.OUT_DIR):
  perturbations.parquet  one row per knockdown (browse/filter layer) + annotations
  hits.parquet           every significant (knockdown, gene) pair with its stats
  background.parquet      sampled non-significant points, for the cloud (optional)
  genes.parquet          the 10,282 measured genes
  manifest.json          thresholds, counts, provenance
  json/<TARGET>__<cond>.json   per-knockdown volcano payloads (optional)

The metadata files are written instantly from `obs`; only hits/background need
the full-matrix scan, which streams in row chunks so memory stays flat.
"""
from __future__ import annotations

import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

import config
from backend import dataio, annotations

_HITS_SCHEMA = pa.schema([
    ("pid", pa.string()), ("target", pa.string()), ("condition", pa.string()),
    ("gene", pa.string()), ("log_fc", pa.float32()), ("zscore", pa.float32()),
    ("p_value", pa.float32()), ("adj_p", pa.float32()), ("direction", pa.int8()),
])
_BG_SCHEMA = pa.schema([
    ("pid", pa.string()), ("x", pa.float32()), ("y", pa.float32()),
])


def _write_metadata(out_dir):
    """Fast: write genes + annotated perturbations straight from obs (no scan)."""
    dataio.var().to_parquet(out_dir / "genes.parquet", index=False)
    df = dataio.obs().copy()
    df = annotations.annotate(df, "target")
    df.to_parquet(out_dir / "perturbations.parquet", index=False)
    return df


def _slug(s: str) -> str:
    keep = "".join(c if (c.isalnum() or c in "-_") else "-" for c in (s or "export"))
    return keep.strip("-") or "export"


def run(thresholds: dict | None = None, out_dir=None, limit: int = 0,
        progress=None, label: str = "export") -> dict:
    """Execute the export. `limit` caps rows scanned (for quick testing).

    Each run goes to its own folder `out/<label>_<YYYYMMDD-HHMMSS>/` so multiple
    variations (or other datasets) never overwrite each other.
    """
    t0 = time.time()
    started = datetime.now(timezone.utc)
    cfg = {**config.DEFAULTS, **(thresholds or {})}
    if out_dir is None:
        stamp = started.astimezone().strftime("%Y%m%d-%H%M%S")
        out_dir = config.OUT_DIR / f"{_slug(label)}_{stamp}"
    out_dir.mkdir(parents=True, exist_ok=True)

    def report(phase, frac):
        if progress:
            progress({"phase": phase, "frac": round(frac, 3)})

    report("writing metadata", 0.0)
    pert = _write_metadata(out_dir)
    obs = dataio.obs()
    targets = obs["target"].values
    conds = obs["condition"].values
    pids = obs["pid"].values
    genes = dataio.var()["gene_name"].values

    sig_p = float(cfg["sig_adj_p"])
    min_lfc = float(cfg["min_abs_lfc"])
    bg_n = int(cfg["bg_sample"]) if cfg["include_background"] else 0

    n_rows = len(obs) if not limit else min(limit, len(obs))
    hits_writer = pq.ParquetWriter(out_dir / "hits.parquet", _HITS_SCHEMA)
    bg_writer = pq.ParquetWriter(out_dir / "background.parquet", _BG_SCHEMA) if bg_n else None
    emit_json = bool(cfg["emit_json"])
    if emit_json:
        (out_dir / "json").mkdir(exist_ok=True)

    total_hits = 0
    scan_layers = config.SCAN_LAYERS
    report("scanning matrix", 0.0)
    for a, b, block in dataio.iter_row_chunks(scan_layers, config.CHUNK_ROWS):
        if a >= n_rows:
            break
        b = min(b, n_rows)
        lfc = block["log_fc"][:b - a]
        z = block["zscore"][:b - a]
        pv = block["p_value"][:b - a]
        adj = block["adj_p_value"][:b - a]
        finite = np.isfinite(lfc) & np.isfinite(adj)

        h_pid, h_tgt, h_cond, h_gene = [], [], [], []
        h_lfc, h_z, h_p, h_adj, h_dir = [], [], [], [], []
        bg_pid, bg_x, bg_y = [], [], []

        for i in range(b - a):
            row = a + i
            fin = finite[i]
            sig = fin & (adj[i] < sig_p) & (np.abs(lfc[i]) >= min_lfc)
            sidx = np.where(sig)[0]
            if len(sidx):
                h_pid.extend([pids[row]] * len(sidx))
                h_tgt.extend([targets[row]] * len(sidx))
                h_cond.extend([conds[row]] * len(sidx))
                h_gene.extend(genes[sidx].tolist())
                h_lfc.extend(lfc[i, sidx].tolist())
                h_z.extend(z[i, sidx].tolist())
                h_p.extend(pv[i, sidx].tolist())
                h_adj.extend(adj[i, sidx].tolist())
                h_dir.extend(np.where(lfc[i, sidx] > 0, 1, -1).tolist())

            if bg_n:
                non = np.where(fin & ~sig)[0]
                if len(non) > bg_n:
                    non = non[:: max(1, len(non) // bg_n)][:bg_n]
                if len(non):
                    adjc = np.clip(adj[i, non], 1e-300, 1.0)
                    nlp = np.clip(-np.log10(adjc), 0, 60)
                    bg_pid.extend([pids[row]] * len(non))
                    bg_x.extend(np.round(lfc[i, non], 2).tolist())
                    bg_y.extend(np.round(nlp, 1).tolist())

            if emit_json:
                _emit_json(out_dir, targets[row], conds[row], lfc[i], adj[i],
                           genes, sig_p, min_lfc, bg_n)

        if h_pid:
            hits_writer.write_table(pa.table({
                "pid": h_pid, "target": h_tgt, "condition": h_cond, "gene": h_gene,
                "log_fc": np.array(h_lfc, dtype=np.float32),
                "zscore": np.array(h_z, dtype=np.float32),
                "p_value": np.array(h_p, dtype=np.float32),
                "adj_p": np.array(h_adj, dtype=np.float32),
                "direction": np.array(h_dir, dtype=np.int8),
            }, schema=_HITS_SCHEMA))
            total_hits += len(h_pid)
        if bg_writer and bg_pid:
            bg_writer.write_table(pa.table({
                "pid": bg_pid,
                "x": np.array(bg_x, dtype=np.float32),
                "y": np.array(bg_y, dtype=np.float32),
            }, schema=_BG_SCHEMA))

        report("scanning matrix", min(b, n_rows) / n_rows)

    hits_writer.close()
    if bg_writer:
        bg_writer.close()

    manifest = {
        "label": label,
        "run_dir": str(out_dir),
        "created": started.isoformat(),
        "source_file": config.H5AD.name,
        "dataset": config.DATASET_INFO,
        "thresholds": cfg,
        "counts": {
            "perturbations": int(len(pert)),
            "targets": int(pert["target"].nunique()),
            "measured_genes": int(len(genes)),
            "significant_hits": int(total_hits),
            "rows_scanned": int(n_rows),
        },
        "annotation_sources": annotations.annotation_manifest(),
        "conditions": config.CONDITIONS,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    _sizes(out_dir, manifest)
    with open(out_dir / "manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2)
    _write_summary(out_dir, manifest)
    _append_index(manifest)
    report("done", 1.0)
    return manifest


def _write_summary(out_dir, m):
    """Human-readable SUMMARY.txt describing source, settings and outputs."""
    ds = m["dataset"]
    th = m["thresholds"]
    c = m["counts"]
    created_local = datetime.fromisoformat(m["created"]).astimezone()
    L = []
    L.append("perturb-screener  -  EXPORT SUMMARY")
    L.append("=" * 52)
    L.append(f"Created:        {created_local:%Y-%m-%d %H:%M:%S %Z}")
    L.append(f"Run label:      {m['label']}")
    L.append(f"Output folder:  {out_dir}")
    L.append("")
    L.append("SOURCE DATASET")
    L.append("-" * 52)
    L.append(f"Name:        {ds['name']}")
    L.append(f"Assay:       {ds['assay']}")
    L.append(f"Cell type:   {ds['cell_type']}")
    L.append(f"Source:      {ds['source']}")
    L.append(f"File:        {m['source_file']}  ({config.H5AD.stat().st_size/1e9:.1f} GB)")
    L.append(f"Dimensions:  {c['perturbations']:,} knockdowns  x  "
             f"{c['measured_genes']:,} readout genes")
    L.append(f"             {c['targets']:,} target genes, "
             f"{len(config.CONDITIONS)} conditions ({', '.join(config.CONDITIONS)})")
    L.append(f"Description: {ds['description']}")
    L.append("")
    L.append("EXPORT SETTINGS")
    L.append("-" * 52)
    L.append(f"Significance cutoff (adjusted p):   {th['sig_adj_p']}")
    L.append(f"Min |log2 fold-change|:             {th['min_abs_lfc']}")
    L.append(f"Background points per knockdown:    {th['bg_sample'] if th['include_background'] else 0}")
    L.append(f"Include background cloud:           {'yes' if th['include_background'] else 'no'}")
    L.append(f"Per-knockdown JSON emitted:         {'yes' if th['emit_json'] else 'no'}")
    scanned = c["rows_scanned"]
    L.append(f"Rows scanned:                       {scanned:,}"
             f"{'  (ALL)' if scanned == c['perturbations'] else '  (partial / test)'}")
    L.append("")
    L.append("OUTPUT")
    L.append("-" * 52)
    files = m.get("output_files_mb", {})
    for name, mb in sorted(files.items()):
        desc = config.OUTPUT_FILE_DESCRIPTIONS.get(name, "")
        L.append(f"  {name:<24} {mb:>8.2f} MB   {desc}")
    L.append(f"  {'TOTAL':<24} {m.get('output_total_mb', 0):>8.2f} MB")
    L.append(f"  significant hits kept: {c['significant_hits']:,}")
    src_gb = config.H5AD.stat().st_size / 1e9
    if m.get("output_total_mb"):
        L.append(f"  compression vs source: {src_gb*1000/m['output_total_mb']:.0f}x smaller "
                 f"({src_gb:.1f} GB -> {m['output_total_mb']:.1f} MB)")
    L.append("")
    L.append("ANNOTATION SOURCES (joined on target gene, from published metadata)")
    L.append("-" * 52)
    for k, v in m.get("annotation_sources", {}).items():
        L.append(f"  {k:<24} {v:>6,} genes")
    L.append("")
    L.append(f"Elapsed: {m['elapsed_sec']} s")
    (out_dir / "SUMMARY.txt").write_text("\n".join(L), encoding="utf-8")


def _append_index(m):
    """Maintain a top-level out/INDEX.txt listing every run, newest at bottom."""
    idx = config.OUT_DIR / "INDEX.txt"
    header = f"{'created':<20} {'label':<18} {'sig':>6} {'bg':>4} {'hits':>12} {'size_MB':>9}  folder\n"
    created_local = datetime.fromisoformat(m["created"]).astimezone()
    th = m["thresholds"]
    line = (f"{created_local:%Y-%m-%d %H:%M:%S} "
            f"{m['label']:<18} {th['sig_adj_p']:>6} "
            f"{(th['bg_sample'] if th['include_background'] else 0):>4} "
            f"{m['counts']['significant_hits']:>12,} "
            f"{m.get('output_total_mb', 0):>9.1f}  "
            f"{Path(m['run_dir']).name}\n")
    if not idx.exists():
        idx.write_text(header + "-" * len(header) + "\n", encoding="utf-8")
    with open(idx, "a", encoding="utf-8") as fh:
        fh.write(line)


def _emit_json(out_dir, target, cond, lfc_row, adj_row, genes, sig_p, min_lfc, bg_n):
    finite = np.isfinite(lfc_row) & np.isfinite(adj_row)
    adjc = np.clip(np.where(finite, adj_row, 1.0), 1e-300, 1.0)
    nlp = np.clip(-np.log10(adjc), 0, 60)
    sig = finite & (adj_row < sig_p) & (np.abs(lfc_row) >= min_lfc)
    sidx = np.where(sig)[0]
    payload = {
        "gene": str(target), "cond": str(cond), "nSig": int(len(sidx)),
        "sig": [{"g": str(genes[i]), "x": round(float(lfc_row[i]), 2),
                 "y": round(float(nlp[i]), 1), "d": 1 if lfc_row[i] > 0 else -1}
                for i in sidx],
    }
    if bg_n:
        non = np.where(finite & ~sig)[0]
        if len(non) > bg_n:
            non = non[:: max(1, len(non) // bg_n)][:bg_n]
        payload["bg"] = [[round(float(lfc_row[i]), 2), round(float(nlp[i]), 1)]
                         for i in non]
    fname = f"{target}__{cond}.json".replace("/", "-")
    with open(out_dir / "json" / fname, "w") as fh:
        json.dump(payload, fh, separators=(",", ":"))


def _sizes(out_dir, manifest):
    files = {}
    for p in out_dir.glob("*.parquet"):
        files[p.name] = round(p.stat().st_size / 1e6, 2)
    mj = out_dir / "manifest.json"
    total = sum(files.values())
    manifest["output_files_mb"] = files
    manifest["output_total_mb"] = round(total, 2)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="rows to scan (0 = all)")
    ap.add_argument("--label", default="export", help="run label (names the output folder)")
    args = ap.parse_args()
    m = run(limit=args.limit, label=args.label,
            progress=lambda s: print(f"  {s['phase']}: {s['frac']*100:.0f}%"))
    print(json.dumps(m, indent=2))
