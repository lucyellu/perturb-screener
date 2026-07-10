"""Local web API for previewing the atlas and driving the export.

Run from the project root:
    python -m uvicorn backend.app:app --port 8077
then open http://localhost:8077
"""
from __future__ import annotations

import threading

from fastapi import FastAPI, Query
from fastapi.responses import FileResponse, JSONResponse

import config
from backend import dataio, extract, annotations

app = FastAPI(title="perturb-screener")

_WEB = config.ROOT / "web"

# ---- export job state (single job at a time) ------------------------------
_JOB = {"running": False, "phase": "idle", "frac": 0.0, "manifest": None, "error": None}
_JOB_LOCK = threading.Lock()


@app.get("/")
def index():
    return FileResponse(_WEB / "index.html")


@app.get("/api/summary")
def summary():
    return dataio.dataset_summary()


@app.get("/api/targets")
def targets():
    return {"targets": dataio.target_options()}


@app.get("/api/preview")
def preview(target: str, condition: str = "Stim48hr",
            sig: float = Query(0.05), min_lfc: float = Query(0.0),
            bg: int = Query(300)):
    out = dataio.build_volcano(target, condition, sig, min_lfc, bg,
                               sig_cap=config.PREVIEW_SIG_CAP)
    out["annot"] = annotations.flags_for(target)["chips"]
    return out


@app.get("/api/estimate")
def estimate(sig: float = Query(0.05), min_lfc: float = Query(0.0),
             bg: int = Query(300), include_bg: bool = Query(True)):
    """Fast estimate from metadata (exact hit count needs the full scan)."""
    df = dataio.obs()
    n_pert = int(len(df))
    # n_total_de_genes was computed at adj_p<0.05; scale roughly for other cutoffs.
    base_hits = int(df["n_total_de_genes"].sum())
    scale = 1.0
    if sig < 0.05:
        scale = 0.6 if sig <= 0.01 else 0.8
    elif sig > 0.05:
        scale = 1.25
    est_hits = int(base_hits * scale)
    bg_rows = (n_pert * bg) if include_bg else 0
    # ~14 bytes/row parquet for hits, ~9 for background (compresses further).
    est_mb = round((est_hits * 14 + bg_rows * 9) / 1e6 + 3, 1)
    worked = int(df["ontarget_significant"].sum()) if "ontarget_significant" in df else None
    return {
        "n_perturbations": n_pert,
        "n_targets": int(df["target"].nunique()),
        "est_significant_hits": est_hits,
        "hit_estimate_note": "exact after export" if sig != 0.05 else "from metadata",
        "knockdowns_that_worked": worked,
        "est_output_mb": est_mb,
    }


def _run_export(thresholds, label):
    def prog(s):
        with _JOB_LOCK:
            _JOB.update(phase=s["phase"], frac=s["frac"])
    try:
        m = extract.run(thresholds=thresholds, progress=prog, label=label)
        with _JOB_LOCK:
            _JOB.update(running=False, phase="done", frac=1.0, manifest=m)
    except Exception as e:  # surface failures to the UI
        with _JOB_LOCK:
            _JOB.update(running=False, phase="error", error=str(e))


@app.post("/api/export")
def start_export(body: dict):
    with _JOB_LOCK:
        if _JOB["running"]:
            return JSONResponse({"error": "export already running"}, status_code=409)
        _JOB.update(running=True, phase="starting", frac=0.0, manifest=None, error=None)
    thresholds = {k: body[k] for k in config.DEFAULTS if k in body}
    label = str(body.get("label") or "export").strip()
    threading.Thread(target=_run_export, args=(thresholds, label), daemon=True).start()
    return {"started": True, "thresholds": thresholds, "label": label}


@app.get("/api/export/status")
def export_status():
    with _JOB_LOCK:
        return dict(_JOB)
