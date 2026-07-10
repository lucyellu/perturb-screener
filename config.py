"""Central configuration for perturb-screener.

Paths are resolved relative to this file so the tool is portable if the
project folder moves. Defaults are chosen for a biology novice — the sane
standard cutoffs — and can be overridden live from the web UI.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"
H5AD = DATA_DIR / "GWCD4i.DE_stats.h5ad"
META_DIR = DATA_DIR / "GWT_perturbseq_analysis_2025" / "metadata"
GENE_LISTS_DIR = META_DIR / "gene_lists"
OUT_DIR = ROOT / "out"

# ---- Source dataset description (self-documenting exports) -----------------
# When we add other datasets later, give each its own entry like this so every
# export folder records exactly what it came from.
DATASET_INFO = {
    "name": "GWCD4i Perturb-seq differential-expression stats",
    "assay": "Genome-wide CRISPRi Perturb-seq",
    "cell_type": "Human CD4+ T cells",
    "source": "Gladstone Institutes / Marson lab (GWT_perturbseq_analysis_2025)",
    "description": (
        "Differential-expression response of 10,282 readout genes to each of "
        "~11,526 single-gene CRISPRi knockdowns, across 3 T-cell activation "
        "states (resting, 8h, 48h stim) in 4 donors."
    ),
}

OUTPUT_FILE_DESCRIPTIONS = {
    "perturbations.parquet": "one row per knockdown - browse/filter layer + curated annotations",
    "hits.parquet": "every significant (knockdown, gene) pair with log2FC / z / p / adj-p",
    "background.parquet": "sampled non-significant points, for the grey volcano cloud",
    "genes.parquet": "the 10,282 measured readout genes",
    "manifest.json": "machine-readable run record (thresholds, counts, provenance)",
    "SUMMARY.txt": "this human-readable summary",
}

# ---- Biological ordering ---------------------------------------------------
# The three culture conditions are a real activation time-course: they are the
# "keyframes" the downstream visualization tool animates between.
CONDITIONS = ["Rest", "Stim8hr", "Stim48hr"]
CONDITION_LABELS = {"Rest": "resting", "Stim8hr": "8h stim", "Stim48hr": "48h stim"}

# ---- Default export thresholds --------------------------------------------
DEFAULTS = {
    # A gene counts as a "hit" of a knockdown when its adjusted p-value is
    # below this. 0.05 is the universal convention in this field.
    "sig_adj_p": 0.05,
    # Optional effect-size floor (|log2 fold-change|). 0 keeps every
    # statistically significant hit; raise it to keep only larger changes.
    "min_abs_lfc": 0.0,
    # How many non-significant genes to sample per knockdown, so the
    # visualization can draw the grey "background cloud" without shipping
    # all 10,282 points. 0 disables the background export.
    "bg_sample": 300,
    # Include the sampled background cloud file at all.
    "include_background": True,
    # Also emit one small JSON per knockdown (the format the volcano tool
    # reads directly). Off by default — 34k files is a lot; opt in when ready.
    "emit_json": False,
}

# Rows read per chunk during the full-matrix scan. 250 rows x 10,282 genes x
# 8 bytes x 4 layers ~= 82 MB in flight — comfortable on any machine.
CHUNK_ROWS = 250

# Layers we pull for the compact store (we skip baseMean / lfcSE for v1).
SCAN_LAYERS = ["log_fc", "zscore", "p_value", "adj_p_value"]

# Cap significant points returned to the *preview* UI (full set still exported).
PREVIEW_SIG_CAP = 400
