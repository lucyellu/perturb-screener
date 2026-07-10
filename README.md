# perturb-screener — step 1: the extract tool

Turns the raw **16 GB** genome-wide Perturb-seq file into a **compact, annotated
store (tens of MB)** that the visualization tool can load instantly — and that
is small enough to share. You preview real knockdowns, set thresholds, and
export.

---

## STATE — read this to resume across sessions

**Last updated:** 2026-07-09

**Status:** ✅ Step 1 (extract tool) built, tested, and launchable. Full 16 GB
export **not yet run by the user**.

**Launch:** double-click **"Perturb Screener"** on the Desktop (or `./run.ps1`,
or `launch-perturb-screener.bat`). Serves at http://localhost:8077. The launcher
auto-installs deps on first run and reuses the server if already up.

**What's done**
- Extract tool: preview any knockdown's real volcano + curated annotation chips;
  set thresholds; export a compact annotated parquet store.
- Verified on a 300-row slice (7,310 real hits, correct parquet). RASA2 preview
  matches the reference annotated volcano.
- Real annotations join from `data/GWT_perturbseq_analysis_2025/metadata/`.

**Next steps (in order)**
1. **User runs the full export** (UI "Run export", or `python -m backend.extract`).
   ~a few minutes; reads all 16 GB once. Report the actual `out/` size + hit count.
2. **Step 2 — the viewer**: a separate reader over `out/` — the "flame field"
   overview (react-three-fiber; one glyph per knockdown, arranged by real axes,
   colored/shaped by effect) → click → volcano detail (reuse the canvas here) +
   the 3 condition keyframes. Reads parquet/JSON, never the 16 GB at runtime.
3. **Later**: AlphaFold DB structure lookup (precomputed REST, no GPU) + Mol*
   viewer for druggability on the ~dozens of clean hits; then Open Targets / DGIdb
   drug + trial annotations. `.h5mu` per-donor drill-down. Possible 23andme bridge.

**Known gotchas**
- Run Python from the project root so `import config` + `from backend import …`
  resolve (`backend/__init__.py` present).
- The link only works while the server is running — the shortcut starts it.
- `/api/estimate` hit count is approximate unless sig = 0.05 (uses obs
  `n_total_de_genes`); the exact count appears in `manifest.json` after a scan.
- h5py matrix reads are serialized behind a lock (not thread-safe otherwise).

## What the data is
Genome-wide CRISPRi Perturb-seq in CD4 T cells (Gladstone / Marson).
Each of ~11,526 genes was knocked down under 3 activation states
(`Rest`, `Stim8hr`, `Stim48hr`) = 33,983 experiments. For each, the full
differential-expression response of 10,282 readout genes was measured.
Only ~0.6% of that matrix is statistically significant — so we keep the
signal and drop the noise.

## Setup
```powershell
cd L:\Projects\perturb-screener
pip install -r requirements.txt
```

## Run the tool
```powershell
./run.ps1                     # then open http://localhost:8077
```
- **Left panel** — preview any knockdown's real volcano plot. Start with the
  example genes (RASA2 is a known immune target; TNFAIP3 is a dud that didn't
  knock down — a useful contrast).
- **Right panel** — set thresholds (sane defaults pre-filled), watch the size
  estimate, and click **Run export**.

## Or export headless (no UI)
```powershell
python -m backend.extract            # full run
python -m backend.extract --limit 300   # quick test on 300 rows
```

## Outputs
Each run gets its **own folder** `out/<label>_<YYYYMMDD-HHMMSS>/` so variations
(or other datasets) never overwrite each other. A top-level `out/INDEX.txt` lists
every run.

| file | what |
|------|------|
| `SUMMARY.txt` | **human-readable** run record: source dataset, settings, output sizes, timestamp |
| `perturbations.parquet` | one row per knockdown — the browse/filter layer, **plus real annotations** (druggable class, immune effector, essential, immunodeficiency, disease links) |
| `hits.parquet` | every significant (knockdown, gene) pair with log2FC, z, p, adj-p |
| `background.parquet` | sampled non-significant points, for the grey cloud (optional) |
| `genes.parquet` | the 10,282 readout genes |
| `json/…` | one small volcano payload per knockdown (optional) |
| `manifest.json` | machine-readable thresholds, counts, provenance |

Set a **run label** in the UI, or `python -m backend.extract --label baseline`.
To document a *different* dataset later, add an entry to `config.DATASET_INFO`
so its exports are self-describing too.

## Defaults (chosen for a first pass)
- significance: **adjusted p < 0.05** (field standard)
- effect-size floor: **0** (keep every significant hit)
- background sample: **300** points/knockdown
- source: `data/GWCD4i.DE_stats.h5ad` only (the `.h5mu` donor-split file is
  deferred to a later per-donor feature)

## Annotations
Joined on the target gene from the published analysis repo bundled in
`data/GWT_perturbseq_analysis_2025/metadata/` — real curated lists (GPCRs,
ion channels, enzymes, cytokine receptors, essential genes, the IUIS
immunodeficiency list, ClinVar/GWAS disease links). Nothing is fabricated.

## Decisions & rationale (why it's built this way)
- **Fresh rebuild, not a patch of `targetx`.** The prior app fabricated data
  (gaussian-noise per-donor values, fake p-values, fake PDB IDs / trials) to force
  a Premiere-Pro "timeline" metaphor. Everything here is real or absent — never invented.
- **The goal is legibility, not auto-discovery.** Finding actual drug targets needs a
  wet lab. This tool makes a rare real atlas explorable so a human can spot-check
  hypotheses and learn the structure. That's the honest, deliverable scope.
- **Signal is sparse (~0.6% of cells significant; median 2 DE genes/knockdown).**
  Keeping only significant hits is what shrinks 16 GB → tens of MB, making the tool
  both fast and shareable.
- **`obs` metadata (few MB) drives browsing; the matrices (≈all 16 GB) are touched
  only for a clicked knockdown's profile.** Matrices are contiguous row-major, so
  one knockdown = one fast contiguous read.
- **`.h5ad` only for v1; `.h5mu` deferred.** Donor reproducibility is already
  summarized in `obs`, so no need to process 16 GB twice.
- **Two questions kept separate:** "should we drug it?" (function — this data) vs
  "can we drug it?" (structure — AlphaFold, a later filter on the survivors).

## Layout
```
config.py            paths + default thresholds
backend/dataio.py    h5py access (metadata in RAM, matrix rows on demand)
backend/annotations.py  real gene-list joins
backend/extract.py   the batch exporter (streams the matrix in chunks)
backend/app.py       FastAPI (preview / estimate / export)
web/index.html       the tool UI
out/                 export destination
```
