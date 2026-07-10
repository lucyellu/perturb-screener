"""Real, curated annotations joined onto each knockdown's target gene.

Everything here comes from the published analysis repo shipped alongside the
data (`GWT_perturbseq_analysis_2025/metadata`). Nothing is invented. These give
each target honest context: is it druggable (a GPCR / enzyme / ion channel),
is it a known immune effector, is it essential (toxic to lose), is it linked to
disease. That context is what turns "a gene moved" into "worth a look".
"""
from __future__ import annotations

from functools import lru_cache

import pandas as pd

import config

# gene_list file -> the boolean column name it becomes. These map onto the
# classic "druggable genome" classes plus immune / essentiality context.
_GENE_LIST_FLAGS = {
    "gpcr_union.tsv": "is_gpcr",
    "ion_channels.tsv": "is_ion_channel",
    "enzymes.tsv": "is_enzyme",
    "catalytic_receptors.tsv": "is_catalytic_receptor",
    "cytokine_receptors.tsv": "is_cytokine_receptor",
    "cytokines.tsv": "is_cytokine",
    "core_essentials_hart.tsv": "is_essential",
    "clinvar_path_likelypath.tsv": "clinvar_pathogenic",
    "gwascatalog.tsv": "gwas_associated",
}


def _read_symbol_set(path) -> set:
    """Read a one-column (or first-column) gene-symbol list into a set."""
    if not path.exists():
        return set()
    out = set()
    with open(path, "r", encoding="utf-8-sig", errors="ignore") as fh:
        for line in fh:
            sym = line.split("\t")[0].split(",")[0].strip()
            if sym and sym.lower() not in ("gene", "gene_name", "symbol"):
                out.add(sym)
    return out


@lru_cache(maxsize=1)
def _tables() -> dict:
    tabs = {}
    # druggability / context flag sets
    for fname, col in _GENE_LIST_FLAGS.items():
        tabs[col] = _read_symbol_set(config.GENE_LISTS_DIR / fname)

    # immune effector genes carry a category (Cytokine / Chemokine / ...)
    eff = {}
    p = config.META_DIR / "immune_effector_genes.csv"
    if p.exists():
        df = pd.read_csv(p)
        gcol = "gene_name" if "gene_name" in df.columns else df.columns[0]
        ccol = "Category" if "Category" in df.columns else (
            df.columns[1] if df.shape[1] > 1 else None)
        for _, r in df.iterrows():
            eff[str(r[gcol]).strip()] = str(r[ccol]).strip() if ccol else "effector"
    tabs["_effector_category"] = eff

    # IUIS inborn-errors-of-immunity list (immunodeficiency genes)
    iei = set()
    p = config.META_DIR / "IUIS-IEI-list-July-2024V2.csv"
    if p.exists():
        df = pd.read_csv(p, encoding="utf-8-sig", on_bad_lines="skip")
        gcol = next((c for c in df.columns if "defect" in c.lower()
                     or "gene" in c.lower()), df.columns[1])
        for v in df[gcol].dropna():
            for sym in str(v).replace("/", " ").replace(",", " ").split():
                if sym.isupper() and 2 <= len(sym) <= 12:
                    iei.add(sym)
    tabs["_iei"] = iei
    return tabs


@lru_cache(maxsize=1)
def flag_columns() -> list:
    cols = list(_GENE_LIST_FLAGS.values())
    cols += ["is_immune_effector", "effector_category",
             "is_immunodeficiency", "druggable_class"]
    return cols


def annotate(df: pd.DataFrame, target_col: str = "target") -> pd.DataFrame:
    """Add annotation columns to a per-knockdown DataFrame, joined on target."""
    t = _tables()
    tgt = df[target_col].astype("string")

    for col, symset in ((c, t[c]) for c in _GENE_LIST_FLAGS.values()):
        df[col] = tgt.isin(symset).fillna(False)

    df["is_immune_effector"] = tgt.isin(set(t["_effector_category"])).fillna(False)
    df["effector_category"] = tgt.map(t["_effector_category"])
    df["is_immunodeficiency"] = tgt.isin(t["_iei"]).fillna(False)

    # A single friendly "druggable class" label (first match wins).
    def klass(sym):
        for col, label in (("is_gpcr", "GPCR"), ("is_ion_channel", "Ion channel"),
                           ("is_catalytic_receptor", "Catalytic receptor"),
                           ("is_enzyme", "Enzyme")):
            if sym in t[col]:
                return label
        return None
    df["druggable_class"] = [klass(s) if isinstance(s, str) else None for s in df[target_col]]
    return df


def flags_for(symbol: str) -> dict:
    """Annotation chips for a single target gene, for the preview UI."""
    t = _tables()
    chips = []
    # druggable class (first match wins)
    for col, label in (("is_gpcr", "GPCR"), ("is_ion_channel", "Ion channel"),
                       ("is_catalytic_receptor", "Catalytic receptor"),
                       ("is_enzyme", "Enzyme")):
        if symbol in t[col]:
            chips.append({"label": label, "kind": "drug"})
            break
    if symbol in t["is_cytokine_receptor"]:
        chips.append({"label": "Cytokine receptor", "kind": "immune"})
    if symbol in t["_effector_category"]:
        chips.append({"label": t["_effector_category"][symbol] or "Immune effector", "kind": "immune"})
    if symbol in t["_iei"]:
        chips.append({"label": "Immunodeficiency gene", "kind": "immune"})
    if symbol in t["is_essential"]:
        chips.append({"label": "Essential (toxic to lose)", "kind": "warn"})
    if symbol in t["clinvar_pathogenic"]:
        chips.append({"label": "ClinVar disease", "kind": "disease"})
    elif symbol in t["gwas_associated"]:
        chips.append({"label": "GWAS-linked", "kind": "disease"})
    return {"target": symbol, "chips": chips}


def annotation_manifest() -> dict:
    """Summary of which annotation sources loaded, for provenance."""
    t = _tables()
    out = {c: len(t[c]) for c in _GENE_LIST_FLAGS.values()}
    out["immune_effector_genes"] = len(t["_effector_category"])
    out["immunodeficiency_genes"] = len(t["_iei"])
    return out
