"""Joins the inheritance models with the phenotype scores and ranks the candidates with a transparent score.

Input:  results/{group}/models/{model}.tsv (one per model), results/{group}/phenotype/gene_scores.tsv
Output: results/{group}/candidates.tsv (the top rows, best first; columns listed in the statement, starting with rank and score)
"""

from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import to_float

# Redirect stdout and stderr to the Snakemake log file (line-buffered).
log_path = Path(snakemake.log[0])
log_path.parent.mkdir(parents=True, exist_ok=True)
log_fh = open(log_path, "w", encoding="utf-8", buffering=1)
sys.stdout = sys.stderr = log_fh


REQUIRED_COLS = [
    "rank",
    "score",
    "model",
    "origin",
    "SYMBOL",
    "chrom",
    "pos",
    "ref",
    "alt",
    "Consequence",
    "IMPACT",
    "HGVSc",
    "HGVSp",
    "max_af",
    "ClinVar_CLNSIG",
    "REVEL",
    "am_class",
    "hpo_matched",
    "probando_gt",
    "padre_gt",
    "madre_gt",
]


def _clinvar_plp_series(df):
    """Return boolean Series for ClinVar P/LP (preferring clinvar_plp if present)."""
    if "clinvar_plp" in df.columns:
        return df["clinvar_plp"].astype(str).str.strip().str.lower().isin({"true", "1", "yes"})
    if "ClinVar_CLNSIG" not in df.columns:
        return pd.Series(False, index=df.index)
    clnsig = df["ClinVar_CLNSIG"].astype(str).str.lower()
    has_plp = clnsig.str.contains("pathogenic", regex=False) & ~clnsig.str.contains(
        "benign|likely_benign", regex=True
    )
    no_conflict = ~clnsig.str.contains("conflicting", regex=False)
    return has_plp & no_conflict


def add_phenotype(models, genes):
    """Add hpo_matched (0 if the gene has none of the patient's terms) and hpo_terms to every variant."""
    if models.empty:
        out = models.copy()
        if "hpo_matched" not in out.columns:
            out["hpo_matched"] = pd.Series(dtype=int)
        if "hpo_terms" not in out.columns:
            out["hpo_terms"] = pd.Series(dtype=str)
        return out

    if genes.empty:
        out = models.copy()
        out["hpo_matched"] = 0
        out["hpo_terms"] = ""
        return out

    g = genes.copy()
    g["hpo_matched"] = pd.to_numeric(g["hpo_matched"], errors="coerce").fillna(0).astype(int)
    if "hpo_terms" not in g.columns:
        g["hpo_terms"] = ""
    g = g.groupby("SYMBOL", as_index=False).agg({"hpo_matched": "max", "hpo_terms": "first"})

    merged = models.merge(g[["SYMBOL", "hpo_matched", "hpo_terms"]], on="SYMBOL", how="left")
    merged["hpo_matched"] = pd.to_numeric(merged["hpo_matched"], errors="coerce").fillna(0).astype(int)
    merged["hpo_terms"] = merged["hpo_terms"].fillna("")
    return merged


def score(table, weights, revel_min, n_terms):
    """Score of each variant: the weights of ClinVar P/LP, IMPACT, REVEL, AlphaMissense and the HPO overlap, rounded to 2 decimals."""
    if table.empty:
        return pd.Series(dtype=float)

    w_clinvar = float(weights.get("clinvar_plp", 0.0))
    w_high = float(weights.get("impact_high", 0.0))
    w_mod = float(weights.get("impact_moderate", 0.0))
    w_revel = float(weights.get("revel", 0.0))
    w_am = float(weights.get("alphamissense", 0.0))
    w_pheno = float(weights.get("phenotype", 0.0))

    clinvar_flag = _clinvar_plp_series(table)
    impact = table["IMPACT"].astype(str).str.upper() if "IMPACT" in table.columns else pd.Series("", index=table.index)
    high_flag = impact.eq("HIGH")
    mod_flag = impact.eq("MODERATE")

    revel_vals = to_float(table["REVEL"]) if "REVEL" in table.columns else pd.Series(float("nan"), index=table.index)
    revel_flag = revel_vals.ge(float(revel_min)).fillna(False)

    am_class = table["am_class"].astype(str).str.strip().str.lower() if "am_class" in table.columns else pd.Series("", index=table.index)
    am_flag = am_class.eq("likely_pathogenic")

    hpo_matched = pd.to_numeric(table["hpo_matched"], errors="coerce").fillna(0.0)
    denom = max(int(n_terms), 1)
    pheno_score = w_pheno * (hpo_matched / denom)

    total = (
        w_clinvar * clinvar_flag.astype(float)
        + w_high * high_flag.astype(float)
        + w_mod * mod_flag.astype(float)
        + w_revel * revel_flag.astype(float)
        + w_am * am_flag.astype(float)
        + pheno_score
    )
    return total.round(2)


def main(model_paths, genes_path, weights, revel_min, n_terms, top, out_path):
    """Join the models (in the order of config["models"]), score them, sort by score and hpo_matched, best first,
    with a stable sort (other ties keep that order), and write the top ones with a rank column."""
    frames = []
    for p in model_paths:
        path = Path(p)
        model_name = path.stem
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        if "model" not in df.columns:
            df["model"] = model_name
        else:
            df["model"] = df["model"].replace("", model_name)
        print(f"Loaded {model_name}: {len(df)} rows")
        frames.append(df)

    genes = pd.read_csv(genes_path, sep="\t", dtype=str, keep_default_na=False)
    print(f"Loaded gene_scores: {len(genes)} rows")

    combined = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    if combined.empty:
        pd.DataFrame(columns=REQUIRED_COLS).to_csv(out_file, sep="\t", index=False)
        print("No model variants; wrote empty candidates.tsv with header.")
        return

    merged = add_phenotype(combined, genes)
    merged["score"] = score(merged, weights, revel_min, n_terms)

    ordered = merged.sort_values(
        by=["score", "hpo_matched"],
        ascending=[False, False],
        kind="mergesort",
    ).reset_index(drop=True)

    top_df = ordered.head(int(top)).copy()
    top_df.insert(0, "rank", range(1, len(top_df) + 1))

    for col in REQUIRED_COLS:
        if col not in top_df.columns:
            top_df[col] = ""

    extra_cols = [c for c in top_df.columns if c not in REQUIRED_COLS]
    top_df = top_df[REQUIRED_COLS + extra_cols]
    top_df.to_csv(out_file, sep="\t", index=False)
    print(f"Wrote {len(top_df)} candidates to {out_file}")


try:
    main(
        snakemake.input.models,
        snakemake.input.gene_scores,
        snakemake.params.weights,
        snakemake.params.revel_min,
        snakemake.params.n_hpo_terms,
        snakemake.params.top,
        snakemake.output[0],
    )
finally:
    sys.stdout.flush()
    sys.stderr.flush()
    log_fh.close()