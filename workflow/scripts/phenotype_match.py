"""Phenotype score of each gene: how many of the patient's HPO terms HPO annotates to it.

Input:  resources/genes_to_phenotype.txt (HPO: ncbi_gene_id, gene_symbol, hpo_id, hpo_name, frequency, disease_id)
Output: results/{group}/phenotype/gene_scores.tsv (SYMBOL, hpo_matched, hpo_terms, diseases), sorted by hpo_matched, highest first
"""

from pathlib import Path
import sys
import pandas as pd

# Redirect stdout and stderr to the Snakemake log file (line-buffered).
log_path = Path(snakemake.log[0])
log_path.parent.mkdir(parents=True, exist_ok=True)
log_fh = open(log_path, "w", encoding="utf-8", buffering=1)
sys.stdout = sys.stderr = log_fh


def gene_scores(g2p, patient_terms):
    """One row per gene with at least one patient term: number of distinct patient terms matched, their names and the diseases."""
    terms_set = {str(t).strip() for t in patient_terms if str(t).strip()}
    cols = ["SYMBOL", "hpo_matched", "hpo_terms", "diseases"]
    if g2p.empty or not terms_set:
        return pd.DataFrame(columns=cols)

    sub = g2p[g2p["hpo_id"].isin(terms_set)].copy()
    if sub.empty:
        return pd.DataFrame(columns=cols)

    rows = []
    for symbol, grp in sub.groupby("gene_symbol", sort=False):
        matched_ids = sorted(grp["hpo_id"].unique())
        matched_names = sorted({n for n in grp["hpo_name"].unique() if n and n != "."})
        diseases = sorted({d for d in grp["disease_id"].unique() if d and d != "."})
        rows.append(
            {
                "SYMBOL": symbol,
                "hpo_matched": len(matched_ids),
                "hpo_terms": "; ".join(matched_names),
                "diseases": "; ".join(diseases),
            }
        )

    out = pd.DataFrame(rows, columns=cols)
    return out.sort_values(["hpo_matched", "SYMBOL"], ascending=[False, True], kind="mergesort").reset_index(drop=True)


def main(in_path, hpo_terms, out_path):
    """Read the HPO annotations, score the genes and write the table."""
    with open(in_path, "r", encoding="utf-8") as fh:
        first_line = fh.readline().strip()

    expected_cols = ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"]
    has_header = first_line.startswith("ncbi_gene_id") or first_line.startswith("#")
    if has_header:
        g2p = pd.read_csv(in_path, sep="\t", dtype=str, keep_default_na=False)
        if g2p.columns[0].startswith("#"):
            g2p = g2p.rename(columns={g2p.columns[0]: "ncbi_gene_id"})
    else:
        g2p = pd.read_csv(in_path, sep="\t", header=None, names=expected_cols, dtype=str, keep_default_na=False)

    scores = gene_scores(g2p, hpo_terms)
    print(f"Genes with >=1 HPO match: {len(scores)}")

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    scores.to_csv(out_file, sep="\t", index=False)


try:
    main(
        snakemake.input.hpo,
        snakemake.params.hpo_terms,
        snakemake.output[0],
    )
finally:
    sys.stdout.flush()
    sys.stderr.flush()
    log_fh.close()