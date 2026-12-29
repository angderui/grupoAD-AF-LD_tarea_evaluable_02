"""Rare variants with a protein impact or a ClinVar pathogenic / likely pathogenic label.

Input:  results/{group}/filtered/qc.tsv
Output: results/{group}/filtered/rare_damaging.tsv (same columns, plus max_af = MAX_AF as a number, 0 if absent from gnomAD, and clinvar_plp as True/False)
"""

from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import is_clinvar_plp, to_float

# Redirect stdout and stderr to the Snakemake log file (line-buffered).
log_path = Path(snakemake.log[0])
log_path.parent.mkdir(parents=True, exist_ok=True)
log_fh = open(log_path, "w", encoding="utf-8", buffering=1)
sys.stdout = sys.stderr = log_fh


def is_rare(max_af, threshold):
    """True where max_af (MAX_AF as a number, already 0 if absent from gnomAD) is below the threshold."""
    return pd.Series(max_af, copy=False).astype(float) < float(threshold)


def is_damaging(impact, clinvar_plp, impacts):
    """True where the VEP IMPACT is one of the impacts kept, or the variant is ClinVar P/LP."""
    impact_ok = pd.Series(impact, copy=False).isin(set(impacts))
    plp_ok = pd.Series(clinvar_plp, copy=False).astype(bool)
    return impact_ok | plp_ok


def main(in_path, filters, out_path):
    """Keep the rare variants that are damaging and write them with the max_af and clinvar_plp columns."""
    df = pd.read_csv(in_path, sep="\t", dtype=str, keep_default_na=False)
    print(f"Input variants: {len(df)}")

    max_af = to_float(df["MAX_AF"]).fillna(0.0)
    clinvar_plp = df["ClinVar_CLNSIG"].apply(is_clinvar_plp)

    df["max_af"] = max_af
    df["clinvar_plp"] = clinvar_plp

    rare_mask = is_rare(max_af, filters["max_af_recessive"])
    damaging_mask = is_damaging(df["IMPACT"], clinvar_plp, filters["impacts"])
    out_df = df[rare_mask & damaging_mask].copy()

    print(f"Rare (<{filters['max_af_recessive']}): {int(rare_mask.sum())}")
    print(f"Output rare_damaging: {len(out_df)}")

    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(out_file, sep="\t", index=False)


try:
    main(
        snakemake.input.table,
        snakemake.params.filters,
        snakemake.output[0],
    )
finally:
    sys.stdout.flush()
    sys.stderr.flush()
    log_fh.close()