"""Genotype QC: keep the variants carried by the proband whose genotypes are reliable in the whole trio.

Input:  results/{group}/table.tsv.gz (a row per variant; {sample}_GT, _DP, _GQ, _AD columns), data/{group}/{group}.ped
Output: results/{group}/filtered/qc.tsv (variant columns; genotype columns as {role}_gt, _dp, _gq, _ab (AB rounded to 2 decimals), role = probando/padre/madre)
"""

import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import ROLES, read_ped


# Redirect stdout and stderr to the Snakemake log file
log = open(snakemake.log[0], "w")
sys.stdout = sys.stderr = log


table = snakemake.input.table
ped = snakemake.input.ped
qc = snakemake.params.qc # dict
output = snakemake.output[0]


def normalise_gt(gt):
    """Genotypes without phase or allele order: "0|1" and "1/0" -> "0/1", "1|1" -> "1/1"."""
    return gt.str.replace("|", "/", regex = False).replace("1/0","0/1")
    # regex = False indicates that "|" is a normal character not a regular expression. 


def allele_balance(ad):
    """Fraction of ALT reads, alt / (ref + alt), from an AD column (pd.Series) such as "15,14"."""
    parts = ad.str.split(",", expand=True).reindex(columns=[0, 1]) # Two columns
    ref = pd.to_numeric(parts[0], errors="coerce")
    alt = pd.to_numeric(parts[1], errors="coerce")
    return alt / (ref + alt)


def passes_qc(gt, dp, gq, ab, qc):
    """True where a member has a complete genotype (0/0, 0/1, 1/1) with DP >= min_dp, GQ >= min_gq,
    het_ab[0] <= AB <= het_ab[1] if 0/1 and AB >= hom_ab if 1/1 (exact AB: round only in the output)."""
    dp_ok = pd.to_numeric(dp, errors = "coerce") >= qc["min_dp"]
    gq_ok = pd.to_numeric(gq, errors = "coerce") >= qc["min_gq"]
    hom_ref = gt == "0/0"
    het = (gt == "0/1") & ab.between(qc["het_ab"][0], qc["het_ab"][1])
    hom_alt = (gt == "1/1") & (ab >= qc["hom_ab"])
    return dp_ok & gq_ok & (hom_ref | het | hom_alt)
    # The DP and GQ thresholds are met, and it has one of the three possible genotypes.


def main(table_path, ped_path, qc, out_path):
    """Apply FILTER and the QC to the three members, then keep the variants carried by the proband (0/1 or 1/1)."""

    table = pd.read_csv(table_path, sep="\t", dtype=str, keep_default_na=False)
    samples = read_ped(ped_path)  # {"role" : sample ID}

    keep = pd.Series(True, index=table.index) # All variants in 
    if qc["filter_pass"]:
        keep = table["filter"] == "PASS"

    sample_columns = []
    role_columns = {}

    for role in ROLES:
        sample = samples[role]
        gt = normalise_gt(table[f"{sample}_GT"])
        dp = table[f"{sample}_DP"]
        gq = table[f"{sample}_GQ"]
        ab = allele_balance(table[f"{sample}_AD"])
        keep &= passes_qc(gt, dp, gq, ab, qc) 
        # &= means "what was already there, plus this." If a role fails, it evaluates to False.

        role_columns[f"{role}_gt"] = gt
        role_columns[f"{role}_dp"] = dp
        role_columns[f"{role}_gq"] = gq
        role_columns[f"{role}_ab"] = ab.round(2)  # rounded only after the QC
        sample_columns += [f"{sample}_{field}" for field in ["GT", "DP", "GQ", "AD"]] # ancient columns

    result = table.drop(columns=sample_columns).assign(**role_columns) 
    # the ** operator unpacks the dictionary, such that each key becomes a column name
    
    keep &= result["probando_gt"].isin(["0/1", "1/1"]) # "probando" carries the variant
    result[keep].to_csv(out_path, sep="\t", index=False)
    print(f"{keep.sum()} of {len(table)} variants pass the QC")


main(table, ped, qc, output)