"""Genotype QC: keep the variants carried by the proband whose genotypes are reliable in the whole trio.

Input:  results/{group}/table.tsv.gz (a row per variant; {sample}_GT, _DP, _GQ, _AD columns), data/{group}/{group}.ped
Output: results/{group}/filtered/qc.tsv (variant columns; genotype columns as {role}_gt, _dp, _gq, _ab (AB rounded to 2 decimals), role = probando/padre/madre)
"""

import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import ROLES, read_ped


def normalise_gt(gt):
    """Genotypes without phase or allele order: "0|1" and "1/0" -> "0/1", "1|1" -> "1/1"."""
    raise NotImplementedError


def allele_balance(ad):
    """Fraction of ALT reads, alt / (ref + alt), from an AD column such as "15,14"."""
    raise NotImplementedError


def passes_qc(gt, dp, gq, ab, qc):
    """True where a member has a complete genotype (0/0, 0/1, 1/1) with DP >= min_dp, GQ >= min_gq,
    het_ab[0] <= AB <= het_ab[1] if 0/1 and AB >= hom_ab if 1/1 (exact AB: round only in the output)."""
    raise NotImplementedError


def main(table_path, ped_path, qc, out_path):
    """Apply FILTER and the QC to the three members, then keep the variants carried by the proband (0/1 or 1/1)."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
