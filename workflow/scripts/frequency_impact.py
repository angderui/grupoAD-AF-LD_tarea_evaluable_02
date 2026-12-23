"""Rare variants with a protein impact or a ClinVar pathogenic / likely pathogenic label.

Input:  results/{group}/filtered/qc.tsv
Output: results/{group}/filtered/rare_damaging.tsv (same columns, plus max_af = MAX_AF as a number, 0 if absent from gnomAD, and clinvar_plp as True/False)
"""

import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import is_clinvar_plp, to_float


def is_rare(max_af, threshold):
    """True where max_af (MAX_AF as a number, already 0 if absent from gnomAD) is below the threshold."""
    raise NotImplementedError


def is_damaging(impact, clinvar_plp, impacts):
    """True where the VEP IMPACT is one of the impacts kept, or the variant is ClinVar P/LP."""
    raise NotImplementedError


def main(in_path, filters, out_path):
    """Keep the rare variants that are damaging and write them with the max_af and clinvar_plp columns."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
