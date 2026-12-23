"""Variants of the proband that fit one inheritance model (the {model} wildcard).

Input:  results/{group}/filtered/rare_damaging.tsv
Output: results/{group}/models/{model}.tsv (same columns, plus model and origin: "de novo", "padre + madre", "padre" or "madre")
"""

import sys

import pandas as pd


def de_novo(table, max_af_dominant):
    """0/1 in the proband, 0/0 in both parents and max_af below max_af_dominant (origin "de novo")."""
    raise NotImplementedError


def recessive_hom(table):
    """1/1 in the proband and 0/1 in both parents (origin "padre + madre")."""
    raise NotImplementedError


def comp_het(table):
    """Two or more 0/1 variants in the same gene: at least one only from the father and one only from the mother
    (origin "padre" or "madre"), sorted by SYMBOL and pos."""
    raise NotImplementedError


def main(in_path, model, max_af_dominant, out_path):
    """Apply the model named by the wildcard and write its variants with the model and origin columns."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
#       and the model of the wildcard (snakemake.wildcards.model)
