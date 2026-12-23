"""Joins the inheritance models with the phenotype scores and ranks the candidates with a transparent score.

Input:  results/{group}/models/{model}.tsv (one per model), results/{group}/phenotype/gene_scores.tsv
Output: results/{group}/candidates.tsv (the top rows, best first; columns listed in the statement, starting with rank and score)
"""

import sys

import pandas as pd

sys.path.insert(0, snakemake.scriptdir)
from common import to_float


def add_phenotype(models, genes):
    """Add hpo_matched (0 if the gene has none of the patient's terms) and hpo_terms to every variant."""
    raise NotImplementedError


def score(table, weights, revel_min, n_terms):
    """Score of each variant: the weights of ClinVar P/LP, IMPACT, REVEL, AlphaMissense and the HPO overlap, rounded to 2 decimals."""
    raise NotImplementedError


def main(model_paths, genes_path, weights, revel_min, n_terms, top, out_path):
    """Join the models (in the order of config["models"]), score them, sort by score and hpo_matched, best first,
    with a stable sort (other ties keep that order), and write the top ones with a rank column."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
