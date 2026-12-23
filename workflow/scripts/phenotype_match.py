"""Phenotype score of each gene: how many of the patient's HPO terms HPO annotates to it.

Input:  resources/genes_to_phenotype.txt (HPO: ncbi_gene_id, gene_symbol, hpo_id, hpo_name, frequency, disease_id)
Output: results/{group}/phenotype/gene_scores.tsv (SYMBOL, hpo_matched, hpo_terms, diseases), sorted by hpo_matched, highest first
"""

import sys

import pandas as pd


def gene_scores(g2p, patient_terms):
    """One row per gene with at least one patient term: number of distinct patient terms matched, their names and the diseases."""
    raise NotImplementedError


def main(in_path, hpo_terms, out_path):
    """Read the HPO annotations, score the genes and write the table."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
