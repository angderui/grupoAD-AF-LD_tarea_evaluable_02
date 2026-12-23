"""How many variants are left after each step of the workflow (table and bar chart).

Input:  results/{group}/table.tsv.gz, results/{group}/filtered/qc.tsv, results/{group}/filtered/rare_damaging.tsv,
        results/{group}/models/{model}.tsv (one per model), results/{group}/candidates.tsv
Output: results/{group}/plots/funnel.tsv (columns step, variants), results/{group}/plots/funnel.png
"""

import gzip
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def count_rows(path):
    """Number of data rows of a TSV file, compressed (.gz) or not, without the header."""
    raise NotImplementedError


def plot_funnel(funnel, out_path):
    """Horizontal bar chart of the variants left at each step (log scale), saved as PNG."""
    raise NotImplementedError


def main(steps, out_table, out_plot):
    """Count the variants of every step ({step name: TSV path}, in order), write the table and draw the chart."""
    raise NotImplementedError


# TODO: send the messages to the log (snakemake.log[0]) and call main() with the
#       input, output and params of the rule (snakemake.input, .output, .params)
