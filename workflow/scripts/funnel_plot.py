"""How many variants are left after each step of the workflow (table and bar chart).

Input:  results/{group}/table.tsv.gz, results/{group}/filtered/qc.tsv, results/{group}/filtered/rare_damaging.tsv,
        results/{group}/models/{model}.tsv (one per model), results/{group}/candidates.tsv
Output: results/{group}/plots/funnel.tsv (columns step, variants), results/{group}/plots/funnel.png
"""

import gzip
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Redirect stdout and stderr to the Snakemake log file (line-buffered).
log_path = Path(snakemake.log[0])
log_path.parent.mkdir(parents=True, exist_ok=True)
log_fh = open(log_path, "w", encoding="utf-8", buffering=1)
sys.stdout = sys.stderr = log_fh


def count_rows(path):
    """Number of data rows of a TSV file, compressed (.gz) or not, without the header."""
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8") as fh:
        header = fh.readline()
        if not header:
            return 0
        return sum(1 for line in fh if line.strip())


def plot_funnel(funnel, out_path):
    """Horizontal bar chart of the variants left at each step (log scale), saved as PNG."""
    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)

    plot_df = funnel.iloc[::-1].reset_index(drop=True)
    plot_vals = plot_df["variants"].clip(lower=0.5)

    fig, ax = plt.subplots(figsize=(8, max(4.5, 0.55 * len(plot_df) + 1.5)))
    bars = ax.barh(plot_df["step"], plot_vals)
    ax.set_xscale("log")
    ax.set_xlabel("Variants (log scale)")
    ax.set_ylabel("Step")
    ax.set_title("Variant filtering funnel")
    ax.grid(axis="x", which="both", linestyle="--", alpha=0.4)

    for bar, real_count in zip(bars, plot_df["variants"]):
        x_pos = max(float(real_count), 0.5) * 1.15
        ax.text(
            x_pos,
            bar.get_y() + bar.get_height() / 2,
            str(int(real_count)),
            va="center",
            fontsize=9,
        )

    fig.tight_layout()
    fig.savefig(out_file, dpi=200)
    plt.close(fig)


def main(steps, out_table, out_plot):
    """Count the variants of every step ({step name: TSV path}, in order), write the table and draw the chart."""
    rows = []
    for step_name, path in steps.items():
        n = count_rows(path)
        print(f"{step_name}: {n}")
        rows.append({"step": step_name, "variants": n})

    funnel = pd.DataFrame(rows, columns=["step", "variants"])

    out_tbl = Path(out_table)
    out_tbl.parent.mkdir(parents=True, exist_ok=True)
    funnel.to_csv(out_tbl, sep="\t", index=False)

    plot_funnel(funnel, out_plot)
    print(f"Wrote {out_tbl} and {out_plot}")


steps_map = {
    "vcf_table": snakemake.input.table,
    "genotype_qc": snakemake.input.qc,
    "frequency_impact": snakemake.input.rare_damaging,
}
for model_name, model_path in zip(snakemake.params.models, snakemake.input.models):
    steps_map[f"model_{model_name}"] = model_path
steps_map["candidates"] = snakemake.input.candidates

try:
    main(
        steps_map,
        snakemake.output.table,
        snakemake.output.plot,
    )
finally:
    sys.stdout.flush()
    sys.stderr.flush()
    log_fh.close()