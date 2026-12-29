from snakemake.utils import min_version

min_version("9.0")

MODELS = config["models"]

wildcard_constraints:
    group="[^/]+",
    model="|".join(MODELS),