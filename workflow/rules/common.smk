from snakemake.utils import min_version

min_version("9.0")


wildcard_constraints:
    group="[^/]+",
    # TODO (block B): model, so that it only takes the values of config["models"]
