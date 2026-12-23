# Tarea evaluable 02: variant prioritisation in a trio (Python skeleton)

Skeleton of the Snakemake workflow. Rename the folder to `grupoXX_tarea_evaluable_02`
and fill in everything marked `TODO`: the rules in `workflow/rules/` and the functions
in `workflow/scripts/`. Only `vcf_to_table` is complete. The statement
(`tarea_evaluable_02.pdf`) says what each step must do; replace this README with your
own (group, case, language, how to run, Contributions).

## Data

Unpack the package of your case into `data/` (it is not uploaded to GitHub):

```bash
mkdir -p data && tar -xzf GXX.tar.gz -C data/   # data/GXX/GXX.trio.vep.vcf.gz, .tbi, GXX.ped, ...
```

Then set `group` and `hpo_terms` in `config/config.yaml`.

## Run

```bash
conda env create -p ./.venv -f environment.yml
conda activate ./.venv
snakemake -n                 # dry-run
snakemake                    # run (profile workflow/profiles/default: conda, 4 cores)
snakemake --rulegraph | dot -Tpng > results/rulegraph.png
```

The paths are written in each rule with the `{group}` wildcard; `rule all` sets it from
`config/config.yaml`, so the outputs go to `results/GXX/` and the logs to `logs/GXX/`.

## Layout

```
config/config.yaml          parameters (group, HPO terms, thresholds, score weights)
workflow/Snakefile          rule all + include
workflow/rules/             table.smk (done), filters.smk, ranking.smk, common.smk
workflow/scripts/           one Python script per rule; common.py with shared helpers
workflow/envs/              conda environments of the rules
```
