# Genotype quality (block A), frequency and impact (block C), inheritance models (block B)


rule genotype_qc:
    # Variants carried by the proband whose genotypes pass the QC (config["qc"]) in the trio
    input:
        table="results/{group}/table.tsv.gz", 
        ped="data/{group}/{group}.ped",
    output:
        "results/{group}/filtered/qc.tsv",
    log:
        "logs/{group}/genotype_qc.log",
    conda:
        "../envs/python.yaml"
    params:
        qc=config["qc"],
    script:
        "../scripts/genotype_qc.py"
   


rule frequency_impact:
    # Rare variants (config["filters"]) with HIGH/MODERATE impact or ClinVar P/LP
    # TODO: input, log, conda, params and script
    output:
        "results/{group}/filtered/rare_damaging.tsv",


rule inheritance:
    # Variants that fit one inheritance model: a single rule for the three models
    # TODO: input, log, conda, params and script
    output:
        "results/{group}/models/{model}.tsv",
