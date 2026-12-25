# Phenotype match (HPO), ranking of the candidates and funnel plot (block C)


rule download_hpo_genes:
    # Gene-phenotype associations of HPO (config["hpo_genes_url"])
    output:
        "resources/genes_to_phenotype.txt",
    log:
        expand("logs/{group}/download_hpo_genes.log", group=config["group"]),
    conda:
        "../envs/curl.yaml"
    params:
        url=config["hpo_genes_url"],
    retries: 3
    shell:
        """
        mkdir -p "$(dirname {output})" "$(dirname {log})"
        curl -fsSL "{params.url}" -o "{output}" 2>"{log}"
        """


rule phenotype_match:
    # For each gene, how many of the patient's HPO terms (config["hpo_terms"]) it has
    input:
        hpo="resources/genes_to_phenotype.txt",
    output:
        "results/{group}/phenotype/gene_scores.tsv",
    log:
        "logs/{group}/phenotype_match.log",
    conda:
        "../envs/python.yaml"
    params:
        hpo_terms=config["hpo_terms"],
    script:
        "../scripts/phenotype_match.py"


rule rank_candidates:
    # Variants of the three models with their score (config["ranking"]), best first
    # TODO: input (all the models, with expand(), and the gene scores), log, conda, params and script
    output:
        "results/{group}/candidates.tsv",


rule funnel_plot:
    # How many variants are left after each step
    # TODO: input (the table of every step), log, conda, params (the model names, to label the steps) and script
    output:
        table="results/{group}/plots/funnel.tsv",
        plot="results/{group}/plots/funnel.png",
