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
        mkdir -p "$(dirname "{output}")" "$(dirname "{log}")"
        tmp_file="{output}.tmp.$$"
        trap 'rm -f "$tmp_file"' EXIT
        {{
            printf "=== attempt %s (max_retries=%s) ===\\n" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "{retries}"
            curl -fsSL "{params.url}" -o "$tmp_file"
            mv "$tmp_file" "{output}"
        }} 2>>"{log}"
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
    input:
        models=expand("results/{{group}}/models/{model}.tsv", model=config["models"]),
        gene_scores="results/{group}/phenotype/gene_scores.tsv",
    output:
        "results/{group}/candidates.tsv",
    log:
        "logs/{group}/rank_candidates.log",
    conda:
        "../envs/python.yaml"
    params:
        weights=config["ranking"]["weights"],
        revel_min=config["ranking"]["revel_min"],
        top=config["ranking"]["top"],
        n_hpo_terms=len(config["hpo_terms"]),
    script:
        "../scripts/rank_candidates.py"


rule funnel_plot:
    # How many variants are left after each step
    input:
        table="results/{group}/table.tsv.gz",
        qc="results/{group}/filtered/qc.tsv",
        rare_damaging="results/{group}/filtered/rare_damaging.tsv",
        models=expand("results/{{group}}/models/{model}.tsv", model=config["models"]),
        candidates="results/{group}/candidates.tsv",
    output:
        table="results/{group}/plots/funnel.tsv",
        plot="results/{group}/plots/funnel.png",
    log:
        "logs/{group}/funnel_plot.log",
    conda:
        "../envs/python.yaml"
    params:
        models=config["models"],
    script:
        "../scripts/funnel_plot.py"