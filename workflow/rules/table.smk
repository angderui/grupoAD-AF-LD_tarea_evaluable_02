# Block A. From the annotated VCF to one table: a row per variant, the VEP fields
# and the genotype fields of the three members. This rule is complete: use it as
# an example of a rule with explicit paths and the {group} wildcard (set in rule all).


rule vcf_to_table:
    input:
        vcf="data/{group}/{group}.trio.vep.vcf.gz",
        tbi="data/{group}/{group}.trio.vep.vcf.gz.tbi",
    output:
        "results/{group}/table.tsv.gz",
    log:
        "logs/{group}/vcf_to_table.log",
    conda:
        "../envs/bcftools.yaml"
    params:
        # VEP fields (CSQ) wanted, in this order (list them all: bcftools +split-vep -l)
        csq=[
            "SYMBOL",
            "Consequence",
            "IMPACT",
            "HGVSc",
            "HGVSp",
            "MAX_AF",
            "gnomADe_AF",
            "gnomADg_AF",
            "ClinVar_CLNSIG",
            "ClinVar_CLNREVSTAT",
            "ClinVar_CLNDN",
            "REVEL",
            "am_class",
            "am_pathogenicity",
            "SIFT",
            "PolyPhen",
        ],
    shell:
        """
        # Header: fixed columns, VEP fields, then GT/DP/GQ/AD of every sample
        fields="{params.csq}"
        samples=$(bcftools query -l {input.vcf})
        {{
            printf "chrom\\tpos\\tref\\talt\\tfilter"
            for f in $fields; do printf "\\t%s" $f; done
            for s in $samples; do printf "\\t%s_GT\\t%s_DP\\t%s_GQ\\t%s_AD" $s $s $s $s; done
            printf "\\n"
            format="%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER"
            for f in $fields; do format="$format\\t%$f"; done
            bcftools +split-vep {input.vcf} -f "$format[\\t%GT\\t%DP\\t%GQ\\t%AD]\\n"
        }} 2>{log} | gzip >{output}
        """
