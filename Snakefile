import os
import glob
import pandas as pd

# Globals
SNAKEDIR = os.path.dirname(workflow.snakefile) + "/"
# if "output_dir" is not set =  $PWD/results
if not config.get("output_dir"):
    config["output_dir"] = os.getcwd() + "/results"

OUTPUTDIR = config["output_dir"]

LOGDIR = config["output_dir"] + "/logs"
os.makedirs(LOGDIR, exist_ok=True)

# Load sample information from either input_glob or input_table
def load_samples():
    if config.get("input_table"):
        df = pd.read_csv(config["input_table"], sep="\t", dtype=str)
        missing = {"sample_id", "path"} - set(df.columns)
        if missing:
            raise ValueError(f"input_table is missing column(s): {', '.join(sorted(missing))}")
        ids, paths = list(df["sample_id"]), list(df["path"])
    elif config.get("input_glob"):
        paths = sorted(glob.glob(config["input_glob"]))
        ids = [os.path.basename(f).split(".")[0] for f in paths]
    else:
        raise ValueError("Provide either input_glob or input_table (config file or --config).")
    if not paths:
        raise ValueError(f"No input files found for: {config.get('input_table') or config.get('input_glob')}")
    dups = sorted({i for i in ids if ids.count(i) > 1})
    if dups:
        raise ValueError(f"Duplicated sample IDs: {', '.join(dups)}. Use input_table to set unique IDs.")
    return dict(zip(ids, paths))

sample_dict = load_samples()
sample_ids = list(sample_dict.keys())
genome_build = config["genome_build"]

region_mapping = {
    "GRCh38": "chr19:44399792-45399826",
    "GRCh37": "chr19:44903049-45903083",
    "hg19": "chr19:44903049-45903083",
    "b37": "19:44903049-45903083"
}
if genome_build not in region_mapping:
    raise ValueError(f"genome_build must be one of: {', '.join(region_mapping)} (got '{genome_build}')")

# With config pixi=True each R step runs in its pixi environment (see pixi.toml);
# otherwise tools come from PATH or from the rule's conda env (--sdm conda).
def pixi_env(name):
    return f"pixi run --frozen --manifest-path {SNAKEDIR}pixi.toml -e {name} " if config.get("pixi") else ""

SUBSET = OUTPUTDIR + "/{sample}/{sample}." + genome_build + ".TOMM40.bam"

def cram_lookup(wildcards):
    return sample_dict[wildcards.sample]

rule all:
    input:
        expand(OUTPUTDIR + "/HipSTR/{sample}.TOMM40polyT.maxflankindel09.vcf.gz", sample=sample_ids),
        expand(OUTPUTDIR + "/jellyfish/{sample}/{sample}.polyT_kmer.txt", sample=sample_ids),
        expand(OUTPUTDIR + "/ExpansionHunter/{sample}/{sample}.expansionHunter.vcf", sample=sample_ids),
        expand(OUTPUTDIR + "/GangSTR/{sample}/{sample}.GangSTR.vcf", sample=sample_ids),
        expand(OUTPUTDIR + "/features/{sample}_features.txt", sample=sample_ids),
        expand(OUTPUTDIR + "/predictions/{sample}.tomm40_prediction.txt", sample=sample_ids),
        OUTPUTDIR + "/predictions/tomm40_predictions_summary.tsv"

rule subset_cram:
    output:
        bam=temp(SUBSET),
        index=temp(SUBSET + ".bai")
    input:
        cram=cram_lookup,
        ref_fasta=config["ref_fasta"]
    log:
        LOGDIR + "/subset_cram_{sample}.log"
    params:
        region=region_mapping[genome_build]
    threads: 2
    conda:
        SNAKEDIR + "envs/samtools.yaml"
    shell:
        """
        # BAM, not CRAM: the HipSTR/GangSTR/ExpansionHunter builds use older htslib versions that
        # cannot read CRAM 3.1 (samtools >= 1.22 default) and fail on some CRAM 3.0 slices
        samtools view -@ {threads} -h -T {input.ref_fasta} -b -o {output.bam} {input.cram} {params.region} 2> {log}
        samtools index {output.bam} 2>> {log}
        """

rule hipstr:
    output:
        vcf=OUTPUTDIR + "/HipSTR/{sample}.TOMM40polyT.maxflankindel09.vcf.gz"
    input:
        bam=SUBSET,
        index=SUBSET + ".bai",
        fasta=config["ref_fasta"],
        bed=SNAKEDIR + "resources/HipSTR.tomm40." + genome_build + ".bed"
    log:
        LOGDIR + "/hipstr_{sample}.log"
    params:
        min_reads=15
    conda:
        SNAKEDIR + "envs/hipstr.yaml"
    shell:
        """
        HipSTR \
            --bams {input.bam} \
            --fasta {input.fasta} \
            --regions {input.bed} \
            --str-vcf {output.vcf} \
            --min-reads {params.min_reads} \
            --output-filters \
            --max-flank-indel 0.9  &> {log}
        """

# Poly-T k-mer counts (k = 3..50) over the primary reads of the TOMM40 subset.
# Replaces `strling pull_region` + 48 jellyfish count/query runs with the same counts in one pass
# (pull_region on the subset keeps the primary alignments; see scripts/count_polyT.py).
rule polyT_kmer:
    output:
        kmer_count=OUTPUTDIR + "/jellyfish/{sample}/{sample}.polyT_kmer.txt"
    input:
        bam=SUBSET,
        index=SUBSET + ".bai",
        ref_fasta=config["ref_fasta"],
        script=SNAKEDIR + "scripts/count_polyT.py"
    log:
        LOGDIR + "/polyT_kmer_{sample}.log"
    conda:
        SNAKEDIR + "envs/samtools.yaml"
    shell:
        """
        set -o pipefail
        samtools fasta --reference {input.ref_fasta} -F 0x900 {input.bam} 2> {log} \
            | python {input.script} > {output.kmer_count} 2>> {log}
        """

rule expansion_hunter:
    output:
        OUTPUTDIR + "/ExpansionHunter/{sample}/{sample}.expansionHunter.vcf"
    input:
        bam=SUBSET,
        index=SUBSET + ".bai",
        ref_fasta=config["ref_fasta"],
        expansion_hunter_locus=SNAKEDIR + "resources/expansionHunter.tomm40." + genome_build + ".json"
    log:
        LOGDIR + "/expansion_hunter_{sample}.log"
    params:
        prefix=lambda wildcards, output: output[0].removesuffix(".vcf")
    conda:
        SNAKEDIR + "envs/expansionhunter.yaml"
    shell:
        """
        ExpansionHunter --reads {input.bam} \
            --reference {input.ref_fasta} \
            --variant-catalog {input.expansion_hunter_locus} \
            --output-prefix {params.prefix} \
            --analysis-mode streaming &> {log}
        """

rule gangstr:
    output:
        OUTPUTDIR + "/GangSTR/{sample}/{sample}.GangSTR.vcf"
    input:
        bam=SUBSET,
        index=SUBSET + ".bai",
        ref_fasta=config["ref_fasta"],
        regions=SNAKEDIR + "resources/GangSTR.tomm40." + genome_build + ".bed"
    log:
        LOGDIR + "/gangstr_{sample}.log"
    params:
        prefix=lambda wildcards, output: output[0].removesuffix(".vcf")
    conda:
        SNAKEDIR + "envs/gangstr.yaml"
    shell:
        """
        GangSTR --bam {input.bam} \
            --ref {input.ref_fasta} \
            --targeted \
            --regions {input.regions} \
            --output-readinfo \
            --include-ggl \
            --out {params.prefix} &> {log}
        """

rule generate_features:
    input:
        expansionhunter=OUTPUTDIR + "/ExpansionHunter/{sample}/{sample}.expansionHunter.vcf",
        gangstr=OUTPUTDIR + "/GangSTR/{sample}/{sample}.GangSTR.vcf",
        jellyfish=OUTPUTDIR + "/jellyfish/{sample}/{sample}.polyT_kmer.txt",
        script=SNAKEDIR + "scripts/process_features.R",
        script_lib=SNAKEDIR + "scripts/feature_parsing_functions.R",
        MLP_model1=SNAKEDIR + "resources/hap_classifier.RData",
        MLP_model2=SNAKEDIR + "resources/hap_classifier_3.RData"
    output:
        OUTPUTDIR + "/features/{sample}_features.txt"
    log:
        LOGDIR + "/generate_features_{sample}.log"
    params:
        run=pixi_env("r-features")
    conda:
        SNAKEDIR + "envs/R.yaml"
    shell:
        """
        {params.run}Rscript {input.script} \
            --script_lib {input.script_lib} \
            --run_id {wildcards.sample} \
            --expansionhunter {input.expansionhunter} \
            --gangstr {input.gangstr} \
            --jellyfish {input.jellyfish} \
            --MLP_model1 {input.MLP_model1} \
            --MLP_model2 {input.MLP_model2} \
            --output {output} &> {log}
        """

rule predict_tomm40:
    input:
        features=OUTPUTDIR + "/features/{sample}_features.txt",
        script=SNAKEDIR + "scripts/predict_tomm40.R",
        model=SNAKEDIR + "resources/model_fit.RData"
    output:
        prediction=OUTPUTDIR + "/predictions/{sample}.tomm40_prediction.txt"
    params:
        run=pixi_env("r-predict")
    log:
        LOGDIR + "/predict_tomm40_{sample}.log"
    conda:
        SNAKEDIR + "envs/R_predict.yaml"
    shell:
        """
        {params.run}Rscript {input.script} --features {input.features} \
            --model {input.model} \
            --sample_id {wildcards.sample} \
            --output {output.prediction} &> {log}
        """

rule summarize_predictions:
    input:
        predictions=expand(OUTPUTDIR + "/predictions/{sample}.tomm40_prediction.txt", sample=sample_ids)
    output:
        summary=OUTPUTDIR + "/predictions/tomm40_predictions_summary.tsv"
    log:
        LOGDIR + "/summarize_predictions.log"
    run:
        columns_to_keep = [
            "sample_id", "A1", "A2", "hap_T", "tomm40_cat_A1", "tomm40_cat_A2", "tomm40_genotype"
        ]
        combined_df = pd.concat([pd.read_csv(f, sep="\t") for f in input.predictions], ignore_index=True)
        combined_df[columns_to_keep].to_csv(output.summary, sep="\t", index=False)
        with open(log[0], "w") as fh:
            print("[INFO] Summary of", len(combined_df), "samples written to", output.summary, file=fh)
