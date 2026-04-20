"""
GATK Variant Calling Workflow for Coccinella septempunctata
===========================================================

This Snakemake workflow implements GATK best practices for variant calling
on the ladybird beetle (Coccinella septempunctata) genome assembly GCA_907165205.1.

Input requirements:
- Directory containing sorted, duplicate-marked BAM files (samplename_final.bam format)
- Reference genome FASTA file and associated indices (.fai, .dict)

Output:
- Individual GVCF files for each sample
- Joint-called VCF file with filtered variants
"""

import os
import glob
import re
from pathlib import Path
import pandas as pd

# Load configuration
configfile: "config/config.yaml"

# Function to extract sample names from BAM files
def get_samples():
    """Extract sample names from BAM files in the specified directory."""
    bam_dir = config["bam_directory"]
    pattern = config["sample_pattern"]
    
    bam_files = glob.glob(os.path.join(bam_dir, "*.bam"))
    samples = []
    
    for bam_file in bam_files:
        basename = os.path.basename(bam_file)
        if re.search(pattern, basename):
            # Extract sample name by removing _final.bam suffix
            sample_name = re.sub(pattern, "", basename)
            samples.append(sample_name)
    
    if not samples:
        raise ValueError(f"No BAM files found matching pattern '{pattern}' in directory '{bam_dir}'")
    
    return sorted(samples)

# Function to extract chromosomes/contigs from reference index
def get_chromosomes():
    """Extract chromosome/contig names from reference .fai file."""
    ref_fai = os.path.join(config["reference"]["index_dir"], 
                          os.path.basename(config["reference"]["genome"]) + ".fai")
    
    chromosomes = []
    try:
        with open(ref_fai, 'r') as f:
            for line in f:
                if line.strip():
                    chrom = line.split('\t')[0]
                    chromosomes.append(chrom)
    except FileNotFoundError:
        raise FileNotFoundError(f"Reference index file not found: {ref_fai}")
    
    if not chromosomes:
        raise ValueError(f"No chromosomes found in reference index file: {ref_fai}")
    
    return sorted(chromosomes)

def read_samplesheet(config):
    return pd.read_csv(config["samplesheet"])

# Get sample and chromosome lists
SAMPLES = get_samples()
SAMPLEDATA = read_samplesheet(config)
CHROMOSOMES = get_chromosomes()

# Define output files
rule all:
    input:
        # Final filtered VCF
        expand("{output_dir}/variants/filtered_variants.vcf.gz", output_dir=config["output_dir"]),
        expand("{output_dir}/variants/filtered_variants.vcf.gz.tbi", output_dir=config["output_dir"])


rule index_reference:
    input:
        ref = config["reference"]["genome"]
    output:
        expand(config["reference"]["genome"].{ext}, ext=["0123", "pac", "bwt.2bit.64", "ann", "amb", "fai"])
    conda:
        "workflow/envs/bwa.yaml"
    shell:
        """
        bwa index {input.ref}
        samtools faidx {input.ref}
        """

rule sort_reads:
    input:
        r1 = lambda wildcards: os.path.join(config["reads_directory"], f"{wildcards.sample}_R1.fastq.gz"),
        r2 = lambda wildcards: os.path.join(config["reads_directory"], f"{wildcards.sample}_R2.fastq.gz")
    output:
        r1_sorted = temp("{output_dir}/sorted_reads/{sample}_R1_sorted.fastq.gz"),
        r2_sorted = temp("{output_dir}/sorted_reads/{sample}_R2_sorted.fastq.gz")
    conda:
        "workflow/envs/fastp.yaml"
    shell:
        """
        sortbyname.sh in={input.r1} out={output.r1} &> {log}
        sortbyname.sh in={input.r2} out={output.r2} 
        """
    
rule fastp:
    input:
        r1 = "{output_dir}/sorted_reads/{sample}_R1_sorted.fastq.gz",
        r2 = "{output_dir}/sorted_reads/{sample}_R2_sorted.fastq.gz"
    output:
        r1_out = "{output_dir}/filtered_reads/{sample}_R1_filtered.fastq.gz",
        r2_out = "{output_dir}/filtered_reads/{sample}_R2_filtered.fastq.gz"
    conda:
        "workflow/envs/fastp.yaml"
    log:
        "logs/fastp/{sample}.log"
    threads: config["resources"]["threads"]
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1_out} --out2 {output.r2_out} \
        --thread {threads} \
        --detect_adapter_for_pe \
        -h /dev/null \
        &>{log}
        """

rule bwa:
    input:
        ref = config["reference"]["genome"],
        r1_out = "{output_dir}/filtered_reads/{sample}_R1_filtered.fastq.gz",
        r2_out = "{output_dir}/filtered_reads/{sample}_R2_filtered.fastq.gz",
        indices = expand(config["reference"]["genome"].{ext}, ext=["0123", "pac", "bwt.2bit.64", "ann", "amb", "fai"]),
    output:


# Rule to call variants with HaplotypeCaller per chromosome
rule haplotype_caller_by_chromosome:
    input:
        bam = lambda wildcards: os.path.join(config["bam_directory"], f"{wildcards.sample}_final.bam"),
        bai = lambda wildcards: os.path.join(config["bam_directory"], f"{wildcards.sample}_final.bam.bai"),
        ref = config["reference"]["genome"],
        ref_fai = lambda wildcards: os.path.join(config["reference"]["index_dir"], os.path.basename(config["reference"]["genome"]) + ".fai"),
        ref_dict = lambda wildcards: os.path.join(config["reference"]["index_dir"], os.path.splitext(os.path.basename(config["reference"]["genome"]))[0] + ".dict")
    output:
        gvcf = "{output_dir}/gvcfs_by_chr/{sample}/{chromosome}.g.vcf.gz",
        idx = "{output_dir}/gvcfs_by_chr/{sample}/{chromosome}.g.vcf.gz.tbi"
    params:
        java_opts = config["resources"]["java_opts"],
        emit_ref_confidence = config["gatk"]["haplotypecaller"]["emit_ref_confidence"],
        min_base_quality = config["gatk"]["haplotypecaller"]["min_base_quality_score"],
        annotations = lambda wildcards: " ".join([f"-A {ann}" for ann in config["gatk"]["haplotypecaller"]["annotations"]]),
        interval = lambda wildcards: f"-L {wildcards.chromosome}"
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 720  # 12 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        gatk --java-options '{params.java_opts}' HaplotypeCaller \\
            -R {input.ref} \\
            -I {input.bam} \\
            -O {output.gvcf} \\
            -ERC {params.emit_ref_confidence} \\
            --min-base-quality-score {params.min_base_quality} \\
            {params.annotations} \\
            {params.interval} \\
            --native-pair-hmm-threads {threads}
        """

# Rule to merge chromosome GVCFs into sample-level GVCFs
rule merge_sample_gvcfs:
    input:
        gvcfs = lambda wildcards: expand("{output_dir}/gvcfs_by_chr/{sample}/{chromosome}.g.vcf.gz", 
                                       output_dir=wildcards.output_dir, 
                                       sample=wildcards.sample, 
                                       chromosome=CHROMOSOMES),
        ref = config["reference"]["genome"]
    output:
        gvcf = "{output_dir}/gvcfs/{sample}.g.vcf.gz",
        idx = "{output_dir}/gvcfs/{sample}.g.vcf.gz.tbi"
    params:
        java_opts = config["resources"]["java_opts"],
        input_args = lambda wildcards, input: " ".join([f"-I {gvcf}" for gvcf in input.gvcfs])
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 120  # 2 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        gatk --java-options '{params.java_opts}' MergeVcfs \\
            {params.input_args} \\
            -O {output.gvcf} \\
            -R {input.ref}
        """

# Rule to create GenomicsDB workspace per chromosome
rule genomics_db_import_by_chromosome:
    input:
        gvcfs = expand("{output_dir}/gvcfs/{sample}.g.vcf.gz", sample=SAMPLES, output_dir=config["output_dir"]),
        ref = config["reference"]["genome"]
    output:
        db = directory("{output_dir}/genomics_db/{chromosome}")
    params:
        java_opts = config["resources"]["java_opts"],
        batch_size = config["gatk"]["genomicsdb"]["batch_size"],
        gvcf_args = lambda wildcards, input: " ".join([f"-V {gvcf}" for gvcf in input.gvcfs]),
        interval = lambda wildcards: f"-L {wildcards.chromosome}"
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 480  # 8 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        export TILEDB_DISABLE_FILE_LOCKING=1
        gatk --java-options '{params.java_opts}' GenomicsDBImport \\
            {params.gvcf_args} \\
            --genomicsdb-workspace-path {output.db} \\
            --batch-size {params.batch_size} \\
            {params.interval}
        """

# Rule for joint genotyping per chromosome
rule genotype_gvcfs_by_chromosome:
    input:
        db = "{output_dir}/genomics_db/{chromosome}",
        ref = config["reference"]["genome"]
    output:
        vcf = "{output_dir}/variants_by_chr/{chromosome}.vcf.gz",
        idx = "{output_dir}/variants_by_chr/{chromosome}.vcf.gz.tbi"
    params:
        java_opts = config["resources"]["java_opts"],
        annotations = lambda wildcards: " ".join([f"-A {ann}" for ann in config["gatk"]["genotype_gvcfs"]["annotations"]]),
        interval = lambda wildcards: f"-L {wildcards.chromosome}"
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 360  # 6 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        gatk --java-options '{params.java_opts}' GenotypeGVCFs \\
            -R {input.ref} \\
            -V gendb://{input.db} \\
            -O {output.vcf} \\
            {params.annotations} \\
            {params.interval}
        """

# Rule to merge chromosome VCFs into final raw VCF
rule merge_chromosome_vcfs:
    input:
        vcfs = lambda wildcards: expand("{output_dir}/variants_by_chr/{chromosome}.vcf.gz", 
                                       output_dir=wildcards.output_dir, 
                                       chromosome=CHROMOSOMES),
        ref = config["reference"]["genome"]
    output:
        vcf = "{output_dir}/variants/raw_variants.vcf.gz",
        idx = "{output_dir}/variants/raw_variants.vcf.gz.tbi"
    params:
        java_opts = config["resources"]["java_opts"],
        input_args = lambda wildcards, input: " ".join([f"-I {vcf}" for vcf in input.vcfs])
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 120  # 2 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        gatk --java-options '{params.java_opts}' MergeVcfs \\
            {params.input_args} \\
            -O {output.vcf} \\
            -R {input.ref}
        """

# Rule to filter variants
rule filter_variants:
    input:
        vcf = "{output_dir}/variants/raw_variants.vcf.gz",
        ref = config["reference"]["genome"]
    output:
        vcf = "{output_dir}/variants/filtered_variants.vcf.gz",
        idx = "{output_dir}/variants/filtered_variants.vcf.gz.tbi"
    params:
        java_opts = config["resources"]["java_opts"],
        filter_expressions = lambda wildcards: " ".join([
            f'--filter-name "{filt["name"]}" --filter-expression "{filt["expression"]}"'
            for filt in config["filtering"]["filters"]
        ]),
        create_index = "--create-output-variant-index" if config["filtering"]["create_output_variant_index"] else ""
    resources:
        mem_mb = config["resources"]["memory_gb"] * 1024,
        runtime = 180  # 3 hours
    threads: config["resources"]["threads"]
    conda:
        "workflow/envs/gatk.yaml"
    shell:
        """
        gatk --java-options '{params.java_opts}' VariantFiltration \\
            -R {input.ref} \\
            -V {input.vcf} \\
            -O {output.vcf} \\
            {params.filter_expressions} \\
            {params.create_index}
        """