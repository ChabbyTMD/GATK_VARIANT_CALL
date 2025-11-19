# GATK Variant Calling Workflow for *Coccinella septempunctata*

A Snakemake workflow implementing GATK best practices for variant calling on the ladybird beetle (*Coccinella septempunctata*) genome assembly GCA_907165205.1.

## Overview

This workflow processes sorted, duplicate-marked BAM files through the GATK variant calling pipeline to produce a joint-called, filtered VCF file containing variants from all input samples. The workflow follows GATK best practices but omits Base Quality Score Recalibration (BQSR) as no true variant set is available for this species.

## Workflow Steps

1. **HaplotypeCaller (by chromosome)**: Generate GVCF files for each sample and chromosome/contig
2. **Merge Sample GVCFs**: Combine chromosome-specific GVCFs into sample-level GVCFs
3. **GenomicsDBImport (by chromosome)**: Consolidate sample GVCFs into GenomicsDB workspaces per chromosome
4. **GenotypeGVCFs (by chromosome)**: Perform joint genotyping per chromosome to create raw VCFs
5. **Merge Chromosome VCFs**: Combine chromosome-specific VCFs into a single raw VCF
6. **VariantFiltration**: Apply custom filters to produce the final filtered VCF

## Key Features

- **Chromosome-based parallelization**: Processes each chromosome/contig independently for maximum speed
- **Scatter-gather approach**: Splits work by genomic intervals and merges results
- **Resource efficient**: Smaller memory footprint per job compared to whole-genome processing
- **Scalable**: Automatically detects all chromosomes/contigs from reference index

## Requirements

### Software Dependencies
- Snakemake (≥6.0)
- Conda/Mamba for environment management
- GATK4 (installed via conda environment)

### Input Files

#### Reference Genome
- Reference FASTA file for *Coccinella septempunctata* (GCA_907165205.1)
- Associated index files (.fai and .dict) in a separate directory

#### BAM Files
- Directory containing sorted, duplicate-marked BAM files
- Corresponding BAI index files
- Files must follow naming pattern: `samplename_final.bam`

## Installation and Setup

1. **Clone or download the workflow:**
   ```bash
   # Navigate to your project directory
   cd /path/to/your/project
   ```

2. **Install Snakemake (if not already installed):**
   ```bash
   conda install -c conda-forge -c bioconda snakemake
   ```

3. **Configure the workflow:**
   Edit `config/config.yaml` with your specific paths and parameters:
   ```yaml
   reference:
     genome: "/path/to/your/reference.fasta"
     index_dir: "/path/to/reference/indices"
   
   bam_directory: "/path/to/your/bam/files"
   ```

## Configuration

The workflow is configured through `config/config.yaml`. Key parameters include:

### Required Paths
- `reference.genome`: Path to reference FASTA file
- `reference.index_dir`: Directory containing .fai and .dict files
- `bam_directory`: Directory containing input BAM files

### Resource Allocation
- `resources.memory_gb`: Memory allocation (default: 32GB)
- `resources.threads`: CPU cores (default: 8)
- `resources.java_opts`: Java memory options

### GATK Parameters
- HaplotypeCaller annotations and quality thresholds
- GenomicsDB batch size settings
- Variant filtering expressions (customized for beetle genome)

### Filtering Criteria
The workflow applies four custom filters:
- **RPRS_filter**: ReadPosRankSum filters for SNPs and indels
- **FS_SOR_filter**: FisherStrand and StrandOddsRatio filters
- **MQ_filter**: Mapping quality filters for SNPs
- **QUAL_filter**: Overall variant quality threshold

## Usage

### Basic Execution
```bash
# Dry run to check workflow
snakemake -n

# Run with conda environments
snakemake --use-conda --cores 8

# Run on cluster (example for SLURM)
snakemake --use-conda --cluster "sbatch -t 24:00:00 -c {threads} --mem={resources.mem_mb}" --jobs 10
```

### Advanced Options
```bash
# Specify different config file
snakemake --configfile custom_config.yaml --use-conda --cores 8

# Run specific rule
snakemake filter_variants --use-conda --cores 8

# Force re-run of all rules
snakemake --use-conda --cores 8 --forceall
```

## Output Files

### Directory Structure
```
results/
├── gvcfs_by_chr/           # Chromosome-specific GVCFs
│   ├── sample1/
│   │   ├── chr1.g.vcf.gz
│   │   ├── chr2.g.vcf.gz
│   │   └── ...
│   ├── sample2/
│   │   ├── chr1.g.vcf.gz
│   │   ├── chr2.g.vcf.gz
│   │   └── ...
│   └── ...
├── gvcfs/                  # Merged sample-level GVCFs
│   ├── sample1.g.vcf.gz
│   ├── sample2.g.vcf.gz
│   └── ...
├── genomics_db/           # GenomicsDB workspaces per chromosome
│   ├── chr1/
│   ├── chr2/
│   └── ...
├── variants_by_chr/       # Raw VCFs per chromosome
│   ├── chr1.vcf.gz
│   ├── chr2.vcf.gz
│   └── ...
└── variants/              # Final merged VCFs
    ├── raw_variants.vcf.gz
    ├── raw_variants.vcf.gz.tbi
    ├── filtered_variants.vcf.gz
    └── filtered_variants.vcf.gz.tbi
```
    ├── raw_variants.vcf.gz.tbi
    ├── filtered_variants.vcf.gz
    └── filtered_variants.vcf.gz.tbi
```

### Key Output Files
- `results/variants/filtered_variants.vcf.gz`: Final filtered VCF with all samples
- `results/variants/filtered_variants.vcf.gz.tbi`: Index for the filtered VCF
- `results/gvcfs/`: Individual merged GVCF files for each sample
- `results/gvcfs_by_chr/`: Chromosome-specific GVCF files for each sample

## Resource Requirements

### Minimum Requirements
- Memory: 32GB RAM per job
- CPU: 8 cores per job
- Storage: ~10-20GB per sample for intermediate files (increased due to chromosome splitting)

### Estimated Runtime (with chromosome parallelization)
- HaplotypeCaller (per chromosome): 30 minutes - 4 hours per sample per chromosome
- Merge Sample GVCFs: 10-60 minutes per sample
- GenomicsDBImport (per chromosome): 30 minutes - 2 hours per chromosome
- GenotypeGVCFs (per chromosome): 15 minutes - 2 hours per chromosome
- Merge Chromosome VCFs: 10-30 minutes
- VariantFiltration: 30 minutes - 2 hours

**Note**: Total runtime is significantly reduced due to parallelization across chromosomes. With sufficient compute resources, the entire workflow can complete in similar time to processing a single chromosome sequentially.

## Troubleshooting

### Common Issues

1. **Memory errors**: Increase `resources.memory_gb` in config.yaml
2. **Sample detection failure**: Verify BAM files follow `samplename_final.bam` pattern
3. **Reference index errors**: Ensure .fai and .dict files are in the specified index directory
4. **Java heap space errors**: Adjust `java_opts` parameter

### Validation
```bash
# Check if all expected samples were detected
snakemake --list

# Validate output VCF
bcftools stats results/variants/filtered_variants.vcf.gz

# Check for any remaining errors
snakemake --use-conda --cores 1 --dry-run
```

## Customization

### Modifying Filters
Edit the `filtering.filters` section in `config/config.yaml` to adjust variant filtering criteria.

### Adding Annotations
Modify the `annotations` lists under `gatk.haplotypecaller` and `gatk.genotype_gvcfs` in the config file.

### Resource Scaling
Adjust memory and CPU requirements in the config file based on your computational resources and data size.

## Citation

If you use this workflow, please cite:
- GATK: McKenna et al. (2010) Genome Research
- Snakemake: Köster & Rahmann (2012) Bioinformatics

## Support

For issues related to:
- GATK: Visit the [GATK forum](https://gatk.broadinstitute.org/hc/en-us/community/topics)
- Snakemake: Check the [Snakemake documentation](https://snakemake.readthedocs.io/)
- This workflow: Check the configuration and troubleshooting sections above
- Email Trevor at tmugoya@sdsu.edu