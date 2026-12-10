# Pipelines

The repository has a Nextflow workflow (`pipelines/nextflow/`) and a Snakemake workflow
(`pipelines/snakemake/`). Both take a sample sheet, classify each sample, and merge the
results into one TSV. Their `conda` and container profiles install yallHap from bioconda.

Sample sheet:

```
sample_id,vcf_path,sample_name
SAMPLE1,/path/to/sample1.vcf.gz,
SAMPLE2,/path/to/cohort.vcf.gz,NA12878
SAMPLE3,/path/to/sample3.bam,
```

`vcf_path` takes an indexed VCF or BAM; `sample_name` picks a sample from a multi-sample
VCF.

| Setting | Nextflow | Snakemake (`config.yaml`) |
|---------|----------|---------------------------|
| Sample sheet | `--input` | `samples` |
| Tree, SNP database | `--tree`, `--snp_db` | `tree`, `snp_db` |
| Build | `--reference` | `reference` |
| Ancient, Bayesian | `--ancient`, `--bayesian` | `ancient`, `bayesian` |
| Any other `classify` option | `--extra_args` | `extra_args` |

## Your own workflow

Run one `classify` per sample, stage the index with the input, and accept exit 1: it
means `NA`, and the result is still written.

```
yallhap classify ${vcf} -t ${tree} -s ${snp_db} -r ${reference} -o ${id}.json || [ $? -eq 1 ]
```

For TSV in the same run, add `--tsv-out ${id}.tsv`.
