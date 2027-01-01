# yallHap Nextflow Pipeline

Nextflow pipeline for Y-chromosome haplogroup inference using yallHap. It classifies
each row of a sample sheet and merges the results into one TSV.

## Requirements

- [Nextflow](https://www.nextflow.io/) >= 23.04.0
- One of: Conda, Docker, or Singularity

The `conda` profile installs `bioconda::yallhap`; the `docker` and `singularity`
profiles use the image built from that bioconda release,
`quay.io/biocontainers/yallhap`. Both are pinned to the yallHap version this pipeline
ships with.

## Quick Start

```bash
# Clone the repository
git clone https://github.com/trianglegrrl/yallhap.git
cd yallhap/pipelines/nextflow

# Download reference data
yallhap download --data-dir data/

# Run the pipeline
nextflow run main.nf \
    --input samples.csv \
    --tree data/yfull_tree.json \
    --snp_db data/ybrowse_snps_grch38.csv \
    --outdir results/ \
    -profile conda
```

## Input Files

### Sample Sheet (CSV)

```csv
sample_id,vcf_path,sample_name
SAMPLE1,/path/to/sample1.vcf.gz,
SAMPLE2,/path/to/cohort.vcf.gz,NA12878
SAMPLE3,/path/to/sample3.bam,
```

- `sample_id` names the output files. It must be unique and use only letters, digits,
  `.`, `_` and `-`.
- `vcf_path` is an indexed VCF (`.tbi` or `.csi` beside it) or an indexed BAM (`.bai`).
  The index is staged with the file; the run stops at the start if one is missing.
- `sample_name` is optional: the sample to read from a multi-sample VCF. Without it the
  first sample is read. It is ignored for BAMs.

### Reference Data

Written by `yallhap download`:

- `yfull_tree.json` - YFull phylogenetic tree
- `ybrowse_snps_grch38.csv`, `ybrowse_snps_grch37.csv` - SNP databases; pass the one that
  matches `--reference` (`ybrowse_snps_t2t.csv` after `yallhap download --t2t`)

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Sample sheet CSV (required) | - |
| `--tree` | YFull tree JSON file (required) | - |
| `--snp_db` | SNP database CSV file (required) | - |
| `--reference` | Reference genome: grch37, grch38, t2t | grch38 |
| `--ancient` | Ancient DNA mode | false |
| `--bayesian` | Use the Bayesian engine | false |
| `--min_depth` | Minimum read depth | yallhap's: 10; 1 with `--ancient`, or for calls with a GQ in a well-covered VCF if `--min_quality` isn't given either; 3 for a well-covered BAM |
| `--min_quality` | Minimum genotype quality | yallhap's: 20; 0 with `--ancient`, or for calls with a depth in a well-covered VCF if `--min_depth` isn't given either |
| `--data_dir` | Directory written by `yallhap download`, for ISOGG lists and T2T chains | none |
| `--extra_args` | Further `yallhap classify` options, passed as they are | none |
| `--outdir` | Output directory | ./results |

Any `yallhap classify` option without a parameter of its own goes through `--extra_args`.
Write it with `=`: Nextflow reads a separate value that starts with `--` as another
parameter.

```bash
nextflow run main.nf ... --data_dir data --extra_args='--isogg --transversions-only'
```

## Profiles

| Profile | Description |
|---------|-------------|
| `conda` | Run in a Conda environment with `bioconda::yallhap` |
| `docker` | Run in the biocontainers image with Docker |
| `singularity` | Run in the biocontainers image with Singularity |
| `slurm` | Submit jobs to a SLURM cluster |
| `sge` | Submit jobs to an SGE cluster |

Profiles combine: `-profile singularity,slurm`.

## Output

```
results/
├── individual/           # Per-sample results
│   ├── SAMPLE1.json
│   ├── SAMPLE1.tsv
│   ├── SAMPLE2.json
│   └── SAMPLE2.tsv
├── yallhap_results.tsv   # All samples, one row each
└── pipeline_info/        # Nextflow reports
    ├── execution_report.html
    ├── execution_timeline.html
    └── execution_trace.txt
```

A sample with no call is not a failed job: its row has `NA` as the haplogroup. Any other
error stops the run. The columns are described in the main README.

## Usage Examples

### Ancient DNA

```bash
nextflow run main.nf \
    --input ancient_samples.csv \
    --tree data/yfull_tree.json \
    --snp_db data/ybrowse_snps_grch37.csv \
    --reference grch37 \
    --ancient --bayesian \
    -profile conda
```

### SLURM Cluster

```bash
nextflow run main.nf \
    --input samples.csv \
    --tree data/yfull_tree.json \
    --snp_db data/ybrowse_snps_grch38.csv \
    -profile singularity,slurm
```

### Resume a Failed Run

```bash
nextflow run main.nf -resume --input samples.csv --tree ... --snp_db ...
```

## Resources

Each classification loads the tree and the SNP database, which takes about 15 seconds and
2.7 GB with the full YBrowse file, so the process asks for 4 GB. Change it in
`nextflow.config` (`process_low`).

## License

MIT
