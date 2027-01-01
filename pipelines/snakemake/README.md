# yallHap Snakemake Workflow

Snakemake workflow for Y-chromosome haplogroup inference using yallHap. It classifies
each row of a sample sheet and merges the results into one TSV.

## Requirements

- [Snakemake](https://snakemake.readthedocs.io/) >= 7.0
- [Conda](https://docs.conda.io/) or [Mamba](https://mamba.readthedocs.io/), or yallHap
  already installed (then leave out `--use-conda`)

With `--use-conda`, the workflow installs `yallhap` from bioconda, pinned to the version
this workflow ships with (`envs/yallhap.yaml`).

## Quick Start

```bash
# Clone the repository
git clone https://github.com/trianglegrrl/yallhap.git
cd yallhap/pipelines/snakemake

# Create sample sheet
cat > samples.csv << EOF
sample_id,vcf_path
SAMPLE1,/path/to/sample1.vcf.gz
SAMPLE2,/path/to/sample2.vcf.gz
EOF

# Download reference data into data/
snakemake download_data --use-conda --cores 1

# Run the workflow
snakemake --use-conda --cores 4
```

## Configuration

Edit `config.yaml`:

| Key | Description | Default |
|-----|-------------|---------|
| `samples` | Sample sheet CSV | `samples.csv` |
| `tree` | YFull tree JSON file | `data/yfull_tree.json` |
| `snp_db` | SNP database matching `reference` | `data/ybrowse_snps_grch38.csv` |
| `data_dir` | Directory written by `yallhap download`, for ISOGG lists and T2T chains | `data` |
| `reference` | `grch37`, `grch38` or `t2t` | `grch38` |
| `outdir` | Output directory | `results` |
| `ancient` | Ancient DNA mode | `false` |
| `bayesian` | Use the Bayesian engine | `false` |
| `min_depth` | Minimum read depth; `null` leaves it to yallhap (10; 1 in ancient mode, or for calls with a GQ in a well-covered VCF if `min_quality` isn't given either; 3 for a well-covered BAM) | `null` |
| `min_quality` | Minimum genotype quality; `null` leaves it to yallhap (20; 0 in ancient mode, or for calls with a depth in a well-covered VCF if `min_depth` isn't given either) | `null` |
| `extra_args` | Further `yallhap classify` options, passed as they are | `""` |

Any `yallhap classify` option without a key of its own goes in `extra_args`, for example
`extra_args: "--isogg --transversions-only"`.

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
- `sample_name` is optional: the sample to read from a multi-sample VCF. Without it the
  first sample is read. It is ignored for BAMs.

## Output

```
results/
├── individual/           # Per-sample results
│   ├── SAMPLE1.json
│   ├── SAMPLE1.tsv
│   ├── SAMPLE2.json
│   └── SAMPLE2.tsv
├── yallhap_results.tsv   # All samples, one row each, in sample sheet order
└── logs/
    ├── SAMPLE1.log
    └── SAMPLE2.log
```

A sample with no call is not a failed job: its row has `NA` as the haplogroup. Any other
error stops the run. The columns are described in the main README.

## Usage Examples

### Dry Run (Preview)

```bash
snakemake --use-conda --cores 4 -n
```

### Ancient DNA

In `config.yaml`:

```yaml
snp_db: "data/ybrowse_snps_grch37.csv"
reference: "grch37"
ancient: true
bayesian: true
```

### One Process for All VCFs

`batch_classify` runs `yallhap batch` once over every VCF in the sample sheet, loading the
reference data once per thread instead of once per sample. It reads the first sample of
each file and doesn't take BAMs:

```bash
snakemake results/yallhap_batch_results.tsv --use-conda --cores 4
```

### Cluster

Each classification asks for 4 GB (`resources: mem_mb`), since loading the full YBrowse
SNP database takes about 2.7 GB. Use a Snakemake executor plugin or profile for your
scheduler, for example with Snakemake 8:

```bash
snakemake --use-conda --executor slurm --jobs 100
```

## Rules

| Rule | Description |
|------|-------------|
| `all` | Default target: classify every sample and merge |
| `classify_sample` | Classify one sample (JSON and TSV from one run) |
| `merge_results` | Merge the per-sample TSV rows |
| `batch_classify` | Alternative: one `yallhap batch` over all VCFs |
| `download_data` | Download the reference data into `data/` |

## License

MIT
