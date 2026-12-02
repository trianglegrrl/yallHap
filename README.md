# yallHap

Modern, pipeline-friendly Y-chromosome haplogroup inference.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

## Features

- **YFull tree**: Uses the most comprehensive Y-chromosome phylogeny (185,780+ SNPs)
- **Probabilistic scoring**: Likelihood-based confidence scores, not just SNP counting
- **Ancient DNA support**: Built-in damage filtering, transversions-only mode, quality rescaling
- **Multiple references**: Supports GRCh37, GRCh38, and T2T-CHM13v2.0 with automatic liftover
- **Multi-threaded**: Parallel sample processing with `--threads N` for population-scale studies
- **Batch processing**: Classify thousands of samples efficiently with `classify_batch()`
- **Pipeline-friendly**: Proper exit codes, JSON/TSV output, Nextflow/Snakemake examples
- **Bioconda/Docker**: Easy installation and containerized execution

## Concordance

yallHap's calls were compared with haplogroup labels for three datasets. The
labels come from other tools run on the same data, so these numbers measure agreement
with those tools, not accuracy against an independent truth. Each call is scored by
where it sits in the tree relative to the label: the same node (exact), above it on the
same lineage (ancestor), below it (descendant), or on another lineage.

| Dataset | Men | Configuration | Exact | Exact, attainable node | On the label's lineage | Other lineage |
|---|---:|---|---:|---:|---:|---:|
| 1000 Genomes Phase 3 (labels: yhaplo) | 1,201 | Heuristic | 14.2% | 14.2% | 99.9% | 0.1% |
| | | Bayesian | 13.2% | 13.2% | 99.7% | 0.3% |
| AADR v66.p1 1240K (labels: AADR) | 10,993 | Heuristic, ancient | 15.6% | 22.3% | 99.0% | 0.6% |
| | | Bayesian, ancient | 31.9% | 62.4% | 95.9% | 4.1% |
| gnomAD v3.1.2 ~30x, 1000 Genomes men (labels: yhaplo) | 1,199 | Heuristic | 11.1% | 11.1% | 99.9% | 0.1% |
| | | Bayesian | 9.0% | 9.0% | 99.9% | 0.1% |
| gnomAD v3.1.2 ~30x, HGDP men (labels: yhaplo, same genotypes) | 545 | Heuristic | 2.9% | 2.9% | 99.4% | 0.6% |
| | | Bayesian | 3.1% | 3.1% | 99.4% | 0.6% |

- **1000 Genomes.** Both engines stay on yhaplo's lineage for almost every man, and
  usually call deeper than yhaplo does (74% heuristic, 86% Bayesian), so exact matches
  are rare. The two engines don't differ significantly.
- **AADR.** AADR's labels were called from whole BAMs; the 1240K VCF has only its chrY
  capture sites, so for 4,218 of the 10,993 men no call from this data can reach the
  label. Scored instead against the deepest node on the label's path that each man has a
  called site at (the attainable node), Bayesian ancient mode reaches it for 62.4% of men
  and heuristic ancient mode for 22.3%; the heuristic stops a median of 5 levels short.
  The Bayesian engine's deeper calls leave the label's lineage more often: 4.1% of men
  against 0.6%.
- **gnomAD, ~30x.** On high-coverage genomes of the same 1000 Genomes men, both engines
  stay on yhaplo's lineage for all but one man and call deeper than yhaplo more often
  than at ~4x (84% heuristic, 91% Bayesian). The HGDP men were labelled with yhaplo from
  the same genotypes (REFERENCE_DATA.md has how);
  every configuration stays on those labels' lineage for 99.4% to 99.6% of them. On
  neither group do the engines differ significantly.
- **Priors.** The edge-length prior gives the same calls as the uniform prior (46 vs 47
  discordant men on AADR, McNemar p = 1).

The full tables, with 95% intervals, results by call density and paired McNemar tests
with Holm adjustment, are in [docs/validation/](docs/validation/). They are rendered from
the JSON in [results/](results/); VALIDATION_TESTING.md has the commands that produce it.

## Installation

### pip (recommended)

```bash
pip install yallhap
```

### Conda

```bash
conda install -c bioconda yallhap
```

### Docker

```bash
docker pull trianglegrrl/yallhap
```

### From source

```bash
git clone https://github.com/trianglegrrl/yallhap.git
cd yallhap
pip install -e ".[dev]"
```

## Quick Start

### 1. Download reference data

```bash
yallhap download --output-dir data/
```

This downloads:
- YFull tree JSON (~14 MB)
- YBrowse SNP database for GRCh38 (~430 MB)
- YBrowse SNP database for GRCh37 (~50 MB)

### 2. Classify a sample

Use the SNP database matching your VCF's reference genome:

```bash
# For GRCh38/hg38 VCFs
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --reference grch38 \
    --output result.json

# For GRCh37/hg19 VCFs
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch37.csv \
    --reference grch37 \
    --output result.json
```

### 3. View results

```bash
cat result.json | jq '.haplogroup, .confidence'
# "R-L21"
# 0.97
```

## Usage

### Single Sample Classification

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --reference grch38 \
    --output result.json
```

### Multi-Sample VCF

For VCFs containing multiple samples, specify which sample to classify:

```bash
yallhap classify multi_sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --sample NA12878 \
    --output result.json
```

### Batch Processing

Process multiple VCF files into a single TSV:

```bash
yallhap batch sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --output results.tsv
```

### Parallel Processing

Use multiple threads for faster batch processing:

```bash
yallhap batch samples/*.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --threads 16 \
    --output results.tsv
```

With 16 threads, processing 1,000+ samples takes approximately 10 minutes.

### TSV Output Format

Use `--format tsv` for tab-separated output (useful for pipelines):

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --format tsv \
    --output result.tsv
```

### Reference Genomes

yallHap supports three reference genomes. **Use the SNP database matching your VCF's reference**:

| VCF Reference | SNP Database | `-r` flag |
|---------------|--------------|-----------|
| GRCh37/hg19 | `ybrowse_snps_grch37.csv` | `grch37` |
| GRCh38/hg38 | `ybrowse_snps_grch38.csv` | `grch38` |
| T2T-CHM13v2.0 | `ybrowse_snps_t2t.csv` (`yallhap download --t2t`) | `t2t` |

```bash
# GRCh37 (hg19) - 1000 Genomes Phase 3, many ancient DNA datasets
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_grch37.csv -r grch37 ...

# GRCh38 (hg38) - current standard, gnomAD, most modern studies
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_grch38.csv -r grch38 ...

# T2T-CHM13v2.0 - complete Y chromosome (62 Mb)
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_t2t.csv -r t2t ...
```

**T2T Note**: `yallhap download --t2t` builds the T2T positions once by lifting the GRCh38 file with the T2T consortium's chain. Only plus-strand hits are kept, and 99.92% of them match the CHM13v2 sequence; REFERENCE_DATA.md gives the counts and the check. Passing `ybrowse_snps_grch38.csv` with `-r t2t` also works, but lifts at every run.

## Ancient DNA Mode

yallHap includes specialized handling for ancient DNA samples with post-mortem damage.

### Recommended: Bayesian Ancient Mode

For ancient DNA, Bayesian ancient mode is recommended. On AADR v66.p1 it reached the deepest node each man's data could show for 62.4% of men, against 22.3% for heuristic ancient mode, while leaving the label's lineage for 4.1% of men against 0.6% (see [Concordance](#concordance)):

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --bayesian \
    --output result.json
```

Below about 4% of chrY sites called, both engines leave the label's lineage noticeably more often (2–8% of men; above 10%, under 1% for the heuristic and 3–4% for Bayesian ancient mode); [docs/validation/aadr_v66p1.md](docs/validation/aadr_v66p1.md) has the figures by share of sites called.

### Basic Ancient Mode

Filters C>T and G>A transitions at read termini:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --min-depth 1 \
    --output result.json
```

### Transversions-Only Mode

Strictest mode for heavily damaged samples (ignores all transitions):

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --transversions-only \
    --output result.json
```

### Damage Rescaling

Downweight potentially damaged variants without excluding them:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --damage-rescale moderate \
    --output result.json
```

Options for `--damage-rescale`:
- `none` (default): No rescaling
- `moderate`: 50% weight reduction for damage-like transitions
- `aggressive`: 80% weight reduction

## Python API

### Single Sample

```python
from yallhap.tree import Tree
from yallhap.snps import SNPDatabase
from yallhap.classifier import HaplogroupClassifier

# Load resources
tree = Tree.from_json("data/yfull_tree.json")
snp_db = SNPDatabase.from_csv("data/ybrowse_snps_grch38.csv")

# Create classifier
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch38",
)

# Classify
result = classifier.classify("sample.vcf.gz")
print(f"{result.sample}: {result.haplogroup} (confidence: {result.confidence:.2f})")
```

### Batch Classification (Multi-Sample VCF)

For multi-sample VCFs, `classify_batch()` is 10x faster than calling `classify()` repeatedly:

```python
# Get list of sample names to classify
samples = ["NA12878", "NA12891", "NA12892"]

# Classify all samples in one pass
results = classifier.classify_batch("multi_sample.vcf.gz", samples)

for result in results:
    print(f"{result.sample}: {result.haplogroup}")
```

### Ancient DNA Mode

```python
# Recommended: Bayesian ancient mode
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    ancient_mode=True,
    bayesian=True,
)

# Alternative: Transversions-only mode (strictest filtering)
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    ancient_mode=True,
    transversions_only=True,
    damage_rescale="moderate",
)
```

## Output Format

### JSON (default)

```json
{
  "sample": "SAMPLE1",
  "haplogroup": "R-L21",
  "confidence": 0.97,
  "reference": "grch38",
  "tree_version": "YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)",
  "snp_stats": {
    "informative_tested": 1247,
    "derived": 145,
    "ancestral": 1089,
    "missing": 13,
    "filtered_damage": 0
  },
  "quality_scores": {
    "qc1_backbone": 0.98,
    "qc2_terminal": 1.0,
    "qc3_path": 0.95,
    "qc4_posterior": 0.97
  },
  "path": ["ROOT", "A0-T", "A1", "...", "R-L21"],
  "defining_snps": ["L21"]
}
```

### Reproducibility

The `tree_version` field gives the YFull release and a hash of the tree file, so a result can be traced to the exact phylogeny it used. When citing yallHap results, include the `tree_version` value. The format is:

```
YFull <release> (<snp_count> SNPs, hash: <8-char SHA256>)
```

Example: `"YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)"`

`yallhap download` fetches the current release, or the one named with `--yfull-release 14.05.0`, and records its number in `yfull_tree.version` beside the tree. A tree file without that record is reported as `YFull (release unknown, ...)`.

JSON results also carry `reference_data`, the sha256 of every reference file the call used: `tree_sha256`, `yfull_release`, `snp_db` and `snp_db_sha256` (YBrowse is regenerated daily, so its date alone doesn't pin it), `snp_db_lifted_from` for a GRCh37 or T2T file built by liftover, and `t2t_chains` (chain file name to sha256) for `-r t2t`.

### TSV (for batch processing)

```
sample	haplogroup	confidence	qc1	qc2	qc3	qc4	derived	ancestral	missing
SAMPLE1	R-L21	0.9700	0.9800	1.0000	0.9500	0.9700	145	1089	13
```

## Exit Codes

| Code | Meaning |
|------|---------|
| 0 | Success (high confidence, ≥0.95) |
| 1 | Classification failed (no haplogroup) |
| 2 | Low confidence (<0.95) |
| 10 | File not found |
| 11 | Invalid input |
| 99 | Unexpected error |

## Quality Scores

| Score | Name | Description |
|-------|------|-------------|
| QC1 | Backbone | Intermediate markers on path to haplogroup match expected states |
| QC2 | Terminal | Defining markers for called haplogroup are present |
| QC3 | Path | Consistency within the called haplogroup branch |
| QC4 | Posterior | Overall posterior probability from likelihood calculation |

## CLI Reference

### `yallhap classify`

Classify a single VCF file.

```
Usage: yallhap classify [OPTIONS] VCF

Options:
  -t, --tree PATH          Path to YFull tree JSON [required]
  -s, --snp-db PATH        Path to SNP database CSV [required]
  -r, --reference TEXT     Reference genome: grch37, grch38, t2t [default: grch38]
  --sample TEXT            Sample name (for multi-sample VCFs)
  --ancient                Enable ancient DNA mode
  --transversions-only     Only use transversions (strictest aDNA mode)
  --damage-rescale TEXT    Rescale quality: none, moderate, aggressive
  --min-depth INTEGER      Minimum read depth [default: 1]
  --min-quality INTEGER    Minimum base quality [default: 20]
  -o, --output PATH        Output file (stdout if omitted)
  --format TEXT            Output format: json, tsv [default: json]
```

### `yallhap batch`

Batch process multiple VCF files.

```
Usage: yallhap batch [OPTIONS] VCF_FILES...

Options:
  -t, --tree PATH          Path to YFull tree JSON [required]
  -s, --snp-db PATH        Path to SNP database CSV [required]
  -r, --reference TEXT     Reference genome: grch37, grch38, t2t [default: grch38]
  --ancient                Enable ancient DNA mode
  --transversions-only     Only use transversions
  --damage-rescale TEXT    Rescale quality: none, moderate, aggressive
  -o, --output PATH        Output TSV file [required]
  --threads INTEGER        Parallel threads [default: 1]
```

### `yallhap download`

Download reference data (YFull tree + SNP databases for all reference genomes).

```
Usage: yallhap download [OPTIONS]

Options:
  -o, --output-dir PATH    Output directory [default: data/]
  -f, --force              Overwrite existing files
```

Downloads:
- `yfull_tree.json` - YFull phylogenetic tree (~14 MB)
- `ybrowse_snps_grch38.csv` - SNP positions for GRCh38/hg38 (~430 MB)
- `ybrowse_snps_grch37.csv` - SNP positions for GRCh37/hg19, lifted from the GRCh38 file at download (~500 MB; see REFERENCE_DATA.md)

## Pipeline Integration

### Nextflow

See [pipelines/nextflow/](pipelines/nextflow/) for a complete example.

```nextflow
process YALLHAP {
    input:
    path vcf

    output:
    path "*.json"

    script:
    """
    yallhap classify ${vcf} \
        --tree ${params.tree} \
        --snp-db ${params.snp_db} \
        --reference ${params.reference} \
        --output ${vcf.baseName}.json
    """
}
```

### Snakemake

See [pipelines/snakemake/](pipelines/snakemake/) for a complete example.

```python
rule yallhap:
    input:
        vcf="{sample}.vcf.gz"
    output:
        json="{sample}.haplogroup.json"
    params:
        tree=config["yallhap_tree"],
        snp_db=config["yallhap_snps"]
    shell:
        """
        yallhap classify {input.vcf} \
            --tree {params.tree} \
            --snp-db {params.snp_db} \
            --output {output.json}
        """
```

## Experimental Features

### Bayesian Mode

A Bayesian classification mode is available that computes posterior probabilities over tree paths using log-likelihood ratios:

```bash
# For modern samples
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --bayesian \
    --output result.json

# For ancient DNA (recommended)
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --bayesian \
    --output result.json
```

**Concordance:** On 1000 Genomes Phase 3 the two engines agree with yhaplo's labels equally well. On AADR v66.p1, Bayesian ancient mode reaches the deepest node the data can show far more often than heuristic ancient mode (62.4% vs 22.3%), and leaves the label's lineage more often (4.1% vs 0.6%). The edge-length prior gives the same calls as the uniform prior. See [Concordance](#concordance).

This mode incorporates allelic depth (AD) information when available and uses adjusted error rates for ancient DNA damage modeling. For modern samples, heuristic mode is faster and agrees with the labels as well; for ancient DNA, Bayesian ancient mode is recommended.

## Development

```bash
# Clone repository
git clone https://github.com/trianglegrrl/yallhap.git
cd yallhap

# Install with dev dependencies
pip install -e ".[dev]"

# Run tests
pytest tests/ -v

# Run linters
black src/ tests/
ruff check src/ tests/
mypy src/
```

## Citation

If you use yallHap in your research, please cite:

```bibtex
@software{yallhap,
  title = {yallHap: Modern Y-chromosome haplogroup inference},
  year = {2025},
  url = {https://github.com/trianglegrrl/yallhap}
}
```

## License

MIT - see [LICENSE](LICENSE). This covers the code and the Nextflow and Snakemake workflows in `pipelines/`.

Versions up to 1.0.1 were released under the PolyForm Noncommercial License 1.0.0, and that licence still applies to those releases. The reference data yallHap downloads (YFull, YBrowse, ISOGG) is not part of yallHap and keeps its own terms; see REFERENCE_DATA.md.

## Acknowledgments

- [YFull](https://www.yfull.com/) for maintaining the comprehensive Y-chromosome phylogeny
- [YBrowse](http://ybrowse.org/) for the SNP database
- Yleaf and pathPhynder for algorithmic inspiration
- 1000 Genomes Project and AADR for validation data
