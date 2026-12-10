# yallHap

Modern, pipeline-friendly Y-chromosome haplogroup inference.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/trianglegrrl/yallHap/blob/main/LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)

## Features

- **YFull tree**: Calls on the YFull phylogeny (release 14.06.0 has about 70,000 haplogroups), and reports the release used
- **Two engines**: A fast heuristic that scores branches by derived and ancestral calls, and a Bayesian engine that computes posteriors over the tree
- **VCF or BAM input**: Reads called genotypes, or piles up a BAM directly at the tree's SNP positions
- **Ancient DNA support**: Damage-aware likelihood, damage filtering, transversions-only mode, quality rescaling
- **Multiple references**: GRCh37, GRCh38 and T2T-CHM13v2.0
- **Reproducible**: Versioned, checksummed reference bundles; every result records the files it used
- **Pipeline-friendly**: Distinct exit codes, JSON/TSV output, Nextflow and Snakemake workflows
- **Batch processing**: `yallhap batch` with `--threads N`, and `classify_batch()` for multi-sample VCFs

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
| | | Bayesian, ancient | 31.9% | 62.2% | 95.6% | 4.1% |
| gnomAD v3.1.2 ~30x, 1000 Genomes men (labels: yhaplo) | 1,199 | Heuristic | 11.1% | 11.1% | 99.9% | 0.1% |
| | | Bayesian | 9.0% | 9.0% | 99.9% | 0.1% |
| gnomAD v3.1.2 ~30x, HGDP men (labels: yhaplo, same genotypes) | 545 | Heuristic | 2.9% | 2.9% | 99.4% | 0.6% |
| | | Bayesian | 3.1% | 3.1% | 99.4% | 0.6% |

[docs/validation/](https://github.com/trianglegrrl/yallHap/tree/main/docs/validation/) has what each dataset shows, the full tables with 95% intervals, and the paired tests.

## Installation

### pip

```bash
pip install yallhap
```

### Conda

```bash
conda install -c bioconda yallhap
```

### Container

Each bioconda release is also built as a container image,
`quay.io/biocontainers/yallhap:<version>--<build>`
([tags](https://quay.io/repository/biocontainers/yallhap?tab=tags)). To build an image
from this repository instead:

```bash
docker build -f docker/Dockerfile -t yallhap .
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
yallhap download --data-dir data/
```

This writes, into `data/`:
- `yfull_tree.json` - the current YFull tree (~15 MB); its release number goes in `yfull_tree.version`
- `ybrowse_snps_grch38.csv` - YBrowse SNP positions for GRCh38 (~450 MB)
- `ybrowse_snps_grch37.csv` - the same SNPs lifted to GRCh37 (~500 MB; see REFERENCE_DATA.md)
- `liftover/hg38ToHg19.over.chain.gz` - the UCSC chain used for that lift
- `isogg_snps_grch37.txt`, `isogg_snps_grch38.txt` - ISOGG SNP lists, for `--isogg`
- `MANIFEST.json` - the source, size and sha256 of each file

Add `--t2t` for T2T-CHM13v2.0 (`ybrowse_snps_t2t.csv` and its chains).

YFull and YBrowse change continuously. To get the same files on every machine, download a
published reference bundle instead, which is checked against its checksums:

```bash
yallhap download --data-dir data/ --bundle 2026.10
```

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
jq '.haplogroup, .confidence, .confidence_type' result.json
# "R-L21"
# 0.97
# "support_score"
```

## Documentation

- [The guide](https://github.com/trianglegrrl/yallHap/blob/main/docs/guide.md): classifying VCFs and BAMs, reference genomes, ancient DNA, Bayesian mode, pipelines
- [Output](https://github.com/trianglegrrl/yallHap/blob/main/docs/output.md): the JSON and TSV fields, exit codes, confidence and quality scores
- [Python API](https://github.com/trianglegrrl/yallHap/blob/main/docs/python-api.md)
- [Command reference](https://github.com/trianglegrrl/yallHap/blob/main/docs/cli.md), generated from `--help`

## CLI Reference

[docs/cli.md](https://github.com/trianglegrrl/yallHap/blob/main/docs/cli.md) lists every command and option. It is generated from the
commands' own `--help`, and a test fails if it falls out of date.

| Command | Purpose |
|---------|---------|
| `yallhap classify` | Classify one sample from a VCF or BAM, as JSON or TSV |
| `yallhap batch` | Classify the first sample of each of many VCF files into one TSV |
| `yallhap download` | Download the YFull tree, the SNP databases and the ISOGG lists, or a versioned reference bundle |
| `yallhap bundle create` | Write a checksummed manifest for a set of reference files |

`--data-dir` (or the `YALLHAP_DATA` environment variable) tells `classify` and `batch`
where `download` put the ISOGG lists and liftover chains; the default is `./data`.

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
black src/ tests/ scripts/
ruff check src/ tests/ scripts/
mypy src/

# Regenerate docs/cli.md after changing a command or option
python scripts/render_cli_reference.py
```

## Citation

If you use yallHap in your research, please cite the version you used
([CITATION.cff](https://github.com/trianglegrrl/yallHap/blob/main/CITATION.cff) has the same details), and report the `tree_version` and
reference bundle your results name:

```bibtex
@software{yallhap,
  author = {Hardie, Alaina},
  title = {yallHap: Modern, pipeline-friendly Y-chromosome haplogroup inference},
  version = {2.0.0},
  year = {2026},
  url = {https://github.com/trianglegrrl/yallhap}
}
```

## License

MIT - see [LICENSE](https://github.com/trianglegrrl/yallHap/blob/main/LICENSE). This covers the code and the Nextflow and Snakemake workflows in `pipelines/`.

Versions up to 1.0.1 were released under the PolyForm Noncommercial License 1.0.0, and that licence still applies to those releases. The reference data yallHap downloads (YFull, YBrowse, ISOGG) is not part of yallHap and keeps its own terms; see REFERENCE_DATA.md.

## Acknowledgments

- [YFull](https://www.yfull.com/) for maintaining the comprehensive Y-chromosome phylogeny
- [YBrowse](http://ybrowse.org/) for the SNP database
- Yleaf and pathPhynder for algorithmic inspiration
- 1000 Genomes Project and AADR for validation data
