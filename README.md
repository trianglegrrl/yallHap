# yallHap

Modern, pipeline-friendly Y-chromosome haplogroup inference.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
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

- **1000 Genomes.** Both engines stay on yhaplo's lineage for almost every man, and
  usually call deeper than yhaplo does (74% heuristic, 86% Bayesian), so exact matches
  are rare. The two engines don't differ significantly.
- **AADR.** AADR's labels were called from whole BAMs; the 1240K VCF has only its chrY
  capture sites, so for 4,218 of the 10,993 men no call from this data can reach the
  label. Scored instead against the deepest node on the label's path that each man has a
  called site at (the attainable node), Bayesian ancient mode reaches it for 62.2% of men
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

`classify` reads one sample. For a VCF with several samples, name the one to classify
(the default is the first):

```bash
yallhap classify multi_sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --sample NA12878 \
    --output result.json
```

To classify every sample of a multi-sample VCF in one pass, use `classify_batch()` from
the [Python API](#python-api).

### BAM Input

Give `classify` an indexed BAM in place of a VCF. yallHap piles up the reads at the tree's
SNP positions itself, so no variant calling is needed, which helps with low-coverage and
ancient samples where a caller would drop most sites:

```bash
yallhap classify sample.bam \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --reference grch38 \
    --min-base-quality 20 \
    --min-mapping-quality 20 \
    --output result.json
```

The BAM needs a `.bai` index, and `--reference` must match the build it was aligned to.
The sample name comes from the BAM's read groups; `--sample` is ignored. `--min-depth`
applies to the reads counted at each site, so lower it for low-coverage BAMs (`--ancient`
sets it to 1). `batch` reads VCFs only.

### Batch Processing

Classify the first sample of each of several VCF files into one TSV:

```bash
yallhap batch sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --output results.tsv
```

Rows are written in input order. A file that can't be read is recorded with `status`
`error` and the reason, the other files still run, and the command exits 1. See
[TSV](#tsv) for the columns.

### Parallel Processing

Use several worker processes for faster batch processing:

```bash
yallhap batch samples/*.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --threads 16 \
    --output results.tsv
```

Each worker loads its own copy of the tree and SNP database (roughly 3 GB with the full
YBrowse file), so choose `--threads` to fit the machine's memory.

### TSV Output Format

Use `--format tsv` for a one-row table instead of JSON:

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

yallHap has three ways of handling post-mortem damage (deamination, which reads as C>T
and G>A). They can be combined.

### Recommended: Bayesian Ancient Mode

With `--ancient --bayesian`, damage is part of the likelihood: a call that deamination
could have produced counts for less, at a rate set by `--damage-rate`. On AADR v66.p1 this
reached the deepest node each man's data could show for 62.2% of men, against 22.3% for
heuristic ancient mode, while leaving the label's lineage for 4.1% of men against 0.6%
(see [Concordance](#concordance)):

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --bayesian \
    --output result.json
```

Below about 4% of chrY sites called, both engines leave the label's lineage noticeably more often (2–8% of men; above 10%, under 1% for the heuristic and 3–4% for Bayesian ancient mode); [docs/validation/aadr_v66p1.md](docs/validation/aadr_v66p1.md) has the figures by share of sites called.

### Heuristic Ancient Mode

With `--ancient` alone, the heuristic sets aside every call that deamination could have
produced from the site's other allele, and allows at most `--max-tolerance` (default 3)
ancestral calls on the called path:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --output result.json
```

`--ancient` also relaxes the filters to `--min-depth 1` and `--min-quality 0`, since most
ancient samples have one to three reads per site. Values given explicitly are kept.

### Transversions-Only Mode

Strictest: ignores every transition, in either engine. Transitions are about 60% of the
markers, so this costs resolution:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --transversions-only \
    --output result.json
```

### Damage Rescaling

Lowers the genotype quality of calls that could be damage, so that weak ones fall below
`--min-quality`, without excluding the rest:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --min-quality 20 \
    --damage-rescale moderate \
    --output result.json
```

Options for `--damage-rescale`:
- `none` (default): No rescaling
- `moderate`: quality reduced by 50% for C>T and G>A calls, 25% for other transitions
- `aggressive`: reduced by 75% for C>T and G>A calls, 50% for other transitions

It only has an effect when `--min-quality` is above 0. `--ancient` lowers that default to 0, so set it explicitly, as above.

## Python API

### Single Sample

```python
import yallhap

result = yallhap.classify(
    "sample.vcf.gz",                    # or an indexed .bam
    "data/yfull_tree.json",
    "data/ybrowse_snps_grch38.csv",
    reference="grch38",
)
print(f"{result.sample}: {result.haplogroup} ({result.confidence_type} {result.confidence:.2f})")
```

`yallhap.classify` uses the same defaults as `yallhap classify` and takes its options by
keyword (`sample`, `ancient`, `bayesian`, `prior`, `transversions_only`, `min_depth`, ...).

### Many Samples

Loading the tree and SNP database takes far longer than a classification, so load them
once and reuse the classifier:

```python
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

tree = Tree.from_json("data/yfull_tree.json")
snp_db = SNPDatabase.load("data/ybrowse_snps_grch38.csv")

classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch38",
    min_depth=10,
    min_quality=20,
)

result = classifier.classify("sample.vcf.gz")
```

Unlike the command line, `HaplogroupClassifier` itself defaults to `min_depth=1`; pass the
filters you want.

### Batch Classification (Multi-Sample VCF)

`classify_batch()` reads a multi-sample VCF once for all the samples named and gives the
same calls as `classify()` on each:

```python
samples = ["NA12878", "NA12891", "NA12892"]
results = classifier.classify_batch("multi_sample.vcf.gz", samples)

for result in results:
    print(f"{result.sample}: {result.haplogroup}")
```

It holds every sample's calls in memory, so pass large cohorts in chunks of samples.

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

# Alternative: transversions only (strictest filtering)
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    ancient_mode=True,
    transversions_only=True,
)
```

## Output Format

### JSON (default)

```json
{
  "yallhap_version": "2.0.0",
  "sample": "SAMPLE1",
  "haplogroup": "R-L21",
  "confidence": 0.97,
  "confidence_type": "support_score",
  "reference": "grch38",
  "tree_version": "YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)",
  "reference_data": {
    "bundle": "2026.10",
    "yfull_release": "14.06.0",
    "tree_sha256": "98c6d8e0...",
    "snp_db": "ybrowse_snps_grch38.csv",
    "snp_db_sha256": "5f1c02ab...",
    "snp_db_lifted_from": null,
    "t2t_chains": {}
  },
  "snp_stats": {
    "informative_tested": 3,
    "derived": 3,
    "ancestral": 0,
    "missing": 0,
    "path_tested": 1247,
    "path_derived": 1145,
    "path_ancestral": 13,
    "path_missing": 89,
    "filtered_damage": 0
  },
  "quality_scores": {
    "qc1_backbone": 0.98,
    "qc2_terminal": 1.0,
    "qc3_path": 0.95
  },
  "path": ["ROOT (Y-Chromosome \"Adam\")", "A0-T", "A1", "...", "R-L21"],
  "defining_snps": ["L21", "M529", "S145, L459"],
  "alternative_calls": [],
  "max_tolerance": 3
}
```

The values above are illustrative (and the checksums shortened).

| Field | Meaning |
|-------|---------|
| `haplogroup` | The call, as a YFull node name, or `NA` when no branch had a derived call |
| `confidence`, `confidence_type` | See [Confidence and Quality Scores](#confidence-and-quality-scores) |
| `snp_stats` | `derived`, `ancestral` and `missing` count the SNP sites of the called haplogroup's own branch, and `informative_tested` is their total. The `path_*` fields count the sites of every branch from the root down to the call. `filtered_damage` is how many path calls heuristic ancient mode set aside as possible damage (they count as missing). The counts mean the same in both engines. |
| `path` | Nodes from the root to the call |
| `defining_snps` | The called node's SNPs, as the tree names them |
| `alternative_calls` | Up to five other candidates: with `derived_ratio` (the share of the branch's called sites that are derived) in heuristic mode, or `posterior` in Bayesian mode |
| `max_tolerance` | The `--max-tolerance` in force (it affects heuristic ancient mode only) |

Bayesian results add `posterior`, and `credible_set_95`, the smallest set of haplogroups
holding 95% of the posterior. `--isogg` adds `isogg_haplogroup` and `isogg_status`
(`mapped`, `approximate` for a name ISOGG itself places approximately, or `unmapped`).
`--estimate-contamination` adds `contamination_rate`, its 95% interval
(`contamination_ci_low`, `contamination_ci_high`), and the `contamination_sites` and
`contamination_reads` it rests on; it is a lower bound, because a contaminant of the same
lineage is invisible.

### Reproducibility

The `tree_version` field gives the YFull release and a hash of the tree file, so a result can be traced to the exact phylogeny it used. When citing yallHap results, include the `tree_version` value. The format is:

```
YFull <release> (<snp_count> SNPs, hash: <8-char SHA256>)
```

Example: `"YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)"`

`yallhap download` fetches the current release, or the one named with `--yfull-release 14.05.0`, and records its number in `yfull_tree.version` beside the tree. A tree file without that record is reported as `YFull (release unknown, ...)`.

JSON results also carry `reference_data`, the sha256 of every reference file the call used: `tree_sha256`, `yfull_release`, `snp_db` and `snp_db_sha256` (YBrowse is regenerated daily, so its date alone doesn't pin it), `snp_db_lifted_from` for a GRCh37 or T2T file built by liftover, and `t2t_chains` (chain file name to sha256) for `-r t2t`.

### TSV

`classify --format tsv` writes one header line and one row:

```
sample	haplogroup	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing
SAMPLE1	R-L21	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89
```

Bayesian calls have `NA` in `qc1`-`qc3` and two more columns, `posterior` and
`credible_set_95` (names separated by `;`). `--isogg` and `--estimate-contamination` add
their fields as further columns.

`batch` writes the same call columns between `input`, `status` and `error`:

```
input	status	sample	haplogroup	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing	error
s1.vcf.gz	ok	SAMPLE1	R-L21	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89	
s2.vcf.gz	no_call	SAMPLE2	NA	0.0000	support_score	NA	NA	NA	0	0	0	0	0	0	
s3.vcf.gz	error														s3.vcf.gz has no index (.tbi or .csi). Compress it with bgzip if needed, then index it: tabix -p vcf s3.vcf.gz
```

`status` is `ok`, `no_call` (classified as `NA`) or `error`.

## Exit Codes

| Code | Meaning |
|------|---------|
| 0 | Success. The call may still be weak: check `confidence` |
| 1 | `classify`: no call (`NA`). `batch`: at least one file failed (a no-call there is a row with status `no_call`, not a failure) |
| 2 | Usage error, including an output path that can't be written |
| 10 | An input file was not found |
| 11 | Invalid input: wrong build, unusable SNP database, unindexed VCF or BAM |
| 99 | Internal error; rerun as `yallhap --debug <command> ...` for the traceback |
| 130 | Interrupted (Ctrl-C) |

## Confidence and Quality Scores

`confidence` is a number from 0 to 1 whose meaning depends on the engine;
`confidence_type` says which it is.

- **`support_score`** (heuristic). The geometric mean of the three ratios below. It
  measures how consistent the calls on the path are, **not** the probability that the call
  is right: a sample with a handful of called sites can score 1.0. Read it with
  `snp_stats`, which shows how much evidence there was.
- **`posterior`** (`--bayesian`). The posterior probability of the called haplogroup
  given the calls, the error and damage rates and the prior. It has not been calibrated
  against known truth, and can be over-confident for sparse, noisy samples.

| Score | Name | Description |
|-------|------|-------------|
| QC1 | Backbone | Share of the branches on the path with any call that have a derived call |
| QC2 | Terminal | Share of the called branch's called sites that are derived |
| QC3 | Path | Share of the call's ancestors within the same major haplogroup whose calls are mostly derived |

The QC ratios belong to the heuristic. For Bayesian calls and no-calls they are `null`
(`NA` in TSV).

## CLI Reference

[docs/cli.md](docs/cli.md) lists every command and option. It is generated from the
commands' own `--help`, and a test fails if it falls out of date.

| Command | Purpose |
|---------|---------|
| `yallhap classify` | Classify one sample from a VCF or BAM, as JSON or TSV |
| `yallhap batch` | Classify the first sample of each of many VCF files into one TSV |
| `yallhap download` | Download the YFull tree, the SNP databases and the ISOGG lists, or a versioned reference bundle |
| `yallhap bundle create` | Write a checksummed manifest for a set of reference files |

`--data-dir` (or the `YALLHAP_DATA` environment variable) tells `classify` and `batch`
where `download` put the ISOGG lists and liftover chains; the default is `./data`.

## Pipeline Integration

[pipelines/nextflow/](pipelines/nextflow/) and [pipelines/snakemake/](pipelines/snakemake/)
hold a workflow each. Both take a sample sheet (`sample_id,vcf_path`), classify each
sample, and merge the results into one TSV; their READMEs list the parameters.

To call yallHap from your own workflow, one `classify` per sample is enough:

```nextflow
process YALLHAP {
    input:
    tuple val(sample_id), path(vcf), path(index)

    output:
    path "${sample_id}.json"

    script:
    """
    yallhap classify ${vcf} \
        --tree ${params.tree} \
        --snp-db ${params.snp_db} \
        --reference ${params.reference} \
        --output ${sample_id}.json || [ \$? -eq 1 ]
    """
}
```

Stage the VCF's index with it, and decide what a no-call means for the run: `classify`
exits 1 for `NA` after writing the result, which a workflow engine treats as a failed job
unless the exit code is accepted as above.

## Bayesian Mode

`--bayesian` computes a posterior probability for every haplogroup from per-site
likelihoods, using allelic depths (AD) when the VCF has them, and calls the most probable
one:

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --bayesian \
    --output result.json
```

`--error-rate` (default 0.001) and, with `--ancient`, `--damage-rate` (default 0.1) set
the likelihood. `--prior` chooses between `uniform` and `edge-length`, which weights each
haplogroup by the length of its branch; the two gave the same calls on AADR v66.p1.

**When to use it.** For modern samples the heuristic is faster and agrees with yhaplo's
labels as well (1000 Genomes Phase 3 and gnomAD). For ancient DNA, Bayesian ancient mode
reaches the deepest node the data can show far more often (62.2% vs 22.3% on AADR
v66.p1) and leaves the label's lineage more often (4.1% vs 0.6%). See
[Concordance](#concordance).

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
([CITATION.cff](CITATION.cff) has the same details), and report the `tree_version` and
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

MIT - see [LICENSE](LICENSE). This covers the code and the Nextflow and Snakemake workflows in `pipelines/`.

Versions up to 1.0.1 were released under the PolyForm Noncommercial License 1.0.0, and that licence still applies to those releases. The reference data yallHap downloads (YFull, YBrowse, ISOGG) is not part of yallHap and keeps its own terms; see REFERENCE_DATA.md.

## Acknowledgments

- [YFull](https://www.yfull.com/) for maintaining the comprehensive Y-chromosome phylogeny
- [YBrowse](http://ybrowse.org/) for the SNP database
- Yleaf and pathPhynder for algorithmic inspiration
- 1000 Genomes Project and AADR for validation data
