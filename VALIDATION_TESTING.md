# Validation Testing

This document describes how to reproduce yallHap's validation results and run validation tests on new datasets.

## Overview

yallHap's calls are compared with published haplogroup labels. The labels come from
other tools run on the same data, so the results measure concordance with those tools,
not accuracy against an independent truth.

| Dataset | Men | Labels | Reference | Results |
|---|---:|---|---|---|
| 1000 Genomes Phase 3 chrY | 1,201 | yhaplo's calls for the 1000Y men (Poznik et al. 2016) | GRCh37 | [docs/validation/1kg_phase3.md](docs/validation/1kg_phase3.md) |
| AADR v66.p1 1240K | 10,993 | AADR annotation, Y haplogroup in terminal mutation notation | GRCh37 | [docs/validation/aadr_v66p1.md](docs/validation/aadr_v66p1.md) |

Each call is scored by its relation to the label's node in the tree: exact, ancestor
(with how many levels short), descendant, other lineage, or no call, with 95% Wilson
intervals. Configurations are compared on the same men with exact McNemar tests,
Holm-adjusted. For AADR, whose labels were called from whole BAMs, calls are also scored
against the attainable node: the deepest node on the label's path that the man has a
called site at.

Summary (from the tables linked above):

| Dataset | Configuration | Exact | Exact, attainable node | On the label's lineage | Other lineage |
|---|---|---:|---:|---:|---:|
| 1000 Genomes | Heuristic | 14.2% | 14.2% | 99.9% | 0.1% |
| 1000 Genomes | Bayesian, uniform prior | 13.2% | 13.2% | 99.7% | 0.3% |
| AADR | Heuristic | 22.3% | 32.1% | 99.0% | 0.8% |
| AADR | Heuristic, ancient | 15.6% | 22.3% | 99.0% | 0.6% |
| AADR | Bayesian, uniform prior | 36.5% | 70.0% | 97.3% | 2.7% |
| AADR | Bayesian, ancient | 31.9% | 62.4% | 95.9% | 4.1% |

- On 1000 Genomes the engines don't differ significantly; both usually call deeper than
  yhaplo (74% of men heuristic, 86% Bayesian).
- On AADR the Bayesian engine reaches the attainable node far more often than the
  heuristic, which stops a median of 4 to 6 levels short, but leaves the label's
  lineage more often (p < 10^-20 for both differences).
- The edge-length prior gives the same calls as the uniform prior (AADR exact: 46 vs 47
  discordant men, p = 1).
- Results on gnomAD high-coverage genomes and the ISOGG comparison below predate these
  runs and have not been re-run with the current code.

### Reproducing the concordance results

The tables are rendered from `results/<dataset>/summary.json`, which records the yallHap
version, git commit, tree and SNP database hashes, arguments, exclusions and per-man calls
(`calls.tsv`). The 2.0 runs used reference bundle 2026.10.

```bash
# AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW): the .geno/.snp/.ind/.anno files
python scripts/eigenstrat_to_vcf.py v66.p1_1240K.aadr.PUB aadr_v66p1_1240K.males.chrY.vcf.gz
python scripts/validate_concordance.py --vcf aadr_v66p1_1240K.males.chrY.vcf.gz \
    --anno v66.p1_1240K.aadr.PUB.anno --bundle bundle-2026.10 --out results/aadr_v66p1
python scripts/score_attainable.py results/aadr_v66p1 \
    --vcf aadr_v66p1_1240K.males.chrY.vcf.gz --bundle bundle-2026.10 --reference grch37

# 1000 Genomes Phase 3 chrY, labelled with yhaplo's test fixture for the 1000Y men
awk '{print $1"\t"$2}' yhaplo/tests/fixtures/output/haplogroups.1000Y.all.txt > 1kg_yhaplo.tsv
python scripts/validate_concordance.py \
    --vcf ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz --labels 1kg_yhaplo.tsv \
    --dataset "1000 Genomes Phase 3 chrY (labels: yhaplo 1000Y output)" --reference grch37 \
    --bundle bundle-2026.10 --out results/1kg_phase3
python scripts/score_attainable.py results/1kg_phase3 \
    --vcf ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz \
    --bundle bundle-2026.10 --reference grch37

# Tables
python scripts/render_validation.py results/aadr_v66p1/summary.json \
    --attainable results/aadr_v66p1/summary_attainable.json > docs/validation/aadr_v66p1.md
python scripts/render_validation.py results/1kg_phase3/summary.json \
    --attainable results/1kg_phase3/summary_attainable.json > docs/validation/1kg_phase3.md
```

`validate_concordance.py` takes `--workers` and `--chunk`. Each worker holds about 2 GB;
the AADR run took 72 minutes with 6 workers.

## Quick Start

### Option 1: Download from Zenodo (Recommended)

Download the pre-packaged validation data:

```bash
# Download validation bundle (~700 MB, excludes full gnomAD VCF)
wget https://zenodo.org/record/XXXXXX/files/yallhap-validation-v3.tar.gz

# Verify checksum
wget https://zenodo.org/record/XXXXXX/files/yallhap-validation-v3.md5
md5sum -c yallhap-validation-v3.md5

# Extract to data directory
tar -xzf yallhap-validation-v3.tar.gz -C data/
```

The Zenodo bundle includes:
- Core reference data (YFull tree, YBrowse SNPs, ISOGG SNPs)
- 1000 Genomes Phase 3 validation data
- AADR v54 ancient DNA validation data
- gnomAD pre-extracted diagnostic subset (not full 9GB VCF)
- 9 ancient genome BAM/VCF files for tool comparison
- T2T liftover chain files
- Benchmark results and validation reports

### Option 2: Download from Original Sources

```bash
# 1000 Genomes Phase 3 data (GRCh37)
python scripts/download_1kg_validation.py

# Ancient DNA data (requires AADR access)
python scripts/download_ancient_test_data.py

# gnomAD high-coverage data (GRCh38, ~9GB full VCF)
python scripts/download_gnomad_highcov.py

# T2T liftover chains (optional)
python scripts/download_liftover_chains.py
```

## Prerequisites

```bash
# Install yallhap with dev dependencies
pip install -e ".[dev]"

# Verify installation
yallhap --version

# Required external tools
bcftools --version  # For VCF manipulation
tabix --version     # For VCF indexing
```

## Validation Data Contents

After downloading, your `data/` directory should contain:

```
data/
├── yfull_tree.json              # YFull phylogenetic tree (~14 MB)
├── ybrowse_snps.csv             # GRCh38 SNP database (~400 MB)
├── isogg_snps_grch38.txt        # ISOGG SNP database (~3 MB)
├── validation/
│   ├── 1kg_chrY_phase3.vcf.gz   # 1000 Genomes Y-chr VCF (5.4 MB)
│   ├── 1kg_chrY_phase3.vcf.gz.tbi
│   ├── 1kg_sample_panel.txt     # Sample population mappings
│   ├── poznik2016_haplogroups.tsv  # Ground truth (24 KB)
│   └── ybrowse_snps_hg19.csv    # GRCh37 SNP positions (48 MB)
├── ancient/
│   ├── aadr_chrY_v2.vcf.gz      # Ancient DNA VCF (97 MB)
│   ├── aadr_chrY_v2.vcf.gz.tbi
│   ├── aadr_1240k_ground_truth.tsv  # Ancient ground truth
│   └── aadr_variant_density.json    # Cached variant density
├── ancient_genomes/             # Individual ancient samples for tool comparison
│   ├── I0231.390k.chrY.{bam,vcf.gz}      # Yamnaya
│   ├── I0443.390k.chrY.{bam,vcf.gz}      # Yamnaya
│   ├── Kennewick_*.chrY.{bam,vcf.gz}     # Paleoamerican
│   ├── SB524A_*.chrY.{bam,vcf.gz}        # Cheddar Man (lib 1)
│   ├── SB524A2_*.chrY.{bam,vcf.gz}       # Cheddar Man (lib 2)
│   ├── VK287.final.chrY.{bam,vcf.gz}     # Viking
│   ├── VK292.final.chrY.{bam,vcf.gz}     # Viking
│   ├── VK296.final.chrY.{bam,vcf.gz}     # Viking
│   └── VK582.final.chrY.{bam,vcf.gz}     # Viking
├── validation_highcov/
│   └── vcf/
│       ├── gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz  # Full VCF (~9 GB)
│       ├── gnomad_1kg_shared_diagnostic.vcf.gz  # Pre-extracted subset
│       └── diagnostic_positions.tsv  # SNP positions for filtering
└── liftover/
    ├── grch38-chm13v2.chain     # T2T liftover (6 MB)
    └── hg19-chm13v2.chain       # T2T liftover (6 MB)
```

## Running Validations

### All-in-One Benchmark (older scripts)

These scripts predate the concordance runs above and did not produce the published numbers:

```bash
# Full benchmark with 12 threads (recommended)
python scripts/run_benchmarks.py --threads 12

# Quick development benchmark with subsampling
python scripts/run_benchmarks.py --subsample 50 --threads 12
```

This runs validation against all available datasets and generates:
- Console summary table
- `results/benchmark_results.json` - Machine-readable results

**Expected runtime:** ~53 minutes with 12 threads for full benchmark on Apple M3 Max.

### 1000 Genomes Validation

This validates yallHap against 1,233 male samples from 1000 Genomes Phase 3.

```bash
python scripts/validate_1kg.py
```

**Expected output:**

```
Classifying 1233 samples...

Results:
  Same major lineage: 1230/1233 (99.8%)
  Wrong lineage: 3/1233 (0.2%)
  Exact match: 109/1233 (8.84%)

Mean confidence: 0.994
Mean derived SNPs: 15.4

Notes:
- "Exact match" requires identical haplogroup names
- Low exact match rate is expected due to different tree versions
  (yallHap uses YFull 2025, ground truth uses ISOGG 2016)
- "Same major lineage" means the first letter matches (R, J, I, etc.)
- 3 wrong samples: 2 rare A0 haplogroups (YBrowse database issue), 1 NO/K confusion
```

### Ancient DNA Validation

This validates yallHap against ancient samples from the Allen Ancient DNA Resource (AADR).

**Important:** AADR samples are stratified by **variant density** (percentage of called variants in the chrY VCF), not by sequencing coverage metadata. This provides a more accurate measure of data quality directly from the VCF.

#### Stratified Validation

```bash
# Run stratified validation with up to 500 samples per density bin
python scripts/validate_aadr_stratified.py \
  --samples-per-bin 500 \
  --threads 12 \
  -o results/aadr_density_stratified.md
```

This older script scores first-letter matches on AADR v54 and its published figures are
withdrawn; [docs/validation/aadr_v66p1.md](docs/validation/aadr_v66p1.md) has the current
results by share of chrY sites called.

#### Decile Analysis

For finer-grained analysis:

```bash
python scripts/validate_aadr_stratified.py \
  --deciles \
  --samples-per-bin 200 \
  --threads 12 \
  -o results/aadr_deciles.md
```

### gnomAD High-Coverage Validation

This validates yallHap against gnomAD HGDP/1000G high-coverage samples with allelic depth (AD) information.

#### Downloading gnomAD Data

```bash
# Full dataset (~9GB, required for comprehensive validation)
python scripts/download_gnomad_highcov.py

# Or extract just the validation subset (faster)
python scripts/download_gnomad_highcov.py --sample-only
```

**Data source:**
- URL: `https://gnomad-public-us-east-1.s3.amazonaws.com/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz`
- Reference: GRCh38
- Samples: 4,151 (HGDP + 1000 Genomes high-coverage)
- Key feature: AD (allelic depth) fields for Bayesian classification

**Expected results:**
- Same major lineage: 99.9% (1,231 samples with ground truth overlap)
- 1 A0 misclassification (YBrowse database issue, same as 1KG)
- High confidence (>0.99) with 20-30 derived SNPs per sample on average

### Ancient Tool Comparison

Compare yallHap against yhaplo, Yleaf, and pathPhynder on the 9 ancient samples:

```bash
python scripts/gather_validation_and_comparative_data.py \
  -o results/validation_report_ancient_local.md \
  --threads 12
```

**Key findings from tool comparison:**
- yhaplo misclassifies Kennewick Man (calls CT instead of Q)
- Yleaf correctly classifies all 9 samples with QC 1.0, matching ground truth exactly for 2/9 samples (VK287, VK292)
  - **Note:** Initial macOS testing returned "NA" for all samples due to a known multiprocessing bug ([GitHub issue #34](https://github.com/genid/Yleaf/issues/34)). Results require applying a workaround on macOS/Windows.
- pathPhynder achieves deepest resolution but requires BAM input and is slower
- yallHap Bayesian mode matches ground truth in 4/9 samples vs 1/9 for heuristic

## ISOGG Validation

The ISOGG nomenclature mapping was validated on AADR samples with published ISOGG haplogroup annotations.

### Validation Results (6,750 samples with ≥4% variant density)

| Metric | Count | Percentage |
|--------|-------|------------|
| Exact match | 1,358 | 20.1% |
| Prefix match | 5,143 | 76.2% |
| Major clade match | 101 | 1.5% |
| Mismatch | 148 | 2.2% |
| **Compatible (exact + prefix)** | **6,501** | **96.3%** |

**Match Type Definitions:**
- **Exact match**: Normalized ISOGG strings are identical
- **Prefix match**: One is a prefix of the other (e.g., R1b vs R1b1a1b1a1a)
- **Major clade match**: Same first letter but different subclades (e.g., R1a vs R1b)
- **Mismatch**: Different major clades (e.g., I2 vs R1b)

### Mismatch Analysis

The 148 mismatches (2.2%) fall into two main categories:

1. **Ancestral stops not captured by string prefix matching** (~45 samples):
   - H→F (17): F is ancestral to GHIJK; phylogenetically correct
   - Q→P (16): P is ancestral to QR; phylogenetically correct
   - R→P (12): P is ancestral to R; phylogenetically correct

2. **Cross-clade conflicts** (~100 samples):
   - I→O (10), I→R (7), S→R (6), R→I (5), Q→R (5), etc.
   - These likely reflect ground truth errors, low-confidence calls, or ISOGG database gaps

**Key Insight**: Many "mismatches" are phylogenetically correct because ISOGG string matching doesn't recognize that F is ancestral to H, or P is ancestral to Q/R.

### Running ISOGG Validation

```bash
# Full validation with ≥4% density filter (default)
python scripts/validate_isogg.py --threads 12

# Without density filter (includes low-coverage samples)
python scripts/validate_isogg.py --no-density-filter --threads 12
```

## ISOGG Output

yallHap v0.2.0 supports ISOGG haplogroup nomenclature output:

```bash
# CLI usage
yallhap classify --vcf sample.vcf.gz --isogg

# Python API
result = classifier.classify(vcf_path, sample_id)
if result.isogg_haplogroup:
    print(f"ISOGG: {result.isogg_haplogroup}")
```

## Ancient DNA Modes

yallHap provides four approaches for ancient DNA:

1. **Standard mode**: No special handling; suitable for well-preserved samples
2. **Transversions-only mode** (`--transversions-only`): Excludes all transitions; strictest
3. **Damage rescaling** (`--ancient --damage-rescale moderate`): Downweights transitions
4. **Bayesian ancient mode** (`--ancient --bayesian`): Probabilistic scoring with adjusted error rates

**Recommended for ancient DNA:** Use `--ancient --bayesian` for best accuracy.

## Understanding Results

### Major Lineage vs Exact Match

yallHap uses the YFull 2025 tree, while many ground truth datasets use older ISOGG nomenclature. This causes low "exact match" rates even when classifications are correct.

**Example:**
- Ground truth: `R1b1a1a2a1a2c` (ISOGG 2016)
- yallHap call: `R-L21` (YFull 2025)
- These represent the **same haplogroup** with different naming conventions

### Heuristic vs Bayesian Mode

| Mode | Use case | AD required | 1000 Genomes on lineage | AADR exact, attainable node | AADR other lineage |
|------|----------|-------------|---:|---:|---:|
| Heuristic | General use | No | 99.9% | 32.1% | 0.8% |
| Heuristic, ancient | Ancient DNA | No | 99.9% | 22.3% | 0.6% |
| Bayesian | General use | Optional | 99.7% | 70.0% | 2.7% |
| Bayesian, ancient | Ancient DNA | Optional | 99.7% | 62.4% | 4.1% |

On modern genomes the two engines agree with the labels equally well. On ancient DNA the
Bayesian engine calls much closer to what the data supports, and leaves the label's
lineage somewhat more often.

### Variant Density Metric

Variant density is calculated as:

```
variant_density = (called_variants / total_variants_in_VCF) × 100%
```

This is computed directly from the chrY VCF and cached in `data/ancient/aadr_variant_density.json` for efficiency. It provides a more reliable stratification metric than coverage metadata, which is only available for a subset of AADR samples.

## Validation Scripts Reference

| Script | Purpose |
|--------|---------|
| `scripts/download_1kg_validation.py` | Downloads 1000 Genomes Phase 3 VCF and panel |
| `scripts/download_ancient_test_data.py` | Creates ancient DNA ground truth TSV |
| `scripts/download_gnomad_highcov.py` | Downloads gnomAD HGDP/1KG high-coverage VCF |
| `scripts/download_liftover_chains.py` | Downloads T2T liftover chain files |
| `scripts/run_benchmarks.py` | Runs comprehensive benchmark suite |
| `scripts/validate_aadr_stratified.py` | AADR validation with variant density stratification |
| `scripts/gather_validation_and_comparative_data.py` | Multi-tool comparison on ancient samples |
| `scripts/prep_for_zenodo.py` | Packages validation data for Zenodo upload |

## Troubleshooting

### "No Y chromosome found in VCF"

The VCF must contain a Y chromosome contig. Check with:

```bash
bcftools view -h sample.vcf.gz | grep "^##contig.*Y"
```

### "Position index is empty"

Ensure the SNP database matches your reference:
- `ybrowse_snps.csv` for GRCh38
- `ybrowse_snps_hg19.csv` for GRCh37

### "Sample not found in VCF"

List samples in VCF with:

```bash
bcftools query -l sample.vcf.gz
```

### Low accuracy on ancient samples

Use Bayesian ancient mode for best results:

```python
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    bayesian=True,
    ancient_mode=True,
)
```

Or via CLI:

```bash
yallhap classify --vcf ancient.vcf.gz --ancient --bayesian
```

### gnomAD index file outdated

If you see warnings about outdated index, rebuild locally:

```bash
tabix -f data/validation_highcov/vcf/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz
```

## Reproducing Published Results

See [Reproducing the concordance results](#reproducing-the-concordance-results).
