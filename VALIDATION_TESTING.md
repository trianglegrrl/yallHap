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
| gnomAD v3.1.2 HGDP/1KG, 1000 Genomes men (~30x) | 1,199 | yhaplo's 1000Y calls, as for Phase 3 | GRCh38 | [docs/validation/gnomad_v312_1kg.md](docs/validation/gnomad_v312_1kg.md) |
| gnomAD v3.1.2 HGDP/1KG, HGDP men (~30x) | 545 | yhaplo on the same genotypes (REFERENCE_DATA.md) | GRCh38 | [docs/validation/gnomad_v312_hgdp.md](docs/validation/gnomad_v312_hgdp.md) |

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
| AADR | Bayesian, uniform prior | 36.5% | 69.8% | 97.1% | 2.7% |
| AADR | Bayesian, ancient | 31.9% | 62.2% | 95.6% | 4.1% |
| gnomAD, 1000 Genomes men | Heuristic | 11.1% | 11.1% | 99.9% | 0.1% |
| gnomAD, 1000 Genomes men | Bayesian, uniform prior | 9.0% | 9.0% | 99.9% | 0.1% |
| gnomAD, HGDP men | Heuristic | 2.9% | 2.9% | 99.4% | 0.6% |
| gnomAD, HGDP men | Bayesian, uniform prior | 3.1% | 3.1% | 99.4% | 0.6% |

- On 1000 Genomes the engines don't differ significantly; both usually call deeper than
  yhaplo (74% of men heuristic, 86% Bayesian).
- On AADR the Bayesian engine reaches the attainable node far more often than the
  heuristic, which stops a median of 4 to 6 levels short, but leaves the label's
  lineage more often (p < 10^-20 for both differences).
- The edge-length prior gives the same calls as the uniform prior (AADR exact: 46 vs 47
  discordant men, p = 1).
- On gnomAD's ~30x genomes of the same 1000 Genomes men, both engines stay on yhaplo's
  lineage for all but one man and call deeper than yhaplo more often than at ~4x (84%
  heuristic, 91% Bayesian); the engines don't differ significantly (exact: 31 vs 56
  discordant men, Holm p = 0.097). Heuristic ancient mode stops above the label for 72%
  of these men, against 25% on the Phase 3 genotypes; Bayesian ancient mode gives the
  uniform prior's calls.
- On the HGDP men, labelled by yhaplo from the same genotypes, every configuration stays
  on the label's lineage for 99.4% to 99.6% of men and the engines don't differ (exact:
  8 vs 7 discordant men, Holm p = 1). With whole-genome data no label is deeper than the
  data can show, so on gnomAD the attainable node is the label.
- The ISOGG comparison below predates these runs and has not been re-run with the
  current code.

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

# gnomAD v3.1.2 HGDP/1KG chrY (GRCh38, 9.0 GB; URL in the gnomAD section below).
# Sites: every chrY position in the bundle's GRCh38 SNP database. Samples: the 1000
# Genomes men scored above, and every HGDP sample. FORMAT is cut to GT/GQ/DP/AD.
python -c 'import csv; rows = csv.DictReader(open("bundle-2026.10/ybrowse_snps_grch38.csv")); \
    sites = sorted({int(r["start"]) for r in rows if r["seqid"] == "chrY"}); \
    print("".join(f"chrY\t{p}\n" for p in sites), end="")' > grch38_sites.tsv
G=gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz
tail -n +2 results/1kg_phase3/calls.tsv | cut -f1,5 > gnomad_1kg_labels.tsv
bcftools query -l $G | sort | comm -12 <(cut -f1 gnomad_1kg_labels.tsv | sort) - > gnomad_men.txt
bcftools query -l $G | grep '^HGDP' > hgdp_samples.txt
for S in gnomad_men hgdp_samples; do
    bcftools view -T grch38_sites.tsv -S $S.txt -Ou $G \
        | bcftools annotate -x '^FORMAT/GT,FORMAT/GQ,FORMAT/DP,FORMAT/AD' -Oz -o $S.chrY.vcf.gz
    tabix -p vcf $S.chrY.vcf.gz
done   # the runs split this by region with bcftools view -r to run it in parallel
mv gnomad_men.chrY.vcf.gz gnomad_v312_1kg_men.chrY.vcf.gz
mv gnomad_men.chrY.vcf.gz.tbi gnomad_v312_1kg_men.chrY.vcf.gz.tbi
mv hgdp_samples.chrY.vcf.gz gnomad_v312_hgdp.chrY.vcf.gz
mv hgdp_samples.chrY.vcf.gz.tbi gnomad_v312_hgdp.chrY.vcf.gz.tbi

# HGDP labels: men are the samples with a call at >= 50% of the sites (call_density in
# validate_concordance.py); lift them to GRCh37, keep the 1000 Genomes Phase 3 chrY
# sites, and run yhaplo (2.1.14.dev5) on them
python -c 'import importlib.util as u; s = u.spec_from_file_location("vc", "scripts/validate_concordance.py"); \
    vc = u.module_from_spec(s); s.loader.exec_module(vc); \
    d = vc.call_density("gnomad_v312_hgdp.chrY.vcf.gz"); \
    print("".join(f"{k}\n" for k, v in sorted(d.items()) if v >= 0.5), end="")' > hgdp_men.txt
python scripts/lift_vcf_grch37.py --vcf gnomad_v312_hgdp.chrY.vcf.gz --samples hgdp_men.txt \
    --chain bundle-2026.10/liftover/hg38ToHg19.over.chain.gz --fasta hs37d5_Y.fa \
    --out gnomad_v312_hgdp_men.grch37.vcf.gz
bcftools query -f '%CHROM\t%POS\n' ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz \
    > phase3_chrY_sites.tsv
bcftools view -T phase3_chrY_sites.tsv -Oz -o gnomad_v312_hgdp_men.grch37.p3sites.vcf.gz \
    gnomad_v312_hgdp_men.grch37.vcf.gz
yhaplo -i gnomad_v312_hgdp_men.grch37.p3sites.vcf.gz -o yhaplo_hgdp
awk '{print $1"\t"$2}' yhaplo_hgdp/haplogroups.*.txt > hgdp_yhaplo.tsv

python scripts/validate_concordance.py --vcf gnomad_v312_1kg_men.chrY.vcf.gz \
    --labels gnomad_1kg_labels.tsv --reference grch38 --bundle bundle-2026.10 \
    --dataset "gnomAD v3.1.2 HGDP/1KG high-coverage chrY, 1000 Genomes men (labels: yhaplo 1000Y output)" \
    --out results/gnomad_v312_1kg --workers 56 --chunk 22
python scripts/validate_concordance.py --vcf gnomad_v312_hgdp.chrY.vcf.gz \
    --labels hgdp_yhaplo.tsv --reference grch38 --bundle bundle-2026.10 \
    --dataset "gnomAD v3.1.2 HGDP/1KG high-coverage chrY, HGDP men (labels: yhaplo on the same genotypes, lifted to GRCh37, at 1kG Phase 3 chrY sites)" \
    --out results/gnomad_v312_hgdp --workers 56 --chunk 10
python scripts/score_attainable.py results/gnomad_v312_1kg \
    --vcf gnomad_v312_1kg_men.chrY.vcf.gz --bundle bundle-2026.10 --reference grch38
python scripts/score_attainable.py results/gnomad_v312_hgdp \
    --vcf gnomad_v312_hgdp.chrY.vcf.gz --bundle bundle-2026.10 --reference grch38

# Tables
python scripts/render_validation.py results/aadr_v66p1/summary.json \
    --attainable results/aadr_v66p1/summary_attainable.json > docs/validation/aadr_v66p1.md
python scripts/render_validation.py results/1kg_phase3/summary.json \
    --attainable results/1kg_phase3/summary_attainable.json > docs/validation/1kg_phase3.md
for D in gnomad_v312_1kg gnomad_v312_hgdp; do
    python scripts/render_validation.py results/$D/summary.json \
        --attainable results/$D/summary_attainable.json > docs/validation/$D.md
done
```

`validate_concordance.py` takes `--workers` and `--chunk`. Each worker reads its chunk of
men once and classifies it with all seven configurations, so it holds all seven
classifiers: about 7.4 GB per worker on the gnomAD VCF. The AADR run took 25 minutes and the
two gnomAD runs 14 and 9 minutes, with 56 workers on a 64-core, 512 GB machine.

The AADR results are from yallHap 2.0.0 (run 2026-12-02). The 1000 Genomes and gnomAD
results are from the development branch a month earlier; the one change to calls since
then turns a Bayesian call with no derived site into a no-call, and those three datasets
have no such call. Re-running 1000 Genomes at 2.0.0 gave the same call for every man in
every configuration.

## Quick Start

### Option 1: Read the published results

The validation record on Zenodo ([10.5281/zenodo.24760579](https://doi.org/10.5281/zenodo.24760579),
`yallhap-validation-v5.tar.gz`; contents in
[ZENODO_MANIFEST.md](ZENODO_MANIFEST.md)) holds the per-man calls, summaries, tables and
scripts of the runs above. The same files are in this repository under `results/`,
`docs/validation/` and `scripts/`. It holds no genotype or reference data. Earlier
versions of the record (v4 and before) are withdrawn.

### Option 2: Re-run from the original sources

```bash
# Reference files, pinned
yallhap download --data-dir data/ --bundle 2026.10

# 1000 Genomes Phase 3 chrY (GRCh37)
python scripts/download_1kg_validation.py

# AADR v66.p1 1240K: download the .geno, .snp, .ind and .anno files from
# Dataverse (doi:10.7910/DVN/FFIDCW). scripts/download_aadr.py fetches v54.1,
# which is not the release these results use.

# gnomAD v3.1.2 HGDP/1KG chrY (GRCh38, ~9 GB)
python scripts/download_gnomad_highcov.py
```

Then follow [Reproducing the concordance results](#reproducing-the-concordance-results).

## Test tiers

| Tier | Run with | Needs |
|---|---|---|
| fast (every push) | `pytest` | nothing; `-m "not vm and not release"` is in the default options |
| `vm` (per merge batch) | `python scripts/vm_tier.py --data DIR --out summary.json` | the full reference data in `DIR` |
| `release` | the same with `--release` | the data and the release-only inputs |

A `vm` or `release` test reads its files through `require_data("yfull_tree.json")` in
`tests/conftest.py`, from the directory named by `YALLHAP_TEST_DATA`. If the variable is
unset or the file is missing the test **fails**; it never skips. Nothing in the fast tier
reads that variable.

`scripts/vm_tier.py` is the one entry point:

1. It checks every file in `DIR` against the sha256 in `DIR/BUNDLE.json` (else
   `DIR/MANIFEST.json`, or `--manifest FILE`) and the chain checksums pinned in the package,
   and stops on a mismatch or a missing file. `--bundle 2026.10` first fetches that
   published bundle into `DIR`; without it an existing `DIR` is reused.
2. It runs `pytest -m vm` (`-m "vm or release"` with `--release`) with `YALLHAP_TEST_DATA`
   set, then each command registered in `STEPS` at the top of the script. The first is the
   full-tree ISOGG nesting count with a ceiling per count, which only ever goes down. Other
   tasks add their steps by appending `(name, argv)` to `STEPS`.
3. It writes `--out`: the git commit (`--commit` when run from a `git archive`), package
   version, each data file's sha256, each step's status and duration, and the pytest
   counts. The exit code is non-zero if any of it failed. Commit the summary so drift shows
   in review.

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

## Running Validations

### 1000 Genomes and AADR

See [Reproducing the concordance results](#reproducing-the-concordance-results). The
earlier runners (`run_benchmarks.py`, `validate_1kg.py`, `validate_aadr_stratified.py`)
scored first-letter matches and were removed in 2.0; their results are withdrawn.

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

The 2.0 results, how the men were chosen and how the HGDP men were labelled are in the
concordance section above and in REFERENCE_DATA.md. The earlier releases' gnomAD results
are withdrawn.

### Ancient Tool Comparison

`scripts/run_yallhap_ancient_comparison.sh`, `scripts/5_yleaf.sh` and
`scripts/6_ancient_comparison.sh` run yallHap, Yleaf and pathPhynder on the 9 ancient
samples. Their paths default to the machine they were written on; set `BASE_DIR`,
`VCF_DIR`, `OUTPUT_DIR`, `TREE`, `SNP_DB` and the like in the environment to override
them. The findings below come from the earlier `gather_validation_and_comparative_data.py`
run and have not been repeated with the current code.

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

yallHap supports ISOGG haplogroup nomenclature output:

```bash
# CLI usage
yallhap classify sample.vcf.gz --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv --reference grch38 --isogg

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

[docs/guide.md](docs/guide.md#ancient-dna) says which to use, from the AADR benchmark and
a simulation of damaged samples.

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
| Bayesian | General use | Optional | 99.7% | 69.8% | 2.7% |
| Bayesian, ancient | Ancient DNA | Optional | 99.7% | 62.2% | 4.1% |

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
| `scripts/eigenstrat_to_vcf.py` | Writes AADR's chrY genotypes as a haploid VCF |
| `scripts/validate_concordance.py` | Runs the seven configurations and scores them against labels |
| `scripts/score_attainable.py` | Re-scores calls against the deepest node the data can show |
| `scripts/render_validation.py` | Renders the published tables from the results JSON |
| `scripts/download_aadr.py` | Downloads the v54.1 release of AADR, older than the one the results use |
| `scripts/lift_vcf_grch37.py` | Lifts a GRCh38 chrY VCF to GRCh37 |
| `scripts/prep_for_zenodo.py` | Builds the validation record for Zenodo (results, tables, scripts) |

## Troubleshooting

### "No Y chromosome found in VCF"

The VCF must contain a Y chromosome contig. Check with:

```bash
bcftools view -h sample.vcf.gz | grep "^##contig.*Y"
```

### "No tree SNP has a ... position in the SNP database"

The SNP database doesn't match `-r`. Use:
- `ybrowse_snps_grch38.csv` for GRCh38
- `ybrowse_snps_grch37.csv` for GRCh37

### "Sample not found in VCF"

List samples in VCF with:

```bash
bcftools query -l sample.vcf.gz
```

### Low accuracy on ancient samples

Use `--ancient --bayesian` unless the libraries are UDG-treated, then `--bayesian
--min-depth 1`. The guide's
[Ancient DNA](docs/guide.md#ancient-dna) section gives the AADR figures behind this.

### gnomAD index file outdated

If you see warnings about outdated index, rebuild locally:

```bash
tabix -f data/validation_highcov/vcf/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz
```

## Reproducing Published Results

See [Reproducing the concordance results](#reproducing-the-concordance-results).
