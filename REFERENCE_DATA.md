# Reference Data for Y-chromosome Haplogroup Validation

This document describes the reference datasets used for yallHap validation and how to obtain them.

## Summary of Validation Datasets

| Dataset | Men scored | Coverage | Reference | Labels | Results |
|---------|-----------:|----------|-----------|--------|---------|
| 1KG Phase 3 | 1,201 | ~4x | GRCh37 | yhaplo's 1000Y calls (Poznik et al. 2016) | [docs/validation/1kg_phase3.md](docs/validation/1kg_phase3.md) |
| AADR v66.p1 1240K | 10,993 | Variable | GRCh37 | AADR annotation | [docs/validation/aadr_v66p1.md](docs/validation/aadr_v66p1.md) |
| gnomAD v3.1.2, 1000 Genomes men | 1,199 | ~30x | GRCh38 | yhaplo's 1000Y calls, as for 1KG Phase 3 | [docs/validation/gnomad_v312_1kg.md](docs/validation/gnomad_v312_1kg.md) |
| gnomAD v3.1.2, HGDP men | 545 | ~30x | GRCh38 | yhaplo on the same genotypes (below) | [docs/validation/gnomad_v312_hgdp.md](docs/validation/gnomad_v312_hgdp.md) |

The labels come from other tools run on the same data, so the results measure
concordance with those tools; VALIDATION_TESTING.md has the summary and the commands.

## 1000 Genomes Phase 3 (Primary Validation)

The 1000 Genomes Project provides the gold-standard validation dataset with published ground-truth haplogroup calls from Poznik et al. 2016.

### Phase 3 chrY VCF

**Primary download (EBI FTP):**
```bash
# Phase 3 chrY VCF and index (~13 MB compressed)
wget http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz
wget http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz.tbi

# Sample panel file (maps sample IDs to populations)
wget http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
```

**NCBI mirror (alternative):**
```bash
wget https://ftp-trace.ncbi.nih.gov/1000genomes/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz
wget https://ftp-trace.ncbi.nih.gov/1000genomes/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz.tbi
```

Key specifications: **1,244 males** from 26 populations, **~65,000 biallelic SNVs**, GRCh37 coordinates, Ensembl chromosome naming (uses "Y" not "chrY"), haploid genotype format. The .tbi tabix index enables random access.

### Poznik 2016 Ground-Truth Haplogroups

The seminal haplogroup reference for 1000 Genomes males comes from Poznik et al. 2016 (*Nature Genetics*), which assigned haplogroups to all **1,244 Phase 3 males** using ISOGG nomenclature.

**Paper and supplementary data:**
- **Full citation:** Poznik GD et al. "Punctuated bursts in human male demography inferred from 1,244 worldwide Y-chromosome sequences." *Nature Genetics* 48, 593–599 (2016)
- **DOI:** https://doi.org/10.1038/ng.3559
- **Supplementary Data:** Download from https://www.nature.com/articles/ng.3559#Sec14

**yhaplo software and reference data:**
```bash
# Clone the 23andMe yhaplo repository (contains ISOGG SNP data + example 1KG data)
git clone https://github.com/23andMe/yhaplo.git
cd yhaplo
pip install --editable .[vcf]

# Run on built-in 1000 Genomes example data
yhaplo --example_text
```

**Important note on naming convention:** Poznik 2016 uses the **ISOGG tree from January 2016**. The ISOGG tree has been updated substantially since then—yallHap uses the YFull 2024 tree with different nomenclature. This is one reason exact matches are rare even when yallHap stays on the label's lineage.

### Automated Download

```bash
python scripts/download_1kg_validation.py
```

This creates:
- `data/validation/1kg_chrY_phase3.vcf.gz` - Filtered to males only
- `data/validation/poznik2016_haplogroups.tsv` - Ground truth mappings
- `data/validation/ybrowse_snps_hg19.csv` - GRCh37 SNP positions

## Allen Ancient DNA Resource (AADR)

The AADR provides ancient DNA samples with haplogroup annotations for archaeogenetic validation.

### Dataset Details

- **Version:** v66.p1 1240K (doi:10.7910/DVN/FFIDCW); earlier releases used v54
- **Total samples:** ~15,000+ (Y-chr annotations for subset)
- **Reference:** GRCh37
- **Format:** packed EIGENSTRAT (converted with `scripts/eigenstrat_to_vcf.py`)

### Ground Truth Quality

AADR ground truth uses mixed nomenclature:
- Some samples have proper haplogroup names (e.g., "R-L21") ✓
- Others have SNP-only names (e.g., "M458") - cannot compare directly

`scripts/validate_concordance.py` places each label on the tree by node name, or by the SNP
in its terminal mutation name when that SNP sits on a single node under the right clade. Of
the v66.p1 males, 10,993 were scored; 1,132 had no Y label, 192 had only a manual label in
ISOGG notation, which isn't placed, and 51 had labels that can't be placed unambiguously.

### Automated Download

```bash
python scripts/download_ancient_test_data.py
```

This creates:
- `data/ancient/aadr_chrY_v2.vcf.gz` - Y-chromosome variants
- `data/ancient/aadr_1240k_ground_truth.tsv` - Haplogroup annotations

### Ancient DNA Considerations

Ancient samples require special handling due to post-mortem damage:

1. **Transversions-only mode** (recommended): Ignores all C>T and G>A transitions
2. **Lower coverage**: Mean 11.8 derived SNPs vs 15.4 for modern samples
3. **Variable quality**: Some samples have very few callable positions

## gnomAD HGDP/1000G High-Coverage

The gnomAD v3.1 release includes high-coverage resequencing of HGDP and 1000 Genomes samples, enabling validation on GRCh38.

### Dataset Details

- **URL:** `https://gnomad-public-us-east-1.s3.amazonaws.com/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz`
- **Reference:** GRCh38
- **Total samples:** 4,151 (HGDP + 1000 Genomes)
- **Coverage:** ~30x
- **Key feature:** AD (allelic depth) fields

### Automated Download

```bash
# Full VCF (~9 GB)
python scripts/download_gnomad_highcov.py

# Sample-only subset (faster)
python scripts/download_gnomad_highcov.py --sample-only
```

This creates:
- `data/validation_highcov/vcf/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz`
- `data/validation_highcov/vcf/gnomad.genomes.v3.1.2.hgdp_tgp.chrY.vcf.bgz.tbi`

### Men and labels

The 2.0 runs use two groups from the VCF:

- **1000 Genomes men (1,199).** The 1,201 men scored on Phase 3 (results/1kg_phase3),
  less 2 not in gnomAD, with the same labels: yhaplo's 1000Y calls (Poznik et al. 2016).
  The same men at ~4x and ~30x, scored against the same labels.
- **HGDP men (545).** Labelled with yhaplo (2.1.14.dev5) on the same genotypes. Men are the 554 HGDP samples
  with a call at 50% or more of the chrY sites (the women have under 1%; 3 samples in
  between were left out); 9 of their labels name SNPs the YFull tree doesn't have.

yhaplo places SNPs at their GRCh37 positions (ISOGG 2016), so the HGDP genotypes were
lifted with UCSC's hg38ToHg19 chain (`scripts/lift_vcf_grch37.py`, keeping sites with one
match on Y whose GRCh37 base is the REF allele) and then restricted to the 62,042 chrY
sites of the 1000 Genomes Phase 3 VCF, the callable regions yhaplo's own 1000Y labels
came from. Over the whole of chrY, gnomAD's reference calls in the X-transposed and
other hard-to-map regions read as ancestral at early branches, and yhaplo stops at a
node with three ancestral calls: 57 of the 554 men were labelled BT. Checked on the
1000 Genomes men, the same route gives yhaplo's published 1000Y label for 1,116 of 1,199
(93%), and mostly a neighbouring node for the rest; without the site restriction, 471
(39%).

Because these labels come from the genotypes yallHap reads, the HGDP results measure
agreement with yhaplo on identical input, more so than any other dataset here.

### Benefits of gnomAD Validation

- **GRCh38 reference**: Validates coordinate mapping
- **High coverage**: about 30x, with AD (allelic depth) at variant sites; reference-block calls have none
- **The same men at two coverages**: the 1000 Genomes men here and in Phase 3

## Reference Phylogeny and SNP Database

### YFull Tree

The YFull consortium maintains the most comprehensive Y-chromosome phylogeny and publishes a numbered release roughly monthly.

**Download:**
```bash
# The current release
yallhap download --data-dir data/

# A specific release, e.g. to reproduce an earlier result
yallhap download --data-dir data/ --yfull-release 14.05.0
```

`yallhap download` fetches `ytree/tree_<release>.zip` from [YFullTeam/YTree](https://github.com/YFullTeam/YTree) and records the release number in `data/yfull_tree.version`, so `tree_version` in every result names it (for example `YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)`).

**Release 14.06.0 (2026-09-22):** 69,676 nodes, JSON, 15 MB.

### YBrowse SNP Database

Thomas Krahn (YSEQ) maintains the YBrowse database of named Y SNPs.

| File | Source | Date | chrY rows | Positions loaded | Tree nodes with sites (14.06.0) |
|---|---|---|---|---|---|
| `ybrowse_snps_grch38.csv` | YBrowse `snps_hg38.csv` | regenerated daily (checked 2026-10-28) | 3,241,723 | 2,836,586 | 43,264 |
| `ybrowse_snps_grch37.csv` | lifted from the GRCh38 file with UCSC `hg38ToHg19` | built at download | 3,186,302 | 2,786,080 | 43,112 |
| `ybrowse_snps_t2t.csv` | lifted from the GRCh38 file with T2T `grch38-chm13v2` | built at `download --t2t` | 3,120,669 | 2,734,779 | 43,014 |
| YBrowse `snps_hg19.csv` (no longer downloaded) | YBrowse | frozen 2017-12-17 | 307,564 | 261,050 | 22,741 |

YBrowse stopped exporting hg19 positions in 2017, so `yallhap download` builds the GRCh37 file by lifting the current GRCh38 file with UCSC's [hg38ToHg19 chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/) (hg19 and GRCh37 chrY are identical). Only sites with a single plus-strand hit are kept: on 2026-10-28, 52,728 sites fell outside the chain, 2,470 hit the minus strand and 223 another chromosome. Where the 2017 file and the lift both place a SNP, they agree on 320,588 of 320,684 names (99.97%). The `MANIFEST.json` entry records the sha256 of both inputs and these counts.

Lifted rows carry `source` = `liftover:hg38ToHg19`. Loading a GRCh37 file without it (an older download of the 2017 export) prints a warning.

**Tables of the tree's SNPs:** `yallhap download`, or the first `classify` or `batch` with a tree, writes each SNP file's rows for the SNPs the tree names beside it, as `<file>.tree-<first 12 characters of the tree's sha256>.csv`: 482,808 SNPs in 76 MB for YFull 14.08.0 and the GRCh38 file. Later runs read the table rather than the whole file. Its first line records the table format, the SNP file's name and sha256, the tree's sha256, the yallHap version that wrote it, and the whole file's `lifted_from` and skipped-row counts; a table that doesn't match the SNP file, tree and yallHap version in use, or whose rows don't match the count and sha256 recorded for them, is rebuilt. A pipeline can put the table anywhere: `yallhap snp-table -t <tree> -s <csv> -o <path>` writes one, and `classify --snp-table <path>` (or `batch`) reads it, or writes it there when it is missing or out of date. Results record the SNP file itself, never the table, so the tables aren't in `MANIFEST.json` or in a bundle, and deleting one is safe.

**Format:** GFF-style CSV with columns for position, ancestral/derived alleles, and aliases.

### Reference bundles

The upstream files change (YBrowse daily, YFull monthly), so a result is reproducible only from the exact files that made it. A reference bundle is a manifest listing each file with its sha256, size and source: it pins the tree, ISOGG lists and chains, and lists YBrowse's SNP files by checksum only, so those are whatever YBrowse serves that day.

```bash
# Snapshot a data directory (after 'yallhap download')
yallhap bundle create --data-dir data/ --name 2026.10 --base-url https://zenodo.org/records/<id>/files/

# Fetch and verify a published snapshot (a name, or any manifest file or https:// URL)
yallhap download --data-dir data/ --bundle 2026.10
```

Published bundles:

| Bundle | Contents | Record |
|---|---|---|
| `2026.10` | YFull 14.06.0, ISOGG lists of 2021-11-08, UCSC hg38ToHg19 and T2T chains; YBrowse GRCh38 of 2026-10-28 by checksum | [10.5281/zenodo.23737214](https://doi.org/10.5281/zenodo.23737214) |

All versions: concept DOI [10.5281/zenodo.23737213](https://doi.org/10.5281/zenodo.23737213).

YBrowse states no licence, so the bundle lists its SNP file and the GRCh37 and T2T files lifted from it by sha256 but doesn't mirror them (`"mirrored": false`). `download --bundle` fetches the mirrored files (YFull tree, ISOGG lists, chains), then takes the YBrowse file from YBrowse and rebuilds the lifted ones. If YBrowse has changed since the bundle was made, it says so, and results made with the new files record their own sha256 but no bundle name. Keeping a copy of the YBrowse file you used is the only way to reproduce a result exactly.

The validation scripts record each file a run read: its sha256 and size, and the `downloaded` time and `source` from `MANIFEST.json`. Those two are the file's upstream record, when and from where it was first fetched (or `liftover:...` for a lifted file): for a file from a bundle's mirror they are the bundle's record, not that machine's download; for a YBrowse file they are the download that fetched it.

`bundle create` refuses a file that changed since it was downloaded, and a GRCh37 file lifted from a different GRCh38 file than the one beside it. `download --bundle` deletes any file whose checksum doesn't match. The manifest is kept as `BUNDLE.json`, and every result made from those files carries `"bundle": "2026.10"` in `reference_data`. Classification refuses a file in a bundle directory that no longer matches the manifest, and a tree and SNP database from two different bundles.

### ISOGG SNP list

`--isogg` uses pathPhynder's curated ISOGG list, `211108.snps_isogg_curated[.b38].txt`, dated 2021-11-08. ISOGG names newer than that are not available.

### T2T-CHM13v2 positions

```bash
yallhap download --data-dir data/ --t2t
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_t2t.csv -r t2t
```

`--t2t` downloads the T2T consortium's `grch38-chm13v2` and `hg19-chm13v2` chains into `data/liftover/` and builds `ybrowse_snps_t2t.csv` once, by lifting the GRCh38 file. On 2026-10-28: 3,120,669 of 3,241,723 sites lifted, 73,087 outside the chain, 47,967 on the minus strand. (Passing the GRCh38 file with `-r t2t` still works; it lifts the positions at every run.)

**How good the positions are.** We checked each lifted site against the CHM13v2 chrY sequence (GenBank CP086569.2). On the plus strand, the T2T base is one of the SNP's two alleles at 3,110,615 of 3,112,960 sites (99.92%). For comparison, the GRCh38 file itself agrees with the GRCh38 sequence at 99.81% of its sites, so the lift adds essentially no error. Minus-strand hits, with their alleles complemented, agree at only 93% (44,399 of 47,801), so they are dropped. They are the only T2T sites of 99 of the 43,264 tree nodes that have GRCh38 sites. The same check on GRCh37 gives 99.83% for plus-strand hits and 72% for minus-strand ones.

## Extracting chrY from Whole-Genome Files

If you need to extract Y-chromosome data from whole-genome VCFs:

```bash
# Extract chrY from Phase 3 (Ensembl naming - no "chr" prefix)
bcftools view -r Y input.vcf.gz -Oz -o chrY.vcf.gz
bcftools index -t chrY.vcf.gz

# Extract chrY from GRCh38 (UCSC naming)
bcftools view -r chrY input.vcf.gz -Oz -o chrY.vcf.gz

# Remote streaming without full download
bcftools view "http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz" -Oz -o local_chrY.vcf.gz

# Extract specific samples (males only from Phase 3)
bcftools view -S male_samples.txt ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz -Oz -o males_only.vcf.gz
```

Required tools: **bcftools** (for VCF manipulation), **tabix** (for indexing), **htslib** (dependency).

## Complete Download Workflow

For comprehensive validation, download all datasets:

```bash
#!/bin/bash
# Complete download script for yallHap validation

# Create working directory
cd /path/to/yallhap

# 1. Reference data (tree + SNP database)
yallhap download --output-dir data/

# 2. 1000 Genomes Phase 3 (GRCh37, Poznik 2016 ground truth)
python scripts/download_1kg_validation.py

# 3. AADR Ancient DNA (GRCh37)
python scripts/download_ancient_test_data.py

# 4. gnomAD High-Coverage (GRCh38)
python scripts/download_gnomad_highcov.py

# 5. T2T liftover chains (optional)
python scripts/download_liftover_chains.py

echo "Download complete!"
```

**Expected file sizes:**
- YFull tree: ~14 MB
- YBrowse SNPs: ~450 MB (GRCh38) + ~500 MB (GRCh37, built by liftover)
- Phase 3 chrY VCF: ~5 MB
- AADR VCF: ~97 MB
- gnomAD chrY VCF: ~9 GB
- Total: **~10 GB**

## Key Considerations for Validation

### Coordinate Systems

| Dataset | Reference | Naming | SNP Database |
|---------|-----------|--------|--------------|
| 1KG Phase 3 | GRCh37 | "Y" | ybrowse_snps_grch37.csv |
| AADR | GRCh37 | "Y" | ybrowse_snps_grch37.csv |
| gnomAD | GRCh38 | "chrY" | ybrowse_snps_grch38.csv |

### Tree Version Compatibility

The Y-chromosome phylogeny evolves continuously:
- Poznik 2016 used ISOGG January 2016
- yallHap uses YFull 2024 (185K+ SNPs)
- This is one reason exact matches are rare

### No Authentication Required

All datasets are fully open access:
- 1000 Genomes: Fort Lauderdale principles
- AADR: Reich Lab public data
- gnomAD: Broad Institute open access
- YFull/YBrowse: Public access

## Reproducing Published Results

The published concordance results and the commands that produce them are in
VALIDATION_TESTING.md, under "Reproducing the concordance results".
