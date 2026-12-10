# The yallHap guide

## Reference data

```bash
yallhap download --data-dir data/
```

This writes, into `data/`:
- `yfull_tree.json` - the current YFull tree (~15 MB); its release number goes in `yfull_tree.version`
- `ybrowse_snps_grch38.csv` - YBrowse SNP positions for GRCh38 (~450 MB)
- `ybrowse_snps_grch37.csv` - the same SNPs lifted to GRCh37 (~500 MB; see [REFERENCE_DATA.md](../REFERENCE_DATA.md))
- `liftover/hg38ToHg19.over.chain.gz` - the UCSC chain used for that lift
- `isogg_snps_grch37.txt`, `isogg_snps_grch38.txt` - ISOGG SNP lists, for `--isogg`
- `MANIFEST.json` - the source, size and sha256 of each file

Add `--t2t` for T2T-CHM13v2.0 (`ybrowse_snps_t2t.csv` and its chains).

YFull and YBrowse change continuously. To get the same files on every machine, download a
published reference bundle instead, which is checked against its checksums:

```bash
yallhap download --data-dir data/ --bundle 2026.10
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
the [Python API](python-api.md).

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
[TSV](output.md#tsv) for the columns.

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
(see [the validation](validation/README.md)):

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --bayesian \
    --output result.json
```

Below about 4% of chrY sites called, both engines leave the label's lineage noticeably more often (2–8% of men; above 10%, under 1% for the heuristic and 3–4% for Bayesian ancient mode); [docs/validation/aadr_v66p1.md](validation/aadr_v66p1.md) has the figures by share of sites called.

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
[the validation](validation/README.md).

## Pipeline Integration

[pipelines/nextflow/](../pipelines/nextflow/) and [pipelines/snakemake/](../pipelines/snakemake/)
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
