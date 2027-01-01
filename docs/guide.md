# The yallHap guide

How to get the reference data, classify VCFs and BAMs, handle ancient DNA, use the
Bayesian engine and run yallHap in a workflow. [cli.md](cli.md) lists every option, and
[output.md](output.md) describes the results.

## Reference data

```bash
yallhap download --data-dir data/
```

This writes these files into `data/`:

- `yfull_tree.json`: the current YFull tree (~15 MB). Its release number goes in `yfull_tree.version`.
- `ybrowse_snps_grch38.csv`: YBrowse SNP positions for GRCh38 (~450 MB).
- `ybrowse_snps_grch37.csv`: the same SNPs lifted to GRCh37 (~500 MB; see [REFERENCE_DATA.md](../REFERENCE_DATA.md)).
- `liftover/hg38ToHg19.over.chain.gz`: the UCSC chain used for that lift.
- `isogg_snps_grch37.txt`, `isogg_snps_grch38.txt`: ISOGG SNP lists, for `--isogg`.
- `MANIFEST.json`: the source, size and sha256 of each file.
- `ybrowse_snps_grch38.tree-<sha>.csv` and one for each other SNP file: the rows for the
  SNPs the tree names (~80 MB), named by the first 12 characters of the tree's sha256.
  `classify` and `batch` load this in about 2 s instead of parsing the whole file
  (about 11 s and 2 GB). If one is missing or out of date, `classify` loads the whole file
  and writes it; deleting it is safe.

Add `--t2t` for T2T-CHM13v2.0 (`ybrowse_snps_t2t.csv` and its chains).

YFull and YBrowse change all the time. A published reference bundle fixes most of the
files. yallHap fetches the tree, ISOGG lists and chains from the bundle's mirror and
checks them against its checksums:

```bash
yallhap download --data-dir data/ --bundle 2026.10
```

The bundle lists the YBrowse SNP files by checksum only, so `download` fetches them from
YBrowse and rebuilds the lifted ones. YBrowse updates daily. When a file no longer matches
the bundle, `download` prints a note, and results made with it name no bundle. Check
`reference_data.bundle` in a result: `null` means the files weren't all the bundle's.

### In a pipeline

A pipeline that stages its inputs read-only can make the table once and pass it with the
tree and SNP database it was made from:

```bash
yallhap snp-table -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv \
    -o grch38.snp-table.csv
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv \
    --snp-table grch38.snp-table.csv -r grch38 -o result.json
```

`--snp-table` works the same way with `batch`. A table is used only with the tree, SNP
database and yallHap version that made it, and reading it needs no write access. If it is
missing or out of date, `classify` writes it there, and stops with an error if it can't.
`-s` is still needed: results record the SNP database's sha256, never the table's.

## Classifying samples

### One sample

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --reference grch38 \
    --output result.json
```

### A VCF with several samples

`classify` reads one sample, by default the first. Name another with `--sample`:

```bash
yallhap classify multi_sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --sample NA12878 \
    --output result.json
```

To classify every sample in one pass, use `classify_batch()` from the
[Python API](python-api.md). It loads the reference data once, where a `classify` per
sample loads it every time.

### gVCF input

A gVCF whose records carry a `<NON_REF>` or `<*>` alternate, as GATK HaplotypeCaller
`-ERC` writes it, gets no call (`NA`, no sites tested): yallHap drops every record whose
alternate is not a single base, as 2.0.0 did. For a GATK gVCF, genotype it first with GATK
GenotypeGVCFs and `--include-non-variant-sites` (`-all-sites`), then classify the result.
Without that option, sites where the sample matches the reference are left out, and yallHap
counts them as missing. Those dropped sites can be derived evidence as well as ancestral:
GRCh38's chrY is mostly from an R1b man, so for an R1b man the derived part is the bigger loss. This is from the code and a simulated gVCF; GATK's own output has not been
run through yallHap. A later release should fix it.

### BAM input

Give `classify` an indexed BAM in place of a VCF. yallHap counts the reads at the tree's
SNP positions itself, so no variant calling is needed. That helps with low-coverage and
ancient samples, where a variant caller would drop most sites:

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
yallHap treats a file as a BAM by its `.bam` extension; it doesn't read CRAM. The sample
name comes from the `SM` tag of the BAM's first read group, or else the file name, and
`--sample` is ignored. `--min-depth` applies to the reads counted at each site. Left to
its default, a site needs 3 reads in a well-covered BAM and 10 in any other: a BAM is well
covered when at least half of the tree's sites with any read have 10 or more. Lower
`--min-depth` for low-coverage BAMs (`--ancient` sets it to 1), and give `--min-depth 10`
for the rule of 2.3. A pileup has no genotype quality, so
`--min-quality` and `--damage-rescale` do nothing on a BAM. `batch` reads BAMs too, one
row each, which saves loading the reference data for every file.

Most of the time a large BAM takes goes to decompressing it. `--threads` gives that to
other threads while the first counts the reads, and the call is the same:

```bash
yallhap classify sample.bam --threads 4 \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --output result.json
```

On a GCP `c3-highcpu-44`, a 354 MB BAM took 8.7 s with one thread, 6.3 s with two, 4.3 s
with four and 4.0 s with five, which is the most yallHap uses for one BAM. A 22 MB BAM
went from 1.9 s to 1.6 s. In `batch`, each BAM is one worker's, and threads beyond one a
file are shared out the same way, so `--threads 40` on 10 BAMs gives each BAM four. When
a large BAM is read with one thread, yallHap prints a tip saying so. `--threads` does
nothing for a VCF.

### Many files, or many samples

`batch` classifies the first sample of each VCF, and each BAM, and writes one TSV:

```bash
yallhap batch sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --output results.tsv
```

Rows follow the input order. A file that fails, such as a VCF with no index, gets a row
with `status` `error` and the reason. The other files still run, and the command exits 1.
A path that doesn't exist stops the whole batch with exit 2 before any file runs, and no
TSV is written. [TSV](output.md#tsv) lists the columns.

For a VCF that holds many men, `--all-samples` classifies every one from a single pass
over the file, a row each:

```bash
yallhap batch multi_sample.vcf.gz --all-samples \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --output results.tsv
```

### Parallel batches

`--threads` runs several worker processes (and decompresses BAMs with any to spare; see
[BAM input](#bam-input)):

```bash
yallhap batch samples/*.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --threads 16 \
    --output results.tsv
```

On Linux the workers are started from yallHap's own process after it has loaded the tree
and SNP database, and they share that copy. On a GCP `c3-highcpu-44` with the full GRCh38
YBrowse file, one process peaked at 2.1 GB, and each worker added about 1 GB: 4 workers
used 6.4 GB in all. On macOS and Windows each worker loads its own copy, as a single
`classify` does. Either way, choose `--threads` to fit the machine's memory.

### TSV output

`--format tsv` writes a one-row table instead of JSON:

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --format tsv \
    --output result.tsv
```

### Reference builds

yallHap supports three builds. Use the SNP database that matches the build the VCF or BAM
was aligned to:

| Build | SNP database | `-r` |
|---------------|--------------|-----------|
| GRCh37/hg19 | `ybrowse_snps_grch37.csv` | `grch37` |
| GRCh38/hg38 | `ybrowse_snps_grch38.csv` | `grch38` |
| T2T-CHM13v2.0 | `ybrowse_snps_t2t.csv` (`yallhap download --t2t`) | `t2t` |

```bash
# GRCh37 (hg19): 1000 Genomes Phase 3, many ancient DNA datasets
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_grch37.csv -r grch37 ...

# GRCh38 (hg38): gnomAD, most modern studies
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_grch38.csv -r grch38 ...

# T2T-CHM13v2.0: the complete Y chromosome (62 Mb)
yallhap classify sample.vcf.gz \
    -s data/ybrowse_snps_t2t.csv -r t2t ...
```

`yallhap download --t2t` builds the T2T positions once, by lifting the GRCh38 file with the
T2T consortium's chain. It keeps only plus-strand hits, and 99.92% of them match the
CHM13v2 sequence; [REFERENCE_DATA.md](../REFERENCE_DATA.md) gives the counts and the check.
`ybrowse_snps_grch38.csv` with `-r t2t` also works, given the chain in `data/liftover/`,
but it lifts at every run.

yallHap reads the chrY length from the VCF header or the BAM's `@SQ` lines. When it
equals another supported build's length, yallHap stops with exit 11 and names that build.
Any other length, or none, passes unchecked; a wrong build then usually gives `NA`. Classify with both `grch37` and `grch38` then: the right build gives
derived calls along a path, and the wrong one gives `NA`.

## Ancient DNA

Post-mortem damage (deamination) reads as C>T and G>A, which can fake a derived allele.
yallHap has two kinds of evidence on how to handle it, and both feed the advice below.

**Which to use.** Unless the libraries are known to be UDG-treated, use `--ancient
--bayesian`. `--ancient` also sets `--min-depth 1` and `--min-quality 0`. AADR mixes
treated, partly treated and untreated libraries, so treat its calls as possibly damaged.
For UDG-treated libraries, or calls known to be free of damage, use `--bayesian
--min-depth 1`, which calls deeper. To keep calls on the right lineage at the cost of
depth, use the heuristic with `--ancient`.

```bash
yallhap classify I2457.chrY.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch37.csv \
    --reference grch37 \
    --ancient \
    --bayesian \
    --output result.json
```

**Simulation on the real tree.** The simulation draws men of known haplogroup, calls 10% of
each man's sites with 0.5% errors, and adds damage
([simulation.md](validation/simulation.md), 80 men per condition):

| Damage | Flags | Exact | Other lineage |
|------|------|---:|---:|
| 15% (untreated) | `--bayesian` | 21 | 4 |
| | `--ancient --bayesian` | 15 | 0 |
| | `--ancient` (heuristic) | 8 | 0 |
| 2% (UDG-treated) | `--bayesian` | 32 | 0 |
| | `--ancient --bayesian` | 22 | 1 |
| | `--ancient` (heuristic) | 12 | 0 |

In this 80-man run, on untreated libraries `--ancient` cut wrong-lineage calls from 4 men
to 0. On treated libraries it put 1 man on another lineage against none, and cost depth.
With only 2% of sites called (5% damage), as for many AADR men, it cut them from 4 men to
1 with `--bayesian`, and exact calls fell from 6 to 4. Heuristic `--ancient` put no man on
another lineage in any condition; the plain heuristic put 3 there at 15% damage. At 15%
damage `--ancient --bayesian` put none there either, and was exact for 15 men against the
heuristic's 8.

**AADR v66.p1.** These are real 1240K genotype calls, scored for agreement with labels
from another tool. The first column is scored against the deepest node on the label's
path where the man has a called site; the second against the label itself
([aadr_v66p1.md](validation/aadr_v66p1.md)):

| Flags (all with `--min-depth 1`) | Reached the deepest node the data can show | Left the label's lineage |
|------|---:|---:|
| `--bayesian` | 69.7% | 2.3% |
| `--ancient --bayesian` | 63.8% | 1.7% |
| none (heuristic) | 44.7% | 1.3% |
| `--ancient` | 44.3% | 1.1% |

Here `--ancient` made both engines reach that node less often and leave the label's lineage less often, but this benchmark can't settle whether it
helps. Every configuration is scored against the same deepest node, which can depend on
sites that `--ancient` sets aside on purpose. The labels also came from a tool that doesn't
filter damage, so a damage-driven call can agree with them.

yallHap has four ways of handling damage, which can be combined.

### Bayesian ancient mode

With `--ancient --bayesian`, damage is part of the likelihood: a call that deamination
could have produced counts for less, at a rate set by `--damage-rate`:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --bayesian \
    --output result.json
```

The heuristic leaves the label's lineage more often when fewer than about 4% of chrY sites
are called (2.9–5.6% of those men on AADR, against 0.6–1.9% above); the Bayesian engine
leaves it at every share (1.0–4.1%). [aadr_v66p1.md](validation/aadr_v66p1.md) gives the
figures by share of sites called.

### Heuristic ancient mode

With `--ancient` alone, the heuristic sets aside a call that deamination could have
produced from the site's other allele, unless the data show it is real. A derived T or A
at a C>T or G>A site with read counts (BAM input, or a VCF whose `AD` lists both the
ancestral and derived alleles) is decided by its reads alone: it counts when at least two
reads show the derived allele and none the ancestral, and is set aside otherwise. So a
single-read call is always set aside, and at one read per site a BAM and a VCF without
`AD` of the same sample can be called differently. A call without read counts counts when
the sample's damage is clearly low. The damage-like rate is taken on the branches with no
counted derived call and at least one ancestral call that is not a miss. A hit is a
derived call there set aside for want of read counts; a miss is an ancestral call there,
without read counts, at a C>T or G>A site. Every such call counts when a one-sided
binomial test puts the rate below 0.03 at P < 0.01. An ancestral call
that damage could have produced (a T at a T>C site, or an A at an A>G site) is always set
aside. The heuristic also tolerates the ancestral calls that errors make: it tests each branch of a candidate's path on its own, and drops the candidate, and
every haplogroup below it, when a branch has more ancestral calls than errors make
likely: the chance of that many or more, at `--branch-error-rate` (default 0.05,
chosen from a simulation sweep on the full tree), is below `--branch-p-value` (default
0.001). A branch of 400 sites with 20 ancestral calls passes; one with 40 does not. The
test counts the branch's derived and ancestral calls, not the sites set aside as possible
damage. It replaces `--max-tolerance` (a flat count of 3 per branch), which dropped every
candidate below a long branch for half or more of men at full coverage once errors reached
0.01; passing `--max-tolerance` is now an error. `--branch-p-value 1` rejects a branch
with any ancestral call, and `0` never rejects. Data with an error rate above 0.05 needs a
higher `--branch-error-rate`, or `--bayesian`, which weighs contradictions in its
likelihood and is not affected.

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --output result.json
```

`--ancient` also relaxes the filters to `--min-depth 1` and `--min-quality 0`, since most
ancient samples have one to three reads per site. Values given explicitly are kept.

### Transversions only

The strictest: `--transversions-only` ignores every transition, in either engine.
Transitions are about 60% of the markers, so this costs resolution:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --transversions-only \
    --output result.json
```

### Damage rescaling

`--damage-rescale` lowers the genotype quality of calls that could be damage (a derived T
at a C>T site, or an ancestral T at a T>C site, and their G>A and A>G mirrors), so that
weak ones fall below `--min-quality` while the rest stay:

```bash
yallhap classify ancient.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --ancient \
    --min-quality 20 \
    --damage-rescale moderate \
    --output result.json
```

| Value | Effect |
|-------|--------|
| `none` (default) | No rescaling |
| `moderate` | Quality cut by 50% for C>T and G>A calls, 25% for other transitions |
| `aggressive` | Cut by 75% for C>T and G>A calls, 50% for other transitions |

It has an effect only when `--min-quality` is above 0. `--ancient` lowers that default to
0, so set it, as above. Without `--ancient`, rescaling keeps the minimums at 10 reads and GQ
20 for every call. It needs genotype qualities (GQ), so it does nothing on a BAM or on
a VCF without GQ.

## The Bayesian engine

`--bayesian` computes a posterior probability for every haplogroup from per-site
likelihoods, using allelic depths (AD) when the VCF has them, and calls the most probable
one, or, when under 0.9 of the posterior lies on that one's lineage, the nearest ancestor
with a region of its own (an observed node, or the root) that has 0.9 there. If the
posterior of that haplogroup is under 0.7, the call steps up to the nearest ancestor that
has 0.7. It also steps up from a branch where as many of its own markers are ancestral as
derived, or more:

```bash
yallhap classify sample.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch38.csv \
    --bayesian \
    --output result.json
```

`--error-rate` (default 0.001) and, with `--ancient`, `--damage-rate` (default 0.1) set
the likelihood. `--prior` is `uniform` or `edge-length`, which weights each haplogroup by
the length of its branch. On AADR v66.p1 the two matched the labels equally often: 46
men matched exactly under each prior only (McNemar p = 1).

`--min-posterior` (default 0.7) sets that floor, and 0 turns it off. A higher floor gives
fewer wrong lineages and broader calls. It was chosen on half of the labelled AADR v66.p1
men and tested once on the other half, 5,517 men. There it cut the calls that left the
label's lineage from 157 to 116 and took the exact matches from 1,853 to 1,800. Nearly all
of that was in the 4,732 dated men, who were run with `--ancient`: 155 to 114, and 1,303 to
1,255. The 785 others showed no benefit, with 2 wrong calls before and after. The other AADR figures on this page are from before the floor.

The posterior is not calibrated. The reported `posterior` is the called node's clade
posterior, the probability that the sample is that haplogroup or one below it; the
alternatives and the credible set are regions, a haplogroup plus the branches below it that
no tested site separates from it. Without AD each site's log-likelihood ratio is halved, so the default `--error-rate` acts
like about 0.03 (with AD, as in every BAM, it is scaled by about 0.7 at full read
support), with or without GQ. GQ can only lower a site's evidence: the site's error is
`--error-rate` or 10^(-GQ/10), whichever is larger. `--ancient` floors the error at 0.01 and also models deamination
damage, and allelic depth enters only as a weight on a site's evidence. [output.md](output.md#confidence-and-quality-scores)
has the simulation figures.

**When to use it.** For modern samples the heuristic is faster and stays on yhaplo's
lineage as often (1000 Genomes Phase 3 and gnomAD). On AADR v66.p1's ancient
genotype calls it reached the deepest node the data can show for 69.7% of men, against
44.7% for the heuristic. It left the label's lineage for 2.3% of men, against 1.3%. Since 2.0 the heuristic has
left it more often (0.8% to 1.3%) and given no call more often (0.2% to 0.7%), while its
exact matches rose (22.3% to 28.5%); heuristic `--ancient` went from 0.6% to 1.1% and
0.4% to 1.7%. The walk down the tree causes most of the new wrong-lineage calls and the
evidence floor the new no-calls; the CHANGELOG has the figures. For
ancient samples, add `--ancient` unless the libraries are UDG-treated. See
[Ancient DNA](#ancient-dna) and [the validation](validation/README.md).

## Workflows

[pipelines/nextflow/](../pipelines/nextflow/) and [pipelines/snakemake/](../pipelines/snakemake/)
hold a workflow each. Both take a sample sheet (`sample_id,vcf_path`), classify each
sample and merge the results into one TSV. Their READMEs list the parameters.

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

Stage the VCF's index with it, and decide what a no-call means for the run. `classify`
writes the result and then exits 1 for `NA`. A workflow engine treats that as a failed
job unless it accepts the exit code, as above.
