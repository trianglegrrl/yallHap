---
name: yallhap
description: Use when the user wants the Y-chromosome (Y-DNA) haplogroup of a male sample or of many samples, from a VCF or BAM, even without naming yallHap; when they work with YFull, YBrowse or ISOGG Y haplogroup names; when they classify ancient DNA (aDNA, AADR, 1240K) Y chromosomes; when they ask which reference build, SNP database or flags to use with yallhap; or when they ask what a yallHap confidence, posterior, QC score, NA call or exit code means. Not for mitochondrial (mtDNA) haplogroups, which eveHap handles.
---

# yallHap

This skill documents yallHap 2.3.0.

yallHap places a man's Y chromosome on the YFull tree (about 70,000 haplogroups). It reads
an indexed VCF, or an indexed BAM whose reads it counts itself, and calls with one of two
engines: a fast heuristic, or a Bayesian engine that gives posteriors. If
`yallhap --version` differs from the line above, `yallhap <command> --help` is
authoritative; reinstall the matching skill with `yallhap install-skill --force`.

## Which command for which question

| Question | Command | Read |
|----------|---------|------|
| Which haplogroup is this sample (VCF or BAM)? | `yallhap classify` | [classify](references/classify.md) |
| Which haplogroup is each of many single-sample VCFs? | `yallhap batch` | [batch](references/batch.md) |
| Every sample of one multi-sample VCF | Python `classify_batch()` | [python-api](references/python-api.md) |
| The sample is a BAM, not a VCF | `yallhap classify` | [bam](references/bam.md) |
| The sample is ancient DNA | `yallhap classify --ancient` | [ancient-dna](references/ancient-dna.md) |
| Which `-s` and `-r` for my build? T2T? | | [builds-and-t2t](references/builds-and-t2t.md) |
| Get the tree and SNP databases, or a pinned bundle | `yallhap download` | [download](references/download.md) |
| What do `confidence`, `posterior`, `qc1`-`qc3`, `snp_stats` mean? | | [reading-output](references/reading-output.md) |
| An ISOGG name such as R1b1a1b1a1a2c1 | `--isogg` | [isogg](references/isogg.md) |
| Run it in Nextflow or Snakemake | | [pipelines](references/pipelines.md) |
| It failed, returned `NA`, or exited non-zero | | [troubleshooting](references/troubleshooting.md) |
| Make the table of the tree's SNPs for a pipeline (`--snp-table`) | `yallhap snp-table` | [snp-table](references/snp-table.md) |
| Install this skill for Claude Code | `yallhap install-skill` | [install-skill](references/install-skill.md) |

Read only the files the task needs.

## Before the first call

1. **Reference data.** `classify` and `batch` need the YFull tree and a YBrowse SNP
   database. If `data/yfull_tree.json` is missing, run `yallhap download --data-dir data/`
   (about 1 GB). To match another machine's files, add `--bundle 2026.10`. The bundle
   fixes the tree, ISOGG lists and chains, but YBrowse SNP files come from upstream and
   change daily; check `reference_data.bundle` in a result (`null` means the files
   weren't all the bundle's).
2. **Build.** Find the input's reference build and pass the matching pair. A mismatch
   fails with exit 11 only when the header's chrY length is another supported build's;
   otherwise it usually calls `NA`:

   | Input aligned to | `-s` | `-r` |
   |------------------|------|------|
   | GRCh38 / hg38 | `data/ybrowse_snps_grch38.csv` | `grch38` (default) |
   | GRCh37 / hg19 | `data/ybrowse_snps_grch37.csv` | `grch37` |
   | T2T-CHM13v2 | `data/ybrowse_snps_t2t.csv`, or the GRCh38 file, lifted at each run with the chain `download --t2t` puts in `data/liftover/` | `t2t` |

   The chrY length in the header tells them apart: 57,227,415 bp is GRCh38,
   59,373,566 bp GRCh37 and 62,460,029 bp T2T. 1000 Genomes Phase 3 and the AADR are
   GRCh37. With no length in the header, classify with `grch37` and with `grch38`: the
   right build gives derived calls along a path, the wrong one `NA`.
   [builds-and-t2t](references/builds-and-t2t.md) shows how to read the header.
3. **Index.** A VCF needs a `.tbi` or `.csi` index, a BAM a `.bai`.

## Choosing the engine and flags

| Sample | Flags | Why |
|--------|-------|-----|
| Modern, VCF or BAM | none | The heuristic is faster, and agreed with yhaplo's labels as often as the Bayesian engine did on 1000 Genomes and gnomAD. |
| Modern, want a probability | `--bayesian` | Adds `posterior` and `credible_set_95`. The posterior is uncalibrated: it is the called node's clade posterior, and the call backs off to an ancestor when under 0.9 of the posterior is on its lineage or its own posterior is under `--min-posterior` (0.7); halves each site's evidence without AD (about 0.7 with AD), and GQ can only lower a site's evidence (its error is the larger of `--error-rate` and 10^(-GQ/10)). See [reading-output](references/reading-output.md). |
| Ancient, libraries untreated or unknown (AADR included) | `--ancient --bayesian` | In one 80-man simulation with 15% damage, put no man on another lineage, against 4 for `--bayesian` alone; with 2% of sites called, 1 against 4. |
| Ancient, UDG-treated libraries | `--bayesian --min-depth 1` | Calls deeper; with 2% damage `--ancient` put 1 of 80 men on another lineage, against none without it. |
| Ancient, most conservative | `--ancient` | With `--ancient` the heuristic put no simulated man on another lineage, but reached the exact node for at most 12 of 80. |
| Ancient, damage a worry | add `--transversions-only` | Ignores every transition; costs resolution. |

`--ancient` lowers `--min-depth` to 1 and `--min-quality` to 0. A value given explicitly
is kept.

## A typical call

```bash
yallhap classify sample.vcf.gz \
    -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -r grch38 \
    -o result.json
```

Then read `haplogroup`, `confidence_type`, `confidence` and `snp_stats` from
`result.json`.

## Reading the result in one minute

- `haplogroup` is a YFull node name such as `R-L21`, or `NA`; `call_status` says why
  (`no_call`: nothing derived; `low_evidence`: too little or too inconsistent).
- `confidence_type` says what `confidence` is. A `support_score` (heuristic) measures how
  consistent the calls are, not the chance the call is right: a handful of sites can
  score 1.0. A `posterior` (Bayesian) is uncalibrated and can be over-confident on sparse
  data.
- Judge the evidence from `snp_stats`: `path_derived` and `path_ancestral` count the sites
  from the root down to the call; `derived` counts the called branch's own sites.
- `classify` exits 1 for `NA` after writing the result. In a pipeline, accept exit 1 or
  the job fails.

Details: [reading-output](references/reading-output.md).

## Exit codes

| Code | Meaning |
|------|---------|
| 0 | Success. The call may still be weak: check `snp_stats` |
| 1 | `classify`: no call (`NA`). `batch`: at least one file failed |
| 2 | Usage error, including a path that doesn't exist or an output path that can't be written or would overwrite an input |
| 10 | A file yallHap needs while running is missing, such as the T2T chains |
| 11 | Invalid input: a truncated, unindexed or malformed VCF or BAM, a sample the VCF doesn't have, the wrong build, or an unusable SNP database, tree, bundle or liftover chain. A malformed record in a plain-text VCF is reported only at the tree's sites, or where its position isn't a number |
| 99 | Internal error: any other error; rerun as `yallhap --debug <command> ...` |
| 130 | Interrupted |

## Related tools

yallHap is one of three tools built for pipelines and agents. For mtDNA haplogroups use
eveHap; for population genetics (f-statistics, qpAdm, PCA) use popmix.
