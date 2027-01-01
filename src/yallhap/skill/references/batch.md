# yallhap batch

Classify many VCF and BAM files into one TSV, one row per file in input order: each
VCF's first sample, or with `--all-samples` every sample of each VCF, one row each. The
reference data is loaded once, so this is much quicker than one `classify` per file.

## Synopsis

```bash
yallhap batch sample1.vcf.gz sample2.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -o results.tsv
```

## Arguments and options

| Option | Default | Meaning |
|--------|---------|---------|
| `INPUT_FILES` | required | One or more indexed VCFs or BAMs; a VCF's first sample is classified unless `--all-samples` is given |
| `-t`, `--tree` | required | The YFull tree JSON |
| `-s`, `--snp-db` | required | The YBrowse SNP CSV for the inputs' build |
| `-r`, `--reference` | grch38 | `grch37`, `grch38` or `t2t` |
| `--ancient` | off | Ancient DNA mode; see [ancient-dna](ancient-dna.md) |
| `--transversions-only` | off | Ignore every transition |
| `--damage-rescale` | none | `none`, `moderate` or `aggressive` |
| `--bayesian` | off | Use the Bayesian engine |
| `--prior` | uniform | `uniform` or `edge-length` |
| `--error-rate` | 0.001 | Sequencing error rate in the Bayesian likelihood |
| `--damage-rate` | 0.1 | Damage rate in the Bayesian likelihood, with `--ancient` |
| `--min-depth` | 10; 1 with --ancient, or for calls with a GQ in a well-covered VCF if --min-quality isn't given either; 3 for a well-covered BAM | Minimum read depth |
| `--min-quality` | 20; 0 with --ancient, or for calls with a depth in a well-covered VCF if --min-depth isn't given either | Minimum genotype quality (GQ) |
| `--min-base-quality` | 20 | Minimum base quality in a BAM's pileup |
| `--min-mapping-quality` | 20 | Minimum mapping quality in a BAM's pileup |
| `--all-samples` | off | Classify every sample of each VCF, one row each, rather than its first |
| `-o`, `--output` | required | Output TSV |
| `--threads` | 1 | Worker processes; threads beyond one a file decompress the BAMs, up to 4 more each |
| `--min-path-derived` | 3; 1 with --bayesian | Fewest derived calls on the path to a called haplogroup; fewer gives `NA`, `low_evidence` |
| `--min-posterior` | 0.7 | Least posterior a `--bayesian` call may have; a call with less steps up to the nearest haplogroup that has it. 0 turns it off |
| `--branch-p-value` | 0.001 | Heuristic ancient mode drops a haplogroup when a branch of its path has ancestral calls whose chance at `--branch-error-rate` is below this |
| `--branch-error-rate` | 0.05 | The error rate `--branch-p-value` assumes; raise it for data noisier than 0.05 |
| `--snp-table` | beside --snp-db | The table of the tree's SNPs from `-s`, for a pipeline that keeps it elsewhere or read-only: used if current, else written there; one that can't be written is an error. See [snp-table](snp-table.md) |
| `--data-dir` | ./data | Where `download` put the liftover chains; also `YALLHAP_DATA` |

## Examples

```bash
yallhap batch samples/*.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv --threads 4 -o results.tsv
```

Every man of a cohort VCF, its samples shared among four worker processes:

```bash
yallhap batch multi_sample.vcf.gz --all-samples -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv --threads 4 -o results.tsv
```

## Reading the result

Columns: `input`, `status`, the call columns of `classify --format tsv` (`sample` to
`path_missing`), then `error`. With `--bayesian` there are no `posterior` or
`credible_set_95` columns: `confidence` holds the posterior and `confidence_type` is
`posterior`. Use `classify` for the credible set.

`status` is the call's `call_status` (`ok`, `low_evidence` or `no_call`), or `error`
with the reason in `error`.
A file that fails, such as an unindexed VCF, gets one row and doesn't stop the others, but the command
then exits 1; a `low_evidence` or `no_call` row doesn't. A path that doesn't exist is different: it stops
the whole batch with exit 2 before any file runs, and no TSV is written.

## Caveats

- On Linux the workers share the tree and SNP database the main process loaded, at about
  1 GB each on top of its 2.1 GB (full GRCh38 YBrowse file, measured on GCP). On macOS
  and Windows each worker loads its own copy. Set `--threads` to fit the machine's memory.
- For BAMs, give more `--threads` than files where the machine has them: each BAM is one
  worker's, and the spare threads decompress it, which about halves the time a large BAM
  takes (see [classify](classify.md)). The calls are the same.
- `batch` has no `--isogg`, `--sample` or `--estimate-contamination`; use `classify` for
  those.
