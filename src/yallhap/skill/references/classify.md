# yallhap classify

Classify one sample from an indexed VCF or BAM. Writes JSON (default) or a one-row TSV.

## Synopsis

```bash
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -r grch38 -o result.json
```

## Arguments and options

| Option | Default | Meaning |
|--------|---------|---------|
| `INPUT_FILE` | required | A VCF indexed with `.tbi` or `.csi`, or a BAM indexed with `.bai` |
| `-t`, `--tree` | required | The YFull tree JSON from `yallhap download` |
| `-s`, `--snp-db` | required | The YBrowse SNP CSV for the input's build |
| `-r`, `--reference` | grch38 | `grch37`, `grch38` or `t2t`; must match the input and `-s` |
| `--sample` | first sample | Sample to classify in a multi-sample VCF; ignored for BAM |
| `--min-base-quality` | 20 | Minimum base quality in the BAM pileup |
| `--min-mapping-quality` | 20 | Minimum mapping quality in the BAM pileup |
| `--threads` | 1 | Threads for reading a BAM; those past the first decompress it, up to 4 of them |
| `--ancient` | off | Ancient DNA mode; see [ancient-dna](ancient-dna.md) |
| `--transversions-only` | off | Ignore every transition |
| `--damage-rescale` | none | `none`, `moderate` or `aggressive`: lower the quality of calls that could be damage |
| `--min-depth` | 10; 1 with --ancient, or for calls with a GQ in a well-covered VCF if --min-quality isn't given either; 3 for a well-covered BAM | Minimum read depth at a site |
| `--min-quality` | 20; 0 with --ancient, or for calls with a depth in a well-covered VCF if --min-depth isn't given either | Minimum genotype quality (GQ) |
| `--bayesian` | off | Use the Bayesian engine, with allelic depths (AD) when present |
| `--prior` | uniform | Bayesian prior: `uniform` or `edge-length` (weights by branch length) |
| `--error-rate` | 0.001 | Sequencing error rate in the Bayesian likelihood |
| `--damage-rate` | 0.1 | Damage rate in the Bayesian likelihood, with `--ancient` |
| `--estimate-contamination` | off | Estimate contamination by another man's DNA, with a 95% interval; a lower bound. A VCF needs AD |
| `--min-path-derived` | 3; 1 with --bayesian | Fewest derived calls on the path to a called haplogroup; fewer gives `NA`, `low_evidence` |
| `--min-posterior` | 0.7 | Least posterior a `--bayesian` call may have; a call with less steps up to the nearest haplogroup that has it. 0 turns it off |
| `--branch-p-value` | 0.001 | Heuristic ancient mode drops a haplogroup when a branch of its path has ancestral calls whose chance at `--branch-error-rate` is below this |
| `--branch-error-rate` | 0.05 | The error rate `--branch-p-value` assumes; raise it for data noisier than 0.05 |
| `--isogg` | off | Add an ISOGG name; see [isogg](isogg.md) |
| `--snp-table` | beside --snp-db | The table of the tree's SNPs from `-s`, for a pipeline that keeps it elsewhere or read-only: used if current, else written there; one that can't be written is an error. See [snp-table](snp-table.md) |
| `--data-dir` | ./data | Where `download` put the ISOGG lists and liftover chains; also `YALLHAP_DATA` |
| `--isogg-db` | none | An ISOGG SNP file (pathPhynder format); implies `--isogg` |
| `-o`, `--output` | stdout | Output file |
| `--format` | json | `json` or `tsv` |
| `--tsv-out` | none | Also write a TSV row to this file, so one run gives JSON and TSV |

## Examples

A modern GRCh37 VCF, such as 1000 Genomes Phase 3:

```bash
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 -o result.json
```

One sample of a multi-sample VCF, with a posterior:

```bash
yallhap classify multi_sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv --sample NA12878 --bayesian -o result.json
```

JSON for the record and a TSV row for a table, in one run:

```bash
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -o result.json --tsv-out result.tsv
```

## Caveats

- Run `classify` once per sample. For many files use [batch](batch.md); for every sample
  of one multi-sample VCF, use `classify_batch()` ([python-api](python-api.md)).
- Exit 1 means `NA`; the result is still written.
- Loading the full tree and SNP database takes most of the run time, so looping
  `classify` over a large cohort is slow; use `batch --threads` or Python instead.
- For a large BAM, pass `--threads 4`. Most of a BAM's time is decompressing it, and the
  extra threads do that: a 354 MB BAM's pileup took 4.3 s instead of 8.7 s (GCP
  `c3-highcpu-44`), with the same call. A small BAM gains little, and a VCF nothing.
