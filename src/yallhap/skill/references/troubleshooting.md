# Troubleshooting

## By exit code

| Exit | Message starts | Fix |
|------|----------------|-----|
| 1 | (`classify`) result written, `haplogroup` is `NA` | See "An NA call" below |
| 1 | (`batch`) rows with `status` `error` | Read each row's `error`; the other rows are good |
| 2 | `Error: Invalid value for ...` | A flag's value is wrong or the output path can't be written; the message names the option |
| 10 | `Error: File not found` | Check the path; for T2T, run `yallhap download --t2t` with the same `--data-dir` |
| 11 | `... has no index (.tbi or .csi)` | `bgzip` the VCF if needed, then `tabix -p vcf FILE` |
| 11 | `... has no index (.bai)` | `samtools index FILE` |
| 11 | `... has a GRCh37/hg19 chrY (...) but the reference is GRCh38/hg38` | Use the `-r` it names, with the matching `-s` |
| 11 | `No tree SNP has a grch37 position in the SNP database` | `-s` and `-r` disagree; see [builds-and-t2t](builds-and-t2t.md) |
| 11 | `No SNPs with positions loaded from ...` | `-s` is not a YBrowse CSV; use one from `yallhap download` |
| 11 | `No Y chromosome found` | The file has no chrY contig, or names it otherwise; the sample may be female |
| 11 | `Sample 'X' not found. Available: ...` | Pass a name from the list to `--sample` |
| 99 | Any other | Rerun as `yallhap --debug <command> ...` and report the traceback |

## An NA call

`NA` means no branch had a derived call that passed the filters. In order of likelihood:

1. **Too few sites passed the filters.** `snp_stats` counts are all near 0. The defaults
   need depth 10 and GQ 20. For low coverage, lower `--min-depth`; for ancient DNA use
   `--ancient`, which sets depth 1 and GQ 0.
2. **Wrong build.** The VCF has no chrY length to check, and `-r` doesn't match it.
3. **A female sample, or a VCF with only chrY sites the tree doesn't use.**

## A call that looks wrong

- Shallower than expected: few derived sites below that node, or `--ancient` set aside
  damage-like calls. Check `snp_stats` and try `--ancient --bayesian` for aDNA.
- On another lineage: check `path_ancestral`; many ancestral calls on the path suggest
  contamination (`--estimate-contamination`) or the wrong build.
- Confidence 1.0 on little evidence: expected for `support_score`; see
  [reading-output](reading-output.md).
