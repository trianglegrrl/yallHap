# Troubleshooting

## By exit code

| Exit | Message starts | Fix |
|------|----------------|-----|
| 1 | (`classify`) result written, `haplogroup` is `NA` | See "An NA call" below |
| 1 | (`batch`) rows with `status` `error` | Read each row's `error` (an unindexed VCF, say); the other rows are good |
| 2 | `Error: Invalid value for ...` | A flag's value is wrong, a path doesn't exist (`Path '...' does not exist`), or the output path can't be written or is one of the command's own inputs; the message names the option. In `batch`, one missing path stops the whole run and writes no TSV |
| 10 | `Error: File not found: T2T liftover chains not found ...` | Run `yallhap download --t2t` with the same `--data-dir`, or set `YALLHAP_DATA` |
| 11 | `... has no index (.tbi or .csi)` | `bgzip` the VCF if needed, then `tabix -p vcf FILE` |
| 11 | `... has no index (.bai)` | `samtools index FILE` |
| 11 | `... is truncated: it lacks the end-of-file block ...` | The file was cut short; download or copy it again |
| 11 | `... is not a YFull tree JSON file` | `-t` is not a tree from `yallhap download` |
| 11 | `... has a GRCh37/hg19 chrY (...) but the reference is GRCh38/hg38` | Use the `-r` it names, with the matching `-s` |
| 11 | `No tree SNP has a grch37 position in the SNP database` | `-s` and `-r` disagree; see [builds-and-t2t](builds-and-t2t.md) |
| 11 | `No SNPs with positions loaded from ...` | `-s` is not a YBrowse CSV; use one from `yallhap download` |
| 11 | `No Y chromosome found` | The VCF header declares no chrY contig, or names it otherwise |
| 11 | `... does not match bundle ...` | A file in a bundle directory has changed; rerun `yallhap download --bundle <manifest>`, or remove `BUNDLE.json` |
| 11 | `reference files come from different reference bundles` | `-t` and `-s` come from two bundles; take both from one data directory |
| 11 | `Sample 'X' not found. Available: ...` | Pass a name from the list to `--sample` |
| 99 | Any other | Rerun as `yallhap --debug <command> ...` and report the traceback |

## An NA call

`NA` means no haplogroup could be called. `call_status` says why: `no_call` when no tree site
was derived after the filters, `low_evidence` when some were but too few or too inconsistent.
In order of likelihood:

1. Too few sites passed the filters. `snp_stats` counts are all near 0. The defaults
   need depth 10 and GQ 20, unless at least half of a VCF's calls meet both; a BAM site
   needs 3 reads if at least half of its sites with any read have 10, and 10 otherwise. For low
   coverage, lower `--min-depth` and `--min-quality`; for ancient DNA use `--ancient`, which
   sets depth 1 and GQ 0.
2. Wrong build. The header gives no chrY length, or one yallHap doesn't recognize, and
   `-r` doesn't match the data.
3. A female sample (its VCF usually still declares chrY), or a VCF with only chrY sites
   the tree doesn't use. yallHap doesn't check sex: a woman whose stray chrY reads pass the
   filters can get a haplogroup.
4. Heuristic `--ancient` dropped every candidate: it rejects any haplogroup with a
   branch on its path whose ancestral calls are improbable at `--branch-error-rate` (default 0.05; chance below
   `--branch-p-value`, default 0.001), so a contaminated or noisy sample can end with none left.
   (`--max-tolerance` no longer exists; passing it is an error.)
5. `low_evidence`: fewer than `--min-path-derived` (default 3, or 1 with `--bayesian`) derived calls on the path
   to the best call (`snp_stats.path_derived`, with the candidates in `alternative_calls`). This is usually a very sparse sample; lowering the floor gives a
   call resting on one or two sites, which may be an error or a contaminant read.

## A call that looks wrong

- Shallower than expected: few derived sites below that node, or `--ancient` set aside
  damage-like calls. Check `snp_stats`. For UDG-treated ancient libraries, try `--bayesian --min-depth 1`
  without `--ancient` ([ancient-dna](ancient-dna.md)). A Bayesian call stops above the
  most probable region when under 0.9 of the posterior lies on that region's lineage, or
  when its own posterior is under `--min-posterior` (default 0.7); the
  deeper candidates are in `alternatives` ([reading-output](reading-output.md)).
- On another lineage: check `path_ancestral`; many ancestral calls on the path suggest
  contamination (`--estimate-contamination`) or the wrong build.
- Very sparse sample (about one site in a thousand called): use `--bayesian`. In a
  simulation of 200 men with an error rate of one in a hundred and a deamination rate of 0.05, the heuristic called the wrong lineage
  for 173 of 200 men at a floor of 1, and for 65 of its 84 calls at a floor of 3, while 163 of `--bayesian`'s 178 calls at a floor of 1 and 48 of its 52 at a floor of 3 stayed on the lineage.
  (Wrong lineage: neither the true branch nor above or below it.)
- Bayesian call on the wrong lineage: the engine leaves the lineage more often when the
  true error is above `--error-rate` (at one site in 200 called, an error rate of one in a hundred
  and a deamination rate of 0.05, plain `--bayesian` put 11 of 200 men on the wrong lineage). Raise `--error-rate`, or use
  `--ancient`, which floors it at 0.01. GQ can only make a site count for less.
- Confidence 1.0 on little evidence: expected for `support_score`; see
  [reading-output](reading-output.md).
