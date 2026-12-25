# Reading the output

## JSON fields

| Field | Meaning |
|-------|---------|
| `yallhap_version`, `sample`, `reference` | The yallHap version, the sample's name and the `-r` build |
| `haplogroup` | The call, a YFull node name such as `R-L21`, or `NA`; see [troubleshooting](troubleshooting.md) |
| `call_status` | `ok` for a call. For `NA`: `low_evidence` when there were derived calls but too few (fewer than `--min-path-derived` on the chosen call's path; its counts stay in `snp_stats` and the candidates in `alternative_calls`) or too inconsistent to place the sample, `no_call` when no tree site was derived |
| `stopped_above` | The deepest single-site branch below the call whose one SNP is derived, reached with no ancestral call on the branches between: the heuristic does not call a one-SNP branch (the single-site floor), so it stopped above it. `null` when there is none, and always `null` for Bayesian calls and no-calls. JSON only |
| `confidence`, `confidence_type` | See below |
| `snp_stats` | `derived`, `ancestral`, `missing`: the called branch's own sites; `informative_tested` is their total. `path_tested`, `path_derived`, `path_ancestral`, `path_missing`: the sites of every branch from the root to the call. `filtered_damage`: path calls heuristic ancient mode set aside |
| `quality_scores` | `qc1_backbone`, `qc2_terminal`, `qc3_path`; always present, with `null` values for Bayesian calls and no-calls |
| `path` | Nodes from the root to the call |
| `defining_snps` | The called node's SNPs |
| `alternative_calls` | Up to five other candidates, with `derived_ratio` (heuristic) or `posterior` (Bayesian) |
| `branch_p_value`, `branch_error_rate` | The `--branch-p-value` and `--branch-error-rate` in force (heuristic ancient mode only) |
| `min_path_derived` | The `--min-path-derived` in force |
| `min_posterior` | The `--min-posterior` in force (it affects the Bayesian engine only) |
| `tree_version`, `reference_data` | The YFull release and tree hash; the tree and SNP database file names with their sha256s, the T2T chains, and `bundle` (`null` unless every file came from one reference bundle). No ISOGG checksum |

`--bayesian` adds `posterior` and `credible_set_95` (the smallest set of haplogroups
holding 95% of the posterior). `--isogg` adds `isogg_haplogroup` and `isogg_status`.
`--estimate-contamination` adds `contamination_rate`, `contamination_ci_low`,
`contamination_ci_high`, `contamination_sites` and `contamination_reads`.

## What confidence means

`confidence_type` says which kind `confidence` is:

- `support_score` (heuristic): the geometric mean of QC1-QC3. It measures how consistent
  the path's calls are, not the probability that the call is right. A sample with a
  handful of called sites can score 1.0.
- `posterior` (Bayesian): the posterior probability that the sample is the called
  haplogroup or one below it (its clade posterior). It is not calibrated against known
  truth and can be over-confident for sparse, noisy samples.

The call is the most probable region (a haplogroup X plus the branches below X that no
tested site separates from it), or, when under 0.9 of the posterior lies on that region's
lineage (its subtree and its ancestors), the nearest ancestor with a region of its own (an
observed node, or the root) that has 0.9 there; calling an unobserved intermediate instead
only moved calls from an ancestor of the true node to another lineage in simulation. One or
two damaged or erroneous derived calls can make a large sibling clade the most probable
region; the call then stops at the clade's parent. A call whose posterior is still under
`--min-posterior` (default 0.7) steps up to the nearest ancestor that has it, and so does a call on a branch where as many
of its own markers are ancestral as derived, or more. `alternatives` and `credible_set_95`
list regions, not clades. A site's error is `--error-rate` (at least 0.01 with
`--ancient`) or 10^(-GQ/10), whichever is larger; a call at GQ 3 or below (an error of 0.5 or worse) counts as no evidence. GQ
never makes a site count for more than a call without GQ. Without AD (most AADR and 1000
Genomes files) each site's log-likelihood ratio is halved, so the default `--error-rate`
0.001 acts like an error rate near 0.03; with AD (every BAM) it is scaled by about 0.7 at
full read support (near 0.008). No site's weight falls below 0.1. At one site in 200
called, a deamination rate of 0.05 and an error rate of one in 500, plain `--bayesian` put 6 of 200 men on the wrong lineage with or without GQ 99 (11 at an error rate of one in a hundred); with `--ancient`, 1 and 6 (at one in 500 and one in a hundred).
`--ancient` floors the error at 0.01 and also models deamination damage (rate 0.1). AD
enters only as a weight on a site's evidence.

Judge a call by its evidence too. A call resting on a few derived sites (`path_derived`
small) is weak whatever its confidence. Many `path_ancestral` calls contradict it and may
mean contamination or the wrong build.

| Score | Name | Share of... |
|-------|------|-------------|
| QC1 | Backbone | branches on the path with any call that have a derived call |
| QC2 | Terminal | the called branch's called sites that are derived |
| QC3 | Path | the call's ancestors in the same major haplogroup whose calls are mostly derived |

## The single-site floor

About one tree branch in seven has one SNP, and the heuristic does not call them: one derived
call could be an error. (The exception: in a sample where no candidate has two derived
calls on a consistent path, backbone 0.7 or more, its fallback can name one, and
`--min-path-derived` decides whether that stands.) A sample derived at one is called at the branch above, and
`stopped_above` names the one-SNP branch it stopped short of: a descendant of the call
with no ancestral call on any branch between (those branches may be untested, so treat it
as the deepest candidate, not a proven placement). The call is on the right lineage, just
not as deep. If the user needs terminal branches, run `--bayesian`, which has
no such rule. With `--ancient`, though, its posterior floor
(`--min-posterior`) often puts a man above a last branch whose only SNP is C>T or G>A, most
of all when the VCF has no allelic depths. `--min-posterior 0` turns that off.

## A call above or below another tool's

yallHap often calls deeper or shallower than another tool on the same lineage. That is
agreement on the lineage, not a contradiction; compare the two with `path`. On 1000 Genomes,
yallHap stayed on yhaplo's lineage for 99.9% of men and usually called deeper.

## TSV

`classify --format tsv` writes these columns: `sample`, `haplogroup`, `call_status`, `confidence`,
`confidence_type`, `qc1`, `qc2`, `qc3`, `derived`, `ancestral`, `missing`,
`path_derived`, `path_ancestral`, `path_missing`. Bayesian calls have `NA` in `qc1`-`qc3`
and add `posterior` and `credible_set_95` (names separated by `;`). `--isogg` and
`--estimate-contamination` add their fields as further columns.

`batch` puts `input` and `status` before the call columns and `error` after. It has no
`posterior` or `credible_set_95` columns: with `--bayesian`, the posterior is in
`confidence` and `confidence_type` is `posterior`. For the credible set, use `classify`.
