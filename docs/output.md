# yallHap output

`classify` writes JSON by default, or TSV with `--format tsv`; `batch` writes TSV.

## JSON (default)

```json
{
  "yallhap_version": "2.3.0",
  "sample": "SAMPLE1",
  "haplogroup": "R-L21",
  "call_status": "ok",
  "stopped_above": null,
  "confidence": 0.97,
  "confidence_type": "support_score",
  "reference": "grch38",
  "tree_version": "YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)",
  "reference_data": {
    "bundle": "2026.10",
    "yfull_release": "14.06.0",
    "tree_sha256": "98c6d8e0...",
    "snp_db": "ybrowse_snps_grch38.csv",
    "snp_db_sha256": "5f1c02ab...",
    "snp_db_lifted_from": null,
    "t2t_chains": {}
  },
  "snp_stats": {
    "informative_tested": 3,
    "derived": 3,
    "ancestral": 0,
    "missing": 0,
    "path_tested": 1247,
    "path_derived": 1145,
    "path_ancestral": 13,
    "path_missing": 89,
    "filtered_damage": 0
  },
  "quality_scores": {
    "qc1_backbone": 0.98,
    "qc2_terminal": 1.0,
    "qc3_path": 0.95
  },
  "path": ["ROOT (Y-Chromosome \"Adam\")", "A0-T", "A1", "...", "R-L21"],
  "defining_snps": ["L21", "M529", "S145, L459"],
  "alternative_calls": [],
  "branch_p_value": 0.001,
  "branch_error_rate": 0.05,
  "min_path_derived": 3,
  "min_posterior": 0.7
}
```

The values are illustrative, and the checksums are shortened.

| Field | Meaning |
|-------|---------|
| `yallhap_version` | The yallHap version that made the call |
| `sample` | The sample's name |
| `haplogroup` | The call, as a YFull node name, or `NA` (see `call_status`) |
| `call_status` | `ok` for a call. For `NA`: `low_evidence` when there were derived calls but too few (fewer than `--min-path-derived` on the chosen call's path; its counts stay in `snp_stats` and the candidates in `alternative_calls`) or too inconsistent to place the sample, `no_call` when no tree site was derived |
| `stopped_above` | The heuristic's single-site floor: the deepest branch below the call that has one SNP, derived in this sample, with no ancestral call on the branches between, which the heuristic does not call (see [The single-site floor](#the-single-site-floor)). `null` when there is none, and always `null` for Bayesian calls and no-calls. JSON only: the TSV has no column for it |
| `confidence`, `confidence_type` | See [Confidence and quality scores](#confidence-and-quality-scores) |
| `reference` | The build given with `-r` |
| `tree_version`, `reference_data` | See [Reproducibility](#reproducibility) |
| `snp_stats` | `derived`, `ancestral` and `missing` count the SNP sites of the called haplogroup's own branch, and `informative_tested` is their total. The `path_*` fields (`path_tested` and the rest) count the sites of every branch from the root down to the call. `filtered_damage` is how many path calls heuristic ancient mode set aside as possible damage (they count as missing). The counts mean the same in both engines. |
| `quality_scores` | QC1-QC3; always present, `null` for Bayesian calls and no-calls |
| `path` | Nodes from the root to the call |
| `defining_snps` | The called node's SNPs, as the tree names them |
| `alternative_calls` | Up to five other candidates: with `derived_ratio` (the share of the branch's called sites that are derived) in heuristic mode, or `posterior` in Bayesian mode |
| `branch_p_value`, `branch_error_rate` | The `--branch-p-value` and `--branch-error-rate` in force (they affect heuristic ancient mode only) |
| `min_path_derived` | The `--min-path-derived` in force |
| `min_posterior` | The `--min-posterior` in force (it affects the Bayesian engine only) |

Bayesian results add `posterior`, and `credible_set_95`, the smallest set of haplogroups
holding 95% of the posterior. `--isogg` adds `isogg_haplogroup` and `isogg_status`
(`mapped`, `approximate` for a name ISOGG itself places approximately, or `unmapped`).
`--estimate-contamination` adds `contamination_rate`, its 95% interval
(`contamination_ci_low`, `contamination_ci_high`), and the `contamination_sites` and
`contamination_reads` it rests on; it is a lower bound, because a contaminant of the same
lineage is invisible. The `contamination_deep_*` columns (`rate`, `ci_low`, `ci_high`, `sites`)
repeat the estimate over the deepest five branches of the called path alone: sites near the
root are derived in most contaminants too and dilute the whole-path figure, so the deep one
is the less biased when it has enough sites. With `--ancient` both use transversions only,
since damage makes ancestral reads at transitions.

## The single-site floor

The heuristic does not call a branch defined by a single SNP: one derived call there could
be an error. The branch it calls has two or more sites, and two or more derived calls on it
or in its subtree. The one exception is a sample in which no candidate has two derived calls
on a consistent path (backbone 0.7 or more): the heuristic then falls back to its best
remaining candidate, which can be a one-site branch, and the evidence floor
(`--min-path-derived`) decides whether that call stands. About one of every seven branches in the YFull tree has one site. A sample derived at such a branch is called at
the branch above it, which is on the right lineage but less deep, and `stopped_above`
names the single-site branch it stopped short of. That branch is a descendant of the call
with no ancestral call on any branch between them; the branches between may be untested,
so it is the deepest candidate, not a proven placement. A single derived call on another
lineage, behind a branch the sample is ancestral at, is never named. Of several such
branches the deepest is named, ties by name. The floor trades terminal branches
for fewer wrong lineages: in the simulation behind it, dropping the floor put 16 of 150
samples on the wrong lineage at an ancient-DNA error rate. For terminal branches, use `--bayesian`, which
has no such rule (its `stopped_above` is always `null`). With `--ancient`, though, its posterior floor
(`--min-posterior`) often puts a man above a last branch whose only SNP is C>T or G>A, most
of all when the VCF has no allelic depths. `--min-posterior 0` turns that off.

## Reproducibility

`tree_version` gives the YFull release and a hash of the tree file, which tie a result to the tree it used. Cite it with the result. Its format is:

```
YFull <release> (<snp_count> SNPs, hash: <8-char SHA256>)
```

Example: `"YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)"`

`yallhap download` fetches the current release, or the one `--yfull-release` names, and records its number in `yfull_tree.version` beside the tree. A tree without that file is reported as `YFull (release unknown, ...)`.

`reference_data` names the tree and SNP database the call used, with their checksums: `bundle`, `yfull_release`, `tree_sha256`, `snp_db` and `snp_db_sha256` (YBrowse is regenerated daily, so its date alone doesn't pin it), `snp_db_lifted_from` for a GRCh37 or T2T file built by liftover, and `t2t_chains` (chain file name to sha256) for `-r t2t`. It holds no ISOGG checksum. `bundle` names the reference bundle when every file came from it, and is `null` otherwise, for example when YBrowse has changed since the bundle was made.

## TSV

`classify --format tsv` writes one header line and one row:

```
sample	haplogroup	call_status	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing
SAMPLE1	R-L21	ok	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89
```

Bayesian calls have `NA` in `qc1`-`qc3` and two more columns, `posterior` and
`credible_set_95` (names separated by `;`). `--isogg` and `--estimate-contamination` add
their fields as further columns.

`batch` writes the same call columns between `input`, `status` and `error`:

```
input	status	sample	haplogroup	call_status	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing	error
s1.vcf.gz	ok	SAMPLE1	R-L21	ok	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89	
s2.vcf.gz	low_evidence	SAMPLE2	NA	low_evidence	0.0000	support_score	NA	NA	NA	0	0	0	0	0	0	
s3.vcf.gz	error															s3.vcf.gz has no index (.tbi or .csi). Compress it with bgzip if needed, then index it: tabix -p vcf s3.vcf.gz
```

`status` is the row's `call_status` (`ok`, `low_evidence` or `no_call`), or `error`. `batch` has no `posterior`
or `credible_set_95` columns: with `--bayesian`, `confidence` holds the posterior and
`confidence_type` is `posterior`. Use `classify` for the credible set.

## Exit codes

| Code | Meaning |
|------|---------|
| 0 | Success. The call may still be weak: check `snp_stats` |
| 1 | `classify`: no call (`NA`). `batch`: at least one file failed (an `NA` there is a row with status `low_evidence` or `no_call`, not a failure) |
| 2 | Usage error, including a path that doesn't exist (input, `--tree`, `--snp-db`, `--isogg-db`) or an output path that can't be written or is a file the command reads (an input, its index, the tree or a database) |
| 10 | A file yallHap needs while running is missing, such as the T2T liftover chains |
| 11 | Invalid input: a truncated, unindexed or malformed VCF or BAM, a sample the VCF doesn't have, the wrong build, or an unusable SNP database, tree, bundle or liftover chain. A malformed record in a plain-text VCF is reported only at the tree's sites, or where its position isn't a number |
| 99 | Internal error: any error not listed above, including a `ValueError` that isn't about the input; rerun as `yallhap --debug <command> ...` for the traceback |
| 130 | Interrupted (Ctrl-C) |

## Confidence and quality scores

`confidence` is a number from 0 to 1 whose meaning depends on the engine;
`confidence_type` says which it is.

- **`support_score`** (heuristic). The geometric mean of the three ratios below. It
  measures how consistent the calls on the path are, **not** the probability that the call
  is right: a sample with a handful of called sites can score 1.0. Read it with
  `snp_stats`, which shows how much evidence there was.
- **`posterior`** (`--bayesian`). The posterior probability that the sample is the called
  haplogroup or one below it, given the calls, the error and damage rates and the prior.
  It has not been calibrated against known truth, and can be over-confident for sparse,
  noisy samples.

What the posterior is. The engine gives each haplogroup X a region: X plus the branches
below it that no tested site in the sample separates from it. The most probable region is
not always the call. When the posterior is split between sibling lineages (one or two
damaged or erroneous derived calls can make a large sibling clade the single most probable
region), the call backs off from the most probable region to the nearest ancestor with a
region of its own (an observed node, or the root) that has at least 0.9 of the posterior
on its lineage: in its subtree or on its ancestors. An unobserved intermediate is not
called at this step: on the K6b simulation, allowing it only moved calls from an ancestor of the true
node to another lineage.

The posterior floor. If the haplogroup reached so far has a clade posterior under
`--min-posterior` (default 0.7), the call steps up to the nearest ancestor that has at least
that much, which can be an unobserved intermediate. A call that would step up to the root is
`NA`, `low_evidence`. The deeper candidates stay in `alternatives`. `--min-posterior 0`
turns the floor off.

Split branches. A call never ends on a branch where as many of its own markers are ancestral
as derived, or more. There the evidence cancels out and the prior, which favours branches
with many descendants, would decide. The call steps up to the nearest ancestor whose own
markers favour it, passing branches with no usable marker. Calls at GQ 3 or below aren't
counted here, though `snp_stats` does count them. A branch further up the path may be split when the ones below it are supported.

The
`posterior` reported is the called node's clade posterior: the sum over every region in
its subtree. `alternatives` and `credible_set_95` list regions, so their probabilities are
not clade posteriors, and the most probable region can be an alternative of a call above it.

How the error enters. A site's log-likelihood ratio uses `--error-rate` (default 0.001;
with `--ancient`, at least 0.01), or the error its genotype quality (GQ) gives,
10^(-GQ/10), when that is larger: GQ 20 is an error of 0.01, and a call at GQ 3 or below (an
error of 0.5 or worse) counts as no evidence. GQ never makes a site count for more than
a call without GQ: the ratio is scaled by a weight that only allelic depth (AD) sets.
Without AD, which is the case for most AADR and 1000 Genomes files, each site's ratio is
halved, so the default `--error-rate` 0.001 acts like an error rate near 0.03. With AD
the ratio is scaled by about 0.7 at full read support (the square root of 0.5), which acts
like an error rate near 0.008; BAM calls carry the read counts as AD. No site's weight
falls below 0.1. In a simulation of 200 men with one site in 200 called, a deamination rate of 0.05 and an error rate of one in 500 (a wrong lineage is a call that is neither the true branch nor above or below it), plain
`--bayesian` put 6 of 200 men on the wrong lineage with or without GQ 99 (11 at an error rate of one in a hundred); with `--ancient`, 1 and 6 (at one in 500 and one in a hundred). `--ancient`
floors the error at 0.01 and also models deamination damage (rate `--damage-rate`, default 0.1). AD enters only as a weight on a
site's evidence, not as read counts.

| Score | Name | Description |
|-------|------|-------------|
| QC1 | Backbone | Share of the branches on the path with any call that have a derived call |
| QC2 | Terminal | Share of the called branch's called sites that are derived |
| QC3 | Path | Share of the call's ancestors within the same major haplogroup whose calls are mostly derived |

The QC ratios belong to the heuristic. For Bayesian calls and no-calls they are `null`
(`NA` in TSV).
