# yallHap output

## Output Format

### JSON (default)

```json
{
  "yallhap_version": "2.0.0",
  "sample": "SAMPLE1",
  "haplogroup": "R-L21",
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
  "max_tolerance": 3
}
```

The values above are illustrative (and the checksums shortened).

| Field | Meaning |
|-------|---------|
| `haplogroup` | The call, as a YFull node name, or `NA` when no branch had a derived call |
| `confidence`, `confidence_type` | See [Confidence and Quality Scores](#confidence-and-quality-scores) |
| `snp_stats` | `derived`, `ancestral` and `missing` count the SNP sites of the called haplogroup's own branch, and `informative_tested` is their total. The `path_*` fields count the sites of every branch from the root down to the call. `filtered_damage` is how many path calls heuristic ancient mode set aside as possible damage (they count as missing). The counts mean the same in both engines. |
| `path` | Nodes from the root to the call |
| `defining_snps` | The called node's SNPs, as the tree names them |
| `alternative_calls` | Up to five other candidates: with `derived_ratio` (the share of the branch's called sites that are derived) in heuristic mode, or `posterior` in Bayesian mode |
| `max_tolerance` | The `--max-tolerance` in force (it affects heuristic ancient mode only) |

Bayesian results add `posterior`, and `credible_set_95`, the smallest set of haplogroups
holding 95% of the posterior. `--isogg` adds `isogg_haplogroup` and `isogg_status`
(`mapped`, `approximate` for a name ISOGG itself places approximately, or `unmapped`).
`--estimate-contamination` adds `contamination_rate`, its 95% interval
(`contamination_ci_low`, `contamination_ci_high`), and the `contamination_sites` and
`contamination_reads` it rests on; it is a lower bound, because a contaminant of the same
lineage is invisible.

### Reproducibility

The `tree_version` field gives the YFull release and a hash of the tree file, so a result can be traced to the exact phylogeny it used. When citing yallHap results, include the `tree_version` value. The format is:

```
YFull <release> (<snp_count> SNPs, hash: <8-char SHA256>)
```

Example: `"YFull 14.06.0 (117967 SNPs, hash: 98c6d8e0)"`

`yallhap download` fetches the current release, or the one named with `--yfull-release 14.05.0`, and records its number in `yfull_tree.version` beside the tree. A tree file without that record is reported as `YFull (release unknown, ...)`.

JSON results also carry `reference_data`, the sha256 of every reference file the call used: `tree_sha256`, `yfull_release`, `snp_db` and `snp_db_sha256` (YBrowse is regenerated daily, so its date alone doesn't pin it), `snp_db_lifted_from` for a GRCh37 or T2T file built by liftover, and `t2t_chains` (chain file name to sha256) for `-r t2t`.

### TSV

`classify --format tsv` writes one header line and one row:

```
sample	haplogroup	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing
SAMPLE1	R-L21	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89
```

Bayesian calls have `NA` in `qc1`-`qc3` and two more columns, `posterior` and
`credible_set_95` (names separated by `;`). `--isogg` and `--estimate-contamination` add
their fields as further columns.

`batch` writes the same call columns between `input`, `status` and `error`:

```
input	status	sample	haplogroup	confidence	confidence_type	qc1	qc2	qc3	derived	ancestral	missing	path_derived	path_ancestral	path_missing	error
s1.vcf.gz	ok	SAMPLE1	R-L21	0.9700	support_score	0.9800	1.0000	0.9500	3	0	0	1145	13	89	
s2.vcf.gz	no_call	SAMPLE2	NA	0.0000	support_score	NA	NA	NA	0	0	0	0	0	0	
s3.vcf.gz	error														s3.vcf.gz has no index (.tbi or .csi). Compress it with bgzip if needed, then index it: tabix -p vcf s3.vcf.gz
```

`status` is `ok`, `no_call` (classified as `NA`) or `error`.

## Exit Codes

| Code | Meaning |
|------|---------|
| 0 | Success. The call may still be weak: check `confidence` |
| 1 | `classify`: no call (`NA`). `batch`: at least one file failed (a no-call there is a row with status `no_call`, not a failure) |
| 2 | Usage error, including an output path that can't be written |
| 10 | An input file was not found |
| 11 | Invalid input: wrong build, unusable SNP database, unindexed VCF or BAM |
| 99 | Internal error; rerun as `yallhap --debug <command> ...` for the traceback |
| 130 | Interrupted (Ctrl-C) |

## Confidence and Quality Scores

`confidence` is a number from 0 to 1 whose meaning depends on the engine;
`confidence_type` says which it is.

- **`support_score`** (heuristic). The geometric mean of the three ratios below. It
  measures how consistent the calls on the path are, **not** the probability that the call
  is right: a sample with a handful of called sites can score 1.0. Read it with
  `snp_stats`, which shows how much evidence there was.
- **`posterior`** (`--bayesian`). The posterior probability of the called haplogroup
  given the calls, the error and damage rates and the prior. It has not been calibrated
  against known truth, and can be over-confident for sparse, noisy samples.

| Score | Name | Description |
|-------|------|-------------|
| QC1 | Backbone | Share of the branches on the path with any call that have a derived call |
| QC2 | Terminal | Share of the called branch's called sites that are derived |
| QC3 | Path | Share of the call's ancestors within the same major haplogroup whose calls are mostly derived |

The QC ratios belong to the heuristic. For Bayesian calls and no-calls they are `null`
(`NA` in TSV).
