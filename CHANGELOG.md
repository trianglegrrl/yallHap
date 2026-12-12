# Changelog

## [Unreleased]

### Withdrawn

- The ISOGG "96.3% compatible" figure (VALIDATION_TESTING.md) and the "4/9 ancient samples"
  comparison with yhaplo, Yleaf and pathPhynder. The 96.3% counted a call as compatible
  when one name was a text prefix of the other, a lenient metric, over a sample set chosen by
  a density cutoff made after seeing the results; the 4/9 came from `classify_batch` when it
  ran only the heuristic. `scripts/validate_isogg.py` and `scripts/power_analysis_ancient.py`
  (a first-letter metric) are deleted; the Zenodo record keeps its own copy (C10, C11).

### Added

- Each `docs/validation/<dataset>.md` has a table of agreement with the published labels by
  the Bayesian engine's reported posterior (exact and other-lineage shares with Wilson
  intervals), rendered from `calls.tsv` (G5).

### Changed

- `--ancient` floors a Bayesian site's error at 0.01, not 0.05. With the call rule
  below, 0.05 left `--ancient --bayesian` 4-7 exact calls in 100 behind plain mode at full
  coverage on the K6b simulation (seed 7, 100 men per build); now 1-2 (99, 98 and 98 exact
  on GRCh37, GRCh38 and T2T). At 10% of sites with 15% damage, exact calls rise from
  34, 29 and 30 of 250 to 52, 45 and 44, with 2, 0 and 2 off lineage (was 4, 1 and 0). A
  lower floor counts each site for more, so a true error well above it does more harm:
  at a true error of 5% (10% of sites, 15% damage, 100 men), 3 of 100 men on GRCh37 go
  off lineage (2 at 0.05, 5 at 0.005).
- Genotype quality (GQ) can no longer make a Bayesian site count for more than a call
  without GQ. A site's log-likelihood ratio uses the error max(`--error-rate`,
  10^(-GQ/10)) and the weight a GQ-less call gets, which allelic depth alone sets; a call
  at GQ 3 or below (an error of 0.5 or worse) counts as no evidence. Before, GQ 99 raised the weight from 0.5 to about 1, so plain
  `--bayesian` on a VCF with GQ was over-confident whenever the true error was above
  `--error-rate`: on the K6b calibration grid (GRCh38, 25 men per cell) 13 of 216 Bayesian
  cells put more than 1% of their calls at posterior >= 0.99 on another lineage, all with
  GQ 99 (17 of 806 such calls; 22 of 1,108 with the new call rule above). Now none does
  (0 of 814). In the G2 sweep (one site in 200 called, error 0.002, damage 0.05) plain
  `--bayesian` with GQ 99 now puts 6 of 200 men on another lineage, as without GQ (was 76).
  VCFs without GQ are unchanged (M4).
- A Bayesian call backs off from the most probable region to its nearest ancestor with at
  least 0.9 of the posterior on its lineage (its subtree and its ancestors), and `posterior`
  is now the called node's clade posterior: the probability that the sample is that
  haplogroup or one below it. A region (a node and its unobserved descendants) takes the
  prior of every node in it, so at low coverage one damaged or erroneous call could make a
  large sibling clade the most probable region (R-P312's region is 1,298 nodes at 10% of
  sites). On the K6b simulation (250 men per build, 10% of sites, 15% damage),
  `--ancient --bayesian` put 4.0-4.8% of men on another lineage; now 0-1.6% (2% damage:
  0.8-1.6% to 0-0.4%; plain `--bayesian` at 15% damage: 20-22% to 5.6-7.2%). Calls are
  shallower: there `--ancient --bayesian` is exact for 29-34 men of 250 (was 41-45), and at
  full coverage for 93-96 of 100 (was 99-100), the rest above the true node; plain
  `--bayesian` stays exact for 100 of 100 at full coverage. `alternatives` are the most
  probable regions other than the call (M3).
- `scripts/score_attainable.py` computes each configuration's attainable node from the sites it
  can use (`--transversions-only` drops transitions; the heuristic's `--ancient` drops C>T and
  G>A sites, where it sets a derived call aside, and keeps T>C and A>G). The median number of
  levels a label lies below its attainable node is taken over the men who fall short, not all men.
  Re-running the validations changes the published attainable-node tables (C4b, C12).
- The validation runs give the modern configurations (`heuristic`, `bayes_uniform`, `bayes_edge`)
  the CLI's `--min-depth 10`, as `yallhap classify` does, not the ancient filters they used before
  (C7).
- The paired comparisons in `summary.json` carry Newcombe 95% intervals for the difference
  (`difference_low`, `difference_high`), and the rendered tables show them (C6b).
- `scripts/validate_concordance.py` refuses a dirty tree or a commit not tagged
  `v<package version>` (`--allow-dirty` for development) and records `commit` and `dirty` in
  `summary.json`; `calls.tsv` has a `<config>.support_score` column for each heuristic
  configuration, and posteriors are written to six decimals, not four (C8, G5).
- The docs and the skill say what the Bayesian posterior is (the called node plus its
  unobserved region, not a clade posterior, and uncalibrated), how GQ and `--error-rate`
  enter (no GQ halves each log-likelihood ratio, AD-carrying BAMs scale it by about 0.7; the
  default can be over-confident with GQ, which only weights a site; `--ancient` floors the
  error at 0.05 and also models damage; AD is only a weight), and advise `--bayesian` for
  very sparse samples. The simulation counts they quote are in
  `results/simulation/g2_sweep.json` (G9).
- The JSON has `stopped_above`: for a heuristic call, the deepest single-site branch below
  it whose one SNP is derived and that no ancestral call separates from the call, which the
  heuristic's single-site floor keeps it from calling (`null` when there is none, and for
  Bayesian calls and no-calls). The TSV has no
  column for it. `docs/output.md` and the skill describe the floor and point to
  `--bayesian` for terminal branches (G10).
- The development extras need `pytest-xdist` (the tests run with `pytest -n auto`), and the
  declared minimums are now `click>=8.2.0` (8.0 prints `--help` differently from
  `docs/cli.md`; 8.1's test runner mixes stderr into stdout) and `pytest-xdist>=3.0.2` (3.0.0 was never released). CI runs the oldest
  supported Python at the minimum pins, pytest with warnings as errors, and pinned lint
  tools from `constraints-dev.txt` (K5).
- Every result has a `call_status`: `ok`; `low_evidence`, an `NA` where there were
  derived calls but too few or too inconsistent to place the sample; or `no_call`, an
  `NA` with no derived call at any tree site. It is in the JSON, in the TSV after
  `haplogroup`, which moves every later TSV column one place right, and is `batch`'s
  `status` for rows that didn't fail, so a script filtering on `status == no_call` must
  now also take `low_evidence` (G2).
- A call needs `--min-path-derived` derived calls on its path from the root: by default 3
  for the heuristic and 1 for `--bayesian`, chosen from a full-tree simulation (at 0.1%
  of sites called and 1% error, a floor of 3 turns 108 of the heuristic's 173 wrong-lineage
  calls into NA for 15 right ones, but would cost the Bayesian engine 113 right calls to
  avoid 10 wrong).
  The heuristic called a leaf at support 1.0 from one derived site, and the Bayesian
  engine called the root at posterior ~0.99 from one or two (28 such calls in the
  published AADR run). The engines choose a call as before; when it has fewer derived
  calls on its path than the floor, the result is `NA`, `low_evidence`, and keeps that
  call's counts in `snp_stats` and the candidates in `alternative_calls`. A Bayesian
  call on the root is `NA`, `low_evidence`, whatever the floor (A14b, G2). Heuristic
  calls from one or two derived sites are now `NA`; `classify` and `batch` say so on
  stderr.

### Fixed

- Under `--ancient`, a C>T, G>A, T>C or A>G site whose error plus `--damage-rate`
  reached one half could count against the call it supported (`--damage-rate` 0.3 at GQ 4
  gave a derived C>T call -0.074), and past one it crashed with a math domain error. Such
  a site is now no evidence. `--damage-rate` must be at least 0 and below 0.5 (exit 2
  otherwise), as the API already required.
- `classify -o` (or `--tsv-out`) and `batch -o` could name the command's own input, its
  index, the tree or a database, and overwrote it. Such an output is now refused with
  exit 2. Outputs are written to `<output>.part` and renamed when complete, so a failed
  run leaves an earlier output whole. The output's directory must be writable, a
  symlinked output is written through to its target, and an old output keeps its
  permissions. `--isogg` and `-r t2t` also guard the data directory's ISOGG list and
  chains (B8).
- `batch --threads` above 1 reported a setup error, such as an unusable SNP database or
  missing T2T chains, as "a process in the process pool was terminated abruptly" and
  exited 1. The classifier is now built once before the workers start, so the error
  exits 10 or 11 with its own message, as with `--threads 1` (B5b).
- `--damage-rescale` penalised a call by the change from the ancestral allele, so it
  caught a damaged derived T at a C>T site but not a damaged ancestral T at a T>C site
  (a derived C read as T). It now also penalises an ancestral call that could be damage
  (a T at a T>C site, an A at an A>G site); other calls are rescaled as before. `classify`
  says when `--damage-rescale` is given for a BAM, where there is no genotype quality to
  rescale (A8b).
- An ISOGG label from another subclade could name a YFull node: the check compared only
  leading letters, so `E2b` was accepted under a parent labelled `E1b1b1a1a1b1a1~`; the
  review counted 1,184 such nodes. A label is now accepted only when it extends the
  parent's label by ISOGG's letter and number steps (`E1b1` under `E1b`, but not `E1b10`
  under `E1b1`), ignoring a trailing `~`. A parent whose own label ends in `~` (an
  approximate placement) also accepts labels that extend it minus its last step, so
  `E1b1a2a~` still names E-M329 under `E1b1a1~`, if it is at most one step longer. A range
  label such as `A0-T` covers only the clades that start with its letters, a label may start a
  new clade only as letters plus one level, and `ia` is read as the two steps `i`, `a`. A
  deeper label under a `~` parent is kept when a child's own label extends it (the 992-node
  E-PF6751 subtree). A child whose own SNP names a label is no longer refused for a parent's
  label picked by a thin or close vote (A-P28, A-M51), but a parent label that won 3 or more
  votes at twice the runner-up's stands, and a parent prefers the label its child extends (N-Z16975). A refused
  label falls back to the parent's, as before. `scripts/isogg_nesting_report.py` counts
  violations on a full tree. (A9b)
- A BAM whose header lists two Y contigs (`Y` and `chrY`) picked one in hash order, so
  with some `PYTHONHASHSEED` values it took the contig without reads and gave `NA`. The
  BAM and VCF readers now share one ordered list of Y contig names. The BAM reader uses the
  contig that has reads, follows that order when neither has any, and raises an error
  naming both when both do (M1b).
- `yallhap download` resumed any leftover `.part` file with a bare `Range` request, so
  a partial YBrowse file from yesterday (YBrowse regenerates it daily and publishes no
  checksum) was joined to today's and passed the size check. The ETag or Last-Modified
  is now stored beside the `.part` and sent as `If-Range`; the download restarts from
  zero when there is none, when the server answers 200, or when the file's total size
  differs. A complete `.part` (the server answers 416 for its size) is now accepted
  instead of failing every retry, and `--force` deletes stale `.part` files (B3b).
- BAM input read each position only for the alleles of the first tree SNP there. Where
  SNPs at one position have different derived alleles (GRCh38 chrY:13,860,659 has A2790
  C>A and MF12209 C>T; the review counted 5,287 such positions), reads of the other
  derived allele were lost, so a BAM could give fewer derived calls than the same sample
  as a VCF. Each position is now read for every allele its SNPs use, and each SNP is
  scored against its own alleles (A11b).
- `--max-tolerance` counted ancestral calls along the whole path, so more coverage gave a
  shallower heuristic `--ancient` call: with every site called and 0.2% of calls flipped,
  exact calls fell from 42 of 80 simulated men to 28. It now counts per branch: a candidate
  is dropped when any one branch of its path has more than `--max-tolerance` ancestral
  calls. Flipped calls no longer cost exact calls in that simulation (42 of 80, as with none
  flipped) (B6b).
- `yallhap download --t2t` lifted the T2T SNP file with whatever chain was on disk. yallHap
  1.x saved the reversed CHM13-to-GRCh38 chain under the name `grch38-chm13v2.chain`, so an
  upgraded data directory got wrong T2T positions (M269 at 19,670,919 instead of 21,452,686)
  and exit 0 (A1b). The three chains are now pinned by sha256: one already on disk that
  doesn't match is replaced, a downloaded one that doesn't match is deleted and the download
  fails, and nothing is lifted from a chain that doesn't match. Every lift also checks that
  the chain maps chrY from GRCh38 to the target build, by the chrY lengths at both ends.
  A lifted file whose `MANIFEST.json` record shows another chain is removed and rebuilt by
  any `yallhap download`, and refused when loaded, with the command that rebuilds it; so a
  wrong T2T file written by 2.0 or 2.1 is caught on upgrade, by the CLI and by
  `SNPDatabase.load`. The check reads that record, so a lifted file copied away from its
  `MANIFEST.json` isn't checked: re-run `yallhap download --t2t` in its directory instead. `bundle create` refuses a chain
  that isn't the published one. If UCSC ever republishes `hg38ToHg19.over.chain.gz`,
  downloads fail with a sha256 message until the pin is updated.

## 2.1.0 (2026-12-11)

### Added

- `yallhap install-skill` installs an agent skill for Claude Code and other agents (N1, N2).

### Changed

- The README is short; the guide, output format and Python API are in `docs/` (D8).
- Ancient-DNA advice: `--ancient --bayesian` unless the libraries are UDG-treated, then
  `--bayesian --min-depth 1`. In a simulation on the real tree (`scripts/simulate_calls.py`,
  `docs/validation/simulation.md`), with 10% of sites called and 15% damage, `--ancient` cut
  wrong-lineage calls from 16 of 80 men to 6 in that run; with 2% damage, or with 2% of
  sites called, it changed little and called shallower. The AADR
  benchmark can't settle the question: it scores every configuration against nodes that can
  depend on sites `--ancient` sets aside, and its labels come from a tool that doesn't filter
  damage.
- `scripts/score_attainable.py` scored a call on a sister branch of the label, below the
  deepest node the data can show, as a descendant of that node, so it hid lineage
  departures. Such a call now stays off the lineage. The docs quote lineage departures
  scored against the label (AADR: Bayesian 2.7%, heuristic 0.8%), and
  `summary_attainable.json` is re-scored at the next validation run.
- `--help` says exit 10 is a file needed while running (such as the T2T chains), and that
  `batch --threads` starts worker processes, each with its own copy of the reference data.

## 2.0.0 (2026-12-02)

2.0.0 follows an external-style review of 1.0.1 by five reviewers (reports in
`docs/review/2026-10-28/`). It fixes results that were wrong, withdraws and re-runs the
published validation, and changes the output format. Results from 1.0.1 and earlier
should be re-run.

### Changed (breaking)

- **Licence: MIT.** Releases up to 1.0.1 remain under the PolyForm Noncommercial
  License 1.0.0.
- **Output fields.** `quality_scores.qc4_posterior` and the TSV `qc4` column are removed.
  The new `confidence_type` says what `confidence` is: `support_score` for the heuristic
  (the geometric mean of the three QC ratios, not a probability) or `posterior` for the
  Bayesian engine. QC ratios are null (`NA` in TSV) for Bayesian calls and no-calls.
- **`snp_stats`** means the same in both engines: `derived`, `ancestral` and `missing`
  count the called branch's sites, and the new `path_*` fields count every branch from
  the root to the call. The Bayesian engine used to count every SNP in the database.
- **`alternative_calls`** in heuristic mode carry `derived_ratio` instead of `posterior`,
  and no longer list the call's own ancestors.
- **`batch` TSV** has new leading `input` and `status` columns and a trailing `error`
  column, rows in input order, and the same call columns as `classify --format tsv`.
- **Exit codes.** 1 no call (`classify`) or a failed file (`batch`), 2 usage error,
  10 file not found, 11 invalid input, 99 internal error, 130 interrupted. A low
  confidence call exits 0.
- **ISOGG output.** `isogg_status` (`mapped`, `approximate`, `unmapped`) replaces the
  `~` that was appended to unmapped names.
- **`--ancient` alone** now relaxes the depth and quality filters to 1 and 0, and `batch`
  uses the same default filters as `classify` (depth 10, quality 20).
- **Reference files.** `yallhap download` builds `ybrowse_snps_grch37.csv` by lifting the
  current GRCh38 file instead of fetching YBrowse's 2017 hg19 export, and looks for ISOGG
  lists and liftover chains in `--data-dir` (`YALLHAP_DATA`) instead of the working
  directory.
- **Console script.** Only `yallhap` is installed; the duplicate `yallHap` broke
  `pip install --upgrade` on case-insensitive filesystems.
- **Dependencies.** pandas is no longer required. numpy is needed only for
  `yallhap.eigenstrat` and the validation scripts: `pip install 'yallhap[analysis]'`.
- **Python API.** `yallhap.classify(input, tree, snp_db, ...)` takes the tree and SNP
  database as required arguments (objects or paths) and its options by keyword.
  `QCScores.qc4_posterior` and `QCScores.combined` are removed.

### Fixed: wrong results

- `classify_batch` ignored `--bayesian`, the depth and quality filters and allele depths;
  every entry point now runs the same per-sample pipeline.
- The Bayesian likelihood counted no-calls and third alleles as ancestral evidence, which
  turned sparse ancient samples into `ROOT` at posterior 1.0.
- Synonymous SNP names at one position were counted as independent observations.
- `batch` with one thread loaded an empty SNP database and returned NA for every sample;
  `batch -r t2t` with several threads did the same.
- T2T liftover used chains pointing the wrong way. The correct chains are downloaded, a
  reversed chain is rejected, and minus-strand and multi-hit sites are skipped and counted.
- `--transversions-only` and `--damage-rescale` had no effect with `--bayesian`.
- Deamination was modelled only where it fakes a derived allele, not where it makes a
  derived call read as ancestral.
- ISOGG mapping could return a label from the wrong major clade.
- The "coalescent" prior was identical to the uniform prior. It now weights by branch
  length and is called `edge-length` (`--prior uniform|edge-length`).
- BAM mode called ancestral when no read showed either allele; heterozygous VCF calls on
  chrY were resolved by the order of the GT field rather than the allele depths.
- The heuristic stopped short of terminal branches with fewer than five SNPs.
- Bayesian posteriors were split between a node and its `*` paragroup and across
  unobserved subtrees.
- A wrong build or reference returned a silent NA; it is now diagnosed (exit 11).
- SNPs with identical alleles, and sites whose synonyms disagree on polarity, are dropped.
- `--max-tolerance` did nothing; it now limits contradicting calls in heuristic ancient
  mode.
- The Bayesian engine called `ROOT` at posterior 1.0 for a sample with no derived call at
  any tree site (an empty VCF, only `./.`, or only ancestral calls); it now returns NA, as
  the heuristic does. A Bayesian NA keeps the `posterior` and `credible_set_95` fields
  (null and empty in JSON, `NA` in TSV).
- `--estimate-contamination` always crashed. It now estimates from the called lineage's
  sites with a 95% interval, for VCF and BAM.

### Added

- Versioned, checksummed reference bundles: `yallhap download --bundle 2026.10` and
  `yallhap bundle create`. Every result records the files it used under `reference_data`,
  and `yallhap_version`.
- Numbered YFull releases (`download --yfull-release`), reported in `tree_version`.
- `download --t2t` builds a T2T-CHM13v2 SNP file once, checked against the CHM13v2
  sequence.
- `--data-dir`, `--prior`, `--debug`; `--max-tolerance` and the filter options on `batch`.
- `classify --tsv-out FILE` writes the TSV row as well as the main output, so a pipeline
  gets JSON and TSV from one run.
- `SNPDatabase.load()` with format detection.
- `yallhap.eigenstrat`: reads PACKEDANCESTRYMAP and TGENO genotypes (AADR v66) and writes
  haploid chrY VCFs.
- Downloads are atomic, resumable, size-checked and recorded in `MANIFEST.json`.

### Validation

- Every Bayesian-versus-heuristic and prior comparison published with earlier releases is
  withdrawn: those runs never reached the Bayesian engine. They are re-run on 1000 Genomes
  Phase 3, AADR v66.p1 and gnomAD v3.1.2 with tree-aware scoring, and reported as
  concordance with other tools' labels rather than accuracy (`docs/validation/`,
  `results/`).

- AADR v66.p1 was re-run with 2.0.0 after the fix for Bayesian calls with no evidence. No
  heuristic call changed. In the Bayesian configurations 24 of the 10,993 men went from
  the root to no call (73 with transversions only), which lowers "on the label's lineage"
  by 0.2 to 0.3 percentage points (0.6 with transversions only) and "exact, attainable
  node" by 0.2. Re-running 1000 Genomes gave the same call for every man; the gnomAD
  tables are from the earlier code and contain no root call.
- The Zenodo validation record is rebuilt as v5 (`scripts/prep_for_zenodo.py`,
  ZENODO_MANIFEST.md): the results, tables and scripts of these runs, and no genotype or
  reference data. v4 and earlier are withdrawn.

### Pipelines

- The Nextflow and Snakemake workflows were rewritten. They referred to a container image
  that was never published and to SNP file names `download` doesn't write, didn't stage
  VCF indexes, classified every sample twice, and failed the whole run on one no-call.
  They now run from bioconda or its container image, pinned to this release, read VCF or
  BAM, take an optional `sample_name` per row, and pass any option through `extra_args`.

### Known limitations

- Start-up is slow (the SNP database is parsed at every run), batch classification of
  large multi-sample VCFs holds every sample's calls in memory, and each parallel worker
  loads its own copy of the reference data.
- Bayesian posteriors are not calibrated: they can be over-confident for sparse, noisy
  samples. On AADR v66.p1, Bayesian ancient mode left the label's lineage for 4.1% of men.
- The contamination estimate is a lower bound: a contaminant of the same lineage is
  invisible to it.
- The Nextflow and Snakemake workflows were run end to end by hand for this release
  (single- and multi-sample VCF, BAM, a no-call, both engines). CI checks their option
  names and pinned versions but does not yet run them.
