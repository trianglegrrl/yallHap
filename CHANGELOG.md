# Changelog

## [Unreleased]

### Changed

- A BAM site needs 3 reads, not 10, when the file is well covered: at least half of the
  tree's sites with any read have 10 or more. Any other BAM keeps 10 reads. Giving
  `--min-depth` (or `min_depth=`) turns the rule off, so `--min-depth 10` gives the calls
  of 2.3.1, and `--ancient` still uses 1. `--estimate-contamination` on a BAM uses the same
  minimum as the call. The rule was tested before it was written, on thinned copies of
  the Y reads of 200 public 30x genomes (issue 12; `METHOD_LOG.md` entries 6 and 8). On
  the first 100 men it failed the limit set beforehand: of 509 well-covered copies, 2 got
  a shallower call at 3 reads than the same copy at 10. On a second 100 men, under a
  revised limit set before that run, it passed: of 476 well-covered copies, 37 fell short
  of their man's full-file call at 10 reads and none at 3, with no call on another
  lineage in either set.
- A tree node with no prior, or a prior of zero, now stops a Bayesian call with an error.
  Before, such a node was given an even share or a very small number. No tree the loader
  accepts has one, so no call changes.
- The note `classify --ancient` prints about its relaxed minimums takes its numbers from
  the minimums in force, not from text.

## 2.3.1 (2026-12-29)

The classifier, its output and every reported number are the same as in 2.3.0. This release
changes the validation files that the source distribution and the validation record carry.

### Validation

- `results/aadr_v66p1/calls.tsv` has 10,975 rows, 18 fewer than the 10,993 men its
  summaries count. The 18 rows left out are of samples of individuals who were left out of
  the project's ancient-read test for consent concerns. Nothing was rescored:
  `summary.json`, `summary_attainable.json` and the tables in `docs/validation/` are
  unchanged and still count these men.
- The AADR page's table of agreement by reported posterior is rendered from counts frozen
  in the new `results/aadr_v66p1/reliability.json`. They count all 10,993 men, and the
  table is unchanged.
  `render_validation.py --calls` counts the table from `calls.tsv` when it has a row for
  every man the summary counts, and otherwise reads the `reliability.json` beside it;
  `--freeze-reliability` writes that file.
- `score_attainable.py` stops when `calls.tsv` doesn't have a row for every man its
  `summary.json` counts, and `rerun_validation.sh` says when a re-run has rows the
  committed file leaves out. VALIDATION_TESTING.md, "After a re-run of AADR", has the
  steps.
- The validation record is rebuilt as v6 (`scripts/prep_for_zenodo.py`,
  ZENODO_MANIFEST.md). It holds the results under `results/` and the tables under
  `docs/validation/` as they are in this release; v5 held 2.0.0's. The four concordance
  sets and the down-sampling test were run with 2.3.0; ZENODO_MANIFEST.md describes the
  rest. It now also carries the scripts that made the down-sampling, simulation and timing
  results.

## 2.3.0 (2026-12-27)

### Changed

- **Bayesian calls have a posterior floor, 0.7 by default.** A `--bayesian` call whose own
  posterior is under `--min-posterior` steps up to the nearest ancestor that has it, or to
  `NA`, `low_evidence`, if only the root does. Some `--bayesian` calls are therefore
  broader than before; `--min-posterior 0` turns the floor off. The heuristic is unchanged.
  The floor was chosen on half of the labelled AADR v66.p1 men and tested once on the other
  5,517. There it changed 379 calls and cut those that left the label's lineage from 157
  (2.85%) to 116 (2.10%). Exact matches went from 33.6% to 32.6%. Dated men were run with
  `--ancient`, and nearly all the change is theirs: of 4,732, wrong lineages fell from 155
  to 114 and exact matches from 1,303 to 1,255. Of the 785 others, run without it, 2 were
  on a wrong lineage before and after, and exact matches fell from 550 to 545.
  With `--ancient`, a last branch whose only SNP is C>T or G>A is now normally called at an
  ancestor, even at full coverage, because damage can make the same change.
- **A Bayesian call no longer ends on a branch whose own markers don't favour it.** When as
  many of a branch's usable markers are ancestral as derived, or more, the call steps up to
  the nearest ancestor whose own markers favour it. The evidence used to cancel out and the prior
  decided, which favours branches with many descendants. On the labelled AADR v66.p1 men
  used for tuning (5,476), 49 calls changed: wrong lineages went from 120 to 119 and exact
  matches from 2,041 to 2,050. With `--ancient` on all of them, 90 changed: 94 to 84 and
  1,848 to 1,870. The simulations lost no exact calls. The heuristic is unchanged.
- **In a well-covered VCF, a call with both a depth (DP) and a genotype quality (GQ) no
  longer needs 10 reads and GQ 20.** It needs one read. A 30x genome has about 15 reads on
  chrY, and the old minimums dropped sites that decide the last branch. The Bayesian engine
  already weighs a call by its GQ. This applies to a sample in which at least half of such
  calls meet the old minimums, so a shallow genome or a woman's stray reads are treated as
  before. A VCF call with only one of the two fields, BAM input, `--ancient` and
  `--damage-rescale` also keep the minimums they had. So does a run with `--min-depth` or
  `--min-quality`: `--min-depth 10 --min-quality 20` gives the old filters.
  The setting was chosen on 922 gnomAD 1000 Genomes men and checked on 554 HGDP men.
  There it took 17 Bayesian and 20 heuristic calls deeper and none shallower; with the
  change above as well, 16 Bayesian calls are deeper than before and 4 shallower. No man moved
  to another lineage.
- **`classify` and `batch` are faster.** Calls are scored as arrays, a plain-text VCF is
  read as text for all its samples in one pass, a BAM is piled up by the samtools mpileup
  built into pysam, and `batch --all-samples` classifies every sample of a multi-sample VCF
  in one read.
  On a GCP `c3-highcpu-44` with one thread and the SNP table already written, 100 men in
  one gnomAD VCF of 579,630 records took 7.4 s with the heuristic and 9.9 s with
  `--bayesian`, one man 2.0 and 2.1 s, and 10 ancient BAMs 53 s (6.0 s with
  `--threads 40`). Peak memory was about 540 MB for the VCF and 330 MB for the BAMs.
  The calls are the same as before these changes on the four concordance sets, the
  father–son pairs, the thinned sons and the ancient BAMs. One difference is possible: at a site with more
  than 8,000 reads the BAM counts can differ, with more reads counted. A BCF, or a VCF
  whose text isn't plain enough, is read through pysam as before. The text reader parses
  only the records at the tree's sites, so a malformed record elsewhere in a VCF is no
  longer reported; one at a tree's site still is. A VCF with a position that isn't a number, or with a
  tree site's position not written in plain digits, is read through pysam, which reports
  a record it can't parse.
- **numpy is a required dependency** (1.24 or later). In 2.2 only `yallhap.eigenstrat` and
  the validation scripts needed it.
- A `HaplogroupClassifier` shared between threads classifies one sample at a time: its
  methods take a lock, because the classifier now keeps a table of the calls it has seen.
  For work in parallel, give each thread or process its own classifier; a classifier can
  be pickled, and its copy starts an empty table.
- `yallhap classify` and `yallhap batch` load only the SNPs the tree names. The first run
  with a tree writes their rows beside the SNP database, as
  `ybrowse_snps_grch38.tree-<first 12 characters of the tree's sha256>.csv`, and later
  runs read that file instead of the whole database. For YFull 14.08.0 and the GRCh38
  database the table holds 482,808 SNPs in 76 MB, against 3.2 million rows in 457 MB, and
  loading it took 1.9 s and 552 MB rather than 11.3 s and 2.5 GB. The run that writes it
  takes about 3.5 s longer. `yallhap download` writes the tables and deletes those made for
  other trees. A table whose first line doesn't record the database's sha256, the tree's
  sha256 and the current table format is rebuilt. The database itself is hashed again only
  when its size, modification time or change time differs from the one the table
  recorded (always on Windows, which keeps no change time), and a table given with
  `--snp-table` is never rewritten by a run that only reads it. When the directory can't be written,
  the whole database is loaded each time, as before.
  Calls and every field of a result are the same, `reference_data` included: the database
  records the original CSV as its source, with that file's `lifted_from` and `skipped`.
  Only the database's size changes: `len()`, `positions` and iteration cover the tree's
  SNPs, and so do the counts the T2T lift prints and the number of positions in the
  warning about YBrowse's 2017 hg19 export. `yallhap.classify()` given a path loads the
  same way. `SNPDatabase.load` is unchanged; `yallhap.snp_table.load_for_tree(path, tree)`
  is the new loader. A tree that names no SNPs, a simple-format CSV and a file under 8 MB
  are loaded whole. A table is rebuilt when another yallHap version wrote it, or when its
  rows don't match the count and sha256 its first line records. When the table can't be
  written beside the database, `classify` and `batch` say so once per run.

### Fixed

- A position split over several VCF records is now read as one call. gnomAD and
  `bcftools norm -m -` write one record per ALT, and a man with one ALT has genotype 0 on
  the others. yallHap kept the position's last record, so it could read a derived allele
  as ancestral. An ALT call now wins over a reference call and any call over a missing
  one, and the site keeps every ALT's reads. A record whose genotype is missing although
  its reads show the ALT makes the site a no-call. Two different ALT calls are resolved by
  their reads, as a heterozygous call is, or are a no-call. The order of the records
  doesn't matter. Files with one record per position, and BAM input, give the same calls
  as before. New: `yallhap.vcf.merge_split_records`.
  `VCFReader.get_variant_at_position`, which returned the first record, does the same.
- `scripts/lift_vcf_grch37.py` joins such records and drops records other than SNPs,
  because yhaplo keeps a position's last record. The HGDP labels were made from split
  records: 6 of 545 differ from yhaplo's calls on joined ones. They are made again from
  joined records. Two of the new names aren't in the tree, so 543 men are scored, and 2 of
  the 3 men who were on another lineage than their label had a wrong label.

### Validation

- The four concordance sets and the down-sampling test are rerun with 2.3.0. Compared with
  2.2.0's calls, no man in any configuration moved from the label's lineage to another one.
  In the default Bayesian configuration 373 of 10,993 AADR calls changed: 25 left another
  lineage, 88 became exact and 85 stopped being exact. With `--ancient`, 992 changed: 110
  left another lineage, so 1.7% are on one instead of 2.7%, and exact matches fell from
  34.1% to 33.1%. The heuristic's AADR and Phase 3 calls are unchanged; the new filters
  changed 57 of its calls on gnomAD's 1,199 1000 Genomes men and 43 on the HGDP men, and
  exact matches with yhaplo's broader labels fell by 7 and 2.

- The simulation grid is rerun on the same simulated men as 2.2.0's. The mean calibration
  error of a cell fell from 0.052 to 0.039 with `--bayesian` and from 0.069 to 0.045 with
  `--ancient --bayesian`, and calls on another lineage from 83 to 60 and from 20 to 6 of
  2,700. Exact calls fell from 1,005 to 994 and from 908 to 835. The record fails 2 of its
  436 gates: the calibration error rose past its limit in 2 of 216 cells of 25 men each,
  where the calls' relations to the truth are the same as before.
  2.2.0's record is kept as `results/simulation/sim_tier_grid_2.2.json`.

### Added

- **`batch --all-samples`** classifies every sample of each VCF, one row each, from one
  pass over the file. Without it `batch` classifies a VCF's first sample, as before, and
  says so when the file has more.
- **`batch` takes BAMs** as well as VCFs, one row per file. 2.2 refused them.
- **`--threads` decompresses BAMs.** `classify` has a new `--threads`, and in `batch` the
  threads beyond one a file do the same: those past a BAM's first decompress it, up to 4 of
  them. On a GCP `c3-highcpu-44` a 354 MB BAM took 4.3 s with `--threads 4` against 8.7 s
  with one, and a 22 MB BAM 1.6 s against 1.9 s. The calls are the same.
  `classify_from_bam()` and `read_bam_variants()` take `threads=`. A BAM of 100 MB or more
  read with one thread prints a tip about it.
- `--min-posterior` on `classify` and `batch`, and `min_posterior` on `yallhap.classify()`,
  `HaplogroupClassifier` and `BayesianClassifier`. `classify` writes the value in force as
  `min_posterior`, as a JSON field and a TSV column.
- `--snp-table PATH` on `classify` and `batch`, and `yallhap snp-table -t TREE -s CSV -o
  PATH`, for pipelines that keep the table of the tree's SNPs where they choose, or stage
  it read-only. `--snp-table` reads a current table at PATH, needing no write access, or
  writes one there; one that can't be written is an error (exit 11), not a silent full
  load. `-s` is still required, since results record the SNP database's sha256.
  `yallhap snp-table` prints the table's row count and checksums. In Python,
  `load_for_tree(path, tree, table=...)`.

## 2.2.0 (2026-12-17)

2.1.0 was never released (Decision 15): its version number reached `main`, but no tag or
package followed, so its entries are part of this release. Where an entry below compares
with 2.1, the classifier and its output behaved as in 2.0.0: 2.1.0 changed only the docs,
the agent skill, `yallhap install-skill`, `--help` and how the validation scores a call
against the attainable node.

### Withdrawn

- The ISOGG "96.3% compatible" figure (VALIDATION_TESTING.md) and the "4/9 ancient samples"
  comparison with yhaplo, Yleaf and pathPhynder. The 96.3% counted a call as compatible
  when one name was a text prefix of the other, a lenient metric, over a sample set chosen by
  a density cutoff made after seeing the results; the 4/9 came from `classify_batch` when it
  ran only the heuristic. `scripts/validate_isogg.py` and `scripts/power_analysis_ancient.py`
  (a first-letter metric) are deleted; the Zenodo record keeps its own copy (C10, C11).

### Deprecated

These have no caller in yallHap. Each now emits a `DeprecationWarning`, and all are
removed in 3.0 (Decision 22):

- `yallhap.ancient.DamageFilter`: use `HaplogroupClassifier(ancient_mode=True)`, which
  filters damage itself.
- `yallhap.ancient.TransversionOnlyFilter`: use `yallhap.ancient.is_transversion`, or
  `HaplogroupClassifier(transversions_only=True)`.
- `yallhap.ancient.DamagePattern` and `yallhap.ancient.DEAMINATION_DAMAGE`: no
  replacement.
- `SNPDatabase.from_ybrowse_vcf`: use `SNPDatabase.load` with a YBrowse CSV from
  `yallhap download`. It put every position in GRCh38, whatever the file's build.
- `ISOGGMapper.from_isogg`: no replacement.
- `HaplogroupCall.log_likelihood`: no replacement. yallHap never set it, so it was always
  `None`. Only passing a value to the constructor warns; reading or setting the attribute
  doesn't. It stays an ordinary field, so equality, `repr`, `dataclasses.asdict` and
  `replace` are unchanged for a call made without a value; `replace` on a call made with
  one warns, because it passes the value back to the constructor.
- `HaplogroupClassifier.classify_batch(threads=)` (Decision 13): its default is now
  `None`, and passing any value warns, 1 included, since 3.0 removes the argument. The
  samples are classified one after another whatever the value. Classifying holds the GIL,
  so threads were slower: 4 took 46.95 s against 39.9 s for 1. The calls and their order
  are the same. With threads above 1, a sample that fails used to raise only after the
  samples after it had been classified too; now, as with 1, it raises at that sample and
  the samples after it are not classified. `yallhap batch --threads` is unchanged.
- `yallhap.scoring.score_variant_with_ad(is_ancient=, damage_rate=)`: both now default to
  `None`, which means `False` and 0.1 as before, and passing any value warns, the old
  defaults included. The score is computed as before. The Bayesian engine models damage
  itself with `HaplogroupClassifier(bayesian=True, ancient_mode=True)`, and passes neither.
- `VariantScore.quality_factor` and `VariantScore.damage_probability`: yallHap never reads
  them. Reading them doesn't warn: equality, `repr`, `dataclasses.asdict` and `replace`
  read every field, so a warning there would reach everyone who uses a `VariantScore`.
- `from yallhap.ancient import *` no longer exports the four `ancient` names above. Import
  them by name (which warns), or see them in `dir(yallhap.ancient)`.

### Removed

- Python 3.10 is no longer supported (end of life October 2026); 2.2.0 needs Python 3.11 or
  later (Decision 29). The minimum-pins CI cell is now 3.11, and the nightly matrix runs
  3.11-3.14.
- `docker/`: a Dockerfile that was never built and had drifted from the package. The README
  points at the biocontainer; until the bioconda recipe merges there is no published 2.x
  container (L5).

### Added

- `docs/validation/downsample_agreement.md`: agreement of down-sampled calls with each
  man's own full-coverage call, on the 2,220 gnomAD v3.1.2 HGDP and 1000 Genomes men,
  down-sampled to 10 to 1,000 sites and to the 1240K sites, for both engines (C5). It
  measures what losing sites costs, not accuracy against an independent truth.
  `scripts/downsample_agreement.py` makes it; the table is generated from
  `results/downsample_agreement/summary.json`.
- Each `docs/validation/<dataset>.md` has a table of agreement with the published labels by
  the Bayesian engine's reported posterior (exact and other-lineage shares with Wilson
  intervals), rendered from `calls.tsv` (G5).
- `yallhap install-skill` installs an agent skill for Claude Code and other agents (N1, N2).

### Changed

- `yallhap.cli` and `yallhap.classifier` are split into smaller modules (I4): the
  `classify` and `batch` commands are in `yallhap.cli_classify` and `yallhap.cli_batch`,
  the result types in `yallhap.call` and the heuristic engine in `yallhap.heuristic`.
  Every public name defined in `yallhap.classifier` and `yallhap.cli` is still importable
  from them, and the private helpers moved with their commands. Behaviour and output
  are unchanged.
- `Variant` is frozen (K13): `read_batch` and `classify_batch` give the men with the same
  call at a site one shared `Variant`, so setting a field now raises
  `dataclasses.FrozenInstanceError`; use `dataclasses.replace` for a changed copy. A
  `Variant` is now hashable, and pickles from earlier versions still load.
- Results pickled by 2.2 name `yallhap.call`, where `HaplogroupCall`, `SNPStats` and
  `QCScores` now live, so they don't load in 2.1 or earlier. Results pickled by earlier
  versions, which name `yallhap.classifier`, still load in 2.2.
- The reference loads faster and in less memory, and `batch --threads` now gets faster
  with more threads instead of slower (F1, F3). The classifier indexes only the SNP names
  the tree uses (about 478,000 of the GRCh38 database's 3.2 million), and the two engines
  share that index. On Linux, `batch`'s workers are started from the process that has
  already loaded the reference, and share it. On macOS and Windows each still loads its
  own. Calls are unchanged. Measured on a GCP `c3-highcpu-44` with the full GRCh38 YBrowse
  file, one run at a time:
  - `classify`: 39.2 s and 2.5 GB, now 33.4 s and 2.1 GB (heuristic); 48.1 s and 2.6 GB,
    now 39.2 s and 2.2 GB (Bayesian).
  - `batch` of 8 files with the heuristic, at 1, 2 and 4 threads: 68.9, 84.0 and 77.1 s,
    now 61.9, 44.8 and 37.3 s. At 4 threads all its processes together peaked at
    10.1 GB, now 6.4 GB.

  Most of the startup is still reading the 3.2-million-row YBrowse file.
- `SNP`, `Variant` and `Node` use slots, which saves memory on the 3.2 million SNPs a
  database holds (F8). They no longer take new attributes or weak references, and have no
  `__dict__`. Pickles made by earlier versions still load, at every protocol (F1).
- `yallhap classify --estimate-contamination` reads the input once: the estimate uses the
  call's own read rather than reading the VCF again or running the BAM pileup a second
  time (about 21 s at 30x). The output is unchanged (I2).

- Exit 11 now means the input is at fault, and every other error exits 99 (Decision 23).
  Each input check raises `yallhap.errors.InputError`, a `ValueError` subclass, so code
  that catches `ValueError` still catches it: a truncated, unindexed or malformed VCF or
  BAM, a sample the VCF doesn't have, the wrong build, or an unusable tree, SNP database,
  bundle or liftover chain (a corrupt gzip chain exited 99 before). A parser's own error (pysam on a malformed record, a SNP
  position that isn't a number) is reported as `InputError` with its message unchanged.
  Before, every `ValueError` exited 11, so one from a bug was reported as bad input; it
  now exits 99, with its traceback under `--debug`.
- A direct `HaplogroupClassifier(tree, db)` now filters as `yallhap classify` does: by
  default depth 10 and GQ 20, or depth 1 and GQ 0 with `ancient_mode=True` (Decision 24).
  It used to default to depth 1 and GQ 20, also in ancient mode; with its own defaults it
  called a different haplogroup in 16 of 48 cases of the option matrix. Pass
  `min_depth=1, min_quality=20` to reproduce older results. This includes
  `yallhap.validation.ValidationRunner`, which builds one with the defaults, so on
  low-depth VCFs it now drops calls below depth 10. The defaults of every entry
  point (the CLI, `yallhap.classify()`, the constructor, the BAM readers and
  `scripts/validate_concordance.py`) now come from one frozen config,
  `yallhap.config.DEFAULTS` (I1).
- `--estimate-contamination` also reports the estimate over the called path's deepest five
  branches (`contamination_deep_rate`, `_ci_low`, `_ci_high`, `_sites`), since sites near the
  root are derived in most contaminants and dilute the whole-path figure; and under `--ancient`
  it uses transversions only, as damage at transitions makes ancestral reads. On the minitree
  fixtures (uniform simulated contamination) the whole-path rate is unchanged (20% contamination
  reads 19.9% for R-L21 and R-M269, before and after) while the sites used under `--ancient` fall
  from 281 to 124 (R-L21) and 256 to 115 (R-M269), so its interval is wider. Real damaged samples
  will move more (B2b).

- Python 3.13 and 3.14 are declared and tested: pysam 0.24 publishes wheels for both (0.23 only for
  3.13; the declared `pysam>=0.22.0` floor has neither, so those versions resolve to a newer
  pysam). The fast lane's newest cell is now 3.14 and the nightly matrix runs 3.11-3.14 (L10).

- `yallhap download --bundle 2026.10` checks the downloaded manifest against a sha256 kept in the
  code and refuses a replaced file (E7).
- VCF input reads faster and in less memory. `classify`, `batch` and `--estimate-contamination` no
  longer build a record for chrY positions the tree never uses (a whole-chrY all-sites VCF held
  every record), and a multi-sample VCF decodes only the sample(s) being classified. Calls are
  unchanged (F9, F6).

- A Bayesian call backs off from the most probable region to the nearest ancestor with a
  region of its own (an observed node, or the root) that has at least 0.9 of the posterior
  on its lineage (its subtree and its ancestors); on the K6b simulation, allowing an
  unobserved intermediate only moved calls from an ancestor of the true node to another
  lineage. `posterior`
  is now the called node's clade posterior: the probability that the sample is that
  haplogroup or one below it. A region (a node and its unobserved descendants) takes the
  prior of every node in it, so at low coverage one damaged or erroneous call could make a
  large sibling clade the most probable region (R-P312's region is 1,298 nodes at 10% of
  sites). In 2.1, on the K6b simulation (250 men per build, 10% of sites, 15% damage),
  `--ancient --bayesian` put 4.0-4.8% of men on another lineage (2% damage: 0.8-1.6%;
  plain `--bayesian` at 15% damage: 20-22%) and was exact for 41-45. In 2.2
  (`results/sim_tier_batch.json`, seed 7) it puts 1-2 of 250 men on another lineage and
  is exact for 42-48; of the rest, 197-205 are called above the true node and 2-4 below it
  (plain `--bayesian` at 15% damage: 13-17 of 250 on another lineage). The --seed
  fix also changed each simulated man's noise, so these are new draws. `alternatives` are
  the most probable regions other than the call (M3).
- `--ancient` floors a Bayesian site's error at 0.01, as 2.1 did at 0.05. With the call
  rule above, a floor of 0.05 left `--ancient --bayesian` short of plain mode's exact calls
  at full coverage; 0.01 keeps it within 2 in 100. A lower floor counts each site for
  more, so a true error well above it does more harm. At full coverage `--ancient
  --bayesian` is exact for 99, 100 and 99 of 100 simulated men (GRCh37, GRCh38, T2T)
  against 100 for plain mode (`results/sim_tier_batch.json`) (M3).
- Genotype quality (GQ) can no longer make a Bayesian site count for more than a call
  without GQ. A site's log-likelihood ratio uses the error max(`--error-rate`,
  10^(-GQ/10)) and the weight a GQ-less call gets, which allelic depth alone sets; a call
  at GQ 3 or below (an error of 0.5 or worse) counts as no evidence. In 2.1, GQ 99 raised
  the weight from 0.5 to about 1, so plain `--bayesian` on a VCF with GQ was
  over-confident whenever the true error was above `--error-rate`: on the K6b calibration
  grid (GRCh38, 25 men per cell) 13 of 216 Bayesian cells put more than 1% of their calls
  at posterior >= 0.99 on another lineage, all with GQ 99 (17 of 806 such calls), and in
  the G2 sweep (one site in 200 called, error 0.002, damage 0.05) plain `--bayesian` with
  GQ 99 put 76 of 200 men on another lineage. VCFs without GQ are unchanged by this rule.
  Because a low GQ now raises a site's error, under `--ancient` a C>T, G>A, T>C or A>G
  site whose error plus `--damage-rate` reaches 1 minus its error would count against the
  call it supports; such a site is no evidence. (In 2.1 the error was at least 0.05, so
  this needed a damage rate of 0.9, which the API refused.)
  In 2.2, on the same grid (`results/simulation/sim_tier_grid_2.2.json`, seed 7, new draws), one call is
  confident and wrong: plain `--bayesian` with GQ 99 at 10% of sites, error 0.005 and 15%
  damage put 1 of its 19 calls at posterior >= 0.99 on another lineage. Over every plain
  GQ 99 cell that is 1 of 849 such calls, and none with `--ancient` or without GQ. The
  grid's gate is now pooled: each Bayesian configuration (plain or `--ancient`, with or
  without GQ) fails when a one-sided binomial test rejects "at most 1% of its calls at
  posterior >= 0.99 on another lineage" at P < 0.05, and a cell fails only with at least 2
  such calls and more than 1% of its confident calls. One call in a 19-call cell failed
  the old per-cell gate on its own. Every grid gate passes. In the G2
  sweep plain `--bayesian` puts 6 of 200 men on another lineage with or without GQ 99
  (`results/simulation/g2_sweep.json`) (M4).
- **Calls change:** heuristic calls go deeper where a long backbone branch used to shut
  out the branches below it. Once such a branch had 3 derived calls it was "fully
  supported" alone, and no candidate below it with 1 or 2 derived calls could be the
  call, so more sites could give a shallower call. On gnomAD men down-sampled to 1,000
  sites, 63.4% of the heuristic's draws stopped on the man's lineage above his major clade,
  against 45.3% at 300, and 36.5% reached the major clade of the man's own full-coverage call,
  against 97.7% for the Bayesian engine (C5's summary before this change, git blob
  `987a961c0334`). Re-run on the same men after it, 90.4% reach it
  (`docs/validation/downsample_agreement.md`). From the tiers' choice the call now walks down into the one child
  whose subtree holds 2 or more derived calls, through branches that have no more
  ancestral calls than derived, and stops when no child or more than one does. It never stops on a single-site branch, so `stopped_above` means what it did, and
  G2's floor applies to the call it ends on. On simulated men down-sampled from a cohort's
  sites, at an error rate of 0.002, heuristic calls at 1,000 sites reach the major clade
  of the man's own full-coverage call for 89.2% of men instead of 27.0% (`--ancient`:
  70.8% instead of 16.1%), with no more calls on another lineage (0.0%, and 0.2% for
  `--ancient`). The costs, in men put on another lineage: in the B6c sweep
  (`results/simulation/b6c_branch_sweep.json`, run ac0384b against 659c3ad) at error rates
  of 0.05 to 0.10, heuristic `--ancient` puts 1 to 4 more of 200 there (10% of sites at
  0.05: 3 to 5; 2% at 0.05: 0 to 4; 10% at 0.10: 4 to 5; 2% at 0.10: 2 to 6) and the plain
  heuristic 2 to 5 more (6 to 9, 0 to 2, 18 to 21, 5 to 10), and also 1 more at 10% of
  sites and error 0.01 (0 to 1) and 5 more of 250 in the damaged non-UDG cell (9 to
  14, 1 of them from the newer YBrowse file). In the full-tree simulation tier, summed over the three builds, the plain heuristic on damaged non-UDG data puts 22
  of 750 men there instead of 16 (`--ancient` none either way), and on UDG-treated data 2
  instead of 1, plain and `--ancient`. Full-coverage calls are unchanged in that tier. Of
  its golden calls 619 change, every one deeper on the lineage of the old call; 2 of them
  leave the simulated man's lineage, both his R-M269 call becoming R-L52 for a man on
  R-PF7590 (T2T, UDG-treated, plain and `--ancient`) (`results/simulation/g11_prototype/`,
  G11).
- **Meaning change:** heuristic `--ancient` no longer counts ancestral calls per branch. It
  tests each branch of a candidate's path and drops the candidate (and everything below) when
  the chance of that many ancestral calls, at the new `--branch-error-rate` (default 0.05),
  is below the new `--branch-p-value` (default 0.001). A flat count of 3 grew with a branch's
  length: at 1% error and full coverage, 284 of 300 simulated men had a backbone branch over
  it and the heuristic gave no call for 144. On the full tree, 120 men at full coverage, the
  new rule keeps 61 exact and no no-calls at 1% error (flat count: 20 exact, 53 no-call), and
  no cell from 0.1% to 10% error has fewer exact calls than the flat count; a few more men
  land off lineage where the flat count gave no call (3 against 2 of 200 at 10% of sites and
  5% error; 4 against 0 at 10%; `results/simulation/b6c_branch_sweep.json`, run at B6c's
  commit). `--max-tolerance` is removed; passing it is an error naming
  `--branch-p-value`, since a count cannot carry over. Python: `branch_p_value` and
  `branch_error_rate` replace `max_tolerance`, and the JSON field `max_tolerance` is now
  `branch_p_value` beside `branch_error_rate`. **Calls change** for heuristic `--ancient` on
  noisy or high-coverage input. Bayesian calls are unchanged (B6c).
- **Meaning change:** heuristic `--ancient` counts a derived T or A at a C>T or G>A site
  when the data show it is not damage, instead of always setting it aside. A call with read
  counts (BAM input, or a VCF whose `AD` lists both the ancestral and derived alleles) is
  decided by its reads alone: it counts when at least two reads show the derived allele and
  none the ancestral, and is set aside otherwise, so a single-read call stays set aside. A
  call without read counts counts when the sample's damage-like rate is below 0.03 by a
  one-sided binomial test at P < 0.01. The rate is taken on the branches with no counted
  derived call and at least one ancestral call that is not a miss. A hit is a derived call
  there set aside for want of read counts; a miss is an ancestral call there, without read
  counts, at a C>T or G>A site. Ancestral calls that damage could have produced
  are still set aside, and `filtered_damage` counts only the calls set aside. The rules were
  chosen on simulations of scratch code; the read rule only in a read-level simulation whose
  errors hit whole sites, so real data with per-read errors are still to check (C5). On the
  K6b simulation (`results/sim_tier_batch.json`, seed 7; its calls carry no read counts, so
  only the sample rule acts there), heuristic `--ancient` at full coverage is exact for as
  many men as the plain heuristic on each build (81, 71 and 69 of 100); with B6c's rule
  alone it was exact for 62 of 120 men against 84 (`results/simulation/b6c_branch_sweep.json`).
  At 10% of sites with 15% damage it puts no man on another lineage (plain heuristic: 6-9
  of 250) and is exact for 23-31 of 250 (plain: 30-37). **Calls change** for
  heuristic `--ancient`, most on BAM input and deep VCFs. Bayesian calls are unchanged (H1b).
- The heuristic's QC ratios are stricter. QC3 looks only at ancestors inside the call's
  major clade, found on the tree (the nearest node at or above the call that is B to T or
  one of the A lineages A00, A0, A1a and A1b1). It used to keep any ancestor whose name
  held the call's first letter, so IJK and HIJK counted for an I call, DE for an E call,
  and the root's name for an R call. Major clades that contain others (F, K and P) don't
  extend it: an R call stops at R. A call at a backbone node above every major clade (BT,
  CT, CF, DE) has no such ancestor, so its QC3 is 1.0. QC1 counts a branch as consistent only when its
  derived calls are at least its ancestral ones; one derived call was enough before. QC1
  picks among candidates and QC3 feeds the support score, so **calls can change** for the
  heuristic, plain and `--ancient`. Measured on popmix-fast at 531aaa2 with this change,
  the K6b batch (seed 7) matches `results/sim_tier_batch.json` as committed then (058d234)
  in every cell and `results/sim_tier_golden.tsv` in every call on all three builds, and passes the 21
  gates (`results/simulation/m2_batch_check.json`). Heuristic grid cells move a few calls
  and their support scores (`results/simulation/sim_tier_grid_2.2.json`, re-run at M2). Bayesian calls are
  unchanged (M2).
- `scripts/score_attainable.py` computes each configuration's attainable node from the sites it
  can use. It reads each man's calls with the configuration's own depth and quality filters and
  uses the branches the classifier counts: `--transversions-only` drops transitions, and under the
  heuristic's `--ancient` a C>T or G>A call counts where its reads or the sample's damage
  estimate vouch for it (H1b). The median number of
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
- The docs and the skill say what the Bayesian posterior is (the called node's clade
  posterior, uncalibrated), how GQ and `--error-rate` enter (no GQ halves each
  log-likelihood ratio, AD-carrying BAMs scale it by about 0.7; GQ sets a site's error, not
  its weight; `--ancient` floors the error at 0.01 and also models damage; AD is only a
  weight), and advise `--bayesian` for very sparse samples. The simulation counts they quote are in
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
- The README is short; the guide, output format and Python API are in `docs/` (D8).
- Ancient-DNA advice: `--ancient --bayesian` unless the libraries are UDG-treated, then
  `--bayesian --min-depth 1`. In a simulation on the real tree (`scripts/simulate_calls.py`,
  `docs/validation/simulation.md`), with 10% of sites called and 15% damage, `--ancient` cut
  wrong-lineage calls from 4 of 80 men to 0 in that run; with 2% of sites called, from 4 to
  1; with 2% damage it put 1 man there against none. It called shallower in every
  condition. The AADR
  benchmark can't settle the question: it scores every configuration against nodes that can
  depend on sites `--ancient` sets aside, and its labels come from a tool that doesn't filter
  damage.
- `scripts/score_attainable.py` scored a call on a sister branch of the label, below the
  deepest node the data can show, as a descendant of that node, so it hid lineage
  departures. Such a call now stays off the lineage. The docs quote lineage departures
  scored against the label (AADR, as of the 2.2.0 re-run: Bayesian 2.6%, heuristic 1.3%), and
  `summary_attainable.json` was re-scored by that re-run.
- `--help` says exit 10 is a file needed while running (such as the T2T chains), and how
  `batch --threads`'s worker processes get the reference data (see the entry on the
  faster load and shared workers).

### Fixed

- The validation download scripts (`scripts/download_{liftover_chains,aadr,yfull_tree,1kg_validation}.py`,
  which ship in the sdist) fetch through `yallhap.download`: a `.part` file moved into place
  when complete, retries and resume, and `https://` throughout (the 1000 Genomes script used
  `http://`). The chain script checks the published sha256 and the YFull script fetches a
  numbered release (B3c).
- A plain `yallhap download` that replaces a file a bundle vouches for (a new YFull tree with
  `--force`, say) renames `BUNDLE.json` to `BUNDLE.json.stale` and says so. It used to leave
  it behind, and every later `classify` then exited 11 on the mismatch (B9).
- `--damage-rate` outside [0, 0.5) is a usage error (exit 2); 2.1 refused it in the API,
  so the CLI stopped with a `ValueError` traceback.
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

### Validation

- The 2.2.0 figures come from YBrowse's SNP file of 2026-12-14 (GRCh38, sha256
  `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, with the GRCh37 and
  T2T files lifted from it) and YFull 14.06.0. YBrowse serves only its current file, so
  neither this file nor bundle 2026.10's of 2026-10-28 can be fetched again; each record
  names the files it read. Against YBrowse's file of 2026-12-11, 9 of the simulation tier's
  2,400 golden calls change (`results/sim_tier_golden.tsv`), all on GRCh37 and T2T: 6 stay
  above the true node at another depth; one exact call (T2T, UDG-treated, man 45,
  `--ancient --bayesian`, R-Y177023) becomes R-L151 above it; and GRCh37's non-UDG man 11
  (R-FT225319) leaves his lineage under both Bayesian configurations, R-FT163872 becoming
  R-Y258183. The same code on the 2026-12-11 file reproduces every golden call.
- The four published validations (`results/`, `docs/validation/`) are re-run with 2.2.0, at
  `bc8cb59` tagged `v2.2.0` locally (C8, C4b; Decision 14), on YBrowse's file of 2026-12-14
  and YFull 14.06.0. The exact 2026-12-14 YBrowse file can't be fetched again (YBrowse
  serves only its current file; the GRCh38 file's sha256 is
  `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, the GRCh37 file
  lifted from it `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`). They
  are tables of agreement with another tool's labels, not accuracy. The same men are scored
  as before (10,993, 1,201, 1,199 and 545). Of the (man, configuration) pairs in the 7
  configurations, the call or its relation to the label changed for 21,527 in AADR, 1,424
  in 1000 Genomes, 1,875 in gnomAD-1000 Genomes and 925 in gnomAD-HGDP. In AADR 13,012 of
  them are an ancestor call at another node, 4,062 went from ancestor to exact, 1,276 from
  ancestor to descendant, 1,118 from exact to descendant and 359 from another lineage to an
  ancestor, and 357 of those 359 are Bayesian configurations. In the two gnomAD files the
  commonest change is ancestor to descendant (1,144 and 546); in 1000 Genomes it is
  descendant to another descendant (546), then ancestor to descendant (355). The heuristic
  got worse on AADR in the rates that cost agreement while its exact matches rose (AADR,
  2.0.0 to 2.2.0):

  | Configuration | Exact | On the label's lineage | Another lineage | No call |
  |---|---|---|---|---|
  | Heuristic | 22.3% to 28.5% | 99.0% to 98.1% | 0.8% to 1.3% | 0.2% to 0.7% |
  | Heuristic, ancient | 15.6% to 26.9% | 99.0% to 97.2% | 0.6% to 1.1% | 0.4% to 1.7% |
  | Heuristic, ancient, transversions only | 11.8% to 17.6% | 98.6% to 96.2% | 0.7% to 0.7% | 0.7% to 3.1% |
  | Bayesian, uniform prior | 36.5% to 36.5% | 97.1% to 97.2% | 2.7% to 2.6% | 0.2% to 0.3% |
  | Bayesian, ancient | 31.9% to 34.1% | 95.6% to 97.0% | 4.1% to 2.7% | 0.2% to 0.3% |
  | Bayesian, ancient, transversions only | 23.1% to 24.9% | 96.2% to 97.3% | 3.2% to 1.8% | 0.7% to 0.9% |

  The new wrong-lineage calls come mostly from G11, the new no-calls from the evidence
  floor (A14b, G2), and the Bayesian `--ancient` configurations improved. The ones that
  cost agreement:
  - **AADR, new no-calls: 506 pairs (317 men).** None went the other way. 422 come from
    the evidence floor on the called path (A14b, G2, `dd0e863`), 78 from its review
    (`c7a686e`), 5 from backing a Bayesian call off until 0.9 of the posterior is on its
    lineage (M3), 1 from M2. By configuration: heuristic `--ancient` transversions only 268,
    heuristic `--ancient` 149, heuristic 51, Bayesian `--ancient` transversions only 23,
    Bayesian `--ancient` 7, Bayesian uniform prior 4, edge-length prior 4. All were on the
    label's lineage before (ancestor 232, exact 140, descendant 75) except 59 that were
    off it. Many were backbone calls (F, CT, BT) that are now no call.
  - **AADR, newly on another lineage than the label's: 178 pairs (94 men), all ancestor
    calls before.** 158 come from G11, which lets the heuristic walk past single-site
    branches (`cc7efa3`). 18 appear between the replayed commits `95f27fb` and `6840b31`
    (M4); M4's damage-site rule can't act on AADR, which has no GQ, and the only change in
    that span that affects data without GQ is the lower `--ancient` Bayesian error floor
    of M3 (`f109718`), so that is the likely cause; the replay did not separate it. 2 appear
    between `0f786a1` and `99014df`, a span that holds H1b's own rule (`b0bff9d`). By configuration: heuristic 66, heuristic
    `--ancient` 65, heuristic `--ancient` transversions only 29, Bayesian `--ancient` 11,
    Bayesian `--ancient` transversions only 7. Examples: R-M269 to R-L51 or R-P312; BT to
    J. Counts come from replaying the 401 men with changed calls at 15 milestone commits
    (2026.10 bundle) and taking the first replayed commit from which each call stays as it
    is now, so each hash ends a span of commits, not a single change. Counting instead the
    first commit that changed the call gives 136 for G11, 15 for the M4 span, 18 for the H1b
    span and 9 for `dd0e863`.
  - **Other datasets:** no new no-call. One pair in each gnomAD file is newly on another
    lineage (heuristic `--ancient`, DE to E-CTS6794: NA19904 and HGDP00929), and 1,000
    Genomes has none; 8 pairs in 1,000 Genomes and 2 in gnomAD-1000 Genomes went from
    another lineage to on it.
  - **Heuristic walk, noisy data.** G11's rule (`walk:2`, Decision 25) walks down into the one
    child whose subtree holds 2 or more derived calls, and stops when no child or more than
    one does. Two derived calls against one are enough: it needs no margin over a sibling
    subtree, so a few scattered single derived calls on noisy data can lead it down the
    wrong subtree. AADR I2656.AG (label R-L2,
    call density 0.33) is called R-Z253, off the label's lineage, by the heuristic and the
    heuristic `--ancient`, while the Bayesian engine calls R-L2 (exact; uniform prior) or
    R-P312 (ancestor; edge-length prior and both `--ancient`). MX299.AG (label G-Z6484, call
    density 0.02) is called IJK, off the lineage, by the heuristic `--ancient`
    transversions only, while the Bayesian engine calls G-Z6484 (exact; both priors) or
    G-Y238 (ancestor; `--ancient`) and P-P226 (off the lineage; `--ancient` transversions
    only). 2.2.0 keeps the rule (Decision 28); a margin rule (G11b) comes after 2.2.
  The full lists are not committed: they are `results/<name>/calls.tsv` against its previous version.

### Known limitations

- A gVCF whose records carry a `<NON_REF>` or `<*>` alternate, as GATK HaplotypeCaller `-ERC`
  writes it, gets no call (haplogroup `NA`, no sites tested), because yallHap drops every
  record whose alternate is not a single base. 2.0.0 does the same. For a GATK gVCF, genotype
  it first with GATK GenotypeGVCFs and `--include-non-variant-sites` (`-all-sites`), then
  classify the result. Without that option, sites where the sample matches the reference are
  left out, and yallHap counts them as missing. Those dropped sites can be derived evidence
  as well as ancestral: GRCh38's chrY is mostly from an R1b man, so for an R1b man the derived
  part is the bigger loss. This comes from the code and a simulated gVCF; GATK's own
  output has not been run through yallHap. 2.2.1 will fix it.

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
