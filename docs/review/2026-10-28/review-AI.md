# yallHap review: AI-built code quality (reviewer AI)

Scope: dead code, docs-vs-code drift, test quality, maintainability. Repo at `d94e484` (tag v1.0.1), working tree unmodified (only pre-existing `M ZENODO_MANIFEST.md`).

Environment: scratchpad venv (`yallhap 1.0.1` editable), refdata in `scratchpad/refdata` (YFull tree, YBrowse GRCh37/38, ISOGG). Synthetic test VCF: `scratchpad/AI/l21.vcf.gz`, built by `scratchpad/AI/mkvcf.py`. It holds every GRCh37 SNP on the root-to-R-L21 path, all derived (GT=1, DP=20, GQ=50, AD=1,19): 37 nodes, 2,269 sites. Mutation harness: `scratchpad/AI/mutate.py`, run against `scratchpad/AI/repo-copy` with `PYTHONDONTWRITEBYTECODE=1`.

Abbreviations: `$Y` = `scratchpad/venv/bin/yallhap`, `$R` = `scratchpad/refdata`.

## Tool results

| Tool | Result |
|---|---|
| `ruff check src tests` (what CI runs) | All checks passed |
| `ruff check .` | **53 errors**, all in `scripts/`. This includes **4 `invalid-syntax`** errors (two scripts cannot be parsed, see F5). The rest: 13 F541, 8 F401, 5 I001, 4 ARG001, 3 UP015, 3 B007, 2 each of SIM102/SIM108/SIM118/SIM115/C420, 1 each of SIM103/C401/F841 |
| `ruff format --check .` | 18 files would be reformatted (scripts). `black --check src tests` passes |
| `mypy src` | `Success: no issues found in 13 source files`. **But** a `# type: ignore` hides a real `attr-defined` error (F1). `warn_unused_ignores` is on, so mypy treats that ignore as "used", which is itself a sign it is hiding something |
| `pytest` | 270 passed, 9 skipped (data-dependent) |
| coverage | **67% total** (project rule is 80%). `classifier.py` 54%, `cli.py` 44%. The core heuristic engine (`_score_haplogroups`, `_find_best_haplogroup`, `_calculate_path_score`, `_calculate_backbone_score`; classifier.py:757-987) and `_classify_bayesian` (638-707) are **0% covered** |
| `vulture src/yallhap --min-confidence 60` | 60 candidates. The confirmed dead ones are listed in F20 |
| mutation testing (19 mutants) | **10 of 19 survived** (F13) |

---

## Findings

### P0: wrong results or broken feature

#### F1. `--estimate-contamination` crashes on every VCF input
- **Severity:** P0
- **Location:** `src/yallhap/cli.py:378`
- **What's wrong:** It calls `classifier._get_variants(input_file, sample)`. That method does not exist; the real one is `_read_variants` (`classifier.py:723`). The `# type: ignore` on the line suppresses mypy's `attr-defined` error. The resulting AttributeError is caught by the blanket `except Exception` and the command exits 99. The CLI tests mock `HaplogroupClassifier` with `MagicMock`, and a MagicMock answers any attribute, so no test can catch this.
- **Evidence:** reviewer-verified. `$Y classify l21.vcf.gz -t $R/yfull_tree.json -s $R/ybrowse_snps_grch37.csv -r grch37 --estimate-contamination` prints `Error: 'HaplogroupClassifier' object has no attribute '_get_variants'`, rc=99.
- **Fix:** Have `classify()` return, or expose, the variants it already read, and pass them to `estimate_contamination_with_snpdb`. Remove the `# type: ignore`. Add a real (unmocked) CLI test that runs the flag on a tiny VCF with AD.

#### F2. `yallhap batch` with the default `--threads 1` returns NA for every sample when given the YBrowse database
- **Severity:** P0
- **Location:** `src/yallhap/cli.py:667`
- **What's wrong:** The sequential path calls `SNPDatabase.from_csv(snp_db)`. `classify` and the parallel batch path use `_load_snp_database()`, which detects the YBrowse GFF format. `from_csv` expects `name,grch37_pos,...` columns. On a real YBrowse file it builds a database with **1 SNP and 0 positions**. Every sample comes back `NA` and the command exits 0. The README batch example (README.md:147-151) and both pipelines (`Snakefile:117`, `modules/yallhap.nf:84`) use the default thread count.
- **Evidence:** reviewer-verified.
  - `SNPDatabase.from_csv(ybrowse_snps_grch37.csv)` gives `len 1, positions {'grch37': 0, ...}`. `from_ybrowse_gff_csv` on the same file gives 301,775 SNPs.
  - `$Y batch l21.vcf.gz l21b.vcf.gz ... -r grch37 -o b1.tsv` returns `NA  0.0000 ...` for both samples, rc=0.
  - The same command with `--threads 2` returns `R-S461`.
- **Fix:** Use `_load_snp_database` (better: move format detection into `SNPDatabase.load()`). Then share one "load resources and build classifier" helper between `classify`, `batch` and `_init_worker`.

#### F3. `classify_batch()` silently ignores `bayesian`, `min_depth`, `min_quality` and AD, so the validation scripts' "Bayesian" results are heuristic results
- **Severity:** P0 (published accuracy claims)
- **Location:** `src/yallhap/classifier.py:346-477`
- **What's wrong:** `classify_batch` re-implements VCF parsing inline:
  - no depth or quality filter;
  - no `allele_depth`;
  - `classify_one` always takes the heuristic path and never calls `_classify_bayesian`.

  A `HaplogroupClassifier(bayesian=True)` therefore gives Bayesian results from `classify()` and heuristic results from `classify_batch()`. These scripts use `classify_batch` for their "Bayesian" arms:
  - `scripts/validate_aadr_stratified.py:254-268`: the source of README/VALIDATION_TESTING "AADR 90.7% Bayesian / 88.3% heuristic".
  - `scripts/run_benchmarks.py:437,443,714,764`: the source of "Bayesian produces identical results to heuristic on modern samples".
  - `scripts/test_coalescent_priors.py:112-119`
  - `scripts/power_analysis_ancient.py:212,234`

  In `validate_aadr_stratified`, the "bayesian_ancient" arm is really heuristic + `ancient_mode` (C>T/G>A filter). The "heuristic_tv" arm is heuristic + transversions-only. The +2.4 pp "Bayesian advantage" is a filter difference, not a model difference. Supporting signs:
  - VALIDATION_TESTING.md:36-37 lists the same 1,367 s runtime for both arms.
  - The reported "Bayesian" mean confidence is 0.962, but the real Bayesian path gives posteriors around 3e-4 (F8).
  - `validate_aadr_stratified.py:251` contains `min_depth = 1 if (ancient_mode and bayesian) else 1`.
- **Evidence:**
  - reviewer-verified for the code path. On `l21.vcf.gz` with `bayesian=True`, `classify()` gives `R-L21 posterior=0.000256 credible_set=[R-L21, R-L21*, R-A5846]`, while `classify_batch()` gives `R-S461 posterior=None credible_set=[] confidence=1.0`.
  - suspected (strongly supported) that the published Bayesian numbers came from this path; I did not re-run AADR.
- **Fix:** Make `classify_batch` reuse the same per-sample pipeline as `classify`: one variant reader (`VCFReader` with a multi-sample mode that returns AD), the same filters, and Bayesian dispatch. Add a test asserting `classify_batch(...)[i] == classify(..., sample=s)` for both modes. Re-run the validation and update README and VALIDATION_TESTING.

#### F4. `prior_type="coalescent"` does nothing in production; the test makes it pass by monkey-patching
- **Severity:** P0 (feature and Zenodo result are invalid). Arguably P1 since it is not exposed in the CLI.
- **Location:** `src/yallhap/bayesian.py:66`, `tests/test_bayesian.py:678-688`
- **What's wrong:** `compute_coalescent_prior` reads `getattr(node, "_snp_count", None)`. `Node` (tree.py:19-39) has no such attribute and nothing sets it, so the function always falls back to uniform. The test injects `tree.get("A")._snp_count = 10` with `# type: ignore`. It then asserts only `prior > 0` and `sum(prior.values()) - 1.0 < 1e-6`, which is missing `abs()` and so is true for any sum below 1. It never asserts A > B. ZENODO_MANIFEST.md:104 publishes `results/coalescent_prior_comparison.json` as a uniform-vs-coalescent comparison. That comparison ran through `classify_batch`, which does not run the Bayesian model at all (F3), so it compared heuristic against heuristic.
- **Evidence:** reviewer-verified. `HaplogroupClassifier(..., bayesian=True, prior_type='coalescent')._bayesian_classifier._prior` has 1 distinct value.
- **Fix:** Use `len(node.snps)` (split on commas) as the edge length, or delete the option. Fix the test to assert the ordering and use `abs()`. Withdraw or regenerate the Zenodo result.

#### F5. Two published validation scripts are syntax errors and cannot run
- **Severity:** P0 (reproducibility claims in ZENODO_MANIFEST and VALIDATION_TESTING)
- **Location:**
  - `scripts/run_benchmarks.py:1195-1196` and `1212-1213`: an `else:` with an unindented body.
  - `scripts/gather_validation_and_comparative_data.py:1491-1492`: same problem.
- **What's wrong:** Both have been broken since `8560407` ("Final updates for 0.2.0"). CI lints only `src/ tests/`, so this was never caught. VALIDATION_TESTING.md and REFERENCE_DATA.md:291 tell readers to run `python scripts/run_benchmarks.py --threads 16`.
- **Evidence:** reviewer-verified. `python scripts/run_benchmarks.py --help` raises `IndentationError: expected an indented block after 'else' statement on line 1195`. `ruff check .` reports the same.
- **Fix:** Re-indent. Add `python -m py_compile scripts/*.py` (or `ruff check scripts`) to CI.

### P1

#### F6. `--max-tolerance` is accepted, documented in `--help`, and ignored
- **Severity:** P1
- **Location:** `src/yallhap/cli.py:221-226`, `cli.py:396`; `classifier.py:20-110`
- **What's wrong:** The value is only echoed into the JSON as `"max_tolerance": 3`. `traverse_with_tolerance()` (pathPhynder-style) has no callers in `src/`; only `tests/test_path_traversal.py` calls it. The help text says "Maximum ancestral calls before stopping traversal in ancient mode", but no such traversal runs. The function's docstring also promises a `stopped_at` key it never returns. It compares each node's own ancestral count to the tolerance, not a cumulative count.
- **Evidence:** reviewer-verified. `grep -rn max_tolerance src` finds only cli.py:269 and :396 plus the function itself.
- **Fix:** Either wire `traverse_with_tolerance` into ancient mode (and test that the call changes), or remove the option, the function and its tests.

#### F7. Heuristic mode stops one level short when the terminal clade has fewer than 5 derived SNPs
- **Severity:** P1 (wrong-specificity results; flag for the algorithm reviewers)
- **Location:** `src/yallhap/classifier.py:892-900`
- **What's wrong:** The tiered `filter_candidates(0.9, 5) or (0.9, 3) or ...` step applies its minimum-derived count to the candidate node's own SNPs. If any deeper ancestor has 5 or more derived SNPs, the first tier succeeds and drops every clean terminal node with 3-4 derived SNPs. These thresholds have no comment, source or test.
- **Evidence:** reviewer-verified. On `l21.vcf.gz` (every path SNP derived, 0 ancestral), the node scores are `R-S461 {derived 5}` and `R-L21 {derived 4}`. Heuristic `classify()` returns **R-S461**, the parent of R-L21. Bayesian returns R-L21.
- **Fix:** Rank by path-level evidence (cumulative derived along the path, penalised by ancestral calls) rather than gating on per-node counts. Add a regression test using a real tree slice.

#### F8. Bayesian mode: "posterior" is about 3e-4 for a perfect sample; QC1-QC4 are all copies of it; SNP stats count database rows
- **Severity:** P1
- **Location:** `src/yallhap/classifier.py:670-705`; `bayesian.py:382-418`
- **What's wrong:**
  1. With a uniform prior over all ~185k nodes, every untested descendant of the true clade gets the same path likelihood. The probability mass spreads over the whole subtree, so `confidence` is about 0.0003 for an ideal sample. CLI users see `confidence: 0.0003`.
  2. `qc1_backbone`, `qc2_terminal`, `qc3_path` and `qc4_posterior` are all set to the posterior, so the README QC table (README.md:387-394) is meaningless in this mode.
  3. `snp_stats` loops over every database row (301,775) instead of informative sites. The output shows `informative_tested=301775, derived=3886, ancestral=880, missing=297009`, while the VCF has 2,269 sites, all derived.
- **Evidence:** reviewer-verified (Python one-liner in the session; output reproduced above).
- **Fix:** Report clade-level posteriors (sum over the subtree) or collapse nodes that have no data. Compute stats over path/informative sites. Either leave QC fields null in Bayesian mode or define them properly.

#### F9. `--transversions-only` and `--damage-rescale` are silently ignored with `--bayesian`
- **Severity:** P1
- **Location:** `src/yallhap/classifier.py:620-721`
- **What's wrong:** `_classify_bayesian` never reads `self.transversions_only` or `self.damage_rescale`. The CLI accepts the combination without a warning. `validate_aadr_stratified.py` defines a "bayesian_tv" arm that therefore cannot differ from "bayesian" except through the F3 path.
- **Evidence:** reviewer-verified. Bayesian results with `{}`, `{transversions_only: True}` and `{damage_rescale: 'aggressive'}` are byte-identical.
- **Fix:** Apply the filters before scoring (one shared pre-filter step), or reject the combination with a `click.UsageError`.

#### F10. Parallel T2T batch returns NA for everything and exits 0
- **Severity:** P1
- **Location:** `src/yallhap/cli.py:76-95`, `687-692`
- **What's wrong:** `_init_worker` never calls `_prepare_t2t_database`, so workers have no T2T positions. The warning says liftover "requires liftover in each worker", implying it happens; it does not. With `--threads 1` the same input fails correctly with a missing-chain error (rc=99).
- **Evidence:** reviewer-verified. `$Y batch ... -r t2t --threads 2` returns NA for both samples, rc=0. `--threads 1` gives `Error: T2T liftover chain files not found`, rc=99.
- **Fix:** Do the liftover in `_init_worker` (shared loader, see F2), or lift once and cache a T2T column to disk.

#### F11. README exit codes are wrong
- **Severity:** P1 (pipelines branch on these)
- **Location:** `README.md:376-385` vs `cli.py:407-413`
- **What's wrong:** The README documents `0 = success (confidence ≥0.95)` and `2 = low confidence`. HEAD `d94e484` removed exit 2: confidence never affects the exit code. `batch` always exits 0, even when every sample is NA, while `classify` exits 1 on NA. Neither behaviour is documented.
- **Evidence:** reviewer-verified (code, plus `test_exit_code_zero_on_low_confidence`).
- **Fix:** Update the table. Decide and document batch semantics, for example exit 1 if any or all samples are NA, or a `--fail-on-na` flag.

#### F12. README CLI reference is stale for every subcommand
- **Severity:** P1
- **Location:** `README.md:396-450`
- **What's wrong:**
  - `classify`:
    - The usage line says `VCF`; the real argument is `INPUT_FILE` (VCF or BAM).
    - `--min-depth [default: 1]`: the real default is 10.
    - `--min-quality` is described as "Minimum base quality"; it is genotype quality (GQ).
    - Ten options are missing from the reference: `--min-base-quality`, `--min-mapping-quality`, `--bayesian`, `--error-rate`, `--damage-rate`, `--estimate-contamination`, `--max-tolerance`, `--isogg`, `--isogg-db`, and BAM input itself. `grep -i bam README.md` returns nothing, so the headline 1.0 feature is undocumented.
  - `batch`: `--bayesian`, `--error-rate` and `--damage-rate` are missing.
  - `download`: the README (lines 84-88) says it downloads 3 files; it downloads 5 (plus 2 ISOGG files).
- **Evidence:** reviewer-verified. Compared `yallhap <cmd> --help` output (session log) with the README.
- **Fix:** Generate the CLI reference from `--help` (a script or a test that diffs the two), and add a BAM section.

#### F13. Core classification logic is effectively untested; 10 of 19 mutants survive
- **Severity:** P1
- **Location:** `tests/conftest.py:19-67`, `tests/test_classifier.py`, `tests/test_cli.py`
- **What's wrong:** `sample_tree_dict` builds a tree through `Tree.from_dict` with **no SNPs on any node**. `_node_to_snp_info` is therefore empty, and every heuristic classification in the suite returns `NA`. "Parallel matches sequential" tests compare NA with NA. No test asserts that `classify()` returns a specific haplogroup; the only `haplogroup == "R-L21"` assertion checks `to_dict()` passthrough. The tree loader for the real YFull nested format (`tree.py:151-190`) is uncovered.
- **Mutation results** (`scratchpad/AI/mutate.py`):

  | Mutant | Outcome |
  |---|---|
  | M1: swap derived/ancestral in `_score_haplogroups` | SURVIVED |
  | M2: no candidates, always NA | SURVIVED |
  | M3: pick the shallowest candidate | SURVIVED |
  | M5: transversions-only filter inverted | SURVIVED |
  | M6: `min_depth` filter inverted | SURVIVED |
  | M10: CLI never uses the GFF loader | SURVIVED |
  | M13: GFF loader stores GRCh37 positions as GRCh38 | SURVIVED |
  | M16: QC3 always 1.0 | SURVIVED |
  | M17: QC1 always 1.0 | SURVIVED |
  | M18: BAM depth filter removed | SURVIVED |
  | M4, M7, M8, M9, M11, M12, M14, M15, M19 | killed |

- **Evidence:** reviewer-verified. Coverage report: classifier.py lines 757-987 missed.
- **Fix:** Add a small real-format fixture: a YFull JSON slice of about 30 nodes with SNP names, a matching 3-row-per-node YBrowse GFF CSV, and VCFs for 4-5 known haplogroups (modern, low-coverage, damaged, discordant). Assert the exact calls for heuristic, Bayesian, batch and BAM paths. Keep `mutate.py`-style checks, or adopt `mutmut` in a nightly job.

#### F14. Placeholder tests named for features they don't test
- **Severity:** P1 (false assurance)
- **Location:** `tests/test_cli.py:63-96`, `tests/test_cli.py:102-136`, `tests/test_classifier.py:267-282`
- **What's wrong:**
  - `test_ancient_mode_levels_option` refers to a nonexistent `--ancient-level`.
  - `test_contamination_flag_exists`, `test_max_tolerance_option` and `test_isogg_*_option_exists` contain "will be added in implementation" comments and only grep `--help`.
  - `test_json_includes_contamination` and `test_json_includes_isogg_haplogroup` assert only that `"haplogroup" in to_dict()`.
  - `test_classify_batch_with_ancient_mode` says "should have fewer derived SNPs" but asserts only `isinstance`.
  - `conftest.py:56` has a stale comment about a semicolon parser fix that does not exist.
- **Evidence:** reviewer-verified (read).
- **Fix:** Replace them with behavioural tests (F1, F6, F13) or delete them.

#### F15. Pipelines are broken out of the box
- **Severity:** P1
- **Location:** `pipelines/snakemake/Snakefile:128-139`, `config.yaml:9-10`, `:21-25`; `pipelines/nextflow/modules/yallhap.nf:12`, `:63`; `README.md:63-66`
- **What's wrong:**
  - Snakemake:
    - The `download_data` rule declares output `data/ybrowse_snps.csv`, but `yallhap download` writes `ybrowse_snps_grch38.csv`/`_grch37.csv`. Snakemake will raise MissingOutputException, and the default `snp_db` in config.yaml points at that missing file.
    - The `min_depth`/`min_quality` settings in config.yaml are never used by the Snakefile.
    - The `classify` exit code 1 on NA fails the whole rule.
    - Every sample is classified twice (once for JSON, once for TSV).
    - The Snakefile header says `License: MIT`, but the project is PolyForm Noncommercial.
  - Nextflow uses `container 'yallhap/yallhap:latest'`; the README says `docker pull trianglegrrl/yallhap`. **Neither image exists on Docker Hub.** Bioconda has 1.0.1, so the matching biocontainer (`quay.io/biocontainers/yallhap`) is the real option.
  - The `YALLHAP_BATCH` comment says "multi-sample VCF", but `yallhap batch` classifies only the first sample of each file.
- **Evidence:**
  - reviewer-verified: Snakemake filenames, the license line and unused config, from reading.
  - reviewer-verified: `curl hub.docker.com/v2/repositories/{trianglegrrl,yallhap}/yallhap/` returns "object not found" for both. The bioconda API reports latest 1.0.1.
  - I did not run snakemake or nextflow.
- **Fix:** Use the real filenames. Wire the config options. Emit JSON and TSV from one run (a `--tsv-out` option or `--format both`). Use the biocontainer. Fix the license header.

#### F16. Published version metadata is inconsistent
- **Severity:** P1 (packaging and citation)
- **Location:** `conda/meta.yaml:2`, `:10`; `docker/Dockerfile:28`; `VALIDATION_TESTING.md:28`, `:316`; `README.md:547-556`
- **What's wrong:**
  - Consistent: `pyproject.toml`, `__init__.py`, `--version` and tag `v1.0.1` (on HEAD) all say 1.0.1.
  - Stale: the conda recipe pins **0.4.0** with the 0.4.0 sha256, and the Docker `LABEL version="0.4.0"`. Bioconda itself is at 1.0.1, so the in-repo recipe is dead weight.
  - VALIDATION_TESTING says its results come from **v0.2.0**.
  - There is no CITATION.cff. The README BibTeX has no version or DOI, although a Zenodo deposit exists.
  - The classifier still says `Development Status :: 4 - Beta`.
- **Evidence:** reviewer-verified (files; PyPI JSON lists 1.0.1).
- **Fix:** Single-source the version (`setuptools-scm` or `dynamic = ["version"]`). Delete `conda/meta.yaml` or point it at the bioconda-recipes PR. Read the Docker label from a build arg. Add CITATION.cff with the Zenodo DOI. Re-date the validation results after re-running them (F3).

### P2

#### F17. README Python API example loads the YBrowse file with the wrong loader
- **Severity:** P2. It is P0 for anyone who copies it; listed separately because F2 has the same root cause.
- **Location:** `README.md:277`
- **What's wrong:** `SNPDatabase.from_csv("data/ybrowse_snps_grch38.csv")` yields an empty database, so `classify()` returns NA.
- **Evidence:** reviewer-verified (F2 measurement).
- **Fix:** Add a `SNPDatabase.load(path)` that auto-detects the format, and use it in the docs.

#### F18. Inconsistent defaults across the three entry points
- **Severity:** P2
- **Location:** `classifier.py:244`, `classifier.py:1021`, `cli.py:190`, `README.md:413`
- **What's wrong:** `min_depth` defaults to 1 in the `HaplogroupClassifier` constructor, 10 in the module-level `classify()`, 10 in the CLI, and 1 in the README. `batch` has no `--min-depth`/`--min-quality` at all. It also lacks `--sample`, `--isogg`, BAM support and the ancient+Bayesian auto-relaxation that `classify` applies (cli.py:285-299). Separately, that auto-relaxation detects "user didn't override" by comparing to the literal default, so an explicit `--min-depth 10` is overridden. Use `ctx.get_parameter_source()` instead.
- **Evidence:** reviewer-verified (read).
- **Fix:** One `ClassifierConfig` dataclass holding the defaults, shared by all three entry points (see Features).

#### F19. Module-level `classify()` docstring lies and the function is half-finished
- **Severity:** P2
- **Location:** `classifier.py:1014-1063`
- **What's wrong:** The docstring says "loads default if None", but the code raises `ValueError("... not yet implemented")`. The function does not expose `transversions_only`, `damage_rescale` or `prior_type`. It is still exported in `__init__.__all__`.
- **Evidence:** reviewer-verified (read).
- **Fix:** Implement it with the shared config, or drop it from the public API.

#### F20. Dead code in `src/`
- **Severity:** P2
- **Evidence:** reviewer-verified (`uvx vulture`, plus `grep -rnw <name> src tests scripts`).
- **What's dead:**
  - **Zero callers anywhere:**
    - `BayesianClassifier._get_leaf_haplogroups` / `_get_all_haplogroups` (bayesian.py:317-327)
    - `BayesianClassifier.__init__(use_haplogroup_prior=...)`, accepted and never read (bayesian.py:253, 273)
    - `ISOGGMapper.from_isogg` (isogg.py:405)
    - `SNPDatabase.from_ybrowse_vcf` (snps.py:102)
    - `VCFReader.iter_variants_at_positions`, `VCFReader.get_variant_at_position`, `read_vcf` (vcf.py:209, 267, 288)
    - `HaplogroupClassifier._node_to_positions` and `_pos_to_snp`. They are built "for backwards compatibility (used by Bayesian classifier)", but nothing reads them (classifier.py:313-325)
    - `_find_best_haplogroup(_variants)`, a "reserved" unused parameter (classifier.py:817)
    - `TYPE_CHECKING: pass` (snps.py:16-17)
    - `SNPStats.filtered_damage`: emitted in JSON, never incremented anywhere, always 0 even in `--ancient` mode (classifier.py:121)
    - `VariantScore.log_likelihood`: computed in scoring.py:194 but never read by bayesian.py (it uses `weight` and `is_derived` only)
  - **Tests-only (production dead):**
    - `traverse_with_tolerance` / `_build_all_paths` (F6)
    - `DamageFilter`, `TransversionOnlyFilter` (ancient.py:110-240)
    - `read_bam_variants` (bam.py:390)
    - `is_contaminated` (contamination.py:126)
    - `ISOGGMapper.to_isogg_from_snps`
    - `QCScores.combined`, `SNPStats.total_called`
    - `Tree.common_ancestor`, `iter_breadth_first`, `version_info`
    - `Variant.is_ambiguous`, `total_allelic_depth`
  - **`validation.py`:** `load_ground_truth`, `compute_metrics` and `ValidationRunner` are used only by scripts and tests. They belong with the scripts, not in the installed package.
- **Fix:** Delete these, or wire them in. The ancient filters and the ad-hoc checks in `_score_haplogroups` duplicate each other.

#### F21. Duplicated logic that has already diverged
- **Severity:** P2
- **Evidence:** reviewer-verified (read). F2, F3 and F9 are all instances of this duplication.
- **Instances:**
  - Result construction (path, defining SNPs, alternatives, `HaplogroupCall`) is copied four times: classifier.py:437-454, 516-537, 597-618, 660-721.
  - VCF record parsing is copied in `classify_batch` (classifier.py:383-425) vs `VCFReader._record_to_variant` (vcf.py:223-265). The copy lost AD, the depth/quality filters and the `"chry"` contig name.
  - The TSV writer is copied in `batch` (cli.py:713-742) vs `_write_result` (cli.py:489-555). The batch copy drops the posterior, credible set, ISOGG and contamination columns.
  - The GQ to P(correct) conversion is copied (scoring.py:96-104 and 163-169).
  - The SNP database is loaded three different ways (cli.py:94, 307, 667).
  - `classify()` opens the VCF twice: once to read variants, once to get the sample name (classifier.py:495-500). The `actual_sample = sample or "unknown"` assignment is dead.
- **Fix:** See Features (pipeline object, single reader, single writer).

#### F22. `compute_all_t2t_positions` re-lifts every SNP from GRCh37, not just the missing ones
- **Severity:** P2
- **Location:** `snps.py:446-451`
- **What's wrong:** It computes `snps_needing_lift`, then calls `lift_to_t2t(grch37_chain, "grch37")`, which iterates over all SNPs. For SNPs that have both positions, the GRCh38-derived T2T position is overwritten, and a duplicate entry is appended to `_by_position_t2t`. The stats double-count. With the GFF loader each SNP has only one reference, so impact is low today. With the simple CSV format (both columns) it is real.
- **Evidence:** reviewer-verified (read); not executed (no chain files).
- **Fix:** Pass the subset into `lift_to_t2t`, and stop mutating SNPs in place (owner's immutability rule).

#### F23. Smaller docs-vs-code drift
- **Severity:** P2
- **Evidence:** reviewer-verified (read or ran).
- **Items:**
  - README.md:262-265 says `aggressive` is an "80% weight reduction"; the code uses 75% (ancient.py:283).
  - README.md:387-394 says QC4 is the "posterior probability from likelihood calculation". In heuristic mode, `qc4_posterior` equals the geometric mean of QC1-QC3 (classifier.py:861); it is not a posterior. "Likelihood-based confidence scores" in Features (README.md:11) is likewise inaccurate for heuristic mode.
  - README `snp_stats` example: the real `derived/ancestral/missing` counts cover only the called node's own defining SNPs (for example `derived 5`), not the whole sample.
  - README JSON shows the path starting at `"ROOT"`. The real root name is `ROOT (Y-Chromosome "Adam")`.
  - README calls Bayesian "Experimental" (line 501) and "Recommended" for ancient DNA (line 209).
  - `contamination.estimate_contamination`'s docstring says `transversions_only` excludes "C>T and G>A". It excludes all transitions.
  - `download --help` says the ISOGG database is "auto-detected". `classify` only looks at `./data/isogg_snps_grch38.txt` relative to the CWD (cli.py:338), so `download -o elsewhere` breaks it. `--isogg-db` without `--isogg` is silently ignored.
  - REFERENCE_DATA.md:70, 180-181 and 261-263 name `data/ybrowse_snps.csv` and `ybrowse_snps_hg19.csv`; the CLI writes `ybrowse_snps_grch38.csv`/`_grch37.csv`.
  - ZENODO_MANIFEST.md:132 and :136 list `scripts/generate_isogg_mismatch_table.py` and `scripts/generate_assets.py`, which do not exist.
  - `--sample` is silently ignored for BAM input.
  - The stderr message prints `Classifying x.bam(BAM)...` with a missing space (cli.py:355).
- **Fix:** Fix each item. A "docs lint" test (F12 fix) covers the CLI parts.

#### F24. Scripts that fail `--help` beyond F5
- **Severity:** P2
- **Location and errors:**
  - `scripts/validate_aadr_stratified.py:406`: argparse help contains a bare `%` ("0-10%"), so `--help` crashes with `ValueError: unsupported format character`.
  - `scripts/calculate_significance.py`: imports `scipy`, which is not in any dependency group.
  - `scripts/validate_isogg_subset.py` and `prep_for_zenodo.py` have no argument parser and run immediately. The first exits on a missing hard-coded `data/validation/...` path.
  - `ruff check scripts` reports 4 `ARG001` unused parameters, for example `validate_isogg_subset.py:81 yfull_hg`.
- **Evidence:** reviewer-verified. Ran `python scripts/<each>.py --help`. 16 of 22 scripts exit 0; the failures are listed above.
- **Fix:** Escape `%%`. Add an `analysis` extra (`scipy`, `matplotlib`, `tqdm`, `rich`, which are currently in `dev`). Give each script argparse. Move scripts into a `yallhap-validation` package or a `validation/` directory with its own CI lint job.

#### F25. File and function size versus the owner's rules
- **Severity:** P2
- **Files over 800 lines:**
  - `classifier.py` (1,063), `cli.py` (898)
  - `tests/test_bam.py` (802), `tests/test_bayesian.py` (894)
  - `scripts/run_benchmarks.py` (1,762), `scripts/gather_validation_and_comparative_data.py` (1,772)
- **Functions over 50 lines in `src/`:**
  - `cli.classify` (172), `cli.batch` (122), `cli.download` (87), `cli._write_result` (83)
  - `classifier.classify_batch` (132), `_find_best_haplogroup` (116), `_classify_bayesian` (102), `classify_from_bam` (80), `traverse_with_tolerance` (71), `_score_haplogroups` (67), `__init__` (61), `classify` (59)
  - `bayesian.compute_branch_likelihood` (102), `BayesianClassifier.__init__` (70), `compute_posteriors` (58), `compute_coalescent_prior` (59)
  - `scoring.score_variant_with_ad` (73), `compute_variant_weight` (51)
  - `bam.pileup_at_position` (66) and `pileup_at_positions` (69), which are near-duplicates
  - `snps._parse_ybrowse_gff_row` (67), `lift_to_t2t` (61); `tree._build_from_yfull_nested` (54); `contamination.estimate_contamination` (59)
- **Scripts:** several `main()` functions run 150-240 lines.
- **Evidence:** reviewer-verified (AST scan in session).
- **Fix:** See Features.

#### F26. CI gaps
- **Severity:** P2
- **Location:** `.github/workflows/ci.yml`
- **What's wrong:**
  - It lints only `src/ tests/`, which is how F5 and F24 got in.
  - There is no coverage threshold (`--cov-fail-under`); the suite sits at 67%.
  - Tests that need reference data are skipped silently.
  - Nothing checks the Docker build, the pipelines' stub runs, or version agreement.
- **Evidence:** reviewer-verified (read).
- **Fix:**
  - Add a `scripts` lint/compile job and `--cov-fail-under=80`.
  - Add a small committed real-format fixture so the integration tests always run.
  - Run `nextflow run -stub` and `snakemake -n` jobs, and a version-consistency check.

---

## Features and structural proposals

1. **Typed config plus one classification pipeline.** Introduce a frozen `ClassifierConfig` dataclass covering reference, filters, ancient mode, transversions, rescale, Bayesian parameters, prior and tolerance, with defaults defined once. `classify`, `classify_batch`, `classify_from_bam`, the CLI and the module-level `classify()` all build from it. Internally there is a single pipeline: `read_variants(source) -> filter(config) -> score(engine) -> build_result()`. The sources are `VCFSource(sample)`, `MultiSampleVCFSource` and `BAMSource`, and the engine is `HeuristicEngine` or `BayesianEngine`. This removes the four copies in F21 and makes F2, F3 and F9 impossible by construction.
2. **A typed result object that owns its extras.** Put `isogg_haplogroup`, `contamination` and `max_tolerance` on `HaplogroupCall` (optional fields, frozen dataclass) instead of the `extra_data` dict in cli.py. Give it `to_dict()` and `to_tsv_row()`/`tsv_header()` so `classify` and `batch` share one writer. Publish a JSON Schema for the output and version it (`"schema_version": 1`).
3. **Split the large modules.**
   - `cli.py` becomes `cli/__init__.py` (group), `cli/classify.py`, `cli/batch.py`, `cli/download.py`, and `cli/resources.py` (tree/DB/T2T/ISOGG loading, shared by workers).
   - `classifier.py` becomes `result.py` (HaplogroupCall, QCScores, SNPStats), `heuristic.py`, `pipeline.py` and `index.py` (position/name indices).
   - Move `validation.py` out of the installed package into `scripts/` or a `yallhap_validation` package.
4. **`SNPDatabase.load(path)`** with format sniffing (GFF CSV, simple CSV, VCF). Delete `cli._load_snp_database`. Cache a pre-parsed DB (pickle or parquet with a hash of the source) so the 450 MB GRCh38 CSV is not re-parsed for every `classify` call or worker.
5. **Expose multi-sample batch in the CLI.** For example, `yallhap batch --multi-sample cohort.vcf.gz [--samples list.txt]` wraps `classify_batch`, once F3 is fixed. Today the 10x-faster path is reachable only from Python, while `batch` handles only the first sample of each file.
6. **`--format both` / `--tsv-out`**, so pipelines don't run `classify` twice, plus an `--fail-on` option (`na|low-confidence|never`) for explicit exit-code policy.
7. **Agent skill for the CLI.** Ship `skills/yallhap/SKILL.md`, matching popmix. It should document:
   - which SNP database and `-r` value to use for each reference;
   - recommended flag sets for modern, low-coverage ancient and BAM inputs;
   - output fields and how to interpret confidence and posterior;
   - exit codes;
   - common failure modes: an empty DB from the wrong loader, T2T chains, and contig naming.

   Generate its option table from `--help` in CI so it cannot drift (this also fixes F12).
8. **Docs generated from code.** A `scripts/gen_cli_docs.py` (or a `sphinx-click`/`mkdocs-click` page) plus a test that fails when the README CLI block differs from `--help`.
9. **Real-format golden fixtures and a mutation job** (see F13). Commit about 100 KB of tree slice, SNP CSV and VCF/BAM files for 5 known haplogroups. Add golden JSON outputs and a `pytest --update-golden` flag. Run `mutmut` nightly on `classifier.py`/`bayesian.py`.
10. **Single-source the version and add CITATION.cff.** Use `setuptools-scm`, have the Docker label come from a build arg, and delete the stale `conda/meta.yaml` (bioconda already has 1.0.1). Add a CITATION.cff with the Zenodo concept DOI, and have the output JSON's `"yallhap_version"` field read it.
11. **Validation as a reproducible workflow.** Turn `scripts/` validation into a Snakemake/Nextflow workflow (or a `yallhap-validate` entry point) that writes the README accuracy tables. The numbers then come from one command at a known version, rather than from hand-edited markdown produced by scripts that no longer parse (F5) or ran the wrong code path (F3).
