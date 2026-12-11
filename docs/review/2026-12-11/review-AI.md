# yallHap 2.2 review: AI-built code quality and tests (reviewer AI)

Repo `/Users/alaina/projects/yallHap-2.2`, branch `2.2-work` at `9166c4f` (2.1.0). No tracked file was changed. Scratch: `/private/tmp/claude-501/s/451346452474/scratchpad/review/AI/`.

Abbreviations: `$R` = repo root; `$S` = the scratch directory above; `PY` = `PYTHONPATH=src .venv/bin/python`.

## Tool results

| Check | Result |
|---|---|
| `pytest -q -rs` | 662 passed, 9 skipped, 1 warning, 8.2 s serial; 3.8 s with `-n 4` |
| coverage (`coverage run --branch`) | **89%** total (was 67% at 1.0.1). Lowest: `vcf.py` 76%, `ancient.py` 77%, `validation.py` 79%, `bam.py` 82%, `snps.py` 82%; `classifier.py` 94%, `cli.py` 92%, `bayesian.py` 90%. Subprocess CLI runs are not counted |
| mutation testing by hand (`$S/mutate.py`, `$S/mutate2.py`, on a `git archive` copy in `$S/copy`) | **34 of 55 mutants survive** (engine 19/33, CLI wiring and helpers 15/22). Lists: `$S/mutants.txt`, `$S/mutants2.txt` |
| `ruff check src tests scripts`, `mypy src` | clean; 4 `# type: ignore` left in `src/` |
| `uvx vulture src/yallhap --min-confidence 60` | 40 candidates; the confirmed dead ones are in AI-10 |
| PYTHONHASHSEED 1-4 × {heuristic, `--bayesian`, `--ancient`} on a noisy VCF | byte-identical JSON (VCF path is deterministic; BAM is not, AI-8) |
| simulation on the minitree fixture (`$S/sim.py`, 309 targets × 3 reps × 6 conditions × 2 engines) | 129 s on the Mac; results in AI-16 |

Coverage by module (statements, branch coverage on):

| module | cover | module | cover | module | cover |
|---|---|---|---|---|---|
| vcf | 76% | tree | 89% | classifier | 94% |
| ancient | 77% | bundle | 89% | eigenstrat | 96% |
| validation | 79% | download | 90% | contamination | 97% |
| bam | 82% | skill_install | 90% | evaluation | 97% |
| snps | 82% | bayesian | 90% | scoring, stats, checksum | 100% |
| liftover | 88% | cli | 92% | isogg | 93% |

Coverage is no longer the problem. Mutation testing shows what it hides: lines that run, with nothing checking their effect.

## Findings

### AI-1. `batch` engine options and most `classify` options can be dropped with the suite still green
- **Severity:** P1 (a 1.0-style P0, e.g. `batch --bayesian` returning heuristic calls, would ship unnoticed). **verified**
- **Location:** `src/yallhap/cli.py:886-898` (`batch` `classifier_config`), `cli.py:459-473` (`classify` constructor call), `cli.py:506-510` (BAM qualities)
- **Evidence:** each mutant replaces one option with its default; full suite run (`$S/mutants2.txt`):
  - `batch`: `ancient`, `transversions_only`, `damage_rescale`, `bayesian`, `prior_type`, `error_rate`, `min_quality`, `max_tolerance`: **8 of 8 survive**.
  - `classify`: `--error-rate`, `--damage-rate`, `--max-tolerance`, `--min-mapping-quality`: survive. `classify --ancient` is caught only by the mocked `tests/test_cli.py:145` (`test_classify_with_ancient_options`, an assertion inside `if result.exit_code == 0:`). `--bayesian` is caught by one test (`TestPriorOption`).
  - `--estimate-contamination` without `--transversions-only` reaching the estimator: survives.
- **TASKS:** K2 (equivalence across entry points). **Partly done**: `classify == classify_batch` in both engines (`tests/test_minitree.py:47`), batch default filters (`tests/test_cli_minitree.py:137`), thread counts. Still missing: CLI `classify` vs `batch` per option, VCF vs BAM, CLI vs `yallhap.classify()`.
- **Fix:** one option matrix test (see the last section): for each option, `classify --format tsv` row == `batch` row == `yallhap.classify()` row, and a sensitivity check that the option changes the output on a VCF built to show it. Better still, I1: one config object built once and passed to every entry point, so there is nothing to wire per command.

### AI-2. The genotype-quality filter, the BAM depth filter and the ancient-mode quality default are untested
- **Severity:** P1. **verified**
- **Location:** `src/yallhap/classifier.py:626` (GQ filter), `classifier.py:457-461` (BAM depth filter), `cli.py:112` (`min_quality = 0` with `--ancient`)
- **Evidence:** `$S/mutants.txt` #12 (GQ check replaced by `if False`), #18 (BAM depth filter removed), #31 (ancient `min_quality` 0 → 5): all survive. The only test that sets a low GQ (`tests/test_api.py:78`) sets `depth=1` with it, so the depth filter alone produces the expected NA. `min_quality` defaults to 20 in the CLI and API and no test can tell whether it is applied.
- **TASKS:** A17 and A15 fixes are only half guarded. K1/K2.
- **Fix:** tests that isolate each filter: DP ok, GQ below threshold → NA, then `--min-quality 0` → call; a BAM with depth below `--min-depth` at the terminal sites → shallower call.

### AI-3. The heuristic's ranking rules are almost unconstrained, because every heuristic test uses a noiseless sample
- **Severity:** P1 (the engine most users run). **verified**
- **Location:** `src/yallhap/classifier.py:733-930` (`_find_best_haplogroup`, `_calculate_path_score`, `_calculate_backbone_score`)
- **Evidence:** surviving mutants (`$S/mutants.txt`): drop lineage support, the **primary** sort key (#6); lineage-support threshold 3 → 1 (#5); drop the `(0.9, 5)` tier (#19); final fallback `>= 0.5` → `>= 0.0` (#20); `BRANCH_SUPPORT_K` 3 → 5 (#3); `BRANCH_MIN_DERIVED_RATIO` 0.9 → 0.5 (#4); QC3 `derived >= ancestral` → `>` (#8); QC1 empty-path 0.5 → 1.0 (#9); confidence cube root → square root (#15); `max_tolerance` `<=` → `<` (#10, `TestMaxTolerance` uses 2 contradictions against tolerances 3 and 1, never at the boundary). `tests/minitree.py:true_calls` makes every path site derived and every other site ancestral, so all candidates are perfectly consistent and the ranking never matters. The magic `>= 3` at `classifier.py:849` is not tied to the `BRANCH_*` constants.
- **TASKS:** K1 (golden fixtures): **done** for real-format inputs (`tests/fixtures/minitree/`, a YFull slice with YBrowse GFF rows; exact calls asserted). K6 (simulation from the tree): **open**; that is what this needs.
- **Fix:** noisy and sparse samples with asserted outcomes (AI-16 gives the numbers a fast slice would assert), plus an exact `support_score`/QC1-3 golden for one hand-worked sample.

### AI-4. Bayesian result details are not pinned
- **Severity:** P2. **verified**
- **Location:** `classifier.py:587`, `bayesian.py:63`, `bayesian.py:141`, `bayesian.py:490`
- **Evidence:** surviving mutants: `alternatives = posteriors[0:5]` (the call listed as its own alternative, #22); credible set `>=` → `>` (#27); edge-length prior zero-length weight → 1.0 (#28); ancient effective error floor 0.05 → 0.001 (#24).
- **TASKS:** none directly; K4.
- **Fix:** a golden JSON for one Bayesian call on the minitree (posterior to 4 dp, `credible_set_95`, `alternative_calls`) and a credible-set test whose cumulative mass hits the threshold exactly.

### AI-5. Placeholder and can't-fail tests are still there
- **Severity:** P2. **verified** (read; `$S/testscan.py` lists them)
- **Location and what each does:**
  - `tests/test_cli.py:58-96`: six tests grep `classify --help`. Four assert `"--x" in output or result.exit_code != 0`, so a crashing `--help` passes. `test_ancient_mode_levels_option` is named for `--ancient-level`, which does not exist. Comments say "This will be added in implementation".
  - `tests/test_cli.py:99-136` (`TestEnhancedJSONOutput`): named for contamination and ISOGG fields, assert only `"sample" in to_dict()`.
  - `tests/test_cli.py:145-196`: mocked classifier; the assertion sits inside `if result.exit_code == 0:`. `test_version_option`/`test_help_option` use `or`.
  - `tests/test_integration.py:17-35`: assert that imported names `is not None`. `:73-95` greps `--help` again.
  - `tests/test_minitree.py:378` `test_cli_passes_tolerance_to_both_commands` checks `--help` text, not that the value is passed (and AI-1 shows it is not checked anywhere).
  - `tests/test_bam.py:702` (`hasattr`), `:792` (help mentions BAM), `:708` `test_classifier_accepts_bam_path` asserts the sample name but not the haplogroup.
  - `tests/test_classifier.py:503-508`: `@pytest.mark.skip` on a body of `pass`.
  - `tests/conftest.py:52-54`: stale comment about semicolon-separated aliases and "fix the parser".
- **TASKS:** K3. **Still holds** except `test_bayesian.py:688`, which now uses `abs()` (fixed).
- **Fix:** delete them; AI-1 and AI-2's tests replace what they pretend to cover.

### AI-6. All 9 skipped tests are dead: none can run as written
- **Severity:** P2. **verified**
- **Evidence** (`pytest -rs`):

  | skip | why it can never run usefully |
  |---|---|
  | `test_classifier.py:505` | unconditional skip of `pass` |
  | `test_integration.py:44` ISOGG in `data/` | duplicates `test_isogg.py:81`; asserts only `len > 50000` |
  | `test_isogg.py:81` | same |
  | `test_integration.py:114` | only checks that AADR files exist; no assertion |
  | `test_integration.py:121` | looks for `data/ybrowse_snps.csv`, a name `download` never writes (`tests/test_pipelines.py:72` asserts it is stale), so it skips even with data; if it ran it asserts nothing |
  | `test_snps.py:254,278,319` | cwd-relative `data/liftover/*.chain`. With the real chains (`$S/cwd/data/liftover` → refdata) all 5 tests of the class pass in 8 s, but they use made-up L21 coordinates and assert `is not None`. `TestT2TCoordinates` (`test_snps.py:342`) already covers the same code with the committed chrY chains and published positions |
  | `test_validation.py:261` | reads `tests/fixtures/1kg_chrY_subset.vcf.gz`; `scripts/download_1kg_validation.py:392` writes it to `--output-dir` (documented `data/validation`), never to `tests/fixtures` |

- **TASKS:** K3/K5. The "9 skip for lack of data" in the brief overstates them: no data would make them useful.
- **Fix:** delete all nine. Put real-data checks in a marked tier that **fails** when its data is missing and is run on purpose (last section).

### AI-7. The old synthetic parallel tests still compare NA with NA
- **Severity:** P2. **verified**
- **Location:** `tests/test_classifier.py:320-498` (`TestParallelBatchProcessing`, `TestClassifyBatch*`), fixture `tests/conftest.py:19-46`
- **Evidence:** `Tree.from_dict(sample_tree_dict)` has 0 nodes with SNPs (checked: `nodes with snps: 0`), so `_node_to_snp_info` is empty and every call is NA. `test_parallel_results_match_sequential` also compares `sorted()` haplogroups, which would hide an ordering bug.
- **TASKS:** K1 note in TASKS.md ("compares NA with NA"). **Still holds for these tests**; the minitree tests (`tests/test_cli_minitree.py:180`) now cover real parallel batches.
- **Fix:** move these onto the minitree fixture or delete them.

### AI-8. BAM Y-contig choice still depends on PYTHONHASHSEED
- **Severity:** P2. **verified**
- **Location:** `src/yallhap/bam.py:66` (`Y_CHROMS` is a set), used at `bam.py:117-121`
- **Evidence:** `for s in 1..8: PYTHONHASHSEED=$s PY -c "...[n for n in BAMReader.Y_CHROMS if n in {'Y','chrY'}][0]"` → `Y chrY Y chrY chrY chrY Y chrY`. `vcf.py:123` was fixed to a tuple; BAM was not. Neither errors when two Y contigs exist.
- **TASKS:** M1. **Fixed for VCF, still holds for BAM.**
- **Fix:** share one ordered tuple; refuse a header with two Y contigs that have reads. Add a subprocess determinism test like eveHap's `tests/test_determinism.py`.

### AI-9. "Same major haplogroup" is still a substring test
- **Severity:** P2. **verified**
- **Location:** `src/yallhap/classifier.py:889`
- **Evidence:** on the real tree, `T-PH196` counts `LT, CT, BT, A0-T` and `ROOT (Y-Chromosome "Adam")` as "same major"; `R-L21` counts ROOT (it contains `R`). Command: `PY -c` over `Tree.from_json(refdata/yfull_tree.json).path_to_root(...)`.
- **TASKS:** M2. **Still holds.** Low impact (QC3 only).

### AI-10. Dead code in `src/`
- **Severity:** P2. **verified** (`vulture` plus `grep -rlw` over `src scripts tests`)
- **Items:** `ancient.DamageFilter`, `ancient.TransversionOnlyFilter` (`ancient.py:110-240`; tests only; these are the 16 uncovered lines); `SNPDatabase.from_ybrowse_vcf` and `_parse_vcf_line` (`snps.py:158-184`, `:323-343`; no caller, no test; would put every position in GRCh38 regardless of build); `BayesianClassifier._get_leaf_haplogroups`, `_get_all_haplogroups` (`bayesian.py:344-354`); `ISOGGMapper.from_isogg` (`isogg.py:409`); `HaplogroupClassifier._node_to_positions` and `_pos_to_snp` (`classifier.py:272-285`; the comment "used by Bayesian classifier" is false, nothing reads them); `HaplogroupCall.log_likelihood` (always `None`, `classifier.py:607` "Could add if needed"); `_find_best_haplogroup`'s unused `_variants` parameter ("Reserved for future") and its 4th return value, discarded by its only caller.
- **TASKS:** D-era F20 in the 2026-10-28 AI review; partly fixed (`traverse_with_tolerance` and `_get_variants` are gone).

### AI-11. Duplicated paths remain where I1/I2 would remove them
- **Severity:** P2. **verified** (read)
- **Instances:**
  - `HaplogroupClassifier.classify` (`classifier.py:421-428`) repeats `_read_variants` (`:630-634`) line for line.
  - Resource loading in three places: `classify` (`cli.py:446-473`), `batch --threads 1` (`cli.py:904-915`), `_init_worker` (`cli.py:119-142`), plus `yallhap.classify()` (`classifier.py:1019-1033`), each building its own constructor call; AI-1 is the cost.
  - `--estimate-contamination` re-reads the input (`cli.py:627-630`): for a BAM the whole pileup runs twice, and the CLI calls the private `_read_variants`.
  - Path and `defining_snps` construction is repeated in `_classify_variants` and `_classify_bayesian` (`classifier.py:519-523`, `:578-584`).
  - ISOGG and contamination results travel in an untyped `extra_data` dict (`cli.py:515-544`); `HaplogroupCall`, `SNPStats`, `QCScores`, `SNP`, `Variant`, `Node` are mutable dataclasses; `lift_to_t2t` mutates SNPs in place (`snps.py:493`) and `_prepare_t2t_database` returns the object it mutated.
  - `docs/python-api.md` and `src/yallhap/skill/references/python-api.md` are two hand-kept paraphrases of the same API.
- **TASKS:** I1 **open**, I2 **open**, I3 **done** (`SNPDatabase.load`, `tests/test_api.py:25`), I5 **partly fixed** (T2T index is rebuilt, `snps.py:507`; lifting twice no longer duplicates, `test_snps.py:375`; in-place mutation remains).

### AI-12. Module and function size
- **Severity:** P2. **verified** (`$S/fnsize.py`)
- **Evidence:** `cli.py` 1,297 lines, `classifier.py` 1,037. 19 functions over 50 lines; largest `cli.classify` 166, `cli.download` 159, `_find_best_haplogroup` 133, `bayesian.compute_branch_likelihood` 112, `cli.batch` 103.
- **TASKS:** I4. **Still holds** (both files grew: 898 → 1,297, 1,063 → 1,037). No guard; eveHap has `tests/test_code_size.py` with an allow-list that may only shrink.

### AI-13. Comments and docstrings that describe other code
- **Severity:** P2. **verified** (read)
- `classifier.py:906-910`: `_calculate_backbone_score` says "For now, return a simplified score based on path depth"; it returns the share of called branches with a derived call.
- `classifier.py:182-187`: class docstring says "a likelihood-based approach"; the default engine counts calls.
- `classifier.py:275`: see AI-10. `classifier.py:741`, `:797-806`, `:838-842`: three restated "Strategy" blocks.
- `cli.py:183-200`: every `ValueError` becomes exit 11 "Invalid input"; a `ValueError` from a bug is reported to the user as bad input (suspected; no example found).

### AI-14. CI does not match what the brief and TASKS ask
- **Severity:** P2. **verified** (read `.github/workflows/ci.yml`)
- No Python 3.13/3.14 (matrix 3.10-3.12; the dev venv is 3.13); no `permissions:` block; actions pinned by tag, not SHA; codecov `file:` (v4 takes `files:`); no coverage floor; tests run serially with coverage; no workflow engine runs (`tests/test_pipelines.py` only greps the workflow files); no Docker build. `tests/test_pipelines.py` (`TestTsvOut.vcf`) uses a class-scoped fixture defined as an instance method; pytest prints `PytestRemovedIn10Warning`, so pytest 10 will break it.
- **TASKS:** K4 **partly done** (89%, no gate, no mutation run). K5: scripts are now linted (done); 3.13/3.14, permissions, SHA pins, Docker, `nextflow -stub`/`snakemake -n`, weekly real-data run: **open**. The sdist test runs only in `release.yml`. L9 **open**.

### AI-15. Missing project files compared with eveHap
- **Severity:** P2. **verified**
- No `AGENTS.md` (deferred by the 2026-12-10 decision). No test tiers: `slow` and `integration` markers are declared in `pyproject.toml:130-133` but used only on dead tests (AI-6). No equivalence, determinism, code-size, truth-simulation or real-data golden tests. eveHap has all of them (`tests/test_equivalence_*.py`, `test_determinism.py`, `test_code_size.py`, `tests/truth/`, `tests/fixtures/golden/`, `tests/test_integration/`, `tests/slow_tests.py` with `durations.json`).

### AI-16. Simulation on the minitree (input for K6 and for reviewer PR)
- **Severity:** information. **verified** (`PYTHONPATH=src:tests PY $S/sim.py $S`, 129 s)
- 309 target nodes with depth > 2, 3 reps each; sites kept with probability `density`, flipped with probability `err`; `min_depth=1`.

  | density | err | heuristic exact | heuristic off-lineage or deeper | Bayesian exact | Bayesian off-lineage or deeper |
  |---|---|---|---|---|---|
  | 1.0 | 0 | 0.76 | 0.00 | 1.00 | 0.00 |
  | 1.0 | 0.02 | 0.71 | 0.00 | 0.98 | 0.01 |
  | 0.3 | 0 | 0.36 | 0.00 | 0.71 | 0.00 |
  | 0.3 | 0.02 | 0.33 | 0.00 | 0.71 | 0.05 |
  | 0.1 | 0 | 0.08 | 0.00 | 0.45 | 0.00 |
  | 0.1 | 0.02 | 0.06 | 0.01 | 0.43 | 0.12 |

- At density 1.0/err 0, every heuristic miss is a 1-site branch (73 of 73; 0 of 236 branches with 2 or more sites), as the A13 decision intends. That is an exact assertion a fast test can make. The Bayesian engine places 12% of 10%-density, 2%-error samples off the true lineage or below it. One example, `$S/noisy.vcf.gz` (truth R-L21, 30% density, 3% error): heuristic R-P312 with support 1.0000, Bayesian R-S461 with posterior 0.9957, ancient R-P297. That fits G5 (over-confident posteriors on sparse data) and belongs to PR's area.

## Earlier AI review items (2026-10-28) at 9166c4f

| Item | Status |
|---|---|
| F1 contamination crash | fixed; real CLI test `tests/test_cli_minitree.py:368` |
| F2 batch NA with YBrowse DB | fixed (`TestBatchLoadsYBrowseDatabase`) |
| F3 `classify_batch` ignores engine/filters | fixed in the library (`test_minitree.py:47`); **the CLI wiring of the same options is unguarded (AI-1)** |
| F4 coalescent prior no-op | fixed (`mutation_count`); zero-length weight unguarded (AI-4) |
| F5/F24 scripts broken | fixed; scripts linted, `test_scripts.py` runs `--help` |
| F6 `--max-tolerance` ignored | wired in (`classifier.py:786`); CLI passing unguarded (AI-1), boundary untested (AI-3) |
| F7 heuristic stops short | fixed (A13); 1-site branches deliberately not called |
| F9 TV-only/rescale ignored with Bayesian | fixed (`TestSiteFiltersApplyToBayesian`); rescale boundary unguarded |
| F10 parallel T2T NA | fixed (`TestWorkerPreparesT2T`, mocked) |
| F11/F12/F23 docs drift | largely fixed: `tests/test_docs.py` diffs `docs/cli.md` against `--help`, `test_documented_commands.py` runs every documented command |
| F13 core untested | coverage fixed; behaviour still weakly pinned (AI-3, 34/55 mutants survive) |
| F14 placeholder tests | **still there** (AI-5) |
| F18/F19 defaults, module `classify()` | fixed: `yallhap.classify()` uses CLI defaults, test `test_api.py:65` |
| F20 dead code | partly (AI-10) |
| F21 duplication | partly (AI-11) |
| F25 size | worse (AI-12) |
| F26 CI | partly (AI-14) |

## Tests, CI and verification

What the fast suite does not catch today: a CLI option that never reaches the engine (AI-1), any filter but depth (AI-2), any change to how the heuristic ranks imperfect evidence (AI-3), Bayesian output details (AI-4), VCF vs BAM disagreement, BAM contig nondeterminism (AI-8), workflow engines failing on the real files, and any regression on real data.

**Fast tier (every push; target under 15 s serial, under 6 s with `-n 4`):**

1. **Option matrix** (`tests/test_equivalence_options.py`, ~1.5 s). For each of `--ancient`, `--transversions-only`, `--damage-rescale moderate`, `--bayesian`, `--prior edge-length`, `--error-rate 0.01`, `--damage-rate 0.3`, `--min-quality 30`, `--min-depth 5`, `--max-tolerance 1`, on three minitree VCFs: `classify --format tsv` row == `batch` row (threads 1 and 2) == `yallhap.classify()` row. Add a sensitivity row per option: a VCF built so the option changes the call or posterior. Kills all of `$S/mutants2.txt` #0-#14.
2. **Filter boundaries** (~0.3 s): GQ alone below/at/above `--min-quality`; DP at `--min-depth`; BAM depth; `max_tolerance` equal to the contradiction count; credible-set mass exactly at 0.95; damage-rescale at the threshold. Kills #10, #12, #17, #18, #27, #31.
3. **VCF ≡ BAM** (~0.5 s): write a BAM from the same simulated sample with pysam (reads at each site), assert the same JSON but provenance. Include a header with both `Y` and `chrY`.
4. **Golden numbers** (~0.2 s): one heuristic sample with a hand-worked `support_score` and QC1-3, one Bayesian sample with posterior, credible set and alternatives (top call excluded). Kills #15, #22, #28.
5. **Simulation slice** (~3 s): 40 minitree targets × density {1.0, 0.3} × err {0, 0.02}, fixed seed. Assert heuristic exact = 100% on branches with 2 or more sites at density 1/err 0; off-lineage = 0 at err 0 for both engines; Bayesian exact = 100% at density 1/err 0; at 0.3/0.02 rates no worse than recorded floors. Kills #3-#9, #19, #20.
6. **Hygiene** (~0.2 s): code-size test with a shrinking allow-list and frozen-dataclass check (eveHap `test_code_size.py`); delete AI-5/AI-6/AI-7 tests (about 30 tests, no loss).
7. **Determinism** (~2 s, subprocesses): the same VCF and BAM under 4 PYTHONHASHSEEDs give byte-identical JSON.

CI changes, all cheap: Python 3.10-3.14 matrix, `pytest -n auto`, `--cov-fail-under=88` (current 89%), `permissions: contents: read`, SHA-pinned actions, codecov `files:`, fix the pytest 10 fixture warning, run the sdist test on pull requests, not only on release.

**Slow tier (per merge batch, on the 44-core VM; mark `slow`/`integration`, and fail, not skip, when data is missing):**

1. **Full-tree simulation** (K6): 20,000 samples across the real YFull tree × density {1.0, 0.3, 0.1, 0.03} × error {0, 0.01, 0.03} × damage {off, on} × both engines, with `$S/sim.py` as the starting point. Report exact / under-call / over-call / off-lineage per cell. Compare base and branch row by row ("N calls, M differ"), as eveHap's `AGENTS.md` asks. Estimate 15-40 min on 40 workers; PD has per-sample timings.
2. **Real-data golden**: 1000 Genomes Phase 3 chrY (public) on GRCh37, plus GRCh38 and T2T via the committed lift; assert published calls (README already quotes HG00096). AADR v66.p1 re-run diffed against the recorded table in `results/`. Estimate 10-20 min.
3. **Mutation run**: mutmut on `classifier.py`, `bayesian.py` and the CLI wiring in `cli.py`, with `pytest -x -n 4` per mutant (4-8 s each here). About 400 mutants × 6 s / 10 parallel ≈ 4-5 min. Report the survivor count; fail if it rises.
4. **Workflows** (L9): `nextflow run -stub` and `snakemake -n`, then one real run of each on the minitree data. About 3 min.

**Release-only:** wheel install and smoke test on Linux and macOS (exists in `release.yml`), Docker build plus `yallhap classify` on the minitree data, the full slow tier on the release commit, and the T2T run with the real chains (the 3 skipped liftover tests, rewritten with published positions, or deleted).
