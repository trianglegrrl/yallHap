# Review PR: statistics and the honesty of the claims (2.2 pass)

Reviewer: PR (statistical genetics). Repo: `/Users/alaina/projects/yallHap-2.2` @ 9166c4f (2.1.0). No tracked file modified.

Scratch: `/private/tmp/claude-501/s/451346452474/scratchpad/review/PR/`
- `calib.py`: reliability of the published Bayesian posteriors against the labels, from `results/*/calls.tsv`.
- `root.py`: a few derived calls on the real tree (GRCh37, bundle refdata), both engines.
- `sim.py`, `analyse.py`, `sim_1[1-4].tsv` (no GQ) and `gq_2[1-4].tsv` (GQ 99; densities 20/5/1 %, errors 1/3 %): simulation from the real tree (384,797 single-owner sites, 42,093 nodes with sites), truth drawn uniformly from those nodes, density 100/20/5/2/1/0.5 %, symmetric error 0/1/3 %, 80 men per cell, both engines, scored against the attainable truth (deepest node on the true path with a called site). Same caveat as in October: genotypes come from the tree itself, so this is the best case.

Run: `cd <scratch>/PR && /Users/alaina/projects/yallHap-2.2/.venv/bin/python root.py` (about 40 s, mostly loading), `python3 calib.py /Users/alaina/projects/yallHap-2.2/results/aadr_v66p1/calls.tsv`, `python3 analyse.py`.

## What changed since October

Most of the October PR findings are fixed, and I checked each against the code at 9166c4f:

| Oct item | TASKS | Status at 9166c4f |
|---|---|---|
| P0-1 `classify_batch` never ran Bayesian | A2 | Fixed: `classify_batch` → `_classify_variants` (`classifier.py:350-351`); equivalence test in both modes (`tests/test_minitree.py:51`). |
| P0-2 no-calls counted as ancestral | A3 | Fixed: `bayesian.py:165-168` skips `None` and third alleles; tests `test_bayesian.py:161,174`. |
| P0-3 coalescent prior a no-op | A10 | Fixed: edge length from `Node.mutation_count` (`bayesian.py:63`); real-slice test `test_minitree.py:170`. |
| P0-4 heuristic "confidence" labelled a posterior | G1 | Fixed in naming: `confidence_type = support_score` (`classifier.py:41-44`); docs say it is not a probability. Still 1.0 on one site (PR-3). |
| P0-5 headline numbers inconsistent | C3 | Superseded: tables are rendered from `results/*/summary.json`; I re-rendered all four and they are byte-identical to `docs/validation/*.md`. New provenance problem in PR-4. |
| P1-1 first-letter metric | C4 | Fixed in `yallhap.evaluation` (tree relation, Wilson CIs). The attainable-node re-scoring added since has a flaw (PR-1). `validate_isogg.py` and `power_analysis_ancient.py` still use prefix / first-letter metrics (PR-12). |
| P1-2 concordance, not accuracy | C5 | Wording fixed everywhere I looked. The independent evaluation (down-sampled high coverage) is still missing (PR-6, tests section). |
| P1-3 wrong significance test | C6 | Fixed: exact McNemar from per-man outcomes, Holm (`stats.py:21-50`, both correct). No CI on paired differences (PR-11). |
| P1-4 posteriors diluted over `*` twins, uncalibrated | A14, G3, G5 | Dilution fixed by collapsing unobserved nodes into their nearest observed ancestor (`bayesian.py:430-467`). Calibration, clade posteriors and the tempered likelihood still open (PR-2, PR-6, PR-7, PR-8). |
| P1-5 heuristic under-resolves | A13 | Fixed for dense data: noiseless full-density exact-node recovery is 79 % (was 32 %). |
| P1-6 no weak-call signal | G2 | Open: no `call_status`, no warnings (`grep call_status src` is empty). PR-2, PR-3. |
| P1-7 validated config ≠ CLI default | C7 | Partly: docs now say `--min-depth 1` for AADR; modern and `--ancient` still differ (PR-9). |
| P2-1 ISOGG 96.3 % prefix metric | C10 | Open, still published (PR-5). |
| P2-2 "power analysis" | C11 | Open; script unchanged, not published (PR-12). |
| P2-3 statistical tests | K6 | Partly: no-call, synonym, prior and equivalence tests exist; no simulation/property tier. |
| P2-4 QC3 substring match | — | Open: `classifier.py:889` `major in ancestor`. |

---

## Findings

### PR-1. "Left the label's lineage" scored against the attainable node hides most Bayesian lineage departures
- **Severity:** P1. **Evidence:** verified (arithmetic forced by the scoring rule; counts from the committed JSON).
- **Where:** `scripts/score_attainable.py:93` scores `score(tree, attainable, call)`; `src/yallhap/evaluation.py:87-107`. Quoted in `docs/guide.md:175-181` (column "Left the label's lineage"), `docs/guide.md:299`, `src/yallhap/skill/SKILL.md:67`, `src/yallhap/skill/references/ancient-dna.md:33-37`.
- **What's wrong:** the attainable node A is an ancestor of the label L. A call in a sister subtree of L *below A* is incompatible with L but is a descendant of A, so it is scored "descendant" ("called below it", on lineage). It cannot move anywhere else: a call compatible with L is compatible with A, so every drop in "incompatible" between the two scorings is a lineage departure re-filed as "descendant". From `results/aadr_v66p1/summary.json` and `summary_attainable.json`:

  | Config | Incompatible vs label | vs attainable | Re-filed as "descendant" |
  |---|---:|---:|---:|
  | heuristic | 86 (0.8 %) | 74 (0.7 %) | 12 |
  | heuristic, ancient | 69 | 61 | 8 |
  | Bayesian, uniform | 297 (2.7 %) | 168 (1.5 %) | 129 |
  | Bayesian, edge-length | 291 | 167 | 124 |
  | Bayesian, ancient | 456 (4.1 %) | 223 (2.0 %) | 233 |
  | Bayesian, ancient, tv | 350 | 228 | 122 |

  So the guide's "`--bayesian` left the label's lineage 1.5 %" is 2.7 %, and "`--ancient --bayesian` 2.0 %" is 4.1 %. The skill's "most conservative" row (0.7 % vs 1.5 %) understates the gap (0.8 % vs 2.7 %). The README table uses the label-based numbers, so README and guide disagree for the same run.
- **Fix:** in `score_attainable.py`, a call incompatible with the label stays incompatible; "descendant of attainable" only for calls compatible with the label. Add a unit test with a sister-of-label call under A. Re-render; no re-run needed.
- **TASKS:** follow-up to C4 (fixed) and C1.

### PR-2. One or two derived calls give a Bayesian `ROOT` call at posterior ~0.99, and the call flips on whether the VCF has GQ
- **Severity:** P1. **Evidence:** verified (`root.py`).
- **Where:** `bayesian.py:430-451` (every unobserved node's mass goes to its nearest observed ancestor, so all of the tree outside the observed branches lands on `ROOT`); `classifier.py:561-566` (the NA guard only covers zero derived calls); `scoring.py:104,169` (no GQ → weight 0.5); `bayesian.py:174`.
- **What's wrong:** with a uniform prior over 69,676 nodes, two derived calls on a leaf branch and nothing else give the leaf a log-LR of 2 × 0.5 × 6.9 = 6.9 against ~69,000 nodes of prior mass on `ROOT`'s class:
  ```
  1 derived at R-FT281897          bayes     ROOT (Y-Chromosome "Adam")  posterior conf=0.9995 cs95=1
  2 derived at R-FT281897          bayes     ROOT (Y-Chromosome "Adam")  posterior conf=0.9860 cs95=1
  2 derived at R-FT281897, GQ 99   bayes     R-FT281897                  posterior conf=0.9339 cs95=2
  2 derived at R-FT281897, GQ 99   bayes_anc ROOT (Y-Chromosome "Adam")  posterior conf=0.9959 cs95=1
  ```
  The same two sites give `ROOT` at 0.986 without GQ and the leaf at 0.934 with GQ 99. `ROOT` exits 0 and `batch` marks it `ok` (`cli.py:561,979`). The posterior on `ROOT` is "the sample is somewhere the data does not reach", reported as a 99 % call. The published AADR run has 28 such calls (26 in Bayesian ancient transversions-only), each scored "ancestor", i.e. on lineage. The CHANGELOG says the ROOT-at-1.0 bug is fixed; it is fixed only for zero derived calls.
- **Fix:** treat a call whose representative is the root (or any node above the first branch with a derived call) as `NA`/`low_evidence`, and report it via G2. Longer term, G3 clade posteriors along the path make this case explicit (P(in R) high, P(in leaf) low). Decide whether the GQ-absent 0.5 weight should exist at all (PR-7).
- **TASKS:** A14 (partly fixed), G2, G3 open.

### PR-3. The heuristic still calls a leaf on one derived site at support_score 1.0
- **Severity:** P1. **Evidence:** verified (`root.py`).
- **Where:** `classifier.py:827-836`, the final `or candidates` fallback.
- **What's wrong:** the A13 decision says "A 1-SNP branch is never called on its own evidence". With one derived call on R-FT281897 and nothing else called, the heuristic returns `R-FT281897`, support_score 1.0000, path_derived 1, exit 0. `tests/test_minitree.py:117` only checks the case where the whole path is called. A single sequencing error on an otherwise uncalled sample becomes a terminal call with the maximum score.
- **Fix:** G2's minimum-evidence policy: below `--min-path-derived` (e.g. 3) return NA or the deepest node that meets it, with `call_status=low_evidence`. Test the sparse case.
- **TASKS:** A13 (decision not fully met), G2.

### PR-4. Three of the four published datasets were run on pre-release code and are labelled "yallHap 1.0.1"
- **Severity:** P1. **Evidence:** verified (provenance in the JSON; `git log`).
- **Where:** `results/1kg_phase3/summary.json` (`yallhap_version 1.0.1`, `f0761ae`), `results/gnomad_v312_{1kg,hgdp}/summary.json` (`1.0.1`, `c16de5c`); rendered at the top of each `docs/validation/*.md`. `VALIDATION_TESTING.md:150-154`.
- **What's wrong:** "yallHap 1.0.1" is the version whose numbers were withdrawn (the dev branch had not bumped the version). After those commits, `912feae` and `4135d61` changed Bayesian calls (ROOT→NA), `3b8d415` changed result fields. VALIDATION_TESTING says a 1kG re-run at 2.0.0 gave identical calls, but no artifact records it, and gnomAD was not re-run. The claim is plausible (no No-call rows exist in those tables), not demonstrated.
- **Fix:** re-run 1kG and both gnomAD sets at the release commit on the VM (about 40 min, see tests section) and commit the JSON; or commit the 2.0.0 1kG re-run's `calls.tsv` diff. Make `validate_concordance.py` refuse to run on a dirty tree or a version string that doesn't match the tag.
- **TASKS:** C1 (done for AADR only), C8.

### PR-5. VALIDATION_TESTING.md still publishes withdrawn-class claims and broken commands
- **Severity:** P1. **Evidence:** verified.
- **Where and what:**
  - `VALIDATION_TESTING.md:246`: "yallHap Bayesian mode matches ground truth in 4/9 samples vs 1/9 for heuristic". It comes from `gather_validation_and_comparative_data.py`, which used `classify_batch`, so both arms were the heuristic (October P0-1). The Decisions section withdraws every such number. Best case exact McNemar p = 0.25 anyway.
  - `:248-283`: the ISOGG 96.3 % "compatible" (prefix match either way, post-hoc ≥4 % cut) and its "Key Insight". `scripts/validate_isogg.py:141-168` is unchanged. The note at `:57` that it "predates these runs" does not stop it being quoted.
  - `:393-411`: "Low accuracy on ancient samples: use Bayesian ancient mode for best results". The AADR tables say the opposite: `--ancient` lowers attainable exact (69.8 → 62.2 %) and raises other-lineage (2.7 → 4.1 %).
  - `:299`, `:410`: `yallhap classify --vcf ...` exits 2 (`Error: No such option '--vcf'`).
  - `:343-351`: density is described as "called_variants / total_variants_in_VCF" cached in `data/ancient/aadr_variant_density.json`; `validate_concordance.call_density` computes it per run and never reads that file.
- **Fix:** delete the tool-comparison findings and the ISOGG table (or re-run C10 with tree relations), replace the troubleshooting advice with the guide's, fix the commands, and add VALIDATION_TESTING.md to the documented-commands test.
- **TASKS:** C1, C10, D-series docs.

### PR-6. The posteriors are uncalibrated in both directions, and no shipped artefact measures it
- **Severity:** P1. **Evidence:** verified on simulation (best case: genotypes from the tree) and on the published AADR calls (labels as truth).
- **Simulation** (`analyse.py`; 80 men per cell; scored against the attainable truth, so both "descendant" and "incompatible" are wrong calls). Without GQ, as on 1kG and AADR (`sim_1*.tsv`, 2,880 Bayesian calls), and with GQ 99 on calls that still carry 1-3 % error that GQ does not describe (`gq_2*.tsv`, 480 calls: reference bias, recurrent or mis-placed tree SNPs, contamination, damage):

  | Bayesian posterior bin | no GQ: n | mean | P(exact) | P(incompatible) | GQ 99: n | mean | P(exact) | P(incompatible) |
  |---|---:|---:|---:|---:|---:|---:|---:|---:|
  | < 0.5 | 63 | 0.44 | 0.38 | 0.10 | 45 | 0.35 | 0.33 | 0.27 |
  | 0.5-0.8 | 313 | 0.66 | 0.67 | 0.03 | 79 | 0.64 | 0.35 | 0.15 |
  | 0.8-0.9 | 187 | 0.85 | 0.79 | 0.005 | 25 | 0.85 | 0.44 | 0.04 |
  | 0.9-0.95 | 184 | 0.93 | 0.86 | 0 | 17 | 0.93 | 0.77 | 0 |
  | 0.95-0.99 | 350 | 0.97 | 0.96 | 0 | 45 | 0.98 | 0.84 | 0.02 |
  | ≥ 0.99 | 343 | 1.00 | 1.00 | 0 | 269 | 1.00 | 0.97 | 0.004 |

  Per cell, GQ 99: at 1 % density and 3 % error the Bayesian call is exact for 51 %, below the truth's attainable node for 33 % and on another lineage for 12 %, at mean posterior 0.66. Without GQ the same cell is 76 / 5 / 1 % at 0.76. So the posteriors are roughly calibrated on GQ-less input *because* of the arbitrary 0.5 weight (PR-7), and over-confident whenever GQ overstates the calls' accuracy; that is the realistic aDNA and low-coverage case. At full density they are slightly under-confident (100 % exact at mean 0.985). The heuristic's support_score has mean ≥ 0.988 in every cell while its exact rate runs from 80 % (full density) to 1 % (1 % density); at 0.5 % density and 3 % error, 3 % of its calls with support ≥ 0.99 are on another lineage. Its calls are almost always ancestors of the truth (conservative), which the score does not say.
- **Published AADR calls** (`calib.py`, labels as truth, so label error inflates "incompatible" by up to the heuristic's 0.8 %):

  | Bayesian uniform, posterior bin | n | mean posterior | other lineage [95 % Wilson] |
  |---|---:|---:|---:|
  | 0.95-0.99 | 4,085 | 0.975 | 2.0 % [1.6-2.5] |
  | 0.99-0.999 | 2,568 | 0.995 | 1.4 % [1.0-1.9] |
  | ≥ 0.999 | 969 | 1.000 | 0.9 % [0.5-1.8] |

  At posterior ≥ 0.999, a call on another lineage should be ≤ 0.1 %; it is 9× that, though label noise of the heuristic's size would explain most of it. Bayesian ancient at 0.5-0.8 posterior: 5.3 % other lineage. The data to publish a reliability table already exists in `calls.tsv`; it is not rendered.
- **Fix:** G5 harness (tests section); render a reliability table per dataset from `calls.tsv` now (cost: nothing); expose `calibrated_confidence` only after the harness exists.
- **TASKS:** G5, K6 open.

### PR-7. The Bayesian likelihood is a tempered pseudo-likelihood whose temperature depends on which FORMAT fields the VCF has
- **Severity:** P2. **Evidence:** verified (code; PR-2 output).
- **Where:** `scoring.py:96-128` (no GQ → 0.5; AD-only → √(0.5·support·0.999)), `scoring.py:186-189` (`(support/0.7)^2`), `bayesian.py:174` (floor 0.1).
- **What's wrong:** each site's log-LR is multiplied by a weight, so a missing GQ halves every site: `--error-rate 0.001` behaves like ~3 % per-site error on 1kG/AADR (no GQ) and like 0.1 % on gnomAD (GQ 99). Posteriors are not comparable across inputs, and `docs/output.md:134` ("posterior probability ... given the calls, the error and damage rates and the prior") overstates what is computed. Unchanged from October P1-4.
- **Consequence:** PR-6. On GQ-less input the halving happens to make the posteriors roughly calibrated; with GQ present and errors GQ doesn't describe they are over-confident.
- **Fix:** use the weight only through a per-site error, e.g. `e_site = max(e, 10^(-GQ/10))`, with `e` alone when GQ is absent; document the remaining approximations.

### PR-8. What the posterior is a posterior of is not documented
- **Severity:** P2. **Evidence:** verified (code).
- **Where:** `bayesian.py:430-448`; `docs/output.md:134`, `src/yallhap/skill/references/reading-output.md:30`.
- **What's wrong:** the reported posterior of X is the mass of X plus every node below X whose branch has no call (its "unobserved region"). It is neither P(haplogroup = X) nor the clade posterior P(sample ∈ subtree(X)). `credible_set_95` is a flat list of these regions. Readers will take 0.95 on `R-L21` as "95 % R-L21 or below".
- **Fix:** document it in one sentence now; G3 adds clade posteriors along the path.
- **TASKS:** G3.

### PR-9. The validated configurations are still not the CLI's
- **Severity:** P2. **Evidence:** verified (code); effect size suspected small.
- **Where:** `scripts/validate_concordance.py:105-112,123`: every configuration reads with the first one's filters, `min_depth=1`, `min_quality=20` (constructor default, `classifier.py:196`). CLI: `classify` defaults to min-depth 10; `--ancient` sets min-quality 0.
- **What's wrong:** gnomAD (DP, GQ present) supports the guide's "Modern: no flags" row, but was run at min-depth 1. Every "ancient" row ran at min-quality 20, not the 0 that `--ancient` gives. No effect on AADR and 1kG (no DP/GQ).
- **Fix:** run each configuration with the options the CLI would use, record them per configuration in `summary.json`.
- **TASKS:** C7 still holds in part.

### PR-10. Smaller honesty issues in the published text
- **Severity:** P2. **Evidence:** verified.
- README:96-97: "Below about 4 % ... every configuration leaves the label's lineage more often (2-8 %)". For the Bayesian engine it is not a low-density effect: 3.5-3.6 % at 4-25 %, and Bayesian ancient 4.0 % at 50-100 % (`docs/validation/aadr_v66p1.md`, "Other lineage by share").
- `VALIDATION_TESTING.md`: "Bayesian ancient mode gives the uniform prior's calls" on gnomAD 1kG men: 1 discordant man; say "all but one".
- `src/yallhap/skill/SKILL.md:65`: "Modern, want a probability → `--bayesian`" with no word that it is uncalibrated in that row.
- Rendered "Short by" column (`render_validation.py:124-133`) shows negative numbers and `None` for "levels an ancestor call stops short"; `summary_attainable.json` `median_levels_label_below_attainable` is a median over all men (0) and says nothing.

### PR-11. Paired differences have no interval
- **Severity:** P2. **Evidence:** verified (`stats.py:21-39`, rendered tables).
- McNemar p-values are reported with a point difference only. Add a Newcombe (or Tango) paired 95 % CI per row; the large-n AADR rows are the ones readers will quote.
- **TASKS:** C6 (fix asked for it).

### PR-12. Scripts with the old metrics are still shipped
- **Severity:** P2. **Evidence:** verified.
- `scripts/validate_isogg.py:117-168` (prefix match, `get_major_clade`), `scripts/power_analysis_ancient.py:82-92,252-254` (first letter; still called a power analysis). Not quoted except PR-5's ISOGG table, but they are in the Zenodo record's `scripts/`.
- **Fix:** delete them or port them to `yallhap.evaluation`.
- **TASKS:** C10, C11 open.

### PR-13. The heuristic's QC ratios are still loose
- **Severity:** P2. **Evidence:** verified (code).
- `classifier.py:889`: QC3 keeps ancestors whose *name contains* the call's first letter (`"I" in "HIJK"`). `classifier.py:926`: QC1 counts a branch as matching if it has one derived call, whatever its ancestral count; with nothing called on the path QC1 is 0.5 (`:929`). Since the score is now labelled a consistency score these are P2, but they are why it reads 1.0 on almost everything (mean ≥ 0.993 in every simulated cell).

---

## Reproducibility: can every number be regenerated by one documented command?

No (C8 open). What holds: `results/*/summary.json` records version, SHA, args, bundle, exclusions and per-man calls, and `render_validation.py` regenerates `docs/validation/*.md` byte-for-byte (checked). What doesn't:
- No single command. VALIDATION_TESTING.md:60-140 is an ~80-line recipe needing bcftools, a hs37d5 chrY FASTA, a dev build of yhaplo (2.1.14.dev5, not released) for the HGDP labels, and 56 workers at 7.4 GB each.
- The README, guide, skill and VALIDATION_TESTING numbers are hand-copied; nothing checks them against the JSON (PR-1 shows them drifting in meaning, not digits).
- 3 of 4 datasets are not from a released version (PR-4).

---

## Tests, CI and verification

What the fast suite does not catch, from this review: the attainable re-scoring bug (PR-1), ROOT-at-0.99 from two sites (PR-2), a 1-SNP terminal call at 1.0 (PR-3), the GQ-dependent flip (PR-2/PR-7), docs quoting numbers that the JSON doesn't support, and any change in calibration or exact-node recovery. Each of the October P0s would also have been caught by a simulation tier.

### Fast tier (every push; target < 3 s added)
1. **Docs = JSON** (~0.3 s): `render_validation.py` on each `results/*/summary.json` equals `docs/validation/*.md`; a small table of every percentage quoted in README, guide, skill and VALIDATION_TESTING, each tied to a JSON key, asserted equal. Catches PR-1-style drift and hand edits.
2. **Scoring rules** (< 0.1 s): `score_attainable` keeps label-incompatible calls incompatible; ROOT is never "exact".
3. **Minimum-evidence regressions on the minitree** (< 0.5 s): one and two derived sites, nothing else, both engines, with and without GQ → NA or `low_evidence`, never a leaf or ROOT at ≥ 0.9; identical calls with GQ absent vs GQ 99 at high-quality sites (or a documented, tested difference).
4. **Property tests on the minitree** (~1-2 s, fixed seed, ~200 simulated men): for random true nodes at 100 % density and 0 error, Bayesian call == truth for all and heuristic call on the true path for all; at 20 % density and 1 % error, incompatible ≤ a stored bound; posterior summed over the subtree is non-increasing down the MAP path (once G3 exists); adding a derived site on the true path never moves the call off the path. Seeded, so deterministic; bounds set from a VM run with margin.

### Slow tier (VM, per merge batch; ~1-1.5 h on 44 cores)
5. **Calibration harness on the full tree (G5/K6).** Grid: densities {100, 20, 5, 2, 1, 0.5 %} × errors {0, 1, 3 %} × damage {0, 10, 30 % strand-aware C>T/G>A} × GQ {absent, 99} × 4 engine configs, 500 men per cell. Measure per cell: exact vs attainable truth, ancestor depth deficit, incompatible rate, ROOT/NA rate; for posteriors, reliability bins and ECE; for both engines, incompatible rate among calls with confidence ≥ 0.95 and ≥ 0.99. Fail if any cell's incompatible-at-≥0.99 exceeds 1 % or ECE/exact recovery regresses beyond a stored baseline. Cost from my runs: 2,880 men × both engines took 4 × 527 s on the Mac (0.73 s per man for the pair; dense cells cost ~3×, sparse ~0.3×), so ~108 k men ≈ 22 core-hours ≈ 30-40 min on 44 cores, plus ~40 s per worker to load the tree and GRCh37 DB. Load once and fork workers (copy-on-write) to stay near 2 GB per worker.
6. **Coverage-response on real genotypes (C5's independent evaluation).** gnomAD 30x men (1,744), truth = each man's own full-coverage call per engine; down-sample called sites to fixed counts (10, 25, 50, 100, 250, 1,000) and to 1240K sites only, 3 replicates. Report exact/ancestor/incompatible and depth deficit vs truth. No label noise and no nomenclature, so this is the one number here that measures accuracy rather than concordance. About 1,744 × 7 × 3 × 7 configs ≈ 256 k classifications, mostly sparse (fast): ~1 h on 44 cores if workers share one VCF read per chunk as `validate_concordance` does; memory needs fewer than 44 workers at the current 7.4 GB each (or one classifier per worker per config).

### Release-only (VM, ~1.5 h)
7. **Full concordance re-run of all four datasets** at the release commit (AADR 25 min, gnomAD 14 + 9 min, 1kG similar, on 56 workers; ~1.3× on 44), then `score_attainable`, render, and diff `calls.tsv` against the committed one. Any changed call must be listed in the CHANGELOG. This would have prevented PR-4.
