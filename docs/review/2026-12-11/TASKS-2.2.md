# yallHap 2.2 Tasks

Merged from five reviews of 2.1.0 (2026-12-11), against `9166c4f` on `2.2-work`. File:line references are at
that commit. The 2.1.0 fixes listed as done below are on `docs-skill` (`eb63b98`, `dce7005`), not yet on
`2.2-work`.

2.2 fixes the wrong results and silent failures the reviews found, closes the test gaps that let them through,
and corrects what the published numbers claim. The owner's focus is fast, trustworthy tests, CI and
verification: Linux CI under 3 minutes on every push, and the heavy tiers on the 44-core GCP VM (popmix-fast).

Reports, in `docs/review/2026-12-11/`: `review-PG.md` (population genetics, aDNA), `review-PR.md` (statistics,
claims), `review-PD.md` (performance, algorithms), `review-AI.md` (code quality, tests), `review-SR.md`
(security, reliability, release). Finding IDs (`PG-4`, `SR-1`) point into them. Task IDs continue
`TASKS.md`: a bare ID (`G2`, `K2`) is an open item from that list; a `b`/`c` suffix is a new defect in an item
marked fixed or partly fixed; new numbers follow the last one in each letter.

Tiers: **fast** = every push (Linux CI); **VM** = per merge batch on popmix-fast; **nightly** (GitHub's
scheduled runners); **release** = release candidate only.

popmix-fast is a development machine that is scaled up for a session and down afterwards. Nothing on it
survives between sessions, so it never runs scheduled jobs. Each VM session starts from nothing: ship the
code with `git archive`, download and sha256-check the reference data, run, copy the summary JSON back to
the Mac, and scale down.

## Already done in 2.1.0

- **PR-1** (code): `score_attainable` keeps a sister-branch call under the attainable node incompatible. The
  committed `results/aadr_v66p1/summary_attainable.json` is still the old scoring: re-score is **C4b**.
- **PR-5** (part): the ancient-DNA troubleshooting advice and the `classify --vcf` ISOGG example in
  `VALIDATION_TESTING.md`. The withdrawn 4/9 and 96.3% figures remain: **C10**.
- **PR-10** (part): the README low-coverage sentence. The rest is **C12**.
- **PG-2**: docs and skill advise `--ancient --bayesian` unless the libraries are UDG-treated, backed by
  `scripts/simulate_calls.py` and `docs/validation/simulation.md`.
- **PG-3** (wording): "did not help" is gone. The per-configuration attainable-node re-score is **C4b**.

## Decisions for the owner

Agreed with the owner on 2026-12-11, with the amendments below.

1. **Minimum-evidence policy for weak calls** (G2, A14b; PR-2, PR-3). Today one derived site gives a heuristic
   leaf at support 1.0, and one or two give a Bayesian `ROOT` at posterior 0.99. Options: (a) `NA` below a
   floor; (b) back off to the deepest node meeting the floor (`--min-path-derived`, PR suggests 3), `NA` when
   none does, with `call_status=low_evidence`; (c) keep the call, flag it only. **Agreed: (b), with the floor
   chosen from the K6b simulation sweep rather than fixed at 3; every call reports its evidence counts, flagged
   or not; a Bayesian call whose representative is `ROOT` is `NA`; CHANGELOG notes that some sparse ancient
   calls become `NA`** (eveHap made the same back-off decision on 2026-12-02).
   Done (G2): the floor applies to the chosen call, since filtering candidates first raised off-lineage calls
   (4 to 13 of 200). Defaults from the sweep: 3 for the heuristic; 1 for Bayesian, whose calls are about as
   often right at any floor (88% without GQ, 57-63% with GQ 99 at 0.1% of sites), so a higher floor only adds
   NA. A Bayesian call from one site with GQ 99 therefore stands (posterior 0.965 on the minitree); the fix for
   that overconfidence is Decision 2's, not the floor's.
2. **Keep the GQ-absent 0.5 weight?** (G8; PR-7, PG-8). It halves every LLR when GQ is missing (AADR, 1kG,
   every BAM), so `--error-rate 0.001` acts like about 3%. Reports disagree on the remedy: PR-7 wants
   `e_site = max(e, 10^(-GQ/10))` with no weight; PR-6 shows the halving is what makes GQ-less posteriors
   roughly calibrated today; PG-8 says document now, fix later with a per-read likelihood (H3). Options:
   keep and document; replace now; replace after K6b measures it. **Agreed: document it in 2.2 (G9), change
   it only after K6b's calibration grid shows the replacement is no worse on GQ-less input.**
   Evidence so far (G2 sweep, 2026-12-11, full tree, 200 men, `scripts/simulate_calls.py --gq`): at 0.5% of
   sites called and 0.2% error, plain Bayesian puts 18 men on the wrong lineage without GQ and 82 with GQ 99;
   at 1% error, 16 and 90. `--ancient --bayesian` (error floor 0.05) puts 13 and 8 there with GQ 99. The weight
   is what keeps GQ-less calls honest; with GQ present the default `--error-rate 0.001` is overconfident when the
   true error is higher. K6b's grid must include GQ 99 cells and an error-floor option for modern mode.
   _Correction (G9 review, 2026-12-11):_ "every BAM" above is wrong for the weight. BAM variants carry
   `allele_depth` (`bam.py:347,392`), so BAM input is in the AD-and-no-GQ case (weight about 0.71, error near
   0.8%), not the halved one. GQ does not set the site's error either: the ratio always uses `--error-rate`
   (floored at 0.05 with `--ancient`, which also applies the damage model); GQ only weights the site, near 1 at GQ 99.
   The 13 and 8 are both GQ 99 cells (errors 0.002 and 0.01).
   _Re-run (G9 review, 2026-12-11, `results/simulation/g2_sweep.json`, seed 7, 200 men, deamination 0.05):_ the
   heuristic figures reproduce exactly (173 of 200 at floor 1; 65 of 77 at floor 3); the Bayesian on-lineage
   share is 161 of 179 calls at floor 1 and 48 of 56 at floor 3 (was "about 88%"; the 57-63% GQ 99 share at 0.1% of
   sites was not re-run). The GQ cells did not reproduce: the hand-recorded 18 and 82 (16 and 90 at 1% error)
   are 8 and 76 (18 and 101); the `--ancient` GQ 99 cells 13 and 8 are 3 and 12. They depend strongly on the
   deamination rate, which the hand record did not keep (0 to 0.15 are in the JSON). The docs quote the re-run.
   "Off lineage" counts the incompatible column only.
   _M4 (2026-12-11):_ the GQ-absent weight stays. GQ no longer raises a site above it (Decision 17), so GQ 99
   and GQ-less calls now weigh the same; PR-7's per-site error without the weight was not adopted, since at
   weight 1 it is as over-confident as GQ 99 was. The G2 sweep (`results/simulation/g2_sweep.json`) is
   re-run on the M3 and M4 code with its recorded seed and arguments.
3. **How `--max-tolerance` counts contradictions** (B6b; PG-1). Options: (a) per branch, (b) a binomial test
   of path-ancestral against path-called at an error rate (the option changes meaning). **Agreed: (a) for 2.2,
   since the option keeps its meaning; measure both on K6b before choosing for good.**
   **Measured on K6b and decided 2026-12-11: (b), the binomial test, for 2.2 (task B6c).** At full coverage and
   1% error the flat count of 3 left heuristic `--ancient` with no call for 144 of 300 men (backbone branches
   with hundreds of sites always gather a few errors); a binomial test at P < 0.001 would have removed 6.
4. **Should the heuristic call single-site branches?** (G10; PG-5, AI-16). 10,258 nodes (15%) have one site
   and can never be the heuristic's call. Options: keep the A13 floor and document it; call a single-site
   branch when nothing on the path contradicts it. **Agreed: keep the floor for 2.2 (A13's evidence: no floor put
   16/150 simulated samples on the wrong lineage at 2% error), document it, report `stopped_above`, and point
   users who need terminal branches to `--bayesian`. That evidence is at an ancient error rate: K6b re-checks
   the floor at a modern error rate (~0.1%) before it is settled.**
5. **Delete the 9 dead skipped tests?** (K3; AI-6, SR-17). Reports disagree on the T2T three: SR would rewrite
   them against the fixture chains with exact coordinates; AI says `TestT2TCoordinates` (`test_snps.py:342`)
   already covers that code with published positions. **Agreed: delete all nine, once A1b's test checks exact
   coordinates through the fixture chains; real-data checks move to the VM tier, which fails when data is
   missing.**
6. **macOS CI cadence** (K5; SR-4). macOS queueing set CI wall time at 11-17 min in 3 of the last 4 runs, and
   caused the latest red run. Options: every push; pushes to `main` plus nightly; release only. **Agreed:
   one 3.12 macOS job on PRs as a non-required check, required on pushes to `main` and nightly.** CI already
   uses `macos-latest` (Apple silicon), so the queue is not an old-runner problem.
7. **Python versions on every push** (K5). AI: full 3.10-3.14 matrix. SR: two cells, 3.10 at minimum pins and
   3.14 latest. **Agreed: two cells per
   push, the oldest supported Python at minimum pins and the newest declared one at latest; the
   full matrix nightly. Supporting 3.13/3.14 was a separate task (L10), gated on pysam wheels.** _The 3.10
   part is replaced by Decision 29: the oldest supported Python is 3.11, the newest 3.14._
8. **Coverage floor** (K4). TASKS K4 said 80, SR 85, AI 88 (today 89% with branches). **Agreed: an 85 floor on
   one Linux cell (a 1-point margin would fail on deletions of tested dead code, and 2.2 deletes a lot), plus
   a check on changed-line coverage. Mutation testing is the stronger gate.**
9. **Mutation-testing cadence** (K4). AI: per merge batch (~400 mutants, 4-5 min). SR: nightly (~30 min).
   **Agreed: nightly on a GitHub scheduled runner (the VM isn't always up); fail when the kill rate drops or a
   new survivor appears in a file changed since the last run. Not on the survivor count: new code adds
   mutants.**
10. **How the VM tier runs** (K9). The reports give the content, not the trigger. Options: a script run by
    hand before merging a batch; a scheduled job. **Agreed: one script, run from the Mac per merge batch, that
    scales popmix-fast up, sets it up from nothing, runs the VM items, copies the summary JSON back to be
    committed so drift shows in review (PG), and scales it down. The summary JSON records the commit it ran on. Scheduled items run on GitHub, not the
    VM.**
11. **Old metric scripts and claims** (C10, C11; PR-5, PR-12). `validate_isogg.py` and
    `power_analysis_ancient.py` use first-letter/prefix metrics and are in the Zenodo record. Options: delete;
    port to `yallhap.evaluation` and re-run. **Agreed: delete both, and the ISOGG 96.3% table; the
    CHANGELOG withdraws the 96.3% figure explicitly and says why (a lenient prefix metric). The Zenodo record
    keeps its own copy. Re-run C10 later only if wanted.**
12. **`docker/`** (L5; SR-16). Stale, never built; the README points at the biocontainer. **Agreed: delete it.** Until the bioconda recipe merges there is no
    published 2.x container, and the pipelines' container profiles stay untested (L9).
13. **Threads in `classify_batch`** (F5; PD-8). Four threads are slower than one (46.95 s vs 39.9 s).
    **Agreed: deprecate it in 2.2 (accept the argument, warn, run
    single-threaded) and remove it in 3.0, since it is public API; parallelism stays in `batch --threads`.**
14. **Re-run 1kG and gnomAD at a release commit** (C8; PR-4). Three of four published datasets ran on
    pre-release code labelled 1.0.1. Options: re-run on the VM (~40 min); commit the 2.0.0 1kG re-run's diff.
    **Agreed: re-run all four at the 2.2.0 release commit on the VM;
    budget more than 40 minutes, since a fresh VM downloads gnomAD and the AADR chrY data first.**

15. **Release 2.1.0 or go straight to 2.2.0?** PR #4 (the 2.1.0 docs and skill) was merged into `main`
   (`7ab675c`) but never tagged or published. **Agreed 2026-12-11: no 2.1.0 release; the next release is
   2.2.0.** At the version bump, the CHANGELOG's `## 2.1.0` section folds into `## 2.2.0`, with a line saying
   2.1.0 was not released, and README, CITATION, the pipeline pins and the `yallhap_version` in
   `docs/output.md`'s JSON example go from 2.1.0 to 2.2.0 (`test_json_example_has_the_fields_a_result_has` fails
   until the example matches `__version__`).

16. **Bayesian `--ancient` on non-UDG data** (K6b). 4.0-4.8% of men off lineage across the three builds,
   against K6b's 2% gate (UDG 0.8-1.6%; plain Bayesian 20-22%). **Decided 2026-12-11: keep the 2% gate and fix
   the model before 2.2 (task M3): find the cause first, then fix it.**
   _Done (M3, 2026-12-11; runs in `~/yallhap/m34/out` on popmix-fast, K6b seeds, default sizes):_ **Cause: the
   call rule, not the damage model.** The simulator's damage matches the engine's (C->T, G->A after the error;
   derived calls off the branch at C>T/G>A sites, ancestral on it at T>C/A>G). On grch38's 250 non-UDG men
   (11 off lineage) no likelihood change met the gate: damage rate 0.15 gave 10, no 0.05 floor (error 0.005)
   8, floor 0.02 8, the edge-length prior 8, weight 1 (GQ 99) 23, and the simulator's exact likelihood 25
   (weight 1, error 0.005, damage 0.15; exact 41 to 77). The 0.1 weight floor never applied. All 11 calls
   had posteriors of 0.20-0.53 and were a large sibling clade's region (R-P312, R-L2, E-CTS2001, J-Z2509;
   regions of up to 1,298 nodes at 10% of sites, each node with the uniform prior), reached by one or two
   C>T/G>A derived calls (9 of 11) or holding only an ancestral call (2), against a true side split into
   regions of 2-6 nodes. Taking the most probable region is the bad estimate when the posterior is spread.
   **Fix:** back off from the most probable region to its nearest ancestor with at least 0.9 of the posterior
   on its lineage (its clade plus its ancestors' regions); `posterior` is that node's clade posterior. Also
   measured: 0.8 left grch37 at 2.8%; backing off below 0.5 of the region's own mass, 1.6% on grch38 but 95
   exact at full coverage; the MAP node instead of the region, 24-26% off lineage. **Gates (batch, before ->
   after):** non-UDG Bayesian ancient 4.0/4.4/4.8% -> 1.6/0.4/0.0% (grch37/grch38/t2t), UDG 0.8/1.6/1.2% ->
   0.4/0.0/0.4%, Bayesian exact at full coverage 100/100/100 unchanged; `ancient_not_below:Bayesian` fails on
   all three builds now (96/93/93 of 100 against 100; was grch38 only, 99): at full coverage the `--ancient`
   posterior (error floor 0.05, halved without GQ) is spread over single-site sibling branches, so a few calls
   stop above the true node, never off lineage. Heuristic gates unchanged. 6 of 21 gates fail (was 7). Every
   Bayesian cell that changed lost exact calls only; no cell has more off-lineage calls. 120 of the 2,400
   golden calls change (`results/sim_tier_golden.tsv` needs regenerating). **Grid (25 men per cell):** 14 of
   216 fail (was 13), all plain Bayesian with GQ 99 (Decision 17, M4); one new, f0.02 e0.02 d0.02 GQ 99 (1 of
   18 at >= 0.99). Mean on-lineage ECE: Bayesian 0.110 -> 0.049 (no GQ), 0.131 -> 0.079 (GQ 99); Bayesian
   ancient 0.250 -> 0.073, 0.129 -> 0.058. ECE against exact rises (0.47-0.52 -> 0.61-0.68), as calls stop
   above the true node with a high clade posterior. **For the owner:** whether `ancient_not_below:Bayesian`
   should compare on-lineage rather than exact, given the floor. The G2 sweep (`results/simulation/g2_sweep.json`,
   seed 7, its recorded arguments) is re-run on the M3 code and the docs quote it: heuristic counts are
   unchanged; plain Bayesian at one site in 200, error 0.002, damage 0.05 puts 6 of 200 men off lineage without
   GQ (was 8) and 39 with GQ 99 (was 76).
   _Floor (2026-12-12, owner's choice):_ `--ancient`'s error floor goes from 0.05 to 0.01
   (`ANCIENT_MIN_ERROR_RATE`). With M3 and M4 at seed 7, floors 0.05/0.02/0.01/0.005 gave Bayesian ancient
   exact at full coverage 96/93/93, 97/96/98, 99/98/98, 99/98/98 of 100 (grch37/grch38/t2t; plain 100); non-UDG
   off lineage 4/1/0, 4/1/1, 2/0/2, 2/1/2 and exact 34/29/30, 43/38/38, 52/45/44, 65/51/51 of 250; UDG off 0-2
   at every floor. At a true error of 5% (10% of sites, 15% damage, 100 men) grch37 had 2, 3, 3 and 5 off
   lineage; at 30% damage 0-1 at every floor. Grid (grch38, 25 men per cell) 0 of 216 failing at 0.05, 0.01 and
   0.005. The owner also chose to let `ancient_not_below` allow `--ancient` to trail plain mode by up to 0.02
   (`ANCIENT_EXACT_SHORTFALL` in `scripts/sim_tier.py`): the Bayesian gates pass at 0.01 (-0.01/-0.02/-0.02);
   the heuristic's (-0.22/-0.21/-0.13, the same since 2.1; the floor is Bayesian only) still fail.
17. **GQ in the Bayesian model** (K6b grid; G9). With GQ 99 the plain Bayesian call is over-confident: 13 of 216
   grid cells fail the 1% gate, at worst 3 of 10 calls at confidence >= 0.99 off lineage. **Decided
   2026-12-11: change the model in 2.2 (task M4), so that GQ cannot make a site count for more than the error
   rate allows; it changes calls, so it has its own review and goes into the 2.2.0 re-run.**
   _Done (M4, 2026-12-11; runs in `~/yallhap/m34/out` on popmix-fast):_ GQ now sets a site's error,
   max(`--error-rate`, 10^(-GQ/10)), and never its weight: a call with GQ gets a GQ-less call's weight (0.5
   without AD, about 0.71 at full AD support); GQ < 3 (error >= 0.5) is no evidence. Why this rule: the
   per-site error alone (PR-7, weight 1) gives GQ 99 an error of 10^-9.9, so the ratio is the full ln 999 at
   the default 0.001, the same as the old weight of 0.999 that failed (on this grid, whose GQ cells are all
   99, it changes nothing); capping the weight at the GQ-less value is the same here but ignores low GQ.
   **Grid, 25 men per cell (2.1 model -> M3 -> M3 + M4):** failing cells 13 -> 14 -> 0 of 216; plain
   Bayesian GQ 99 calls at >= 0.99 off lineage 17 of 806 -> 22 of 1,108 -> 0 of 814 (ancient: 0 throughout);
   mean on-lineage ECE, Bayesian GQ 99 0.131 -> 0.079 -> 0.053 (no GQ 0.110 -> 0.049 -> 0.049), Bayesian
   ancient GQ 99 0.129 -> 0.058 -> 0.069 (no GQ 0.250 -> 0.073 -> 0.073). Over all Bayesian cells against
   the 2.1 model: off-lineage calls 419 -> 93, exact 1,929 -> 1,750; no cell has more off-lineage calls; 28
   cells (all GQ 99) have on-lineage ECE more than 0.01 higher (largest +0.057, f0.1 e0.001 d0.02 plain: 9
   exact either way, ancestors now called with a high clade posterior). The GQ-less grid cells and the
   whole batch (no GQ) are identical with and without M4. Batch gates as M3's: Bayesian exact at full
   coverage 100/100/100. G2 sweep re-run (seed 7, recorded arguments): every GQ 99 cell now equals its GQ-less
   one; plain Bayesian at one site in 200, damage 0.05, puts 6 and 11 of 200 men off lineage at errors 0.002
   and 0.01 (GQ 99 was 76 and 101 on the 2.1 model, 39 and 43 with M3 alone).
18. **The `--ancient` error floor and the full-coverage gate** (M3). At the old floor of 0.05, `--ancient`
   made 93-96 exact calls of 100 at full coverage, against 100 for plain mode. Floors tested: 0.05, 0.02, 0.01
   and 0.005. No floor reaches a tie; 0.005 puts 5 of 100 off lineage when the real error is 5%.
   **Decided 2026-12-12: a floor of 0.01 (99/98/98 of 100; 3 of 100 off at 5% real error, where
   `--error-rate 0.05` restores the old behaviour). The full-coverage "ancient not below plain" gates allow
   `--ancient` to trail plain mode by up to 2 exact calls in 100; the 2% off-lineage gate is unchanged.**
19. **Heuristic `--ancient` at full coverage** (K6b, B6c). With B6c's branch test, heuristic `--ancient` is exact for
   62 of 120 men at full coverage and 0.1% error, against 84 for the plain heuristic, because it sets aside every
   derived C>T and G>A call. No tolerance setting closes this, so the three heuristic "ancient not below plain"
   gates fail. **Decided 2026-12-12: change heuristic `--ancient` in 2.2 (task H1b), so that it uses a damage-like
   derived call when the data show it is not damage. Candidate rules are measured first, and the owner picks
   one; the 2% off-lineage gates must still hold.**
20. **The heuristic `--ancient` damage rule** (H1b). Candidate rules were measured on scratch code (commit 99eafdf
   on branch `task-h1`, not merged). On the full tree, counting a damage-like derived call when its branch has one or two
   other derived calls put men off lineage past the 2% gate in the harsh cells; counting all of them when the
   sample's damage-like rate is clearly below a threshold kept the off-lineage gates up to a threshold of 0.03. In
   a read-level simulation, counting a call with at least 2 reads, none ancestral, put no man off lineage.
   **Decided 2026-12-13: read counts first (at least 2 reads, none ancestral; a call with read counts is decided
   by them alone, so a single-read call stays set aside), else the sample rule at 0.03 (P < 0.01), else set aside.
   The read rule was measured only with errors that hit whole sites, and needs checking on real data with
   per-read errors (C5).**
   Measured at 7fc1498, 2.2-work with G11, in V4's re-run on YBrowse's file of 2026-12-14 (seed 7, `results/sim_tier_batch.json`): all 21
   batch gates pass; heuristic `--ancient` at full coverage is exact for 81, 71 and 69 of 100 men (GRCh37, GRCh38,
   T2T), as many as the plain heuristic; at 10% of sites with 15% damage it puts 0 of 250 off lineage (plain 6-9)
   and is exact for 23-31 (plain 30-37). The K6b calls carry no read counts, so these measure the sample rule only;
   the read rule is still measured only in the read-level simulation. On the calibration grid
   (`results/sim_tier_grid.json`) one call is confident and wrong: plain `--bayesian`, GQ 99, 10% of sites, error
   0.005, 15% damage, 1 of 19 calls at posterior >= 0.99 off lineage (1 of 849 over every plain GQ 99 cell). Under
   the per-cell gate it failed, since the gate allows 1% of a cell's confident calls and with 19 a single call
   exceeds it; see Decision 21. H1b does not touch the Bayesian engine, and the --seed fix redrew every man's noise
   since M4's 0 of 216.
21. **The calibration grid's gate** (K6b, M4). At 25 men a grid cell has about 19 calls at posterior >= 0.99, so
   the per-cell gate (at most 1% of them on another lineage) failed on a single call: seed 7 and seed 11 each had
   one such cell of 216 (1 of 849 and 1 of 907 calls over their configuration), seed 13 none.
   **Decided 2026-12-13: pool each Bayesian configuration (plain or `--ancient`, with or without GQ) over its cells
   and fail it when a one-sided binomial test rejects "at most 1% on another lineage" at P < 0.05
   (`POOLED_P_VALUE`); a cell fails only with at least 2 such calls (`MIN_INCOMPATIBLE_AT_99_IN_A_CELL`) and more
   than 1%.** P < 0.05 rather than 0.01 because a release gate should rather flag a configuration that is merely
   unlucky than miss one that has drifted: at about 800 confident calls it fails from 14 wrong calls (1.75%), at
   0.01 from 16. Under it the grid at seeds 7, 11 and 13 passes every gate (seed 7: `results/sim_tier_grid.json`;
   seeds 11 and 13: `results/simulation/grid_gate_seeds.json`).

22. **Public names with no caller** (D5). `ancient.DamageFilter`, `TransversionOnlyFilter`, `DamagePattern`,
   `DEAMINATION_DAMAGE`, `SNPDatabase.from_ybrowse_vcf`, `ISOGGMapper.from_isogg` and
   `HaplogroupCall.log_likelihood` have no caller in yallHap, but each is reachable without an underscore.
   **Decided 2026-12-13: deprecate them in 2.2 and remove them in 3.0.** Each emits a `DeprecationWarning` on use
   (on access, for the module-level names) naming its replacement or saying there is none; the module-level
   names go through `ancient.__getattr__`, and `ancient.__dir__` still lists them, though `import *` no
   longer exports them. `HaplogroupCall.log_likelihood` warns only when the constructor is passed a value:
   reading or setting the always-None attribute doesn't, since it stays an ordinary dataclass field, so that
   equality, `repr`, `dataclasses.asdict`, `fields` and `replace` behave as before for everyone else (a warning on
   read would fire inside each of them). yallHap's own code and tests trigger none of them
   (`tests/test_deprecations.py`; the suite passes under `-W error::DeprecationWarning`).
23. **Which exceptions are invalid input** (D9, AI-13). Today every `ValueError` exits 11, so a `ValueError` from a
   bug is reported as bad input. **Decided 2026-12-13: fixed with the I1/I2 refactor in 2.2. An `InputError` type,
   raised at each input check, maps to 11; every other exception maps to 99.** Not implemented in D9.
   Done in I2: `yallhap.errors.InputError` subclasses `ValueError`. It is raised by the bgzf, VCF, BAM,
   tree, SNP database, build, sample, bundle and chain checks, and wraps a parser's own `ValueError`
   (pysam, `int()`) with its message kept; `stats` keeps its `ValueError`, a caller's bug.
   `tests/test_input_errors.py` runs each check through the CLI (11, same message as before) and shows a
   `ValueError` from yallHap's own code exits 99.
24. **The constructor's filter defaults** (I1). `HaplogroupClassifier(tree, db)` filtered at depth 1 and GQ 20,
   also with `ancient_mode=True`, while `yallhap classify`, `yallhap batch` and `yallhap.classify()` use depth 10
   and GQ 20, or 1 and 0 with `--ancient`. **Decided 2026-12-13: the constructor adopts the CLI defaults.** Every
   script and test whose committed results or pinned values came from the old defaults passes them explicitly,
   so no committed figure or golden call changes.
25. **walk:2 is G11's rule** (G11). **Decided 2026-12-14: its test asks for a call no shallower than the deepest
   node a subtree with 2 or more derived calls supports.**
26. **Re-baseline the calibration grid** (K6b). **Decided 2026-12-14: on YBrowse's file of 2026-12-14.** 4 of 436
   checks failed because of the data, not the code.
27. **Batch reading** (K13). **Decided 2026-12-15: fix batch reading in 2.2.**
28. **walk:2 on noisy data** (G11, G11b). **Decided 2026-12-15: keep walk:2 for 2.2.0 and document its weakness on
   noisy data (AADR I2656.AG, MX299.AG); a margin rule, G11b, comes after 2.2.**
29. **Python versions** (K5, L10). **Decided 2026-12-16: 2.2.0 supports Python 3.11 to 3.14; 3.10 is end of
   life.** This replaces the 3.10 part of Decision 7: the oldest supported Python is 3.11.
30. **gVCF `<NON_REF>` sites** (V4, K11). **Decided 2026-12-17: 2.2.0 documents the gap and 2.2.1 fixes it; no
   source change in 2.2.0.** A gVCF whose records carry a `<NON_REF>` alternate, as GATK HaplotypeCaller
   `-ERC` writes it, gets no call, in 2.0.0 and in 2.2.0. The CHANGELOG (known limitations), the README and the
   guide say so and tell the user to genotype a GATK gVCF first with GATK GenotypeGVCFs and `--include-non-variant-sites`
   (`-all-sites`; without it, sites where the sample matches the reference are left out and counted as missing,
   which can be derived evidence as well as ancestral, the derived part being the bigger loss for R1b men on GRCh38's mostly R1b chrY); they do not claim that GATK's output was tested,
   because only a simulated gVCF was. `<*>` alternates (DeepVariant, bcftools) are dropped the same way.

## 2.2 gate: wrong results and silent failures

- [x] **A1b** `download --t2t` lifts with an unchecked chain; a 1.x reversed chain gives wrong positions, exit 0
  _(SR-1, PG-11; P0; verified)_
  `liftover.py:81-97`, `cli.py:1025-1050,1166`. Fix: `lift_ybrowse` calls `_check_chain_direction` for both
  targets (hg19 too); pin the sha256 of the three chains and verify existing files instead of skipping them.
  Test: `lift_ybrowse` with `tests/fixtures/liftover/chm13v2-grch38.chrY.chain` raises; `download --t2t` over a
  reversed chain exits non-zero; M269 20,577,481 lifts to 21,452,686 (fast).
- [x] **B6b** `--max-tolerance` counts ancestral calls along the whole path, so more data gives a shallower
  `--ancient` call _(PG-1; P1; verified)_
  `classifier.py:787-792,867-871`. Full coverage, 0.2% flips: `--ancient` exact 58/80 to 26/80. Fix: per
  Decision 3. Test: minitree sample at 100% coverage with 3-6 scattered path flips keeps its exact call under
  `--ancient` (fast); `--ancient` exact at full coverage not below the heuristic (VM, K6b).
- [x] **B6c** Heuristic `--ancient` tests each branch's ancestral calls against the error rate (Decision 3, option
  (b)) _(owner decision 2026-12-11; follows B6b, K6b)_
  `classifier.py` (`_path_contradicted`), `tolerance.py`. Per branch, binomial tail of ancestral in derived +
  ancestral at `--branch-error-rate` (0.05, its own choice, not the Bayesian `--ancient` floor of 0.01; chosen from a full-tree sweep of simulated
  error 0.1-10% x full coverage and 3 sparse shares, flat-3 against rates 0.01-0.10: 0.01 no-calls 119/120 men at 5%
  error, 0.05 never has fewer exact calls than flat-3), drop below `--branch-p-value` (0.001). `--max-tolerance` removed and refused with a message (a count does not carry over to a P value).
  Tests: `tests/test_tolerance.py`, `TestBranchPValue`, the option matrix.
- [x] **A11b** BAM mode reads only the first tree SNP's alleles at a position, losing derived reads of the others
  _(PG-4, PD-12; P1; verified)_
  `classifier.py:482-486` (`setdefault`), `bam.py:360-365`. PG counts 5,287 such positions in the current
  tree; the 1.0 review counted 5,613. GRCh38 chrY:13,860,659 (A2790 C>A, MF12209 C>T) with 8 T reads gives no
  variant. Fix: pile up base counts once per position and score each SNP against its own alleles. Test: a
  pysam BAM reading T at that two-allele site equals the same sample as a VCF, call and counts (fast).
- [x] **A14b** One or two derived calls give a Bayesian `ROOT` at posterior ~0.99, exit 0, `ok` in batch
  _(PR-2; P1; verified)_
  `bayesian.py:430-451`, `classifier.py:561-566`, `cli.py:561,979`. The call flips to the leaf when GQ 99 is
  added. 28 such calls in the published AADR run, scored "ancestor". Fix: per Decision 1, a `ROOT`
  representative (or any node above the first branch with a derived call) is `NA`/`low_evidence`. Test: one and
  two derived sites, both engines, GQ absent and 99: never a leaf or `ROOT` at >= 0.9 (fast).
- [x] **G2** No `call_status` or minimum-evidence floor: one derived site gives a heuristic leaf at support 1.0
  _(PR-3, PR-2, PG-5; P1; verified)_
  `classifier.py:827-836` (final `or candidates` fallback); `grep call_status src` is empty. Fix: per
  Decision 1: `call_status` (ok / low_evidence / no_call), `--min-path-derived` with back-off, warnings. Test:
  the sparse one-site case returns the backed-off node or `NA` with `low_evidence` (fast).
- [x] **A9b** ISOGG labels from another subclade for 1,184 YFull nodes _(PG-6; P1; verified)_
  `isogg.py:189-201` (`_fits_under` compares leading letters only: `E2b` under `E1b1b1a1a1b1a1~`). Fix: accept a
  label only when it extends the parent's (after stripping `~`); a listed exception where ISOGG and YFull
  topologies differ. Test: every minitree label extends its parent's (fast); full-tree count of violations
  with a ceiling falling to ~0 (VM).
- [x] **A8b** `--damage-rescale` penalises only the false-derived direction _(PG-7; P2; verified)_
  `classifier.py:715-720`, `ancient.apply_damage_rescale`. A derived C read as ancestral T at T>C sites (25.8%
  of sites) is not rescaled. Fix: rescale any T or A call at a C/T or G/A site. Test: `--damage-rescale
  moderate --min-quality 20`: a T at a T>C site with GQ 30 is set aside and the call changes (fast).
  Also: `--damage-rescale` does nothing on BAM input (`quality` is None there); warn or refuse the combination.
- [x] **B3b** Resuming a stale `.part` splices yesterday's file onto today's; a complete `.part` can never finish
  _(SR-2, SR-11; P1; verified)_
  `download.py:95-104,99`. YBrowse has no checksum to catch it. Fix: store ETag/Last-Modified beside the
  `.part`, resume with `If-Range`, restart on 200, no validator or a different `Content-Range` total; accept a
  416 whose total equals the `.part` size; `--force` deletes `.part`. Test: local `http.server` with Range: a
  changed ETag restarts, complete `.part` + 416 is accepted, `--force` discards (fast).
- [x] **B5b** `batch --threads >1` turns a setup error into "process pool terminated abruptly", exit 1
  _(SR-3; P1; verified)_
  `cli.py:119-142,925-940`. With `--threads 1` the same input exits 11 with the real cause. Fix: validate the
  tree and DB once in the parent before the pool; store and re-raise initializer errors; exit with their code.
  Test: `batch --threads 2` with an HTML DB and with a wrong `-r` exits 11 with the real message (fast, ~2 s).
- [x] **B8** `classify -o` can overwrite its input; outputs are not written atomically _(SR-7; P2; verified)_
  `cli.py:231,548,554,972`. Fix: refuse an output that resolves to any input, tree, DB or index; write `.part`
  then `os.replace`; `batch` writes rows to a `.part` as they finish. Test: `-o` equal to the input exits
  non-zero and leaves the input unchanged (fast).
- [x] **M1b** BAM Y-contig choice depends on `PYTHONHASHSEED` _(SR-9, AI-8; P2; verified)_
  `bam.py:66,117-121` (a set; `vcf.py:123` was fixed). Choosing `chrY` when reads are on `Y` gives `NA`. Fix: one
  shared ordered tuple; error when two Y contigs have reads. Test: a BAM with `Y` and `chrY` under two
  `PYTHONHASHSEED`s in subprocesses gives the same contig or an error; same VCF and BAM under 4 seeds give
  byte-identical JSON (fast, ~2 s).
- [x] **G11** More sites can make the heuristic's call shallower _(C5 review; P1; owner put it in 2.2 on
  2026-12-14, before V4; Decision 25)_
  `heuristic.py:358-377`. At 1,000 random tree sites on gnomAD 30x men, 62% of heuristic calls stop on the
  backbone (CT 1,813, BT 1,168, F 995), against 43% at 300 sites; 36.5% reach the man's major clade, against
  97.7% for the Bayesian engine; HG02966 is E-M2 at 300 sites and CT at 1,000. Once a long backbone branch has
  3 or more derived calls, the "fully supported" tier is non-empty and shuts out every deeper candidate with 1
  or 2. Fix (walk:2, chosen from the prototypes on `task-g11`): from the tiers' choice the call walks down into the one
  child whose subtree holds 2 or more derived calls, and never stops on a single-site branch; G2's floor,
  G10's `stopped_above`, B6c's branch test and H1b are unchanged. Test: `tests/test_backbone_support.py`,
  for 1 to 8 derived calls on CT a sparse J-P58 man is called J-L620 or below, plain and `--ancient`, and no
  full-coverage minitree call is a single-site branch (fast); sim_tier, the G2 and B6c sweeps and C5's arms
  on simulated men (`results/simulation/g11_prototype/`, release, VM). Stale for V4, heuristic numbers from before
  G11, not to be changed by hand: the validation concordance tables; C5's page;
  `results/sim_tier_batch.json`, `results/simulation/g2_sweep.json` and `results/simulation/b6c_branch_sweep.json`
  and the doc figures drawn from them; `docs/validation/simulation.md` (2.1.0, seed 7, 80 men; V4 re-runs
  `scripts/simulate_calls.py`) and what quotes it: `docs/guide.md`'s ancient-DNA table and "The heuristic put
  no man on another lineage in any condition", `src/yallhap/skill/SKILL.md:68` and
  `src/yallhap/skill/references/ancient-dna.md:25-26` ("no simulated man on another lineage", "at most 6 of 80").
  Also for V4 (TASKS-2.2.md has no V4 entry yet, so it is noted here): `.github/mutation-baseline.json`'s
  hash for `heuristic.py` is stale after G11's last comment change and was not re-taken; V4 re-takes every
  module's baseline, including the hashes already stale for `bayesian.py`, `classifier.py`, `cli_batch.py`
  and `scoring.py`.
  Correction to V4's G2 re-run (645b361): its message puts the heuristic's shifts in every sparse cell down
  to G11. In the ultra-sparse cells (floors 1 and 3) heuristic `--ancient`'s 1-2 more men on another lineage,
  like the Bayesian engine's shifts of 1 man, come from YBrowse's file of 2026-12-14, not G11: against G11's
  prototype record, run on the earlier file, those are the only heuristic rows that differ.

## 2.2 gate: tests, CI and verification

- [x] **K2** One option matrix across entry points _(AI-1, PD-9, PD K2 grid, SR VM equivalence; P1; verified)_
  `cli.py:459-473,506-510,886-898`. All 8 `batch` engine options and 4 `classify` options survive mutation.
  Fix: port PD's `equiv_impl.py`: per option (`--ancient`, `--transversions-only`, `--damage-rescale`,
  `--bayesian`, `--prior`, `--error-rate`, `--damage-rate`, `--min-quality`, `--min-depth`, `--max-tolerance`,
  `--estimate-contamination`), `classify` JSON/TSV == `batch` row (threads 1 and 2) == `yallhap.classify()` ==
  class with CLI config == `classify_batch`, VCF and BAM, plus a sensitivity row where the option changes the
  output. Test: the matrix itself (fast, ~1.5-3 s trimmed; PD measured ~20 s for the full 16-set grid with
  spawn); `classify` = `batch` = API, threads 1 = 8, VCF = BAM, T2T CSV = runtime lift on 50-200 real-tree
  samples (VM, ~2 min).
- [x] **K7** Filter isolation and boundary tests _(AI-2, AI-3, AI-4, PG tests; P1; verified)_
  `classifier.py:626` (GQ), `:457-461` (BAM depth), `cli.py:112` (ancient `min_quality` 0), `max_tolerance`
  `<=`, credible-set `>=`. Mutants #10, #12, #17, #18, #27, #31 survive. Fix: GQ alone below/at/above
  `--min-quality`; DP at `--min-depth`; BAM depth at the terminal sites; tolerance equal to the contradiction
  count; credible-set mass exactly 0.95; damage-rescale threshold (fast, ~0.3 s).
- [x] **K8** Golden numbers for both engines _(AI-3, AI-4; P2; verified)_
  `classifier.py:587` (call listed as its own alternative), `:906-930`; `bayesian.py:63,141,490`. Fix: one
  hand-worked heuristic sample with exact `support_score` and QC1-3; one Bayesian sample with posterior to 4 dp,
  `credible_set_95`, alternatives excluding the call, edge-length zero-length weight, ancient error floor.
  Kills #15, #22, #24, #28 (fast, ~0.2 s).
- [x] **K6** Simulation slice and property tests on the minitree _(AI-3, AI-16, PR fast 3-4, PG fast 1-3; P1;
  verified)_
  `tests/minitree.py:true_calls` makes every candidate perfectly consistent, so ranking never matters. Fix:
  seeded noisy and sparse samples: 40 targets x density {1.0, 0.3} x error {0, 0.02}; at 1.0/0 heuristic exact on
  every branch with >= 2 sites and Bayesian exact on all; off-lineage 0 at error 0; adding a derived site on the
  true path never moves the call off it; a non-UDG damaged sample stays on lineage under `--ancient
  --bayesian`, with plain `--bayesian`'s outcome asserted as documented. Bounds from a VM run with margin. Kills
  #3-#9, #19, #20 (fast, ~3 s).
- [x] **K6b** Full-tree simulation and calibration tier _(PG slow, PR-6 + PR slow 5, PD slow, AI slow 1, SR slow;
  P1; verified)_
  Real YFull tree and pinned bundle (2026.10), genotypes simulated from the tree, seeded; load once and fork
  workers (~2-3 GB each). Per batch: ~1,000 targets x {modern 0.2% flip, UDG 2% damage at 10% sites, non-UDG
  15% damage at 10%, 2% sites} x 4 configs x {GRCh38, GRCh37, T2T}; gates: Bayesian exact at full coverage
  >= 99%, off-lineage <= 2% for `--ancient` configs, `--ancient` not below heuristic at full coverage; diff calls
  against a committed golden TSV; commit summary JSON. On the VM when a batch touches `bayesian.py`, `scoring.py` or the
  filters, and at release: PR's full grid (6 densities x 3 errors x 3
  damage x GQ {absent, 99} x 4 configs, 500 men per cell): reliability bins, ECE, incompatible rate at
  confidence >= 0.95/0.99; fail if incompatible-at->=0.99 exceeds 1% or ECE regresses. Reports' size
  estimates differ: PG under 5 min, SR ~5 min, PD 10-15 min, AI 15-40 min, PR 30-40 min (VM).
  Also (review of B6b): per-branch `--max-tolerance` is a flat count, so a backbone branch with hundreds of sites at ~1% error can still drop every candidate below it; simulate `--ancient` at 1% error on the full tree, and compare the rate rule of Decision 3.
  Also (G2 sweep, 2026-12-11): at 0.1% of sites called and 1% error the heuristic calls the wrong lineage for 173 of 200 men at floor 1 and 65 of its 77 calls at floor 3, while the Bayesian engine stays ~88% on lineage at any floor. Measure on the full grid, and have the docs (C-tasks) send very sparse samples to `--bayesian`.
  Done (K6b, 2026-12-11; `scripts/sim_tier.py`, step `full-tree-simulation` in `scripts/vm_tier.py`, tests in
  `tests/test_sim_tier.py`): per batch, `results/sim_tier_batch.json` (counts per cell, gates, golden diff) and
  `results/sim_tier_golden.tsv` (the first 50 men of every cell, 2,400 calls, 138 KB: the full 48,000-call TSV is
  0.6 MB per 250 men and stays uncommitted); any changed golden call fails the run. Scenarios (F, error, damage):
  modern_full (1.0, 0.002, 0), udg (0.10, 0.005, 0.02), non_udg (0.10, 0.005, 0.15), sparse_2pct (0.02, 0.002, 0).
  **Size is smaller than the task's ~1,000 men**: full coverage costs ~12.6 s a man for the four configs (Bayesian
  4.4 s each), the other three scenarios 8 s together; 1,000 men x 3 builds is ~17 CPU-hours (~45 min on 12
  workers; each fork worker holds ~1.9 GB private, so 12 is the ~30 GB budget). The default is 250 men per
  scenario and 100 at full coverage: **15.4 min wall on popmix-fast, 12 workers, parent peak RSS 4.3 GB** (a
  pre-merge 40-worker try was OOM-killed and hung). `--men 1000 --full-men 200` is available for a release.
  **Gates on the current code: 7 of 21 fail** (same on all three builds unless noted):
  - Bayesian exact at full coverage: passes, 100/100 on grch37, grch38 and t2t.
  - Off-lineage <= 2% for `--ancient`: passes for Heuristic ancient (0 of 250) and Bayesian ancient on UDG
    (grch37 0.8%, grch38 1.6%, t2t 1.2%); **fails for Bayesian ancient on non-UDG: 4.0% (10 of 250) grch37, 4.4%
    grch38, 4.8% t2t.** (Plain Bayesian is 20-22% there, and 3.6-4.4% on UDG.)
  - `--ancient` exact not below heuristic at full coverage: **fails for the heuristic on all builds: 59/49/56 of
    100 exact against 81/70/69** (grch37/38/t2t; 0-2 NA). Bayesian ancient is equal (100/100) except grch38, 99
    against 100 (one descendant call).
  Heuristic exact at full coverage is only 69-81%, the rest ancestors: Decision 4's single-site floor. Counts for
  every cell are in `results/sim_tier_batch.json`.
  Calibration grid (`--grid`, grch38; Decision-2 cells GQ absent and 99 included): the full 500 men per cell costs
  ~125 CPU-hours (the 1.0 density alone is 50%), so it ran at **25 men per cell: 19 min on 12 workers**
  (`results/sim_tier_grid.json`: 108 cells x 4 configs, reliability bins, ECE against exact and against
  on-lineage, incompatible at >= 0.95/0.99). 25 men is too few for stable bins; read it as a smoke run, not the
  reference. Gate (incompatible at >= 0.99 within 1%, Bayesian cells): **13 of 216 fail, all plain Bayesian with GQ
  99, mostly at 15% damage** (e.g. f=0.02, error 0.02, damage 0.15: 3 of 10 calls at >= 0.99 on another lineage;
  f=0.5, error 0.005, damage 0.15: 1 of 22); `--ancient` Bayesian has none. Mean on-lineage ECE: Bayesian 0.11
  (GQ absent), 0.13 (GQ 99); Bayesian ancient 0.25 and 0.13. No ECE baseline exists yet, so the ECE-regression
  gate has not run: pass this summary as `--grid-baseline` next time.
  Also, measured on 300 men, full tree, grch38, error 1% (`--max-tolerance` 3; no code changed):
  - Full coverage, damage 0: **284 of 300 men have a branch of their true path with more than 3 ancestral
    calls**, nearly all on backbone branches (depth 1: 129, depth 4-5: 127; median 401 sites on the branch).
    `--ancient` heuristic returns no call for 144 of 300 (43 exact, 113 ancestor); the plain heuristic is 222
    exact, 78 ancestor. Bayesian ancient is 298 exact, 2 ancestor. So yes: at 1% error a flat per-branch count
    drops every candidate below a backbone branch, for about half of all men at full coverage.
  - Decision 3 option (b), a binomial test of ancestral against called per branch (error 1%, reject at P < 0.001,
    given the true error rate) would drop 6 of 300 men's lineages, against 284 for the flat count.
  - At 10% of sites the rule does not bite: 0 of 300 (0% damage), 2 of 300 (2% damage); exact 17, ancestor 283.
  - Very sparse (0.1% of sites, 1% error, 300 men): heuristic 1 exact, 41 ancestor, **83 other lineage**, 175 NA;
    heuristic ancient 10 ancestor, **38 other lineage**, 252 NA; Bayesian 1 exact, 260 ancestor, **9 other
    lineage**, 30 NA; Bayesian ancient 248 ancestor, 12 other lineage, 40 NA. Matches the G2 sweep: send very
    sparse samples to `--bayesian`.
- [x] **K3** Delete placeholder tests and the 9 dead skips; fix the tests that pass on `ROOT` _(AI-5, AI-6, AI-7,
  SR-17, PG-12; P2; verified)_
  `tests/test_cli.py:58-196`, `test_integration.py:17-35,44,73-123`, `test_minitree.py:378,430-440`,
  `test_bam.py:702-708,792`, `test_classifier.py:320-508`, `test_isogg.py:81`, `test_snps.py:238-319`,
  `test_validation.py:261`, `conftest.py:52-54`. Fix: per Decision 5; move the NA-vs-NA parallel tests onto the
  minitree or delete; the A8 test asserts the exact node or a maximum depth deficit (fast; ~30 tests removed).
- [x] **K5** CI fast lanes under 3 minutes _(SR-4, SR-5, AI-14, SR-18, PD CI; P1; verified)_
  `.github/workflows/ci.yml:13-19`. Fix: Linux only per push and PR, on every branch; `concurrency:
  cancel-in-progress`, `timeout-minutes: 10`, `cache: pip`; one `lint` job (black, ruff, mypy, shellcheck, tool
  versions from a constraints file); `test` cells per Decision 7 with `pytest -n auto -W error`, no `-v`;
  `filterwarnings = ["error"]` and fix `TestTsvOut.vcf` (pytest 10); `permissions: contents: read`; SHA-pinned
  actions off Node 20; codecov `files:`; macOS per Decision 6. Test: CI wall time on the next 5 runs (fast).
- [x] **K4** Coverage gate and mutation testing _(AI tool results, AI-14, SR-5; P2; verified)_
  89% today; 34 of 55 hand mutants survive. Fix: `--cov-fail-under` per Decision 8 on one cell; mutmut on
  `classifier.py`, `bayesian.py`, `scoring.py` and the CLI wiring, per Decision 9, failing when the kill rate drops
  or a new survivor appears in a changed file; a changed-line coverage check (fast gate; nightly mutation).
  Baselines (2026-12-11, full run on popmix-fast, Python 3.12, 19 min on 40 workers): classifier.py 915/1139
  (80.3%), cli.py 412/613 (67.2%), bayesian.py 308/377 (81.7%), scoring.py 128/164 (78.0%); 13 mutants left out
  as suspicious. Those flip between runs, so they count as killed in a run and as possible survivors in the
  baseline; any other new survivor in a function fails.
  Re-taken at V4 (2026-12-17, 8e4065d, popmix-fast, 40 workers, 16 min; `.github/mutation-baseline.json`): bayesian.py
  464/520 (89.2%), call.py 78/91 (85.7%), classifier.py 472/572 (82.5%), cli.py 163/240 (67.9%), cli_batch.py
  125/155 (80.6%), cli_classify.py 45/76 (59.2%), cli_common.py 120/194 (61.9%), heuristic.py 670/729 (91.9%),
  report.py 87/96 (90.6%), scoring.py 161/181 (89.0%). Checked against the baseline from before the K13 and F3 code
  (f980b6e), no module's kill rate is lower. An earlier retake at 4fcb948 was committed with seven of eight FAIL lines
  against that baseline unreported (kill rates of bayesian.py and cli_batch.py down, and 37 new survivors in
  `_path_log_likelihoods` 11, `read_batches` 6, `_classify_in_pool` 15, `_forks` 4 and `_pool_context` 1); those 37
  are now handled by tests (`tests/test_bayesian_path_sums.py`, `tests/test_batch_pool.py`, and additions to
  `tests/test_batch_equivalence.py`): 30 killed, 7 left, each equivalent:
  - `_path_log_likelihoods` mutant 5 (`parent = None if node.parent_name is None and False else nearest.get(...)`):
    for the root `nearest.get(None)` is None as well, so the result is the same.
  - `read_batches` mutants 30, 33 and 34 (`strict=None`, no `strict`, `strict=False` on `zip(classifiers, out)`):
    `out` has one entry per classifier by construction, so `strict` never has anything to refuse.
  - `_classify_in_pool` mutants 26, 29 and 30 (the same `strict` changes on `zip(vcf_files, futures)`): `futures`
    has one entry per vcf file.
  The retake at 788d002 (commit 52cd896) counted 33 killed and 4 left, and 128/155 for cli_batch.py. That was wrong:
  mutmut freezes the garbage collector before it forks, `tests/test_batch_pool.py` asserted that nothing was frozen,
  and so the test failed on unmutated code and all 40 mutants of `_classify_in_pool` counted as killed. The fixture
  now unfreezes first.
  Mutants that end suspicious flip between runs (timeouts under load). Every one that did was run alone and is
  counted as it ended: the 8 left out at 4fcb948 were all killed; the 5 left out at 788d002 and the 10 left out at
  8e4065d, with `cli_classify._estimate_contamination` 45 (survives) and 55 (killed), are in the baseline as they
  ended. No mutant is left out of the baseline.
- [x] **K9** Test tiers that fail, not skip, when data is missing _(AI-15, SR-17, PG slow; P1; verified)_
  `pyproject.toml:130-133` declares `slow`/`integration` but only dead tests use them. Fix: markers for VM and
  release tiers driven by `YALLHAP_TEST_DATA`; a missing file fails; one VM entry script that downloads the
  reference data and chains on a fresh VM and verifies them by sha256, runs the VM items in the table below and writes a summary JSON
  (Decision 10). Test: the fast run excludes the markers; the VM script fails on a missing file (VM).
  Review fixes (2026-12-13): a skipped `vm` or `release` test fails the run (a strict xfail does not);
  `--release` fails when no test is marked `release`, which is the case until V4 adds them; each step names the
  data files it reads and the manifest must list them; steps write under `--work`, not the committed
  `results/`, and get `YALLHAP_COMMIT`.
  V4 run (2026-12-17, 4fcb948, popmix-fast, 2026-12-14 data, 35 min): `vm_tier.py --release` passed the data
  check by sha256, `pytest -m "vm or release"` (256 s), the ISOGG nesting ceilings, the performance gate against
  the new baseline (every metric within 6%) and the full-tree simulation gates (854 s). It exits 1 because no
  test is marked `release`. Resolved at V4 by `tests/test_release_whole_chry.py` (see K11). At d87e248 with that test: exit 0, 2,287 s, 5 passed, 1 xfailed. Final run at 1b27f86: exit 0 (pytest 456.7 s, perf-record 943.3 s, full-tree-simulation 863.8 s); the commit after it changes docs only, and its pytest step was run again.
  The other release-only items were run by hand for V4: the C8 and C4b re-run at bc8cb59 (results 8215644,
  CHANGELOG 4fcb948; Decision 14), the C5 down-sampling at fa790da on the 2026-12-14 data (7a94750, 307f51b), and
  the reproducible build (two wheel builds at 4fcb948 give the same sha256, `29e89757bd7d...`; `release.yml`
  checks it again at the tag). The biocontainer runs are post-release (L9).
- [x] **K10** Drift tests: quoted numbers = JSON, exit table = code _(PR fast 1, PR-5, SR fast 8, PR
  reproducibility; P1; verified)_
  README, guide, skill and `VALIDATION_TESTING.md` numbers are hand-copied. Fix: `render_validation.py` output
  equals `docs/validation/*.md`; a table of each quoted percentage tied to a JSON key; `docs/output.md` exit
  table equals `EXIT_CODES_HELP` and the codes `cli.py` uses; add `VALIDATION_TESTING.md` to the
  documented-commands test (fast, ~0.3 s).
- [x] **K11** Performance record and count-based guards _(PD slow, PD fast, PD-1, PD-3, PD-4, PD-7; P2;
  verified)_
  Fix: fast guards on counts, not time: `read_batch`/`classify` keep only tree-position variants (with F9); no
  index holds more names than the tree uses (with F1); `BranchLikelihood` only for reached nodes (with F4). VM:
  baseline JSON of startup time and peak RSS per build, per-sample time (variant-only, all-sites, both
  engines), `classify_batch` 1,000 x 83k, BAM s/Mb at 30x, all-sites 2 Mb peak RSS; fail on >25% regression
  (fast guards; VM record).
  Deviation: the batch metric is `classify_batch` of 100 samples, not 1,000, over the sites the baseline records
  (`inputs.tree_sites` in `results/perf/popmix-fast-c3-highcpu-44.json`, 409,951 on the 2026-12-14 data). The 2.1.0
  baseline's note gave the reason: 100 samples already peaked at about 16 GB RSS (F2), so 1,000 could not fit the
  VM's 30 GB budget. After K13 they peak at 4.1-4.2 GB, so 1,000 may now fit; that is not measured, and the
  baseline keeps 100 so records stay comparable. The
  gate refuses to compare a run whose inputs or machine type differ from the baseline's.
  Review fixes (2026-12-13): with `--baseline` the run fails when a metric failed, timed out or was killed,
  when a baseline metric is missing from the run, or on an unknown `--only` name; a metric new in the run is
  listed, not failed. A run with other inputs or another machine type is not compared unless
  `--allow-mismatch` is given, which prints the differences. The count guards fail on an empty result, and the
  strict xfail twins only count an AssertionError. Re-taken at V4 (2026-12-17, 4fcb948, popmix-fast, 2026-12-14
  data, 1-min load 0.7 at start, nothing else running): startup 27.4 s and 2.0 GB (grch38), persample variant-only
  heuristic 0.06 s and Bayesian 0.19 s, all-sites 6.9 s and 7.0 s, `classify_batch` of 100 men 154 s and 4.1 GB
  (heuristic) and 408 s and 4.2 GB (Bayesian; the 2.1.0 record had 361 s and 15.9 GB, 680 s and 16.0 GB, from
  before K13), BAM 5.6 s at 30x over 2 Mb, all-sites 2 Mb 2.5 s. `results/perf/popmix-fast-c3-highcpu-44.json`
  is now this record.
  Whole-chrY inputs at V4 (2026-12-17, 4fcb948, popmix-fast; `/usr/bin/time -v` on `yallhap classify`): a
  simulated 30x BAM over the span of the 409,951 tree sites (87 MB, built in 43 s) classified in 61.3 s wall
  at 2,305 MB peak RSS; a simulated gVCF (4.6 MB, built in 1.4 s; a record at every tree site and reference
  blocks of at most 1,000 bp between them) in 33.7 s at 2,163 MB. Both call R-A24487 for a man of R-BY18291.
  `tests/test_release_whole_chry.py` (release tier) asserts, for each, the deepest callable node on the man's
  path (R-A24487: R-BY18291 has one SNP position, so the single-site floor stops at its parent, which has two),
  exactly 2,159 derived path sites and none ancestral (measured on both: 2,169 tested, 2,159 derived, 10
  missing), and 150 s for the BAM, 50 s for the gVCF, 2,700 MB for both; the limits are coarse, since start-up is 27 s and
  2.0 GB of every run. Found while building it: a gVCF with `<NON_REF>` as an alternate at its sites gets no call
  (`Variant.is_snp` drops a record whose alternate is not one base); a plain test records that (NA, no site
  tested). See Decision 30 and the later item **gVCF `<NON_REF>` sites**.
- [x] **L9** Run the Nextflow and Snakemake workflows _(SR-5, SR-14, AI-14, AI slow 4; P1; verified)_
  `tests/test_pipelines.py` only greps them; `yallhap.nf` and `envs/yallhap.yaml` pin a 2.1.0 image and package
  that don't exist yet. Fix: `nextflow run -stub` and `snakemake -n` with pinned versions when `pipelines/**`
  changes (fast, ~60 s); both end to end against the CI-built wheel on the full reference: single and
  multi-sample VCF, BAM, an NA sample, T2T; merged TSV equals the CLI's (VM, ~5 min); image-pin check after
  the bioconda build (release).
  Done: `.github/workflows/pipelines.yml` (when `pipelines/**`, `src/**` or the fixture change, and on dispatch)
  pins Snakemake 9.27.2 and Nextflow 25.04.7 (launcher sha256-checked), installs yallhap from the checkout, and
  runs `snakemake -n`, `snakemake`, `nextflow -stub` and `nextflow` on the minitree fixture (five samples: three
  calls, one NA, one picked from a two-sample VCF). `scripts/pipeline_fixture.py compare` checks each merged TSV
  equals `yallhap batch` on the same inputs. `scripts/check_pipeline_pins.py` (and its fast tests) checks the
  Nextflow module, manifest and conda env pin the package version. Snakemake was run locally; Nextflow was run
  locally only with `-stub` (Docker `nextflow/nextflow`, amd64), so its real run is first exercised by CI.
  Full-reference runs done at V4 (2026-12-17, 4fcb948, popmix-fast, Snakemake 9.27.2, Nextflow 25.04.7, Temurin 21,
  the 2026-12-14 data): `scripts/pipeline_fullref.py` writes simulated inputs from the real tree (single-sample
  VCF, a three-sample VCF read at its second sample, a VCF with no tree site, and on GRCh38 a simulated 30x BAM),
  runs `yallhap classify` on each, then both workflows on GRCh38 and T2T, and compares every column of the
  merged TSV with `yallhap classify`'s (sorted rows, sample name included: Nextflow sorts by file name). All
  equal; the no-call sample is NA; each workflow takes about 40 s a build. Run again at 788d002 after the
  comparison began to keep the sample name (and the script began to refuse a non-empty `--work`): equal on both
  builds, same calls as the first run, snakemake and nextflow 38.4 s and 38.5 s on GRCh38, 36.6 s and 36.6 s on T2T. **Post-release** (needs the bioconda merge, so
  not part of the 2.2.0 gate): that `quay.io/biocontainers/yallhap:<version>--*` and
  `bioconda::yallhap=<version>` exist, and one run of each workflow with `-profile docker`/`--use-conda`.
- [x] **L7** Release workflow checks what it publishes _(SR-12, SR-13, SR-5; P1; verified)_
  `release.yml:29-33,47`; `publish` needs only `build`; no branch protection or required reviewer.
  Fix: `SOURCE_DATE_EPOCH` from the commit; publish `needs:` CI via `workflow_call`; SHA-pin
  `gh-action-pypi-publish`; the installed-wheel smoke test runs `classify` and `batch` on the minitree; sdist
  tests and wheel smoke on PRs too (`dist` job). Test: two builds give the same sha256 (release); `dist` job
  (fast, ~60 s); rc from TestPyPI classifies the fixture (release).
  Done: SHA-pinned actions, tag = version and dated CHANGELOG section (`scripts/check_release.py`), publish
  `needs:` CI through `workflow_call` (and only a `push` publishes; a pre-release tag of any kind, a/b/rc/dev,
  goes to TestPyPI by `check_release.py --route`), reproducible wheel with `SOURCE_DATE_EPOCH`, and
  `scripts/smoke_dist.sh`: wheel and sdist installed into clean venvs, `classify` and `batch` on the minitree
  fixture with the haplogroups asserted, and the tests run from the sdist. The same script runs in ci.yml's
  `dist` job on every push and pull request. A tag runs the full matrix, macOS included.
  Known gap, recorded: the sdist is not byte-reproducible (only the wheel's two builds are compared).
  Release candidate (2026-12-11): tag `v2.1.1rc1` on a scratch commit (run 48885782344) ran CI with the
  full matrix, built, routed to TestPyPI and published the wheel and sdist by trusted publishing (after the
  owner added the TestPyPI publisher; the first attempt, run 48884744576, failed with `invalid-publisher`).
  `yallhap==2.1.1rc1` installed from TestPyPI into a clean venv calls S1-S5 of the minitree fixture as
  expected (R-L21, J-Y9274, E-M2, NA, R-DF90). The tag and scratch branch were deleted afterwards.

## 2.2 gate: honest reporting

- [x] **C4b** Re-score AADR against the attainable node, per configuration _(PR-1, PG-3; P1; verified)_
  `scripts/score_attainable.py:73-82,93`, `results/aadr_v66p1/summary_attainable.json`. The committed JSON
  re-files 12-233 lineage departures per config as "descendant" (Bayesian 1.5% shown, 2.7% true; ancient
  2.0% vs 4.1%). The attainable node is shared by all configs though `--ancient` and `--transversions-only`
  can't use all sites. Fix: compute the attainable node per configuration from the sites it uses; re-score
  with the AADR VCF; re-render guide, skill and README. Test: unit test with a sister-of-label call (done in
  2.1.0) and a per-config attainable test (fast); the re-score (VM, release).
  _Code done (superseded by the H1b follow-up below):_ `score_attainable.py` computed the
  attainable node per configuration from the sites the configuration could use
  (`--transversions-only` dropped transitions; the heuristic's `--ancient` dropped C>T and
  G>A sites). _H1b follow-up (2026-12-13):_ whether the heuristic's
  `--ancient` counts a call at a C>T or G>A site now depends on the man's reads and
  damage. `score_attainable.py` now reads each man's calls for every configuration,
  with that configuration's depth and quality filters (summary.json's, else
  `validate_concordance.config_options`), one VCF read per filter group. It takes the
  attainable node from the branches the classifier itself counts (`counted_nodes`,
  `HaplogroupClassifier._score_haplogroups`). The called-site matrix is gone.
  _Remaining (release, VM):_ re-score AADR (needs the AADR VCF) at the release commit
  and re-render, including the metric's description in `docs/validation/README.md`; the committed `summary_attainable.json` files are the old shared-node scoring until then.
- [x] **C8** Published numbers come from a released commit, by one command _(PR-4, PR reproducibility; P1;
  verified)_
  `results/1kg_phase3/summary.json` and `gnomad_v312_*` say 1.0.1 (`f0761ae`, `c16de5c`); `912feae`,
  `4135d61` and `3b8d415` changed calls and fields since. Fix: `validate_concordance.py` refuses a dirty tree
  or a version that doesn't match the tag; per Decision 14 re-run all four datasets at the release commit and
  diff `calls.tsv`, listing changed calls in the CHANGELOG (release, ~1.5 h on 56 workers per PR).
  _Code done:_ `validate_concordance.py` refuses a dirty tracked tree or a HEAD not tagged `v<package version>`
  (`--allow-dirty` for development, recorded as `dirty: true`) and records `commit` and `dirty` in
  `summary.json`. _Remaining (release, VM):_ at the 2.2.0 tag, from a clean checkout, the one command for all
  four datasets (data paths are arguments; results go to `rerun/`, never over `results/`):

      scripts/rerun_validation.sh --bundle BUNDLE_DIR --workers 56 \
          --aadr-vcf AADR.chrY.vcf.gz --aadr-anno AADR.anno \
          --1kg-vcf 1KG.chrY.vcf.gz --1kg-labels 1kg_yhaplo.tsv \
          --gnomad-1kg-vcf G1KG.chrY.vcf.gz --gnomad-1kg-labels gnomad_1kg_labels.tsv \
          --gnomad-hgdp-vcf GHGDP.chrY.vcf.gz --gnomad-hgdp-labels hgdp_yhaplo.tsv

  It prints, per dataset, whether `calls.tsv` equals the committed one and writes `rerun/<name>.calls.diff`.
  Then list the changed calls in the CHANGELOG and copy `rerun/<name>/` over `results/<name>/`. Note C7: the
  re-run also changes the non-ancient configurations' filters to the CLI's (`min_depth` 10), so expect
  changed calls on the dense datasets from that, not only from classifier changes.
  Order at release, since the run refuses an untagged HEAD and pushing a `v*` tag publishes: bump to 2.2.0
  (with the version in `docs/output.md`'s example, which a test enforces) and commit; tag `v2.2.0` locally only; re-run; commit the results (their `commit` names the code commit);
  move the local tag to the results commit; only then push the tag (V5, with the owner's approval).
- [x] **C10** Withdraw the 4/9 tool comparison and the ISOGG 96.3% table _(PR-5, PR-12; P1; verified)_
  `VALIDATION_TESTING.md:246,248-283,343-351`, `scripts/validate_isogg.py:117-168`. 4/9 came from
  `classify_batch` when it ran only the heuristic. The density description names a cache file no code reads.
  Fix: delete them and the script per Decision 11; correct the density description. Test: K10 (fast).
- [x] **C11** Delete `power_analysis_ancient.py` _(PR-12; P2; verified)_
  `scripts/power_analysis_ancient.py:82-92,252-254`: first-letter metric, not a power analysis. Fix: per
  Decision 11. Test: `test_scripts.py` list updated (fast).
- [x] **G5** Publish a reliability table from the existing calls _(PR-6; P1; verified)_
  AADR Bayesian uniform at posterior >= 0.999 is on another lineage 0.9% [0.5-1.8]; simulation with GQ 99 at
  1% density and 3% error: exact 51%, other lineage 12%, at mean posterior 0.66. Fix: render a reliability
  table per dataset from `results/*/calls.tsv` (no re-run); the harness is K6b; `calibrated_confidence` is
  Later. Test: K10 covers the rendered table (fast).
  _Prereq in code:_ `validate_concordance.py` now writes `<config>.support_score` for the heuristic configurations to
  `calls.tsv`; the committed files lack it until the release re-run.
- [x] **G9** Say what the posterior is, and how GQ and `--error-rate` enter _(PR-8, PR-7, PG-8, PR-10; P2;
  verified)_
  `docs/output.md:134`, `skill/references/reading-output.md:30`, `guide.md` "The Bayesian engine",
  `SKILL.md:65`. The posterior of X is X plus its unobserved region, not a clade posterior; no GQ halves each
  LLR; `--ancient` floors the error at 0.05; AD enters only as a weight. Fix: one sentence each; mark the
  "want a probability" row uncalibrated. Test: K10 (fast).
- [x] **G10** Document the heuristic's single-site floor and report where it stopped _(PG-5, AI-16; P1;
  verified)_
  `classifier.py:32-38,817-824`. Fix: per Decision 4, state it in `docs/output.md` and the skill's
  `reading-output.md`; add `stopped_above` (deepest derived single-site child). Test: at density 1.0/error 0
  every heuristic miss is a 1-site branch and `stopped_above` names it (fast, in K6).
- [x] **C7** Run each validation configuration with the CLI's options _(PR-9; P2; verified)_
  `scripts/validate_concordance.py:105-112,123`: every config uses the first one's filters (`min_depth=1`,
  `min_quality=20`); `--ancient` gives min-quality 0. Fix: per-config CLI options, recorded per config in
  `summary.json`. Test: unit test of the recorded options (fast); effect shows in the C8 re-run (release).
- [x] **C6b** Paired differences get an interval _(PR-11; P2; verified)_
  `stats.py:21-39`. Fix: Newcombe (or Tango) paired 95% CI per McNemar row. Test: against a published worked
  example (fast).
- [x] **C12** Rendered-table and wording fixes _(PR-10; P2; verified)_
  `render_validation.py:124-133` "Short by" shows negatives and `None`; `median_levels_label_below_attainable`
  is a median over all men (0); `VALIDATION_TESTING.md` "gives the uniform prior's calls" should be "all but
  one". Fix those. Test: render tests (fast).
  _Done in code:_ `score_attainable.py` now takes `median_levels_label_below_attainable` over the men whose label
  lies below their attainable node only (`null` when none); the committed `summary_attainable.json` files
  still say 0 until the release re-score.

## Should do

- [x] **G8** Replace the GQ-absent weight with a per-site error (closed: covered by M4; weight kept per
  Decision 2) _(PR-7, PG-8; P2; verified)_ `scoring.py:96-128,
  186-189`, `bayesian.py:174`. Only per Decision 2, after K6b. Test: GQ absent vs GQ 99 at high-quality sites
  give the same call (fast); calibration not worse (nightly).
  Done by M4 (Decision 2's M4 note): GQ sets the site's error and never raises the weight above a GQ-less
  call's, so GQ 99 and no GQ give the same call; the weight itself stays, as Decision 2 chose. Tests:
  `test_golden.py::TestBayesianGolden::test_gq_99_and_no_gq_give_the_same_call` (fails on the code before M4),
  `test_bayesian.py::TestGqSetsTheErrorNotTheWeight`; calibration in `results/sim_tier_grid.json`.
- [x] **M2** QC3 "same major haplogroup" is a substring test; QC1 is loose _(PG-9, PD-11, AI-9, PR-13; P2;
  verified)_ `classifier.py:887-889,926,929`. `"R"` matches `ROOT`, `"I"` matches `HIJK`. Fix: precompute each
  node's major clade; QC1 counts ancestral calls. Test: K8's QC golden (fast).
  Done: QC3 walks the call's path up to its major clade, the nearest node that is B to T or one of A00, A0,
  A1a and A1b1 (`is_major_clade`), and looks only at the ancestors up to and including it. QC1 counts a branch
  when its derived calls are at least its ancestral ones. Tests in `tests/test_golden.py`
  (`TestQCByMajorClade`). The two pinned heuristic minitree cells moved: (1.0, 0.2) has 5 fewer calls on
  another lineage, and (0.3, 0.1) gains one (target P-BY49600, called under I instead of at BT). Measured on
  the full tree before landing (owner's rule: all gates pass and no worse off lineage): run on popmix-fast at
  531aaa2 with this change, the K6b batch matches the committed batch cells and golden calls on all three
  builds and passes the 21 gates (`results/simulation/m2_batch_check.json`); the grid's heuristic cells have
  fewer calls on another lineage (`results/sim_tier_grid.json`, re-run at M2). The G2 and B6c sweeps, re-run at
  M2 (`results/simulation/g2_sweep.json`, run 659c3ad of `results/simulation/b6c_branch_sweep.json`), move only
  heuristic rows: most have fewer calls on another lineage, but a few `--ancient` rows at very sparse, noisy
  coverage have 1 or 2 more (G2 at error 0.002 and no damage, 15 to 16 of 200; B6c at 2% of sites and 10% error,
  1 to 3 of 200 at most). No quoted figure changes.
- [x] **I1** One frozen config with the CLI defaults for every entry point _(PD-9, AI-1, AI-11; P2; verified)_
  `classifier.py:195-197`. The class with its own defaults called a different haplogroup in 16 of 48 cases.
  Removes the per-command wiring K2 guards. Test: K2 (fast).
  Done: `yallhap.config.DEFAULTS`, a frozen `ClassifierDefaults`, holds the defaults of `yallhap classify` and
  `batch`, `yallhap.classify()`, the constructor (Decision 24), the BAM readers and
  `validate_concordance.config_options`; `tests/test_config.py` pins each to it. `scripts/perf_record.py` passes
  the old filters, so its baselines stay comparable; the other scripts behind committed results already passed
  theirs. The suite passes unchanged.
- [x] **I2** Typed result and one read of the input _(AI-11, PD-10; P2; verified)_ `cli.py:515-544,627-630`:
  `extra_data` dict; `--estimate-contamination` re-reads the VCF or re-runs the BAM pileup (~21 s at 30x) via
  private `_read_variants`. Test: contamination on a BAM runs one pileup (fast, counted).
  Also (Decision 23): an `InputError` type, raised at each input check, maps to exit 11 and every other
  exception to 99, replacing "every `ValueError` is 11" in `_exit_on_error`. Test: a `ValueError` from a
  bug exits 99; each input check's error exits 11 (fast).
  Done: classify reads once (`_read_vcf_variants` or `read_bam_variants`, then `classify_variants` or
  `_classify_bam_variants`) and the contamination estimate uses that read; `yallhap.report.ClassifyExtras`, a
  frozen dataclass, replaces `extra_data`, and the JSON and TSV writer moved with it from `cli.py`.
  `tests/test_single_read.py` counts one pileup and one VCF open; the CLI's JSON, TSV and stderr on the minitree
  (5 inputs x 9 option sets x 3 outputs, plus batch) are byte-identical before and after. Decision 23 is
  done too (see the decision).
- [x] **F9** VCF readers keep every chrY record _(PD-4; P1; verified)_ `vcf.py:208-251`,
  `classifier.py:420-426`; `Variant.is_snp` is true for `ALT=.`. A whole-chrY all-sites VCF: ~1-3 min, 4-10 GB.
  Fix: skip positions not in `_sites_at_pos` before building a `Variant`. Test: K11 count guard (fast).
  Done: `iter_variants` and `iter_sample_variants` take `positions`; `classify`, `read_batch` and `_read_variants`
  pass `_sites_at_pos`. The guards in `tests/test_perf_guards.py` are now plain assertions.
- [x] **F6** `classify` on a multi-sample VCF decodes every sample _(PD-6; P2; verified)_ `vcf.py:138-148`.
  Fix: `subset_samples([sample])`. Test: K11 (VM).
  Done: the reader calls `subset_samples` for the sample(s) it reads, once, before the first record; a fast
  guard checks each converted record carries only those samples.
- [ ] **F1** Prebuilt reference cache, with F8's `slots` _(PD-1; P1; verified)_ `snps.py:209-224`,
  `classifier.py:279-288`, `bayesian.py:304-309`: 16 s and 2.7-3.2 GB per process. Interim: name maps only for
  tree names, drop `_pos_to_snp`, share one map. Also cuts VM tier time (every worker loads). Test: K11 (fast
  count guard; VM record).
- [ ] **F3** `batch --threads N` reloads the reference per worker _(PD-2; P1; verified)_ `cli.py:119-142,924-940`:
  2 files at 2 threads 23.5 s vs 20.0 s at 1. Fix: F1, or load in the parent and fork. Test: K11 (VM).
- [x] **F5** Deprecate `classify_batch(threads=)` _(PD-8; P2; verified)_ `classifier.py:361-370`. Per Decision 13:
  accept it, emit a `DeprecationWarning`, run single-threaded; remove in 3.0. Test: passing `threads=4` warns and
  gives the same calls as `threads=1` (fast).
  Done: the default is `None`, and any value passed (1 included) warns at the caller's line; the samples run in
  the caller's thread, in input order. Only leaving it out is silent. `batch --threads` is unchanged.
- [x] **B5c** Exit codes for truncated input, out-of-range options and Ctrl-C _(SR-6, SR-8; P2; verified)_
  `cli.py:184-201`, `:1095` on. Truncated bgzf exits 99; `--min-depth -5` etc. accepted; `--error-rate 1.5`
  fails only after a 22 s load; `download`/`bundle create`/`install-skill` exit 1 on Ctrl-C. Fix: `IntRange`/
  `FloatRange`, truncated input is 11, 130 everywhere, name the file in tree errors, "batch reads VCFs" for BAM.
  Test: each case exits as expected before loading (fast).
  Done: a bgzip input without its end-of-file block exits 11 before loading (`bgzf.py`); in
  `batch` it, and a BAM, are that file's error row, so the other files still run (exit 1).
  `--error-rate` is (0, 0.5), the Bayesian engine's own bound; depths and qualities are >= 0.
- [x] **B9** A plain `download` into a bundle directory leaves `BUNDLE.json` stale; later runs exit 11 _(SR-10;
  P2; verified)_ `cli.py:1095-1243`. Fix: rename `BUNDLE.json` when a mirrored member is replaced, and say so.
  Test (fast).
- [x] **B3c** Validation download scripts use the old downloader and `http://` _(SR-15; P2; verified)_
  `scripts/download_{liftover_chains,aadr,yfull_tree,1kg_validation}.py`. Fix: use `yallhap.download.fetch`.
- [x] **E7** Pin the published bundle manifest by sha256 _(SR-19; P2; verified)_ `bundle.py:52`. Test (fast).
- [ ] **D5** Remove dead code _(AI-10; P2; verified)_ `ancient.py:110-240`, `snps.py:158-184,323-343`,
  `bayesian.py:344-354`, `isogg.py:409`, `classifier.py:272-285,607`, `_find_best_haplogroup`'s unused
  parameter and return value.
  Also: `ancient.DamageFilter.filter_variants` and `TransversionOnlyFilter.filter_variants` judge a Variant by `alt[0]` only and have no callers.
  Partly done: the private items are removed (`_get_leaf_haplogroups`, `_get_all_haplogroups`,
  `_node_to_positions`, `_pos_to_snp`, and `_find_best_haplogroup`'s `_variants` and 4th return value).
  Deprecated in 2.2 and removed in 3.0 (Decision 22): `DamageFilter`, `TransversionOnlyFilter` (with
  `DamagePattern`, `DEAMINATION_DAMAGE`), `SNPDatabase.from_ybrowse_vcf` (and its private
  `_parse_vcf_line`), `ISOGGMapper.from_isogg`, `HaplogroupCall.log_likelihood`.
- [x] **D10** Deprecate `score_variant_with_ad`'s damage arguments and `VariantScore`'s unread fields _(K12
  review; P2)_ `scoring.py`. Its one caller, `compute_branch_likelihood`, passes neither `is_ancient` nor
  `damage_rate`, and nothing in src reads `VariantScore.quality_factor` or `.damage_probability`
  (K12-survivors.md). Per Decision 22: deprecate in 2.2, remove in 3.0.
  Done: both default to `None` (meaning `False` and 0.1), and any value passed warns at the caller's line,
  the old defaults included; the score is unchanged.
  The two fields are deprecated in the docstring and the CHANGELOG but don't warn on read: equality, `repr`,
  `asdict` and `replace` read every field by attribute, so a warning on read would reach everyone. Test
  (fast): the warnings, no warning for the defaults or from the ancient Bayesian engine, and `VariantScore`'s
  fields, equality, repr, asdict and replace unchanged.
- [ ] **D9** Stale comments and doc examples _(AI-13, SR-19; P2; verified)_ `classifier.py:182-187,275,
  906-910`; `docs/output.md:9` shows 2.0.0; every `ValueError` becomes exit 11 (`cli.py:183-200`, suspected).
  Partly done: the class and `_find_best_haplogroup` docstrings say what the code does, the
  restated Strategy blocks are cut, the `_pos_to_snp` comment went with D5, and `docs/output.md`'s
  version is tied to `__version__` by a test. The backbone docstring was already right. Every
  `yallhap` command in the docs and the skill parses, the Python examples run on the minitree, and
  the JSON and TSV examples match what the CLI writes. The `ValueError` to exit 11 mapping moves
  to I2 (Decision 23).
- [x] **I4** Split `cli.py` (1,297 lines) and `classifier.py` (1,037), with a code-size guard _(AI-12; P2;
  verified)_ 19 functions over 50 lines. Test: eveHap-style `test_code_size.py` with a shrinking allow-list
  and a frozen-dataclass check (fast).
  Done as a pure move. `classifier.py` (1,333 lines) keeps HaplogroupClassifier, its reading, the Bayesian
  path and `yallhap.classify()` (733); the result types and their constants went to `call.py` (175), and
  the heuristic's constants, `is_major_clade` and its scoring methods to `heuristic.py` (484), as a base
  class HaplogroupClassifier inherits them from. `cli.py` (1,491) keeps the group, `download` and `bundle`
  (509); `classify` went to `cli_classify.py`, `batch` and its workers to `cli_batch.py`, and what they
  share to `cli_common.py`. Every name is still importable from `yallhap.classifier` and `yallhap.cli`.
  `tests/test_code_size.py` holds every module to 800 lines, with 21 functions over 50 lines and 14
  mutable dataclasses named, each list only to shrink. The CLI's JSON, TSV, stderr and exit codes on the
  minitree, and every bad input's exit code, are byte-identical to 9a7f252. The new modules and `report.py`
  are in `[tool.mutmut]` source_paths and the mutation baseline; `config.py` and `errors.py` are not, as
  mutmut makes no mutants of them.
- [x] **L5** Delete `docker/` _(SR-16; P2)_ per Decision 12.
- [x] **C5** Agreement with the full-coverage call, by down-sampling real genomes _(PR slow 6; P1)_ gnomAD 30x
  men, truth = own full-coverage call, down-sampled to 10-1,000 sites and to 1240K sites, 3 replicates. It
  measures agreement with each man's own full-coverage call, not accuracy against an independent truth: a call
  wrong at full coverage is the truth here. PR placed it per batch (~1 h); here release-only (VM).
- [x] **B2b** Contamination estimate pools sites the contaminant shares _(PG-10; P2; verified by reading)_
  `contamination.py:70-94`. Fix: also report from the deepest k branches; default `transversions_only=True`
  under `--ancient`.
- [x] **L10** Declare and test Python 3.13 and 3.14 _(Decision 7)_ Only if pysam publishes wheels for them. Fix:
  classifiers and the CI cells. Test: the newest-Python cell runs on the newest declared version (fast).

## Later

- **F2** `classify_batch` memory O(samples x records) _(PD-3)_: results are correct; bites at ~1,000 samples
  (~11 GB); do after F1 and F9.
- **F4** Per-sample work proportional to the tree _(PD-7)_: 0.02-1.8 s per sample is fine alone; matters for
  1,000-sample Bayesian batches (~30 min).
- **G11b** A margin rule for walk:2 _(Decision 28)_: walk:2 needs no margin over a sibling subtree, so scattered
  single derived calls on noisy data can mislead it (AADR I2656.AG, MX299.AG). 2.2.0 documents this; the rule
  that closes it comes after 2.2.
- **Coverage in subprocesses** (K4): a subprocess a test starts outside the repo root adds no coverage, because
  the coverage source path is relative; and pytest-cov 7 collects nothing from subprocesses unless
  `pyproject.toml` sets `patch = ["subprocess"]` under `[tool.coverage.run]`.
- **gVCF `<NON_REF>` sites** (V4, found by K11's whole-chrY test; Decision 30: document in 2.2.0, fix in 2.2.1):
  `classify` and `batch` drop every record whose alternate list holds `<NON_REF>` (or any symbolic or multi-base
  alternate) because `Variant.is_snp` needs every alternate to be one base, so a gVCF with `<NON_REF>` at its
  sites gives no call (`tests/test_release_whole_chry.py::test_gvcf_with_non_ref_alternates_gets_no_call_until_2_2_1`,
  which 2.2.1 flips to the same check as the plain gVCF). A gVCF whose site records carry the derived allele only
  is called. Fix: ignore `<NON_REF>` and `<*>` when judging whether a record is a SNP, and read GT/AD against the
  real alternates. Also for 2.2.1: GATK's usual gVCF folds reference sites into `END=` blocks, and yallHap reads
  only a block's first position, so ancestral calls inside a block would still be ignored after the `is_snp` fix;
  handle blocks, or document the limit. The simulated file here has one record per tree site plus blocks between
  sites, not a GATK file; GATK's own output has not been run.
- **K14** Validation harness CPU per man, after K13 _(Decision 27)_: K13 brought the C8 re-run from ~8 h to
  55.5 min (popmix-fast, 40 workers, outputs byte-identical). The cost left is CPU per man. Classify
  (`validate_concordance.py`, all 7 configurations): AADR 3.9 s (42,391 CPU-s for 10,993 men), 1kG 4.3 s
  (5,148 for 1,201), gnomAD-1kG 14.9 s (17,865 for 1,199), gnomAD-HGDP 18.2 s (9,937 for 545).
  `score_attainable.py`: 0.75, 1.6, 8.9 and 12.5 s. On the Mac (1kG, 40 men) each Bayesian configuration
  takes 0.26 s a man and each heuristic 0.06-0.10 s. Two levers: (1) fold `score_attainable`'s counting
  into the classify pass: it repeats `_score_haplogroups` for each of the 7 configurations on calls the
  classify pass already counted, and was 17 of the 55.5 min; (2) trim the Bayesian engine's remaining
  per-branch work: `compute_branch_likelihood` walks every SNP of each reached branch (`get_position`, the
  seen-position set) where the sample's called positions could index them, and the O(tree) loops
  (`_observed_representatives`, the posterior `exp` loop, `iter_depth_first`) run per man. Both must keep
  calls and posteriors bit-identical (`tests/test_bayesian_paths.py`, the C8 byte comparison).
- **I5** Runtime T2T lift mutates shared SNPs and lifts all 3.2M _(PD-5, AI-11)_: calls are identical; F1
  makes it moot.
- **G3** Clade posteriors along the path _(PR-8, PR-2)_: the long-term form of G9 and A14b.
- **G5** `calibrated_confidence` _(PR-6)_: only after K6b's harness has run.
- **H3** Per-read likelihood and per-sample damage _(PG-8, PG-2)_: needs BAM damage estimation; G8 first.
- **O3** `AGENTS.md` _(AI-15)_: deferred by the 2026-12-10 decision.
- **H5, H7** Multi-sample `batch`; `batch` parity (`--sample`, BAM, `--isogg`, JSON) _(PD table)_: features,
  not defects.
- Calibrate PG-2 on a small real non-UDG BAM set with published haplogroups _(PG release)_: needs licensed
  data.
- **A9c** ISOGG labels where ISOGG and YFull disagree _(A9b reviews)_: J-L24 (1,424 nodes) keeps `J2a1a1b3` from
  a clear 28-to-5 vote although its own name-SNP says `J2a1a4`, so its subtree's own `J2a1a1b2a1...` labels are
  refused; E-L791 (232 nodes) went from 21 labels to `E1b1b1b2a1a4` because ISOGG places its subclades under
  `a6` and the parent label is exact. Needs a rule for a clear vote against the node's own name-SNP, and for a
  subtree whose own labels confirm each other under an exact parent. `scripts/isogg_nesting_report.py` counts
  both (runs and inherited).

- **C5 extraction speed** (V4, 2026-12-14): `scripts/downsample_agreement.sh` extracts the tree sites with
  `bcftools view -R work/tree_sites.tsv`, which index-jumps once per site; with 409,951 sites it had read 161 GB
  of decompressed input from a 9 GB VCF after 26 minutes, and took 3 h 34 min at 100% of one core (bcftools 1.19, popmix-fast).
  Streaming with `-T` took 339 s on the same VCF and site list but is not the same extraction: 109,101
  records against `-R`'s 109,081 (sha256 of the records `ef235b67...` against `44c9d6c9...`; headers equal
  apart from the `##bcftools_` lines), and C5's published men and shares rest on `-R`'s 109,081. The test
  deleted both VCFs, so which 20 records differ, and why, is unknown. Two guesses, neither checked: records
  that overlap a site but start before it (indels, multi-base REFs), which `--targets-overlap 1` and
  `--regions-overlap 1` may treat differently; or records `-R` drops or merges where regions are adjacent.
  To settle it (one VM job, ~15 min): fetch the VCF again, run `-T`, list its records whose POS is not a tree
  site, run `-R` on just those regions, compare positions and counts, and delete the VCF. The change tried:

  ```diff
  -bcftools view -R work/tree_sites.tsv "$DOWNLOAD/chrY.vcf.bgz" -Ou \
  -  | bcftools annotate -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ -Oz -o work/all.vcf.gz
  +bcftools view --threads "$BCF_THREADS" -T work/tree_sites.tsv --targets-overlap 1 \
  +  "$DOWNLOAD/chrY.vcf.bgz" -Ou \
  +  | bcftools annotate --threads "$BCF_THREADS" \
  +    -x INFO,^FORMAT/GT,FORMAT/AD,FORMAT/DP,FORMAT/GQ -Oz -o work/all.vcf.gz
  ```

  with `BCF_THREADS=${BCF_THREADS:-8}` after the required-variable check.

Open items in `TASKS.md` that no 2.2 report raised carry over unchanged, among them E1, E5, G4, G6, G7, H1,
H2, H4, H6, H8-H10, L10, M5, O1 and O2.

## Test tiers

Today: 662 passed, 9 skipped, 7.4-8.2 s serial, 3.8 s at `-n 4`; CI jobs run 40-100 s but wall time is
11-17 min because of macOS queueing (SR-4, PD, AI).

| Tier | Item | Cost | Task |
|---|---|---|---|
| Every push, Linux, < 3 min wall | `lint`: black, ruff, mypy, shellcheck, pinned tools | ~30 s | K5 |
| | `test` x2 (3.11 min pins, 3.14 latest); macOS 3.12, not required on PRs, `-n auto -W error`, coverage gate on one | ~45 s each | K5, K4 |
| | `dist`: build, `twine check`, wheel runs `classify` and `batch`, sdist tests | ~60 s | L7 |
| | `pipelines-dry`, only when `pipelines/**` changes | ~60 s | L9 |
| | New fast tests, all in `test` (target < 15 s serial total): option matrix ~1.5-3 s, simulation slice ~3 s, determinism ~2 s, threads-2 setup error ~2 s, BAM = VCF ~0.5 s, min-evidence ~0.5 s, filter boundaries ~0.3 s, drift ~0.3 s, golden ~0.2 s, plus chain direction, HTTP resume, ISOGG nesting, damage-rescale, `-o` guard, high-coverage `--ancient` | ~+15 s serial | K2, K6, M1b, B5b, A11b, A14b, G2, K7, K10, K8, A1b, B3b, A9b, A8b, B8, B6b |
| Per merge batch, VM (~15-20 min; reports estimate 10-15 min, PG ~10, AI up to 40) | Full-tree simulation, 3 builds, accuracy and off-lineage gates, golden TSV diff | ~5-10 min | K6b |
| | Equivalence at scale: `classify` = `batch` = API, threads 1 = 8, VCF = BAM, T2T CSV = runtime lift | ~2 min | K2 |
| | T2T and GRCh37 marker positions on the real lifted CSVs | ~1 min | A1b |
| | Full-tree ISOGG nesting count with a falling ceiling | < 1 min | A9b |
| | Pipelines end to end against the PR's wheel | ~5 min | L9 |
| | Performance record vs baseline (startup, RSS, per-sample, batch, BAM) | ~5 min | K11 |
| Nightly | macOS 3.12 job; full Python 3.11-3.14 matrix | GitHub | K5 |
| | Mutation run on `classifier.py`, `bayesian.py`, `scoring.py`, CLI wiring | ~30-60 min (GitHub) | K4 |
| VM, when a batch touches `bayesian.py`, `scoring.py` or the filters; and at release | Calibration grid, reliability bins and ECE | ~30-40 min | K6b |
| Weekly | Live `download --t2t` from upstream, classify the golden subset | ~5 min | K9 |
| Release only | Re-run AADR, 1kG and both gnomAD sets at the release commit, diff `calls.tsv` | ~1.5 h (VM) | C8, C7 |
| | AADR re-score per configuration | in the above | C4b |
| | Down-sampled gnomAD accuracy | ~1 h (VM) | C5 |
| | Whole-chrY 30x BAM and whole-chrY gVCF end to end with `/usr/bin/time` | ~10 min (VM) | K11 |
| | Reproducible build (two builds, same sha256); publish `needs:` CI; rc from TestPyPI classifies | ~5 min | L7 |
| | Pipelines with the published biocontainer, after the bioconda merge | ~5 min | L9 |

## Fixed since the first review

A1 (classify-time lift), A2, A3, A4, A5, A6, A7, A8 (likelihood and heuristic filter), A10, A12, A13, A14
(dilution), A15, A16 (when the header gives a chrY length), A17, A18, B1, B2 (allele matching), B4, B7, C2, C3
(superseded by rendered tables), C4, C5 (wording), C6 (test), D1, D2, D6, E2, E4, F7 (tree positions), G1, I3,
K1, L1, L2, L3, L4, L8, M4; partly: B3, B5, B6, I1, I5, K2, K4, K5, L6, L7, M1, H7.
