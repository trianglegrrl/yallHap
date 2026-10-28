# Review PR: statistics and the honesty of the claims

Reviewer: PR (statistical genetics). Repo: `/Users/alaina/projects/yallHap` @ d94e484 (v1.0.1). Repository not modified.

## Scope, setup and caveats

- I used the scratch venv and reference data in `.../scratchpad/refdata` (YFull tree with 69,676 nodes; YBrowse hg19 with 301,775 SNPs; hg38). **None of the validation data was available**: no 1kG VCF, no AADR VCF/annotations, no gnomAD, no `results/` directory. So I could not re-run the published benchmarks. Where I say "reviewer-verified" I mean one of three things: I ran the code on real reference data with synthetic genotypes, I recomputed the arithmetic, or I traced a control-flow fact that has no ambiguity. Which one is stated for each finding.
- Scratch scripts are in `/private/tmp/claude-501/-Users-alaina-projects-yallHap/1c4ede79-34ea-47e9-bd5f-da7123a9438c/scratchpad/PR/`:
  - `exp_setup.py` loads and caches the tree and DB.
  - `exp1.py` writes a synthetic 5-sample GRCh37 VCF for a true R-L21 and compares `classify`/`classify_batch` × heuristic/Bayesian. Output is in the transcript and reproduced below.
  - `exp2.py` is a simulation study: 100 random true haplogroups per condition, densities 100/20/5/1 %, symmetric genotype error 0.5 % or 3 %. Output: `exp2_n100.txt`.
  - `exp3.py` re-scores the "wrong" samples listed in the results JSONs by their tree relationship.
  - `stats_check.py` holds the CIs, weighted totals and McNemar sensitivity.
- Simulation caveats: genotypes are generated from the tree itself (a perfect-tree, perfect-polarity world). It uses only tree positions without allele conflicts (137,160 positions), has no damage, and uses symmetric errors. That is the most favourable case for any tree-walker, so failures seen here are a lower bound on failures in real data.

Run any experiment with `S=<scratchpad>; cd $S/PR && $S/venv/bin/python exp1.py R-L21` (or `exp2.py 100`, `exp3.py`, `stats_check.py`).

---

## Findings

### P0-1. "Bayesian" validation results never ran the Bayesian classifier
- **Severity:** P0 (false claims)
- **Where:** `src/yallhap/classifier.py:346-477` (`classify_batch`). Every benchmark uses it: `scripts/run_benchmarks.py:437,443,714,764`, `scripts/validate_aadr_stratified.py:268`, `scripts/power_analysis_ancient.py` (the `classify_batch` call), `scripts/gather_validation_and_comparative_data.py:479`.
- **What's wrong:** `classify_batch` always calls `_score_haplogroups` + `_find_best_haplogroup`, the heuristic path. It never checks `self.bayesian`. `git log` shows no commit in which `classify_batch` referenced `bayesian` (checked all 7 revisions, 2025-12-25 → 2026-01-21). Every number labelled "Bayesian", "yallHap-Bayes" or "Bayesian ancient" from these scripts is therefore a heuristic number:
  - README:26, 35-38, 524: 90.7 % vs 88.3 %; "+12-24 pp at 4-10 %"; "71.7 % vs 52.4 %".
  - VALIDATION_TESTING:13, 17-23, 33-39, 205-213, 355-357.
  - The claim "on modern samples both modes produce identical results" (README:524, VALIDATION:39, 357). They are identical because they are the same code. Further evidence: the doc tables give identical runtimes (314 s/314 s; 1,508 s/1,508 s; 1,367 s/1,367 s) and identical mean confidence (0.994/0.994, 0.991/0.991). Also, `run_benchmarks.py:816,833,847` assigns the *heuristic* `all_confidences` mean to the Bayesian result.
- **What the AADR "Bayesian gain" actually measures:** `validate_aadr_stratified.py:246-260` sets `heuristic_tv` = `transversions_only=True, ancient_mode=True` and `bayesian_ancient` = `ancient_mode=True` (transitions kept, only derived C>T/G>A dropped). The +19.3 pp at 4-10 % is therefore most plausibly **transversions-only vs damage-filtered-transitions within the heuristic**, not Bayesian vs heuristic. The attribution of the delta is inference. That Bayesian was not run is verified. In `run_benchmarks.py:664-677` the two AADR classifiers differ only by `ancient_mode`, which is redundant under `transversions_only`. That script should give identical calls for both "modes", so the published differing numbers cannot have come from it as written.
- `classify_batch` also silently ignores `min_depth`/`min_quality` and never reads AD (`classifier.py:416-424` builds `Variant` without `allele_depth`, and applies no DP/GQ filter). So `min_quality=0 if bayesian` in the validation scripts is a no-op too.
- **Evidence:** reviewer-verified (ran it). On the synthetic VCF, `HaplogroupClassifier(bayesian=True).classify_batch` returns exactly the heuristic call for all 5 samples, with `posterior=None` and an empty credible set. `classify()` on the same data returns a different Bayesian answer:
  ```
  [batch full]  bayes classify_batch  hg=R-S461 conf=1.0000 post=None   == heur classify_batch
  [sample full] bayes classify         hg=R-L21  conf=0.4995 post=0.4995 cs95=[R-L21, R-L21*]
  ```
  Command: `exp1.py R-L21`.
- **Fix:**
  1. Route `classify_batch` through `_classify_bayesian` when `self.bayesian`. Apply the same DP/GQ filters as `_read_variants`, and read AD.
  2. Add a test asserting `classify_batch(...)[i].to_dict() == classify(..., sample=i).to_dict()` for every mode.
  3. Re-run every benchmark and withdraw all "Bayesian" numbers, deltas and recommendations ("Bayesian recommended for 4-10 %") until then.
  4. Fix P0-2 first, or the re-run will be catastrophic.

### P0-2. Bayesian likelihood counts no-calls (and third alleles) as ancestral evidence, giving ROOT with posterior 1.0
- **Severity:** P0 (wrong results)
- **Where:** `src/yallhap/bayesian.py:173-199`, `scoring.py:157-158`
- **What's wrong:** `is_derived = called_allele == snp.derived`. When GT is missing (`./.` → `genotype=None` → `called_allele=None`), or the called allele is neither ancestral nor derived, the site goes into the `else` branch. It adds `log(e/(1-e))·w`, a full ancestral penalty. Missing sites should contribute 0, as the docstring at line 175 intends for absent records.
- **Who hits this:**
  - The AADR VCF is written by `scripts/eigenstrat_to_vcf.py:252-266` with `./.` for every missing genotype. At 1-10 % density, 90-99 % of records are no-calls.
  - Any all-sites single-sample VCF (`bcftools call -m` without `-v`) has the same pattern.
  - Note: `_classify_bayesian`'s `snp_stats` correctly counts these sites as *missing* (`classifier.py:680-690`), so the output looks sane while the likelihood is wrong.
- **Evidence:** reviewer-verified. With 2 % of sites called and the rest `./.`, true R-L21, 51 derived calls on the true path, the documented recommended aDNA command (`yallhap classify ... --ancient --bayesian`) prints `"haplogroup": "ROOT (Y-Chromosome \"Adam\")", "confidence": 1.0`, with `qc1..qc4 = 1.0` and exit code 0. In simulation (`exp2.py`, 20 % density, remainder as no-call records, n=33), 33/33 calls were an ancestor of the truth with top posterior 1.000 and P(exact)=0.000. The same samples with absent records instead of no-call records give 35 % exact and a mean top posterior of 0.197.
- **Compounding metric bug:** the root's name begins with "R". `compare_haplogroups` (`run_benchmarks.py:360-365`) and the AADR loops (`:722-727`, `:772-777`) compare first letters, so a ROOT call is scored **correct** for every R sample (645/2000 = 32 % of the AADR JSON truth set). `validate_aadr_stratified.py:294` excludes `"ROOT"` by exact string, which does not match `ROOT (Y-Chromosome "Adam")`.
- **Fix:**
  1. In `compute_branch_likelihood`, `continue` when `variant.called_allele is None`.
  2. Treat `called not in {anc, der}` as missing, or as an explicit "other allele" with its own error probability.
  3. Add regression tests with `./.` records.
  4. Make the metric reject the root explicitly (e.g. `called == tree.root.name`).

### P0-3. The coalescent prior is a no-op, so "uniform vs coalescent" results compare uniform with uniform
- **Severity:** P0 (false claim in the Zenodo bundle)
- **Where:** `src/yallhap/bayesian.py:63-77`. Consumers: `scripts/test_coalescent_priors.py`; `ZENODO_MANIFEST.md:104` ("results/coalescent_prior_comparison.json — Uniform vs coalescent prior comparison (200 samples)").
- **What's wrong:** the edge length is read from `getattr(node, "_snp_count", None)`. Nothing in `src/` ever sets `_snp_count` (`grep -rn _snp_count src` finds only this read). `Node` is a plain dataclass with no such field (`tree.py:19-39`). So `has_snp_counts` is always False and the function returns the uniform prior. The only test that exercises the coalescent branch sets `_snp_count` by hand (`tests/test_bayesian.py:678-679`), and its assertion `sum(prior.values()) - 1.0 < 1e-6` (line 688) lacks `abs()`, so it passes for any sum ≤ 1. There is also no CLI option for the prior at all.
- **Evidence:** reviewer-verified. On the real tree, `compute_coalescent_prior(tree,"uniform")` vs `"coalescent"` gives max |diff| = 0.000e+00 over 69,676 nodes (`exp1.py`, first line). In addition, `test_coalescent_priors.py` drives everything through `HaplogroupClassifier`, and through `classify_batch` it would not even reach the Bayesian code (P0-1). Note: the comparison would also be meaningless under P0-2.
- **Fix:**
  - Derive the edge length from `len(node.snps)`, or better from the count of *mapped* SNPs plus a pseudo-count.
  - Add a test on a real `Tree.from_dict` asserting non-uniformity.
  - Remove `coalescent_prior_comparison.json` from the Zenodo manifest, or label it as uniform vs uniform, until it is re-run.

### P0-4. The heuristic "confidence" is not a probability, yet it is documented and labelled as one
- **Severity:** P0 (false claim; misleads users)
- **Where:**
  - `classifier.py:844-862`: `confidence = geomean(qc1,qc2,qc3)`, then stored as `qc4_posterior`.
  - `classifier.py:989-1011`: "alternatives" with key `"posterior"` = derived/(derived+ancestral) of any node above 0.5.
  - README:11 ("Likelihood-based confidence scores"), README:394 ("QC4 Posterior — Overall posterior probability from likelihood calculation"), README:31 / VALIDATION:176 ("Mean confidence: 0.994" presented alongside accuracy).
- **What's wrong:**
  - The heuristic computes no likelihood. QC2 is the terminal node's derived fraction, QC3 returns 1.0 when no ancestor has data (`:958`), and QC1 counts a node as "matching" if it has ≥1 derived call even with 10 ancestral (`:984`).
  - A **single derived SNP gives confidence 1.0000**, because the fallback chain at `:892-900` ends with `or candidates`.
  - Confidence does not track the amount of evidence. In simulation, mean heuristic confidence was 0.983 at 100 % density and 0.991 at 1 % density, while exact-node recovery went from 32 % to 0 %.
  - The "alternative_calls" list is dominated by the call's own ancestors (A0-T, A1, A1b, CF, GHIJK, each with "posterior" 1.0). Those are not alternatives.
  - The 1kG JSON pairs mean confidence 0.994 with 8.84 % exact match. The AADR JSON pairs 0.961 with 86.8 % first-letter accuracy.
- **Evidence:** reviewer-verified.
  - `yallhap classify synth_R-L21.vcf.gz --sample one_derived --min-depth 1 --format tsv` prints `R-L21 1.0000 1.0000 1.0000 1.0000 1.0000 1 0 3` with exit 0.
  - Simulation figures are from `exp2_n100.txt`.
  - In AADR, the call `A-Y25015` was made with `derived: 1` (`validation_aadr_2000_filtered.json`, sample mondal_RAI-15.SG).
- **Fix:**
  - Rename the heuristic score (e.g. `support_score`) and stop calling QC4 or the alternatives a "posterior".
  - Document the formula, and say plainly that it is not calibrated.
  - Gate calls on minimum evidence: require ≥k derived on the terminal branch and on the path, or report the deepest node that meets k.
  - Emit an explicit `low_evidence` flag (see Features).

### P0-5. Headline numbers are mutually inconsistent and cannot be regenerated by the documented commands
- **Severity:** P0 for a paper/Zenodo release
- **Where:** README:19-46; VALIDATION_TESTING:9-24, 28-37, 160-213, 434-459; REFERENCE_DATA:7-13, 83-90, 120-127, 296-301; `scripts/calculate_significance.py:73-109`; root JSONs.
- **Problems** (all reviewer-verified by arithmetic or code reading; `stats_check.py`):
  1. **AADR n:** the five bins of Table 3 (`calculate_significance.py:74-78`) sum to **7,343**, not 7,333. Their 1-4 % and 4-10 % rows sum to 1,214, but VALIDATION:18 says 1-10 % n=**1,204**. Supplementary S3 also gives n=1,214 for the same 1-10 % "Overall". Either 10 samples are double-counted, or a different exclusion (the 10 NA calls?) was applied in different tables.
  2. **Three AADR headline sets that disagree:**
     - REFERENCE_DATA:10 says 1,991 samples at 88.65 % (= 1765/1991).
     - `validation_aadr_2000_filtered.json` says 2,000 at 86.8 % (1736/2000, with 10 NA in the denominator; 1736/1990 = 87.2 %).
     - README says 7,333 at 88.3/90.7 %.
     None of these is reproducible from another.
  3. **gnomAD n:** the README table says 1,231 at 99.9 % (CI 99.5-100). README:42-45 says "200 samples randomly selected", with CI 98.17-100 %, which is exactly the Clopper-Pearson interval for **200/200**. REFERENCE_DATA:11-13 says **10** samples at 100 %. It cannot be all three.
  4. **1kG CI:** README:25 gives 99.3-100 %. VALIDATION:11 gives 99.2-99.9 %. For 1230/1233, Clopper-Pearson is 99.29-99.95 % and Wilson is 99.29-99.92 %. The upper bound cannot be 100 % when k<n. The interval method is never stated.
  5. **Reproduction commands cannot give the documented n:**
     - `run_benchmarks.py --threads 12` "exactly as used for the paper" (VALIDATION:142-146) has `--aadr-samples-per-bin` default 300 (`run_benchmarks.py:1328-1330`), so it gives ≤1,500 AADR samples, not 7,333.
     - VALIDATION:197-213 runs `validate_aadr_stratified.py --samples-per-bin 500` (script default 100, `:396`) yet labels the table "full dataset" with n=4,101 in one bin. Both statements cannot be true.
  6. **No script in the repo writes `validation_1kg_full.json` or `validation_aadr_2000_filtered.json`.** No file contains the keys `more_specific`, `na_calls` or `ground_truth_filter`. They were committed by b67d05a ("authoritative stats") with no generator.
  7. **Stale results:** VALIDATION:28 says results were generated with "yallHap v0.2.0" on 2025-12-27. The package is now 1.0.1, and BAM support and other classifier changes have landed since.
  8. **The "+12-24 pp at 4-10 %" claim** (README:38,211; VALIDATION:23,39,213,357) contradicts the repo's own Table S3: 4-5 % +23.8, 5-6 % +23.8, 6-7 % +21.4, 7-8 % +20.4, **8-9 % +12.9, 9-10 % +6.6**. The range is +6.6 to +23.8, and it is not a Bayesian effect anyway (P0-1).
  9. **Mixed-up exclusions:** the "Overall" rows are n-weighted over full bins in Table 3 but over subsampled bins in S4 (n=3,217 with 400/bin caps). So S4 "Overall 90.1/92.6 %" is not a population figure.
- **Fix:**
  - Add a single `make validate` that regenerates every number in README/VALIDATION/REFERENCE_DATA/paper from raw inputs into `results/*.json`, with the yallHap version, git SHA, tree hash and full CLI args stored in each JSON.
  - Generate the doc tables from those JSONs, not by hand.
  - State n, exclusions (NA, ROOT, non-"X-YYYY" truth names) and the CI method next to every percentage.
  - Delete or regenerate the orphan JSONs.

### P1-1. The accuracy metric is first-letter match, defined inconsistently, and both over- and under-states performance
- **Severity:** P1
- **Where:**
  - First letter: `run_benchmarks.py:360-365, 722-727, 772-777`; `validate_aadr_stratified.py:290-296`.
  - Leading-letter run, so "CT", "A0", "NO" are kept whole: `power_analysis_ancient.py` and `test_coalescent_priors.py` (`get_major_clade`).
  - Different NA handling in each: excluded from the denominator in `run_benchmarks.py:726`, counted wrong in `validate_aadr_stratified.py:294`, kept in the denominator in the AADR JSON (2000 incl. 10 NA).
- **What's wrong:**
  - The metric scores phylogenetically correct but shallow calls as wrong. Using the tree, **42 of the 50 listed AADR "wrong" samples are calls that are ancestors of the truth** (CT/F/K/P/BT/IJ for R/I/J/Q truths). Only 5 are incompatible, 2 are NA and 1 name is not in the tree (`exp3.py`).
  - In 1kG, HG03742 (truth NO-M2313, call K-Y28301) is counted wrong, but in this tree M2313 sits on K-M2335, an ancestor of K-Y28301. So the call is consistent and *more* specific.
  - Conversely, a call of "R" (or ROOT, P0-2) is "correct" for any R truth. In the AADR JSON, `less_specific` = 1,371/2,000 (68.6 %), so most "correct" calls are shallower than the truth.
  - The metric has ~20 classes and is dominated by a few: in 1kG, R 328, E 322, O 203 of 1,233.
  - "Exact match" is 8.84 % (1kG), 7.3 % (AADR JSON), 20.1 % (ISOGG). Those numbers belong in the headline table next to 99.8 %.
- **Evidence:** reviewer-verified (`exp3.py`; reading `validation_*.json`).
- **Fix:** replace this with a tree-aware ordinal outcome, computed after mapping the truth to a YFull node by its defining SNP (not by name):
  - exact
  - ancestor of truth (report the depth deficit, i.e. number of branches)
  - descendant of truth
  - incompatible
  - no call

  Report all categories with CIs. Keep "same major clade" only as a secondary column, and define it once in a shared module.

### P1-2. The ground truth is not independent, so these are concordance studies, not accuracy studies
- **Severity:** P1 (framing of claims)
- **Where:** README:19-27 ("Accuracy", "Validated against established datasets"); REFERENCE_DATA:17 ("gold-standard … ground-truth").
- **What's wrong:**
  - Poznik et al. 2016 assigned haplogroups from the **same** 1kG Phase 3 chrY call set that yallHap is run on. Agreement measures concordance between two classifiers on identical genotypes.
  - Much of the YFull tree's structure near 1kG lineages was itself derived from those genomes (suspected; YFull ingests public 1kG/HGDP data). That is training/test overlap: near-perfect concordance on 1kG/gnomAD (the same individuals re-sequenced) is expected and says little about novel samples.
  - AADR `Y_haplogroup` annotations come from heterogeneous per-publication pipelines, often on the same 1240k captures, with mixed ISOGG/YFull/SNP-only names (REFERENCE_DATA:85-90).
  - gnomAD samples are the same men as 1kG (REFERENCE_DATA:124), so it is not an independent replicate either.
- **Evidence:** suspected, based on the provenance as documented in the repo. I could not inspect the annotation files.
- **Fix:**
  - Call the metric "concordance with published calls".
  - Add a held-out evaluation: pedigrees/known paternal relationships, or samples with independently validated high-coverage calls.
  - Report concordance on a down-sampled version of high-coverage samples (truth = full-coverage call), which gives a clean coverage-response curve without nomenclature noise.

### P1-3. The significance tests use the wrong test on reconstructed counts with no multiplicity control, and they test the wrong comparison
- **Severity:** P1
- **Where:** `scripts/calculate_significance.py:38-66, 73-109`
- **What's wrong:**
  - Heuristic and "Bayesian" are evaluated on the **same samples**, so this is a paired design. The script uses an unpaired pooled two-proportion z-test. The correct test is exact McNemar on discordant pairs.
  - The counts are reverse-engineered from rounded, hard-coded percentages (`round(n*pct/100)`) rather than read from per-sample results.
  - 27 tests are run (6+10+11) with no correction. Bonferroni α would be 0.0019.
  - `scipy` is imported but is not a declared dependency (`pyproject.toml:30-37`), so the script fails in the project venv (`ModuleNotFoundError`, reproduced).
- **Sensitivity** (reviewer-verified, `stats_check.py`):
  - The 4-10 % gain (net +142 of 736) survives any discordant split: exact McNemar p ≤ 1e-14 even with 100 reverse discordances. So the statistics are not why the claim fails. The claim fails because the comparison is not Bayesian vs heuristic (P0-1).
  - 1-4 % (net +3/478) gives p ≈ 0.58-0.88: no evidence of a difference.
  - The 9-sample tool comparison (VALIDATION:267, "Bayesian 4/9 vs heuristic 1/9") has at best b=3, c=0, so exact McNemar p = 0.25.
- **Fix:**
  - Save per-sample paired outcomes.
  - Use exact McNemar with a Holm correction, and report the paired difference with a CI (e.g. Newcombe paired).
  - Read the inputs from the results JSON.
  - Add scipy to `[dev]` (or implement the exact binomial).

### P1-4. Bayesian posteriors are diluted across paragroup duplicates and unobserved subtrees, and are not calibrated
- **Severity:** P1
- **Where:** `bayesian.py:361-418` (hypothesis space = all 69,676 nodes, uniform prior); `bayesian.py:420-444` (credible set); `classifier.py:656-668`.
- **What's wrong:**
  - The hypotheses are tree nodes, but 25,918 nodes are `*` paragroups and 46,932 of 69,676 nodes have no SNP mapped on GRCh37. Every one of them has a path likelihood **identical to its parent**. So:
    - With perfect, complete data the posterior of the correct node is split with its `*` twin. True R-L21 gives `R-L21 0.4995, R-L21* 0.4995` (`exp1.py`).
    - With sparse data, mass spreads over every unobserved descendant, so the posterior measures subtree size under a uniform-over-nodes prior, not evidence.
    - Ties are broken by dict insertion order (`sort` is stable). That happens to favour parents, but only by accident.
  - Simulation (`exp2_n100.txt`, absent records, i.e. the best case after fixing P0-2):

    | density / error | exact | mean top posterior | P(compatible with truth) | incompatible |
    |---|---|---|---|---|
    | 100 % / 0 | 90 % | 0.467 | 0.754 | 0 % |
    | 20 % / 0.5 % | 35 % | 0.197 | 0.424 | 3 % |
    | 5 % / 0.5 % | 21 % | 0.081 | 0.191 | 14 % |
    | 5 % / 3 % | 18 % | 0.125 | 0.178 | 37 % |

    These posteriors are badly mis-calibrated in both directions. At full data, calls with top posterior 0.4-0.5 are exact 90 % of the time, so they are under-confident. At 5 %/3 % error, 2 incompatible calls had posterior ≥ 0.95. Under sparse, noisy data the Bayesian call is *more often incompatible* than the heuristic (37 % vs 0 %), because single error-flipped sites in a sister subtree carry ±2.9-6.9 log-units each.
  - The likelihood is a tempered pseudo-likelihood: each site's log-LR is multiplied by an ad-hoc `weight`. Missing GQ gives `quality_factor=0.5` (`scoring.py:104,169`), which halves every site in 1kG/AADR-style VCFs without GQ. There is also a `(support/0.7)^2` penalty. So "true posterior probabilities" (`bayesian.py:4`, `classifier.py:172`) overstates what is computed.
  - The ancient mode is an error-rate floor of 0.05 plus a 10 % weight reduction on derived C>T/G>A. Damage is not modelled per read/strand.
  - `transversions_only` and `damage_rescale` are silently ignored in Bayesian mode, because `_classify_bayesian` never consults them. So `validate_aadr_stratified`'s `bayesian_tv` mode is identical to `bayesian` by construction.
- **Evidence:** reviewer-verified (runs above; code trace for the ignored flags).
- **Fix:**
  - Define the hypothesis as "lineage terminates on branch b" over branches with ≥1 mapped SNP. Merge `X*` into X, or collapse uninformative nodes into their parent.
  - Use a branch-length prior (P0-3 fixed).
  - Use a proper per-site likelihood: P(obs | derived) from read counts and the error/damage model, not a weighted LLR.
  - Report the posterior at clade level: P(sample ∈ subtree(X)) = Σ over the subtree. That is the quantity users want, and it is monotone along the path.
  - Calibrate on simulated down-sampling and publish reliability diagrams.

### P1-5. The heuristic systematically under-resolves, and confidence does not reveal it
- **Severity:** P1
- **Where:** `classifier.py:884-900` (first filter requires ≥5 derived calls *on the candidate's own branch*), `:908-925`.
- **What's wrong:** with perfect, complete synthetic data, the heuristic recovered the exact node in **32/100** cases. The other 68 were ancestors, and the confidence was still 0.983. Example: true R-L21 (2 mapped positions) is called **R-S461, confidence 1.0** (`exp1.py`, sample `full`). Any terminal branch with <5 mapped SNPs can never be called while a ≥5-SNP ancestor exists. This is consistent with `less_specific` 491/1,233 (1kG) and 1,371/2,000 (AADR) in the JSONs.
- **Evidence:** reviewer-verified (simulation).
- **Fix:**
  - Choose the deepest node whose *path* evidence passes a threshold, rather than requiring the node's own branch to carry ≥5 derived calls.
  - Report "resolved to X; insufficient data below X (n branches unobserved)".

### P1-6. Output does not tell users when a call is weak or a fallback was used, and the exit-code docs are stale
- **Severity:** P1
- **Where:** `cli.py:404-413`, `_write_result` `cli.py:473-540`, README:376-385, `classifier.py:892-900`.
- **What's wrong:**
  - After d94e484 every non-NA call exits 0. That is reasonable Unix behaviour, but nothing replaces the signal: no `warnings`/`flags` field, no stderr warning, no indicator of which relaxation tier (`0.9/5` … `or candidates`) produced the call, and no count of derived sites on the terminal branch.
  - The ROOT/posterior-1.0 call above and the 1-SNP/confidence-1.0 call both exit 0 with all QC fields at 1.0.
  - README:380-382 still documents exit code 2 for confidence <0.95.
  - `snp_stats` changes meaning between modes. The heuristic reports counts for the called node only (`5/0/0`). The Bayesian mode counts all 301,775 DB SNPs (`informative_tested: 301775`). The same TSV columns are used for both.
  - In Bayesian mode qc1-qc3 are just copies of the posterior (`classifier.py:700-705`).
- **Evidence:** reviewer-verified (CLI runs shown above, exit codes captured).
- **Fix:**
  - Update the README exit-code table.
  - Add a `call_status` field (`ok` / `low_evidence` / `fallback` / `no_call`) and a `warnings` list.
  - Optionally add `--fail-on-low-confidence` for users who want the old behaviour.
  - Make `snp_stats` mean the same thing in both modes: path-level and terminal-branch counts.

### P1-7. The validated configuration is not the one users run by default
- **Severity:** P1
- **Where:** `classify_batch` applies no DP/GQ filter (`classifier.py:409-425`). The CLI defaults are `--min-depth 10 --min-quality 20` (`cli.py:187-198`).
- **What's wrong:** 1kG Phase 3 is ~4× (REFERENCE_DATA:9). The published 99.8 % was obtained with *no* depth filter through `classify_batch`. A user who runs `yallhap classify` on the same data with defaults drops every site with DP<10 (and every GQ<20 where present). That configuration was never validated.
- **Evidence:** suspected for the size of the effect (no 1kG data here). Reviewer-verified that the filters differ (code).
- **Fix:** validate the CLI defaults themselves (or change them), and include the exact CLI arguments in each results JSON.

### P1-8. `--estimate-contamination` crashes, and `--max-tolerance` does nothing but is echoed into the output
- **Severity:** P1 / P2
- **Where:** `cli.py:378` calls the nonexistent `classifier._get_variants`. `cli.py:269,396` accepts `max_tolerance`, which is never used (`traverse_with_tolerance`, `classifier.py:20`, has no caller).
- **Evidence:** reviewer-verified: `yallhap classify ... --estimate-contamination` gives `Error: 'HaplogroupClassifier' object has no attribute '_get_variants'`, exit 99.
- **Fix:** use `_read_variants`. Wire up `max_tolerance` or remove the option, and do not write `max_tolerance` to the output unless it was applied.

### P2-1. The ISOGG "compatible" figure (96.3 %) is a lenient string-prefix metric
- **Where:** `run_benchmarks.py:84-117`; VALIDATION:273-302.
- **What's wrong:** "Compatible" = exact (20.1 %) + prefix (76.2 %). A prefix match in either direction counts, so a call of "R1" for truth "R1b1a1b1a1a" scores the same as an exact call. The ≥4 % density cutoff for this table appears to have been chosen after inspecting the stratified results (suspected; no pre-registration). The doc also argues that some "mismatches" are correct (H→F, Q→P), which is the same tree-relation point as P1-1, but applied in one direction only.
- **Fix:** use the tree-relation categories, report the depth difference, and report the result without the density cutoff alongside.

### P2-2. `power_analysis_ancient.py` is not a power analysis and evaluates the wrong mode
- It tabulates accuracy among calls above confidence thresholds (selective accuracy/coverage). That is a useful analysis, but it is mis-named. Because it goes through `classify_batch`, it uses heuristic confidence while labelled "Bayesian ancient". Since heuristic confidence is ≈1 regardless of evidence (P0-4), thresholds will barely change retention. Rename it to "selective-accuracy curve" and re-run after the P0 fixes. Evidence: code trace.

### P2-3. The tests do not pin the statistical behaviour
- There is no test of `classify_batch` == `classify`, none for no-call handling in Bayesian mode, none for coalescent ≠ uniform on a real tree, and none for posterior monotonicity along the path. Test `tests/test_bayesian.py:688` lacks `abs()`. Add property tests (simulation from the tree, as in `exp2.py`) asserting minimum exact-recovery at 100 % density and P(compatible) behaviour.

### P2-4. Minor statistical presentation issues
- `same_major_lineage_pct` is stored as 99.7566909975669: report the interval, not 13 significant figures.
- "Mean derived SNPs" is reported without any spread measure.
- `_calculate_path_score` uses a substring test (`major in ancestor`, `classifier.py:946-947`). For an I call it matches "HIJK", "IJK" and "IJ", so QC3 depends on the naming convention.

---

## Features for honest reporting and statistical rigour

1. **Clade-level posteriors and a nested credible path.** Report P(sample ∈ subtree(X)) for every node on the MAP path. The "call" becomes the deepest node with clade posterior ≥ τ (user-set, default 0.95). This credible-path output replaces the current flat list of node names, which mixes mutually exclusive leaves and paragroup duplicates.
2. **Calibration as a shipped artefact.**
   - Build a simulation harness, extending `exp2.py`: draw a true node, down-sample sites to a target density, inject errors and damage (C>T/G>A at strand-aware rates), and record outcomes.
   - Publish reliability diagrams and expected calibration error per density bin. Fit a post-hoc isotonic/Platt map from raw score to empirical P(compatible), and expose `calibrated_confidence` for both modes.
   - Re-check calibration on down-sampled high-coverage gnomAD samples (truth = full-coverage call).
3. **Per-call diagnostics block in the JSON/TSV:**
   - Called, derived and ancestral counts at the terminal branch, and along the path.
   - Number of path branches with zero observed sites, and the deepest *observed* derived node.
   - Count of conflicting (ancestral-on-path) sites, with their names.
   - Count of transition sites used/excluded, and the selection tier used (`fallback=true`).
   - `call_status` ∈ {ok, low_evidence, fallback, no_call} plus human-readable `warnings` (e.g. "call supported by 1 derived SNP", "93 % of tree sites uncalled", "posterior spread over 412 unobserved descendants").
4. **Minimum-evidence policy:** for example, `--min-terminal-derived 2` and `--min-path-derived 5`. If unmet, back off to the deepest ancestor that meets the policy and say so in `warnings`, rather than returning the deeper node with confidence 1.0.
5. **Proper per-site likelihood:**
   - Use P(reads | allele) from AD with a base-error term, and an aDNA damage term applied only to C→T (forward) and G→A (reverse) observations, so ancestral observations are not penalised.
   - Treat no-calls as no information.
   - Fit or estimate the error rate from the sample: the conflict rate on high-confidence backbone sites gives a per-sample ε̂, which can be reported.
6. **Contamination/mixture flag:** a two-lineage mixture likelihood, or at least the fraction of sites with minor-allele support, reported per call (and fix the crash in P1-8).
7. **Reproducible validation pipeline:** one command that regenerates every published number into versioned JSON (git SHA, tree hash, SNP-DB hash, CLI args, n, exclusions, CI method). Doc tables are rendered from those JSONs, and a CI check fails if the docs and the JSONs disagree.
8. **Tree-aware evaluation library** shared by all scripts: map the truth to a node by its defining SNP, compute the ordinal outcome (exact/ancestor+depth deficit/descendant/incompatible/no-call), and add paired McNemar/Holm comparisons and Clopper-Pearson CIs. This replaces the four divergent `get_major_clade`/first-letter implementations.
9. **Coverage-response curves:** down-sample 1kG/gnomAD high-coverage samples to fixed numbers of called informative sites (10, 25, 50, 100, 250, …). Report the resolution depth achieved and the incompatible rate, which is more meaningful to users than "variant density".

---

## Summary counts
- P0: 5 (P0-1 … P0-5)
- P1: 8 (P1-1 … P1-8)
- P2: 4 (P2-1 … P2-4)
