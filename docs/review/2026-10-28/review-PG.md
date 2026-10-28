# yallHap review — PG (population genetics / Y phylogenetics / aDNA)

Scope: scientific correctness of classification, plus data currency. Repository was not modified.
Environment: venv at `.../scratchpad/venv` (yallHap editable, v1.0.1), reference data downloaded fresh
via the tool's own `download` URLs into `.../scratchpad/refdata` on 2026-10-28
(YFull `current_tree.json`, YBrowse `snps_hg38.csv` / `snps_hg19.csv`, pathPhynder
`211108.snps_isogg_curated{,.b38}.txt`). Scratch scripts: `.../scratchpad/PG/*.py`.
Simulated VCFs are built from the tool's own tree+SNP database, so the "truth" for each test sample is
by construction the set of derived alleles on the path to a chosen node — i.e. the best case the
tool could possibly be asked to handle.

Counts: **3 P0, 12 P1, 10 P2.**

---

## P0 — wrong results

### P0-1. T2T liftover runs the chain backwards; every `--reference t2t` position is wrong by ~1.8 Mb

`src/yallhap/snps.py:395-415` (`lift_to_t2t`), `scripts/download_liftover_chains.py:23-28`

`download_liftover_chains.py` fetches `chm13v2-grch38.chain` and saves it as `grch38-chm13v2.chain`;
`lift_to_t2t(chain, "grch38")` then feeds GRCh38 positions to `pyliftover` as if that chain mapped
GRCh38 → CHM13v2. It does not. In chain format the *target* (columns 3-6) is the coordinate system you
convert **from**, and for this file the target is CHM13v2:

```
chain 255 chrY 62460029 + 5594 40360 chrY 57227415 + 222370 245452 0
#          ^target = chrY 62,460,029 bp = CHM13v2     ^query = 57,227,415 bp = GRCh38
```

So the code hands GRCh38 coordinates to a CHM13→GRCh38 chain and labels the output "T2T".

Concrete failing input — R-L21 (`L21/M529/S145`), GRCh38 chrY:13,542,548:

| | position |
|---|---|
| `lift_to_t2t` output, stored as `position_t2t` | 12,634,736 |
| true CHM13v2 position (chain blocks inverted by hand) | **14,449,238** |

Error +1.81 Mb. Positions near the GRCh38 end simply return `[]` (57,000,000 and 60,000,000 both
convert to nothing, because they are past the end of GRCh38 but *within* CHM13v2 as a target), and
those failures are swallowed — `lift_to_t2t` only counts successes, so the reported
"Lifted N SNPs to T2T" looks healthy while the whole set is shifted. A genuinely T2T-aligned VCF will
score near-zero informative sites and return `NA`, or worse, hit unrelated SNPs.

Evidence: `reviewer-verified`.
```
curl -s -o g38.chain https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chain/v1_nflo/chm13v2-grch38.chain
awk '$1=="chain" && $3=="chrY"' g38.chain | head -3
python -c "from pyliftover import LiftOver; lo=LiftOver('g38.chain'); print(lo.convert_coordinate('chrY',13542547))"
# -> [('chrY', 12634736, '+', 255)]
# inverse walk of the chain blocks: PG/exp (see report text) -> GRCh38 13542548 maps from CHM13v2 14449238
```

Fix: either download the correctly-oriented chain (`grch38-chm13v2.chain` from the
same bucket's `v1_nflo` set, i.e. the file whose target is GRCh38) or keep this file and reverse the
mapping. Two further things must be fixed in the same pass: (a) honour the `strand` field returned by
`convert_coordinate` — a `-` result means the block is inverted in CHM13 and the ancestral/derived
alleles must be reverse-complemented, which the current code never does (`new_chrom, new_pos, strand,
score = result[0]` and `strand` is discarded); (b) reject multi-hit conversions instead of taking
`result[0]`, and record/report the number of SNPs that failed to lift. Add a unit test that pins three
known chrY markers (e.g. M269, L21, M170) to published CHM13v2 coordinates.

### P0-2. A no-call (`./.`) is scored as an ancestral, branch-contradicting observation in Bayesian mode

`src/yallhap/bayesian.py:190-199`, via `src/yallhap/scoring.py:156-158`

`score_variant_with_ad` sets `is_derived = (variant.called_allele == snp.derived)`. For a missing
genotype `called_allele` is `None`, so `is_derived` is `False`, and `compute_branch_likelihood` takes
the `else` branch: `ancestral_count += 1` and `total_log_lik += log_ratio_ancestral * weight`. Missing
data therefore carries exactly the same weight of evidence *against* a branch as an observed ancestral
allele. (A position simply absent from the VCF is handled correctly — `variants.get(position) is None`
→ `continue`, neutral. Only explicit no-calls are mis-scored, which is the common case in joint-called
cohort VCFs and in pseudo-haploid aDNA callsets.)

Unit-level demonstration, one SNP of `I-FTB22815`:

```
derived call     -> logLR +3.45  derived=1 ancestral=0
ancestral call   -> logLR -3.45  derived=0 ancestral=1
no call ./.      -> logLR -3.45  derived=0 ancestral=1     <-- should be 0.00
```

End-to-end: 30 random terminal nodes, all-sites VCF where 93% of sites are set to `GT=./.` and 7% carry
the true call. Bayesian mode returned `ROOT (Y-Chromosome "Adam")` with **posterior 1.0** for 30/30
samples; the heuristic returned the correct lineage for 30/30. The bias is depth-dependent — a node
with 300 defining SNPs accumulates 300 × (−3.45) of fictitious contradiction while a node with 3
accumulates 3 — so the model is driven monotonically toward the root exactly when data are sparse,
which is when `--bayesian` is advertised as the recommended mode for ancient DNA.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp7.py`, `.../scratchpad/PG/exp16.py`.

Fix: in `compute_branch_likelihood`, skip the SNP when `variant.called_allele is None` (contribute 0),
and in `score_variant_with_ad` return a tri-state (`derived` / `ancestral` / `nocall`) rather than a
boolean, so callers cannot collapse "no data" into "ancestral". Also guard against the degenerate
all-missing case so that `posterior=1.0` on ROOT is reported as "no informative data", not as certainty.

### P0-3. Synonymous SNP names are counted as independent observations, so one read pileup can call a depth-44 terminal haplogroup at confidence 1.0

`src/yallhap/classifier.py:330-344` (`_build_position_index`), `src/yallhap/bayesian.py:293-305`

The YFull tree lists a branch's markers as synonym groups (`"L21/M529/S145"`, and comma-separated
groups within one entry). Both index builders split on `,` and `/` and append **one entry per name**,
keyed by name, with no de-duplication by genomic position. `R-L21` becomes
`[(13542548,'L21'), (13542548,'M529'), (13542548,'S145'), (5407010,'L459')]` — 4 entries, 2 physical
sites. `R-M269` has 304 entries at 106 unique positions (2.87×). Globally: 498,851 entries over
432,208 unique node-positions (1.15× on average, much higher on well-studied branches).

Every downstream threshold is stated in units of these entries, so the inflation is not cosmetic:
`_find_best_haplogroup`'s tiers require `derived >= 5` / `>= 3`, and `score_lineage_support` requires
`derived >= 3` per ancestor. Concrete failing input — a VCF containing **exactly one** variant record,
the single position shared by `V7235/FGC4316/ZS1851/Y8975`:

```
node J-Y8975 depth 44: 4 SNP entries, 1 physical position -> ['V7235','FGC4316','ZS1851','Y8975']
heuristic call: J-Y8975   reported derived count: 4   confidence: 1.000
```

One pileup, one allele, and the tool reports a terminal YFull subclade at full confidence with a
"derived=4" audit trail. In Bayesian mode the same single observation is multiplied in log space:

```
branch logLR with aliases  +27.61  (n=4)
branch logLR deduplicated   +6.90  (n=1)
```

e^20.7 ≈ 10^9 overstatement of the evidence from one read stack.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp17.py`, `.../scratchpad/PG/exp1.py`.

Fix: key both indices by `(position)` within a node, keeping the synonym list as metadata for display
only — i.e. `_node_to_snp_info[node]` should hold one tuple per distinct position, and
`BayesianClassifier._haplogroup_snps[node]` one `SNP` per distinct position. Then re-tune the
`derived >= 3/5` tiers, which were presumably calibrated against the inflated counts, and re-run the
validation numbers in README.md — they will move.

---

## P1

### P1-1. `--transversions-only`, `--damage-rescale` and `--ancient`'s damage filter are silently ignored under `--bayesian`

`src/yallhap/classifier.py:620-721` (`_classify_bayesian`) vs `:741-812` (`_score_haplogroups`)

The transversion filter, the damage-rescale logic and `_is_damage_like` all live in
`_score_haplogroups`, which `_classify_bayesian` never calls. `_classify_bayesian` passes only
`is_ancient` to `compute_posteriors`. `inspect.getsource(_classify_bayesian)` contains neither
`transversions_only` nor `damage_rescale`. So `--bayesian --transversions-only` — which the README
presents as the strictest aDNA mode, and which `scripts/validate_aadr_stratified.py:248` encodes as the
`bayesian_tv` validation arm — is identical to plain `--bayesian`. In my damage simulation the two
arms behaved identically (24/30 vs 23/30 on-path at 30% damage), confirming the flag does nothing.
The CLI accepts it without a warning.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp14.py` (part a), `.../scratchpad/PG/exp10.py`.

Fix: apply the site-eligibility filters where the sites are selected, not inside one scorer — filter
`variants` (or the per-branch SNP list) before both scorers, so every mode shares one definition of
"usable site". Until then, make `--bayesian` with any of these flags an explicit error rather than a
silent no-op, and re-label the `bayesian_tv` validation arm.

### P1-2. Deamination is only modelled in the false-derived direction; the false-ancestral direction (26% of all markers) is unhandled

`src/yallhap/classifier.py:809-812` (`_is_damage_like`), `src/yallhap/scoring.py:172-175`

`_is_damage_like` returns true only for `ancestral == "C" and called == "T"` or
`ancestral == "G" and called == "A"`, and `score_variant_with_ad` computes `damage_prob` only
`if is_ancient and is_derived`. Both cover only the case where damage fabricates a derived allele.
The symmetric case is just as common and more damaging to tree traversal: at a site whose polarity is
`T→C` or `A→G`, a genuinely derived C (or G) that deaminates reads as T (or A), i.e. as the
**ancestral** allele — a false contradiction on the sample's own path. Marker census of the GRCh38
database as indexed by the classifier:

```
transversion                                159,374
damage -> false derived  (filtered)         144,963
damage -> false ancestral (NOT filtered)    105,908   <-- 26% of 410,245 sites
```

Simulation: 30 random terminal nodes, 15% site ascertainment, pseudo-haploid calls, C/G alleles
deaminated at rate r:

| damage rate | heuristic `--ancient` on-path | Bayesian `--ancient` on-path |
|---|---|---|
| 0 | 30/30 | 30/30 |
| 0.1 | 30/30 | 27/30 |
| 0.3 | 30/30 | 23/30 |

The heuristic survives because a false ancestral only dilutes `qc2`; the Bayesian path takes −3.45 per
false ancestral and walks off the correct branch. Note this interacts with P0-2 — both are
"contradiction is cheap to fabricate, and the model treats fabricated contradiction as hard evidence".

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp10.py`.

Fix: in ancient mode, treat an *ancestral* call at a `T→C`/`A→G` site as damage-suspect too — either
drop it (symmetric with the current derived-side filter) or, better, give it a damage-aware likelihood:
`P(observe ancestral | on branch) = e + d` for damage-susceptible polarities rather than `e`. A
per-sample damage rate estimated from the data (see Feature 3) is preferable to the fixed
`--damage-rate 0.1`.

### P1-3. ISOGG mapping emits cross-clade labels: a single-candidate SNP lookup ignores the clade, and ambiguity is resolved by picking the longest string

`src/yallhap/isogg.py:255-256` and `:284-292`, reached from `to_isogg` `:370-376`

Two defects compose:

- `_get_isogg_for_snp` returns `candidates[0]` whenever `len(candidates) == 1`, *before* the
  `major_clade_hint` check. So a SNP name that exists in the ISOGG list under one clade only is accepted
  even when it contradicts the YFull clade. `to_isogg("R-DF90")` → **`I2b`**: `DF90` appears once in the
  pathPhynder list, attached to `I2b`, and the `R` hint is never consulted.
- `_find_isogg_for_node_snps` scores candidates by `len(isogg_hg)` — "most specific = longest string".
  Across a backbone node's hundreds of synonyms, one spuriously-matching deep label beats every correct
  shallow one. `to_isogg("NO")` → **`I2a1b1a2b1a2a1a1a1a2`** (20 characters) although every one of NO's
  own markers maps to `NO1[K1a1]`.

Checked against AADR v62 `v62.0_1240k_public.anno`, which carries both the YFull terminal call (col 28)
and the ISOGG v15.73 call (col 29) per sample, giving 2,452 distinct observed pairs:

```
exact                      4,462 samples
shallower prefix           1,766
deeper                     1,387
other mismatch               165
different major clade         53   <-- wrong clade letter
AADR YFull names not in the Dec-2025 tree: 623 samples
```

Worst offenders by sample count: `J-P58` → `J1a2a1a2` (AADR: `J1a2b`), 25 samples; `N-L708` →
`N1a1a1a` (AADR: `N1c1a1`), 13; `O-Y7080` → `O` (AADR: `I1a3b1a2~` — AADR's own call looks wrong here,
so this pair is not evidence against yallHap); `R-DF90` → `I2b` (AADR: `R1b1a1b1a1a2b1`), 5;
`NO` → `I2a1b1a2b1a2a1a1a1a2` (AADR: `NO`), 5.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp11.py`, `.../scratchpad/PG/exp12.py`.

Fix: (a) apply the clade constraint unconditionally — reject any candidate whose first letter conflicts
with the YFull major clade, including the single-candidate case, and fall through to the ancestor walk
instead; (b) replace "longest string wins" with a proper criterion: prefer the label of the node's own
`-SNP` name, then the modal label among the node's markers, then roll up to the parent; (c) sanity-gate
the final answer — if the mapped ISOGG label's clade letter disagrees with the YFull call, emit no label
rather than a wrong one. A regression test built from the AADR pairs above would pin this.

### P1-4. `--max-tolerance` is a no-op, and is echoed into the output as though it applied

`src/yallhap/classifier.py:20-90` (`traverse_with_tolerance`), `src/yallhap/cli.py:396`

`traverse_with_tolerance` — the pathPhynder-style traversal with ancestral-contradiction tolerance, the
one algorithm here that would actually reject a path on contradictions — is never called from anywhere
in `src/` (only `tests/test_path_traversal.py`). `--max-tolerance` is parsed, never passed to the
classifier, and then written into the JSON output alongside the real results:

```
mt 0   -> E-M2 1.0
mt 100 -> E-M2 1.0        # identical; JSON reports "max_tolerance": 0 / 100
```

A user tuning this parameter, or a reviewer reading the JSON, will believe contradiction tolerance was
applied. It was not: `_find_best_haplogroup` never rejects a candidate for having ancestral calls on its
path — ancestral counts only lower `qc1`/`qc2`/`qc3`, and the final sort key is
`(lineage_support, depth, derived)`.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp` CLI runs above.

Fix: wire `traverse_with_tolerance` into the heuristic path (it is the better algorithm) or delete it and
the flag. Do not keep emitting the parameter in the output while it is inert. Note the function also has
a bug of its own: it selects by `total_derived` summed over the path, which will always favour the
deepest path through the most heavily-genotyped backbone regardless of terminal support.

### P1-5. `--estimate-contamination` always crashes

`src/yallhap/cli.py:378`

Calls `classifier._get_variants(input_file, sample)`; no such method exists (the method is
`_read_variants`). Every invocation dies in the generic `except Exception` handler:

```
$ yallhap classify sample.vcf.gz -t yfull_tree.json -s ybrowse_snps_grch38.csv --estimate-contamination
Error: 'HaplogroupClassifier' object has no attribute '_get_variants'
```

Exit code 99, no result written. The feature is documented and has a test module
(`tests/test_contamination.py`) that tests the library function directly, so the CLI wiring was never
exercised.

Evidence: `reviewer-verified`.

Fix: `classifier._read_variants(...)`; add a CLI smoke test. See P1-11 for the estimator itself.

### P1-6. `--ancient` alone keeps `--min-depth 10`, so typical aDNA input classifies as `NA`

`src/yallhap/cli.py:285-299`

The depth/quality relaxation is gated on `ancient and bayesian`. With `--ancient` alone, the default
`--min-depth 10` and `--min-quality 20` survive, and `_read_variants` drops every call with `DP < 10` —
which is essentially all of an ancient sample. Same input, same tree, same database:

```
--ancient                 -> NA   {informative_tested: 0, derived: 0, ancestral: 0, missing: 0}
--ancient --min-depth 1   -> E-M2 {informative_tested: 446, derived: 3, ...}
```

The `NA` carries no explanation, and because the last commit made exit status 0 for non-failure cases a
pipeline will treat the empty result as a successful run.

Evidence: `reviewer-verified`.

Fix: relax the defaults for `--ancient` regardless of `--bayesian` (DP≥1, GQ≥0), and when every site is
filtered out, say so — report the number of candidate sites dropped by each filter instead of a bare
`NA`.

### P1-7. `classify_batch` is a different, weaker classifier than `classify` — and it is what every validation script uses

`src/yallhap/classifier.py:346-477`

`classify_batch` re-implements variant reading inline and diverges from `_read_variants` in four ways:
it applies **no** `min_depth` filter, **no** `min_quality` filter, never populates `allele_depth` (so AD
is unavailable downstream), and never dispatches to the Bayesian classifier — `classify_one` calls
`_score_haplogroups` unconditionally, so `bayesian=True` is silently ignored. Demonstration with one
multi-sample VCF in which S1's terminal-branch calls are `DP=2, GQ=5` (below the configured
`min_depth=10, min_quality=20`):

```
heur  classify(S1):      I-FTB21048  (terminal calls correctly filtered out)
heur  classify_batch:    S1 -> I-FTB22815   (filters not applied)
bayes classify(S1):      I-FTB21048  posterior 0.33
bayes classify_batch:    S1 -> I-FTB22815   posterior None   (Bayesian never ran)
```

This matters beyond the API: `scripts/validate_aadr_stratified.py:268`,
`scripts/gather_validation_and_comparative_data.py:479`, `scripts/validate_isogg_subset.py:181`,
`scripts/power_analysis_ancient.py:234` and `scripts/test_coalescent_priors.py:112` all construct a
classifier with `bayesian=True` / `min_quality=10` and then call `classify_batch`. The README's
headline comparisons — "90.7% Bayesian vs 88.3% heuristic" on 7,333 AADR samples, "+12–24 pp for
Bayesian ancient mode" — were produced through this path, so both arms almost certainly ran the same
heuristic scorer with no depth/quality filtering. The numbers need re-deriving before release.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp9.py`.

Fix: make `classify_batch` a loop over the shared machinery — build the per-sample `dict[int, Variant]`
(including AD) and hand it to one private `_classify_variants(variants, sample)` used by `classify`,
`classify_from_bam` and `classify_batch` alike. Then re-run the validation suite and update README.md.

### P1-8. `prior_type="coalescent"` is always uniform in production

`src/yallhap/bayesian.py:63-77`

`compute_coalescent_prior` reads edge lengths from `getattr(node, "_snp_count", None)`. `Node` is a
dataclass with fields `name, snps, parent_name, children_names, depth, formed, tmrca` — nothing ever
sets `_snp_count` outside `tests/test_bayesian.py:678-679`. So `has_snp_counts` is always `False` and
the function falls back to uniform:

```
uniform == coalescent: True      distinct coalescent prior values: 1
```

`scripts/test_coalescent_priors.py` therefore compares a mode against itself, and the CLI has no flag
for it anyway.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp13.py`.

Fix: use `len(node.snps)` — or, correctly, the number of *distinct positions* per P0-3 — as the edge
length, which is the quantity pathPhynder's `calculate.prior` uses. Note that a prior proportional to
edge length is not a coalescent prior; if the intent is to penalise the 69,676-way multiplicity of deep
leaves, say so and name it `--prior edge-length`. Relatedly, the uniform prior over all 69,676 nodes is
why correct calls come back with posteriors like 0.0027 and 95% credible sets of 351 haplogroups
(verified on the single-site case in P0-3) — the posterior as reported is not interpretable as
confidence in the call, because probability mass is split across every indistinguishable descendant.
Collapsing the credible set to the deepest node consistent with ≥95% mass would make it usable.

### P1-9. Heterozygous genotypes on a haploid chromosome are silently read as the first allele, losing the derived call with no flag

`src/yallhap/vcf.py:224-227`

`genotype = gt[0]` with the comment "Y chromosome is haploid, take first allele". For a diploid-called
Y (GATK on a male sample without `--ploidy 1`, or any pipeline that emits `0/1` at a contaminated or
mismapped site) `0/1` becomes `0` → ancestral, and `1/0` becomes `1` → derived. The call depends on
allele order in the GT field, not on the data. Demonstration: the 14 terminal-branch sites of
`I-FTB22815` set to `GT=0/1, AD=1,19` — i.e. 19 of 20 reads carry the derived allele:

```
heuristic -> I-FTB21048 (parent)   bayes -> I-FTB21048, posterior 0.50
control, same sites as 1/1 -> I-FTB22815 (correct, both modes)
variant inspection: genotype=0, called_allele='A' (ancestral), AD=(1,19), support_ratio=0.05
```

`support_ratio` is computed (0.05) and `Variant.is_ambiguous` would flag it, but neither is consulted by
the classifier (see P2-5), so the sample is quietly under-called with the derived evidence discarded and
no QC warning. On a haploid chromosome a het call is a red flag — contamination, a duplicated region,
an X-transposed segment — and should be surfaced, not resolved by field order.

Evidence: `reviewer-verified`. `.../scratchpad/PG/exp8.py`.

Fix: when a GT has >1 distinct non-missing allele, do not pick one. Either resolve from AD with an
explicit majority threshold (and record that the site was het), or treat the site as no-call and count
it. Either way, count het sites per sample and report them as a QC field — a sample with many is a
sample you do not trust.

### P1-10. Build mismatch between SNP database and `--reference` returns `NA` with no diagnosis

`src/yallhap/snps.py:160-170`, `src/yallhap/cli.py:305-311`

`_parse_ybrowse_gff_row` infers the build from the `seqid` column: `hg19`/`grch37` → grch37,
`hg38`/`grch38` → grch38, **anything else → grch38 by default**. The real files happen to differ
(`"hg19ChrY"` vs `"chrY"`), so the common case works, but any other source whose seqid is a plain
`chrY` — a T2T-coordinate CSV, a locally re-derived file — is silently stamped GRCh38. And passing a
correct file with the wrong `--reference` produces a clean-looking empty result:

```
hg38 CSV with -r grch37 -> NA 0.0 {informative_tested: 0, derived: 0, ancestral: 0, missing: 0}
same VCF, -r grch38     -> I-FTB22815 1.0
```

Zero informative sites is diagnostic of a configuration error, not of a difficult sample, and the tool
should not express it the same way it expresses a genuinely uninformative sample.

Evidence: `reviewer-verified`.

Fix: fail fast — after `_build_position_index`, if no tree node has any indexed position for the
selected reference, raise with the counts for all three builds ("0 positions for grch37; 432,208 for
grch38 — wrong `--reference` or wrong `--snp-db`?"). Replace the silent `else: "grch38"` default with an
error, and add an explicit `--snp-db-build` override.

### P1-11. Contamination estimator is biased toward zero and uses the wrong two alleles

`src/yallhap/contamination.py:54-89`

Three problems. (a) It averages the per-site minor-allele fraction over **every** site that passes the
depth filter, including the overwhelming majority that are monomorphic (minor count 0), so the estimate
is diluted by the ascertainment of the site list rather than estimating a rate — adding uninformative
sites lowers the answer. (b) It uses `allele_depth[0]` and `allele_depth[1]` as "ref" and "alt", so for
a multi-allelic record it compares REF against the *first* ALT and ignores the real second-most-common
base; for a BAM-derived `Variant` the AD tuple is `(ancestral_depth, derived_depth)` by construction
(`bam.py:376-385`), which is a different pair of alleles again. (c) The mean of per-site fractions is
not an estimator of a contamination rate; the standard approach is a binomial/ML estimate over
informative sites where the sample's own haplogroup state is known and the minor allele is the
*discordant* one, with a confidence interval.

There is also no estimate available for BAM input at all — `cli.py:371-375` prints
"Contamination estimation from BAM not yet supported" — which is the input where read-level minor
alleles are actually visible.

Evidence: `suspected` (code reading; the CLI path cannot currently be run at all because of P1-5, so I
could not measure the bias end-to-end).

Fix: restrict to sites where the sample's called haplogroup path predicts the allele, count discordant
reads against total reads across those sites, and report an ML rate with a binomial CI and the number of
sites — i.e. the ANGSD/hapConX-style quantity that AADR reports in columns 36-37 and that reviewers will
compare against. Support BAM input. Until it is fixed, consider hiding the flag rather than shipping a
number people will quote.

### P1-12. Data currency: the GRCh37 SNP database is frozen at December 2017 — and GRCh37 is the build the headline validation uses

`src/yallhap/cli.py:842-846`

The two YBrowse endpoints are live but are not maintained in step:

| file | Last-Modified | size | SNPs parsed | tree nodes with ≥1 usable marker |
|---|---|---|---|---|
| `snps_hg38.csv` | 2026-10-28 | 452 MB | 3,197,193 | 43,265 / 69,676 |
| `snps_hg19.csv` | **2017-12-17** | 50 MB | 301,775 | **22,744 / 69,676** |

A GRCh37 run therefore has access to under a tenth of the markers and can resolve barely half as many
tree nodes as a GRCh38 run. That is the build used for the AADR validation
(`validate_aadr_stratified.py:257` hard-codes `reference="grch37"`) and for the 1000G validation, so the
published accuracy figures understate what the tool can do on GRCh38 while overstating what a 1240k/AADR
user gets today. `snps_hg19.vcf.gz` (2017) and `snps_hg19.gff3` (2017) are equally stale; only the hg38
products are current.

Evidence: `reviewer-verified` (HTTP `Last-Modified` headers; parse counts from
`.../scratchpad/PG/exp1.py`).

Fix: state the per-build marker counts and snapshot dates in the output JSON and in REFERENCE_DATA.md,
warn when the GRCh37 file is selected, and recommend lifting the current hg38 set back to GRCh37 (one
chain, well-behaved for chrY) instead of using the 2017 file. Also: `tree_version` currently reports
`"YFull (N SNPs, hash: ...)"` with a content hash but not the YFull release number, which is available
at `https://raw.githubusercontent.com/YFullTeam/YTree/master/current_version.txt` (today: **14.06.0**,
committed 2026-09-22). The shipped/validated snapshot is Dec 2025, roughly four YFull releases behind;
623 AADR v62 YFull terminal names are already absent from it. Pin and print the version string.

---

## P2

1. **The `~` collision is real but low-impact.** `isogg.py:388` appends `~` when no mapping exists,
   while ISOGG's own approximate-placement marker is `~` and 42,058 of 90,505 entries in the pathPhynder
   list carry it. Measured over the whole tree: 4,064 nodes return a label whose `~` came from ISOGG and
   **2** nodes return the `name~` fallback. So the two meanings do collide in the output format, but the
   fallback is almost never taken — the practical risk is a reader mis-reading a genuine ISOGG `~`, not
   ambiguity about which is which. Fix: emit the fallback as a separate field
   (`isogg_haplogroup: null, isogg_status: "unmapped"`) and never decorate the YFull name.
   `reviewer-verified`, `.../scratchpad/PG/exp12.py`.
2. **`P1orK2b2a`-style composite labels pass through verbatim** — 303 entries in the pathPhynder list
   use `AorB` to mean "one of these two placements" (e.g. `CTS10081 → P1orK2b2a`). These become the
   reported ISOGG haplogroup unchanged. Fix: parse them and report the common ancestor, or flag as
   ambiguous. `reviewer-verified`.
3. **`filtered_damage` is always 0.** `SNPStats.filtered_damage` (`classifier.py:121`) is never
   incremented — the ancient-mode filter does `scores[node]["missing"] += 1` instead — yet it is
   reported in every JSON output as if it were a damage audit. Either populate it or remove it.
   `reviewer-verified`.
4. **`informative_tested` is not the number of informative sites tested.** It is
   `derived + ancestral + missing` for the *called node only* (`classifier.py:864`), so a genome-wide
   run reports values like 446. Readers will take it as the sample's marker coverage. Rename or compute
   genome-wide. `reviewer-verified`.
5. **`Variant.is_ambiguous` / `support_ratio` are dead in the classification path.** The 0.7 support
   threshold documented in `vcf.py:88-101` is never consulted by `_score_haplogroups`; only the Bayesian
   weight uses `support_ratio`. So in heuristic mode a 1-of-20-read derived call counts the same as a
   20-of-20 call. `reviewer-verified` (see P1-9).
6. **97 database SNPs have `ancestral == derived`.** `_score_haplogroups` tests `called == snp.derived`
   first, so these sites always score derived whatever the data. Harmless in volume, but they should be
   dropped at load time as malformed. `reviewer-verified`.
7. **347 node-positions (GRCh38) and 447 (GRCh37) have aliases that disagree on polarity.** e.g. at
   chrY:7,038,148 on node A00 the synonyms give `FGC25408 T>C`, `YP1748 T>C`, `BY184441 C>T`,
   `V4393 C>T` — the same site with opposite ancestral/derived assignment. Which polarity is used depends
   on which synonym the tree happens to name, and with P0-3 both get counted. Fix: detect and quarantine
   these at load, with a report. `reviewer-verified`, `.../scratchpad/PG/exp1.py`.
8. **34,880 of 533,731 tree SNP tokens are absent from the YBrowse database** (84% of them `Y######`
   YFull-private names), and 25,972 of 69,676 tree nodes have no `snps` entry at all. These nodes can
   never be called. Worth reporting as a coverage statistic at startup so users know the achievable
   resolution. `reviewer-verified`, `.../scratchpad/PG/exp2.py`.
9. **BAM pileup defaults are not aDNA-appropriate.** `bam.py:174-182` calls `pysam.pileup` without
   `ignore_orphans=False`, so pysam's default drops reads whose mate is unmapped — routine in ancient
   libraries with collapsed/single-end reads flagged as paired. There is also no terminal-base masking
   (the standard aDNA defence: ignore the first/last 2-5 bp where deamination concentrates), no
   `max_depth` override (pysam defaults to 8000, fine here), and `quality=None` on every BAM-derived
   `Variant` means `compute_variant_weight` assigns a flat 0.5 confidence to every BAM call regardless of
   base quality — the per-base qualities are used only as a hard cutoff, then discarded. Also
   `classify_from_bam` builds `snp_positions[pos] = (snp.ancestral, snp.derived)` keyed by position, so
   at a position carrying several SNPs the last one wins and the pileup is queried for the wrong allele
   pair. `suspected` (code reading; no aDNA BAM to hand).
10. **Y-contig detection iterates a `set`.** `vcf.py:112-118` and `bam.py:112-118` loop over
    `Y_CHROMS = {"Y","chrY","y","chry","24"}`; if a file declares more than one of these the choice is
    whatever order the set yields. `classify_batch` uses an ordered list instead, so the two paths can
    disagree on the same file. Detection also requires contig lines in the header, which many
    hand-made/merged VCFs lack. Use an ordered tuple in all three places and fall back to the records.
    `reviewer-verified` (inspection; the inconsistency between the two code paths is plain).

---

## Features a practitioner would want next

**1. A pathPhynder-style path report, not just a terminal call.** The single most useful output for
Y work on degraded samples is the per-branch evidence table along the called path: branch, number of
informative sites, derived, ancestral, missing, and the first branch at which support dies. yallHap
computes all of this internally (`_score_haplogroups`) and then throws it away, reporting one
haplogroup plus four opaque QC floats. Publishing the path table (TSV, one row per branch) would let a
user see *why* a sample stopped at R-M269 rather than reaching R-DF13, distinguish "no coverage" from
"contradicted", and defend a call in review. It also makes the P1-4 contradiction problem visible to
the person best placed to judge it.

**2. Standard interchange outputs.** Downstream aDNA pipelines consume a small number of formats:
AADR-style annotation columns (YFull terminal + ISOGG, one row per sample, which is exactly what
`v62.0_1240k_public.anno` columns 28-30 hold), Yleaf's output table, and pathPhynder's `*.intree.txt`
best-path format. A `--format aadr|yleaf|pathphynder` emitter would make yallHap a drop-in in existing
workflows, and would let users diff yallHap against the AADR calls for their own samples — currently
they must write that glue themselves. A machine-readable per-sample JSON with a stable schema version
would also help; the present JSON mixes result fields with echoed parameters (`max_tolerance`) that
have no effect.

**3. Per-sample damage and QC estimation rather than fixed global parameters.** `--damage-rate 0.1`
asks the user to supply a number they usually have not measured. The data needed to estimate it are
present in a BAM: the C→T rate as a function of distance from the read terminus. Computing that per
sample (a mini-mapDamage), then feeding the per-position damage probability into the likelihood, would
replace two blunt flags (`--ancient`, `--transversions-only`) with a model that keeps transition sites
when they are reliable and discounts them when they are not — material, because transitions are 62% of
the marker set and discarding them all costs real resolution. The same QC pass should report coverage
over the marker set, het-site count on a haploid chromosome (P1-9), damage rate, and a contamination
estimate with an interval, as a per-sample QC block. Samples are routinely excluded or kept on exactly
these numbers.

**4. Mixed/multi-individual sample detection.** On a haploid chromosome, two males in one library
produce a characteristic signature: sites that are derived on two mutually exclusive branches, and
intermediate allele fractions at them. The tool currently has no concept of this — `_find_best_haplogroup`
picks the better-supported of two incompatible lineages and reports a confident single call. A test that
asks "is the set of derived calls consistent with one path?" and, if not, reports the two or more
candidate lineages with their read fractions would catch sample mix-ups, library index hopping, and
mother-child/relative contamination. This is cheap given the data already in hand and is the kind of
check that gets caught in peer review if the tool does not do it.

**5. Current reference data, versioned and verifiable.** Ship a manifest that pins the YFull release
number (`current_version.txt`, today 14.06.0), the YBrowse file dates, the pathPhynder ISOGG list date
(211108 = Nov 2021, the last curated release), and a checksum for each, and have `download` verify them
and refuse to mix a tree and a SNP database from incompatible snapshots. Two specific upgrades are
overdue: a GRCh37 marker set lifted from the current hg38 file rather than the 2017 YBrowse hg19 file
(P1-12), and a T2T-CHM13v2 marker set with positions that are correct (P0-1) — T2T is where chrY work
is moving, since CHM13v2 resolves the heterochromatic and palindromic regions GRCh38 does not, and
"supports T2T" is a claim worth making only once the coordinates are right. For validation, moving from
AADR v54.1 to the current release (the sister project is on v66.p1; v62 is on disk here) also matters
because the ISOGG column changed nomenclature version between releases, and comparing against a
five-year-old annotation builds in a disagreement that is not yallHap's fault but will be read as such.
