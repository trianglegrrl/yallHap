# K12: surviving mutants in core scoring code

These are the mutants that survived in the scoring functions K12 names. The mutmut
run (3.10.0) was taken on popmix-fast at 0520771, the tip of 2.2-work. It found
68 mutants that were not killed: 67 survived and 1 timed out. The timeout,
`lineage_call__mutmut_15`, makes the parent walk loop forever, and
scripts/check_mutation.py counts a timeout as killed.

I added tests that kill 59 of the 67 survivors. The other 8 are equivalent: no
input the function can be given tells them apart from the original. None of the
survivors showed a bug. No source code changed.

The new tests are in these files:

- tests/test_scoring.py, `TestScoreVariantWithAdFields`
- tests/test_branch_likelihood.py
- tests/test_lineage_call.py
- tests/test_classifier_counts.py

Each mutant was checked against the new tests in the run's own `mutants/` copy,
with `MUTANT_UNDER_TEST` set to it. Every killed mutant below failed those tests,
and every equivalent one passed them.

## Survivors per function

| Function | Before | Killed | Equivalent |
|---|---|---|---|
| compute_branch_likelihood | 12 | 9 | 3 |
| lineage_call | 7 | 6 | 1 |
| is_major_clade | 4 | 4 | 0 |
| _count_set_aside | 3 | 3 | 0 |
| _count_sites | 3 | 3 | 0 |
| _damage_estimate | 2 | 2 | 0 |
| _na_status | 15 | 15 | 0 |
| _stopped_above | 1 | 0 | 1 |
| score_variant_with_ad | 20 | 17 | 3 |
| **Total** | **67** | **59** | **8** |

The counts after the re-taken baseline are in its commit message.

## Equivalent mutants

| Mutant | Change | Why it is equivalent |
|---|---|---|
| `_stopped_above__mutmut_27` | `<` becomes `<=` in the depth-and-name tie-break | The two tuples are equal only for the same node, and a tree walk visits each node once. |
| `lineage_call__mutmut_14` | `chain.append(node)` becomes `chain.append(None)` | `chain` only stores walks already taken. A later walk from those nodes still climbs to the same path node, so only the speed changes. |
| `compute_branch_likelihood__mutmut_80` | `max(variant.quality, 0)` becomes `max(variant.quality, 1)` | For any GQ below 1, both forms give a site error of at least 10^-0.1 = 0.79. That is above 0.5, so the site is skipped either way. |
| `compute_branch_likelihood__mutmut_89` | `use_quality=False` becomes `use_quality=None` | `score_variant_with_ad` only checks `use_quality` for truth, and `None` is false like `False`. |
| `compute_branch_likelihood__mutmut_111` | `site_error > effective_error_rate` becomes `>=` | When the two are equal, the site's ratio `log((1 - e) / e)` is the same as the precomputed one. |
| `score_variant_with_ad__mutmut_33` | `min(1.0, p_correct)` becomes `min(2.0, p_correct)` | `p_correct` is `1 - 10^(-GQ/10)`, which never goes above 1. |
| `score_variant_with_ad__mutmut_55` | `damage_prob > 0` becomes `>= 0` | When the damage probability is 0, the weight is multiplied by `1 - 0`, which leaves it unchanged. |
| `score_variant_with_ad__mutmut_63` | `support_ratio < min_support` becomes `<=` | At equality the penalty is `(1)^2`, which leaves the weight unchanged. |

## Killed mutants

| Mutants | Change | Test that kills them |
|---|---|---|
| `is_major_clade` 7, 8 | `"B" <=` and `<= "T"` become `<` | `TestIsMajorClade::test_major` with B and T |
| `is_major_clade` 9, 10 | `"T"` becomes `"XXTXX"` or `"t"` | `TestIsMajorClade::test_not_major` with U and Z |
| `_count_sites` 21 | an off-tree position or a no-call ends the loop over calls | `test_a_call_with_no_site_does_not_stop_the_calls_after_it` |
| `_count_sites` 27 | an unusable site ends the loop over the sites at its position | `test_an_unusable_site_does_not_stop_the_next_site_at_its_position` |
| `_count_sites` 54 | a call set aside as possible damage ends that loop | `test_a_call_set_aside_as_damage_does_not_stop_the_next_site_at_its_position` |
| `_count_set_aside` 14, 15, 16 | the reduced `missing` count is renamed or added to | `TestCountSetAside` |
| `_damage_estimate` 16, 17 | `>= 1` becomes `> 1` or `>= 2` | `test_one_ancestral_call_that_is_not_a_trial_admits_a_branch` |
| `_na_status` 1, 18 | always NO_CALL | `TestNaStatus::test_status`, the low_evidence cases |
| `_na_status` 3 | `derived + damage` becomes `derived - damage` | `test_status` with derived 1 and damage 1 |
| `_na_status` 4, 8, 9 | the `derived` key is renamed | `test_status` with derived 1 only |
| `_na_status` 11, 15, 16 | the `damage` key is renamed | `test_status` with damage 1 only |
| `_na_status` 5, 7 | the `derived` default becomes `None`, so `None + n` raises | `test_status` with damage 1 only |
| `_na_status` 12, 14 | the `damage` default becomes `None` | `test_status` with derived 1 only |
| `_na_status` 10, 17 | a default becomes 1 | `test_status` with ancestral 3 only |
| `lineage_call` 49, 50 | the threshold's `>=` and its tolerance's sign | `test_lineage_call.py`, the two threshold tests |
| `lineage_call` 56 | the cap at 1 becomes a cap at 2 | `test_a_clade_mass_that_rounds_past_1_is_reported_as_1` |
| `lineage_call` 57, 58, 59 | the fallback's node or mass changes | `test_with_no_candidate_on_the_lineage_the_call_is_the_root_at_1` |
| `compute_branch_likelihood` 2 | the default damage rate becomes 1.1 | `test_ancient_damage_rate_defaults_to_0_1` |
| `compute_branch_likelihood` 33, 92 | `(1 + e) / e`, or the error rate not passed to scoring | `test_a_derived_call_without_gq_adds_half_the_log_odds_at_the_error_rate` |
| `compute_branch_likelihood` 43, 53, 84, 109 | `continue` becomes `break` | `TestSitesAfterANonEvidenceSite`: a synonym, a no-call or third allele, GQ 2, a damage site past the limit |
| `compute_branch_likelihood` 82 | `site_error >= 0.5` becomes `> 0.5` | `test_an_error_rate_of_one_half_is_no_evidence` |
| `compute_branch_likelihood` 126 | `ancestral_count += 1` becomes `= 1` | `test_every_ancestral_call_is_counted` |
| `score_variant_with_ad` 2, 43 | the damage rate is not the one given or its default | the two `damage_probability` tests |
| `score_variant_with_ad` 19, 22 | the GQ conversion's 10 becomes 11 | `test_gq_20_gives_a_quality_factor_of_0_99` |
| `score_variant_with_ad` 34, 35 | the quality factor without GQ is not 0.5 | `test_a_call_without_gq_has_a_quality_factor_of_one_half` |
| `score_variant_with_ad` 52 | the error rate is not passed to the weight | `test_the_weight_uses_the_error_rate_given` |
| `score_variant_with_ad` 66, 67 | the support penalty is `(s * m)^2` or `(s / m)^3` | `test_support_below_the_minimum_scales_the_weight_by_its_square` |
| `score_variant_with_ad` 70, 71, 75, 78 | `log_likelihood` is not `log(weight)` | `test_the_log_likelihood_is_the_log_of_the_weight` |
| `score_variant_with_ad` 72, 74, 76, 77 | the zero-weight case | `test_a_weight_of_zero_has_a_log_likelihood_of_minus_100` |

Some of these tests use inputs no caller in the package produces:

- `_na_status` with a counts dict that leaves out a key. `_count_sites` always
  fills all four keys. So the six `_na_status` mutants that only those cases
  kill (5, 7, 10, 12, 14 and 17) are equivalent for every real caller. They
  change a `.get` default that no real caller ever reaches.
- `compute_branch_likelihood` with an error rate of 0.5, or a damage rate of
  0.99. BayesianClassifier rejects an error rate of 0.5 or more, and a damage
  rate of 0.5 or more (bayesian.py:322).
- `score_variant_with_ad` with `is_ancient` or a damage rate. Its one caller in
  src, compute_branch_likelihood, passes neither. Nothing in src reads
  `VariantScore.quality_factor` or `.damage_probability` either. Task D10 will
  remove these paths and fields.

The functions accept these inputs as written, so the tests pin what they do with them.
