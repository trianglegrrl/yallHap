# G11 prototype measurements

G11: with more sites the heuristic's call could get shallower. Once a long
backbone branch had 3 derived calls, the "fully supported" tier held it alone and
shut out every deeper candidate with 1 or 2 (C5: at 1,000 sites on gnomAD men,
36.5% of heuristic calls reached the man's major clade, against 97.7% for the
Bayesian engine).

**Rule kept: walk:2** (Decision 25, 2026-12-14). From the tiers' choice the call
walks down into the one child whose subtree holds 2 or more derived calls
reachable without crossing a branch with more ancestral calls than derived, and
stops when no child, or more than one, does. The rules that went deeper still
(96-97% same major clade at 1,000 sites) all raised off-lineage calls; walk:2
and walk:3 are the only ones whose off-lineage calls stayed at the old rule's
level, and walk:2 goes deeper of the two. Under the walk a stray call in a
sister subtree is one call against the true continuation's two or more; the
other rules counted the true path's calls above the split as the stray's
support.

| Rule | G2 sweep, heuristic, 0.5% of sites, error 0.002: off-lineage of 200 | Same major clade at 1,000 cohort sites (`--ancient`) | Off-lineage there |
|---|---|---|---|
| current (before G11) | 6 | 27.0% (16.1%) | 0.0% (0.2%) |
| **walk:2** | **6** | **89.2% (70.8%)** | **0.0% (0.2%)** |
| walk:3 | 6 | 77.2% (50.1%) | 0.0% (0.2%) |
| walk:2u (may step on a lone call) | 24 | 96.8% (89.0%) | 3.5% (3.9%) |
| descend:2 (most calls below the choice) | 37 | 96.4% (85.7%) | 3.2% (3.6%) |
| lineage_tiers (tiers again below the choice) | 11 | 61.8% (35.8%) | 0.0% (0.3%) |
| inherit (below a fully supported branch) | 130 | 96.4% (81.4%) | 8.5% (6.5%) |

Costs of walk:2: in the B6c sweep at error 0.05-0.10 it adds 2-4 calls on
another lineage per 200 men; in sim_tier the plain engine on damaged non-UDG
data goes from 16 to 23 of 750 off the lineage (`--ancient` stays at 0). Every
sim_tier gate passes on all three builds.

Simulated men only, on popmix-fast, from git archives of the prototype commits
(a39d743, d33ad18, 0e6861b), where `$YALLHAP_G11_RULE` chose the rule; G11
removed the switch, so `scripts/g11_measure.py` runs only from those commits.

- `downsample_cohort_*.json`: C5's arms (10-1,000 sites, 3 replicates) on 400
  simulated men, drawn from a cohort's 109,084 tree sites (the paths of 2,765
  simulated men, as a variant-site VCF such as gnomAD's holds 109,081), error
  0.0005 and 0.002, scored against each man's own full-coverage call and
  against his simulated branch. `scripts/g11_measure.py downsample --universe 109081`.
- `downsample_all_sites_rules.json`: the same with every tree site in the
  universe (the first try; far fewer derived sites per draw than gnomAD's men).
- `g2_sweep_*.json`: the cells of `results/simulation/g2_sweep.json` under each
  rule; `recorded` is the committed counts, which "current" reproduces exactly.
- `sim_tier_*.json`: `scripts/sim_tier.py` (seed 7, 250 men, 3 builds, golden
  diff against `results/sim_tier_golden.tsv` as it was before G11).
- `b6c_*.json`: `scripts/branch_test_sweep.py` under each rule.
