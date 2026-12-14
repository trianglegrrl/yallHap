# G11 prototype measurements (task-g11, not for release)

Simulated men only, on popmix-fast, from git archives of the prototype commits
(a39d743, d33ad18, 0e6861b), with the rule chosen by `$YALLHAP_G11_RULE`.

- `downsample_cohort_*.json`: C5's arms (10-1,000 sites, 3 replicates) on 400
  simulated men, drawn from a cohort's 109,084 tree sites (the paths of 2,765
  simulated men, as a variant-site VCF such as gnomAD's holds 109,081), error
  0.0005 and 0.002. `scripts/g11_measure.py downsample --universe 109081`.
- `downsample_all_sites_rules.json`: the same with every tree site in the
  universe (first try; far fewer derived sites per draw than gnomAD's men).
- `g2_sweep_*.json`: the cells of `results/simulation/g2_sweep.json` under each
  rule; `recorded` is the committed counts, which "current" reproduces exactly.
- `sim_tier_*.json`: `scripts/sim_tier.py` (seed 7, 250 men, 3 builds, golden
  diff against `results/sim_tier_golden.tsv`).
- `b6c_*.json`: `scripts/branch_test_sweep.py` under each rule.
