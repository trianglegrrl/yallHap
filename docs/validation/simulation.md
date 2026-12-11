# Simulated ancient samples

These are men of known haplogroup, simulated on the YFull tree with the GRCh38 SNP
database, then classified by each engine. For each man, a node at depth 4 or more is drawn.
Each tree site is called with the stated probability, and each call reads the other allele
at the stated error rate. A C or G then reads T or A at the stated damage rate, as
deamination does. Every configuration runs with `min_depth=1` and `min_quality=0`. Each
call is scored against the true node, so these figures measure accuracy under the
simulation's assumptions, not agreement with another tool.

Made with yallHap 2.1.0 and `scripts/simulate_calls.py` (seed 7, which draws the same
80 men in each condition):

```bash
python scripts/simulate_calls.py --tree yfull_tree.json \
    --snp-db ybrowse_snps_grch38.csv --men 80 \
    --scenario adna_udg=0.1,0.005,0.02 \
    --scenario adna_nonudg=0.1,0.005,0.15 \
    --scenario adna_sparse=0.02,0.005,0.05
```

`adna_udg` stands for UDG-treated libraries (2% damage), `adna_nonudg` for untreated
ones (15%), and `adna_sparse` for 2% of sites called with 5% damage. With 80 men per
condition, a difference of a few men is within chance.

In summary: with 10% of sites called, `--ancient` cut the Bayesian engine's wrong-lineage
calls from 16 men to 6 at 15% damage, and changed none at 2% damage. With 2% of sites
called it made little difference (5 against 4) and cut exact calls from 6 to 2.
In every condition it reached the exact node less often, and the heuristic put no man
on another lineage.

## adna_udg: 0.1 of sites called, error 0.005, damage 0.02

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 9 | 71 | 0 | 0 | 0 |
| Heuristic, ancient | 6 | 74 | 0 | 0 | 0 |
| Bayesian | 34 | 42 | 2 | 2 | 0 |
| Bayesian, ancient | 19 | 57 | 2 | 2 | 0 |

## adna_nonudg: 0.1 of sites called, error 0.005, damage 0.15

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 5 | 75 | 0 | 0 | 0 |
| Heuristic, ancient | 4 | 76 | 0 | 0 | 0 |
| Bayesian | 24 | 39 | 1 | 16 | 0 |
| Bayesian, ancient | 15 | 59 | 0 | 6 | 0 |

## adna_sparse: 0.02 of sites called, error 0.005, damage 0.05

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 1 | 79 | 0 | 0 | 0 |
| Heuristic, ancient | 0 | 80 | 0 | 0 | 0 |
| Bayesian | 6 | 69 | 0 | 5 | 0 |
| Bayesian, ancient | 2 | 73 | 1 | 4 | 0 |
