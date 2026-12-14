# Simulated ancient samples

These are men of known haplogroup, simulated on the YFull tree with the GRCh38 SNP
database, then classified by each engine. For each man, a node at depth 4 or more is drawn.
Each tree site is called with the stated probability, and each call reads the other allele
at the stated error rate. A C or G then reads T or A at the stated damage rate, as
deamination does. Every configuration runs with `min_depth=1` and `min_quality=0`. Each
call is scored against the true node, so these figures measure accuracy under the
simulation's assumptions, not agreement with another tool.

Made with yallHap at `ac0384b`, on the 2.2.0 development line, and
`scripts/simulate_calls.py` (seed 7, which draws the same 80 men in each condition), with
YFull 14.06.0 and YBrowse's GRCh38 SNP file of 2026-12-14 (sha256
`8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`). YBrowse serves only its
current file, so this one can't be fetched again; `yallhap download --bundle 2026.10`
fetches whatever YBrowse serves that day. The commands:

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
calls from 4 men to 0 at 15% damage, and at 2% damage put 1 man there against none. With 2%
of sites called it cut them from 4 to 1, and cut exact calls from 6 to 4. In every
condition it reached the exact node less often. Heuristic `--ancient` put no man on
another lineage in any condition; the plain heuristic put 3 there at 15% damage.

This page showed a 2.1.0 run before, with 16 Bayesian wrong-lineage calls at 15% damage
without `--ancient` and 6 with it. Since then the Bayesian engine picks its call
differently (M3 in the CHANGELOG) and the heuristic walks deeper (G11).

## adna_udg: 0.1 of sites called, error 0.005, damage 0.02

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 18 | 62 | 0 | 0 | 0 |
| Heuristic, ancient | 12 | 68 | 0 | 0 | 0 |
| Bayesian | 32 | 46 | 2 | 0 | 0 |
| Bayesian, ancient | 22 | 55 | 2 | 1 | 0 |

## adna_nonudg: 0.1 of sites called, error 0.005, damage 0.15

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 10 | 67 | 0 | 3 | 0 |
| Heuristic, ancient | 8 | 72 | 0 | 0 | 0 |
| Bayesian | 21 | 54 | 1 | 4 | 0 |
| Bayesian, ancient | 15 | 65 | 0 | 0 | 0 |

## adna_sparse: 0.02 of sites called, error 0.005, damage 0.05

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call |
|---|---:|---:|---:|---:|---:|
| Heuristic | 2 | 78 | 0 | 0 | 0 |
| Heuristic, ancient | 0 | 80 | 0 | 0 | 0 |
| Bayesian | 6 | 70 | 0 | 4 | 0 |
| Bayesian, ancient | 4 | 75 | 0 | 1 | 0 |
