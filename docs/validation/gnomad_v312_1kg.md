# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, 1000 Genomes men (labels: yhaplo 1000Y output)

- Labels: gnomad_1kg_labels.tsv: yhaplo's 1000Y calls for the men scored in results/1kg_phase3 (Poznik et al. 2016)
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- yallHap 1.0.1, commit `c16de5cb7617`, run 2026-10-30T11:59:42+00:00 in 860 s
- Men scored: 1,199; excluded: not in vcf 2, no label 0, manual override 0, label unmapped 0
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.1% (9.4–13.0) | 4.8% | 84.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 5.1% (4.0–6.5) | 72.1% | 22.8% | 0.0% | 0.0% | 100.0% (99.7–100.0) |
| Heuristic, ancient, transversions only | 9.3% (7.7–11.0) | 53.5% | 37.3% | 0.0% | 0.0% | 100.0% (99.7–100.0) |
| Bayesian, uniform prior | 9.0% (7.5–10.8) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 11.2% (9.5–13.1) | 2.8% | 85.6% | 0.5% | 0.0% | 99.5% (98.9–99.8) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 11.1% |
| Heuristic, ancient | 5.1% |
| Heuristic, ancient, transversions only | 9.3% |
| Bayesian, uniform prior | 9.0% |
| Bayesian, edge-length prior | 9.1% |
| Bayesian, ancient | 9.1% |
| Bayesian, ancient, transversions only | 11.2% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 0.1% |
| Heuristic, ancient | 0.0% |
| Heuristic, ancient, transversions only | 0.0% |
| Bayesian, uniform prior | 0.1% |
| Bayesian, edge-length prior | 0.1% |
| Bayesian, ancient | 0.1% |
| Bayesian, ancient, transversions only | 0.5% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows.

| First | Second | Measure | Only first | Only second | Difference | p (Holm) |
|---|---|---|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 31 | 56 | -2.1 pp | 0.097 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 1 | 0 | +0.1 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 96 | 48 | +4.0 pp | 0.00086 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 1 | -0.1 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 99 | 76 | +1.9 pp | 0.77 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 6 | -0.5 pp | 0.28 |
| Heuristic, ancient | Heuristic | Exact | 37 | 109 | -6.0 pp | 2.4e-08 |
| Heuristic, ancient | Heuristic | On lineage | 1 | 0 | +0.1 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 1 | 0 | +0.1 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | 1 |

## Against the deepest node the data can show

For 0 of 1,199 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.1% (9.4–13.0) | 4.8% | 84.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient | 5.1% (4.0–6.5) | 72.1% | 22.8% | 0.0% | 0.0% | 100.0% (99.7–100.0) | 11 |
| Heuristic, ancient, transversions only | 9.3% (7.7–11.0) | 53.5% | 37.3% | 0.0% | 0.0% | 100.0% (99.7–100.0) | 9 |
| Bayesian, uniform prior | 9.0% (7.5–10.8) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 11.2% (9.5–13.1) | 2.8% | 85.6% | 0.5% | 0.0% | 99.5% (98.9–99.8) | 1 |

The Descendant, Other lineage and On lineage columns predate a scoring fix in
2.1.0: a call on a sister branch of the label, below the attainable node, was
counted as a descendant. Until these are re-scored, take lineage departures from
the All men table.
