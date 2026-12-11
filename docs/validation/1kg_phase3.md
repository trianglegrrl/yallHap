# Concordance: 1000 Genomes Phase 3 chrY (labels: yhaplo 1000Y output)

- Labels: 1kg_yhaplo.tsv: yhaplo's calls for the 1000Y men (Poznik et al. 2016)
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- yallHap 1.0.1, commit `f0761aef462a`, run 2026-10-28T23:38:52+00:00 in 827 s
- Men scored: 1,201; excluded: not in vcf 11, no label 0, manual override 0, label unmapped 32
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 14.2% (12.3–16.2) | 12.0% | 73.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 13.5% (11.7–15.5) | 25.0% | 61.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient, transversions only | 13.7% (11.9–15.8) | 33.5% | 52.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, uniform prior | 13.2% (11.4–15.3) | 0.3% | 86.1% | 0.3% | 0.0% | 99.7% (99.1–99.9) |
| Bayesian, edge-length prior | 13.7% (11.8–15.7) | 0.6% | 85.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 15.0% (13.1–17.1) | 0.7% | 84.0% | 0.3% | 0.0% | 99.7% (99.1–99.9) |
| Bayesian, ancient, transversions only | 18.2% (16.1–20.4) | 11.7% | 69.9% | 0.2% | 0.0% | 99.8% (99.3–99.9) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,201 |
| Heuristic | 14.2% |
| Heuristic, ancient | 13.5% |
| Heuristic, ancient, transversions only | 13.7% |
| Bayesian, uniform prior | 13.2% |
| Bayesian, edge-length prior | 13.7% |
| Bayesian, ancient | 15.0% |
| Bayesian, ancient, transversions only | 18.2% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,201 |
| Heuristic | 0.1% |
| Heuristic, ancient | 0.1% |
| Heuristic, ancient, transversions only | 0.1% |
| Bayesian, uniform prior | 0.3% |
| Bayesian, edge-length prior | 0.1% |
| Bayesian, ancient | 0.3% |
| Bayesian, ancient, transversions only | 0.2% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows.

| First | Second | Measure | Only first | Only second | Difference | p (Holm) |
|---|---|---|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 51 | 62 | -0.9 pp | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 3 | -0.2 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 9 | 4 | +0.4 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 3 | 0 | +0.2 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 107 | 89 | +1.5 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 3 | -0.2 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 134 | 81 | +4.4 pp | 0.004 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 2 | -0.2 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 52 | 60 | -0.7 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 27 | 6 | +1.7 pp | 0.0039 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | 1 |

## Against the deepest node the data can show

For 0 of 1,201 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 14.2% (12.3–16.2) | 12.0% | 73.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 2 |
| Heuristic, ancient | 13.5% (11.7–15.5) | 25.0% | 61.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 3 |
| Heuristic, ancient, transversions only | 13.7% (11.9–15.8) | 33.5% | 52.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 4 |
| Bayesian, uniform prior | 13.2% (11.4–15.3) | 0.3% | 86.1% | 0.3% | 0.0% | 99.7% (99.1–99.9) | 1 |
| Bayesian, edge-length prior | 13.7% (11.8–15.7) | 0.6% | 85.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 15.0% (13.1–17.1) | 0.7% | 84.0% | 0.3% | 0.0% | 99.7% (99.1–99.9) | 1 |
| Bayesian, ancient, transversions only | 18.2% (16.1–20.4) | 11.7% | 69.9% | 0.2% | 0.0% | 99.8% (99.3–99.9) | 1 |

The Descendant, Other lineage and On lineage columns predate a scoring fix in
2.1.0: a call on a sister branch of the label, below the attainable node, was
counted as a descendant. Until these are re-scored, take lineage departures from
the All men table.
