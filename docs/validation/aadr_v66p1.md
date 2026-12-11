# Concordance: AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW)

- Labels: anno column 35, Y haplogroup in terminal mutation notation (YFull 12.03)
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- yallHap 2.0.0, commit `056fbd2cb564`, run 2026-12-02T19:45:43+00:00 in 1,502 s
- Men scored: 10,993; excluded: not in vcf 0, no label 1,132, manual override 192, label unmapped 51
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 22.3% (21.6–23.1) | 71.7% | 4.9% | 0.8% | 0.2% | 99.0% (98.8–99.2) |
| Heuristic, ancient | 15.6% (14.9–16.3) | 80.0% | 3.4% | 0.6% | 0.4% | 99.0% (98.8–99.2) |
| Heuristic, ancient, transversions only | 11.8% (11.2–12.4) | 83.9% | 3.0% | 0.7% | 0.7% | 98.6% (98.4–98.8) |
| Bayesian, uniform prior | 36.5% (35.6–37.4) | 35.1% | 25.4% | 2.7% | 0.2% | 97.1% (96.7–97.4) |
| Bayesian, edge-length prior | 36.5% (35.6–37.4) | 35.2% | 25.4% | 2.6% | 0.2% | 97.1% (96.8–97.4) |
| Bayesian, ancient | 31.9% (31.0–32.8) | 38.2% | 25.5% | 4.1% | 0.2% | 95.6% (95.2–96.0) |
| Bayesian, ancient, transversions only | 23.1% (22.3–23.9) | 57.6% | 15.5% | 3.2% | 0.7% | 96.2% (95.8–96.5) |

## Exact by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 30.1% | 20.7% | 22.5% | 22.4% | 25.1% | 18.4% |
| Heuristic, ancient | 28.5% | 13.7% | 13.0% | 14.4% | 18.0% | 13.4% |
| Heuristic, ancient, transversions only | 25.4% | 12.1% | 7.4% | 9.4% | 13.6% | 10.8% |
| Bayesian, uniform prior | 30.4% | 36.2% | 33.9% | 30.6% | 44.6% | 31.1% |
| Bayesian, edge-length prior | 30.7% | 36.5% | 34.1% | 30.6% | 44.4% | 31.2% |
| Bayesian, ancient | 27.3% | 30.7% | 30.6% | 26.7% | 39.2% | 26.7% |
| Bayesian, ancient, transversions only | 22.3% | 21.4% | 24.1% | 22.5% | 28.2% | 17.3% |

## Other lineage by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 5.6% | 2.5% | 0.9% | 0.9% | 0.2% | 0.4% |
| Heuristic, ancient | 3.1% | 2.0% | 0.8% | 0.8% | 0.2% | 0.4% |
| Heuristic, ancient, transversions only | 4.1% | 2.3% | 0.9% | 0.7% | 0.2% | 0.3% |
| Bayesian, uniform prior | 6.3% | 4.4% | 3.5% | 3.6% | 2.0% | 1.8% |
| Bayesian, edge-length prior | 5.3% | 4.4% | 3.3% | 3.6% | 1.9% | 1.9% |
| Bayesian, ancient | 7.5% | 7.2% | 4.7% | 4.2% | 2.9% | 4.0% |
| Bayesian, ancient, transversions only | 3.4% | 4.9% | 6.0% | 4.0% | 2.0% | 2.6% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows.

| First | Second | Measure | Only first | Only second | Difference | p (Holm) |
|---|---|---|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 2,643 | 1,082 | +14.2 pp | 1.4e-147 |
| Bayesian, uniform prior | Heuristic | On lineage | 24 | 234 | -1.9 pp | 9.7e-44 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 46 | 47 | -0.0 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 15 | 9 | +0.1 pp | 0.92 |
| Bayesian, ancient | Heuristic, ancient | Exact | 2,666 | 876 | +16.3 pp | 9.1e-207 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 28 | 396 | -3.3 pp | 1.9e-83 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 1,662 | 415 | +11.3 pp | 5.1e-175 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 28 | 301 | -2.5 pp | 3.7e-58 |
| Heuristic, ancient | Heuristic | Exact | 153 | 891 | -6.7 pp | 3.4e-126 |
| Heuristic, ancient | Heuristic | On lineage | 25 | 26 | -0.0 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 158 | 667 | -4.6 pp | 2.9e-74 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 59 | 218 | -1.4 pp | 5.3e-22 |

## Against the deepest node the data can show

For 4,218 of 10,993 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 32.1% (31.3–33.0) | 61.9% | 5.0% | 0.7% | 0.2% | 99.1% (98.9–99.3) | 4 |
| Heuristic, ancient | 22.3% (21.5–23.1) | 73.3% | 3.4% | 0.6% | 0.4% | 99.1% (98.9–99.2) | 5 |
| Heuristic, ancient, transversions only | 16.5% (15.8–17.2) | 79.2% | 3.1% | 0.6% | 0.7% | 98.7% (98.5–98.9) | 6 |
| Bayesian, uniform prior | 69.8% (68.9–70.6) | 1.9% | 26.6% | 1.5% | 0.2% | 98.3% (98.0–98.5) | 4 |
| Bayesian, edge-length prior | 69.8% (68.9–70.6) | 1.9% | 26.5% | 1.5% | 0.2% | 98.3% (98.0–98.5) | 4 |
| Bayesian, ancient | 62.2% (61.3–63.1) | 7.9% | 27.7% | 2.0% | 0.2% | 97.8% (97.5–98.0) | 3 |
| Bayesian, ancient, transversions only | 39.2% (38.3–40.1) | 41.5% | 16.6% | 2.1% | 0.7% | 97.3% (96.9–97.6) | 3 |

The Descendant, Other lineage and On lineage columns predate a scoring fix in
2.1.0: a call on a sister branch of the label, below the attainable node, was
counted as a descendant. Until these are re-scored, take lineage departures from
the All men table.
