# Concordance: AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW)

- Labels: anno column 35, Y haplogroup in terminal mutation notation (YFull 12.03)
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `f66fad77c57795923b086a724e66674ead787302da70c48661ea4ca77ac5dd34`, download date not recorded
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `38585b7d2c323cba4e1f3b7eec5e351c917c038a4f97b424e69e022f5a400df1`, download date not recorded
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download --bundle 2026.10` fetches whatever YBrowse serves that day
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

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 2,643 | 1,082 | +14.2 pp | – | 1.4e-147 |
| Bayesian, uniform prior | Heuristic | On lineage | 24 | 234 | -1.9 pp | – | 9.7e-44 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 46 | 47 | -0.0 pp | – | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 15 | 9 | +0.1 pp | – | 0.92 |
| Bayesian, ancient | Heuristic, ancient | Exact | 2,666 | 876 | +16.3 pp | – | 9.1e-207 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 28 | 396 | -3.3 pp | – | 1.9e-83 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 1,662 | 415 | +11.3 pp | – | 5.1e-175 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 28 | 301 | -2.5 pp | – | 3.7e-58 |
| Heuristic, ancient | Heuristic | Exact | 153 | 891 | -6.7 pp | – | 3.4e-126 |
| Heuristic, ancient | Heuristic | On lineage | 25 | 26 | -0.0 pp | – | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 158 | 667 | -4.6 pp | – | 2.9e-74 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 59 | 218 | -1.4 pp | – | 5.3e-22 |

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
2.2.0: a call on a sister branch of the label, below the attainable node, was
counted as a descendant. Until these are re-scored, take lineage departures from
the All men table.

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | < 0.5 | 99 | 20.2% (13.5–29.2) | 14.1% (8.6–22.3) |
| Bayesian, uniform prior | 0.5–0.9 | 1,987 | 33.3% (31.3–35.4) | 5.5% (4.6–6.6) |
| Bayesian, uniform prior | 0.9–0.99 | 5,346 | 33.9% (32.6–35.2) | 2.4% (2.0–2.8) |
| Bayesian, uniform prior | 0.99–0.999 | 2,568 | 38.1% (36.2–40.0) | 1.4% (1.0–1.9) |
| Bayesian, uniform prior | ≥ 0.999 | 969 | 56.1% (53.0–59.2) | 0.9% (0.5–1.8) |
| Bayesian, edge-length prior | < 0.5 | 77 | 19.5% (12.2–29.7) | 19.5% (12.2–29.7) |
| Bayesian, edge-length prior | 0.5–0.9 | 2,007 | 32.6% (30.6–34.7) | 5.2% (4.3–6.3) |
| Bayesian, edge-length prior | 0.9–0.99 | 5,544 | 33.9% (32.7–35.2) | 2.3% (1.9–2.7) |
| Bayesian, edge-length prior | 0.99–0.999 | 2,435 | 38.6% (36.6–40.5) | 1.4% (1.0–2.0) |
| Bayesian, edge-length prior | ≥ 0.999 | 906 | 57.7% (54.5–60.9) | 0.9% (0.4–1.7) |
| Bayesian, ancient | < 0.5 | 1,500 | 22.1% (20.1–24.3) | 10.7% (9.2–12.3) |
| Bayesian, ancient | 0.5–0.9 | 6,536 | 29.3% (28.2–30.4) | 4.1% (3.7–4.6) |
| Bayesian, ancient | 0.9–0.99 | 2,408 | 39.9% (37.9–41.8) | 1.0% (0.7–1.5) |
| Bayesian, ancient | 0.99–0.999 | 302 | 50.0% (44.4–55.6) | 0.3% (0.1–1.9) |
| Bayesian, ancient | ≥ 0.999 | 223 | 65.9% (59.5–71.8) | 0.4% (0.1–2.5) |
| Bayesian, ancient, transversions only | < 0.5 | 932 | 17.0% (14.7–19.5) | 11.9% (10.0–14.1) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 6,184 | 21.1% (20.1–22.2) | 3.3% (2.9–3.8) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 3,091 | 27.1% (25.6–28.7) | 1.0% (0.7–1.5) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 471 | 30.8% (26.8–35.1) | 0.2% (0.0–1.2) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 242 | 37.6% (31.7–43.9) | 0.8% (0.2–3.0) |
