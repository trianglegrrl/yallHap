# Concordance: AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW)

- Labels: anno column 35, Y haplogroup in terminal mutation notation (YFull 12.03)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.2.0, commit `bc8cb59e8348`, run 2026-12-17T11:27:47+00:00 in 1,194 s
- Men scored: 10,993; excluded: not in vcf 0, no label 1,132, manual override 192, label unmapped 51
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 28.5% (27.6–29.3) | 56.5% | 13.1% | 1.3% | 0.7% | 98.1% (97.8–98.3) |
| Heuristic, ancient | 26.9% (26.1–27.8) | 58.2% | 12.0% | 1.1% | 1.7% | 97.2% (96.8–97.5) |
| Heuristic, ancient, transversions only | 17.6% (16.9–18.3) | 72.4% | 6.2% | 0.7% | 3.1% | 96.2% (95.8–96.5) |
| Bayesian, uniform prior | 36.5% (35.6–37.4) | 35.4% | 25.3% | 2.6% | 0.3% | 97.2% (96.9–97.5) |
| Bayesian, edge-length prior | 36.5% (35.6–37.4) | 35.4% | 25.3% | 2.5% | 0.3% | 97.2% (96.9–97.5) |
| Bayesian, ancient | 34.1% (33.2–35.0) | 38.9% | 24.0% | 2.7% | 0.3% | 97.0% (96.7–97.3) |
| Bayesian, ancient, transversions only | 24.9% (24.1–25.7) | 57.6% | 14.8% | 1.8% | 0.9% | 97.3% (97.0–97.6) |

## Exact by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 28.2% | 29.2% | 28.6% | 26.5% | 33.4% | 23.0% |
| Heuristic, ancient | 16.6% | 21.1% | 25.4% | 26.0% | 33.3% | 23.0% |
| Heuristic, ancient, transversions only | 7.2% | 16.6% | 18.2% | 19.4% | 20.3% | 14.5% |
| Bayesian, uniform prior | 29.8% | 36.0% | 34.2% | 30.6% | 44.6% | 31.1% |
| Bayesian, edge-length prior | 30.7% | 36.3% | 34.1% | 30.6% | 44.4% | 31.3% |
| Bayesian, ancient | 30.4% | 34.3% | 32.2% | 28.8% | 41.1% | 29.1% |
| Bayesian, ancient, transversions only | 24.1% | 23.8% | 25.2% | 24.3% | 29.6% | 19.7% |

## Other lineage by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 5.6% | 2.9% | 1.9% | 1.6% | 0.6% | 0.6% |
| Heuristic, ancient | 2.5% | 2.3% | 1.7% | 1.6% | 0.6% | 0.6% |
| Heuristic, ancient, transversions only | 1.3% | 1.1% | 1.4% | 1.1% | 0.3% | 0.4% |
| Bayesian, uniform prior | 5.0% | 4.0% | 3.3% | 3.5% | 2.0% | 1.8% |
| Bayesian, edge-length prior | 4.4% | 3.9% | 3.3% | 3.5% | 1.9% | 1.8% |
| Bayesian, ancient | 4.7% | 3.8% | 3.3% | 3.0% | 2.1% | 2.5% |
| Bayesian, ancient, transversions only | 3.4% | 3.0% | 2.5% | 2.8% | 1.2% | 1.1% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 1,976 | 1,093 | +8.0 pp | +7.1 to +9.0 pp | 8.2e-57 |
| Bayesian, uniform prior | Heuristic | On lineage | 60 | 156 | -0.9 pp | -1.1 to -0.6 pp | 2.5e-10 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 46 | 46 | +0.0 pp | -0.2 to +0.2 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 13 | 8 | +0.0 pp | -0.0 to +0.1 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 1,785 | 996 | +7.2 pp | +6.2 to +8.1 pp | 3.7e-50 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 160 | 176 | -0.1 pp | -0.5 to +0.2 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 1,393 | 591 | +7.3 pp | +6.5 to +8.1 pp | 2.9e-73 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 237 | 112 | +1.1 pp | +0.8 to +1.5 pp | 1.2e-10 |
| Heuristic, ancient | Heuristic | Exact | 128 | 298 | -1.5 pp | -1.9 to -1.2 pp | 7.3e-16 |
| Heuristic, ancient | Heuristic | On lineage | 9 | 106 | -0.9 pp | -1.1 to -0.7 pp | 3e-21 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 168 | 432 | -2.4 pp | -2.8 to -2.0 pp | 8.3e-27 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 61 | 78 | -0.2 pp | -0.4 to +0.1 pp | 0.7 |

## Against the deepest node the data can show

For 4,219 of 10,993 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 44.7% (43.7–45.6) | 40.3% | 13.1% | 1.3% | 0.7% | 98.1% (97.8–98.3) | 2 |
| Heuristic, ancient | 44.3% (43.4–45.2) | 40.8% | 12.0% | 1.1% | 1.7% | 97.2% (96.8–97.5) | 2 |
| Heuristic, ancient, transversions only | 42.0% (41.1–42.9) | 48.0% | 6.2% | 0.7% | 3.1% | 96.2% (95.8–96.5) | 3 |
| Bayesian, uniform prior | 69.7% (68.8–70.6) | 2.2% | 25.3% | 2.6% | 0.3% | 97.2% (96.9–97.5) | 4 |
| Bayesian, edge-length prior | 69.7% (68.9–70.6) | 2.2% | 25.3% | 2.5% | 0.3% | 97.2% (96.9–97.5) | 4 |
| Bayesian, ancient | 65.5% (64.6–66.4) | 7.5% | 24.0% | 2.7% | 0.3% | 97.0% (96.7–97.3) | 3 |
| Bayesian, ancient, transversions only | 76.9% (76.2–77.7) | 5.6% | 14.8% | 1.8% | 0.9% | 97.3% (97.0–97.6) | 4 |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | < 0.5 | 21 | 4.8% (0.8–22.7) | 14.3% (5.0–34.6) |
| Bayesian, uniform prior | 0.5–0.9 | 1,004 | 32.5% (29.6–35.4) | 8.1% (6.5–9.9) |
| Bayesian, uniform prior | 0.9–0.99 | 2,719 | 34.9% (33.2–36.8) | 3.3% (2.7–4.1) |
| Bayesian, uniform prior | 0.99–0.999 | 2,442 | 28.1% (26.3–29.9) | 2.5% (1.9–3.1) |
| Bayesian, uniform prior | ≥ 0.999 | 4,779 | 42.9% (41.5–44.3) | 1.0% (0.8–1.3) |
| Bayesian, edge-length prior | < 0.5 | 13 | 7.7% (1.4–33.3) | 23.1% (8.2–50.3) |
| Bayesian, edge-length prior | 0.5–0.9 | 1,076 | 33.0% (30.2–35.9) | 7.2% (5.8–9.0) |
| Bayesian, edge-length prior | 0.9–0.99 | 2,927 | 33.6% (31.9–35.3) | 3.2% (2.6–3.9) |
| Bayesian, edge-length prior | 0.99–0.999 | 2,424 | 28.5% (26.8–30.4) | 2.5% (1.9–3.2) |
| Bayesian, edge-length prior | ≥ 0.999 | 4,525 | 43.8% (42.3–45.2) | 1.0% (0.7–1.3) |
| Bayesian, ancient | < 0.5 | 97 | 21.6% (14.6–30.8) | 17.5% (11.2–26.3) |
| Bayesian, ancient | 0.5–0.9 | 2,404 | 31.8% (29.9–33.7) | 6.2% (5.3–7.2) |
| Bayesian, ancient | 0.9–0.99 | 3,485 | 30.1% (28.6–31.7) | 2.2% (1.7–2.7) |
| Bayesian, ancient | 0.99–0.999 | 2,046 | 34.8% (32.7–36.8) | 1.6% (1.2–2.3) |
| Bayesian, ancient | ≥ 0.999 | 2,930 | 41.1% (39.3–42.8) | 0.8% (0.5–1.1) |
| Bayesian, ancient, transversions only | < 0.5 | 60 | 43.3% (31.6–55.9) | 6.7% (2.6–15.9) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 1,622 | 29.5% (27.3–31.7) | 5.1% (4.1–6.3) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 3,377 | 21.9% (20.5–23.3) | 2.0% (1.6–2.5) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 2,281 | 23.7% (22.0–25.5) | 0.8% (0.5–1.3) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 3,557 | 26.9% (25.4–28.4) | 0.6% (0.4–0.9) |
