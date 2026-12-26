# Concordance: AADR v66.p1 1240K (doi:10.7910/DVN/FFIDCW)

- Labels: anno column 35, Y haplogroup in terminal mutation notation (YFull 12.03)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.3.0, commit `cc603d1b4492`, run 2026-12-26T01:42:14+00:00 in 2,587 s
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
| Bayesian, uniform prior | 36.5% (35.6–37.4) | 36.6% | 24.3% | 2.3% | 0.3% | 97.4% (97.1–97.7) |
| Bayesian, edge-length prior | 36.3% (35.4–37.2) | 36.7% | 24.4% | 2.3% | 0.3% | 97.4% (97.1–97.7) |
| Bayesian, ancient | 33.1% (32.2–33.9) | 42.9% | 22.1% | 1.7% | 0.3% | 98.0% (97.7–98.3) |
| Bayesian, ancient, transversions only | 24.4% (23.6–25.2) | 59.7% | 13.6% | 1.3% | 0.9% | 97.8% (97.5–98.0) |

## Exact by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 28.2% | 29.2% | 28.6% | 26.5% | 33.4% | 23.0% |
| Heuristic, ancient | 16.6% | 21.1% | 25.4% | 26.0% | 33.3% | 23.0% |
| Heuristic, ancient, transversions only | 7.2% | 16.6% | 18.2% | 19.4% | 20.3% | 14.5% |
| Bayesian, uniform prior | 31.7% | 36.8% | 34.5% | 30.7% | 44.5% | 30.8% |
| Bayesian, edge-length prior | 32.6% | 37.1% | 34.4% | 30.6% | 43.9% | 30.6% |
| Bayesian, ancient | 31.3% | 34.5% | 33.0% | 29.3% | 39.0% | 27.2% |
| Bayesian, ancient, transversions only | 23.2% | 22.6% | 26.0% | 24.1% | 29.1% | 18.9% |

## Other lineage by share of chrY sites called

| Configuration | 0%-1% | 1%-4% | 4%-10% | 10%-25% | 25%-50% | 50%-100% |
|---|---:|---:|---:|---:|---:|---:|
| *n* | 319 | 1,056 | 1,146 | 1,586 | 3,837 | 3,049 |
| Heuristic | 5.6% | 2.9% | 1.9% | 1.6% | 0.6% | 0.6% |
| Heuristic, ancient | 2.5% | 2.3% | 1.7% | 1.6% | 0.6% | 0.6% |
| Heuristic, ancient, transversions only | 1.3% | 1.1% | 1.4% | 1.1% | 0.3% | 0.4% |
| Bayesian, uniform prior | 4.1% | 3.8% | 3.2% | 3.1% | 1.8% | 1.6% |
| Bayesian, edge-length prior | 4.1% | 3.8% | 3.1% | 3.0% | 1.7% | 1.6% |
| Bayesian, ancient | 3.8% | 3.2% | 2.5% | 2.3% | 1.1% | 1.0% |
| Bayesian, ancient, transversions only | 2.8% | 2.5% | 1.7% | 2.2% | 0.9% | 0.8% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 1,913 | 1,027 | +8.1 pp | +7.1 to +9.0 pp | 9.4e-60 |
| Bayesian, uniform prior | Heuristic | On lineage | 60 | 131 | -0.6 pp | -0.9 to -0.4 pp | 9.1e-07 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 49 | 72 | -0.2 pp | -0.4 to -0.0 pp | 0.09 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 7 | 5 | +0.0 pp | -0.1 to +0.1 pp | 0.77 |
| Bayesian, ancient | Heuristic, ancient | Exact | 1,575 | 901 | +6.1 pp | +5.3 to +7.0 pp | 3.1e-41 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 166 | 72 | +0.9 pp | +0.6 to +1.1 pp | 4.1e-09 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 1,291 | 542 | +6.8 pp | +6.1 to +7.6 pp | 3e-69 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 237 | 66 | +1.6 pp | +1.3 to +1.9 pp | 7e-23 |
| Heuristic, ancient | Heuristic | Exact | 128 | 298 | -1.5 pp | -1.9 to -1.2 pp | 5.2e-16 |
| Heuristic, ancient | Heuristic | On lineage | 9 | 106 | -0.9 pp | -1.1 to -0.7 pp | 2.6e-21 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 192 | 574 | -3.5 pp | -4.0 to -3.0 pp | 5.2e-44 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 72 | 4 | +0.6 pp | +0.5 to +0.8 pp | 2.2e-16 |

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
| Bayesian, uniform prior | 69.7% (68.8–70.5) | 3.4% | 24.3% | 2.3% | 0.3% | 97.4% (97.1–97.7) | 4 |
| Bayesian, edge-length prior | 69.4% (68.6–70.3) | 3.5% | 24.5% | 2.3% | 0.3% | 97.4% (97.1–97.7) | 3 |
| Bayesian, ancient | 63.8% (62.9–64.7) | 12.1% | 22.1% | 1.7% | 0.3% | 98.0% (97.7–98.3) | 3 |
| Bayesian, ancient, transversions only | 75.5% (74.7–76.3) | 8.6% | 13.6% | 1.3% | 0.9% | 97.8% (97.5–98.0) | 4 |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | 0.5–0.9 | 720 | 35.4% (32.0–39.0) | 6.9% (5.3–9.0) |
| Bayesian, uniform prior | 0.9–0.99 | 2,732 | 34.8% (33.0–36.6) | 3.3% (2.7–4.1) |
| Bayesian, uniform prior | 0.99–0.999 | 2,524 | 27.5% (25.8–29.3) | 2.6% (2.0–3.3) |
| Bayesian, uniform prior | ≥ 0.999 | 4,989 | 42.4% (41.0–43.8) | 1.0% (0.8–1.3) |
| Bayesian, edge-length prior | 0.5–0.9 | 776 | 35.3% (32.0–38.7) | 6.4% (4.9–8.4) |
| Bayesian, edge-length prior | 0.9–0.99 | 2,949 | 33.3% (31.7–35.1) | 3.2% (2.6–3.8) |
| Bayesian, edge-length prior | 0.99–0.999 | 2,507 | 28.2% (26.4–30.0) | 2.6% (2.0–3.3) |
| Bayesian, edge-length prior | ≥ 0.999 | 4,731 | 42.9% (41.5–44.3) | 1.0% (0.7–1.3) |
| Bayesian, ancient | 0.5–0.9 | 1,746 | 30.1% (28.0–32.3) | 2.5% (1.8–3.3) |
| Bayesian, ancient | 0.9–0.99 | 3,683 | 29.5% (28.0–31.0) | 2.2% (1.8–2.8) |
| Bayesian, ancient | 0.99–0.999 | 2,359 | 31.5% (29.6–33.4) | 1.6% (1.1–2.2) |
| Bayesian, ancient | ≥ 0.999 | 3,174 | 40.4% (38.7–42.1) | 0.8% (0.5–1.1) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 1,207 | 30.7% (28.2–33.4) | 2.7% (2.0–3.8) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 3,498 | 21.9% (20.5–23.3) | 1.9% (1.5–2.5) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 2,402 | 23.2% (21.5–24.9) | 0.8% (0.5–1.3) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 3,786 | 26.2% (24.9–27.7) | 0.7% (0.4–1.0) |
