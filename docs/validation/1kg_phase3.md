# Concordance: 1000 Genomes Phase 3 chrY (labels: yhaplo 1000Y output)

- Labels: 1kg_yhaplo.tsv: yhaplo's calls for the 1000Y men (Poznik et al. 2016)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.3.0, commit `cc603d1b4492`, run 2026-12-26T01:54:39+00:00 in 289 s
- Men scored: 1,201; excluded: not in vcf 11, no label 0, manual override 0, label unmapped 32
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 13.9% (12.1–16.0) | 6.7% | 79.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 14.2% (12.3–16.2) | 6.3% | 79.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient, transversions only | 13.8% (12.0–15.9) | 18.2% | 67.9% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, uniform prior | 13.6% (11.8–15.6) | 0.7% | 85.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 13.7% (11.8–15.7) | 1.2% | 85.1% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 15.1% (13.2–17.2) | 1.2% | 83.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 17.5% (15.4–19.7) | 10.6% | 71.9% | 0.1% | 0.0% | 99.9% (99.5–100.0) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,201 |
| Heuristic | 13.9% |
| Heuristic, ancient | 14.2% |
| Heuristic, ancient, transversions only | 13.8% |
| Bayesian, uniform prior | 13.6% |
| Bayesian, edge-length prior | 13.7% |
| Bayesian, ancient | 15.1% |
| Bayesian, ancient, transversions only | 17.5% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,201 |
| Heuristic | 0.1% |
| Heuristic, ancient | 0.1% |
| Heuristic, ancient, transversions only | 0.1% |
| Bayesian, uniform prior | 0.1% |
| Bayesian, edge-length prior | 0.1% |
| Bayesian, ancient | 0.1% |
| Bayesian, ancient, transversions only | 0.1% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 43 | 47 | -0.3 pp | -1.9 to +1.2 pp | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 8 | 7 | +0.1 pp | -0.6 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 51 | 40 | +0.9 pp | -0.7 to +2.5 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 97 | 53 | +3.7 pp | +1.7 to +5.7 pp | 0.0049 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 5 | 2 | +0.2 pp | -0.3 to +0.8 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 23 | 5 | +1.5 pp | +0.6 to +2.4 pp | 0.01 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |

## Against the deepest node the data can show

For 0 of 1,201 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 13.9% (12.1–16.0) | 6.7% | 79.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient | 14.2% (12.3–16.2) | 6.3% | 79.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient, transversions only | 17.1% (15.0–19.3) | 15.0% | 67.9% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 2 |
| Bayesian, uniform prior | 13.6% (11.8–15.6) | 0.7% | 85.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 13.7% (11.8–15.7) | 1.2% | 85.1% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 15.1% (13.2–17.2) | 1.2% | 83.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 25.7% (23.3–28.3) | 2.3% | 71.9% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 2 |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | 0.5–0.9 | 65 | 7.7% (3.3–16.8) | 0.0% (0.0–5.6) |
| Bayesian, uniform prior | 0.9–0.99 | 257 | 8.9% (6.0–13.1) | 0.0% (0.0–1.5) |
| Bayesian, uniform prior | 0.99–0.999 | 132 | 8.3% (4.7–14.3) | 0.0% (0.0–2.8) |
| Bayesian, uniform prior | ≥ 0.999 | 747 | 16.6% (14.1–19.4) | 0.1% (0.0–0.8) |
| Bayesian, edge-length prior | 0.5–0.9 | 86 | 8.1% (4.0–15.9) | 0.0% (0.0–4.3) |
| Bayesian, edge-length prior | 0.9–0.99 | 196 | 6.6% (3.9–11.0) | 0.0% (0.0–1.9) |
| Bayesian, edge-length prior | 0.99–0.999 | 129 | 16.3% (10.9–23.6) | 0.0% (0.0–2.9) |
| Bayesian, edge-length prior | ≥ 0.999 | 790 | 15.6% (13.2–18.3) | 0.1% (0.0–0.7) |
| Bayesian, ancient | 0.5–0.9 | 196 | 8.2% (5.1–12.8) | 0.0% (0.0–1.9) |
| Bayesian, ancient | 0.9–0.99 | 279 | 15.4% (11.6–20.1) | 0.0% (0.0–1.4) |
| Bayesian, ancient | 0.99–0.999 | 163 | 18.4% (13.2–25.1) | 0.0% (0.0–2.3) |
| Bayesian, ancient | ≥ 0.999 | 563 | 16.3% (13.5–19.6) | 0.2% (0.0–1.0) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 216 | 16.7% (12.3–22.2) | 0.0% (0.0–1.7) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 376 | 10.6% (7.9–14.2) | 0.3% (0.0–1.5) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 193 | 28.5% (22.6–35.2) | 0.0% (0.0–2.0) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 416 | 19.0% (15.5–23.0) | 0.0% (0.0–0.9) |
