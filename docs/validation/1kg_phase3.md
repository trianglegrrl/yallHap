# Concordance: 1000 Genomes Phase 3 chrY (labels: yhaplo 1000Y output)

- Labels: 1kg_yhaplo.tsv: yhaplo's calls for the 1000Y men (Poznik et al. 2016)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.2.0, commit `bc8cb59e8348`, run 2026-12-17T11:36:32+00:00 in 202 s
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
| Bayesian, uniform prior | 13.3% (11.5–15.4) | 0.6% | 86.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 13.6% (11.8–15.6) | 0.8% | 85.5% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 14.0% (12.1–16.1) | 0.9% | 85.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 16.7% (14.7–18.9) | 9.2% | 74.1% | 0.1% | 0.0% | 99.9% (99.5–100.0) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,201 |
| Heuristic | 13.9% |
| Heuristic, ancient | 14.2% |
| Heuristic, ancient, transversions only | 13.8% |
| Bayesian, uniform prior | 13.3% |
| Bayesian, edge-length prior | 13.6% |
| Bayesian, ancient | 14.0% |
| Bayesian, ancient, transversions only | 16.7% |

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
| Bayesian, uniform prior | Heuristic | Exact | 44 | 51 | -0.6 pp | -2.2 to +1.0 pp | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 6 | 3 | +0.2 pp | -0.3 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 44 | 46 | -0.2 pp | -1.7 to +1.4 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 94 | 60 | +2.8 pp | +0.8 to +4.9 pp | 0.092 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 5 | 2 | +0.2 pp | -0.3 to +0.8 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 13 | 5 | +0.7 pp | -0.1 to +1.4 pp | 1 |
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
| Bayesian, uniform prior | 13.3% (11.5–15.4) | 0.6% | 86.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 13.6% (11.8–15.6) | 0.8% | 85.5% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 14.0% (12.1–16.1) | 0.9% | 85.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 24.1% (21.8–26.6) | 1.7% | 74.1% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 3 |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | < 0.5 | 1 | 0.0% (0.0–79.3) | 0.0% (0.0–79.3) |
| Bayesian, uniform prior | 0.5–0.9 | 85 | 7.1% (3.3–14.6) | 0.0% (0.0–4.3) |
| Bayesian, uniform prior | 0.9–0.99 | 251 | 9.2% (6.2–13.4) | 0.0% (0.0–1.5) |
| Bayesian, uniform prior | 0.99–0.999 | 128 | 8.6% (4.9–14.7) | 0.0% (0.0–2.9) |
| Bayesian, uniform prior | ≥ 0.999 | 736 | 16.3% (13.8–19.1) | 0.1% (0.0–0.8) |
| Bayesian, edge-length prior | < 0.5 | 1 | 0.0% (0.0–79.3) | 0.0% (0.0–79.3) |
| Bayesian, edge-length prior | 0.5–0.9 | 128 | 8.6% (4.9–14.7) | 0.0% (0.0–2.9) |
| Bayesian, edge-length prior | 0.9–0.99 | 188 | 6.4% (3.7–10.8) | 0.0% (0.0–2.0) |
| Bayesian, edge-length prior | 0.99–0.999 | 123 | 17.1% (11.4–24.7) | 0.0% (0.0–3.0) |
| Bayesian, edge-length prior | ≥ 0.999 | 761 | 15.6% (13.2–18.4) | 0.1% (0.0–0.7) |
| Bayesian, ancient | < 0.5 | 9 | 0.0% (0.0–29.9) | 0.0% (0.0–29.9) |
| Bayesian, ancient | 0.5–0.9 | 249 | 6.4% (4.0–10.2) | 0.0% (0.0–1.5) |
| Bayesian, ancient | 0.9–0.99 | 259 | 14.7% (10.9–19.5) | 0.0% (0.0–1.5) |
| Bayesian, ancient | 0.99–0.999 | 152 | 19.1% (13.6–26.1) | 0.0% (0.0–2.5) |
| Bayesian, ancient | ≥ 0.999 | 532 | 16.0% (13.1–19.3) | 0.2% (0.0–1.1) |
| Bayesian, ancient, transversions only | < 0.5 | 10 | 10.0% (1.8–40.4) | 0.0% (0.0–27.8) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 260 | 15.0% (11.2–19.8) | 0.0% (0.0–1.5) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 350 | 10.3% (7.5–13.9) | 0.3% (0.1–1.6) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 184 | 26.1% (20.3–32.9) | 0.0% (0.0–2.0) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 397 | 19.1% (15.6–23.3) | 0.0% (0.0–1.0) |
