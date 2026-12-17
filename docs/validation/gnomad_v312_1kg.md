# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, 1000 Genomes men (labels: yhaplo 1000Y output)

- Labels: gnomad_1kg_labels.tsv: yhaplo's 1000Y calls for the men scored in results/1kg_phase3 (Poznik et al. 2016)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.2.0, commit `bc8cb59e8348`, run 2026-12-17T11:47:39+00:00 in 537 s
- Men scored: 1,199; excluded: not in vcf 2, no label 0, manual override 0, label unmapped 0
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.8% (10.1–13.7) | 4.3% | 83.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 11.5% (9.8–13.4) | 3.9% | 84.5% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient, transversions only | 11.6% (9.9–13.5) | 11.3% | 77.1% | 0.0% | 0.0% | 100.0% (99.7–100.0) |
| Bayesian, uniform prior | 8.8% (7.4–10.6) | 0.7% | 90.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 9.0% (7.5–10.8) | 0.7% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 9.0% (7.5–10.8) | 0.3% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 10.9% (9.3–12.8) | 2.7% | 86.1% | 0.3% | 0.0% | 99.7% (99.1–99.9) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 11.8% |
| Heuristic, ancient | 11.5% |
| Heuristic, ancient, transversions only | 11.6% |
| Bayesian, uniform prior | 8.8% |
| Bayesian, edge-length prior | 9.0% |
| Bayesian, ancient | 9.0% |
| Bayesian, ancient, transversions only | 10.9% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 0.1% |
| Heuristic, ancient | 0.1% |
| Heuristic, ancient, transversions only | 0.0% |
| Bayesian, uniform prior | 0.1% |
| Bayesian, edge-length prior | 0.1% |
| Bayesian, ancient | 0.1% |
| Bayesian, ancient, transversions only | 0.3% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 25 | 60 | -2.9 pp | -4.5 to -1.4 pp | 0.0022 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 2 | 0 | +0.2 pp | -0.2 to +0.6 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 29 | 59 | -2.5 pp | -4.1 to -1.0 pp | 0.02 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 63 | 71 | -0.7 pp | -2.6 to +1.2 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 4 | -0.3 pp | -0.9 to +0.0 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 1 | 4 | -0.3 pp | -0.7 to +0.2 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 7 | 5 | +0.2 pp | -0.5 to +0.8 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |

## Against the deepest node the data can show

For 20 of 1,199 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 12.3% (10.6–14.3) | 3.8% | 83.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient | 11.5% (9.8–13.4) | 3.9% | 84.5% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient, transversions only | 13.4% (11.6–15.5) | 9.4% | 77.1% | 0.0% | 0.0% | 100.0% (99.7–100.0) | 1 |
| Bayesian, uniform prior | 9.3% (7.8–11.1) | 0.2% | 90.4% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 9.5% (8.0–11.3) | 0.2% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 9.0% (7.5–10.8) | 0.3% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 13.3% (11.5–15.3) | 0.3% | 86.1% | 0.3% | 0.0% | 99.7% (99.1–99.9) | 1 |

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
| Bayesian, uniform prior | 0.5–0.9 | 10 | 0.0% (0.0–27.8) | 0.0% (0.0–27.8) |
| Bayesian, uniform prior | 0.9–0.99 | 161 | 8.7% (5.3–14.1) | 0.0% (0.0–2.3) |
| Bayesian, uniform prior | 0.99–0.999 | 152 | 5.3% (2.7–10.0) | 0.0% (0.0–2.5) |
| Bayesian, uniform prior | ≥ 0.999 | 875 | 9.6% (7.8–11.7) | 0.1% (0.0–0.6) |
| Bayesian, edge-length prior | 0.5–0.9 | 62 | 4.8% (1.7–13.3) | 0.0% (0.0–5.8) |
| Bayesian, edge-length prior | 0.9–0.99 | 156 | 4.5% (2.2–9.0) | 0.0% (0.0–2.4) |
| Bayesian, edge-length prior | 0.99–0.999 | 97 | 12.4% (7.2–20.4) | 0.0% (0.0–3.8) |
| Bayesian, edge-length prior | ≥ 0.999 | 884 | 9.7% (7.9–11.9) | 0.1% (0.0–0.6) |
| Bayesian, ancient | < 0.5 | 3 | 0.0% (0.0–56.1) | 0.0% (0.0–56.1) |
| Bayesian, ancient | 0.5–0.9 | 127 | 6.3% (3.2–11.9) | 0.0% (0.0–2.9) |
| Bayesian, ancient | 0.9–0.99 | 254 | 7.9% (5.2–11.8) | 0.0% (0.0–1.5) |
| Bayesian, ancient | 0.99–0.999 | 94 | 7.4% (3.7–14.6) | 0.0% (0.0–3.9) |
| Bayesian, ancient | ≥ 0.999 | 721 | 10.1% (8.1–12.5) | 0.1% (0.0–0.8) |
| Bayesian, ancient, transversions only | < 0.5 | 2 | 0.0% (0.0–65.8) | 0.0% (0.0–65.8) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 122 | 12.3% (7.6–19.3) | 2.5% (0.8–7.0) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 306 | 11.8% (8.6–15.9) | 0.3% (0.1–1.8) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 158 | 5.7% (3.0–10.5) | 0.0% (0.0–2.4) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 611 | 11.6% (9.3–14.4) | 0.0% (0.0–0.6) |
