# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, 1000 Genomes men (labels: yhaplo 1000Y output)

- Labels: gnomad_1kg_labels.tsv: yhaplo's 1000Y calls for the men scored in results/1kg_phase3 (Poznik et al. 2016)
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.3.0, commit `cc603d1b4492`, run 2026-12-26T02:09:26+00:00 in 727 s
- Men scored: 1,199; excluded: not in vcf 2, no label 0, manual override 0, label unmapped 0
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.2% (9.5–13.1) | 3.9% | 84.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 11.3% (9.6–13.2) | 3.7% | 85.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient, transversions only | 12.2% (10.4–14.1) | 9.4% | 78.3% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, uniform prior | 9.1% (7.6–10.9) | 0.3% | 90.6% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 9.4% (7.9–11.2) | 0.3% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 9.4% (7.9–11.2) | 0.3% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 11.2% (9.5–13.1) | 3.0% | 85.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 11.2% |
| Heuristic, ancient | 11.3% |
| Heuristic, ancient, transversions only | 12.2% |
| Bayesian, uniform prior | 9.1% |
| Bayesian, edge-length prior | 9.4% |
| Bayesian, ancient | 9.4% |
| Bayesian, ancient, transversions only | 11.2% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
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
| Bayesian, uniform prior | Heuristic | Exact | 31 | 56 | -2.1 pp | -3.6 to -0.6 pp | 0.12 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 4 | 0 | +0.3 pp | -0.1 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 29 | 51 | -1.8 pp | -3.3 to -0.4 pp | 0.2 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 53 | 65 | -1.0 pp | -2.8 to +0.8 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 2 | 1 | +0.1 pp | -0.3 to +0.5 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 7 | 3 | +0.3 pp | -0.3 to +0.9 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.4 to +0.4 pp | 1 |

## Against the deepest node the data can show

For 1 of 1,199 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.3% (9.6–13.2) | 3.8% | 84.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient | 11.3% (9.6–13.2) | 3.7% | 85.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient, transversions only | 14.0% (12.2–16.1) | 7.6% | 78.3% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, uniform prior | 9.2% (7.7–10.9) | 0.2% | 90.6% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 9.5% (8.0–11.3) | 0.2% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 9.4% (7.9–11.2) | 0.3% | 90.2% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 13.6% (11.8–15.7) | 0.5% | 85.8% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | 0.5–0.9 | 4 | 25.0% (4.6–69.9) | 0.0% (0.0–49.0) |
| Bayesian, uniform prior | 0.9–0.99 | 156 | 10.3% (6.4–16.0) | 0.0% (0.0–2.4) |
| Bayesian, uniform prior | 0.99–0.999 | 143 | 6.3% (3.3–11.5) | 0.0% (0.0–2.6) |
| Bayesian, uniform prior | ≥ 0.999 | 896 | 9.3% (7.5–11.3) | 0.1% (0.0–0.6) |
| Bayesian, edge-length prior | 0.5–0.9 | 37 | 10.8% (4.3–24.7) | 0.0% (0.0–9.4) |
| Bayesian, edge-length prior | 0.9–0.99 | 160 | 6.9% (3.9–11.9) | 0.0% (0.0–2.3) |
| Bayesian, edge-length prior | 0.99–0.999 | 98 | 11.2% (6.4–19.0) | 0.0% (0.0–3.8) |
| Bayesian, edge-length prior | ≥ 0.999 | 904 | 9.6% (7.9–11.7) | 0.1% (0.0–0.6) |
| Bayesian, ancient | 0.5–0.9 | 93 | 8.6% (4.4–16.1) | 0.0% (0.0–4.0) |
| Bayesian, ancient | 0.9–0.99 | 259 | 7.3% (4.7–11.2) | 0.0% (0.0–1.5) |
| Bayesian, ancient | 0.99–0.999 | 107 | 9.3% (5.2–16.4) | 0.0% (0.0–3.5) |
| Bayesian, ancient | ≥ 0.999 | 740 | 10.3% (8.3–12.7) | 0.1% (0.0–0.8) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 94 | 13.8% (8.3–22.2) | 0.0% (0.0–3.9) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 311 | 11.3% (8.2–15.2) | 0.0% (0.0–1.2) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 150 | 4.7% (2.3–9.3) | 0.7% (0.1–3.7) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 644 | 12.3% (10.0–15.0) | 0.0% (0.0–0.6) |
