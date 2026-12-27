# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, HGDP men (labels: yhaplo on the same genotypes, lifted to GRCh37, at 1kG Phase 3 chrY sites)

- Labels: hgdp_yhaplo.tsv: yhaplo 2.1.14.dev5 on these genotypes, each position's records joined, lifted to GRCh37 and restricted to the 1000 Genomes Phase 3 chrY sites
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.3.0, commit `cc603d1b4492`, run 2026-12-26T02:22:36+00:00 in 356 s
- Men scored: 543; excluded: not in vcf 0, no label 0, manual override 0, label unmapped 11
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.6% (1.5–4.3) | 1.8% | 95.4% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Heuristic, ancient | 2.8% (1.7–4.5) | 2.0% | 95.0% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Heuristic, ancient, transversions only | 3.3% (2.1–5.2) | 2.9% | 93.6% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Bayesian, uniform prior | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Bayesian, edge-length prior | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Bayesian, ancient | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) |
| Bayesian, ancient, transversions only | 3.9% (2.5–5.8) | 1.1% | 94.8% | 0.2% | 0.0% | 99.8% (99.0–100.0) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 543 |
| Heuristic | 2.6% |
| Heuristic, ancient | 2.8% |
| Heuristic, ancient, transversions only | 3.3% |
| Bayesian, uniform prior | 2.9% |
| Bayesian, edge-length prior | 2.9% |
| Bayesian, ancient | 2.9% |
| Bayesian, ancient, transversions only | 3.9% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 543 |
| Heuristic | 0.2% |
| Heuristic, ancient | 0.2% |
| Heuristic, ancient, transversions only | 0.2% |
| Bayesian, uniform prior | 0.2% |
| Bayesian, edge-length prior | 0.2% |
| Bayesian, ancient | 0.2% |
| Bayesian, ancient, transversions only | 0.2% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 8 | 6 | +0.4 pp | -1.1 to +1.9 pp | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 8 | 7 | +0.2 pp | -1.4 to +1.8 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 8 | 5 | +0.6 pp | -0.9 to +2.1 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 1 | 0 | +0.2 pp | -0.6 to +1.1 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |

## Against the deepest node the data can show

For 0 of 543 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.6% (1.5–4.3) | 1.8% | 95.4% | 0.2% | 0.0% | 99.8% (99.0–100.0) | 3 |
| Heuristic, ancient | 2.8% (1.7–4.5) | 2.0% | 95.0% | 0.2% | 0.0% | 99.8% (99.0–100.0) | 3 |
| Heuristic, ancient, transversions only | 3.7% (2.4–5.6) | 2.6% | 93.6% | 0.2% | 0.0% | 99.8% (99.0–100.0) | 3 |
| Bayesian, uniform prior | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) | – |
| Bayesian, edge-length prior | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) | – |
| Bayesian, ancient | 2.9% (1.8–4.7) | 0.0% | 96.9% | 0.2% | 0.0% | 99.8% (99.0–100.0) | – |
| Bayesian, ancient, transversions only | 5.0% (3.4–7.1) | 0.0% | 94.8% | 0.2% | 0.0% | 99.8% (99.0–100.0) | – |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | 0.5–0.9 | 2 | 0.0% (0.0–65.8) | 0.0% (0.0–65.8) |
| Bayesian, uniform prior | 0.9–0.99 | 62 | 6.5% (2.5–15.4) | 0.0% (0.0–5.8) |
| Bayesian, uniform prior | 0.99–0.999 | 44 | 9.1% (3.6–21.2) | 0.0% (0.0–8.0) |
| Bayesian, uniform prior | ≥ 0.999 | 435 | 1.8% (0.9–3.6) | 0.2% (0.0–1.3) |
| Bayesian, edge-length prior | 0.5–0.9 | 15 | 0.0% (0.0–20.4) | 0.0% (0.0–20.4) |
| Bayesian, edge-length prior | 0.9–0.99 | 55 | 5.5% (1.9–14.9) | 0.0% (0.0–6.5) |
| Bayesian, edge-length prior | 0.99–0.999 | 40 | 12.5% (5.5–26.1) | 0.0% (0.0–8.8) |
| Bayesian, edge-length prior | ≥ 0.999 | 433 | 1.8% (0.9–3.6) | 0.2% (0.0–1.3) |
| Bayesian, ancient | 0.5–0.9 | 33 | 6.1% (1.7–19.6) | 0.0% (0.0–10.4) |
| Bayesian, ancient | 0.9–0.99 | 104 | 5.8% (2.7–12.0) | 0.0% (0.0–3.6) |
| Bayesian, ancient | 0.99–0.999 | 38 | 0.0% (0.0–9.2) | 0.0% (0.0–9.2) |
| Bayesian, ancient | ≥ 0.999 | 368 | 2.2% (1.1–4.2) | 0.3% (0.0–1.5) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 40 | 7.5% (2.6–19.9) | 0.0% (0.0–8.8) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 109 | 4.6% (2.0–10.3) | 0.0% (0.0–3.4) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 89 | 4.5% (1.8–11.0) | 1.1% (0.2–6.1) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 305 | 3.0% (1.6–5.5) | 0.0% (0.0–1.2) |
