# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, HGDP men (labels: yhaplo on the same genotypes, lifted to GRCh37, at 1kG Phase 3 chrY sites)

- Labels: hgdp_yhaplo.tsv: yhaplo 2.1.14.dev5 on these genotypes, lifted to GRCh37 and restricted to the 1000 Genomes Phase 3 chrY sites
- Reference bundle: none (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`, fetched 2026-12-14
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day
- yallHap 2.2.0, commit `bc8cb59e8348`, run 2026-12-17T11:59:25+00:00 in 327 s
- Men scored: 545; excluded: not in vcf 0, no label 0, manual override 0, label unmapped 9
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.9% (1.8–4.7) | 1.8% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Heuristic, ancient | 2.8% (1.7–4.5) | 2.0% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Heuristic, ancient, transversions only | 3.7% (2.4–5.6) | 3.3% | 92.7% | 0.4% | 0.0% | 99.6% (98.7–99.9) |
| Bayesian, uniform prior | 2.9% (1.8–4.7) | 0.2% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, edge-length prior | 2.9% (1.8–4.7) | 0.2% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, ancient | 2.9% (1.8–4.7) | 0.0% | 96.5% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, ancient, transversions only | 3.7% (2.4–5.6) | 1.1% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 545 |
| Heuristic | 2.9% |
| Heuristic, ancient | 2.8% |
| Heuristic, ancient, transversions only | 3.7% |
| Bayesian, uniform prior | 2.9% |
| Bayesian, edge-length prior | 2.9% |
| Bayesian, ancient | 2.9% |
| Bayesian, ancient, transversions only | 3.7% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 545 |
| Heuristic | 0.6% |
| Heuristic, ancient | 0.6% |
| Heuristic, ancient, transversions only | 0.4% |
| Bayesian, uniform prior | 0.6% |
| Bayesian, edge-length prior | 0.6% |
| Bayesian, ancient | 0.6% |
| Bayesian, ancient, transversions only | 0.6% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 7 | 7 | +0.0 pp | -1.5 to +1.5 pp | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 0 | 0 | +0.0 pp | -0.7 to +0.7 pp | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 8 | 7 | +0.2 pp | -1.4 to +1.8 pp | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 9 | 9 | +0.0 pp | -1.7 to +1.7 pp | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 1 | -0.2 pp | -1.1 to +0.6 pp | 1 |
| Heuristic, ancient | Heuristic | Exact | 1 | 2 | -0.2 pp | -1.2 to +0.8 pp | 1 |
| Heuristic, ancient | Heuristic | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 1 | 1 | +0.0 pp | -0.9 to +0.9 pp | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | -0.8 to +0.8 pp | 1 |

## Against the deepest node the data can show

For 5 of 545 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.9% (1.8–4.7) | 1.8% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) | 3 |
| Heuristic, ancient | 2.8% (1.7–4.5) | 2.0% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) | 3 |
| Heuristic, ancient, transversions only | 4.0% (2.7–6.0) | 2.9% | 92.7% | 0.4% | 0.0% | 99.6% (98.7–99.9) | 1 |
| Bayesian, uniform prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, edge-length prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, ancient | 2.9% (1.8–4.7) | 0.0% | 96.5% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, ancient, transversions only | 4.8% (3.3–6.9) | 0.0% | 94.7% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |

## Agreement with the labels by the reported posterior

Men are grouped by the posterior the Bayesian engine reported for its call; men with
no call are left out, and the heuristic reports no posterior. Each cell is the share
of the group's men whose call is exactly the label, or on another lineage than the
label, with a 95% Wilson interval. This is agreement with the published labels,
not accuracy: the labels are another tool's calls. Posteriors are binned as written
to calls.tsv: six decimals from 2.2, four in the files committed before.

| Configuration | Posterior | Men | Exact | Other lineage |
|---|---|---:|---:|---:|
| Bayesian, uniform prior | 0.5–0.9 | 3 | 0.0% (0.0–56.1) | 0.0% (0.0–56.1) |
| Bayesian, uniform prior | 0.9–0.99 | 71 | 4.2% (1.4–11.7) | 1.4% (0.2–7.6) |
| Bayesian, uniform prior | 0.99–0.999 | 45 | 8.9% (3.5–20.7) | 0.0% (0.0–7.9) |
| Bayesian, uniform prior | ≥ 0.999 | 426 | 2.1% (1.1–4.0) | 0.5% (0.1–1.7) |
| Bayesian, edge-length prior | 0.5–0.9 | 21 | 0.0% (0.0–15.5) | 4.8% (0.8–22.7) |
| Bayesian, edge-length prior | 0.9–0.99 | 60 | 3.3% (0.9–11.4) | 0.0% (0.0–6.0) |
| Bayesian, edge-length prior | 0.99–0.999 | 40 | 12.5% (5.5–26.1) | 0.0% (0.0–8.8) |
| Bayesian, edge-length prior | ≥ 0.999 | 424 | 2.1% (1.1–4.0) | 0.5% (0.1–1.7) |
| Bayesian, ancient | < 0.5 | 1 | 0.0% (0.0–79.3) | 0.0% (0.0–79.3) |
| Bayesian, ancient | 0.5–0.9 | 43 | 4.7% (1.3–15.5) | 2.3% (0.4–12.1) |
| Bayesian, ancient | 0.9–0.99 | 104 | 5.8% (2.7–12.0) | 0.0% (0.0–3.6) |
| Bayesian, ancient | 0.99–0.999 | 40 | 0.0% (0.0–8.8) | 0.0% (0.0–8.8) |
| Bayesian, ancient | ≥ 0.999 | 357 | 2.2% (1.1–4.4) | 0.6% (0.2–2.0) |
| Bayesian, ancient, transversions only | < 0.5 | 1 | 0.0% (0.0–79.3) | 0.0% (0.0–79.3) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 65 | 4.6% (1.6–12.7) | 0.0% (0.0–5.6) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 108 | 4.6% (2.0–10.4) | 0.9% (0.2–5.1) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 76 | 6.6% (2.8–14.5) | 0.0% (0.0–4.8) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 295 | 2.4% (1.2–4.8) | 0.7% (0.2–2.4) |
