# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, HGDP men (labels: yhaplo on the same genotypes, lifted to GRCh37, at 1kG Phase 3 chrY sites)

- Labels: hgdp_yhaplo.tsv: yhaplo 2.1.14.dev5 on these genotypes, lifted to GRCh37 and restricted to the 1000 Genomes Phase 3 chrY sites
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `f66fad77c57795923b086a724e66674ead787302da70c48661ea4ca77ac5dd34`, download date not recorded
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `38585b7d2c323cba4e1f3b7eec5e351c917c038a4f97b424e69e022f5a400df1`, download date not recorded
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download --bundle 2026.10` fetches whatever YBrowse serves that day
- yallHap 1.0.1, commit `c16de5cb7617`, run 2026-10-30T12:08:47+00:00 in 545 s
- Men scored: 545; excluded: not in vcf 0, no label 0, manual override 0, label unmapped 9
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.9% (1.8–4.7) | 2.0% | 94.5% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Heuristic, ancient | 4.6% (3.1–6.7) | 69.5% | 25.5% | 0.4% | 0.0% | 99.6% (98.7–99.9) |
| Heuristic, ancient, transversions only | 5.1% (3.6–7.3) | 40.2% | 54.3% | 0.4% | 0.0% | 99.6% (98.7–99.9) |
| Bayesian, uniform prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, edge-length prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, ancient | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) |
| Bayesian, ancient, transversions only | 4.4% (3.0–6.5) | 1.3% | 93.8% | 0.6% | 0.0% | 99.4% (98.4–99.8) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 545 |
| Heuristic | 2.9% |
| Heuristic, ancient | 4.6% |
| Heuristic, ancient, transversions only | 5.1% |
| Bayesian, uniform prior | 3.1% |
| Bayesian, edge-length prior | 3.1% |
| Bayesian, ancient | 3.1% |
| Bayesian, ancient, transversions only | 4.4% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 545 |
| Heuristic | 0.6% |
| Heuristic, ancient | 0.4% |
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
| Bayesian, uniform prior | Heuristic | Exact | 8 | 7 | +0.2 pp | – | 1 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 14 | 22 | -1.5 pp | – | 1 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 1 | -0.2 pp | – | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 16 | 20 | -0.7 pp | – | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 1 | -0.2 pp | – | 1 |
| Heuristic, ancient | Heuristic | Exact | 21 | 12 | +1.7 pp | – | 1 |
| Heuristic, ancient | Heuristic | On lineage | 1 | 0 | +0.2 pp | – | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | – | 1 |

## Against the deepest node the data can show

For 0 of 545 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 2.9% (1.8–4.7) | 2.0% | 94.5% | 0.6% | 0.0% | 99.4% (98.4–99.8) | 3 |
| Heuristic, ancient | 4.6% (3.1–6.7) | 69.5% | 25.5% | 0.4% | 0.0% | 99.6% (98.7–99.9) | 6 |
| Heuristic, ancient, transversions only | 5.1% (3.6–7.3) | 40.2% | 54.3% | 0.4% | 0.0% | 99.6% (98.7–99.9) | 5 |
| Bayesian, uniform prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, edge-length prior | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, ancient | 3.1% (2.0–4.9) | 0.0% | 96.3% | 0.6% | 0.0% | 99.4% (98.4–99.8) | – |
| Bayesian, ancient, transversions only | 4.4% (3.0–6.5) | 1.3% | 93.8% | 0.6% | 0.0% | 99.4% (98.4–99.8) | 1 |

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
| Bayesian, uniform prior | < 0.5 | 1 | 0.0% (0.0–79.3) | 0.0% (0.0–79.3) |
| Bayesian, uniform prior | 0.5–0.9 | 4 | 0.0% (0.0–49.0) | 0.0% (0.0–49.0) |
| Bayesian, uniform prior | 0.9–0.99 | 2 | 0.0% (0.0–65.8) | 0.0% (0.0–65.8) |
| Bayesian, uniform prior | 0.99–0.999 | 109 | 4.6% (2.0–10.3) | 1.8% (0.5–6.4) |
| Bayesian, uniform prior | ≥ 0.999 | 429 | 2.8% (1.6–4.8) | 0.2% (0.0–1.3) |
| Bayesian, edge-length prior | 0.5–0.9 | 7 | 0.0% (0.0–35.4) | 0.0% (0.0–35.4) |
| Bayesian, edge-length prior | 0.9–0.99 | 26 | 0.0% (0.0–12.9) | 3.8% (0.7–18.9) |
| Bayesian, edge-length prior | 0.99–0.999 | 82 | 7.3% (3.4–15.1) | 1.2% (0.2–6.6) |
| Bayesian, edge-length prior | ≥ 0.999 | 430 | 2.6% (1.4–4.5) | 0.2% (0.0–1.3) |
| Bayesian, ancient | < 0.5 | 2 | 0.0% (0.0–65.8) | 0.0% (0.0–65.8) |
| Bayesian, ancient | 0.5–0.9 | 98 | 8.2% (4.2–15.3) | 1.0% (0.2–5.6) |
| Bayesian, ancient | 0.9–0.99 | 119 | 2.5% (0.9–7.2) | 0.8% (0.1–4.6) |
| Bayesian, ancient | 0.99–0.999 | 59 | 3.4% (0.9–11.5) | 0.0% (0.0–6.1) |
| Bayesian, ancient | ≥ 0.999 | 267 | 1.5% (0.6–3.8) | 0.4% (0.1–2.1) |
| Bayesian, ancient, transversions only | < 0.5 | 2 | 50.0% (9.5–90.5) | 0.0% (0.0–65.8) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 98 | 9.2% (4.9–16.5) | 1.0% (0.2–5.6) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 146 | 6.2% (3.3–11.3) | 0.7% (0.1–3.8) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 77 | 5.2% (2.0–12.6) | 0.0% (0.0–4.8) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 222 | 0.5% (0.1–2.5) | 0.5% (0.1–2.5) |
