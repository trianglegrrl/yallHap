# Concordance: gnomAD v3.1.2 HGDP/1KG high-coverage chrY, 1000 Genomes men (labels: yhaplo 1000Y output)

- Labels: gnomad_1kg_labels.tsv: yhaplo's 1000Y calls for the men scored in results/1kg_phase3 (Poznik et al. 2016)
- Reference bundle: 2026.10 (tree sha256 `98c6d8e06425`)
- YBrowse SNP file `ybrowse_snps_grch37.csv`: sha256 `f66fad77c57795923b086a724e66674ead787302da70c48661ea4ca77ac5dd34`, download date not recorded
- YBrowse SNP file `ybrowse_snps_grch38.csv`: sha256 `38585b7d2c323cba4e1f3b7eec5e351c917c038a4f97b424e69e022f5a400df1`, download date not recorded
- YBrowse serves only its current SNP file, so these can't be fetched again; `yallhap download --bundle 2026.10` fetches whatever YBrowse serves that day
- yallHap 1.0.1, commit `c16de5cb7617`, run 2026-10-30T11:59:42+00:00 in 860 s
- Men scored: 1,199; excluded: not in vcf 2, no label 0, manual override 0, label unmapped 0
- Metric: yallhap.evaluation: tree relation of the call to the label's node. 95% Wilson intervals in brackets.

The labels come from another tool run on the same data, so these numbers measure
agreement with that tool, not accuracy against an independent truth.

## All men

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage |
|---|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.1% (9.4–13.0) | 4.8% | 84.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Heuristic, ancient | 5.1% (4.0–6.5) | 72.1% | 22.8% | 0.0% | 0.0% | 100.0% (99.7–100.0) |
| Heuristic, ancient, transversions only | 9.3% (7.7–11.0) | 53.5% | 37.3% | 0.0% | 0.0% | 100.0% (99.7–100.0) |
| Bayesian, uniform prior | 9.0% (7.5–10.8) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, edge-length prior | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) |
| Bayesian, ancient, transversions only | 11.2% (9.5–13.1) | 2.8% | 85.6% | 0.5% | 0.0% | 99.5% (98.9–99.8) |

## Exact by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 11.1% |
| Heuristic, ancient | 5.1% |
| Heuristic, ancient, transversions only | 9.3% |
| Bayesian, uniform prior | 9.0% |
| Bayesian, edge-length prior | 9.1% |
| Bayesian, ancient | 9.1% |
| Bayesian, ancient, transversions only | 11.2% |

## Other lineage by share of chrY sites called

| Configuration | 50%-100% |
|---|---:|
| *n* | 1,199 |
| Heuristic | 0.1% |
| Heuristic, ancient | 0.0% |
| Heuristic, ancient, transversions only | 0.0% |
| Bayesian, uniform prior | 0.1% |
| Bayesian, edge-length prior | 0.1% |
| Bayesian, ancient | 0.1% |
| Bayesian, ancient, transversions only | 0.5% |

## Paired comparisons

Exact McNemar tests on the same men; p-values Holm-adjusted over all rows. The
95% interval is Newcombe's (method 10) for the paired difference; a dash where the
summary predates it.

| First | Second | Measure | Only first | Only second | Difference | 95% CI | p (Holm) |
|---|---|---|---:|---:|---:|---:|---:|
| Bayesian, uniform prior | Heuristic | Exact | 31 | 56 | -2.1 pp | – | 0.097 |
| Bayesian, uniform prior | Heuristic | On lineage | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | Exact | 1 | 0 | +0.1 pp | – | 1 |
| Bayesian, edge-length prior | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | – | 1 |
| Bayesian, ancient | Heuristic, ancient | Exact | 96 | 48 | +4.0 pp | – | 0.00086 |
| Bayesian, ancient | Heuristic, ancient | On lineage | 0 | 1 | -0.1 pp | – | 1 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | Exact | 99 | 76 | +1.9 pp | – | 0.77 |
| Bayesian, ancient, transversions only | Heuristic, ancient, transversions only | On lineage | 0 | 6 | -0.5 pp | – | 0.28 |
| Heuristic, ancient | Heuristic | Exact | 37 | 109 | -6.0 pp | – | 2.4e-08 |
| Heuristic, ancient | Heuristic | On lineage | 1 | 0 | +0.1 pp | – | 1 |
| Bayesian, ancient | Bayesian, uniform prior | Exact | 1 | 0 | +0.1 pp | – | 1 |
| Bayesian, ancient | Bayesian, uniform prior | On lineage | 0 | 0 | +0.0 pp | – | 1 |

## Against the deepest node the data can show

For 0 of 1,199 men the label is deeper than
any node with a called site on its path, so no call from this data could match it.
Here each call is scored against that attainable node instead. The last column is
the median number of levels an ancestor call stops short (a dash where there are none).

| Configuration | Exact | Ancestor | Descendant | Other lineage | No call | On lineage | Short by |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heuristic | 11.1% (9.4–13.0) | 4.8% | 84.0% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Heuristic, ancient | 5.1% (4.0–6.5) | 72.1% | 22.8% | 0.0% | 0.0% | 100.0% (99.7–100.0) | 11 |
| Heuristic, ancient, transversions only | 9.3% (7.7–11.0) | 53.5% | 37.3% | 0.0% | 0.0% | 100.0% (99.7–100.0) | 9 |
| Bayesian, uniform prior | 9.0% (7.5–10.8) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, edge-length prior | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient | 9.1% (7.6–10.9) | 0.2% | 90.7% | 0.1% | 0.0% | 99.9% (99.5–100.0) | 1 |
| Bayesian, ancient, transversions only | 11.2% (9.5–13.1) | 2.8% | 85.6% | 0.5% | 0.0% | 99.5% (98.9–99.8) | 1 |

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
| Bayesian, uniform prior | 0.5–0.9 | 22 | 0.0% (0.0–14.9) | 0.0% (0.0–14.9) |
| Bayesian, uniform prior | 0.9–0.99 | 7 | 0.0% (0.0–35.4) | 0.0% (0.0–35.4) |
| Bayesian, uniform prior | 0.99–0.999 | 258 | 10.5% (7.3–14.8) | 0.0% (0.0–1.5) |
| Bayesian, uniform prior | ≥ 0.999 | 911 | 8.9% (7.2–10.9) | 0.1% (0.0–0.6) |
| Bayesian, edge-length prior | 0.5–0.9 | 22 | 4.5% (0.8–21.8) | 0.0% (0.0–14.9) |
| Bayesian, edge-length prior | 0.9–0.99 | 82 | 8.5% (4.2–16.6) | 0.0% (0.0–4.5) |
| Bayesian, edge-length prior | 0.99–0.999 | 238 | 8.4% (5.5–12.6) | 0.0% (0.0–1.6) |
| Bayesian, edge-length prior | ≥ 0.999 | 857 | 9.5% (7.7–11.6) | 0.1% (0.0–0.7) |
| Bayesian, ancient | < 0.5 | 8 | 0.0% (0.0–32.4) | 0.0% (0.0–32.4) |
| Bayesian, ancient | 0.5–0.9 | 240 | 11.2% (7.8–15.9) | 0.0% (0.0–1.6) |
| Bayesian, ancient | 0.9–0.99 | 276 | 6.2% (3.9–9.6) | 0.0% (0.0–1.4) |
| Bayesian, ancient | 0.99–0.999 | 107 | 9.3% (5.2–16.4) | 0.0% (0.0–3.5) |
| Bayesian, ancient | ≥ 0.999 | 568 | 9.7% (7.5–12.4) | 0.2% (0.0–1.0) |
| Bayesian, ancient, transversions only | < 0.5 | 22 | 9.1% (2.5–27.8) | 22.7% (10.1–43.4) |
| Bayesian, ancient, transversions only | 0.5–0.9 | 220 | 12.7% (9.0–17.8) | 0.5% (0.1–2.5) |
| Bayesian, ancient, transversions only | 0.9–0.99 | 371 | 13.5% (10.4–17.3) | 0.0% (0.0–1.0) |
| Bayesian, ancient, transversions only | 0.99–0.999 | 132 | 6.1% (3.1–11.5) | 0.0% (0.0–2.8) |
| Bayesian, ancient, transversions only | ≥ 0.999 | 454 | 10.1% (7.7–13.3) | 0.0% (0.0–0.8) |
