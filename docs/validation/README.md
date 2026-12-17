# Validation

## Concordance

yallHap's calls were compared with haplogroup labels for three datasets. The
labels come from other tools run on the same data, so these numbers measure agreement
with those tools, not accuracy against an independent truth. Each call is scored by
where it sits in the tree relative to the label: the same node (exact), above it on the
same lineage (ancestor), below it (descendant), or on another lineage.

| Dataset | Men | Configuration | Exact | Exact, attainable node | On the label's lineage | Other lineage |
|---|---:|---|---:|---:|---:|---:|
| 1000 Genomes Phase 3 (labels: yhaplo) | 1,201 | Heuristic | 13.9% | 13.9% | 99.9% | 0.1% |
| | | Bayesian | 13.3% | 13.3% | 99.9% | 0.1% |
| AADR v66.p1 1240K (labels: AADR) | 10,993 | Heuristic | 28.5% | 44.7% | 98.1% | 1.3% |
| | | Bayesian | 36.5% | 69.7% | 97.2% | 2.6% |
| | | Heuristic, ancient | 26.9% | 44.3% | 97.2% | 1.1% |
| | | Bayesian, ancient | 34.1% | 65.5% | 97.0% | 2.7% |
| gnomAD v3.1.2 ~30x, 1000 Genomes men (labels: yhaplo) | 1,199 | Heuristic | 11.8% | 12.3% | 99.9% | 0.1% |
| | | Bayesian | 8.8% | 9.3% | 99.9% | 0.1% |
| gnomAD v3.1.2 ~30x, HGDP men (labels: yhaplo, same genotypes) | 545 | Heuristic | 2.9% | 2.9% | 99.4% | 0.6% |
| | | Bayesian | 2.9% | 3.1% | 99.4% | 0.6% |

- **1000 Genomes.** Both engines stay on yhaplo's lineage for almost every man, and
  usually call deeper than yhaplo does (79% heuristic, 86% Bayesian), so exact matches
  are rare. The two engines don't differ significantly.
- **AADR.** AADR's labels were called from whole BAMs; the 1240K VCF has only its chrY
  capture sites, so for 4,219 of the 10,993 men no call from this data can reach the
  label. Scored instead against the deepest node on the label's path that each man has a
  called site at (the attainable node), the Bayesian engine reaches it for 69.7% of men
  and the heuristic for 44.7%. The Bayesian engine's deeper calls leave the label's
  lineage more often (2.6% of men against 1.3%, scored against the label). `--ancient`
  lowers how often both reach it, to 65.5% and 44.3%, but that node can depend on sites
  `--ancient` sets aside on purpose, so this doesn't show whether `--ancient` helps.
  [simulation.md](simulation.md) tests that on simulated damage. Compared with 2.0.0, the
  heuristic's exact matches rose (22.3% to 28.5%) but it leaves the label's lineage more
  often (0.8% to 1.3%) and gives no call more often (0.2% to 0.7%); heuristic `--ancient`
  went from 0.6% to 1.1% and 0.4% to 1.7%. G11's walk down the tree causes most of the new
  wrong-lineage calls and the evidence floor (G2) the new no-calls; the CHANGELOG has the
  figures.
- **gnomAD, ~30x.** On high-coverage genomes of the same 1000 Genomes men, both engines
  stay on yhaplo's lineage for all but one man and call deeper than yhaplo more often
  than at ~4x (84% heuristic, 90% Bayesian). The HGDP men were labelled with yhaplo from
  the same genotypes (REFERENCE_DATA.md has how);
  every configuration stays on those labels' lineage for 99.4% to 99.6% of them. On the
  HGDP men the engines don't differ significantly; on the 1000 Genomes men the heuristic
  matches the label exactly more often (60 men only the heuristic, 25 only the Bayesian
  engine; Holm p = 0.002).
- **Priors.** On AADR the edge-length and uniform priors matched the labels equally
  often: 46 men matched exactly under the edge-length prior only and 46 under the uniform
  prior only (McNemar p = 1).

The full tables, with 95% intervals, results by call density and paired McNemar tests
with Holm adjustment, are in this directory. They are rendered from
the JSON in [results/](../../results/); VALIDATION_TESTING.md has the commands that produce it.

| Dataset | Tables |
|---|---|
| 1000 Genomes Phase 3 | [1kg_phase3.md](1kg_phase3.md) |
| AADR v66.p1 1240K | [aadr_v66p1.md](aadr_v66p1.md) |
| Simulated ancient samples | [simulation.md](simulation.md) |
| gnomAD v3.1.2, 1000 Genomes men | [gnomad_v312_1kg.md](gnomad_v312_1kg.md) |
| gnomAD v3.1.2, HGDP men | [gnomad_v312_hgdp.md](gnomad_v312_hgdp.md) |
| gnomAD v3.1.2 men, down-sampled | [downsample_agreement.md](downsample_agreement.md) |

## Agreement with the full-coverage call

[downsample_agreement.md](downsample_agreement.md) down-samples the gnomAD men's ~30x
genomes to a few sites, or to the 1240K sites, and scores each call against the same
man's own full-coverage call. It shows how far a call holds up as sites are lost. Like
the tables above, it measures agreement, not accuracy against an independent truth: a
call that is wrong at full coverage is the truth there.
