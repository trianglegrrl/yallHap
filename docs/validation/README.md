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
| | | Bayesian | 13.6% | 13.6% | 99.9% | 0.1% |
| AADR v66.p1 1240K (labels: AADR) | 10,993 | Heuristic | 28.5% | 44.7% | 98.1% | 1.3% |
| | | Bayesian | 36.5% | 69.7% | 97.4% | 2.3% |
| | | Heuristic, ancient | 26.9% | 44.3% | 97.2% | 1.1% |
| | | Bayesian, ancient | 33.1% | 63.8% | 98.0% | 1.7% |
| gnomAD v3.1.2 ~30x, 1000 Genomes men (labels: yhaplo) | 1,199 | Heuristic | 11.2% | 11.3% | 99.9% | 0.1% |
| | | Bayesian | 9.1% | 9.2% | 99.9% | 0.1% |
| gnomAD v3.1.2 ~30x, HGDP men (labels: yhaplo, same genotypes) | 543 | Heuristic | 2.6% | 2.6% | 99.8% | 0.2% |
| | | Bayesian | 2.9% | 2.9% | 99.8% | 0.2% |

- **1000 Genomes.** Both engines stay on yhaplo's lineage for almost every man, and
  usually call deeper than yhaplo does (79% heuristic, 86% Bayesian), so exact matches
  are rare. The two engines don't differ significantly.
- **AADR.** The method AADR's annotation cites for its labels (Lazaridis et al. 2022,
  Supplementary Text S5) reads off-target as well as capture sites from the aligned
  reads; the 1240K VCF has only its chrY capture sites, so for 4,219 of the 10,993 men no call from this data can reach the
  label. Scored instead against the deepest node on the label's path that each man has a
  called site at (the attainable node), the Bayesian engine reaches it for 69.7% of men
  and the heuristic for 44.7%. The Bayesian engine's deeper calls leave the label's
  lineage more often (2.3% of men against 1.3%, scored against the label). `--ancient`
  lowers how often both reach it, to 63.8% and 44.3%, but that node can depend on sites
  `--ancient` sets aside on purpose, so this doesn't show whether `--ancient` helps.
  With the Bayesian engine it also leaves the label's lineage less often (1.7% against 2.3%).
  [simulation.md](simulation.md) tests that on simulated damage. Compared with 2.0.0, the
  heuristic's exact matches rose (22.3% to 28.5%) but it leaves the label's lineage more
  often (0.8% to 1.3%) and gives no call more often (0.2% to 0.7%); heuristic `--ancient`
  went from 0.6% to 1.1% and 0.4% to 1.7%. The walk down the tree causes most of the new
  wrong-lineage calls and the evidence floor the new no-calls; the CHANGELOG has the
  figures.
- **gnomAD, ~30x.** On high-coverage genomes of the same 1000 Genomes men, both engines
  stay on yhaplo's lineage for all but one man and call deeper than yhaplo more often
  than at ~4x (85% heuristic, 91% Bayesian). The HGDP men were labelled with yhaplo from
  the same genotypes (REFERENCE_DATA.md has how);
  every configuration stays on those labels' lineage for 99.8% of them, all but one. The
  engines don't differ significantly on either set; on the 1000 Genomes men 56 match the
  label exactly only with the heuristic and 31 only with the Bayesian engine (Holm p =
  0.12).
- **Priors.** On AADR the edge-length and uniform priors matched the labels about
  equally often: 49 men matched exactly under the edge-length prior only and 72 under the
  uniform prior only (Holm p = 0.09).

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

## Harness pilot

[harness_pilot.md](harness_pilot.md) reports a trial of the verification harness on 100
men of 1000 Genomes Phase 3 with three tools. It tests the harness and is not a claim
about any tool.

## The read minimum for BAM input

[bam_depth.md](bam_depth.md) reports the test behind the rule that a BAM site needs 3 reads
in a well-covered file: two sets of 100 men with public 30x genomes, each file thinned to
nine shares of its reads.

## Father and son at full coverage

[father_son.md](father_son.md) reports the preprint's father-son test run again under a
lock: 309 father-son pairs of 1000 Genomes men at ~30x, called by yallHap 2.3.1's two
engines, yhaplo, HaploGrouper and Yleaf. No configuration put a pair on two lineages.

## Present-day genomes against their labels

[present_day.md](present_day.md) reports the preprint's comparison on present-day genomes
run again under a lock: 1,201 men of 1000 Genomes Phase 3 at ~4x, 1,199 of the same men at
~30x and 543 HGDP men, called by yallHap 2.3.1's two engines, yhaplo, HaploGrouper and
Yleaf. The labels are yhaplo's calls, so it measures agreement. No test showed yallHap on
another lineage than the label more often than HaploGrouper or Yleaf; on the HGDP men
Yleaf had no such man and yallHap had one.
