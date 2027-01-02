# Father and son at full coverage: 309 pairs, five configurations

A father and his son carry the same Y chromosome apart from new mutations, so a pair
called on two lineages means at least one call is wrong. This page reports the preprint's
father-son test at full coverage, run again under a lock with the released yallHap 2.3.1.
The test was planned in [METHOD_LOG.md](../../METHOD_LOG.md), entries 9 and 10, each
written before the scored run.

Every count below is copied from the files `hk bench export` wrote, in
[results/father_son/pairs/](../../results/father_son/pairs/): `export.json`,
`accuracy.tsv`, `criteria.tsv` and `performance.tsv`. The run was made with
[harnesskit](https://github.com/trianglegrrl/harnesskit) 0.2.0 under the lock
`harness/locks/pairs.json`, on 1 January 2027. Each configuration ran twice, and the two
repetitions gave the same counts.

Every result here was expected. The preprint made the same test with yallHap 2.3.0 (its
results archive is [doi:10.5281/zenodo.25765788](https://doi.org/10.5281/zenodo.25765788)),
and hand runs before the lock gave the preprint's call for every man (entry 10). What the
scored run adds is the lock, two repetitions that ran with no network, and the harness's
own counts and checks.

## What was run

- **Men.** 309 father-son pairs of 617 men of the 1000 Genomes high-coverage set, as
  gnomAD v3.1.2 genotyped them on GRCh38. The pairs come from the published pedigree;
  `scripts/make_pairs.py` lists them. One father has two sons, so he is in two pairs.
- **Tools.** yallHap 2.3.1 (the wheel from PyPI) with the heuristic engine and with the
  Bayesian engine, yhaplo 2.1.18, HaploGrouper at commit `c971dbb` and Yleaf 4.1.9, each
  at the settings [harness/bench.toml](../../harness/bench.toml) gives.
- **Files.** Each tool reads the file the preprint prepared for it from gnomAD's chrY
  file. Entry 9 says how the four files differ.
- **Tree.** Every call is compared as a node of YFull 14.06.0. yallHap calls on that
  tree. The other three tools call on their own trees, and `harness/place_calls.py` puts
  their calls on YFull's by the preprint's rules.

## Result

For each pair, the father's call against his son's. "Above" means the father's call is an
ancestor of his son's, "below" a descendant, and "conflict" that the two are on different
lineages. A pair is "unplaceable" when the placement can put one of its calls only at a
major haplogroup. "Mean depth" is the mean depth in YFull's tree of the calls that were
placed.

| Configuration | Pairs | Same | Above | Below | Conflict | No call | Unplaceable | Mean depth |
|---|---|---|---|---|---|---|---|---|
| `pairs-yallhap-heuristic` | 309 | 300 | 2 | 7 | 0 | 0 | 0 | 30.32 |
| `pairs-yallhap-bayesian` | 309 | 305 | 2 | 2 | 0 | 0 | 0 | 30.85 |
| `pairs-yhaplo` | 309 | 303 | 1 | 0 | 0 | 0 | 5 | 26.43 |
| `pairs-haplogrouper` | 309 | 307 | 2 | 0 | 0 | 0 | 0 | 29.44 |
| `pairs-yleaf` | 309 | 285 | 12 | 12 | 0 | 0 | 0 | 30.59 |

No configuration put a pair on two lineages, and none left a man without a call. These
are the preprint's counts.

## The pass mark

Six criteria were set before the run (entry 9). Each sets one yallHap engine against one
other tool: the engine may have no more pairs on two lineages, and no more pairs without
a call. All six were met, with 0 against 0 in every comparison of both repetitions. Both
configurations placed 304 pairs in each comparison with yhaplo and 309 in the others.

Met means only that yallHap was not seen to split more father-son pairs than the tool it
is set against. Counts of pairs at the same node are not judged, because they favour a
tool that stops higher in the tree.

## The harness's check

Before scoring, `hk` gives each son another father and counts again. If the test can see
a wrong call, most of those pairs must be on two lineages. All 1,535 pairs that could be
compared were, over the first repetition of the five configurations, against a floor of
0.5. Of the 1,545 shuffled pairs, 10 of yhaplo's could not be placed.

## Time and memory

`performance.tsv` has each configuration's run, as the median of its two repetitions. No
criterion judges these, and they are not a comparison of speed. The thread counts differ:
22 and 40 are the numbers of workers the preprint's runs gave yallHap and Yleaf, and
yhaplo and HaploGrouper take no such option. The times of yhaplo, HaploGrouper and Yleaf
include the placement of their calls.

| Configuration | Threads | Wall time (s) | Peak memory (MiB) |
|---|---|---|---|
| `pairs-yallhap-heuristic` | 22 | 15.3 | 3,455 |
| `pairs-yallhap-bayesian` | 22 | 16.5 | 3,445 |
| `pairs-yhaplo` | 1 | 19.6 | 519 |
| `pairs-haplogrouper` | 1 | 39.6 | 518 |
| `pairs-yleaf` | 40 | 257.8 | 16,229 |

## What this does not show

- That any call is right. A tool that gives a father and his son the same wrong call is
  consistent, and so is a tool that stops high in the tree.
- An independent test of yallHap 2.3's settings. These pairs prompted its tie rule and
  its depth and quality filter, and all 617 men are among the men yallHap's walk down the
  tree was developed on.
- Anything about a fault the father and son share. Both are called from one joint call
  set.
- 309 independent observations: one father is in two pairs.
- That the zeros hold under other choices. Entry 9 records that under the two other
  placements the preprint tried, HaploGrouper has one pair on two lineages, and that with
  reference inference off, Yleaf has one. The preprint's rule for placing yhaplo's
  markers by position was added after its first father-son scores had been seen. For
  yhaplo and HaploGrouper the placement reads marker positions from the project's GRCh37
  copy of YBrowse's table; yallHap's calls here use its GRCh38 copy.
- A conflict, had there been one, could have come from the placement on YFull's tree and
  not from the tool's call. The five pairs yhaplo's calls could not be placed for are in
  no count of conflicts.
- A reader can check this run but cannot rerun it exactly: the YBrowse tables and the
  four prepared files are named by checksum and are not published (entry 9).
