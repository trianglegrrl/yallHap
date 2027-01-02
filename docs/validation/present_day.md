# Present-day genomes against their labels, and the same men at two depths: 16 configurations

This page reports the preprint's comparison on present-day genomes, run again under a lock
with the released yallHap 2.3.1. Three sets of men are called by five tools' configurations
and each call is compared with the man's label. Two of the sets are the same men sequenced
twice, so each tool's call at about 4x is also compared with its own call at about 30x. The
test was planned in [METHOD_LOG.md](../../METHOD_LOG.md), entry 11, written before the
scored run.

Every count below is copied from the files `hk bench export` wrote, in
[results/present_day/modern/](../../results/present_day/modern/): `export.json`,
`accuracy.tsv`, `criteria.tsv` and `performance.tsv`. The run was made with
[harnesskit](https://github.com/trianglegrrl/harnesskit) 0.2.0 under the lock
`harness/locks/modern.json`, on 2 January 2027. It had 32 runs: each of the 16
configurations ran twice, none failed, and the two repetitions gave the same counts.

Every result here was expected. The preprint made the same comparison with yallHap 2.3.0
(its results archive is
[doi:10.5281/zenodo.25765788](https://doi.org/10.5281/zenodo.25765788)), and entry 11
records what was known before the scored run: the preprint's counts, the verdict they give
each criterion, and hand runs that gave the preprint's call for every man. The scored run
confirms those counts and discovers nothing. What it adds is the lock, two repetitions
that ran with no network, and the harness's own counts and checks.

The labels are calls that another tool, yhaplo, made. So this page measures agreement with
yhaplo and not accuracy, as [1kg_phase3.md](1kg_phase3.md),
[gnomad_v312_1kg.md](gnomad_v312_1kg.md) and [gnomad_v312_hgdp.md](gnomad_v312_hgdp.md) do
for yallHap 2.3.0 on the same men.

## What was run

- **Men.** Three sets. `phase3`: the 1000 Genomes Phase 3 chrY file as published, on
  GRCh37 at about 4x, 1,201 men with a label that could be placed. `g1kg`: 1,199 of the
  same men as gnomAD v3.1.2 genotyped them on GRCh38 from sequencing at about 30x. `hgdp`:
  543 labelled HGDP men in the same gnomAD file. Every man of a file is run, and only the
  labelled men are scored: the Phase 3 file holds 32 more men and the HGDP files 11 more,
  whose labels have no node of the scoring tree.
- **Labels.** yhaplo made all of them. For the 1000 Genomes men they are its published
  calls on the Phase 3 genotypes, so in `g1kg` the labels come from other sequencing than
  the calls. For the HGDP men they are calls this project made with yhaplo on the same
  genotypes the tools read here.
- **Tools.** yallHap 2.3.1 (the wheel from PyPI) with the heuristic engine and with the
  Bayesian engine, yhaplo 2.1.18, HaploGrouper at commit `c971dbb` and Yleaf 4.1.9, each
  at the settings [harness/bench.toml](../../harness/bench.toml) gives. On the Phase 3
  file Yleaf runs twice: at its defaults (`modern-phase3-yleaf`) and without its inference
  of reference calls (`modern-phase3-yleaf-noref`). That file holds variant sites only,
  and Yleaf's default reads a marker position absent from it as the reference allele.
  That makes 16 configurations: five on each set and Yleaf's second setting.
- **Files.** The Phase 3 file is read as published. For the two gnomAD sets each tool
  reads the file the preprint prepared for it. Entry 11 says how the files differ.
- **Tree.** Every call is compared as a node of YFull 14.06.0. yallHap calls on that
  tree. The other three tools call on their own trees, and `harness/place_calls.py` puts
  their calls on YFull's by the preprint's rules. The label's node was found by yallHap's
  own `LabelResolver` when the 2.3.0 results were made.

## Calls against the labels

For each configuration, the man's call against his label. "At label" means the call is
the labelled node, "below" that it is a descendant of it, "above" an ancestor, and "other
lineage" that the two are on different lineages. A call is "unplaceable" when the
placement can put it only at a major haplogroup. "Mean depth" is the mean depth in YFull's
tree of the calls that were placed.

| Configuration | Men | At label | Below | Above | Other lineage | No call | Unplaceable | Mean depth |
|---|---|---|---|---|---|---|---|---|
| `modern-phase3-yallhap-heuristic` | 1,201 | 167 | 953 | 80 | 1 | 0 | 0 | 30.73 |
| `modern-phase3-yallhap-bayesian` | 1,201 | 163 | 1,029 | 8 | 1 | 0 | 0 | 31.32 |
| `modern-phase3-yhaplo` | 1,201 | 1,172 | 23 | 4 | 1 | 0 | 1 | 26.72 |
| `modern-phase3-haplogrouper` | 1,201 | 375 | 806 | 16 | 4 | 0 | 0 | 30.00 |
| `modern-phase3-yleaf` | 1,201 | 163 | 408 | 587 | 30 | 13 | 0 | 24.58 |
| `modern-phase3-yleaf-noref` | 1,201 | 198 | 978 | 21 | 4 | 0 | 0 | 30.89 |
| `modern-g1kg-yallhap-heuristic` | 1,199 | 134 | 1,016 | 48 | 1 | 0 | 0 | 31.16 |
| `modern-g1kg-yallhap-bayesian` | 1,199 | 109 | 1,086 | 3 | 1 | 0 | 0 | 31.58 |
| `modern-g1kg-yhaplo` | 1,199 | 1,137 | 39 | 21 | 0 | 0 | 2 | 26.74 |
| `modern-g1kg-haplogrouper` | 1,199 | 316 | 858 | 19 | 6 | 0 | 0 | 30.17 |
| `modern-g1kg-yleaf` | 1,199 | 109 | 1,057 | 30 | 3 | 0 | 0 | 31.33 |
| `modern-hgdp-yallhap-heuristic` | 543 | 14 | 518 | 10 | 1 | 0 | 0 | 29.67 |
| `modern-hgdp-yallhap-bayesian` | 543 | 16 | 526 | 0 | 1 | 0 | 0 | 29.98 |
| `modern-hgdp-yhaplo` | 543 | 543 | 0 | 0 | 0 | 0 | 0 | 22.37 |
| `modern-hgdp-haplogrouper` | 543 | 66 | 470 | 6 | 1 | 0 | 0 | 27.37 |
| `modern-hgdp-yleaf` | 543 | 20 | 520 | 3 | 0 | 0 | 0 | 29.70 |

Each yallHap engine put one man of each set on another lineage than his label, and left no
man without a call. Entry 11 records that man's label as E-CTS1313 and his call as
E-CTS6794, two branches that YFull's tree and the labels' tree order differently. The
export holds counts and not men. The run's own call files, which are not in the
repository, give E-CTS6794 from both engines for NA19904 in both 1000 Genomes sets and for
HGDP00929 among the HGDP men.

The "at label" column is not judged. The labels are on the ISOGG tree of 2016, which has
fewer branches than YFull's, so the column measures where a tool stops. yhaplo calls on
the labels' tree and made the labels, which is why it is at the label for 543 of 543 HGDP
men.

## The same men at two depths

For each of the 1,199 men in both 1000 Genomes sets, a tool's call from the Phase 3 file
against its own call from gnomAD's genotypes. "Above" means the call at about 4x is an
ancestor of the call at about 30x, "below" a descendant, and "conflict" that the two are
on different lineages. A man has "no call" here if either of his two calls is missing.

| At about 4x | At about 30x | Men | Same | Above | Below | Conflict | No call | Unplaceable |
|---|---|---|---|---|---|---|---|---|
| `modern-phase3-yallhap-heuristic` | `modern-g1kg-yallhap-heuristic` | 1,199 | 936 | 248 | 15 | 0 | 0 | 0 |
| `modern-phase3-yallhap-bayesian` | `modern-g1kg-yallhap-bayesian` | 1,199 | 977 | 214 | 7 | 1 | 0 | 0 |
| `modern-phase3-yhaplo` | `modern-g1kg-yhaplo` | 1,199 | 1,154 | 20 | 22 | 1 | 0 | 2 |
| `modern-phase3-haplogrouper` | `modern-g1kg-haplogrouper` | 1,199 | 1,067 | 119 | 11 | 2 | 0 | 0 |
| `modern-phase3-yleaf-noref` | `modern-g1kg-yleaf` | 1,199 | 811 | 323 | 62 | 3 | 0 | 0 |
| `modern-phase3-yleaf` | `modern-g1kg-yleaf` | 1,199 | 158 | 970 | 16 | 42 | 13 | 0 |

Yleaf has two pairs. The first, without reference inference at about 4x against its
default at about 30x, is the preprint's pair and the one the criteria read. The second,
its default at both depths, is reported and not judged. yhaplo's pair is reported and not
judged.

The heuristic engine put no man on two lineages and the Bayesian engine put one. The
"same" column is not judged: it favours a tool that stops higher in the tree.

## The pass mark

Thirty-two criteria were set before the run (entry 11). All 32 were met, in both
repetitions.

### Eighteen criteria with a test

Each sets one yallHap engine against one other configuration, by an exact McNemar test at
alpha 0.05 on the men both configurations placed. Criteria 1 to 14 count men on another
lineage than the label. Criteria 15 to 18 count men whose calls at the two depths are on
two lineages, and name each pair by its configuration at about 4x. Such a criterion fails
only when yallHap is observed worse and p is below 0.05. "yallHap only" is the number of
men only yallHap's configuration counted, and "other only" the number only the other
configuration did.

| Criterion | yallHap | Other | yallHap count | Other count | yallHap only | Other only | Men compared | p |
|---|---|---|---|---|---|---|---|---|
| 1 | `modern-phase3-yallhap-heuristic` | `modern-phase3-haplogrouper` | 1 | 4 | 0 | 3 | 1,201 | 0.25 |
| 2 | `modern-phase3-yallhap-heuristic` | `modern-phase3-yleaf` | 1 | 30 | 1 | 30 | 1,188 | 2.98e-08 |
| 3 | `modern-phase3-yallhap-heuristic` | `modern-phase3-yleaf-noref` | 1 | 4 | 1 | 4 | 1,201 | 0.375 |
| 4 | `modern-phase3-yallhap-bayesian` | `modern-phase3-haplogrouper` | 1 | 4 | 0 | 3 | 1,201 | 0.25 |
| 5 | `modern-phase3-yallhap-bayesian` | `modern-phase3-yleaf` | 1 | 30 | 1 | 30 | 1,188 | 2.98e-08 |
| 6 | `modern-phase3-yallhap-bayesian` | `modern-phase3-yleaf-noref` | 1 | 4 | 1 | 4 | 1,201 | 0.375 |
| 7 | `modern-g1kg-yallhap-heuristic` | `modern-g1kg-haplogrouper` | 1 | 6 | 0 | 5 | 1,199 | 0.0625 |
| 8 | `modern-g1kg-yallhap-heuristic` | `modern-g1kg-yleaf` | 1 | 3 | 1 | 3 | 1,199 | 0.625 |
| 9 | `modern-g1kg-yallhap-bayesian` | `modern-g1kg-haplogrouper` | 1 | 6 | 0 | 5 | 1,199 | 0.0625 |
| 10 | `modern-g1kg-yallhap-bayesian` | `modern-g1kg-yleaf` | 1 | 3 | 1 | 3 | 1,199 | 0.625 |
| 11 | `modern-hgdp-yallhap-heuristic` | `modern-hgdp-haplogrouper` | 1 | 1 | 0 | 0 | 543 | 1 |
| 12 | `modern-hgdp-yallhap-heuristic` | `modern-hgdp-yleaf` | 1 | 0 | 1 | 0 | 543 | 1 |
| 13 | `modern-hgdp-yallhap-bayesian` | `modern-hgdp-haplogrouper` | 1 | 1 | 0 | 0 | 543 | 1 |
| 14 | `modern-hgdp-yallhap-bayesian` | `modern-hgdp-yleaf` | 1 | 0 | 1 | 0 | 543 | 1 |
| 15 | `modern-phase3-yallhap-heuristic` | `modern-phase3-haplogrouper` | 0 | 2 | 0 | 2 | 1,199 | 0.5 |
| 16 | `modern-phase3-yallhap-heuristic` | `modern-phase3-yleaf-noref` | 0 | 3 | 0 | 3 | 1,199 | 0.25 |
| 17 | `modern-phase3-yallhap-bayesian` | `modern-phase3-haplogrouper` | 1 | 2 | 1 | 2 | 1,199 | 1 |
| 18 | `modern-phase3-yallhap-bayesian` | `modern-phase3-yleaf-noref` | 1 | 3 | 1 | 3 | 1,199 | 0.625 |

The harness's verdict for each of the 18 is "not shown worse". That is not "shown equal",
and it is not "shown better".

In criteria 12 and 14 yallHap was observed worse, by one man: each engine put one HGDP man
on another lineage than his label and Yleaf put none (p = 1). The export marks both as
observed worse. They are met because one man is far from significant.

In criteria 2 and 5 the other configuration is Yleaf at its defaults on the Phase 3 file,
with 30 men on another lineage against yallHap's 1. These are the only two tests with p
below 0.05. They are made on 1,188 men, because Yleaf left 13 of the 1,201 without a call.
Without reference inference Yleaf has 4 such men (criteria 3 and 6, p = 0.375).

In criteria 11 and 13 the counts are 1 against 1 and no man is counted by one
configuration alone, so yallHap's man and HaploGrouper's are the same man. In criteria 1,
4, 7 and 9 no man is counted by yallHap alone, so HaploGrouper also put yallHap's man on
another lineage.

### Fourteen criteria on men without a call

For each of the 14 pairs of configurations in criteria 1 to 14, the yallHap engine may
leave no more men without a call than the other configuration. These are judged by the
counts, with no test. On the Phase 3 file each is judged twice, on the labels and on the
two depths.

| Criteria | yallHap | Other | yallHap count | Other count |
|---|---|---|---|---|
| 19, 22 | each engine on `phase3` | `modern-phase3-haplogrouper` | 0 | 0 |
| 20, 23 | each engine on `phase3` | `modern-phase3-yleaf` | 0 | 13 |
| 21, 24 | each engine on `phase3` | `modern-phase3-yleaf-noref` | 0 | 0 |
| 25, 27 | each engine on `g1kg` | `modern-g1kg-haplogrouper` | 0 | 0 |
| 26, 28 | each engine on `g1kg` | `modern-g1kg-yleaf` | 0 | 0 |
| 29, 31 | each engine on `hgdp` | `modern-hgdp-haplogrouper` | 0 | 0 |
| 30, 32 | each engine on `hgdp` | `modern-hgdp-yleaf` | 0 | 0 |

yallHap left no man without a call in any set, so all 14 were met with 0 on its side. The
counts on the two depths equal those on the labels.

## Where another tool did as well or better

- On the HGDP men Yleaf put no man on another lineage than his label. Each yallHap engine
  put one, and so did HaploGrouper.
- yhaplo put no man on another lineage than his label in `g1kg` or in `hgdp`, against one
  for each yallHap engine. The labels are yhaplo's own calls, so this is yhaplo agreeing
  with yhaplo, and no criterion judges it.
- The heuristic engine stopped above the label more often than HaploGrouper did, and
  more often than Yleaf did except at Yleaf's defaults on `phase3`: 80 men on `phase3`
  against 16 for HaploGrouper and 21 for Yleaf without reference inference (587 at its
  defaults), 48 on `g1kg` against 19 and 30, and 10 on `hgdp` against 6 and 3. The
  Bayesian engine had 8, 3 and 0. No criterion judges these counts.
- At two depths the Bayesian engine put one man on two lineages, as yhaplo did. Only the
  heuristic engine put none.
- yhaplo and HaploGrouper gave a man the same node at both depths more often than either
  yallHap engine: 1,154 and 1,067 men against 936 and 977. The count is not judged,
  because it favours a tool that stops higher in the tree.
- yhaplo and HaploGrouper used far less memory, 518 to 771 MiB at peak against 3,080 to
  5,679 MiB for yallHap. On `g1kg` yhaplo, on one thread, took 24.1 s against 28.2 s and
  30.0 s for yallHap's engines with 22 workers. The section on time says why these are
  not a comparison of speed.

## The harness's check

Before scoring, `hk` gives each man another man's label and counts again. If the test can
see a wrong call, most of those calls must be on another lineage than the shuffled label.
Pooled over each set's configurations, 7,147 of 7,192 comparable calls were for `phase3`
(0.994), 5,987 of 5,993 for `g1kg` (0.999) and 2,606 of 2,715 for `hgdp` (0.960). For the
two depths `hk` gives each man another man's call at about 30x: 7,137 of 7,178 comparable
pairs were on two lineages (0.994). The floor is 0.5 for each.

## Time and memory

`performance.tsv` has each configuration's run: wall time as the median of its two
repetitions, and peak memory. No criterion judges these, and they are not a comparison of
speed. The thread counts differ: 22 is the number of workers given to yallHap, 20 and 40
are the `-t` of the preprint's Yleaf runs, and yhaplo and HaploGrouper take no such
option. The tools do not read the same file of a set: on the two gnomAD sets yhaplo reads
the genotypes cut to the Phase 3 sites, and Yleaf reads them cut to its own positions. The
times of yhaplo, HaploGrouper and Yleaf include the placement of their calls.

| Configuration | Threads | Wall time (s) | Peak memory (MiB) |
|---|---|---|---|
| `modern-phase3-yallhap-heuristic` | 22 | 3.6 | 3,224 |
| `modern-phase3-yallhap-bayesian` | 22 | 4.0 | 3,270 |
| `modern-phase3-yhaplo` | 1 | 24.8 | 736 |
| `modern-phase3-haplogrouper` | 1 | 33.0 | 734 |
| `modern-phase3-yleaf` | 20 | 346.7 | 17,919 |
| `modern-phase3-yleaf-noref` | 20 | 146.0 | 4,226 |
| `modern-g1kg-yallhap-heuristic` | 22 | 28.2 | 5,679 |
| `modern-g1kg-yallhap-bayesian` | 22 | 30.0 | 5,675 |
| `modern-g1kg-yhaplo` | 1 | 24.1 | 720 |
| `modern-g1kg-haplogrouper` | 1 | 60.5 | 771 |
| `modern-g1kg-yleaf` | 20 | 546.0 | 18,805 |
| `modern-hgdp-yallhap-heuristic` | 22 | 13.1 | 3,080 |
| `modern-hgdp-yallhap-bayesian` | 22 | 14.0 | 3,095 |
| `modern-hgdp-yhaplo` | 1 | 18.9 | 519 |
| `modern-hgdp-haplogrouper` | 1 | 39.0 | 518 |
| `modern-hgdp-yleaf` | 40 | 237.5 | 15,453 |

## What this does not show

- That any call is right. The labels are yhaplo's calls, so every count against a label
  is agreement with yhaplo. An error yhaplo shares with another tool counts as agreement.
- That a call below the label is correct. The labels' tree has fewer branches than
  YFull's, so a deeper call is deeper and no more than that.
- That a call on another lineage is the tool's error. It can come from a difference
  between the labels' tree and YFull's, as entry 11 records for yallHap's one man, or from
  the placement of a tool's call on YFull's tree.
- Anything about yhaplo as a caller. It is compared with its own calls, which favours it.
  It is reported and no criterion judges it.
- That yallHap equals or beats any tool. A verdict of "not shown worse" says only that no
  test found yallHap worse at 0.05. The tests have little power. An exact McNemar test
  cannot give p below 0.05 when the two configurations disagree about fewer than six men,
  and 16 of the 18 tests had five or fewer such men. With so few, no split of
  those men could have given p below 0.05. A yallHap that put more men on another lineage
  could still have failed: 5 more in criteria 12 and 14, up to 15 more in criteria 7
  and 9. Only criteria 2 and 5 had more, with 31.
- A corrected set of tests. Each is judged alone at 0.05, with no correction for there
  being 18. The tests are not independent either: `phase3` and `g1kg` hold the same men
  with the same labels. A criterion fails only on a small p, so a correction could only
  have made a failure rarer.
- An independent test of yallHap 2.3's settings. Its depth and quality filter was chosen
  on 922 of the 1000 Genomes men at about 30x and checked on the HGDP men, and the
  heuristic's walk down the tree was developed on runs of gnomAD men that include all of
  `g1kg` and `hgdp`. The label's node was found by yallHap's own code.
- That the HGDP labels were fixed before any scoring. This project made them twice. The
  first set came from gnomAD's split records, of which yhaplo keeps a position's last, and
  was replaced after a first scoring had been seen: 6 of 545 labels differed, and 2 of
  the 3 men yallHap then had on another lineage had a wrong label (`CHANGELOG.md`, 2.3.0).
- A discovery. Entry 11 gives the counts behind every criterion as known before the
  scored run, and the test between tools at two depths was chosen after the preprint's
  counts at two depths had been seen.
- That two depths differ only in depth. The two sides differ in the build, the variant
  caller and the sites the file holds, and for yhaplo, HaploGrouper and Yleaf in how the
  file at about 30x was prepared. A tool that gives a man the same wrong call at both
  depths is consistent, and so is a tool that stops high in the tree.
- The same counts as the preprint's tables in every cell. A call the placement can put
  only at a major haplogroup is unplaceable here and was a call there: one man for yhaplo
  on `phase3` and two on `g1kg`.
- A run with nothing unhashed beside it. The export records two files next to the hashed
  YBrowse tables when the run began and in no hash: the cut-down copies of those tables
  that yallHap caches beside them for this tree.
- A reader can check this run but cannot rerun it exactly: the YBrowse tables are the
  project's private copies, and the prepared files are in the project's private storage
  (entry 11). The Phase 3 file and gnomAD's chrY file, from which they derive, are public.
