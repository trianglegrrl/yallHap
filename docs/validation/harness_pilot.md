# Harness pilot: three tools on 100 men of 1000 Genomes Phase 3

This page reports a trial of the verification harness, [harnesskit](https://github.com/trianglegrrl/harnesskit)
(`hk`), on this project. It is a test of the harness: of its declarations, locks, scored
runs, scoring and export. It is not a benchmark and supports no claim about yallHap or any
other tool. Every result on the full file had been seen before the pilot was planned
([METHOD_LOG.md](../../METHOD_LOG.md), entry 1), so the full-file results are not new. The
calls on the thinned file had not been seen before the first scored run (entries 1 and
2); they have no pass mark.

The result tables and counts below, except the `hk calls diff` check, are copied from the
files `hk bench export` wrote, which are in
[results/harness_pilot/](../../results/harness_pilot/): `pilot-full/` and `pilot/`, each with
`export.json` and the tables `accuracy.tsv`, `criteria.tsv`, `performance.tsv`, `trees.tsv`,
`excluded.tsv` and `cannot-read.tsv`. Each table names its file. The tables
`secondary-accuracy.tsv` and `secondary-performance.tsv` are empty: every configuration is
a primary one since METHOD_LOG.md entries 4 and 5. Settings, tool versions and input
checksums are from `harness/bench.toml`; what was known before the run, and the htslib
version, are from METHOD_LOG.md.

The runs were made and exported with harnesskit 0.2.0 (`harnesskit` and `exported_by` in
`export.json`) on 31 December 2026. They are the second scored runs of the pilot. The
first were made on 30 December with harnesskit 0.1, under the first locks, and this page as
it stood at commit `c8be96b` reports them. Entries 4 and 5 say what changed in between:
both of yallHap's engines are now primary configurations and variants of the subject, and
the locks leave out code that is no part of the subject. No call of any configuration
differs between the two sets of runs (the section on the calls, below).

## What was run

- **Tools.** yallHap 2.3.1 (the wheel from PyPI) with the heuristic engine and with the
  Bayesian engine, yhaplo 2.1.18 and HaploGrouper at commit `c971dbb`, each at the settings
  [harness/bench.toml](../../harness/bench.toml) gives, twice.
- **Men.** 100 of the 1,201 men scored in `results/1kg_phase3/calls.tsv`, drawn by
  `harness/draw.py` with seed 20261230.
- **Files.** The full file is those men's columns of the published Phase 3 chrY VCF
  (GRCh37). The thinned file is the same men at 1,000 of its records, one draw.
- **Truths.** `poznik-labels`: yhaplo's published calls for these men, reported by `hk` as
  concordance. `poznik-labels-thin`: the same labels against calls on the thinned file.
  `thin-vs-full`: each tool's thinned call against its own call on the full file, reported
  as consistency with its own call. None is independent of the tools; `truths` in
  `export.json` carries what each one cannot show.
- **Tree.** Calls and labels are placed on YFull 14.06.0 by `harness/mapping.py`, by node
  name and then by the SNP in the name. What cannot be placed is counted as unplaceable.
  yhaplo and HaploGrouper call on trees of their own, the ISOGG trees of 2016 and 2019
  (`trees.tsv`). Neither was made from YFull's, and no node-by-node comparison of either
  with YFull 14.06.0 has been made. Whether a YFull node with the same name is the same
  clade has not been checked.
- **Two analyses.** `pilot-full` is the full file alone, with the one pass mark:
  8 runs. `pilot` is both files, with no pass mark: 16 runs, of which 8
  repeat the full file. METHOD_LOG.md, entries 2 and 3, says why they are apart.
  The run counts include the Bayesian engine, which entries 4 and 5 made primary.
- **Run.** Both scored runs were made at commit `0c7928634013`, under the locks added in
  commit `532faaf3f63c`, on Linux 7.0.0-1021-gcp (x86_64). `pilot-full` started
  2026-12-31T09:33:46 UTC and `pilot` 2026-12-31T09:35:47 UTC. Network, as `export.json` records it:
  "isolated; prepare of haplogrouper, prepare of yallhap, prepare of yhaplo had the network".
- **Locks.** Each `export.json` names its lock and the commit that added it: `lock`
  `pilot-full.2` and `pilot.2`, `lock_commit` `532faaf3f63c7b092de77c62c581cee380fea1a9`. Those are
  `harness/locks/pilot-full.2.json` and `harness/locks/pilot.2.json`, the second lock of
  each analysis. The first locks, `pilot-full.json` and `pilot.json`, are those of the runs
  of 30 December and stay in the repository.
- **Code outside the subject.** The subject is the released yallHap wheel. Both locks leave
  the tracked code under `tests`, `src`, `scripts` and `evals` out of the subject hash
  (`not_subject_code` in `export.json`), so a change to a test, such as the one that checks
  this page, does not change it. `changed_since_lock` is empty in both exports: the runs,
  the scoring and the export were made from one checkout, at the commit that merged the
  locks.
- **Hashes.** `pilot-full`: protocol `db33a9c279598ed357b34046d9cd79f97604b7654d85dc5a1873db2270f4fe34`.
  `pilot`: protocol `efd17063ba3b66ef739e85bd7d9482de6248001b6d213b8cbac3291d4553002e`.
  Subject, both: `0097a569207b3d61e821cddd0f06d0d4ca2d2e2e8ff4cdd68f7b128759263726`.

No run failed, none was flagged, no tool was excluded or could not read its input, and
no configuration's calls differed between its two repetitions (`flagged`, `excluded`,
`cannot_read` and `disagreement` in both `export.json` files). The counts below are
therefore given once for both repetitions.

## The full file

From `pilot-full/accuracy.tsv`. One man's label
cannot be placed on the tree (`truth_unplaceable`), which leaves 99. "Deeper" and
"shallower" are on the label's lineage, below and above it.

| Configuration | Men | Exact | Deeper | Shallower | Conflict | No call | Unplaceable | Failed | Mean depth of placed calls |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 99 | 8 | 87 | 4 | 0 | 0 | 0 | 0 | 30.46 |
| `yallhap-bayesian` | 99 | 9 | 90 | 0 | 0 | 0 | 0 | 0 | 30.89 |
| `yhaplo` | 99 | 98 | 1 | 0 | 0 | 0 | 0 | 0 | 26.01 |
| `haplogrouper` | 99 | 0 | 0 | 0 | 0 | 0 | 99 | 0 | none placed |

`pilot` scored the same four configurations on the full file again, and its
`accuracy.tsv` holds the same counts.

**Known in advance, and observed.** METHOD_LOG.md entry 1 placed the archived calls of
yallHap 2.3.0, yhaplo and HaploGrouper for these men before any run and gave: heuristic
8 exact, 87 deeper, 4 shallower; Bayesian 9 exact, 90 deeper; yhaplo 98 exact, 1 deeper;
HaploGrouper 99 unplaceable; no conflict for any tool. The table above, from yallHap
2.3.1, has the same counts in every cell, as it had after the runs of 30 December.

What the table shows and does not show:

- The labels are yhaplo's own calls, so yhaplo's 98 exact matches compare it with itself.
- yallHap's heuristic engine is at the label for 8 of 99 men and above it for 4; its
  Bayesian engine is at the label for 9 and above it for none.
- Most of yallHap's calls are below the label: 87 of 99 with the heuristic engine and 90
  with the Bayesian engine. yhaplo has 1. The labels are yhaplo's calls on the same
  genotypes, so they cannot show whether the deeper calls are right.
- None of HaploGrouper's 99 calls can be placed on the YFull tree by name, so the pilot
  says nothing about HaploGrouper's calls.

## The pass mark

One criterion, in `pilot-full`: each of yallHap's engines has no more conflicts with the
labels than each other tool's primary configuration (exact McNemar test, alpha 0.05), and
no more no-calls. The two engines are declared as variants of the subject, and `hk` judges
the criterion for each. From `pilot-full/criteria.tsv`:

| Engine | Measure | yallHap's configuration | Compared with | Repetition | yallHap | Other | Only yallHap | Only the other | Placed, yallHap | Placed, other | Placed by both | p | n | Met | Reason |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| heuristic | conflicts | `yallhap-heuristic` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| heuristic | conflicts | `yallhap-heuristic` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| heuristic | no-call | `yallhap-heuristic` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| heuristic | no-call | `yallhap-heuristic` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| bayesian | conflicts | `yallhap-bayesian` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| bayesian | conflicts | `yallhap-bayesian` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| bayesian | no-call | `yallhap-bayesian` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| bayesian | no-call | `yallhap-bayesian` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes |  |
| heuristic | conflicts | `yallhap-heuristic` | `haplogrouper` | 1 |  |  |  |  | 99 | 0 | 0 |  | 99 |  | no unit was placed by both |
| heuristic | conflicts | `yallhap-heuristic` | `haplogrouper` | 2 |  |  |  |  | 99 | 0 | 0 |  | 99 |  | no unit was placed by both |
| heuristic | no-call | `yallhap-heuristic` | `haplogrouper` | 1 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes |  |
| heuristic | no-call | `yallhap-heuristic` | `haplogrouper` | 2 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes |  |
| bayesian | conflicts | `yallhap-bayesian` | `haplogrouper` | 1 |  |  |  |  | 99 | 0 | 0 |  | 99 |  | no unit was placed by both |
| bayesian | conflicts | `yallhap-bayesian` | `haplogrouper` | 2 |  |  |  |  | 99 | 0 | 0 |  | 99 |  | no unit was placed by both |
| bayesian | no-call | `yallhap-bayesian` | `haplogrouper` | 1 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes |  |
| bayesian | no-call | `yallhap-bayesian` | `haplogrouper` | 2 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes |  |

Verdict, as `hk` wrote it: **cannot be evaluated**. For each engine, against each other tool
(`by_variant` in `export.json`):

- heuristic: **cannot be evaluated**. `yhaplo`, not shown worse (p = 1, n = 99); `haplogrouper`, cannot be evaluated.
- bayesian: **cannot be evaluated**. `yhaplo`, not shown worse (p = 1, n = 99); `haplogrouper`, cannot be evaluated.

The comparison with HaploGrouper cannot be made for either engine. harnesskit 0.2.0 does not compare
conflicts when no man was placed by both tools, and none of HaploGrouper's 99 calls is placed.
Where one rival can be compared and another cannot, `hk` gives the whole criterion as
"cannot be evaluated" (or "not met" if a comparison that can be made fails) and keeps each
rival's own verdict.

Against yhaplo, `hk` words a tested criterion as "not shown worse" and never as "met": no
difference was detected. Here there was nothing to detect. No tool has a conflict or a
no-call, so each comparison is 0 against 0 and p is 1. It is not evidence about any
tool.

METHOD_LOG.md entry 5 expected this verdict for both engines before the run, from the
call counts of 30 December. harnesskit 0.1 had given the criterion, on those runs and
for the heuristic engine alone, as "not shown worse (p = 1, n = 99)": it counted
HaploGrouper's unplaceable calls as 0 conflicts and compared 0 with 0. No pass mark was
changed.

## The thinned file

From `pilot/accuracy.tsv`. The labels were made from
the full genotypes, so a thinned call above the label can be all that 1,000 records allow.

| Configuration | Men | Exact | Deeper | Shallower | Conflict | No call | Unplaceable | Failed | Mean depth of placed calls |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic-thin` | 99 | 10 | 7 | 82 | 0 | 0 | 0 | 0 | 18.10 |
| `yallhap-bayesian-thin` | 99 | 14 | 15 | 70 | 0 | 0 | 0 | 0 | 20.91 |
| `yhaplo-thin` | 99 | 4 | 1 | 92 | 0 | 0 | 2 | 0 | 16.91 |
| `haplogrouper-thin` | 99 | 0 | 0 | 0 | 0 | 0 | 99 | 0 | none placed |

Each thinned call against the same tool's call on the full file (`thin-vs-full`). "Above"
means the thinned call is an ancestor of the full one, and "below" a descendant.

| Thinned configuration | Compared with | Men | Same | Above | Below | Conflict | No call | Unplaceable | Failed |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic-thin` | `yallhap-heuristic` | 100 | 1 | 99 | 0 | 0 | 0 | 0 | 0 |
| `yallhap-bayesian-thin` | `yallhap-bayesian` | 100 | 2 | 98 | 0 | 0 | 0 | 0 | 0 |
| `yhaplo-thin` | `yhaplo` | 100 | 4 | 92 | 1 | 0 | 0 | 3 | 0 |
| `haplogrouper-thin` | `haplogrouper` | 100 | 0 | 0 | 0 | 0 | 0 | 100 | 0 |

What the tables show:

- No thinned call of any tool conflicts with the label or with the tool's own full call.
- Most thinned calls stop above the label: 82 of 99 for yallHap's heuristic engine, 70 for
  its Bayesian engine and 92 for yhaplo.
- Some thinned calls are below the label: 7 for yallHap's heuristic engine, 15 for its
  Bayesian engine and 1 for yhaplo. The labels cannot say whether those calls are right,
  or whether 1,000 records support them.
- One thinned yhaplo call is below yhaplo's own full call.
- Two thinned yhaplo calls cannot be placed on the tree against the labels, and three
  against its own full calls. All of HaploGrouper's are unplaceable, as on the full file.

## The calls against the 2.3.0 release

These checks were made with `hk calls diff` after the run and are not taken from an
export. The first compares the heuristic engine's released calls for the same 100 men,
which yallHap 2.3.0 made (`heuristic.call` in `results/1kg_phase3/calls.tsv`, written out
as a table of sample and call), with the calls of `yallhap-heuristic` in the `pilot-full`
run, which yallHap 2.3.1 made:

```bash
hk calls diff released-2.3.0.tsv 001-yallhap-heuristic-r1/calls.tsv --key sample --ignore status
```

It printed `100 calls, 0 differ`, as it did after the runs of 30 December.

The second compares each configuration's calls in the first repetition of these runs with
its calls in the runs of 30 December, for the four configurations of `pilot-full` and the
eight of `pilot`:

```bash
hk calls diff 2026-12-30/001-yallhap-heuristic-r1/calls.tsv 001-yallhap-heuristic-r1/calls.tsv --key sample
```

Each of the twelve printed `100 calls, 0 differ`. The runs' `calls.tsv` files are not in
the repository, so no test here repeats these checks.

## The shuffled-label check

Before it scores, `hk` shuffles each truth's labels (or pair partners) among the men and
requires the share of conflicts among the compared calls to be above the analysis's
`canary_conflict_floor`, 0.5 here; otherwise it refuses to score. Both analyses were scored
and exported, so the check passed for `poznik-labels` in `pilot-full` and for all three
truths in `pilot`. The shares are `shuffle_check` in each `export.json`:

| Analysis | Truth | Shuffled | Compared | Conflicts | Share | Floor |
|---|---|---|---:|---:|---:|---:|
| `pilot-full` | `poznik-labels` | labels | 296 | 296 | 1.000 | 0.5 |
| `pilot` | `poznik-labels` | labels | 296 | 296 | 1.000 | 0.5 |
| `pilot` | `poznik-labels-thin` | labels | 295 | 289 | 0.980 | 0.5 |
| `pilot` | `thin-vs-full` | pair partners | 297 | 291 | 0.980 | 0.5 |

For a truth made of labels, `hk` pools the calls of the primary configurations. The
Bayesian engine is one of them now, so the two label truths compare more calls than on
30 December, when they compared 197 and 196. Entries 4 and 5 said that these two shares
had not been seen under the new declarations. `thin-vs-full` pools every configuration
and is as it was.

METHOD_LOG.md entry 3 put the full file in an analysis of its own because the thinned
truths might fall short of the floor. They did not.

## Time and memory: not results

From `performance.tsv` of each analysis. These figures are
not a comparison of the tools and should not be quoted as one.

`pilot-full`:

| Configuration | Wall, median (s) | Wall, least and most (s) | CPU, median (s) | Peak memory (MiB) | Install (s) | Conversion (s) |
|---|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 18.25 | 2.50 to 34.01 | 22.53 | 1310 | 6.36 | 1.61 |
| `yallhap-bayesian` | 3.34 | 3.29 to 3.40 | 7.57 | 486 | 6.36 | 1.61 |
| `yhaplo` | 1.56 | 1.56 to 1.57 | 5.83 | 138 | 11.70 | 1.61 |
| `haplogrouper` | 2.12 | 2.11 to 2.13 | 6.39 | 126 | 5.21 | 1.61 |

`pilot`:

| Configuration | Wall, median (s) | Wall, least and most (s) | CPU, median (s) | Peak memory (MiB) | Install (s) | Conversion (s) |
|---|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 2.50 | 2.48 to 2.51 | 6.77 | 481 | 6.36 | 1.60 |
| `yallhap-bayesian` | 3.29 | 3.29 to 3.29 | 7.57 | 486 | 6.36 | 1.60 |
| `yhaplo` | 1.56 | 1.56 to 1.56 | 5.83 | 138 | 11.70 | 1.60 |
| `haplogrouper` | 2.13 | 2.11 to 2.15 | 6.41 | 126 | 5.21 | 1.60 |
| `yallhap-heuristic-thin` | 1.74 | 1.73 to 1.74 | 6.01 | 478 | 6.36 | 2.31 |
| `yallhap-bayesian-thin` | 2.12 | 2.12 to 2.12 | 6.40 | 483 | 6.36 | 2.31 |
| `yhaplo-thin` | 0.89 | 0.89 to 0.89 | 5.15 | 86 | 11.70 | 2.31 |
| `haplogrouper-thin` | 0.40 | 0.40 to 0.40 | 4.68 | 108 | 5.21 | 2.31 |

- yallHap writes a cache beside its SNP table the first time it reads it. The checkout
  these runs were made in had no cache, so the first yallHap run of `pilot-full` wrote it,
  which is why `yallhap-heuristic` there ranges from 2.50 to 34.01 s and its
  median and peak memory sit between two unlike runs. `pilot` ran afterwards and found the
  cache. `hk` does not hash that file, and harnesskit 0.2.0 reports it
  (`unhashed_beside_hashed` in `export.json`): in `pilot-full` it appeared after run
  `001-yallhap-heuristic-r1`, and in `pilot` it was there when the run began.
- Median CPU time is 4.23 to 4.28 s above median wall time in every row, so much of it is
  a near-constant amount that does not reflect the tool's work. The cause was not tested.
  Each configuration declares one thread, but only yallHap's command takes the count, and
  `hk` does not limit the threads a tool starts.
- The installs were made in earlier, unscored runs and reused; the install times are
  those of the runs that made them.

## Reproducing it

harnesskit is pinned in [harness/HARNESSKIT_COMMIT](../../harness/HARNESSKIT_COMMIT). The
steps below are run in a clean checkout of yallHap commit `0c7928634013`, with the
artefacts under `harness/artefacts/` and the published VCF under `harness/data/public/`.
The pin file of that commit installs harnesskit 0.2.0, at
`48b1d956bc446fa1ff33019cd3cceb7cc4e53330`:

```bash
hk bench check --imports
hk log check
hk lock verify pilot-full.2 --rehash
hk lock verify pilot.2 --rehash
hk bench run pilot-full --results ../results/pilot-full
hk bench run pilot --results ../results/pilot
hk bench score pilot-full --results ../results/pilot-full
hk bench export pilot-full --results ../results/pilot-full --out ../export/pilot-full
hk bench score pilot --results ../results/pilot
hk bench export pilot --results ../results/pilot --out ../export/pilot
```

`harness/bench.toml` names every artefact by checksum. Two of them cannot be fetched
again, so a reader cannot rerun the pilot exactly:

- **The SNP table.** yallHap read the project's private copy of YBrowse's table, lifted to
  GRCh37 (sha256 `607d91bb7a0ec6a5fb8e78d46169c5cf98929183caae2267d1c36ac2a25880c6`). YBrowse
  states no licence and serves only its current file, so the copy is not published.
- **The yhaplo wheel.** yhaplo 2.1.18 is not on PyPI. The wheel was built from a clone of
  its repository at the 2.1.18 tag (sha256 `e9da1761bc35abd9ea85743729ff0e3241648c6fb2d5f38136f0b98564eb762c`). A
  second build held the same files and differed in its bytes, so a rebuilt wheel will not
  match the checksum the lock holds.

The converted input files matched their checksums with htslib 1.19; no other version was
tried. The published VCF, the yallHap wheel, the YFull tree and HaploGrouper can be
fetched again and checked against `harness/bench.toml`.
