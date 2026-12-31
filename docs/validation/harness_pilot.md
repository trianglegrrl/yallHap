# Harness pilot: three tools on 100 men of 1000 Genomes Phase 3

This page reports a trial of the verification harness, [harnesskit](https://github.com/trianglegrrl/harnesskit)
(`hk`), on this project. It is a test of the harness: of its declarations, locks, scored
runs, scoring and export. It is not a benchmark and supports no claim about yallHap or any
other tool. Every result on the full file had been seen before the pilot was planned
([METHOD_LOG.md](../../METHOD_LOG.md), entry 1), so the full-file results are not new. The
calls on the thinned file had not been seen before the scored run (entries 1 and 2); they
have no pass mark.

The result tables and counts below, except the `hk calls diff` check, are copied from the
files `hk bench export` wrote, which are in
[results/harness_pilot/](../../results/harness_pilot/): `pilot-full/` and `pilot/`, each with
`export.json` and the tables `accuracy.tsv`, `secondary-accuracy.tsv`, `criteria.tsv`,
`performance.tsv`, `secondary-performance.tsv`, `trees.tsv`, `excluded.tsv` and
`cannot-read.tsv`. Each table names its file. Settings, tool versions and input checksums
are from `harness/bench.toml`; what was known before the run, and the htslib version, are
from METHOD_LOG.md.

The runs were made with harnesskit 0.1 (`harnesskit` in `export.json`). The files here were
exported again from the same runs with harnesskit 0.2.0 (`exported_by`); no tool was run
again. The accuracy and performance tables are unchanged. Two things differ: the verdict of the pass
mark reads differently, and the export now gives the shares of the shuffled-label check.
The sections on each say so.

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
- **Two analyses.** `pilot-full` is the full file alone, with the one pass mark:
  8 runs. `pilot` is both files, with no pass mark: 16 runs, of which 8
  repeat the full file. METHOD_LOG.md, entries 2 and 3, says why they are apart.
- **Run.** Both scored runs were made at commit `3e8399943c03`, under the locks added in
  commit `9adeea946c23`, on Linux 7.0.0-1021-gcp (x86_64). `pilot-full` started
  2026-12-30T13:45:02 UTC and `pilot` 2026-12-30T13:46:54 UTC. Network, as `export.json` records it:
  "isolated; prepare of haplogrouper, prepare of yallhap, prepare of yhaplo had the network".
- **Locks.** Each `export.json` names its lock and the commit that added it: `lock`
  `pilot-full` and `pilot`, `lock_commit` `9adeea946c237aea14c9d507c1d0da739ad7092d`. Those are
  `harness/locks/pilot-full.json` and `harness/locks/pilot.json`, the first lock of each
  analysis. The test added with this page, `tests/test_harness_pilot_report.py`, is a tracked
  Python file and so changes the subject hash: from that commit on, `hk lock verify`
  reported both locks as differing in the subject only. Since METHOD_LOG.md entries 4 and
  5 the declarations differ too, and the next scored run is made under new locks,
  `pilot-full.2` and `pilot.2`.
- **Hashes.** `pilot-full`: protocol `114b859cb8b1b2d7ea02df8ac04c5d2c7fd6b1541d06c20dc7f7f7c52b56ce7e`.
  `pilot`: protocol `a8032dc60c7be8d15cfbb82080a6d78c3cad4be3f8628368af2f9bafaed936d2`.
  Subject, both: `59359cea25864f2dda3e6892a6fffa1647f6c737edec3c9ee73f5ae31ca69edf`.

No run failed, none was flagged, no tool was excluded or could not read its input, and
no configuration's calls differed between its two repetitions (`flagged`, `excluded`,
`cannot_read` and `disagreement` in both `export.json` files). The counts below are
therefore given once for both repetitions.

## The full file

From `pilot-full/accuracy.tsv` and `pilot-full/secondary-accuracy.tsv`. One man's label
cannot be placed on the tree (`truth_unplaceable`), which leaves 99. "Deeper" and
"shallower" are on the label's lineage, below and above it.

| Configuration | Men | Exact | Deeper | Shallower | Conflict | No call | Unplaceable | Failed | Mean depth of placed calls |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 99 | 8 | 87 | 4 | 0 | 0 | 0 | 0 | 30.46 |
| `yallhap-bayesian` | 99 | 9 | 90 | 0 | 0 | 0 | 0 | 0 | 30.89 |
| `yhaplo` | 99 | 98 | 1 | 0 | 0 | 0 | 0 | 0 | 26.01 |
| `haplogrouper` | 99 | 0 | 0 | 0 | 0 | 0 | 99 | 0 | none placed |

`pilot` scored the same four configurations on the full file again, and its
`accuracy.tsv` and `secondary-accuracy.tsv` hold the same counts.

**Known in advance, and observed.** METHOD_LOG.md entry 1 placed the archived calls of
yallHap 2.3.0, yhaplo and HaploGrouper for these men before any run and gave: heuristic
8 exact, 87 deeper, 4 shallower; Bayesian 9 exact, 90 deeper; yhaplo 98 exact, 1 deeper;
HaploGrouper 99 unplaceable; no conflict for any tool. The table above, from yallHap
2.3.1, has the same counts in every cell.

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

One criterion, in `pilot-full`: yallHap's primary configuration has no more conflicts with
the labels than each other tool's primary configuration (exact McNemar test, alpha 0.05),
and no more no-calls. From `pilot-full/criteria.tsv`:

| Measure | yallHap's configuration | Compared with | Repetition | yallHap | Other | Only yallHap | Only the other | Placed, yallHap | Placed, other | Placed by both | p | n | Met | Reason |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| conflicts | `yallhap-heuristic` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes | |
| conflicts | `yallhap-heuristic` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes | |
| no-call | `yallhap-heuristic` | `yhaplo` | 1 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes | |
| no-call | `yallhap-heuristic` | `yhaplo` | 2 | 0 | 0 | 0 | 0 | 99 | 99 | 99 | 1 | 99 | yes | |
| conflicts | `yallhap-heuristic` | `haplogrouper` | 1 | | | | | 99 | 0 | 0 | | 99 | | no unit was placed by both |
| conflicts | `yallhap-heuristic` | `haplogrouper` | 2 | | | | | 99 | 0 | 0 | | 99 | | no unit was placed by both |
| no-call | `yallhap-heuristic` | `haplogrouper` | 1 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes | |
| no-call | `yallhap-heuristic` | `haplogrouper` | 2 | 0 | 0 | 0 | 0 | 99 | 0 | 0 | 1 | 99 | yes | |

Verdict, as `hk` wrote it: **cannot be evaluated**. Against each other tool
(`by_competitor` in `export.json`): `yhaplo`, not shown worse (p = 1, n = 99);
`haplogrouper`, cannot be evaluated.

The comparison with HaploGrouper cannot be made. harnesskit 0.2.0 does not compare
conflicts when no man was placed by both tools, and none of HaploGrouper's 99 calls is placed.
Where one rival can be compared and another cannot, `hk` gives the whole criterion as
"cannot be evaluated" (or "not met" if a comparison that can be made fails) and keeps each
rival's own verdict.

Against yhaplo, `hk` words a tested criterion as "not shown worse" and never as "met": no
difference was detected. Here there was nothing to detect. No tool has a conflict or a
no-call, so each comparison is 0 against 0 and p is 1. It is not evidence about any
tool.

harnesskit 0.1 gave this criterion, on these same runs, as "not shown worse (p = 1,
n = 99)". It counted HaploGrouper's unplaceable calls as 0 conflicts and compared 0 with
0. Entry 1 expected that verdict before any run, and gave the reason: an unplaceable call
is never a conflict. harnesskit 0.2.0 reads the same results as above. No pass mark was
changed.

## The thinned file

From `pilot/accuracy.tsv` and `pilot/secondary-accuracy.tsv`. The labels were made from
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

This check was made with `hk calls diff` after the run and is not taken from an export.
It compares the heuristic engine's released calls for the same 100 men, which yallHap
2.3.0 made (`heuristic.call` in `results/1kg_phase3/calls.tsv`, written out as a table of
sample and call), with the calls of `yallhap-heuristic` in the `pilot-full` run, which
yallHap 2.3.1 made:

```bash
hk calls diff released-2.3.0.tsv 001-yallhap-heuristic-r1/calls.tsv --key sample --ignore status
```

It printed `100 calls, 0 differ`. The run's `calls.tsv` is not in the repository, so no
test here repeats this check.

## The shuffled-label check

Before it scores, `hk` shuffles each truth's labels (or pair partners) among the men and
requires the share of conflicts among the compared calls to be above the analysis's
`canary_conflict_floor`, 0.5 here; otherwise it refuses to score. Both analyses were scored
and exported, so the check passed for `poznik-labels` in `pilot-full` and for all three
truths in `pilot`. harnesskit 0.1 did not export the shares; 0.2.0 does, as `shuffle_check`
in each `export.json`:

| Analysis | Truth | Shuffled | Compared | Conflicts | Share | Floor |
|---|---|---|---:|---:|---:|---:|
| `pilot-full` | `poznik-labels` | labels | 197 | 197 | 1.000 | 0.5 |
| `pilot` | `poznik-labels` | labels | 197 | 197 | 1.000 | 0.5 |
| `pilot` | `poznik-labels-thin` | labels | 196 | 190 | 0.969 | 0.5 |
| `pilot` | `thin-vs-full` | pair partners | 297 | 291 | 0.980 | 0.5 |

METHOD_LOG.md entry 3 put the full file in an analysis of its own because the thinned
truths might fall short of the floor. They did not.

## Time and memory: not results

From `performance.tsv` and `secondary-performance.tsv` of each analysis. These figures are
not a comparison of the tools and should not be quoted as one.

`pilot-full`:

| Configuration | Wall, median (s) | Wall, least and most (s) | CPU, median (s) | Peak memory (MiB) | Install (s) | Conversion (s) |
|---|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 18.26 | 2.51 to 34.01 | 22.53 | 1310 | 6.36 | 1.58 |
| `yhaplo` | 1.57 | 1.55 to 1.58 | 5.84 | 138 | 11.70 | 1.58 |
| `haplogrouper` | 2.12 | 2.11 to 2.12 | 6.39 | 127 | 5.21 | 1.58 |
| `yallhap-bayesian` | 3.28 | 3.28 to 3.29 | 7.56 | 487 | 6.36 | 1.58 |

`pilot`:

| Configuration | Wall, median (s) | Wall, least and most (s) | CPU, median (s) | Peak memory (MiB) | Install (s) | Conversion (s) |
|---|---:|---:|---:|---:|---:|---:|
| `yallhap-heuristic` | 2.48 | 2.48 to 2.49 | 6.76 | 481 | 6.36 | 1.59 |
| `yhaplo` | 1.54 | 1.54 to 1.55 | 5.82 | 138 | 11.70 | 1.59 |
| `haplogrouper` | 2.12 | 2.11 to 2.13 | 6.40 | 127 | 5.21 | 1.59 |
| `yallhap-heuristic-thin` | 1.75 | 1.74 to 1.76 | 6.01 | 478 | 6.36 | 2.26 |
| `yhaplo-thin` | 0.88 | 0.87 to 0.89 | 5.13 | 86 | 11.70 | 2.26 |
| `haplogrouper-thin` | 0.40 | 0.40 to 0.40 | 4.68 | 108 | 5.21 | 2.26 |
| `yallhap-bayesian` | 3.27 | 3.25 to 3.28 | 7.54 | 486 | 6.36 | 1.59 |
| `yallhap-bayesian-thin` | 2.12 | 2.11 to 2.12 | 6.39 | 483 | 6.36 | 2.26 |

- yallHap writes a cache beside its SNP table the first time it reads it. The first
  yallHap run of `pilot-full` did that, which is why `yallhap-heuristic` there ranges from
  2.51 to 34.01 s and its median and peak memory sit between two unlike runs. `pilot`
  ran afterwards and found the cache. `hk` does not hash that file.
- Median CPU time is 4.25 to 4.28 s above median wall time in every row, so much of it is
  a near-constant amount that does not reflect the tool's work. The cause was not tested.
  Each configuration declares one thread, but only yallHap's command takes the count, and
  `hk` does not limit the threads a tool starts.
- The installs were made in earlier, unscored runs and reused; the install times are
  those of the runs that made them.

## Reproducing it

harnesskit is pinned in [harness/HARNESSKIT_COMMIT](../../harness/HARNESSKIT_COMMIT). The
steps below are run in a clean checkout of yallHap commit `3e8399943c03`, with the
artefacts under `harness/artefacts/` and the published VCF under `harness/data/public/`.
The pin file of that commit installs harnesskit 0.1, at commit `71b8b161b8ec`, which made
the runs. To get the files shown here, install harnesskit 0.2.0 instead, at
`48b1d956bc446fa1ff33019cd3cceb7cc4e53330`:

```bash
hk bench check --imports
hk log check
hk lock verify pilot-full --rehash
hk lock verify pilot --rehash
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
