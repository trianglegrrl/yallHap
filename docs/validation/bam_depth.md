# The read minimum for BAM input: 3 reads in a well-covered file

A BAM site has needed 10 reads. This page reports the test that chose the rule that
follows 2.3.1: a site needs 3 reads when the file is well covered, and 10 in any other. A
file is well covered when at least half of the tree's sites with any read have 10 or more.
The test was planned in [issue 12](https://github.com/trianglegrrl/yallHap/issues/12) and
in [METHOD_LOG.md](../../METHOD_LOG.md), entries 6, 7 and 8, each written before its run.

Every count below is copied from the files `hk bench export` wrote, in
[results/bam_depth/](../../results/bam_depth/): `bam-choose/`, `bam-choose-shallow/` and
`bam-check/`, each with `export.json`, `accuracy.tsv` and `criteria.tsv`. The runs were
made with [harnesskit](https://github.com/trianglegrrl/harnesskit) 0.2.0 under the locks in
`harness/locks/`, on 31 December 2026 and 1 January 2027. Each configuration ran twice, and
the two repetitions gave the same counts.

## What was run

The subject was the released yallHap 2.3.1, run with no `--min-depth` (10 reads, `d10`)
and with `--min-depth` 1, 2 and 3 (`d1`, `d2`, `d3`). The files were the chrY reads of 200
men with public 30x genomes: 100 of 1000 Genomes for the first test and 100 of HGDP for
the second. Each man's file was also thinned with `samtools view --subsample` to 80, 70,
68, 66, 64, 62, 60, 50 and 25 percent of its reads. A thinned copy is "well covered" or
not by the rule above; `scripts/bam_coverage.py` decided which.

In a comparison of two calls, "above" means the first is an ancestor of the second
(shallower), "below" a descendant (deeper), and "conflict" that they are on different
lineages.

## First test: 100 men of 1000 Genomes (`bam-choose`)

The limits were set before the run (entry 6). One was that no well-covered thinned copy
may get a shallower call than the same copy gets at 10 reads. Each of 1, 2 and 3 reads
broke it for 2 of 509 copies, so no depth was chosen.

Full files at each depth against the same file at 10 reads, and thinned copies against the
same copy at 10 reads (`bam-thin-vs-released`) and against their man's full file at 10
reads (`bam-thin-vs-full`):

| Configuration | Comparison | Files | Same | Above | Below | Conflict | No call |
|---|---|---|---|---|---|---|---|
| `bam-d1` | `bam-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `bam-d2` | `bam-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `bam-d3` | `bam-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `bam-d1-thin-well` | `bam-thin-vs-released` | 509 | 436 | 2 | 71 | 0 | 0 |
| `bam-d2-thin-well` | `bam-thin-vs-released` | 509 | 436 | 2 | 71 | 0 | 0 |
| `bam-d3-thin-well` | `bam-thin-vs-released` | 509 | 436 | 2 | 71 | 0 | 0 |
| `bam-d10-thin-well` | `bam-thin-vs-full` | 509 | 440 | 67 | 2 | 0 | 0 |
| `bam-d1-thin-well` | `bam-thin-vs-full` | 509 | 502 | 2 | 5 | 0 | 0 |
| `bam-d2-thin-well` | `bam-thin-vs-full` | 509 | 502 | 2 | 5 | 0 | 0 |
| `bam-d3-thin-well` | `bam-thin-vs-full` | 509 | 502 | 2 | 5 | 0 | 0 |

Full files against the same man's call from the gnomAD VCF:

| Configuration | Comparison | Files | Exact | Deeper | Shallower | Conflict | No call |
|---|---|---|---|---|---|---|---|
| `bam-d10` | `bam-vcf-calls` | 100 | 95 | 0 | 5 | 0 | 0 |
| `bam-d1` | `bam-vcf-calls` | 100 | 94 | 1 | 5 | 0 | 0 |
| `bam-d2` | `bam-vcf-calls` | 100 | 94 | 1 | 5 | 0 | 0 |
| `bam-d3` | `bam-vcf-calls` | 100 | 94 | 1 | 5 | 0 | 0 |

At 10 reads, 67 of the 509 copies fell short of their man's full-file call; at 3 reads, 2
did. The limit that failed compares a copy with itself at 10 reads. The owner then chose
to test a revised limit, which compares a copy with its man's full file, on a fresh set of
men. It was set down before any second-set call was seen (entry 8).

## The copies the rule leaves alone (`bam-choose-shallow`)

The 391 thinned copies of the first set that are not well covered keep 10 reads under the
rule. This run is a report with no limit (entry 7): what those copies would give at each
depth, against their man's full file at 10 reads.

| Configuration | Comparison | Files | Same | Above | Below | Conflict | No call |
|---|---|---|---|---|---|---|---|
| `bam-d10-thin-shallow` | `bam-shallow-vs-full` | 391 | 213 | 166 | 10 | 2 | 0 |
| `bam-d1-thin-shallow` | `bam-shallow-vs-full` | 391 | 379 | 8 | 4 | 0 | 0 |
| `bam-d2-thin-shallow` | `bam-shallow-vs-full` | 391 | 377 | 11 | 3 | 0 | 0 |
| `bam-d3-thin-shallow` | `bam-shallow-vs-full` | 391 | 373 | 14 | 4 | 0 | 0 |

## Second test: 100 men of HGDP (`bam-check`)

The revised limit (entry 8): at 3 reads, no more well-covered thinned copies may sit above
their man's full-file call, or have no call, than at 10 reads. The other limits stood: no
call on another lineage, no full file with a shallower or lost call. Depth 3 was judged;
1 and 2 are reported.

| Configuration | Comparison | Files | Same | Above | Below | Conflict | No call |
|---|---|---|---|---|---|---|---|
| `check-d1` | `check-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `check-d2` | `check-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `check-d3` | `check-depth-vs-released` | 100 | 99 | 0 | 1 | 0 | 0 |
| `check-d1-thin-well` | `check-thin-vs-released` | 476 | 434 | 0 | 42 | 0 | 0 |
| `check-d2-thin-well` | `check-thin-vs-released` | 476 | 434 | 0 | 42 | 0 | 0 |
| `check-d3-thin-well` | `check-thin-vs-released` | 476 | 434 | 0 | 42 | 0 | 0 |
| `check-d10-thin-well` | `check-thin-vs-full` | 476 | 439 | 37 | 0 | 0 | 0 |
| `check-d1-thin-well` | `check-thin-vs-full` | 476 | 471 | 0 | 5 | 0 | 0 |
| `check-d2-thin-well` | `check-thin-vs-full` | 476 | 471 | 0 | 5 | 0 | 0 |
| `check-d3-thin-well` | `check-thin-vs-full` | 476 | 471 | 0 | 5 | 0 | 0 |

| Configuration | Comparison | Files | Exact | Deeper | Shallower | Conflict | No call |
|---|---|---|---|---|---|---|---|
| `check-d10` | `check-vcf-calls` | 100 | 90 | 1 | 9 | 0 | 0 |
| `check-d1` | `check-vcf-calls` | 100 | 91 | 1 | 8 | 0 | 0 |
| `check-d2` | `check-vcf-calls` | 100 | 91 | 1 | 8 | 0 | 0 |
| `check-d3` | `check-vcf-calls` | 100 | 91 | 1 | 8 | 0 | 0 |

At 10 reads, 37 of the 476 copies fell short of their man's full-file call; at 3 reads,
none did. No call was on another lineage and none was lost. `scripts/check_bam_depth.py`
gives the verdict "3 reads is within every limit" from `bam-check/`.

The 5 copies "below" the full file at 3 reads are copies of one man. His full file gives
the same deeper call at 3 reads (the one full file "below" in `check-depth-vs-released`),
and that call is also his call from the VCF.

## What this does not show

- The test used ~30x genomes and thinned copies of them. It says nothing about ancient or
  damaged reads, for which `--ancient` already sets the minimum to 1.
- The truth for a thinned copy is the same man's full-file call, so the counts measure
  agreement with yallHap's own deeper-coverage call, not accuracy against another method.
- The first test failed the limit it was given. The rule rests on the second test, under a
  limit revised after the first result was seen.
- The copies that are not well covered keep 10 reads, although the report above suggests
  many of them would gain from fewer. Whether the "well covered" cutoff should move is a
  separate question that no run here tested.
