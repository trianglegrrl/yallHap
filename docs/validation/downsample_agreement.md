# Agreement with the full-coverage call, by down-sampling

How far a call holds up as sites are lost (task C5). For each man in gnomAD v3.1.2's
high-coverage HGDP and 1000 Genomes genomes (~30x, GRCh38), the truth is yallHap's own
call on all his chrY sites, by the same engine at the release defaults. His called sites
are then down-sampled, and the call on what is left is scored against that truth.

This is agreement with each man's own full-coverage call, not accuracy against an
independent truth. A call that is wrong at full coverage is the truth here, so this
shows what losing sites costs, not whether the full-coverage call is right. The
[concordance tables](README.md) compare calls with other tools' labels instead.

- **Down-sampling.** 10, 30, 100, 300 and 1,000 of the man's called tree sites, drawn at
  random without replacement, 3 replicates each; and the man's calls at the 1240K
  capture's chrY sites (AADR v66.p1, lifted from GRCh37 with UCSC's hg19 to hg38 chain).
  Each draw is seeded by the run's seed, the man, the site count and the replicate.
- **Engines.** The heuristic and the Bayesian engine (`--bayesian`), at the defaults
  of `yallhap classify`. Each is scored against its own
  full-coverage call.
- **Men.** gnomAD calls chrY for every sample; a woman's calls there are missing. A
  sample counts as a man when it has a call at half or more of the chrY records at tree
  sites. The shares split cleanly: no sample falls between 10% and 50%.
- **Measures**, per draw:
  - *Exact*: the same node as the full-coverage call.
  - *Same major clade*: the call is in the full-coverage call's major clade (B to T, or
    one of the A lineages), at or below it. A call on the right lineage but above that
    clade, such as K for an R man, is not.
  - *On lineage, above the major clade*: such a call, on the full-coverage call's lineage
    but above its major clade.
  - *Off-lineage*: neither the full-coverage call, nor above or below it on its lineage.
    An off-lineage call can still be inside the major clade, so it counts under Same major
    clade too; the note below the table says how many there are.
  - *No call*: NA.
- **Intervals.** A man's replicates are not independent, so each man's share is averaged
  over his replicates and the 95% interval comes from resampling men.

Generated from `results/downsample_agreement/summary.json` by
`python scripts/downsample_agreement.py table --summary results/downsample_agreement/summary.json --doc docs/validation/downsample_agreement.md`;
`scripts/downsample_agreement.sh` is the job that made it, at `cc603d1`,
with `DATA=` the private copy of YBrowse's 2026-12-14 files and YFull 14.06.0 that every
2.2.0 and 2.3.0 validation run reads (see the SNP database line below). Every number on this page
is from that run; `run` recorded the tree and the SNP file it read.

The previous run was yallHap 2.2.0 at `fa790da`, on the same men. Its Bayesian engine left
the lineage of the man's own full-coverage call in 0.8% of draws at 100 sites, against this
run's 0.1%, and matched that call exactly at 1,000 sites in 6.9%, against this run's 6.1%.
Since then the engine has a posterior floor and no longer ends on a branch whose own markers
don't favour it. The filters also keep more calls now, so the two runs' draws aren't the
same sites. The earlier summary is git blob `84ae5ce70ccdec8d540541741b3345c647b809e0`.

<!-- downsample-agreement:start -->
- yallHap 2.3.0 at `cc603d1b4492`, seed 20261213; intervals: 95% percentile bootstrap over men, 2000 resamples, seed 20261213.
- 2,220 men, 3 replicates per site count; the 1240K sites are one fixed set, so they have one.
- Men: the 2,220 of 4,151 samples with a call at 50% or more of the 109,081 chrY records at tree sites (1,931 below).
- 1240K: 32,658 of 32,670 chrY sites lift to GRCh38 (12 unmapped, 0 to several places); 21,516 are tree sites.
- Tree: YFull 14.06.0, sha256 `98c6d8e0642533c01070142edad2a693c30ed86f972b1deb519218209a91df6d`.
- SNP database: `ybrowse_snps_grch38.csv`, sha256 `8da878e030bda2ee3aa8058846132342f501664a841404134e8b4ed3ce6e9f92`, fetched 2026-12-14.
- YBrowse serves only its current SNP file, so this one can't be fetched again; `yallhap download` fetches whatever YBrowse serves that day.
- gnomAD chrY VCF sha256 `c12f77c711410dde1b08179fb70aab1c431d758adff215e0c1f2d1aad9069880`; hg19 to hg38 chain `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz`, sha256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`.

| Engine | Sites | Men | Exact | Same major clade | On lineage, above the major clade | Off-lineage | No call |
|---|---|---|---|---|---|---|---|
| heuristic | 10 | 2,220 | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 100.0% (99.9-100.0) |
| heuristic | 30 | 2,220 | 0.0% (0.0-0.0) | 0.9% (0.6-1.1) | 0.4% (0.2-0.5) | 0.1% (0.0-0.1) | 98.7% (98.5-99.0) |
| heuristic | 100 | 2,220 | 0.9% (0.7-1.1) | 13.6% (12.8-14.5) | 8.2% (7.6-8.9) | 0.5% (0.3-0.6) | 77.8% (76.8-78.8) |
| heuristic | 300 | 2,220 | 1.8% (1.5-2.2) | 53.3% (52.1-54.6) | 32.7% (31.5-33.9) | 0.7% (0.5-0.9) | 13.5% (12.7-14.3) |
| heuristic | 1000 | 2,220 | 3.2% (2.7-3.8) | 93.0% (92.3-93.6) | 7.0% (6.4-7.7) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) |
| heuristic | 1240K (median 18862) | 2,220 | 22.1% (20.5-23.9) | 100.0% (100.0-100.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) |
| bayesian | 10 | 2,220 | 0.0% (0.0-0.0) | 2.9% (2.5-3.3) | 10.5% (9.7-11.2) | 0.0% (0.0-0.1) | 86.6% (85.8-87.4) |
| bayesian | 30 | 2,220 | 0.0% (0.0-0.0) | 9.6% (8.9-10.3) | 26.7% (25.6-27.7) | 0.0% (0.0-0.1) | 63.7% (62.6-64.9) |
| bayesian | 100 | 2,220 | 0.1% (0.0-0.2) | 28.7% (27.5-29.9) | 50.0% (48.7-51.3) | 0.1% (0.0-0.2) | 21.2% (20.2-22.1) |
| bayesian | 300 | 2,220 | 1.1% (0.8-1.3) | 68.9% (67.6-70.1) | 30.5% (29.3-31.7) | 0.1% (0.0-0.2) | 0.6% (0.4-0.8) |
| bayesian | 1000 | 2,220 | 6.1% (5.4-6.9) | 97.6% (97.2-98.0) | 2.4% (2.0-2.8) | 0.0% (0.0-0.1) | 0.0% (0.0-0.0) |
| bayesian | 1240K (median 18862) | 2,220 | 24.0% (22.3-25.8) | 100.0% (100.0-100.0) | 0.0% (0.0-0.0) | 0.1% (0.0-0.2) | 0.0% (0.0-0.0) |

Off-lineage calls inside the major clade count under both Same major clade and Off-lineage: at most 0.2% of a row's draws. Counted once, each row sums to 100%.

At 300 sites the heuristic often stops on the backbone, most often at CT (762 draws), F (603) and BT (357). From the branch its tiers choose, it walks down (G11) into a child only when exactly one child's subtree holds 2 or more derived calls (`WALK_MIN_SUBTREE_DERIVED` in `src/yallhap/heuristic.py`), and stops where none does or more than one does. The Bayesian engine also stops above the major clade at 10 to 300 sites (up to 50.0% at 100), for lack of evidence, but by 1,000 sites only 2.4% of its calls do.
<!-- downsample-agreement:end -->
