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
- **Engines.** The heuristic and the Bayesian engine (`--bayesian`), at the defaults of
  `yallhap classify`: depth 10 and quality 20. Each is scored against its own
  full-coverage call.
- **Men.** gnomAD calls chrY for every sample; a woman's calls there are missing. A
  sample counts as a man when it has a call at half or more of the chrY records at tree
  sites. The shares split cleanly: no sample falls between 10% and 50%.
- **Measures**, per draw:
  - *Exact*: the same node as the full-coverage call.
  - *Same major clade*: the call is in the full-coverage call's major clade (B to T, or
    one of the A lineages), at or below it. A call on the right lineage but above that
    clade, such as K for an R man, is not.
  - *Off-lineage*: neither the full-coverage call, nor above or below it on its lineage.
  - *No call*: NA.
- **Intervals.** A man's replicates are not independent, so each man's share is averaged
  over his replicates and the 95% interval comes from resampling men.

Generated from `results/downsample_agreement/summary.json` by
`python scripts/downsample_agreement.py table --summary results/downsample_agreement/summary.json --doc docs/validation/downsample_agreement.md`;
`scripts/downsample_agreement.sh` is the job that made it.

<!-- downsample-agreement:start -->
- yallHap 2.1.0 at `21a178b8e1bf`, seed 20261213; intervals: 95% percentile bootstrap over men, 2000 resamples, seed 20261213.
- 2,220 men, 3 replicates per site count; the 1240K sites are one fixed set, so they have one.
- Men: the 2,220 of 4,151 samples with a call at 50% or more of the 109,081 chrY records at tree sites (1,931 below).
- 1240K: 32,658 of 32,670 chrY sites lift to GRCh38 (12 unmapped, 0 to several places); 21,516 are tree sites.
- gnomAD chrY VCF sha256 `c12f77c711410dde1b08179fb70aab1c431d758adff215e0c1f2d1aad9069880`; hg19 to hg38 chain `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz`, sha256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`.

| Engine | Sites | Men | Exact | Same major clade | Off-lineage | No call |
|---|---|---|---|---|---|---|
| heuristic | 10 | 2,220 | 0.0% (0.0-0.0) | 0.1% (0.0-0.1) | 0.0% (0.0-0.0) | 99.9% (99.8-100.0) |
| heuristic | 30 | 2,220 | 0.0% (0.0-0.0) | 0.7% (0.5-0.9) | 0.0% (0.0-0.0) | 98.9% (98.7-99.2) |
| heuristic | 100 | 2,220 | 0.5% (0.3-0.7) | 11.3% (10.5-12.1) | 0.6% (0.5-0.8) | 80.4% (79.4-81.3) |
| heuristic | 300 | 2,220 | 1.6% (1.3-1.9) | 31.6% (30.4-32.7) | 0.9% (0.7-1.2) | 22.3% (21.3-23.3) |
| heuristic | 1000 | 2,220 | 1.2% (0.8-1.5) | 36.5% (35.1-37.9) | 0.0% (0.0-0.0) | 0.1% (0.0-0.2) |
| heuristic | 1240K (median 18270) | 2,220 | 17.2% (15.6-18.7) | 100.0% (100.0-100.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) |
| bayesian | 10 | 2,220 | 0.0% (0.0-0.0) | 3.6% (3.1-4.1) | 0.1% (0.0-0.2) | 85.1% (84.2-86.0) |
| bayesian | 30 | 2,220 | 0.0% (0.0-0.0) | 10.2% (9.4-11.0) | 0.3% (0.2-0.4) | 61.7% (60.5-62.9) |
| bayesian | 100 | 2,220 | 0.2% (0.1-0.4) | 30.5% (29.3-31.6) | 0.8% (0.6-1.0) | 20.7% (19.7-21.7) |
| bayesian | 300 | 2,220 | 1.5% (1.1-1.8) | 70.0% (68.7-71.1) | 0.7% (0.5-0.9) | 0.7% (0.5-0.9) |
| bayesian | 1000 | 2,220 | 6.9% (6.2-7.7) | 97.7% (97.3-98.1) | 0.3% (0.2-0.5) | 0.0% (0.0-0.0) |
| bayesian | 1240K (median 18270) | 2,220 | 23.9% (22.1-25.6) | 100.0% (100.0-100.0) | 0.2% (0.0-0.4) | 0.0% (0.0-0.0) |
<!-- downsample-agreement:end -->
