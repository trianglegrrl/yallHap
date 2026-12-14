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
`scripts/downsample_agreement.sh` is the job that made it, at `21a178b`. That commit
predates F1, F3 and the slot fixes; they were reviewed as output-preserving, so the job
was not re-run. The On lineage, above the major clade column was added later by
`downsample_agreement.py rescore`, which scores the committed `calls.tsv` again with the
tree it was re-scored with and the run's seed, and classifies nothing; it left every
earlier value unchanged.

The heuristic's numbers below predate G11, which changed its calls: a long backbone
branch with 3 or more derived calls no longer stops the call above the branches below
it, so at 300 and 1,000 sites the heuristic now calls deeper (see the CHANGELOG). On
simulated men down-sampled the same way from a cohort's sites, G11 took agreement within
the major clade at 1,000 sites from 27.0% to 89.2%
(`results/simulation/g11_prototype/README.md`). This page was not re-run for it. The
Bayesian numbers are unaffected.

The run recorded neither its tree nor its SNP database. At `21a178b` the job ran a plain
`yallhap download`, which fetches YFull's current release and the live YBrowse SNP file.
The tree below is the one the results were re-scored with, inferred, not recorded: every
call is a node of it, and every earlier value reproduces under it. The SNP database the
run used is not known. The job now downloads a published reference bundle, and `run`
records the tree's release and the SNP database's sha256.

<!-- downsample-agreement:start -->
- yallHap at `21a178b8e1bf`, on the 2.2.0 development line (the package still read 2.1.0, which was never released: Decision 15), seed 20261213; intervals: 95% percentile bootstrap over men, 2000 resamples, seed 20261213.
- 2,220 men, 3 replicates per site count; the 1240K sites are one fixed set, so they have one.
- Men: the 2,220 of 4,151 samples with a call at 50% or more of the 109,081 chrY records at tree sites (1,931 below).
- 1240K: 32,658 of 32,670 chrY sites lift to GRCh38 (12 unmapped, 0 to several places); 21,516 are tree sites.
- Tree: YFull 14.06.0, sha256 `98c6d8e0642533c01070142edad2a693c30ed86f972b1deb519218209a91df6d`; inferred when re-scored, not recorded by the run: every call is a node of it, and all 180 earlier values (60 measures with their intervals) reproduce.
- SNP database: not recorded by the run.
- gnomAD chrY VCF sha256 `c12f77c711410dde1b08179fb70aab1c431d758adff215e0c1f2d1aad9069880`; hg19 to hg38 chain `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz`, sha256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`.

| Engine | Sites | Men | Exact | Same major clade | On lineage, above the major clade | Off-lineage | No call |
|---|---|---|---|---|---|---|---|
| heuristic | 10 | 2,220 | 0.0% (0.0-0.0) | 0.1% (0.0-0.1) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 99.9% (99.8-100.0) |
| heuristic | 30 | 2,220 | 0.0% (0.0-0.0) | 0.7% (0.5-0.9) | 0.4% (0.2-0.5) | 0.0% (0.0-0.0) | 98.9% (98.7-99.2) |
| heuristic | 100 | 2,220 | 0.5% (0.3-0.7) | 11.3% (10.5-12.1) | 7.7% (7.1-8.4) | 0.6% (0.5-0.8) | 80.4% (79.4-81.3) |
| heuristic | 300 | 2,220 | 1.6% (1.3-1.9) | 31.6% (30.4-32.7) | 45.3% (44.1-46.5) | 0.9% (0.7-1.2) | 22.3% (21.3-23.3) |
| heuristic | 1000 | 2,220 | 1.2% (0.8-1.5) | 36.5% (35.1-37.9) | 63.4% (62.0-64.8) | 0.0% (0.0-0.0) | 0.1% (0.0-0.2) |
| heuristic | 1240K (median 18270) | 2,220 | 17.2% (15.6-18.7) | 100.0% (100.0-100.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) | 0.0% (0.0-0.0) |
| bayesian | 10 | 2,220 | 0.0% (0.0-0.0) | 3.6% (3.1-4.1) | 11.2% (10.5-12.0) | 0.1% (0.0-0.2) | 85.1% (84.2-86.0) |
| bayesian | 30 | 2,220 | 0.0% (0.0-0.0) | 10.2% (9.4-11.0) | 27.8% (26.7-28.9) | 0.3% (0.2-0.4) | 61.7% (60.5-62.9) |
| bayesian | 100 | 2,220 | 0.2% (0.1-0.4) | 30.5% (29.3-31.6) | 48.2% (47.0-49.4) | 0.8% (0.6-1.0) | 20.7% (19.7-21.7) |
| bayesian | 300 | 2,220 | 1.5% (1.1-1.8) | 70.0% (68.7-71.1) | 29.0% (27.9-30.2) | 0.7% (0.5-0.9) | 0.7% (0.5-0.9) |
| bayesian | 1000 | 2,220 | 6.9% (6.2-7.7) | 97.7% (97.3-98.1) | 2.3% (1.9-2.6) | 0.3% (0.2-0.5) | 0.0% (0.0-0.0) |
| bayesian | 1240K (median 18270) | 2,220 | 23.9% (22.1-25.6) | 100.0% (100.0-100.0) | 0.0% (0.0-0.0) | 0.2% (0.0-0.4) | 0.0% (0.0-0.0) |

Off-lineage calls inside the major clade count under both Same major clade and Off-lineage: at most 0.4% of a row's draws. Counted once, each row sums to 100%.

At 300 to 1,000 sites the heuristic often stops on the backbone (CT, BT, F). Once a long backbone branch has 3 or more derived calls, the heuristic's first tier, fully supported branches (`branch_supported` in `src/yallhap/heuristic.py`), takes it, and shuts out deeper branches that have only 1 or 2. The Bayesian engine has no such tier; it too stops above the major clade at 10 to 300 sites (up to 48.2% at 100), for lack of evidence, but by 1,000 sites only 2.3% of its calls do.
<!-- downsample-agreement:end -->
