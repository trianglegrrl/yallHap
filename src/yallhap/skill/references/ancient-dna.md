# Ancient DNA

Post-mortem damage (deamination) reads as C>T and G>A, which can fake a derived allele.
yallHap handles it in three ways, which combine.

| Mode | Flags | What it does |
|------|-------|--------------|
| Bayesian ancient | `--ancient --bayesian` | Models damage in the likelihood: a call deamination could have produced counts for less, at `--damage-rate` (0.1) |
| Heuristic ancient | `--ancient` | Sets aside every call deamination could have produced, and drops a haplogroup when a branch of its path has ancestral calls improbable at an error rate of 0.05 (`--branch-p-value`, 0.001) |
| Transversions only | add `--transversions-only` | Ignores every transition, about 60% of markers, in either engine |

`--ancient` also lowers `--min-depth` to 1 and `--min-quality` to 0, since most ancient
samples have one to three reads per site. Values you give explicitly stay.

## Which to use

- **Libraries untreated, partly treated or unknown, AADR included:** `--ancient
  --bayesian`. In one 80-man simulation on the real tree with 15% damage, this put no man
  on another lineage, against 4 for `--bayesian` alone. With only 2% of sites called it
  put 1 there, against 4
  ([simulation](https://github.com/trianglegrrl/yallHap/blob/main/docs/validation/simulation.md)).
- **UDG-treated libraries, or calls known to be free of damage:** `--bayesian --min-depth
  1`. With 2% damage, `--ancient` put 1 of 80 men on another lineage, against none
  without it, and reached the exact node less often (22 against 32).
- **Fewest wrong lineages, at the cost of depth:** `--ancient` with the heuristic. It put no
  simulated man on another lineage, and reached the exact node for at most 12 of 80.

```bash
yallhap classify I2457.chrY.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --ancient --bayesian -o result.json
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --bayesian --min-depth 1 -o result.json
```

## How the modes compared on AADR v66.p1

Against AADR's labels for 10,993 men (1240K capture; labels from whole BAMs):

| Flags | Reached the deepest node the data could show | Left the label's lineage |
|------|---:|---:|
| `--bayesian` | 69.7% | 2.3% |
| `--ancient --bayesian` | 63.8% | 1.7% |
| none (heuristic) | 44.7% | 1.3% |
| `--ancient` | 44.3% | 1.1% |

Every configuration ran with `--min-depth 1`. The first column scores against the deepest
node on the label's path where the man has a called site; the second against the label.
With `--ancient` both engines reached that node less often and left the label's lineage less
often, but this can't settle whether it helps: the
deepest node can depend on sites `--ancient` sets aside on purpose, and the labels came
from a tool that doesn't filter damage.
The Bayesian engine calls deeper; the heuristic leaves the label's lineage less often.
Pick by which error matters more for the question. The heuristic leaves the lineage
more often when under about 4% of chrY sites are called (2.9-5.6% of those men, against
0.6-1.9% above). The Bayesian engine leaves it at every share: 1.6-4.1% with `--bayesian`,
1.0-3.8% with `--ancient --bayesian`.

## Damage rescaling

`--damage-rescale moderate` (or `aggressive`) lowers the genotype quality of calls that
could be damage, derived or ancestral (a T at a C>T site or at a T>C site), so weak ones fall below `--min-quality`. It does nothing unless
`--min-quality` is above 0, and `--ancient` sets that to 0, so give both. It needs
genotype qualities (GQ): on a BAM, or a VCF without GQ, it does nothing:

```bash
yallhap classify ancient.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --ancient --min-quality 20 --damage-rescale moderate -o result.json
```

## Caveats

- Most AADR releases and 1000 Genomes Phase 3 are GRCh37: use `-s
  data/ybrowse_snps_grch37.csv -r grch37`.
- Convert an EIGENSTRAT dataset to VCF first, with the repository's
  `scripts/eigenstrat_to_vcf.py`.
- For an ancient BAM, see [bam](bam.md); `--ancient` works the same, but
  `--min-quality` and `--damage-rescale` have no effect there.
- Bayesian posteriors on sparse ancient data can be over-confident; read them alongside
  `snp_stats` ([reading-output](reading-output.md)).
