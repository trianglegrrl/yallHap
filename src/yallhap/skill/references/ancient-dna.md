# Ancient DNA

Post-mortem damage (deamination) reads as C>T and G>A, which can fake a derived allele.
yallHap handles it in three ways, which combine.

| Mode | Flags | What it does |
|------|-------|--------------|
| Bayesian ancient | `--ancient --bayesian` | Models damage in the likelihood: a call deamination could have produced counts for less, at `--damage-rate` (0.1) |
| Heuristic ancient | `--ancient` | Sets aside every call deamination could have produced, and allows `--max-tolerance` (3) ancestral calls on the called path |
| Transversions only | add `--transversions-only` | Ignores every transition, about 60% of markers, in either engine |

`--ancient` also lowers `--min-depth` to 1 and `--min-quality` to 0, since most ancient
samples have one to three reads per site. Values you give explicitly stay.

## Which to use

- **Genotype calls like the AADR's 1240K VCFs:** `--bayesian --min-depth 1`. On AADR
  this reached the deepest node the data could show most often (below), and adding
  `--ancient` lowered that for both engines. The benchmark doesn't show whether those
  calls still carry damage.
- **Calls known to carry damage**, such as a BAM of reads from libraries without UDG
  treatment: add `--ancient`. No benchmark here tests this case.

```bash
yallhap classify I2457.chrY.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --bayesian --min-depth 1 -o result.json
yallhap classify ancient.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --ancient --bayesian -o result.json
```

## How the modes compared on AADR v66.p1

Against AADR's labels for 10,993 men (1240K capture; labels from whole BAMs):

| Flags | Reached the deepest node the data could show | Left the label's lineage |
|------|---:|---:|
| `--bayesian` | 69.8% | 2.7% |
| `--ancient --bayesian` | 62.2% | 4.1% |
| none (heuristic) | 32.1% | 0.8% |
| `--ancient` | 22.3% | 0.6% |

Every configuration ran with `--min-depth 1`. The first column scores against the deepest
node on the label's path where the man has a called site; the second against the label.
The Bayesian engine calls deeper; the heuristic leaves the label's lineage less often.
Pick by which error matters more for the question. The heuristic leaves the lineage
mostly when under about 4% of chrY sites are called (2.5-5.6% of those men, under 1%
above). The Bayesian engine leaves it at every share: 1.8-6.3% with `--bayesian`,
2.9-7.5% with `--ancient --bayesian`.

## Damage rescaling

`--damage-rescale moderate` (or `aggressive`) lowers the genotype quality of calls that
could be damage, so weak ones fall below `--min-quality`. It does nothing unless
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
