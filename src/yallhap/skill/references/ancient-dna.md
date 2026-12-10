# Ancient DNA

Post-mortem damage (deamination) reads as C>T and G>A, which can fake a derived allele.
yallHap has three ways to handle it, which can be combined.

| Mode | Flags | What it does |
|------|-------|--------------|
| Bayesian ancient (recommended) | `--ancient --bayesian` | Damage is in the likelihood: a call deamination could have produced counts for less, at `--damage-rate` (0.1) |
| Heuristic ancient | `--ancient` | Sets aside every call deamination could have produced, and allows `--max-tolerance` (3) ancestral calls on the called path |
| Transversions only | add `--transversions-only` | Ignores every transition, about 60% of markers, in either engine |

`--ancient` also lowers `--min-depth` to 1 and `--min-quality` to 0, since most ancient
samples have one to three reads per site. Values given explicitly are kept.

```bash
yallhap classify ancient.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --ancient --bayesian -o result.json
```

## How the modes compared on AADR v66.p1

Against AADR's labels for 10,993 men (1240K capture; labels from whole BAMs):

| Mode | Reached the deepest node the data could show | Left the label's lineage |
|------|---:|---:|
| `--ancient --bayesian` | 62.2% | 4.1% |
| `--ancient` | 22.3% | 0.6% |

So the Bayesian mode calls deeper, and the heuristic is more conservative. Pick by which
error matters more for the question. Below about 4% of chrY sites called, both engines
leave the label's lineage more often (2-8% of men).

## Damage rescaling

`--damage-rescale moderate` (or `aggressive`) lowers the genotype quality of calls that
could be damage, so weak ones fall below `--min-quality`. It does nothing unless
`--min-quality` is above 0, and `--ancient` sets that to 0, so give both:

```bash
yallhap classify ancient.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch37.csv -r grch37 --ancient --min-quality 20 --damage-rescale moderate -o result.json
```

## Caveats

- Most AADR releases and 1000 Genomes Phase 3 are GRCh37: use `-s
  data/ybrowse_snps_grch37.csv -r grch37`.
- An EIGENSTRAT dataset must be converted to VCF first; the repository's
  `scripts/eigenstrat_to_vcf.py` does it.
- For an ancient BAM, see [bam](bam.md); `--ancient` works the same.
- Bayesian posteriors on sparse ancient data can be over-confident; read them with
  `snp_stats` ([reading-output](reading-output.md)).
