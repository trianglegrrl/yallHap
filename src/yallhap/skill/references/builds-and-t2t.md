# Reference builds and T2T

Pass the SNP database and `-r` that match the build the input was aligned to.

| Input aligned to | `-s` | `-r` | chrY length |
|------------------|------|------|------------:|
| GRCh37 / hg19 | `data/ybrowse_snps_grch37.csv` | `grch37` | 59,373,566 |
| GRCh38 / hg38 | `data/ybrowse_snps_grch38.csv` | `grch38` | 57,227,415 |
| T2T-CHM13v2 | `data/ybrowse_snps_t2t.csv` | `t2t` | 62,460,029 |

## Finding the build

Read the chrY length from the header:

```
bcftools view -h sample.vcf.gz | grep -i 'contig=<ID=\(chr\)\?Y,'
samtools view -H sample.bam | grep -P 'SN:(chr)?Y\t'
```

yallHap reads the Y contig named `chrY`, `Y`, `chry`, `y` or `24`, from a VCF header or
a BAM's `@SQ` lines. When its length equals another supported build's, yallHap fails with
exit 11, naming the build to use. Any other length, or none, passes unchecked: a wrong
build then gives `NA` or a shallow call. Then classify with both `grch37` and `grch38`: the matching build gives derived
calls along a path, and the other gives `NA` with `path_derived` near 0.

Common sources: 1000 Genomes Phase 3 and the AADR are GRCh37; gnomAD v3 and most recent
studies are GRCh38.

## T2T-CHM13v2

```bash
yallhap download --data-dir data/ --t2t
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_t2t.csv -r t2t -o result.json
```

`download --t2t` builds `ybrowse_snps_t2t.csv` once, by lifting the GRCh38 file with the
T2T consortium's chain. `ybrowse_snps_grch38.csv` with `-r t2t` also works, but lifts at
every run and needs the chains in `--data-dir`.
