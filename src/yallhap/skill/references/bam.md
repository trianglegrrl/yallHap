# BAM input

`classify` reads an indexed BAM directly: it piles up the reads at the tree's SNP
positions, so you skip variant calling. That suits low-coverage and ancient samples,
where a variant caller drops most sites. `batch` reads VCFs only.

```bash
yallhap classify sample.bam -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -r grch38 --min-base-quality 20 --min-mapping-quality 20 -o result.json
```

- The BAM needs a `.bai` index (`samtools index sample.bam`).
- `-r` and `-s` must match the build the BAM was aligned to. yallHap reads the chrY
  length from the `@SQ` lines and fails with exit 11 when it is another supported build's.
- yallHap treats a file as a BAM by its `.bam` extension. It doesn't read CRAM.
- The sample name is the `SM` tag of the first read group, or the file name without
  `.bam` when there is none; `--sample` is ignored.
- `--min-depth` counts the reads at each site that show one of the tree's two alleles;
  reads with a third base don't count. Left to its default, a site needs 3 reads in a
  well-covered BAM (at least half of the tree's sites with any read have 10 or more) and
  10 in any other. Lower it for low coverage, or use `--ancient`, which sets it to 1;
  `--min-depth 10` gives the rule of 2.3.
- `--min-base-quality` and `--min-mapping-quality` (both 20) filter the reads counted.
- A pileup has no genotype quality, so `--min-quality` and `--damage-rescale` do nothing
  on a BAM.
- A site where no read shows either allele, or both show equally, is a no-call, not
  ancestral.
