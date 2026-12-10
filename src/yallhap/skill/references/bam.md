# BAM input

`classify` reads an indexed BAM directly: it piles up the reads at the tree's SNP
positions, so no variant calling is needed. That suits low-coverage and ancient samples,
where a variant caller drops most sites. `batch` reads VCFs only.

```bash
yallhap classify sample.bam -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -r grch38 --min-base-quality 20 --min-mapping-quality 20 -o result.json
```

- The BAM needs a `.bai` index (`samtools index sample.bam`).
- `-r` and `-s` must match the build the BAM was aligned to; a chrY of another build's
  length fails with exit 11.
- The sample name comes from the BAM's read groups; `--sample` is ignored.
- `--min-depth` (default 10) counts the reads at each site. Lower it for low coverage, or
  use `--ancient`, which sets it to 1.
- `--min-base-quality` and `--min-mapping-quality` (both 20) filter the reads counted.
- A site where no read shows either allele, or both show equally, is a no-call, not
  ancestral.
