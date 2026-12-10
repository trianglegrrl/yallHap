# ISOGG names

yallHap calls on the YFull tree, whose names look like `R-L21`. `--isogg` adds the ISOGG
name for the same lineage, such as `R1b1a1b1a1a2c1`.

```bash
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv --isogg -o result.json
```

- `yallhap download` fetches the ISOGG list; `classify` looks for it in `--data-dir` (default `./data`,
  or `YALLHAP_DATA`). `--isogg-db FILE` names another list in pathPhynder format.
- If the list is missing, `classify` warns and writes the ISOGG fields as `null`; it
  does not fail. They are also `null` for an `NA` call.
- `isogg_status` is `mapped`, `approximate` (ISOGG itself places that name
  approximately) or `unmapped` (no ISOGG name on the lineage).
- `batch` has no `--isogg`.
