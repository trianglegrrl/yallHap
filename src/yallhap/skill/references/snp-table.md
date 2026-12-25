# yallhap snp-table

Write the table of the tree's SNPs from a YBrowse SNP database, where a pipeline wants it.

`classify` and `batch` read only the rows of `-s` for the SNPs the tree names, from a
table. By default they keep it beside `-s` and write it on their first run. A pipeline
that stages inputs read-only makes it once with this command and passes it with
`--snp-table`, together with the same `-t` and `-s`.

## Synopsis

```bash
yallhap snp-table -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv -o grch38.snp-table.csv
yallhap classify sample.vcf.gz -t data/yfull_tree.json -s data/ybrowse_snps_grch38.csv \
    --snp-table grch38.snp-table.csv -r grch38
```

## Arguments and options

| Option | Default | Meaning |
|--------|---------|---------|
| `-t`, `--tree` | required | The YFull tree JSON |
| `-s`, `--snp-db` | required | The YBrowse SNP CSV |
| `-o`, `--output` | required | Where to write the table |

It prints the table's path, row count and the sha256 of its rows, of the SNP database
and of the tree.

## Caveats

- A table is used only with the tree, SNP database and yallHap version that made it.
  With any other, `--snp-table` rebuilds it, so it must then be writable.
- Reading a current table needs no write access.
- `-s` is still required with `--snp-table`: results record the SNP database's sha256,
  never the table's.
- A file lifted with an unpublished chain, a simple-format CSV and a tree that names no
  SNPs are refused (exit 11), as is a table path that can't be written.
