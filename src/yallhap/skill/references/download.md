# yallhap download and yallhap bundle create

`download` fetches the reference data `classify` and `batch` need. `bundle create` writes
a checksummed manifest so others can fetch the same files.

## Synopsis

```bash
yallhap download --data-dir data/
```

## Arguments and options: download

| Option | Default | Meaning |
|--------|---------|---------|
| `-o`, `--data-dir`, `--output-dir` | ./data | Directory to download into; also `YALLHAP_DATA` |
| `--t2t` | off | Also fetch the T2T chains and build `ybrowse_snps_t2t.csv` |
| `--yfull-release` | the current release | A YFull release such as 14.06.0 |
| `--bundle` | none | Fetch and verify a reference bundle: a name such as 2026.10, a manifest file or an https:// URL |
| `-f`, `--force` | off | Download again even if the files exist |

## What it writes

| File | What |
|------|------|
| `yfull_tree.json` | The YFull tree (~15 MB); its release goes in `yfull_tree.version` |
| `ybrowse_snps_grch38.csv` | YBrowse SNP positions, GRCh38 (~450 MB) |
| `ybrowse_snps_grch37.csv` | The same SNPs lifted to GRCh37 (~500 MB) |
| `liftover/hg38ToHg19.over.chain.gz` | The UCSC chain used for that lift |
| `isogg_snps_grch37.txt`, `isogg_snps_grch38.txt` | ISOGG SNP lists, for `--isogg` |
| `MANIFEST.json` | Source, size and sha256 of each file |

## Examples

Pinned data, the same on every machine (YFull and YBrowse change continuously):

```bash
yallhap download --data-dir data/ --bundle 2026.10
```

T2T as well:

```bash
yallhap download --data-dir data/ --t2t
```

## Arguments and options: bundle create

| Option | Default | Meaning |
|--------|---------|---------|
| `--data-dir` | ./data | The downloaded files to list; also `YALLHAP_DATA` |
| `--name` | required | Bundle name, such as 2026.10 |
| `--base-url` | required | https:// URL of a mirror that will serve the files; repeatable |

## Caveats

- `download` needs the network and about 1 GB of disk. Existing files are skipped unless
  `--force` is given.
- Report the `tree_version` and bundle a result names when citing it.
