# yallhap download and yallhap bundle create

`download` fetches the reference data `classify` and `batch` need. `bundle create` writes
a checksummed manifest that pins the tree, ISOGG lists and chains, and lists YBrowse's SNP
files by checksum only: others get the same tree, lists and chains, and whatever SNP file
YBrowse serves that day.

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
| `liftover/grch38-chm13v2.chain`, `liftover/hg19-chm13v2.chain` | With `--t2t`: the T2T consortium's chains |
| `ybrowse_snps_t2t.csv` | With `--t2t`: the SNPs lifted to T2T-CHM13v2 |
| `BUNDLE.json` | With `--bundle`: the bundle's manifest, which results check their files against |

## Examples

A published bundle, for the same tree, ISOGG lists and chains on every machine:

```bash
yallhap download --data-dir data/ --bundle 2026.10
```

The bundle lists the YBrowse SNP files by checksum only, so `download` fetches them from
YBrowse and rebuilds the lifted ones. YBrowse updates daily; when a file no longer matches,
`download` prints a note and results made with it name no bundle. Check
`reference_data.bundle` in a result: `null` means the files weren't all the bundle's.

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

- `download` needs the network and about 1 GB of disk. It skips existing files unless
  given `--force`. It exits 1 when a fetch fails.
- When citing a result, report the `tree_version` and bundle it names.
