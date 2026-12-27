# yallHap

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/trianglegrrl/yallHap/blob/main/LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11+-blue.svg)](https://www.python.org/downloads/)

yallHap calls Y-chromosome haplogroups on the YFull tree (about 70,000 haplogroups) from
a VCF or a BAM. It handles modern and ancient DNA, on GRCh37, GRCh38 or T2T-CHM13v2,
with a fast heuristic or a Bayesian engine that gives posteriors. Each result names the
tree release and the checksums of the reference files behind it.

yallHap is one of three tools built for pipelines and AI agents: yallHap calls
Y-chromosome haplogroups, [eveHap](https://github.com/trianglegrrl/eveHap) calls mtDNA
haplogroups, and [popmix](https://github.com/trianglegrrl/popmix) runs population-genetics
analyses such as f-statistics, qpAdm and PCA. Each runs from the command line or from
Python. Each also ships a skill that tells an agent such as Claude Code which command
answers which question. Each tool's test suite runs the skill's examples and checks its
option tables against the command line, so the skill matches the installed version.

## What it does

| Question | Command |
|----------|---------|
| Which haplogroup is this sample? | `yallhap classify` on a VCF or BAM |
| Which haplogroup is each of these files? | `yallhap batch`, one TSV row per file |
| Every sample of one multi-sample VCF | `yallhap batch --all-samples`, or `classify_batch()` in Python |
| An ancient sample | `classify --ancient --bayesian`, or `--bayesian --min-depth 1` for UDG-treated libraries |
| The ISOGG name as well | `classify --isogg` |
| Reference files from a published bundle | `yallhap download --bundle 2026.10` |

Results come as JSON or TSV, and the exit code says how the run ended: 0 for a call, 1
for no call, 2 for a bad option or a path that doesn't exist, 11 for invalid input such
as the wrong build. Nextflow and Snakemake workflows are in [pipelines/](https://github.com/trianglegrrl/yallHap/tree/main/pipelines/).

## Install

```bash
pip install yallhap
```

or `conda install -c bioconda yallhap`. Each bioconda release is also built as a
container image, `quay.io/biocontainers/yallhap:<version>--<build>`
([tags](https://quay.io/repository/biocontainers/yallhap?tab=tags)).

## A quick look

Download the YFull tree and the YBrowse SNP databases (about 1 GB), then classify a
sample. Use the SNP database and `-r` that match the build the sample was aligned to;
1000 Genomes Phase 3 is GRCh37:

```bash
yallhap download --data-dir data/
yallhap classify HG00096.chrY.vcf.gz \
    --tree data/yfull_tree.json \
    --snp-db data/ybrowse_snps_grch37.csv \
    --reference grch37 \
    --output result.json
```

For HG00096 the heuristic calls R-CTS5356, six levels below yhaplo's label for him.
`result.json` gives the call, a `confidence` and its `confidence_type`, the counts of
derived, ancestral and missing sites behind the call, and the reference files used.
A `support_score` measures how consistent the calls are, not the chance the call is
right, so read it with the site counts. [docs/output.md](https://github.com/trianglegrrl/yallHap/blob/main/docs/output.md) explains
every field.

A gVCF with `<NON_REF>` or `<*>` alternates, as GATK HaplotypeCaller `-ERC` writes it, gets
no call: yallHap drops records whose alternate is not one base. For a GATK gVCF, genotype it
first with GATK GenotypeGVCFs and `--include-non-variant-sites`, then classify the result;
without that option, sites where the sample matches the reference are left out and counted
as missing. Those sites can be derived evidence as well as ancestral, and on GRCh38 (mostly an
R1b man) the derived part is the bigger loss for R1b men. We have not tested GATK's output;
A later release should fix this.

## How much to trust it

yallHap's calls were compared with haplogroup labels for three datasets. The labels come
from other tools, so these numbers measure agreement with those tools, not accuracy
against an independent truth. A call that sits above or below the label on the same
lineage counts as on the label's lineage.

| Dataset | Men | Configuration | Exact | Exact, attainable node | On the label's lineage | Other lineage |
|---|---:|---|---:|---:|---:|---:|
| 1000 Genomes Phase 3 (labels: yhaplo) | 1,201 | Heuristic | 13.9% | 13.9% | 99.9% | 0.1% |
| | | Bayesian | 13.6% | 13.6% | 99.9% | 0.1% |
| AADR v66.p1 1240K (labels: AADR) | 10,993 | Heuristic | 28.5% | 44.7% | 98.1% | 1.3% |
| | | Bayesian | 36.5% | 69.7% | 97.4% | 2.3% |
| | | Heuristic, ancient | 26.9% | 44.3% | 97.2% | 1.1% |
| | | Bayesian, ancient | 33.1% | 63.8% | 98.0% | 1.7% |
| gnomAD v3.1.2 ~30x, 1000 Genomes men (labels: yhaplo) | 1,199 | Heuristic | 11.2% | 11.3% | 99.9% | 0.1% |
| | | Bayesian | 9.1% | 9.2% | 99.9% | 0.1% |
| gnomAD v3.1.2 ~30x, HGDP men (labels: yhaplo, same genotypes) | 543 | Heuristic | 2.6% | 2.6% | 99.8% | 0.2% |
| | | Bayesian | 2.9% | 2.9% | 99.8% | 0.2% |

Both engines stay on the labels' lineage for nearly every modern sample, and usually call
deeper than yhaplo. On AADR's ancient genotype calls the Bayesian engine reaches the
deepest node the data can show far more often, but leaves the label's lineage more often,
and `--ancient` lowers how often both engines reach it. With `--bayesian` it also
leaves the label's lineage less often (1.7% of men against 2.3%). Since 2.0.0 the heuristic reaches
exact matches more often on AADR (22.3% to 28.5%), and also leaves the label's lineage
(0.8% to 1.3%) and gives no call (0.2% to 0.7%) more often; heuristic `--ancient` went from
0.6% to 1.1% and 0.4% to 1.7%. The walk down the tree causes most of the new
wrong-lineage calls and the evidence floor the new no-calls; the CHANGELOG has the
figures. For 4,219 of the
AADR men, the 1240K sites cannot reach the label; "attainable node" scores against the
deepest node each man's data can show. [docs/validation/](https://github.com/trianglegrrl/yallHap/tree/main/docs/validation/) has the
full tables with 95% intervals and paired tests, and
[VALIDATION_TESTING.md](https://github.com/trianglegrrl/yallHap/blob/main/VALIDATION_TESTING.md) has the commands that produce them.

Two caveats. Bayesian posteriors are not calibrated and can be over-confident on sparse
data. The heuristic leaves the label's lineage more often when under about 4% of chrY sites
are called (2.9-5.6% of those men on AADR, against 0.6-1.9% above); the Bayesian engine
leaves it at every share (1.0-4.1%).

## Documentation

- [The guide](https://github.com/trianglegrrl/yallHap/blob/main/docs/guide.md): reference data, VCF and BAM input, reference builds,
  ancient DNA, the Bayesian engine and pipelines
- [Output](https://github.com/trianglegrrl/yallHap/blob/main/docs/output.md): the JSON and TSV fields, exit codes and scores
- [Python API](https://github.com/trianglegrrl/yallHap/blob/main/docs/python-api.md)
- [Command reference](https://github.com/trianglegrrl/yallHap/blob/main/docs/cli.md), generated from `--help`
- [Reference data](https://github.com/trianglegrrl/yallHap/blob/main/REFERENCE_DATA.md): where each file comes from and how it is built

## Agent skill

yallHap ships a skill for Claude Code and other agents
([src/yallhap/skill/](https://github.com/trianglegrrl/yallHap/tree/main/src/yallhap/skill/)): which command answers which question,
which SNP database and flags fit the sample, every option with its default, how to read
a call, and what each error means. The test suite runs its commands and Python examples
and checks its option tables and defaults against the command line.

```bash
yallhap install-skill          # into ~/.claude/skills/yallhap
yallhap install-skill --force  # after upgrading yallHap
```

## Building from source

```bash
git clone https://github.com/trianglegrrl/yallHap.git
cd yallHap
pip install -e ".[dev]"
pytest tests/
```

`pytest` runs the fast tier only. Tests that need the full reference data carry the `vm` or
`release` marker and are left out; see "Test tiers" in
[VALIDATION_TESTING.md](https://github.com/trianglegrrl/yallHap/blob/main/VALIDATION_TESTING.md).

CI also runs `black`, `ruff` and `mypy`. After changing a command or option, regenerate
`docs/cli.md` with `python scripts/render_cli_reference.py`.

## Citation

Cite the version you used ([CITATION.cff](https://github.com/trianglegrrl/yallHap/blob/main/CITATION.cff) has the details), and report
the `tree_version` and reference bundle your results name:

```bibtex
@software{yallhap,
  author = {Hardie, Alaina},
  title = {yallHap: Modern, pipeline-friendly Y-chromosome haplogroup inference},
  version = {2.3.0},
  year = {2026},
  url = {https://github.com/trianglegrrl/yallhap}
}
```

The validation record is [10.5281/zenodo.24760579](https://doi.org/10.5281/zenodo.24760579).
The calls, summaries and scripts behind the 2.3.0 paper are a separate record, [10.5281/zenodo.25684720](https://doi.org/10.5281/zenodo.25684720).

## License

MIT; see [LICENSE](https://github.com/trianglegrrl/yallHap/blob/main/LICENSE). It covers the code and the Nextflow and Snakemake
workflows.

Versions up to 1.0.1 were released under the PolyForm Noncommercial License 1.0.0, and
that licence still applies to those releases. The reference data yallHap downloads
(YFull, YBrowse, ISOGG) is not part of yallHap and keeps its own terms.

## Acknowledgments

YFull maintains the Y-chromosome tree and YBrowse the SNP database. Yleaf and pathPhynder
inspired the method, and the 1000 Genomes Project and the AADR provided validation data.
