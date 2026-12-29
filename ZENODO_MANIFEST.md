# yallHap Validation Record

**Version:** v6
**Archive:** `yallhap-validation-v6.tar.gz`, with `yallhap-validation-v6.sha256`
**DOI:** [10.5281/zenodo.25765190](https://doi.org/10.5281/zenodo.25765190)
**All versions:** [10.5281/zenodo.24760578](https://doi.org/10.5281/zenodo.24760578)
**Previous version:** v5, [10.5281/zenodo.24760579](https://doi.org/10.5281/zenodo.24760579)

The results of yallHap's concordance runs, the tables rendered from them, and the scripts
that made them, as they are in yallHap 2.3.1. Build it with:

```bash
python scripts/prep_for_zenodo.py --output-dir dist/
```

The archive is the same, byte for byte, whenever it is built from the same files.
`BUNDLE.json` inside it lists every file with its sha256 and size, and names the yallHap
version it was built from.

## What changed from v5

v5 was built from commit cbb3fb2 (yallHap 2.0.0) and held the results published with
that release. The copy of this file inside the v5 archive, and its copies of
`VALIDATION_TESTING.md` and `CITATION.cff`, give the DOI as 10.5281/zenodo.24760528. That
DOI was reserved on a draft that was never published and does not resolve; v5's DOI is
the one above.

v6 differs from v5 in these ways:

- The concordance results and tables are from yallHap 2.3.0, which re-ran all four
  datasets. The CHANGELOG has what changed in the calls between 2.0.0 and 2.3.0.
- `results/aadr_v66p1/reliability.json` is new. It holds the counts, over all 10,993 men,
  behind the AADR page's table of agreement by reported posterior.
- The down-sampling, simulation and timing results are included, with their scripts.

## What changed from v4

v4 and earlier are withdrawn. They held:

- results from runners that scored a call as correct when its first letter matched the
  label, and a prior comparison that compared the uniform prior with itself;
- T2T chain files in the wrong direction;
- a copy of YBrowse's SNP database, which states no licence;
- a manifest naming scripts that were never in the repository.

Since v5 the record holds no genotype or reference data. The inputs are public and listed
below with their sources. The separate reference bundle (`2026.10`,
[10.5281/zenodo.23737214](https://doi.org/10.5281/zenodo.23737214)) pins the YFull tree,
ISOGG lists and chains. It lists YBrowse's SNP files by checksum only, and YBrowse serves
only its current file, so the SNP file a result used can't be fetched again; each
result's page names it with its sha256.

## Contents

The archive holds every file under `results/` and `docs/validation/` of the repository at
the commit it is built from, the scripts below and the documents below.

### Concordance results

One directory per dataset: `1kg_phase3`, `aadr_v66p1`, `gnomad_v312_1kg`,
`gnomad_v312_hgdp`.

| File | Description |
|------|-------------|
| `results/<dataset>/calls.tsv` | One row per man: label, call density, and each configuration's call, relation to the label, depth difference and posterior. The AADR file leaves out 18 rows (below) |
| `results/<dataset>/summary.json` | Counts, Wilson intervals and McNemar tests, with the yallHap version, git commit, reference file hashes, arguments and exclusions of the run |
| `results/<dataset>/summary_attainable.json` | The same calls scored against the deepest node the man's data can show |
| `results/aadr_v66p1/reliability.json` | Counts of men, exact calls and calls on another lineage by reported posterior, from the full AADR run, with that run's commit and the sha256 of its `calls.tsv` |
| `docs/validation/<dataset>.md` | The published tables, rendered from the two summaries and, for the last table, from `calls.tsv` or `reliability.json` |
| `docs/validation/README.md` | The headline table and what the numbers measure |

All four datasets were run with yallHap 2.3.0 at commit cc603d1b4492; each `summary.json`
records the version and the commit.

`results/aadr_v66p1/calls.tsv` has 10,975 rows, 18 fewer than the 10,993 men its
summaries count. The 18 rows left out are of samples of individuals who were left out of
the project's ancient-read test for consent concerns. Nothing was rescored: the
summaries and tables still count these men (`VALIDATION_TESTING.md`, Reproducing the
concordance results).

### Other results

| File | Description |
|------|-------------|
| `results/downsample_agreement/calls.tsv`, `results/downsample_agreement/summary.json` | gnomAD men's calls on down-sampled sites, scored against the same man's full-coverage call (yallHap 2.3.0, the same commit) |
| `docs/validation/downsample_agreement.md` | The tables rendered from that summary |
| `results/sim_tier_batch.json`, `results/sim_tier_grid.json`, `results/sim_tier_golden.tsv` | The simulation tier's current records: its gates, its grid of conditions and its golden calls. Each JSON names the commit it was run at |
| `results/simulation/` | Earlier simulation records that the documents and the CHANGELOG quote: 2.2.0's tier records, two sweeps, the record of each change to the golden calls, checks made during development, and the measurements behind the heuristic's walk (`results/simulation/g11_prototype/README.md`). Most name the commit they were run at |
| `docs/validation/simulation.md` | The simulation tables |
| `results/perf/popmix-fast-c3-highcpu-44.json` | Run times and peak memory on one machine, taken at 2.2.0; the baseline that later timings are compared with |

### Scripts

| File | Description |
|------|-------------|
| `scripts/download_1kg_validation.py` | Download the 1000 Genomes Phase 3 chrY VCF and panel |
| `scripts/download_gnomad_highcov.py` | Download the gnomAD v3.1.2 HGDP/1KG chrY VCF |
| `scripts/eigenstrat_to_vcf.py` | Write AADR's chrY genotypes as a haploid VCF |
| `scripts/lift_vcf_grch37.py` | Lift a GRCh38 chrY VCF to GRCh37 (for labelling the HGDP men with yhaplo) |
| `scripts/validate_concordance.py` | Classify every man with the seven configurations and score the calls against the labels |
| `scripts/score_attainable.py` | Re-score the calls against the attainable node |
| `scripts/render_validation.py` | Render the tables from the summaries; `--freeze-reliability` writes `reliability.json` |
| `scripts/rerun_validation.sh` | Re-run the four datasets and list the calls that changed |
| `scripts/downsample_agreement.py`, `scripts/downsample_agreement.sh` | The down-sampling test and the job that ran it |
| `scripts/simulate_calls.py` | Simulate men of known haplogroup and classify them |
| `scripts/sim_tier.py` | The simulation tier: gates, grid and golden calls |
| `scripts/branch_test_sweep.py`, `scripts/g11_measure.py` | The sweeps recorded under `results/simulation/` |
| `scripts/perf_record.py` | Time the commands and record peak memory |
| `scripts/prep_for_zenodo.py` | Build this archive |

The scripts import the `yallhap` package, which is not in the archive: install the
version a result names.

### Documents

`VALIDATION_TESTING.md` (method, and the commands that reproduce each run),
`REFERENCE_DATA.md` (reference files, bundles, and how the HGDP men were labelled),
`CHANGELOG.md`, `CITATION.cff`, `LICENSE`.

## Inputs (not included)

| Input | Source |
|-------|--------|
| 1000 Genomes Phase 3 chrY (GRCh37) | https://www.internationalgenome.org/; labels: yhaplo's calls for the 1000Y men (Poznik et al. 2016, doi:10.1038/ng.3559) |
| AADR v66.p1 1240K | doi:10.7910/DVN/FFIDCW (the `.geno`, `.snp`, `.ind` and `.anno` files, downloaded from Dataverse) |
| gnomAD v3.1.2 HGDP/1KG chrY (GRCh38) | https://gnomad.broadinstitute.org/downloads |
| YFull tree, ISOGG lists, chains | reference bundle `2026.10`: `yallhap download --bundle 2026.10` |
| YBrowse SNPs | https://ybrowse.org/gbrowse2/gff/ (`download --bundle` fetches whatever YBrowse serves that day; each page names the file its results used, by sha256) |

## Uploading

1. The DOI above is reserved on the new-version draft of the validation record
   (**Get a DOI now**), so that this file, `VALIDATION_TESTING.md` and `CITATION.cff`
   carry it inside the archive. It resolves once that draft is published. Publish that
   draft and no other: a DOI reserved on a draft that is then discarded is lost.
2. Merge the release into `main`. Start the CI workflow by hand on the merge commit and
   see its macOS jobs pass.
3. Build the archive from that commit and check it:
   `shasum -a 256 -c yallhap-validation-v6.sha256`.
4. In the draft, remove the v5 files; upload the archive, the `.sha256` file and this
   manifest.
5. Metadata: type Dataset; version `v6`; licence CC-BY-4.0; related identifiers: the
   yallHap repository (is supplement to), the reference bundle DOI above (requires), and
   the preprint (is cited by).
6. In the description, say what v6 changes from v5 (the section above), then publish.
7. Then tag that same commit and push the tag, which publishes the package to PyPI. The
   README there cites the DOI above, so the record is published first.

## License

| Component | License |
|-----------|---------|
| **yallHap software** | MIT (releases up to 1.0.1: PolyForm Noncommercial 1.0.0) |
| **Results and tables** | CC-BY-4.0 |
| **Input data** | Not included; see each provider's terms |

## Citation

Cite the yallHap paper, this record's DOI, and the sources of the inputs.
