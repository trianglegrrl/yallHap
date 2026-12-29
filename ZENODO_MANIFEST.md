# yallHap Validation Record

**Version:** v5
**Archive:** `yallhap-validation-v5.tar.gz`, with `yallhap-validation-v5.sha256`
**DOI:** [10.5281/zenodo.24760579](https://doi.org/10.5281/zenodo.24760579)
**All versions:** [10.5281/zenodo.24760578](https://doi.org/10.5281/zenodo.24760578)

The copy of this file inside the published archive, and the archive's copies of
`VALIDATION_TESTING.md` and `CITATION.cff`, give the DOI as 10.5281/zenodo.24760528. That
DOI was reserved on a draft that was never published and does not resolve; the DOI above
is the record's. Nothing else in the archive differs from this repository at the commit
it was built from.

The results of yallHap's concordance runs, the tables rendered from them, and the scripts
that made them. Build it with:

```bash
python scripts/prep_for_zenodo.py --output-dir dist/
```

The archive is the same, byte for byte, whenever it is built from the same files.
`BUNDLE.json` inside it lists every file with its sha256 and size.

## What changed from v4

v4 and earlier are withdrawn. They held:

- results from runners that scored a call as correct when its first letter matched the
  label, and a prior comparison that compared the uniform prior with itself;
- T2T chain files in the wrong direction;
- a copy of YBrowse's SNP database, which states no licence;
- a manifest naming scripts that were never in the repository.

v5 holds no genotype or reference data. The inputs are public and listed below with
their sources. The separate reference bundle (`2026.10`,
[10.5281/zenodo.23737214](https://doi.org/10.5281/zenodo.23737214)) pins the YFull tree,
ISOGG lists and chains. It lists YBrowse's SNP files by checksum only, and YBrowse serves
only its current file, so the SNP file a result used can't be fetched again; each
result's page names it with its sha256.

## Contents

### Results

One directory per dataset: `1kg_phase3`, `aadr_v66p1`, `gnomad_v312_1kg`,
`gnomad_v312_hgdp`.

| File | Description |
|------|-------------|
| `results/<dataset>/calls.tsv` | One row per man: label, call density, and each configuration's call, relation to the label, depth difference and posterior. `aadr_v66p1` leaves out 16 of the 10,993 men its summaries count (`VALIDATION_TESTING.md`, Reproducing the concordance results) |
| `results/<dataset>/summary.json` | Counts, Wilson intervals and McNemar tests, with the yallHap version, git commit, reference file hashes, arguments and exclusions of the run |
| `results/<dataset>/summary_attainable.json` | The same calls scored against the deepest node the man's data can show |
| `results/aadr_v66p1/reliability.json` | The counts behind that dataset's table of agreement by reported posterior, with the row count, sha256 and commit of the `calls.tsv` they were counted from |
| `docs/validation/<dataset>.md` | The published tables, rendered from the two summaries; the table of agreement by reported posterior is counted from `calls.tsv`, or read from `reliability.json` where the dataset has one |

Each summary records the commit it was made from. `aadr_v66p1` is from yallHap 2.0.0. The
other three are from the development branch a month earlier; the one change to calls
since then turns a Bayesian call with no derived site into a no-call, and those datasets
have no such call. Re-running `1kg_phase3` at 2.0.0 gave the same call for every man.

### Scripts

| File | Description |
|------|-------------|
| `scripts/download_1kg_validation.py` | Download the 1000 Genomes Phase 3 chrY VCF and panel |
| `scripts/download_gnomad_highcov.py` | Download the gnomAD v3.1.2 HGDP/1KG chrY VCF |
| `scripts/eigenstrat_to_vcf.py` | Write AADR's chrY genotypes as a haploid VCF |
| `scripts/lift_vcf_grch37.py` | Lift a GRCh38 chrY VCF to GRCh37 (for labelling the HGDP men with yhaplo) |
| `scripts/validate_concordance.py` | Classify every man with the seven configurations and score the calls against the labels |
| `scripts/score_attainable.py` | Re-score the calls against the attainable node |
| `scripts/render_validation.py` | Render the tables from the summaries |
| `scripts/prep_for_zenodo.py` | Build this archive |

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

1. Build the archive and check it: `shasum -a 256 -c yallhap-validation-v5.sha256`.
2. On Zenodo, open the validation record and choose **New version** (or create a record
   if v4 was never published). Remove the v4 files; upload the archive, the `.sha256`
   file and this manifest.
3. Metadata: type Dataset; version `v5`; licence CC-BY-4.0; related identifiers: the
   yallHap repository (is supplement to), the reference bundle DOI above (requires), and
   the preprint (is cited by).
4. In the description, say that v5 replaces v4 and why (the section above).
5. Reserve the DOI in the same draft you will publish (**Get a DOI now**) and put it in
   this file, `VALIDATION_TESTING.md` and `CITATION.cff` before building the archive. A
   DOI reserved on a draft that is then discarded is lost.

## License

| Component | License |
|-----------|---------|
| **yallHap software** | MIT (releases up to 1.0.1: PolyForm Noncommercial 1.0.0) |
| **Results and tables** | CC-BY-4.0 |
| **Input data** | Not included; see each provider's terms |

## Citation

Cite the yallHap paper, this record's DOI, and the sources of the inputs.
