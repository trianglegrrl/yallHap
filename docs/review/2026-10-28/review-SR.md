# yallHap review: security, reliability, release engineering (reviewer SR)

Repo state reviewed: `main` @ `d94e484` (same commit as tag `v1.0.1`). Nothing in the repo was modified.
Scratch work: `/private/tmp/claude-501/-Users-alaina-projects-yallHap/1c4ede79-34ea-47e9-bd5f-da7123a9438c/scratchpad/SR/`

Variables used in the reproductions below:
```
S=/private/tmp/claude-501/-Users-alaina-projects-yallHap/1c4ede79-34ea-47e9-bd5f-da7123a9438c/scratchpad
Y=$S/venv/bin/yallhap ; T=$S/refdata/yfull_tree.json ; DB=$S/SR/snps_small.csv   # 24-row subset of YBrowse hg38 CSV
```
Test VCFs come from `$S/SR/mkcases.py` (a haploid R1b-L151 sample, bgzipped and tabix-indexed, written to `$S/SR/cases/`). Test BAMs come from `$S/SR/mkbam.py`.

**Counts:** P0 = 2, P1 = 10, P2 = 9 (several P2 items group related small issues).

---

## P0

### P0-1. T2T liftover chains point the wrong way, so every T2T position is wrong
- **Where:** `scripts/download_liftover_chains.py:22-29`. Consumed by `src/yallhap/cli.py:442-463` and `src/yallhap/snps.py:356-413`.
- **What happens:** The script downloads `chm13v2-grch38.chain` and saves it as `grch38-chm13v2.chain`. It does the same with `chm13v2-hg19.chain`, saved as `hg19-chm13v2.chain`. The chain header shows that file's *source* is CHM13: `chain 255 chr1 248387328 ...`, and 248387328 is the length of CHM13 chr1. The real GRCh38→CHM13 file, `grch38-chm13v2.chain`, starts `chain 255 chr1 248956422`. `lift_to_t2t` feeds GRCh38 positions into the CHM13→GRCh38 chain, which treats them as T2T coordinates and maps them "back". The resulting `position_t2t` values are wrong by about 1–2 Mb.
- **Repro (reviewer-verified):**
  ```
  # both chains fetched from the public S3 URLs into $S/SR/dl_chains/
  $S/venv/bin/python -I $S/SR/liftcheck.py $S/SR/dl_chains
  M269 GRCh38=20577481 correct_T2T=21452686 shipped_chain_T2T=19670919
  P312 GRCh38=19995425 correct_T2T=20901962 shipped_chain_T2T=19088923
  L21  GRCh38=13542548 correct_T2T=14449238 shipped_chain_T2T=12634737
  ```
  Round trip: correct chain then the reverse chain returns 20577481 exactly.
  End to end (`$S/SR/t2t_right` and `$S/SR/t2t_wrong`, using a T2T VCF built with the correct lift): `yallhap classify t2t.vcf.gz -r t2t` gives **R-L151** with the correct chain. With the chain the script installs, it gives **NA, informative_tested 0**. With the full ~2M-SNP YBrowse DB, wrongly lifted positions will land on other SNPs' sites. That probably produces spurious calls rather than NA (suspected; not run with the full DB).
- **Blast radius:** `REFERENCE_DATA.md:185-195`, `VALIDATION_TESTING.md:80,134` and `ZENODO_MANIFEST.md:72-73` document these files as "GRCh38 → T2T". If the Zenodo archive was built from this script, it ships the inverted chains, and any T2T validation numbers made with them are invalid. Check the archive's chain header (first line, tName size) to confirm.
- **Fix:** Use the URLs `.../v1_nflo/grch38-chm13v2.chain` and `.../v1_nflo/hg19-chm13v2.chain`. Pin a sha256 for each. When loading, check that the chain's tName chrY size equals the expected source-assembly chrY length (GRCh38 57227415, hg19 59373566) and refuse otherwise. Add a test that lifts M269 20577481 to 21452686. Re-issue the Zenodo bundle.

### P0-2. `batch --threads 1` (the default) ignores the YBrowse format: every sample comes out NA and the exit code is 0
- **Where:** `src/yallhap/cli.py:667`. It calls `SNPDatabase.from_csv(snp_db)`, while `classify` (`cli.py:307`) and the parallel worker (`cli.py:94`) use `_load_snp_database()`, which auto-detects the YBrowse GFF-CSV format.
- **What happens:** The README tells users to pass `ybrowse_snps_grch38.csv`, which is YBrowse format. The simple-CSV parser silently reads 0 usable SNPs. Every row becomes `NA` and the command exits 0, so a pipeline carries on with empty results.
- **Repro (reviewer-verified):**
  ```
  cd $S/SR/cases
  $Y batch good.vcf.gz sample2.vcf.gz -t $T -s $DB -o b1.tsv --threads 1   # exit 0; both rows NA
  $Y batch good.vcf.gz sample2.vcf.gz -t $T -s $DB -o b2.tsv --threads 2   # exit 0; both rows R-L151
  ```
- **Fix:** Use `_load_snp_database` at line 667. Better still, have one loader that raises when it gets 0 SNPs (see P2-1). Add a CLI test that runs `batch` on a YBrowse-format fixture with both thread counts.

---

## P1

### P1-1. `batch -r t2t --threads >1` never lifts positions in the workers: all NA, exit 0
- **Where:** `cli.py:76-95` (`_init_worker`) and `cli.py:687-692`.
- **What happens:** The warning says "T2T ... requires liftover in each worker", but `_init_worker` never calls `_prepare_t2t_database`. Workers classify with `reference="t2t"` while every SNP has `position_t2t=None`.
- **Repro (reviewer-verified):** `cd $S/SR/t2t_right && $Y batch t2t.vcf.gz t2b.vcf.gz -t $T -s $DB -r t2t -o b.tsv --threads 2` returns both rows NA with exit 0. The same VCF through `classify -r t2t` in the same directory returns R-L151.
- **Fix:** Call `_prepare_t2t_database` in `_init_worker` when the reference is t2t. Better: lift once in the parent, write a lifted SNP table to a temp file, and have workers load that.

### P1-2. `classify --estimate-contamination` always crashes on VCF input, and the finished result is thrown away
- **Where:** `cli.py:378`. It calls `classifier._get_variants(...)`, but the method is `_read_variants` (`classifier.py:723`). The `# type: ignore` is what kept mypy from catching it.
- **Repro (reviewer-verified):** `$Y classify good.vcf.gz -t $T -s $DB --estimate-contamination` → `Error: 'HaplogroupClassifier' object has no attribute '_get_variants'`, exit 99. Classification had already finished, but nothing is written.
- **Fix:** Call `_read_variants(...)` and convert the dict to the form `estimate_contamination_with_snpdb` expects. Remove the `type: ignore`. Add a CLI test for the flag.

### P1-3. BAM: a site covered only by a third base is called ANCESTRAL
- **Where:** `src/yallhap/bam.py:369-375`, and the same logic at `bam.py:315-324`.
- **What happens:** `alt_depth == 0` is checked first, so `ref_depth=0, alt_depth=0, total_depth>0` gives `genotype=0` (ancestral) with `AD=(0,0)`. Sequencing error, damage at a different base, or a strand or allele mismatch with the SNP DB all turn into false ancestral evidence. Ancestral evidence actively pushes the call up the tree. Ties (`alt == ref`) also go to ancestral.
- **Repro (reviewer-verified):** `$S/SR/bam/third_allele.bam` has 5 reads with G at M269 (anc T, der C). `$S/venv/bin/python -I $S/SR/bamcheck.py $S/SR/bam` gives `Variant(... genotype=0, depth=5, allele_depth=(0, 0))`.
- **Fix:** If `ref_depth + alt_depth == 0`, skip the site or mark it missing. Set `depth` to `ref_depth + alt_depth`. Make ties missing rather than ancestral. Note that base-quality filtering does work: a BQ=2 derived base is correctly dropped (verified).

### P1-4. Downloads: truncated or empty files are left in place and then reused as valid; cleartext HTTP; no integrity checks; crash when Content-Length is absent
- **Where:** `cli.py:751-791` and `cli.py:860-881`. The same pattern appears in `scripts/download_liftover_chains.py:34-53`, `scripts/download_1kg_validation.py:62`, `scripts/download_aadr.py:66`, and `scripts/download_yfull_tree.py`.
- **What happens (reviewer-verified with a local socket server, `$S/SR/dltest_run.py`):**
  - Server advertises `Content-Length: 100000`, sends 500 bytes and closes: `ChunkedEncodingError`, and a **0-byte `short.csv` is left behind**. The next `yallhap download` prints "Skipping ... (exists)", because the existence check at `cli.py:861,873` is the only check. The "Re-run with --force" hint at `cli.py:884` re-downloads *every* file.
  - Server sends no `Content-Length` (chunked transfer, or any proxy that strips it): `click.progressbar(length=None)` raises `TypeError: iterable or length is required` and leaves a 0-byte file. Confirmed directly: `click.progressbar(length=None)` → TypeError.
  - An HTML error page or captive-portal page served with 200 is saved as the SNP DB. `classify` then silently returns NA (see P2-1).
- **Cleartext:** `cli.py:838,843` fetch YBrowse over `http://`. `https://ybrowse.org/gbrowse2/gff/snps_hg38.csv` serves the identical file (same ETag `1af0e292-65ede1b4c4d80`, verified with `curl -I`), so an on-path attacker can currently swap the SNP database. `scripts/download_1kg_validation.py:26-39` also uses http for EBI and YBrowse.
- **No checksums** anywhere, and the URLs move: YFull `master/current_tree.json`, and YBrowse, which is regenerated daily (`Last-Modified: Wed, 28 Oct 2026 03:24:54 GMT`, seen today). See P1-8.
- **Cosmetic:** GitHub raw serves the tree gzip-encoded (`content-length: 2897495`), while the decompressed body is 15.4 MB, so the progress bar overshoots far past 100%.
- **Fix:** Write to `path.with_suffix(".part")`, `fsync`, then `os.replace`, and delete the `.part` file on any exception (including KeyboardInterrupt). Use https everywhere. Check the byte count against Content-Length when the response isn't content-encoded. Check sha256 against a pinned manifest (see Features). Use `click.progressbar(length=total_bytes or 0)` or a spinner when the length is unknown. Retry with backoff and resume with `Range` (YBrowse sends `Accept-Ranges: bytes` and the file is 452 MB). Only re-download the files that failed.

### P1-5. Duplicate console scripts `yallhap` and `yallHap` break `pip install --upgrade` and `pip uninstall` on macOS's default case-insensitive filesystem
- **Where:** `pyproject.toml` `[project.scripts]` and `conda/meta.yaml:16-18`.
- **Repro (reviewer-verified, APFS, pip 26.1.2):**
  ```
  python3 -m venv v && v/bin/pip install --no-deps dist/yallhap-1.0.1-py3-none-any.whl
  ls v/bin | grep -i yall          # one file: yallhap
  v/bin/pip install --no-deps --force-reinstall dist/yallhap-1.0.1-py3-none-any.whl
  ERROR: Could not install packages due to an OSError: [Errno 2] No such file or directory: '.../bin/yallhap'
  v/bin/pip uninstall -y yallhap   # first attempt: FileNotFoundError traceback, package left installed
  ```
  RECORD lists both `bin/yallHap` and `bin/yallhap`. Removing the first deletes the single shared file, so removing the second fails. Every macOS user hits this on their first upgrade. CI's macOS job never sees it because it only does a fresh `pip install -e`.
- **Fix:** Remove the `yallHap` entry point from both pyproject and conda. If the camel-case name is wanted, document `alias yallHap=yallhap`.

### P1-6. `batch` output cannot be reliably joined back to its inputs, one bad file loses every result, and the exit codes disagree with `classify`
- **Where:** `cli.py:627-748`.
- **Row order is nondeterministic:** the parallel path appends results in `as_completed` order (`cli.py:707-711`). Three identical runs over 10 files gave two different orders (reviewer-verified: `... s7, sample2, s8` vs `... s7, s8, sample2`). The TSV has **no input-path column**, only `sample`, so files that share a sample name (common: `SM`, `SAMPLE`, `unknown`) can't be told apart. The repo's own scripts use `--sample SM`.
- **All-or-nothing:** one unindexed VCF among three gave exit 99 and **no output file at all**, even though one file had already finished (reviewer-verified).
- **Zero inputs** with `--threads 4` → `max_workers must be greater than 0`, exit 99. With `--threads 1` it writes a header-only file.
- **All rows NA still exits 0**, while `classify` exits 1 for NA. There is also no `--sample`, `--min-depth`, `--min-quality`, BAM, `--isogg` or `--format json` in `batch`, so batch and classify can disagree on the same file. The Nextflow `YALLHAP_BATCH` doc says "multi-sample VCF", but only the first sample of each file is used.
- **Fix:** Collect results in input order (`executor.map`, or index the futures). Add an `input` column and a `status`/`error` column. Add `--keep-going` and make it the default for batch, writing a row per failure. Exit non-zero if any row failed. Share one options set between `classify` and `batch`.

### P1-7. Nextflow integration doesn't run as shipped
- **Where:** `pipelines/nextflow/modules/yallhap.nf` and `pipelines/nextflow/nextflow.config`.
  - **The index is not staged** (suspected; Nextflow isn't installed here). `main.nf:92-95` emits `tuple(sample_id, file(row.vcf_path))` and the process only declares `path(vcf)`, so the `.tbi`/`.csi` isn't symlinked into the work directory. `classify` will then fail with `fetch requires an index`, the exact message reviewer-verified for an unindexed VCF (exit 11).
  - **The container image doesn't exist:** `container 'yallhap/yallhap:latest'`. Docker Hub `GET /v2/repositories/yallhap/yallhap/` → `{"message":"object not found"}` (verified). It's also an unpinned `:latest`.
  - **Memory:** `process_low` is `memory = '2.GB'`. A single `classify` with the full YBrowse GRCh38 CSV peaks at **2.77 GB RSS and 12.5 s** (reviewer-verified with `/usr/bin/time -l`). Expect OOM kills under SLURM or Docker memory limits (suspected for enforcement). The process also runs `classify` **twice** (JSON then TSV), doubling cost.
  - The `conda` profile points at `${projectDir}/environment.yml`, which doesn't exist (verified with `ls`). `manifest.homePage` is `github.com/yourusername/yallhap` and `version = '0.2.0'`.
  - NA exits 1, so with the default `errorStrategy` one unclassifiable sample terminates the whole run.
- **Fix:** Emit `tuple(id, file(vcf), file(vcf + '.tbi'))`, or accept `.csi` too. Publish the image to GHCR and reference it by tag plus digest. Set memory to at least 4 GB. Run once and derive TSV from JSON (or add `--format both`). Set `errorStrategy` or `validExitStatus` for NA, or add a `--no-fail-on-na` flag.

### P1-8. Reference data isn't versioned and results can't be reproduced
- **Where:** `cli.py:831-858`. In the output, `tree_version` carries a tree hash, but nothing identifies the SNP DB.
- **What happens:** YBrowse regenerates both CSVs daily (Last-Modified today; the file grew from 408 MB to 452 MB *while this review's copy was being fetched*). The tree comes from `master`. The ISOGG files come from `pathPhynder/master`. Two labs running `yallhap download` a week apart get different inputs, and the output JSON doesn't record which SNP DB was used. Pipelines can't detect drift.
- **Fix:** Ship a versioned, checksummed reference bundle (see Features). Record the SNP DB sha256, row count and source date in every result next to the tree hash.

### P1-9. Snakemake workflow: the download rule can never succeed, and config values are ignored
- **Where:** `pipelines/snakemake/Snakefile:157-168` and `config.yaml`.
  - `rule download_data` declares the output `data/ybrowse_snps.csv`, but `yallhap download` writes `ybrowse_snps_grch38.csv` and `_grch37.csv` (`cli.py:839,844`). Snakemake will raise MissingOutputException (suspected; Snakemake isn't installed, but the mismatch is clear from the code). `config.yaml` defaults `snp_db: data/ybrowse_snps.csv` to the same nonexistent name.
  - `config.yaml` `min_depth` and `min_quality` are never passed to the command.
  - `envs/yallhap.yaml` pins `yallhap>=0.4.0` via pip and lists `defaults` as a channel, which isn't recommended for bioconda. Since `yallhap` is on bioconda (1.0.1), use `bioconda::yallhap=1.0.1`.
  - `{wildcards.sample}` and `{input.vcf}` are interpolated unquoted into `shell:`. A sample ID or path with spaces breaks the command, and one with shell metacharacters executes them (low risk, since the sample sheet is user-supplied; use `{wildcards.sample:q}`).

### P1-10. The sdist's test suite fails: `conftest.py` and `tests/fixtures/` are not included
- **Where:** packaging config. There is no `MANIFEST.in`, and setuptools' default sdist picks up `tests/test_*.py` but not `conftest.py` or the fixtures.
- **Repro (reviewer-verified):** `python -m build` on a clean `git archive HEAD`, extract the sdist, `pytest` → **203 passed, 9 skipped, 67 errors** (fixture not found). Downstream packagers who test from the sdist (conda-forge or bioconda recipes using the PyPI sdist, Debian, Guix) will see failures.
- **Fix:** Add a `MANIFEST.in` with `include tests/conftest.py` and `recursive-include tests/fixtures *`, or use `[tool.setuptools]` package-data. Add an sdist test job to CI.

---

## P2

### P2-1. Exit codes and error messages are ambiguous
All reviewer-verified, from `$S/SR/cases`:

| Case | Observed | Problem |
|---|---|---|
| Garbage SNP DB (`not,a,db`) | exit 1, JSON with `haplogroup: NA` | Indistinguishable from a real "no call". It should be an input error ("0 SNPs loaded from bad.csv"). The same thing happens with an HTML page saved as CSV. |
| Ctrl-C (real SIGINT via `subprocess`) | `Aborted!`, **exit 1** | Same code as NA. Should be 130. |
| `-o /nonexistent/dir/out.json` | exit 10 "File not found" **after** the full 12 s classification | Check that the output is writable before doing the work. |
| Unindexed VCF | exit 11 "fetch requires an index" | OK, but say what to run (`tabix -p vcf` / `bcftools index`). |
| Unindexed BAM | exit 11 "no index available for pileup" | Same; suggest `samtools index`. |
| Any other exception | exit 99, one line, no traceback | Add `--debug`/`-v` to show the traceback. Exit codes aren't documented in `--help`. |

- **Wrong build is silent:** the VCF header carries `##contig=<ID=chrY,length=57227415>` (GRCh38), but nothing checks it against `-r`. A GRCh38 VCF with `-r grch37` just yields NA or a wrong call. Fix: compare the chrY contig length to known builds (hg19 59373566, hg38 57227415, CHM13 62460029), and warn or fail on mismatch.
- All progress output goes through `click.echo(err=True)`. There is no `logging`, no `--quiet`, and no machine-readable log.

### P2-2. Which Y contig gets picked depends on the hash seed when both `Y` and `chrY` are present
- **Where:** `vcf.py:121,157` and `bam.py:66,113`. `Y_CHROMS` is a `set`, and string hashing is randomised per process.
- **Repro (reviewer-verified):** over 8 `PYTHONHASHSEED` values, `chrY` was chosen 5 times and `Y` 3 times. That is rare in practice, but it makes runs nondeterministic. Fix: use an ordered tuple, and error if more than one Y contig has records.

### P2-3. `--max-tolerance` has no effect
- **Where:** `cli.py:221-226,396`. The value only gets echoed into the output; `traverse_with_tolerance` (`classifier.py:20`) is never called from `classify`.
- **Repro (reviewer-verified):** with `--ancient` and the full DB, output for `--max-tolerance 0` and `--max-tolerance 100` hashes to the same value (`f1eedee2...`) once the echoed field is removed. Either wire it in or remove it. (Note: `tests/test_path_traversal.py` tests this tree-traversal helper, **not** filesystem path traversal. The repo has no filesystem path-traversal protection, and it doesn't need any, since all paths are operator-supplied CLI arguments.)

### P2-4. T2T and ISOGG data are looked up relative to the current directory, so pip and conda installs can't find them
- **Where:** `cli.py:338,442-445`. The second candidate, `Path(__file__).parent.parent.parent / "data" / "liftover"`, resolves to `/usr/local/lib/python3.11/data/liftover` in the Docker image (verified), which makes no sense. The error message tells users to run `python scripts/download_liftover_chains.py`, but `scripts/` isn't in the wheel or sdist. `yallhap download` doesn't fetch the chains.
- **Fix:** Add `--chain-dir` and a `YALLHAP_DATA` env var defaulting to `platformdirs.user_data_dir("yallhap")`. Have `yallhap download --t2t` fetch the (corrected) chains.

### P2-5. Packaging metadata and dependencies
All reviewer-verified via `python -m build` and `twine check` (which passes):
- `license = {text = ...}` and the `License ::` classifier are deprecated. setuptools warns: *"By 2027-Feb-18, you need to update your project ... or your builds will no longer be supported."* Use `license = "LicenseRef-PolyForm-Noncommercial-1.0.0"` and `license-files = ["LICENSE"]`, with `setuptools>=77`.
- **numpy and pandas are required at runtime but never imported** by `src/yallhap` (verified with grep). That's roughly 70 MB of wheels with no use. Move them to an extra for the scripts.
- Python 3.13 and 3.14 both work: 270 passed, 9 skipped with pysam 0.24.1, numpy 2.5.4, pandas 3.1.0 (verified with uv venvs). The minimum pins also pass on 3.10 (pysam 0.22.0, pandas 2.0.0, numpy 1.24.0, click 8.0.0, requests 2.28.0, pyliftover 0.4: 270 passed). But the classifiers and the CI matrix stop at 3.12, and there are no upper bounds. Add 3.13 and 3.14 to classifiers and CI; consider `pysam<0.25` (htslib ABI) and test a "latest" plus a "minimum" job.
- The wheel is not byte-reproducible: two builds of the same tree give different sha256 (`860492bb...` vs `06c982cc...`), because dist-info mtimes are the build time. Set `SOURCE_DATE_EPOCH=$(git log -1 --format=%ct)` in the release build.
- Positive: the PyPI 1.0.1 wheel's `yallhap/` contents match the `v1.0.1` tag byte for byte (verified with `diff -r`), and `pip-audit` reports no known vulnerabilities for the dependency set or the shared venv.

### P2-6. In-repo conda recipe and Dockerfile are stale
- `conda/meta.yaml:2,10`: version 0.4.0 with the v0.4.0 tarball sha. Bioconda already ships 1.0.1 (api.anaconda.org), so this file is dead and misleading. Delete it or sync it from bioconda-recipes. It also has the duplicate entry point (P1-5). `home:` uses `yallHap` while pyproject uses `yallhap`.
- `docker/Dockerfile`: `LABEL version="0.4.0"` (actual 1.0.1). The base is `python:3.11-slim`, which now resolves to Debian trixie. It still builds, because apt maps `libhts3` to `libhts3t64`; the image builds, runs `--version`, and classifies correctly (all verified). However:
  - `libhts3` and the builder's `gcc`/`libhts-dev`/`zlib1g-dev`/... aren't needed, because pysam wheels bundle htslib. The image is 555 MB.
  - Dependencies are resolved at build time with no lock or constraints, so two builds of the same commit differ.
  - The base isn't pinned by digest.
  - No HEALTHCHECK or OCI labels (`org.opencontainers.image.source`, `.revision`, `.licenses`).
  - Suggestion: `python:3.12-slim-trixie@sha256:...`, a single stage, `pip install --require-hashes -r requirements.lock`.

### P2-7. CI covers less than it appears to
- **Where:** `.github/workflows/ci.yml`. The lint, type and test steps all pass on a clean export (verified).
- Gaps:
  - Matrix is only 3.10–3.12.
  - No job builds the Docker image, the conda recipe, or tests the sdist (P1-10).
  - No macOS upgrade test (P1-5).
  - Tests use no real data and finish in 0.46 s; T2T tests silently skip without chain files, which is why P0-1 was never caught.
  - Actions are pinned to tags, not SHAs, and there's no `permissions:` block.
  - `codecov-action@v4` gets `file:` (deprecated; it should be `files:`).
  - No scheduled run against upstream data drift.
  - No release workflow (trusted publishing, attestations).

### P2-8. Shell scripts are not portable
- **Where:** `scripts/run_yallhap_ancient_comparison.sh:9-13,20`, `scripts/6_ancient_comparison.sh:13,20`, `scripts/5_yleaf.sh:8-11`.
- Hardcoded `/home/a/...` and `/20tb/...` paths. `$OPTS` and `$YALLHAP` are unquoted (shellcheck SC2086 ×9, verified), which is word-splitting by design but breaks on paths with spaces; use a bash array. The comment "yallHap exits with code 2 for low-confidence calls" (`run_yallhap_ancient_comparison.sh:5`) has been stale since `d94e484`. The scripts use `set -uo pipefail` without `-e`. No `shell=True`, `eval`, pickle or `yaml.load` anywhere in `src/` or `scripts/` (bandit: only low-severity subprocess notes and an MD5 used for Zenodo checksums, which is fine).

### P2-9. Licence statements disagree
`LICENSE`, the README and pyproject say PolyForm Noncommercial 1.0.0. `pipelines/nextflow/main.nf:9`, `pipelines/nextflow/README.md:132-134`, `pipelines/snakemake/Snakefile:10` and `pipelines/snakemake/README.md:140-142` say **MIT**. That legally muddies the pipeline files. Make them all PolyForm, or explicitly dual-license the pipeline glue.

---

## Checked and found OK (so other reviewers don't re-check)
- VCF without `##contig` lines: works (pysam infers the contig from records). `Y` and `chrY` naming both work. Header-only VCF gives NA with exit 1. A wrong `--sample` gives a clear error, exit 11. Corrupt or empty tree JSON gives exit 11 with a clear message.
- BAM `min_base_quality` is honoured for `PileupColumn.pileups` (a BQ=2 base was excluded).
- The Docker container runs as non-root `yallhap`, and `/data` is writable by that user.
- No unsafe deserialisation; JSON/CSV parsing only. Sample names aren't used to build output paths in the CLI.

---

## Features (security, reliability, release)

1. **Versioned, checksummed reference bundles.** `yallhap download --bundle 2026.10` fetches a manifest (JSON, ideally signed with Sigstore) listing the tree, YBrowse hg19/hg38, ISOGG and the corrected chains, each with URL, sha256, size and source date. Mirror it on Zenodo with a DOI. Default to the latest bundle and keep `--latest-upstream` for people who want the daily data. This addresses P0-1, P1-4 and P1-8.
2. **Provenance in every result.** Add `reference_bundle`, `snp_db_sha256`, `snp_db_rows`, `chain_sha256`, `yallhap_version`, the parameters used, and the input file path plus sha256 (optional, since it's slow).
3. **`yallhap doctor`** (self-check). Report Python, pysam and htslib versions. Locate the data dir and verify every file against the manifest. Check chain direction by tName size. Check that the VCF or BAM is indexed. Detect the build from the chrY contig length against `-r`. Report sample names, the Y contig, and how many DB positions the input covers. Exit non-zero with actionable messages.
4. **Build auto-detection and guard** in `classify` (P2-1), with `--force-reference` to override.
5. **Robust downloader.** Atomic `.part` and rename, resume via `Range`, retries with backoff, https only, size and sha checks, and `--offline` mode.
6. **Structured logging.** Replace `click.echo` with `logging`; add `--log-level`, `--log-format json` and `--quiet`. Document the exit codes (0 call, 1 no call, 2 usage, 10 missing file, 11 invalid input, 12 build mismatch, 130 interrupted) in `--help` and the README.
7. **Batch hardening.** Add `--keep-going`, input-order output, an `input`/`status`/`error` column, `--format jsonl`, BAM/CRAM input, and a manifest input (`--samples samples.tsv` with path and sample).
8. **Preprocessed SNP index.** Cache the parsed YBrowse DB per build as a compact binary (numpy `.npz` or SQLite, no pickle) keyed by sha256. That cuts the measured 12.5 s and 2.77 GB per invocation, which matters for Nextflow and SLURM fan-out.
9. **Release engineering.** A tag-triggered workflow: build the sdist and wheel with `SOURCE_DATE_EPOCH`, test from the sdist, PyPI trusted publishing with PEP 740 attestations, a CycloneDX SBOM (`cyclonedx-py`) attached to the GitHub release, a multi-arch GHCR image with SBOM and provenance (`docker buildx --sbom --provenance`), cosign signing, and an auto-PR to bioconda-recipes.
10. **CI additions.** Python 3.13 and 3.14, a minimum-pins job, a weekly scheduled job that downloads real reference data and runs a golden-sample set (including T2T against known coordinates), a macOS reinstall test, Docker build and smoke test, shellcheck, `nextflow run -stub` and `snakemake -n`.
11. **Pipelines.** An nf-core-style module (index staging, versions.yml, pinned container) and a Snakemake wrapper; consider submitting both upstream.
