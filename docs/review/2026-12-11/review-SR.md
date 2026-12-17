# yallHap 2.2 review: security, reliability, release engineering (SR)

Commit `9166c4f` (2.1.0), branch `2.2-work`. No tracked file was changed.

Scratch: `/private/tmp/claude-501/s/451346452474/scratchpad/review/SR/` (`$S` below). Other variables: `R=.../scratchpad/refdata`, `M=tests/fixtures/minitree`, `Y="PYTHONPATH=src .venv/bin/yallhap"`. The test inputs come from `$S/mkcases.py`, which uses the minitree helpers to build an R-L21 VCF and BAM plus broken variants of each, written to `$S/cases/`.

**Counts:** P0 1, P1 4, P2 14.

---

## P0

### SR-1. `download --t2t` lifts the T2T SNP file with whatever chain is on disk, and doesn't check its direction. A reversed chain left by 1.x gives wrong positions and exits 0 (verified)
- **Where:** `src/yallhap/liftover.py:97` (`lift_ybrowse` calls `LiftOver(chain)` with no check), `src/yallhap/cli.py:1025-1050` (`_build_lifted`), and `cli.py:1166` (a chain that is already present is skipped by an existence check only).
- **TASKS A1:** *changed*. The classify-time lift checks direction (`snps.py:477`, `_check_chain_direction`), but the download-time lift doesn't. Since 2.0 that download-time lift is the documented path: `-s ybrowse_snps_t2t.csv -r t2t`. Once the T2T CSV holds positions, `_prepare_t2t_database` (`cli.py:585`) uses it as it is, so no check runs at classify time either.
- **Who hits it:** anyone upgrading with a 1.x data directory. 1.x's `scripts/download_liftover_chains.py` saved the reversed CHM13→GRCh38 chain under exactly the name `liftover/grch38-chm13v2.chain`.
- **Repro:** `$S/invert_chain.py` builds the reversed chrY chain. `$S/inv/` holds the refdata files plus a 5-SNP GRCh38 CSV.
  ```
  $Y download --t2t -o $S/inv
  Skipping grch38-chm13v2.chain (exists) ... 5 of 5 GRCh38 SNPs lifted ... Download complete!   exit=0
  cut -d, -f1,4,9 $S/inv/ybrowse_snps_t2t.csv
  "t2tChrY","19670919","M269"     # correct T2T: 21452686
  "t2tChrY","19088923","P312"     # correct: 20901962
  "t2tChrY","12634737","L21"      # correct: 14449238
  ```
- **Fix:** have `lift_ybrowse` call `_check_chain_direction` for both targets; the hg38ToHg19 chain is unchecked too. In `download`, pin the sha256 of the three chain files (the values in `$R/MANIFEST.json`) and verify the files already present against them instead of skipping them. Test: `lift_ybrowse(..., tests/fixtures/liftover/chm13v2-grch38.chrY.chain, ..., "t2t")` raises, and `download --t2t` over a reversed chain exits non-zero.

## P1

### SR-2. Resuming a stale `.part` splices yesterday's file onto today's, and the size check passes (verified)
- **Where:** `src/yallhap/download.py:95-104`. The resume sends `Range: bytes=N-` with no `If-Range` and no validator (ETag or Last-Modified), and `--force` doesn't delete the `.part`.
- **TASKS B3:** *mostly fixed* (atomic `.part` then rename, https, retries, no crash when Content-Length is missing, M4 spinner). This is what remains. YBrowse regenerates `snps_hg38.csv` daily and is not mirrored in bundles, so this file has no checksum to catch the splice.
- **Repro:** `$S/stale_resume.py` runs a local server that serves "today's" file with Range support, with a `.part` holding a prefix of "yesterday's":
  ```
  size 66000 expected 66000 equal_to_upstream False
  old rows 1818 new rows 4181
  ```
  The result has a row cut in half at the join, and every row before it comes from the old file.
- **Fix:** save the response's ETag or Last-Modified in `<dest>.part.json` and resume with `If-Range`. Start over when the server answers 200, when there is no validator, or when the `Content-Range` total differs. Have `--force` delete `.part` files.

### SR-3. `batch --threads >1` turns a setup error into "process pool terminated abruptly" on every row, with exit 1 instead of 11 (verified)
- **Where:** `cli.py:119-142` (`_init_worker` raises in the initializer) and `cli.py:925-940`.
- **TASKS:** B5 and H7. The A5 test (`tests/test_cli_minitree.py:50`) covers only `classify`, and the batch tests cover `--threads 1` only.
- **Repro:**
  ```
  $Y batch good.gz good.gz -t $M/tree.json -s cases/html.csv --threads 1   -> exit 11 "No SNPs with positions loaded from .../html.csv ..."
  $Y batch good.gz good.gz -t $M/tree.json -s cases/html.csv --threads 2   -> exit 1, 34 stderr lines of worker tracebacks,
     TSV rows: error  A process in the process pool was terminated abruptly while the future was running or pending.
  $Y batch good.gz -t ... -s $M/snps_grch38.csv -r grch37 --threads 2      -> exit 1, same message (threads 1: exit 11 with the real cause)
  ```
  The real cause never reaches the TSV. With the full DB, each worker spends about 20 s loading before it fails.
- **Fix:** in `_init_worker`, catch the exception and store it, and have `_classify_file` re-raise the original. When every worker failed setup, exit with that error's code (11 or 10) instead of writing error rows. Better still, validate once in the parent (the tree loads, the DB has positions for `-r`) before starting the pool.

### SR-4. CI's wall time is set by the macOS queue, not by the tests. 3 of the last 4 runs took 11-17 minutes, and the latest "failure" is two macOS jobs that never started (verified)
- **Where:** `.github/workflows/ci.yml:13-19` (3 Python × {ubuntu, macos}).
- **Evidence** (`gh run view`): wall times were 907 s, 101 s, 1021 s and 682 s, while each job runs 40-100 s. Run 48800502714 failed because `Test Python 3.10/3.12 on macos-latest` were cancelled at 902 s with **no step run**, under the notice "macOS arm64 runners may experience longer queue times". Inside a job, a ubuntu run spends 14 s installing and 20 s on tests (serial, `-v`, with coverage); the 3.10 macOS run spends 25 s setting up Python and 40 s on tests. The same run also warns that `checkout@v4`, `setup-python@v5` and `codecov-action@v4` use the deprecated Node 20.
- **TASKS K5:** still open. See the plan at the end.

### SR-5. CI doesn't test what ships, or what the docs promise (verified where stated)
TASKS K5, L7 and L9 hold as written, with these specifics:
- **Python versions:** 3.13 and 3.14 aren't in CI or the classifiers. Both pass. 3.14.6 with pysam 0.24.1 and click 8.5.1 gives 659 passed and 12 skipped. The minimum pins (`uv --resolution lowest-direct`) on 3.10, with pysam 0.22.0, click 8.0.0 and requests 2.28.0, also give 659 passed. The local venv is 3.13, which CI never runs.
- **sdist:** the sdist tests run only in `release.yml`, on tags. A missing `graft` is found only at release. From the sdist on 3.12 they pass: 659 passed, 12 skipped (verified).
- **Installed-wheel smoke test:** it runs only `--version` and `classify --help` (`release.yml:47`), never a classification.
- **Pipelines (L9):** *open*. Neither workflow is ever executed. `tests/test_pipelines.py` only checks their text. There is no `nextflow -stub` or `snakemake -n` run anywhere.
- **Shell scripts:** no shellcheck in CI. SC2086 still fires 9 times in `scripts/run_yallhap_ancient_comparison.sh` (M3 *partly fixed*: the paths are now overridable from the environment).
- **Coverage:** no gate (K4). Coverage is 89% today with branches (`vcf.py` 76%, `ancient.py` 77%, `bam.py` 82%, `snps.py` 82%). `codecov` is still given the deprecated `file:`.
- **Tool versions:** the dev tools are unpinned (`pip install -e ".[dev]"`), so a new black, ruff or mypy release can turn CI red with no code change. Lint and mypy also run in all 6 matrix cells.
- **Action pins:** actions are pinned by tag, not SHA. The publishing job uses `pypa/gh-action-pypi-publish@release/v1`, a moving branch, in the job that holds `id-token: write`.
- **Permissions:** `ci.yml` has no `permissions:` block. The repo default is read (`gh api .../actions/permissions/workflow` → `"default_workflow_permissions":"read"`), so this is not exploitable today, but declare it anyway.

## P2

### SR-6. Exit codes: a truncated VCF is reported as an internal error (99), and option ranges aren't checked (verified)
Results from running `classify` on each case in `$S/cases`:

| Input | Exit | Expected |
|---|---|---|
| `trunc.vcf.gz` (bgzf cut in half, index present) | 99 `OSError: no BGZF EOF marker` | 11, "truncated or corrupt" |
| `--threads 0` / `-1` (batch) | 11 `max_workers must be greater than 0` | 2 |
| `--min-depth -5`, `--max-tolerance -1 --ancient`, `--min-base-quality 999` | 0 / 1 (NA) / 1 (NA), silently | 2 |
| `--bayesian --error-rate 1.5` | 11, but only after the tree and DB load (22 s with the full DB) | 2, before loading |
| `tree_bad.json` | 11 `Expecting property name ...` | the message should name the file |
| `batch good.bam` | row error `is it VCF/BCF format?` | "batch reads VCFs; use classify for BAM" |

- **Where:** `cli.py:184-201` maps every OSError other than FileNotFoundError to 99, and the click options have no `IntRange` or `FloatRange`.
- **TASKS B5:** *mostly fixed*. The HTML or empty DB, the unindexed VCF/BAM with an indexing hint, a wrong build detected from the header, an unwritable `-o` caught before the run, `--debug`, and 130 on SIGINT for `classify` and for `batch --threads 2` (no orphan workers, no partial output) all verified correct.

### SR-7. `classify -o` can overwrite its own input, and outputs aren't written atomically (verified)
- `$Y classify victim.vcf.gz ... -o victim.vcf.gz` exits 0, and the VCF now holds JSON. `_check_writable` (`cli.py:231`) doesn't compare the output with the input, the tree, the DB or the index.
- `cli.py:548,554,972` write straight to the destination. An interrupted write leaves a truncated JSON or TSV that a shell loop testing `[ -s out ]` treats as done. A Ctrl-C partway through `batch` discards every finished row.
- **Fix:** refuse an output that resolves to any input. Write to `.part` and `os.replace`. Have `batch` write rows to a `.part` as they finish.

### SR-8. `download`, `bundle create` and `install-skill` exit 1 ("Aborted!") on Ctrl-C, not 130 (verified)
- **Where:** none of them goes through `_exit_on_error`; see `cli.py:1095` onward.
- **Repro:** with `fetch` patched to raise KeyboardInterrupt, `download` prints `Aborted!` and exits 1. `download`'s failure exit (1) is also missing from its `--help`.

### SR-9. The BAM reader still picks the Y contig from a set (verified)
- **Where:** `bam.py:66,118`.
- **TASKS M1:** *partly fixed*. `vcf.py:123` is now an ordered tuple, but `bam.py` still uses a set, and neither reader errors when two Y contigs are present.
- **Repro:** `$S/twoY.bam` has both `Y` and `chrY` with reads on `Y`. Over `PYTHONHASHSEED=1..8`, `BAMReader.y_chrom` was `chrY` 5 times and `Y` 3 times. Choosing `chrY` means no reads and an NA.

### SR-10. A plain `download` into a bundle directory leaves `BUNDLE.json` behind, and every later classify exits 11 (verified for classify; download side from reading the code)
- **Where:** `cli.py:1095-1243` never touches `BUNDLE.json`.
- **Repro:** after `bundle create` on minitree files, changing `yfull_tree.json` (which is what `download --force` does when a new YFull release is out) gives `Error: Invalid input: .../yfull_tree.json does not match bundle t1 ... or remove .../BUNDLE.json`, with exit 11.
- **Fix:** when a plain download replaces a mirrored bundle member, rename `BUNDLE.json` and say so.

### SR-11. A `.part` that is already complete can never be finished (verified)
- **Where:** `download.py:99`.
- **Repro:** `$S/full_part.py`: a server that answers 416 to a range starting at EOF makes the download fail all 3 attempts with `416 Range Not Satisfiable`. `--force` doesn't help (see SR-2). This happens when a process is killed between the last write and the `os.replace`.
- **Fix:** on a 416 whose `Content-Range: */N` equals the `.part`'s size, accept the file; otherwise delete the `.part` and start over.

### SR-12. The release wheel isn't reproducible (verified)
- **Where:** `release.yml:29-33` doesn't set `SOURCE_DATE_EPOCH`.
- **Repro:** two builds of the same tree gave `b5b94afa...` and `a6276846...`. With `SOURCE_DATE_EPOCH=$(git log -1 --format=%ct)`, both gave `966b3830...`.
- **TASKS L7:** *partly done*. Done: tag-triggered build, tag equals `__version__`, tests run from the sdist, trusted publishing (attestations come from the action's defaults), and rc tags go to TestPyPI. Missing: `SOURCE_DATE_EPOCH`, SBOM, SHA-pinned actions, and a check that CI passed on the tagged commit.

### SR-13. Publishing doesn't depend on CI (verified)
- **Where:** `release.yml` `publish` needs only `build`.
- **Evidence:** the `pypi` environment has only a tag-pattern rule (`v*`) and no required reviewer. `main` has no branch protection (`gh api .../branches/main/protection` → 404). Pushing a tag on a commit whose CI is red publishes anyway.
- **Fix:** have `release.yml` call the CI workflow (`workflow_call`) and `needs:` it, or add a required reviewer on `pypi`.

### SR-14. The pipelines pin images and packages that don't exist yet (verified)
- **Where:** `pipelines/nextflow/modules/yallhap.nf` (`quay.io/biocontainers/yallhap:2.1.0--pyhdfd78af_0`, `bioconda::yallhap=2.1.0`) and `pipelines/snakemake/envs/yallhap.yaml`.
- **Evidence:** quay's tags today are `2.0.0`, `1.0.1`, `0.5.0` and `0.4.0`; bioconda's latest is 2.0.0; PyPI's latest is 2.0.0.
- **Effect:** at the 2.1.0 tag, and until the bioconda bot builds it, neither pipeline can run, so CI can never test the shipped pipeline before release.
- **TASKS L6:** *mostly fixed*. The index is staged, sample_id is held to safe characters, the NA exit is tolerated, classify runs once per sample, memory is 4 GB (measured: the full GRCh38 classify peaks at 2.5 GB RSS and takes 22 s), and the licence is right.
- **TASKS L9:** *open*. Run the pipelines against the CI-built wheel (a conda env plus `pip install dist/*.whl`). Move the image-pin check to a post-release job.

### SR-15. The validation download scripts still use the old downloader (verified by grep)
- **Where:** `scripts/download_{liftover_chains,aadr,yfull_tree,1kg_validation}.py` write straight to the destination with no `.part`. `scripts/download_1kg_validation.py:26-39` uses `http://` four times (EBI and YBrowse).
- **Why it matters:** the scripts ship in the sdist (`graft scripts`).
- **Fix:** import `yallhap.download.fetch`.

### SR-16. The Dockerfile is stale and never built
- **Where:** `docker/Dockerfile`: unpinned `python:3.11-slim`, a gcc/libhts-dev builder stage that pysam wheels don't need, no lock file, and no CI build.
- **TASKS L5:** *changed*. The README now points at the biocontainer, so `docker/` is dead weight in the sdist. Delete it, or build and smoke-test it in CI.

### SR-17. The 9 skipped "real-data" tests don't test real data
- **Where:** `tests/test_snps.py:238-251` look for chains at `data/liftover/...`, relative to the current directory, although `tests/fixtures/liftover/grch38-chm13v2.chrY.chain` is in the repo. They lift "L21" from 2655229, which is not L21's GRCh38 position (13542548), and only assert that the result is `> 0`. `test_classifier.py:505` is a skipped `pass`. `test_integration.py:78-99` and `test_validation.py:261` only check that files exist.
- **TASKS K1 and K3:** *partly open*. The minitree golden fixtures exist, but these placeholders make it look as if a real-data tier exists.
- **Fix:** point the T2T tests at the fixture chains with exact expected coordinates. Delete the existence checks. Move the real-data checks to the VM tier (below), driven by `YALLHAP_TEST_DATA`.

### SR-18. A pytest deprecation will break the suite on pytest 10
- **Where:** `tests/test_pipelines.py`, `TestTsvOut.vcf`, a class-scoped fixture written as an instance method, which raises `PytestRemovedIn10Warning`. CI doesn't treat warnings as errors.
- **Fix:** add `filterwarnings = ["error"]` and allowlist only the warnings you mean to keep.

### SR-19. Small items
- `docs/output.md:9`'s example shows `"yallhap_version": "2.0.0"`, but this commit is 2.1.0.
- `PUBLISHED` (`bundle.py:52`) pins the bundle manifest by URL only. Add its sha256, so a replaced Zenodo file is refused.

## Checked and OK
- **Fixed since 2026-10-28:** L1 (one console script), L2 (sdist tests pass), L3 (SPDX `MIT`), L4 (numpy in `analysis`; the CLI imports without it, which a test covers), L8 (conda recipe deleted), B4 (batch runs in input order, has `input`/`status`/`error` columns, and keeps going past a failed file), B7 (`--data-dir`/`YALLHAP_DATA`), M4.
- **Wrong build:** the VCF header length check catches GRCh37 and T2T VCFs given with `-r grch38`, with an actionable message. A DB without positions for `-r` is exit 11 with a hint.
- **Bundles:** a manifest must use https, and its file names are limited to `MEMBERS`, so no path traversal is possible. A mirrored member is checked against its sha256 and size and deleted when it doesn't match.
- **`install-skill`:** refuses symlinks, the filesystem root, non-skill directories, and replacement without `--force`. It stages the copy beside the target and swaps it in with renames. The skill files are in the wheel (13 md files plus `py.typed`).
- **Test isolation:** the suite passes under `pytest -n 4` (5.5 s wall, against 10.6 s serial) and leaves the checkout clean.

---

## Tests, CI and verification

**What the fast suite misses.** It runs on a 30-node fixture, fresh directories and one process, so whole classes of failure escape it:
- **Upgrade paths with stale files:** SR-1 and SR-10.
- **Network edge cases:** SR-2 and SR-11.
- **Errors in worker processes:** SR-3.
- **Anything at full scale:** 2 M SNPs, 43 k nodes, 2.5 GB and 20 s per process.
- **Pipelines and the installed artifact:** neither the pipelines nor the installed wheel is ever executed.

### Fast tier: every push and PR, Linux only, target under 3 min wall
Add `concurrency: cancel-in-progress` and `timeout-minutes: 10`, and cache pip.

| Job | What | Cost |
|---|---|---|
| `lint` (once) | black, ruff, mypy, shellcheck `scripts/*.sh`, with tool versions from a constraints file | ~30 s |
| `test` ×2 | ubuntu with 3.10 at minimum pins (`--resolution lowest-direct`), and 3.14 latest; `pytest -n auto -W error`; `--cov-fail-under=85` on one cell | ~45 s each |
| `dist` | build, `twine check --strict`, install the wheel in a clean venv, **run `classify` and `batch` on the minitree fixture from the installed wheel**, `pytest -n auto` from the sdist | ~60 s |
| `pipelines-dry` (only when `pipelines/**` changes) | `nextflow run -stub` and `snakemake -n` with pinned versions | ~60 s |

Move macOS off the PR path: one 3.12 macOS job on pushes to `main` plus a nightly run. Replace the deprecated Node 20 actions and pin every action by SHA.

New fast tests, each under 1 s unless noted:
1. **SR-1:** `lift_ybrowse` with `chm13v2-grch38.chrY.chain` raises. `download --t2t` over a reversed chain exits non-zero. M269 20577481 → 21452686 via the fixture chain.
2. **SR-2 and SR-11:** a local `http.server` with Range support (as in `$S/stale_resume.py` and `$S/full_part.py`). A changed ETag restarts the download. A complete `.part` plus a 416 is accepted. `--force` discards the `.part`.
3. **SR-3:** `batch --threads 2` with an HTML DB, and with a wrong `-r`, exits 11 with the real message (~2 s, spawn).
4. **SR-6:** bad option values exit 2 before loading. A truncated bgzf exits 11.
5. **SR-7:** `-o` equal to the input is refused.
6. **SR-9:** a BAM with both `Y` and `chrY`, read under two `PYTHONHASHSEED`s in subprocesses, picks the same contig or errors (~1 s).
7. **SR-8:** `download` and `install-skill` exit 130 on KeyboardInterrupt.
8. **Exit-code drift:** the `docs/output.md` exit table equals `EXIT_CODES_HELP` and the set of `EXIT_*` codes `cli.py` uses.

### Slow tier: each merge batch, on the 44-core VM, ~10-15 min
Use a pinned bundle (2026.10) plus the T2T chains, cached on the VM's disk and verified by sha256 before each run. Each process needs about 2.5 GB and 20 s to load, so run configurations as `batch` (one load each), about 12 in parallel within roughly 32 GB.
- **Golden simulation from the full tree (K6):** about 500 haplogroups sampled across the tree × {GRCh38, GRCh37 (lifted CSV), T2T (lifted CSV)} × {heuristic, Bayesian} × {full density, 5% density, damaged with `--ancient`}. Assert exact or compatible recovery rates above thresholds, and diff the calls against a committed golden TSV. ~5 min.
- **Equivalence at full scale:** `classify` = `batch` = Python API, `--threads 1` = `--threads 8`, VCF = equivalent BAM, on 50 of those samples. ~2 min.
- **T2T coordinates:** the `ybrowse_snps_t2t.csv` written by `download --t2t` holds M269 at 21452686, P312 at 20901962 and L21 at 14449238. The GRCh37 file holds the known hg19 positions. ~1 min, since the lift streams 450 MB.
- **Pipelines end to end (L9):** Nextflow and Snakemake on the full reference with the PR's wheel: single- and multi-sample VCF, BAM, an NA sample and T2T. The merged TSV must equal the CLI's output. ~5 min.
- **Mutation testing:** `mutmut` on `classifier.py`, `bayesian.py` and `scoring.py`, nightly rather than per batch: ~30 min on 44 cores.
- **Docker:** build and smoke-test, if `docker/` is kept.

### Release only, plus a weekly schedule for upstream drift
- **Live download:** `yallhap download --t2t` into a fresh directory from the live upstreams, then classify the golden subset. Weekly, this catches YBrowse/YFull format drift and moved URLs.
- **Reproducible build:** build twice with `SOURCE_DATE_EPOCH` and compare the sha256s (SR-12). The publish job `needs:` CI (SR-13).
- **rc tag smoke test:** install the rc from TestPyPI in a clean venv and classify the fixture.
- **Published numbers (C8):** re-run the AADR v66.p1 and 1KG validation and check the numbers in `docs/validation` within tolerance (VM, ~1 h).
- **After the bioconda merge:** run both pipelines with the published biocontainer and conda package (SR-14).
