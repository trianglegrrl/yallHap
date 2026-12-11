# yallHap 2.2 review: performance, memory, scalability, algorithmic correctness (reviewer PD)

Reviewed: `2.2-work` @ 9166c4f (2.1.0). No tracked file modified.
Scratch scripts and raw outputs: `/private/tmp/claude-501/s/451346452474/scratchpad/review/PD/`
(`startup.py`, `bench.py`, `split.py`, `bench_bam.py`, `bench_allsites.py`, `equiv_impl.py`, `cli_runs.sh`, `t2t_runs.sh`; outputs `*.txt`).

## Method

- macOS, 16 cores, 64 GB, Python 3.13.12, pysam 0.24.1. **The machine was under heavy load** (load average 10-19, four other reviewers' simulations, page-outs). Absolute times are pessimistic and cProfile numbers inflated about 2-3x; `split.py` gives best-of-3 unprofiled times. Peak RSS is from `ru_maxrss` / `/usr/bin/time -l`; current RSS readings were unreliable under memory compression and are not used.
- Real data: YFull `yfull_tree.json` (69,676 nodes), YBrowse GRCh38 CSV (457 MB, 3,227,562 SNPs loaded), YBrowse T2T CSV, chains in `refdata/liftover`.
- Synthetic inputs from `tests/minitree.py` helpers on the real tree: `A` = 1 sample, all 409,950 tree sites (noiseless, truth `J-MF51332`); `B` = variant-only (2,217 derived sites); `M` = 100 random callable leaves x 56,772 sites; a 2 Mb all-sites VCF (2,000,000 records); a 1 Mb chrY BAM, 100 bp reads at ~33x; a T2T VCF (truth R-L21). Entry-point grid: the minitree fixture with a noisy 3-sample VCF (15% `./.`, 3% call errors, DP 1-30, GQ 0-99, some contaminating reads) and a 4x BAM.

## Where the time goes (single sample)

| Stage | Wall | Peak RSS |
|---|---|---|
| `Tree.from_json` | 0.19 s | 146 MB |
| `SNPDatabase.load` GRCh38 (incl. 0.17 s sha256) | 12.9 s | 2,095 MB |
| `HaplogroupClassifier` heuristic init | 3.2 s | 2,746 MB |
| `HaplogroupClassifier(bayesian=True)` init (extra) | 3.9 s | 3,115-3,193 MB |
| Read+filter VCF `A` (410k records) | 1.22 s | |
| Heuristic scoring `A` / `B` | 0.41 s / 0.02 s | |
| Bayesian `_classify_variants` `A` / `B` | 1.75 s / 0.28 s | |
| BAM pileup at tree sites, 1 Mb at 33x | 0.91 s (about 21 s for ~23 Mb callable chrY) | |
| CLI `classify` A, heuristic / Bayesian | 18.3 s / 21.9 s | 3.02 / 3.10 GB |
| CLI `classify -r t2t` with T2T CSV / GRCh38 CSV + runtime lift | 18.2 s / 31.1 s | 2.69 / 3.26 GB |

About 90% of a one-sample run is building the reference (load + index); classification is 0.02-1.8 s. Nothing in startup changed since 1.0 (the 1.0 review measured 11.9 s / 2.65 GB on an idle machine).

## Findings

### PD-1 (P1, verified) Startup still parses all 3.2M YBrowse rows and builds three name maps: 16 s and 2.7-3.2 GB per process
- `src/yallhap/snps.py:209-224`, `src/yallhap/classifier.py:279-288`, `src/yallhap/bayesian.py:304-309`
- Only 409,950 positions (and roughly 480k names) are used by the tree. `_build_position_index` puts all 3,227,562 names into `_snp_name_to_pos`, `_snp_name_to_snp` and `_pos_to_snp` (the last is "kept for compat"; grep finds no reader); the Bayesian engine builds a fourth full map. `SNP`, `Variant` and `Node` have no `slots` (no `slots` anywhere in `src/`).
- Measured: `startup.py` table above.
- TASKS **F1** (cache), **F8** (slots): still hold, unchanged.
- Fix: F1 as written (tree-filtered `.npz` keyed by tree + DB + version sha256). Cheap interim step: build the name maps only for names that appear in the tree (iterate tree SNP names, look up in `snp_db`), drop `_pos_to_snp`, share one name map between engines.

### PD-2 (P1, verified) `batch --threads N` loads the reference in every worker and is slower than one process for small batches
- `src/yallhap/cli.py:119-142, 924-940`; start method is `spawn` on macOS (checked), `fork` on Linux <3.14 but the parent hasn't loaded anything, so nothing is shared.
- Measured (`cli_runs.sh`): 2 files, `--threads 1` 19.98 s real / 19.5 s CPU; `--threads 2` **23.51 s real / 45.4 s CPU**, each worker ~3.0 GB. With `-r t2t` and a GRCh38 CSV each worker also lifts 3.1M SNPs (PD-5). `--threads 8` costs ~24 GB before any work.
- TASKS **F3**: still holds.
- Fix: F1 cache; or load in the parent and use an explicit `fork` context (Linux/macOS) so workers share pages; pass files in chunks.

### PD-3 (P1, verified) `classify_batch` memory is O(samples x records), and the Bayesian batch costs 1.6 s per sample
- `src/yallhap/classifier.py:372-386`
- Every record for every sample becomes a `Variant` (about 137 B each) held until the end. 100 x 56,772: heuristic 39.9 s (0.40 s/sample), **Bayesian 159 s (1.6 s/sample)**, peak +780 MB. Extrapolated 1,000 x 83k: about 11 GB (the 1.0 measurement was 12.1 GB).
- Results are correct now: `classify_batch == classify` (`to_dict()`) for both engines and threads 4 == threads 1 (`bench.txt`).
- TASKS **F2**: holds. **A2/A3** (batch ignored Bayesian / filters): fixed and verified.

### PD-4 (P1, verified) VCF readers keep every chrY record, not just tree positions: all-sites/gVCF inputs scale with chrY length
- `src/yallhap/vcf.py:208-223, 225-251`, `src/yallhap/classifier.py:420-426`; `Variant.is_snp` is true for a non-variant record (`ALT=.`: `all([])`).
- Measured (`bench_allsites.txt`): 2 Mb all-sites VCF, 2,000,000 records, 39,884 at tree sites: all 2,000,000 kept as `Variant`s, **+370 MB, 2.99 s/Mb**. A whole-chrY all-sites VCF (~23-57M records) would take roughly 1-3 min and 4-10 GB for one sample. The same applies per sample in `read_batch`.
- No TASKS item (closest F2/F6).
- Fix: skip `record.pos not in self._sites_at_pos` before building a `Variant` (or fetch by regions from a tree-position BED). About 98% of records never become Python objects.

### PD-5 (P2, verified) `-r t2t` with a GRCh38/GRCh37 CSV lifts all 3.2M SNPs at runtime, in place, per process
- `src/yallhap/cli.py:570-610`, `src/yallhap/snps.py:484-501`
- Measured (`t2t_runs.sh`): T2T CSV 18.2 s / 2.69 GB; GRCh38 CSV + runtime lift **31.1 s / 3.26 GB** ("Lifted 3106970 ... 120592 could not be lifted"). Both called R-L21 with identical `snp_stats`.
- `lift_to_t2t` still sets `snp.position_t2t` on shared `SNP` objects. The index is now rebuilt from scratch and GRCh37 lifts only missing SNPs.
- TASKS **I5**: index duplication and re-lift fixed; in-place mutation still holds. **A6/P0-4** (workers skip T2T): fixed (`_init_worker` prepares T2T; test `TestWorkerPreparesT2T`).
- Fix: lift only tree-referenced SNPs (1/7 of the work), or point users at `ybrowse_snps_t2t.csv` and deprecate runtime lift; F1 makes this moot.

### PD-6 (P2, verified) Per-sample `classify()` on a multi-sample VCF decodes all samples: quadratic for a loop over samples
- `src/yallhap/vcf.py:138-148` (no `subset_samples`), `src/yallhap/classifier.py:420-426`
- Measured: `M` (100 samples x 56,772): `classify(M, s)` 1.43 s/sample (heuristic; `bench.txt`) vs 0.40 s/sample in `classify_batch`.
- TASKS **F6**: holds. The "opens the VCF twice" part is fixed.
- Fix: `self._vcf.subset_samples([sample])` in `VCFReader.__enter__`.

### PD-7 (P2, verified) Per-sample engine work is still proportional to the tree
- `src/yallhap/classifier.py:654-657` (a 43,265-entry dict built per sample), `src/yallhap/bayesian.py:380-452` (69,676 `BranchLikelihood`s, `path_to_root` per node, `exp`, sort over all nodes), and `_classify_bayesian` also runs the heuristic counts (`classifier.py:564`).
- Measured (`split.txt`): variant-only sample: heuristic 0.02 s, **Bayesian floor 0.28 s** with 2,217 observed sites; all-sites: 0.41 s / 1.75 s. Fine for single samples; dominates a 1,000-sample Bayesian batch (~30 min).
- TASKS **F4**: partly done (`_sites_at_pos`, `_haplogroups_at_pos`, `reached` set); the full-tree loops remain.
- Fix: one DFS accumulating path log-likelihoods (`ll[child] = ll[parent] + bl[child]`), store `BranchLikelihood` only for reached nodes, normalise over representatives only.

### PD-8 (P2, verified) `classify_batch(threads=N)` is slower than one thread
- `src/yallhap/classifier.py:361-370`. Measured: 100 samples heuristic: 1 thread 39.9 s, 4 threads 46.95 s; identical results.
- TASKS **F5**: holds (worse than the 10% gain seen in 1.0). Fix: remove the option or use processes over sample chunks.

### PD-9 (P2, verified) `HaplogroupClassifier` defaults give different calls from the CLI and `yallhap.classify` on noisy data
- `src/yallhap/classifier.py:195-197` (`min_depth=1`, `min_quality=20`, no ancient relaxation), documented in `docs/python-api.md:57`.
- Measured (`equiv_impl.py`): on the noisy minitree VCF, the class with its own defaults called a **different haplogroup in 16 of 48** (option set x sample) cases, e.g. `ancient` heuristic: CLI `P-V1651`, class `R-M269`; Bayesian ancient: CLI `R-L21` (truth), class `R-S461`.
- TASKS **I1** (one frozen `ClassifierConfig`): holds. The docs warn about it, but the "many samples" path is the one users copy. Fix: one config object with the CLI defaults, used by all three entry points; the class takes it.

### PD-10 (P2, suspected) `--estimate-contamination` re-reads the whole input
- `src/yallhap/cli.py:627-630`: after `classify`/`classify_from_bam`, it reads the VCF again or re-runs the BAM pileup (~21 s for a 30x chrY, PD table). Fix: return the variants from the classification path (I1 pipeline) and reuse them.

### PD-11 (P2, suspected) QC3 still decides "same major haplogroup" by substring
- `src/yallhap/classifier.py:887-889`: `major = haplogroup[0]; if major in ancestor` (e.g. `"I" in "HIJK"`, `"M" in "K-M9"`). Affects `qc3` and the support score only, not the call. 1.0 review **P2-9**: still holds. Fix: precompute each node's major clade.

### PD-12 (P2, suspected) BAM genotyping uses one allele pair per position
- `src/yallhap/classifier.py:482-486` (`setdefault`: the first tree SNP at a position wins). Pileup is now restricted to tree positions (F7 fixed: 0.91 s/Mb at 33x vs 3.53 s in 1.0) and a site with no ref/alt reads is a no-call (1.0 P1-2a fixed). A second tree SNP at the same position with a different derived allele (1.0 review: 5,613 such positions) is read for the first SNP's alleles, so its derived reads count as neither allele. Fix: keep per-position base counts and score each SNP against its own alleles.

### Verified fixed since 1.0 (no action)
- Entry points agree when given the same options: **72 of 72 checks identical** (`equiv_impl.py`): CLI `classify --format json` == `yallhap.classify` == `HaplogroupClassifier(CLI options).classify` == `classify_batch`, across heuristic/Bayesian x ancient x transversions-only x damage-rescale, for VCF (3 samples) and BAM; CLI `batch` TSV row == `classify --format tsv` row; `batch --threads 1` == `--threads 2`. On the real tree: `yallhap.classify` == class (both engines), BAM == equivalent VCF (`to_dict()` identical, `bench_bam30.txt`).
- Noiseless accuracy on 100 random real leaves (`bench.txt`): heuristic **99 exact / 1 ancestor / 0 wrong**, Bayesian **100 / 0 / 0** (1.0: 57 / 43 / 0 heuristic). 1.0 P1-11 / A13 fixed.
- 1.0 P0-1..P0-4, P1-1, P1-2a, P1-3, P1-4, P1-8, P1-10, P2-5, P2-6, P2-10: fixed (code read, and the equivalence grid covers P0-1/2/3, P1-4, P2-5).
- `version_string` sums 69k nodes per result: 1.5 ms, not worth fixing.

### TASKS status (my area)
| Item | At 9166c4f |
|---|---|
| F1 cache | holds (PD-1) |
| F2 batch memory | holds (PD-3) |
| F3 per-worker reload | holds (PD-2) |
| F4 vectorised scoring | partly done (PD-7) |
| F5 threads | holds, now a slowdown (PD-8) |
| F6 subset_samples | holds (PD-6); double open fixed |
| F7 BAM tree positions | fixed (0.91 s/Mb); multi-allelic part remains (PD-12) |
| F8 small wins | holds (no `slots`; `positions` property builds 3 sets per call, 0.15 s) |
| H5 multi-sample CLI | holds: `batch` classifies the first sample of each file only |
| H7 batch parity | partly: `--min-depth/--min-quality` added and match; no `--sample`, BAM, `--isogg`, JSON, manifest |
| I1 one config/pipeline | partly: one `_classify_variants` and `_passes_filters`; defaults still differ (PD-9) |
| I5 shared state | partly (PD-5) |
| K2 equivalence tests | partly: `test_api.py:65`, `test_minitree.py:51`, `test_cli_minitree.py:140,184`; no full grid, no BAM vs VCF, no CLI JSON vs API |

## Tests, CI and verification

**Today.** `pytest`: 662 passed, 9 skipped, 7.40 s serial; slowest test 0.30 s (`test_zenodo.py::TestBuild::test_is_reproducible`); nothing worth splitting out. CI run 48798511083: 1 min 37 s wall; per job install 12-17 s (no pip cache), lint 2 s, mypy 3 s, tests 20-40 s (`-v`, coverage). CI triggers only on push to `main`/`develop` and PRs to `main`; Python 3.13 isn't in the matrix though it is what the dev venv runs. The 9 skips all need downloaded data, so nothing in CI touches the real tree or YBrowse.

**What the fast suite misses.**
1. Anything that only appears at real scale: startup time/RSS, O(records) and O(samples x records) memory (PD-1, -3, -4), runtime T2T lift (PD-5). The minitree has ~300 nodes, so a full-tree loop is invisible.
2. A single entry-point grid: existing equivalence tests cover one option set each.
3. Polarity/multi-allelic BAM sites (PD-12), all-sites VCFs (PD-4), multi-sample `classify` cost (PD-6).

**Fast tier (every push, budget +3 s).**
- K2 grid (port `equiv_impl.py`): options {heuristic, Bayesian} x {modern, ancient} x {none, transversions-only}, noisy 3-sample VCF + BAM; assert CLI JSON (minus CLI-only keys) == `yallhap.classify` == class(CLI config) == `classify_batch`, CLI `batch` row == `classify` TSV row. Run the threads=2 case once. Measured ~20 s for the full 16-option grid with spawn; the trimmed grid is ~3 s.
- Count-based performance guards on the minitree (not wall time, so no flakes): `read_batch` and `classify` keep only tree-position variants (add 1,000 non-tree records; assert none stored, PD-4); no index holds more names than the tree uses (PD-1, once fixed); Bayesian `compute_posteriors` creates `BranchLikelihood`s only for reached nodes (PD-7).
- Regression for PD-12: a BAM with two SNPs of different derived alleles at one position.
- CI: `cache: pip` in `setup-python` (saves ~10 s/job), add 3.13, drop `-v`, run on every branch push.

**Slow tier (GCP VM, per merge batch, ~10-15 min on 44 cores; each process needs ~3 GB, so at most ~12 in parallel).** Real tree + YBrowse GRCh38/GRCh37/T2T, synthetic genotypes from the tree (the `bench.py` generator, seeded):
- Accuracy floors: 1,000 noiseless leaves (heuristic >= 99% exact, Bayesian 100%, 0 wrong lineage); the same down-sampled to 10% and 1% density with 1% error and damage (compatibility floors; feeds G5).
- Equivalence on real data: `classify` vs `classify_batch` (both engines, 200 samples), CLI `batch --threads 1` vs `--threads 4`, BAM (1 Mb, 30x) vs equivalent VCF, T2T CSV vs runtime lift (identical calls).
- Performance record, failing on a >25% regression against a stored baseline JSON: startup time and peak RSS per build; per-sample time for variant-only and all-sites VCF (both engines); `classify_batch` 1,000 x 83k time and peak RSS; BAM s/Mb at 30x; all-sites 2 Mb VCF peak RSS.

**Release-only (VM).** AADR v66.p1 and 1000 Genomes full runs (C1), golden calls diffed against the previous release; a whole-chrY 30x BAM and a whole-chrY gVCF end to end with `/usr/bin/time`.
