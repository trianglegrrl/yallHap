# yallHap review: performance, memory, scalability, algorithmic correctness (reviewer PD)

Repo state reviewed: `main` @ d94e484 (v1.0.0). Repository not modified.
All scratch scripts, synthetic data and raw outputs: `/private/tmp/claude-501/-Users-alaina-projects-yallHap/1c4ede79-34ea-47e9-bd5f-da7123a9438c/scratchpad/PD/`.

## Environment and method

- macOS, 16 cores, 68.7 GB RAM; Python 3.12.12; pysam 0.24.1; venv at `scratchpad/venv` (editable install).
- Reference data (`scratchpad/refdata`): YFull `yfull_tree.json` (15.4 MB; 69,676 nodes, 512,013 distinct SNP names, max depth 63), YBrowse `ybrowse_snps_grch38.csv` (452 MB; 3,245,729 rows, 3,237,705 single-base SNP rows, 3,197,193 unique names).
- Synthetic VCFs (`PD/mkvcf.py`): sites are tree-referenced SNP positions from the real DB; REF=ancestral, ALT=derived; each sample is a uniformly random YFull leaf with GT=1 on every SNP of its root-to-leaf path, GT=0 elsewhere, `GT:DP:GQ:AD = 1:30:99:0,30`, optional missingness. `one` = 1 sample x 410,245 sites; `s10` = 10 x 410,245; `m100` = 100 x 38,454 (2% missing); `m1000` = 1,000 x 82,832 (2% missing). Truth files alongside.
- Synthetic BAMs (`PD/mkbam.py`): 100 bp reads tiled over chrY:14.0-15.0 Mb at 1x and 30x, plus a small BAM with low-quality and third-allele columns.
- Timings: `/usr/bin/time -l` and cProfile. py-spy, samtools, bcftools not installed; pysam used for bgzip/tabix/sort/index.

## Test suite

`pytest -q -n auto --cov=yallhap` (from repo, venv python): **270 passed, 9 skipped, 0 failed, 1.27 s. Total coverage 67%** (statements+branches).

Skips: all real-data integration tests (YFull tree, AADR, ISOGG full file, liftover chains, `test_classifier.py:527` "Requires real test data", `test_validation.py:261`). Uncovered regions that matter for correctness:

- `classifier.py` 54%: `_score_haplogroups` (757-805), `_find_best_haplogroup` / `_calculate_path_score` / `_calculate_backbone_score` (833-987), `_classify_bayesian` stats (638-707). The heuristic scoring core is not executed by any test.
- `cli.py` 44%: the entire `batch` command (647-748), the contamination branch (369-383), T2T (442-470). Every P0 below lives in an untested path.
- `snps.py` 60%: GFF row edge cases, liftover.

## Baseline measurements

| Stage | Wall | Peak RSS | Source |
|---|---|---|---|
| `Tree.from_json` (15 MB) | 0.17 s | 140 MB | `PD/startup.py` |
| `_load_snp_database` (452 MB YBrowse GRCh38) | 10.2 s | 1,988 MB | same |
| `HaplogroupClassifier.__init__` (heuristic) | 1.7 s | +660 MB (2,648 MB) | same |
| `HaplogroupClassifier(bayesian=True)` | 2.5 s | +340 MB | same |
| `ISOGGMapper` build | 0.11 s | +50 MB | same |
| CLI `yallhap classify` end to end, 1 sample, 410k sites | 15.7 s | 2,672 MB | `/usr/bin/time -l yallhap classify A_lowdp.vcf.gz ...` |
| `classify()` heuristic, 1 sample x 410k records | 2.06 s (VCF read 1.43 s, `_score_haplogroups` 0.59 s) | | `PD/bench1.py` (cProfile) |
| `classify()` Bayesian, same | 4.50 s (branch likelihoods 1.90 s, VCF read 1.44 s, `_classify_bayesian` stats loop ~0.5 s, path LL 0.37 s) | | same |
| `classify_batch`, 100 samples x 38k sites | 28.4 s (284 ms/sample) | +593 MB | `PD/scale.py m100 batch` |
| `classify_batch`, 1,000 samples x 83k sites | **447.7 s (448 ms/sample)** | **+9,417 MB (12.1 GB peak)** | `PD/scale.py m1000 batch 1` |

Roughly 80% of a single-sample CLI run goes to loading and indexing the reference data. 85% of the loaded YBrowse rows (2.72M of 3.20M names) are never referenced by the tree.

## Findings

Severity: P0 = wrong results; P1 = serious (crash, large perf/memory cost, misleading output); P2 = minor.
Evidence: **reviewer-verified** = I ran it (command given); **suspected** = from reading the code, not reproduced.

### P0-1. `yallhap batch --threads 1` returns NA for every sample with the YBrowse database
- `src/yallhap/cli.py:667`
- With threads == 1 the sequential path loads the DB with `SNPDatabase.from_csv(snp_db)`, the simple-format parser, not `_load_snp_database()`, which auto-detects format. On the YBrowse GFF CSV (the file `yallhap download` produces and the docs tell users to pass), every row parses to `name=""` with no positions. The classifier ends up with no positioned SNPs, and every sample is `NA` with confidence 0. The command still exits 0. The `--threads >1` path uses `_load_snp_database` via `_init_worker`, so results depend on the thread count, and threads=1 is the default.
- Measured: `yallhap batch one.vcf.gz D_perfect.vcf.gz A_lowdp.vcf.gz -t yfull_tree.json -s ybrowse_snps_grch38.csv -o b1.tsv --threads 1` gives 3/3 rows `NA 0.0000 ... 0 0 0`, exit 0. The same command with `--threads 3` gives `I-Y6356`, `J-FTF81510`, `J-FTF81510`. Outputs: `PD/b1.tsv`, `PD/b3.tsv`.
- Evidence: reviewer-verified.
- Fix: use `_load_snp_database(snp_db)`. Add a CLI test that runs `batch` with a GFF-format fixture at threads=1 and threads=2 and asserts identical TSVs. Also exit non-zero when every sample is NA.

### P0-2. `classify_batch()` ignores `bayesian=True` and always returns heuristic calls
- `src/yallhap/classifier.py:430-454`
- `classify_one` always calls `_score_haplogroups` + `_find_best_haplogroup` and never `_classify_bayesian`. A classifier built with `bayesian=True` silently returns heuristic results with `posterior=None` and an empty credible set.
- Measured on `s10` (10 samples): Bayesian `classify_batch` returned `posterior None` for all 10 and calls identical to the heuristic batch (`bayes batch == heuristic batch: True`). Per-sample Bayesian `classify()` on the same samples differed in 5/10 (for example truth `E-FT209693`: Bayesian `classify()` gives `E-FT209693`, `classify_batch(bayesian)` gives `E-Y14891`). Command: `python PD/bench2.py refdata PD s10`.
- Impact beyond the API: every validation and benchmark script that reports "Bayesian" accuracy calls `classify_batch`: `scripts/run_benchmarks.py:437,443,764`, `scripts/validate_isogg.py:201`, `scripts/validate_aadr_stratified.py:268`, `scripts/validate_isogg_subset.py:181`, `scripts/power_analysis_ancient.py:234`, `scripts/gather_validation_and_comparative_data.py:479`, `scripts/test_coalescent_priors.py:112,119`. Any Bayesian-vs-heuristic comparison produced this way (including `validation_*.json` and manuscript tables, if they came from these scripts) compares the heuristic with itself. This should be re-run before anything else is published.
- Evidence: reviewer-verified (API and code path). Whether the committed `validation_*.json` files came from this path: suspected, not traced.
- Fix: route `classify_one` through the same per-sample function as `classify()`, for example a single `_classify_variants(variants, sample)` used by `classify`, `classify_batch` and `classify_from_bam`. Add an equivalence test: for every sample, `classify_batch(...)[i].to_dict() == classify(vcf, s).to_dict()` in both modes.

### P0-3. `classify_batch()` skips the DP/GQ filters and drops AD, so it disagrees with `classify()`
- `src/yallhap/classifier.py:396-425` (compare `_read_variants`, 723-739)
- The batch reader builds `Variant` objects without applying `min_depth` / `min_quality` and without `allele_depth`. Low-depth or low-GQ calls that `classify()` discards are used in batch, and the AD-based weighting is lost (relevant once P0-2 is fixed). Its Y-contig list also lacks `"chry"`, which `VCFReader.Y_CHROMS` includes.
- Measured: the 9 terminal SNPs of `J-FTF81510` set to DP=5 (`A_lowdp.vcf.gz`, min_depth=10): `classify` gives `J-BY68767` (filtered, correct behaviour); `classify_batch` gives `J-FTF81510`. Same with GQ=3 (`A2_lowgq.vcf.gz`). Command: `python PD/bugs.py refdata PD`.
- Evidence: reviewer-verified.
- Fix: share one record-to-variant routine (`VCFReader._record_to_variant` plus the filters) between both paths. This also covers the missing `chry`.

### P0-4. `batch -r t2t --threads N>1` silently produces all-NA output
- `src/yallhap/cli.py:76-95` (`_init_worker`), `686-692`
- Worker processes never call `_prepare_t2t_database`, so `position_t2t` is `None` for every SNP and every sample is `NA`, with exit 0. The warning printed ("requires liftover in each worker") describes something the code doesn't do. In contrast, `classify -r t2t` without chain files exits 10 with a clear error.
- Measured: `yallhap batch one.vcf.gz D_perfect.vcf.gz -r t2t --threads 2 ...` gives 2/2 `NA`, exit 0 (`PD/t2t.tsv`). No chain files were present, but the worker path skips liftover whether or not they exist (code-verified).
- Evidence: reviewer-verified (silent NA, exit 0); the "with chains present" case is inferred from code.
- Fix: run `_prepare_t2t_database` in `_init_worker` when `reference == "t2t"`. Better, lift over once and pass a prebuilt cache (see F1).

### P1-1. Bayesian mode counts missing genotypes (`./.`) and third alleles as ancestral evidence
- `src/yallhap/bayesian.py:173-199`, `src/yallhap/scoring.py:157-158`
- `compute_branch_likelihood` treats any variant present at a position whose `called_allele != snp.derived` as ancestral. That includes `genotype=None` (`./.`, which `_read_variants` keeps) and a called allele that is neither ancestral nor derived. Each such site adds `-log((1-e)/e) * weight`, about -6.9, against the branch. The heuristic path treats both cases as missing (`classifier.py:773-775, 803-805`), so the two modes are inconsistent. Joint-called multi-sample VCFs (1000 Genomes, AADR conversions) contain many `./.` per sample.
- Measured (`PD/bugs.py`): the 9 SNPs of leaf `J-FTF81510` and all SNPs of its parent `J-BY68767` set to `./.`. Leaf branch log-likelihood is **-62.10 with ancestral_count = 9**; with the same records absent it is 0.0 with ancestral_count 0. Reported posterior: **0.499 vs 0.1998** for the same call (`J-BY47571`). Third-allele ALT at the leaf SNPs gives Bayesian ancestral_count 9 (LL -62.13), while the heuristic gives missing 9. I did not construct a case where the top call flips. A flip needs `./.` sites to outweigh derived ones on a branch, which is plausible for low-coverage aDNA.
- Evidence: reviewer-verified (likelihood and posterior change); top-call change suspected.
- Fix: in `compute_branch_likelihood`, `continue` when `variant.called_allele is None` or not in `{snp.ancestral, snp.derived}`. Count those separately as missing or discordant.

### P1-2. BAM mode calls a position ancestral when no read carries the ancestral or derived base; multi-allelic positions use the wrong allele pair
- `src/yallhap/bam.py:366-374` (and `316-325`), `src/yallhap/classifier.py:564-568`
- (a) The genotype logic is `elif alt_depth == 0: genotype = 0`. When `ref_depth == alt_depth == 0` but `total_depth > 0` (all reads show a third base or `N`), the site is emitted as `genotype=0`, so `called_allele` is the ancestral base with `depth=total_depth`. That is a confident ancestral call made with zero ancestral reads.
- (b) `classify_from_bam` builds `snp_positions: dict[pos, (anc, der)]` from all 3.2M DB SNPs, so the last DB row at a position wins. 5,613 tree-referenced positions carry more than one distinct (anc, der) pair among tree SNPs alone, for example 2781655 {C>T, C>G} and 2789135 {C>T, T>C}. For a SNP C>G where the dict holds C>T, a sample with G reads gets ref=0, alt=0, so per (a) it is called ancestral. Non-tree DB rows can also overwrite tree rows.
- Measured: `PD/small.bam` with 10 reads showing `T` at an A>G SNP gives `AD(ref,alt)=(0, 0) genotype 0 called A depth 10`. Commands: `python PD/mkbam.py small.bam 1000000 1001000 10 lowq=1000500 third=1000600; python PD/bamtest.py small.bam 1000500 1000600`. Multi-allelic count: `python PD/misc.py refdata`.
- Base-quality filtering is honoured: q2 bases were excluded, `counts None`. That is not a bug.
- Evidence: reviewer-verified.
- Fix: return `None` (missing) when `ref_depth + alt_depth == 0`. Compute genotypes per SNP, not per position: keep `allele_counts` per position and let scoring compare each SNP's own anc/der against the counts. Restrict to tree-referenced SNPs (see P2-4).

### P1-3. `classify --estimate-contamination` always crashes
- `src/yallhap/cli.py:378`
- Calls `classifier._get_variants(...)`, which does not exist (the method is `_read_variants`). The generic `except Exception` turns this into `Error: 'HaplogroupClassifier' object has no attribute '_get_variants'`, exit 99, after the full load and classification.
- Measured: `yallhap classify one.vcf.gz -t ... -s ... --estimate-contamination` exits 99.
- Evidence: reviewer-verified.
- Fix: call `_read_variants` (or a public equivalent). `contamination.py` already has 96% coverage; add a CLI test.

### P1-4. `batch` and `classify` use different default filters
- `src/yallhap/cli.py:188-198` vs `627-662`
- `classify` defaults to `--min-depth 10 --min-quality 20`. `batch` has no such options and gets the classifier default `min_depth=1`. The same VCF gives different calls depending on the subcommand.
- Measured: `A_lowdp.vcf.gz`: `yallhap classify` gives `J-BY68767`; `yallhap batch --threads 3` gives `J-FTF81510` (`PD/b3.tsv`).
- Evidence: reviewer-verified.
- Fix: share option decorators between the two commands. `batch` also lacks `--min-base-quality`, `--isogg`, `--format`, `--sample`, and BAM detection.

### P1-5. `classify_batch` memory grows as samples x all records (12 GB for 1,000 samples)
- `src/yallhap/classifier.py:394-425`
- Every record (not just tree-informative positions), for every sample, becomes a separate `Variant` dataclass held until the end (`sample_variants[sample][pos]`). Cost is about 114 bytes per (sample, site).
- Measured: 100 x 38k gives +593 MB; **1,000 x 83k gives +9,417 MB, 12.1 GB peak, 448 s**. A real 1000 Genomes chrY with about 60k sites and 1,233 males is around 8-10 GB on top of the 2.7 GB reference load. A 10k-sample cohort cannot run.
- Evidence: reviewer-verified (`PD/scale.py m100|m1000 batch`).
- Fix: (1) fetch only tree-informative positions; (2) store genotypes as a compact `numpy.int8` matrix [positions x samples] (plus optional uint16 DP/GQ), about 83 MB for 1,000 x 83k; (3) stream or chunk samples (`vcf.subset_samples(chunk)`) to bound memory. Expected memory reduction is 50-100x.

### P1-6. Startup dominates runtime and memory: the full 452 MB CSV is parsed and indexed on every run
- `src/yallhap/snps.py:148-158, 276-290`, `src/yallhap/classifier.py:318-344`
- Each run builds 3.2M `SNP` dataclasses (no `__slots__`), a name dict, a position dict of lists, and then a second name and position copy in the classifier (`_snp_name_to_pos`, `_snp_name_to_snp`, `_pos_to_snp`, about 660 MB), plus a third name map in `BayesianClassifier.__init__` (`bayesian.py:286-291`). Only 478,271 of 3,197,193 SNPs are referenced by the tree.
- Measured: load 10.2 s plus init 1.7 s, 2.65 GB; end-to-end CLI 15.7 s and 2.67 GB for a 2 s classification. Prototype (`PD/cacheproto.py`, `PD/cacheload.py`): filtering to tree-referenced names and pickling gives a 37 MB file. **Cached startup (pickle load + tree + classifier init) is 1.36 s at 581 MB peak**, with identical `nodes_with_snps` (43,265) and an identical call on `one.vcf.gz`.
- Evidence: reviewer-verified.
- Fix: see F1. Also add `@dataclass(slots=True)` to `SNP`, `Variant` and `Node`, and drop the redundant `_pos_to_snp`/`_node_to_positions` "compat" indexes if unused.

### P1-7. Parallel `batch` multiplies the startup cost per worker
- `src/yallhap/cli.py:76-95, 698-711`
- Every `ProcessPoolExecutor` worker re-parses the CSV and rebuilds the classifier: about 12 s and about 2.7 GB each. `--threads 8` means about 21 GB just for references. With 3 workers on 3 files: 20.0 s wall, 55.4 s user, 2.68 GB max RSS per process.
- Evidence: reviewer-verified (`/usr/bin/time -l yallhap batch ... --threads 3`).
- Fix: load once in the parent and rely on fork copy-on-write (set the `fork` context explicitly on macOS/Linux), or load the F1 cache in each worker (1.4 s / 0.6 GB).

### P1-8. Bayesian SNP statistics are computed over the whole database, not the tree, and are meaningless
- `src/yallhap/classifier.py:675-697`
- Loops over all 3.2M DB SNPs per sample. `informative_tested` is therefore always about 3.2M, and `ancestral` exceeds the number of VCF sites because several DB SNPs share a position. This also costs about 0.5 s per sample.
- Measured (one sample, 410k sites): `SNPStats(informative_tested=3197193, derived=6020, ancestral=531593, missing=2659580)`; the TSV reports `derived 6020, ancestral 531593`. The heuristic for the same sample reports 14 derived on the called node.
- Evidence: reviewer-verified.
- Fix: compute stats from `_haplogroup_snps` along the called path, or from the tree-informative positions.

### P1-9. Bayesian posteriors collapse on variant-only VCFs (the normal single-sample case)
- `src/yallhap/bayesian.py:361-418`
- With no reference calls, every descendant of the true node has the same path log-likelihood (0 added). Posterior mass is spread uniformly over the subtree. In addition, 26,411 of 69,676 nodes have no positioned SNPs and always tie with their parent. The top call survives only because `list.sort` is stable and `tree.nodes` is in DFS insertion order, so the shallowest tied node comes first.
- Measured (`PD/varonly.py`): VCF with only the 2,281 derived sites on the path to R-L21 gives Bayesian call `R-L21`, **posterior 2.56e-04, credible_set_95 of 3,705 haplogroups**. For J-BY68767 (subtree of 10): posterior 0.100, credible set 10. The reported confidence for a correct, unambiguous call is close to 1/|subtree|.
- Evidence: reviewer-verified. The modelling remedy is for the statistics reviewer.
- Fix (algorithmic part): make tie-breaking explicit (prefer the shallowest node among equal-likelihood candidates) rather than dict order. Report posterior aggregated over the clade (P(sample is in subtree of X)), which is the quantity users read. Consider treating positions absent from a variant-only VCF as reference calls only when the user says the VCF is all-sites.

### P1-10. `--prior-type coalescent` is a no-op
- `src/yallhap/bayesian.py:63-77`
- Reads `getattr(node, "_snp_count", None)`, an attribute `Node` never has, so it always falls back to uniform.
- Measured: `compute_coalescent_prior(tree, "coalescent") == compute_coalescent_prior(tree, "uniform")` gives `True` on the real tree (`PD/misc.py`). `scripts/test_coalescent_priors.py` therefore compares uniform with uniform (and via `classify_batch`, heuristic with heuristic; see P0-2).
- Evidence: reviewer-verified.
- Fix: use `len(node.snps)` (after splitting comma groups) as the edge length, and add a test that coalescent differs from uniform on a tree with unequal branch lengths.

### P1-11. Heuristic systematically under-calls terminal branches with fewer than 5 SNPs, even on perfect data
- `src/yallhap/classifier.py:892-899, 908-925`
- The cascade `filter_candidates(0.9, 5) or ...` returns the first non-empty tier, and it requires `derived >= 5` on the candidate node itself. When any node on the path has 5 or more derived SNPs, deeper nodes with fewer than 5 SNPs can never win. Many YFull terminal branches have 1-4 SNPs.
- Measured on noiseless synthetic genotypes (every path SNP derived, every other tree SNP ancestral, DP 30, GQ 99): s10 gives 5/10 called an ancestor, up to 5 levels short (truth `E-FT209693`, call `E-Y14891`); m100 gives 57 exact / 43 ancestor / 0 wrong; m1000 gives 525 exact / 475 ancestor / 0 wrong. Variant-only R-L21 gives `R-P312` (R-L21 has 3 SNPs). The Bayesian path (per-sample `classify()`) got 10/10 s10 samples exact and 29/30 on the first 30 m100 samples (heuristic on the same 30: 18 exact / 12 ancestor).
- Evidence: reviewer-verified. Note: this is a specificity/robustness trade-off. Real data has noise, so whether to change it is a decision for the owner. The behaviour should at least be documented, and the thresholds could be made relative (for example `derived >= min(5, n_snps_on_branch)` combined with `ancestral == 0`).

### P2-1. Threading in `classify_batch` gives no speedup
- `src/yallhap/classifier.py:457-469`
- `ThreadPoolExecutor` on pure-Python CPU work is serialised by the GIL. The VCF read, which dominates, is single-threaded before the pool starts. Results are identical across thread counts, which I checked.
- Measured: s10: threads=1 8.8 s, threads=4 9.5 s; results `to_dict()`-identical (`PD/bench2.py`). m1000: threads=1 447.7 s / +9.4 GB; threads=8 404.9 s / +10.9 GB (10% faster, more memory). Accuracy was identical.
- Evidence: reviewer-verified.
- Fix: use processes (fork after load) over sample chunks, with each process reading its own `subset_samples`. Or vectorise scoring (F2) so threads are unnecessary.

### P2-2. Per-sample `classify()` on a multi-sample VCF is O(samples x records) per call, so looping over samples is quadratic
- `src/yallhap/vcf.py:192-207`, `src/yallhap/classifier.py:495-500`
- pysam decodes all samples of each record even when one is wanted, and `classify()` opens the VCF twice (once only to read the sample name).
- Measured: m100 (38k sites): 0.46 s/sample; m1000 (83k sites): **3.28 s/sample** (`PD/scale.py m1000 single 5`). Looping `classify()` over all 1,000 samples would take about 55 min, against 7.5 min for `classify_batch`.
- Evidence: reviewer-verified.
- Fix: `self._vcf.subset_samples([sample])` in `VCFReader.__enter__`; resolve the sample name inside `_read_variants`.

### P2-3. Per-sample work is proportional to the whole tree, not the observed data
- `classifier.py:741-807` iterates all 43,265 informative nodes per sample (0.59 s). `bayesian.py:346-359` computes branch likelihoods for all 69,676 nodes (1.9 s). `bayesian.py:382-384` calls `path_to_root` for every node, O(N x depth) (0.37 s). `_find_best_haplogroup` recomputes `path_to_root` three times per candidate plus inside the sort key.
- Measured: cProfile in `PD/bench1.py` (numbers above).
- Fix: precompute a node x position incidence (CSR) once. Per sample, build derived/ancestral indicator vectors over the tree positions, so branch counts become two sparse mat-vecs (milliseconds). Accumulate path likelihoods in one DFS (`ll[child] = ll[parent] + bl[child]`), O(N). Expected: Bayesian per-sample cost from about 3 s to well under 0.1 s, excluding I/O.

### P2-4. BAM pileup visits 2.84M DB positions instead of the 410k tree positions; `snp_positions` is rebuilt per call
- `src/yallhap/classifier.py:563-568`, `src/yallhap/bam.py:218-286`
- The range-pileup strategy is right: per-position `pileup()` is 10x slower, and `count_coverage` was not faster at 1.44 s/Mb. But positions come from every DB SNP, so the Python inner loop runs on about 17% of all columns instead of about 2.6%.
- Measured (`PD/bamperf.py`, `PD/bamperf2.py`, 1 Mb at 30x): all DB positions 3.53 s; tree positions only 0.59 s (**6x**); per-position fetch 36.6 s. At 1x: 1.29 s vs per-position 10.4 s. Extrapolated to about 23 Mb of callable chrY at 30x: about 80 s now vs about 14 s with tree positions only. AD values were identical between strategies.
- Fix: build tree-informative positions once in `_build_position_index`. Optionally parallelise by region chunks.

### P2-5. `batch --threads >1` writes rows in completion order
- `src/yallhap/cli.py:704-711` (`as_completed` then `results.append`)
- Output row order depends on scheduling, so two runs can differ byte-for-byte. `classify_batch` already re-orders; the CLI does not.
- Evidence: suspected (code). My 3-file run happened to come out in input order.
- Fix: collect into a dict keyed by input index and write in input order. Also stream rows to disk instead of holding all results.

### P2-6. `--max-tolerance` is accepted and echoed into the JSON output but does nothing; `traverse_with_tolerance` is dead code
- `src/yallhap/cli.py:221-226, 396`, `src/yallhap/classifier.py:20-110`
- `traverse_with_tolerance` / `_build_all_paths` are never called by the package (grep). `_build_all_paths` would also materialise every root-to-leaf path (O(leaves x depth) lists) on each call. The output field `"max_tolerance": 3` implies that a setting was applied.
- Evidence: reviewer-verified (grep).
- Fix: remove the option and code, or wire it in. If kept, replace `_build_all_paths` with a single DFS that carries running totals.

### P2-7. SNP DB ingestion quirks: non-chrY assemblies indexed as GRCh38, duplicate names double-indexed
- `src/yallhap/snps.py:200-209, 276-286`
- 4,006 rows on `CP086569.1` (3,700) and `CM034974.1` (306), which are other assemblies, fall into the "default to grch38" branch and are indexed as GRCh38 coordinates. 40,197 names appear on more than one row (always the same position, which I checked). `_snps` keeps the last one but each copy is appended to the position index, so `get_by_position` returns duplicates and `len()` differs from the index size. None of the non-chrY rows is referenced by the tree (0 of 478,568 found names), so heuristic and Bayesian VCF calls are unaffected. They do enter BAM pileup positions and contamination site sets.
- Evidence: reviewer-verified (`PD/csvstats.py`, `PD/treeref.py`).
- Fix: skip rows whose seqid is not chrY/Y/GRCh38-like; de-duplicate on (name, pos).

### P2-8. T2T liftover index hygiene
- `src/yallhap/snps.py:390-414, 446-451`
- `lift_to_t2t` appends to `_by_position_t2t` without clearing. Lifting twice gives 2 index entries for one SNP (reviewer-verified with an identity chain, `PD/id38.chain`). `compute_all_t2t_positions` computes `snps_needing_lift` but then lifts all SNPs from GRCh37, which would overwrite GRCh38-derived T2T positions and leave stale index entries for SNPs that have both coordinates (suspected; my synthetic GRCh37 chain did not map, so not reproduced). In the CLI path the GFF parser sets only one coordinate per SNP, so impact is limited to simple-format CSVs.
- Fix: pass the subset to lift, and rebuild the T2T index from scratch after lifting.

### P2-9. `_calculate_path_score` decides "same major haplogroup" with a substring test
- `src/yallhap/classifier.py:946-947`: `major = haplogroup[0]; if major in ancestor`. This is a character-in-string test against the whole ancestor name, including the SNP part (for example `"M"` matches `"K-M9"` and `"I"` matches `"HIJK"`). With YFull `X-SNP` names it mostly reduces to "first letter appears anywhere". It only affects qc3, a confidence component.
- Evidence: suspected (code). The effect on calls is likely small.
- Fix: compare `ancestor.split("-")[0][0] == major`, or better, precompute the major clade per node.

### P2-10. Result objects alias tree internals
- `src/yallhap/classifier.py:440, 521, 602, 665`: `defining_snps = self.tree.get(best_hg).snps` returns the tree's own list. A caller who mutates `result.defining_snps` mutates the shared tree, which matters for library users running many samples.
- Evidence: suspected (code).
- Fix: `list(...)` copy, or make `Node.snps` a tuple.

### P2-11. Exit codes and error handling hide failures
- `batch` exits 0 when every sample is NA (P0-1, P0-4). `batch` wraps everything in `except Exception` and exit 99, with no traceback even under a debug flag. `classify` does the same (`cli.py:421-423`), which is how P1-3 surfaces as an opaque message.
- Fix: non-zero exit (or a `--fail-on-na` option) when no sample classified; a `--debug` option that re-raises.

## Determinism notes (checked)

- `classify_batch` threads=1 vs threads=4: identical `to_dict()` for all samples (reviewer-verified).
- Heuristic tie-breaking: `selected.sort(...)` is stable over `haplogroup_scores` insertion order, which is the tree DFS order from JSON. Ties are deterministic given the same tree file, but not principled. Bayesian ties: see P1-9.
- No mutable default arguments found. No module-level state leaks between samples in-process. The `_worker_classifier` global is per-process by design.

## Feature proposals

### F1. Prebuilt, versioned reference cache (`yallhap index`)
Build once from (tree JSON, YBrowse CSV, reference): keep only tree-referenced single-base SNPs on chrY, de-duplicated; precompute per-node position lists, the multi-allelic map, and optionally T2T lifted positions. Store with tree hash + CSV hash + yallhap version. A pickle prototype gives 37 MB and **1.36 s / 581 MB startup vs 11.9 s / 2.65 GB**, with identical results on the test sample. For portability and safety prefer `.npz`/parquet arrays (positions int32, alleles uint8, node CSR offsets) over pickle. Auto-use it when `--snp-db` points to a cache, or cache next to the CSV keyed by hashes. This also removes the T2T per-worker liftover problem (P0-4) and the per-worker load (P1-7).

### F2. Vectorised scoring engine
Node x position incidence matrix (CSR, 43k x 410k, about 0.5M non-zeros). Per sample: int8 genotype-state vector (derived / ancestral / missing, with optional weights from GQ/AD). Branch counts are sparse mat-vecs; path sums are one DFS or a precomputed ancestor matrix. For multi-sample VCFs this becomes one sparse matrix-matrix product over a [positions x samples] state matrix. Expected: per-sample scoring in milliseconds; 1,000 samples bounded by VCF decode time.

### F3. Streaming and parallel multi-sample batch
`yallhap batch --multi-sample cohort.vcf.gz`: fetch only tree positions (tabix region list or a sorted-position filter), decode in sample chunks via `subset_samples`, build the compact state matrix (P1-5), and score per chunk across processes that share the F1 cache. Write TSV/JSONL rows incrementally in input order. Expected: memory O(chunk x positions); 1000 Genomes-scale chrY in about 1-2 minutes instead of about 7.5 min / 12 GB.

### F4. Faster BAM mode
Restrict pileup to tree positions (6x measured), chunk chrY into regions processed in parallel, and keep per-position base counts so that per-SNP genotyping handles multi-allelic sites (fixes P1-2b). Optional `--regions` BED of callable/X-degenerate regions to skip ampliconic sequence. For many BAMs, give `batch` BAM support (it is VCF-only today).

### F5. Golden regression suite on the real tree
Package a small fixture generator like `PD/mkvcf.py` (real tree, synthetic genotypes, truth) and assert: `classify == classify_batch` (both modes), thread/process invariance, VCF vs equivalent BAM agreement, CLI `classify` vs `batch` agreement, and accuracy floors on noiseless data. Every P0 above would have been caught by one of these. A minimal tree+DB subset (a few hundred nodes) would let it run in CI in under 10 s.

### F6. Small wins
`slots=True` dataclasses (`SNP`, `Variant`, `Node`); read the tree once without `content.decode` copies; `SNPDatabase.positions` builds three 3M-element sets per call (used by contamination), so cache it; `ISOGGMapper.from_isogg` is a linear scan, so invert the map once; `classify_from_bam` rebuilds `snp_positions` from 3.2M SNPs on every call.
