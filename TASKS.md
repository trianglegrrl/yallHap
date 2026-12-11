# yallHap Review Tasks

Merged findings from five reviewers (2026-10-28), against `d94e484` (v1.0.1).
Tracker: see the linked artifact. Status lives there; this file is the source list.

Evidence: `reviewer-verified` = a reviewer ran it and saw the failure; `suspected` = from reading the code.

## Decisions

- Licence becomes **MIT** (2026-10-28), for the code and the pipeline glue alike (D4, D7). Earlier releases stay under PolyForm Noncommercial.
- Every Bayesian-vs-heuristic number is **withdrawn and re-run** (2026-10-28, C1) once A2, A3, A4, A7 and A10 land.
- **`--max-tolerance` gets wired in** (2026-10-28, B6): a correct contradiction-tolerant traversal in ancient mode, replacing the dead `traverse_with_tolerance`.
- **A13 decided** (2026-10-28): the heuristic first looks for a fully supported branch: backbone >= 0.9, at least 90% of called branch SNPs derived, and `derived >= max(2, min(k, distinct positions))`, with k = 3 as a placeholder until C1. The deepest such branch wins; otherwise the old count tiers apply. A 1-SNP branch is never called on its own evidence: with no floor, 2% call error put 16/150 simulated samples on the wrong lineage.
- **2.0.0 requires everything on this tracker** (2026-10-28), including CI that runs the Nextflow and Snakemake workflows for real (L9), every CLI option available in both (L10), and a skill built with /skill-creator using progressive disclosure, tested and validated (N2).
- **2.0.0 ships after a reduced list** (2026-12-02, replacing the line above): D1, D2, D3, D6, D4/D7/L3, G1, G4, L1, L2, L4, L6, L8 and C9, then the release itself (L11). Everything else follows in 2.0.x and 2.1: F, H, I, O, N, K, L5, L7, L9, L10, G2, G3, G5, G6, G7, C4-C8, C10, C11, M2, M3, M5. The release notes state the slow batch performance and the over-confident posteriors on sparse data (G5).
- **The history rewrite is pushed with the 2.0.0 release** (2026-10-28, L11), not before: force-pushing main and tags changes the old tag SHAs and the 1.0.1 tarball checksum bioconda pins.
- Order: (1) wrong results A3, A4, A2, A7, A5, A6, A1, A11, A12, A9, A10, A14, A15, A16, A17, A18, B6, each with a failing test first (K1, K2); (2) crashes B; (3) reference data E; (4) re-run C1 on AADR v66.p1 (O2), then C2-C11; (5) honest reporting G; (6) structure I and performance F; (7) docs D, skill N, packaging L; (8) features H, O.
- **2.1.0: short README, the reference in `docs/`, and the agent skill** (2026-12-10): D8, N1 and N2, released as 2.1.0 because `install-skill` is a new command. popmix's README is the model. The suite paragraph names eveHap and popmix. The readability pass covers only the files this work touches. O3 and an `AGENTS.md` wait. Tracker: https://claude.ai/artifact/GrHoEhQ4oM6suAMaNH2RxA
- Reviewers: PG population-genetics bioinformatician, PR emeritus professor of statistical genetics, PD CS postdoc, AI AI-built-code expert, SR security/reliability/release engineer. Full reports are in `docs/review/2026-10-28/`.

## A. Wrong results (P0)

- [ ] **A1** T2T liftover uses chains that point the wrong way _(SR, PG; reviewer-verified)_  
  `scripts/download_liftover_chains.py:22-26` downloads `chm13v2-grch38.chain` (T2T to GRCh38) and saves it as `grch38-chm13v2.chain`, which `cli.py:451` and `snps.py:395` use to lift GRCh38 to T2T. M269 GRCh38 20,577,481 lands on 19,670,919; correct T2T is 21,452,686. Same for hg19. End to end, a T2T VCF gives R-L151 with the right chain and NA with the shipped one. Fix: download `grch38-chm13v2.chain` and `hg19-chm13v2.chain`, pin sha256, check the chain's chrY tName size on load, honour the `-` strand (reverse-complement alleles), reject multi-hit conversions, report how many SNPs failed to lift, and test M269/L21/P312 against known CHM13v2 coordinates. Lead checked the script and CLI paths.
- [ ] **A2** `classify_batch` ignores Bayesian mode, depth/quality filters and AD _(PR, PD, AI, PG; reviewer-verified)_  
  `classifier.py:430-434`: `classify_one` always calls the heuristic `_score_haplogroups`/`_find_best_haplogroup`; `self.bayesian` is never read, `min_depth`/`min_quality` are never applied, `allele_depth` is never set, and the Y-contig list lacks `chry`. PR found no commit where it ever ran Bayesian. Same VCF: `classify` gives R-L21 (posterior 0.4995), `classify_batch(bayesian=True)` gives R-S461 with posterior None. Fix: one per-sample pipeline shared by `classify`, `classify_batch` and `classify_from_bam` (see I1), plus an equivalence test in both modes (K2). Lead confirmed the code path.
- [ ] **A3** Bayesian likelihood counts no-calls and third alleles as ancestral evidence _(PG, PR, PD; reviewer-verified)_  
  `bayesian.py:173-199` via `scoring.py:157`: `is_derived = called_allele == snp.derived`, so `./.` (called_allele None) or a third allele takes the ancestral branch at -3.45 to -6.9 log units. AADR VCFs from `eigenstrat_to_vcf.py` write `./.` for every missing call. With 93% no-calls, 30/30 simulated samples came back `ROOT` at posterior 1.0, exit 0, while the heuristic got all 30 right. Fix: skip `None` and non-{anc,der} calls in the likelihood (tri-state score), add `./.` regression tests, report all-missing as no information.
- [ ] **A4** SNP synonyms are counted as independent observations _(PG; reviewer-verified)_  
  `classifier.py:330-344` and `bayesian.py:293-305` add one entry per synonym name (`L21/M529/S145`) with no de-duplication by position. R-M269 has 304 entries at 106 positions. A VCF with one record calls J-Y8975 (depth 44) at confidence 1.0 with derived=4; the Bayesian branch logLR is +27.61 instead of +6.90. Fix: key node indices by distinct position, keep synonyms for display only, then re-tune the derived>=3/5 tiers (A13).
- [ ] **A5** `batch` at the default `--threads 1` loads an empty SNP database and returns NA for everything _(PD, AI, SR; reviewer-verified)_  
  `cli.py:667` uses `SNPDatabase.from_csv`, which reads the YBrowse GFF CSV as 1 SNP with 0 positions; `classify` and the parallel path use `_load_snp_database`. All rows NA, exit 0; `--threads 2` gives real calls. The README Python example (`README.md:277`), Snakefile and Nextflow module use the same default. Fix: one loader (I3) that fails on 0 SNPs; CLI test at threads 1 and 2.
- [ ] **A6** `batch -r t2t` with more than one thread returns NA for everything _(PD, AI, SR; reviewer-verified)_  
  `cli.py:76-95`: `_init_worker` never calls `_prepare_t2t_database`, so workers have no T2T positions; exit 0. The warning text implies the liftover happens. Fix: lift once in the parent (or from the F1 cache) and share it; do after A1.
- [ ] **A7** `--transversions-only`, `--damage-rescale` and the ancient damage filter do nothing under `--bayesian` _(PG, PR, AI; reviewer-verified)_  
  `classifier.py:620-721`: `_classify_bayesian` never reads them; results are byte-identical with and without. This is the `bayesian_tv` validation arm and the README's strictest aDNA mode. Fix: one site-eligibility filter applied before either scorer; until then, reject the combination.
- [ ] **A8** Deamination is modelled only when it fakes a derived allele _(PG; reviewer-verified)_  
  `classifier.py:809-812`, `scoring.py:172-175` handle C>T/G>A creating a false derived call, not a real derived C/G deaminating to read as ancestral at T>C/A>G sites (105,908 sites, 26% of markers). At 30% damage, Bayesian `--ancient` stays on the true path for 23/30 samples; the heuristic manages 30/30. Fix: damage-aware likelihood for ancestral calls at susceptible polarities; per-sample damage rate (H3).
- [ ] **A9** ISOGG mapping emits labels from the wrong clade _(PG; reviewer-verified)_  
  `isogg.py:255-256` accepts a single-candidate SNP before checking the clade hint (`R-DF90` maps to `I2b`); `:284-292` breaks ties by longest string (`NO` maps to `I2a1b1a2b1a2a1a1a1a2`). Against AADR v62's paired YFull/ISOGG calls: 53 samples with the wrong major clade, 165 other mismatches. Fix: enforce the clade constraint always, prefer the node's own SNP then the modal label, emit no label when clades disagree; regression test from the AADR pairs.
- [ ] **A10** The coalescent prior is identical to the uniform prior _(PG, PR, PD, AI; reviewer-verified)_  
  `bayesian.py:63-77` reads `node._snp_count`, which `Node` never has, so it falls back to uniform (max difference 0 over 69,676 nodes). The only test patches the attribute in and its sum check lacks `abs()` (`tests/test_bayesian.py:678-688`). Fix: edge length from distinct mapped positions per node (after A4); name it honestly (`edge-length`); real-tree test that it differs from uniform.
- [ ] **A11** BAM mode calls ancestral when no read shows either allele, and uses the wrong allele pair at multi-allelic sites _(PD, SR, PG; reviewer-verified)_  
  `bam.py:315-325,366-375`: `ref_depth == alt_depth == 0` with reads present gives genotype 0 (ancestral), and ties go ancestral. `classifier.py:564-568` keys `snp_positions` by position so the last DB row wins; 5,613 tree positions carry conflicting pairs. Fix: missing when ref+alt is 0; per-SNP genotyping from per-position base counts; build positions from the tree only (F7).
- [ ] **A12** Heterozygous calls on chrY are resolved by GT field order _(PG; reviewer-verified)_  
  `vcf.py:224-227` takes `gt[0]`, so `0/1` with AD 1,19 reads as ancestral and `1/0` as derived. A sample with 19 of 20 derived reads on its terminal branch was called one level short. Fix: resolve from AD with an explicit threshold or treat as no-call; count het sites as a QC field (G6).
- [ ] **A13** Heuristic stops short of terminal branches with fewer than 5 SNPs _(PD, PR, AI; reviewer-verified)_  
  `classifier.py:892-900`: the tiers require derived>=5 on the candidate node itself, so if any ancestor has 5, terminal branches with 1-4 SNPs never win. On noiseless data the exact node is recovered for 32-57% of samples (PR 32/100, PD 525/1,000); the rest are ancestors, at confidence ~0.98. Consistent with PR finding 42 of 50 AADR 'wrong' calls are correct ancestors. **Decision for the owner** (specificity vs robustness): proposed path-level evidence with `derived >= min(k, branch SNPs)` and no contradictions. Re-tune after A4.
- [ ] **A14** Bayesian posteriors are spread over paragroup twins and unobserved subtrees; ties broken by dict order _(PR, PD, AI; reviewer-verified)_  
  `bayesian.py:361-444`: hypotheses are all 69,676 nodes; 25,918 `*` paragroups and ~26k SNP-less nodes tie with their parent. A perfect R-L21 sample gives R-L21 0.4995 / R-L21* 0.4995; a variant-only VCF gives posterior 2.6e-4 with a 3,705-node credible set. The shallowest tied node wins only because `sort` is stable. Fix: hypotheses over informative branches (merge `X*`), explicit tie-breaking, clade-level posteriors (G3).
- [ ] **A15** `--ancient` without `--bayesian` keeps `--min-depth 10`, so typical aDNA returns a bare NA _(PG; reviewer-verified)_  
  `cli.py:285-299` relaxes depth/quality only when both flags are set. `--ancient` gives NA with 0 informative sites; `--ancient --min-depth 1` gives E-M2 from 446 sites. The override detection compares to literal defaults, so an explicit `--min-depth 10` is overridden too (use `ctx.get_parameter_source`). Fix: relax for `--ancient` alone; report how many sites each filter dropped.
- [ ] **A16** A wrong build or reference returns NA with no diagnosis _(PG, SR, PD; reviewer-verified)_  
  `snps.py:160-170` defaults any unrecognised seqid to GRCh38 (4,006 rows on other assemblies `CP086569.1`/`CM034974.1` are indexed as GRCh38; 40,197 duplicate names double-indexed). An hg38 DB with `-r grch37` gives NA 0.0, indistinguishable from an uninformative sample. Fix: fail fast when no tree node has indexed positions for the chosen build; check the VCF chrY contig length against the build (hg19 59,373,566 / hg38 57,227,415 / CHM13 62,460,029); skip non-chrY rows; de-duplicate (name, pos).
- [ ] **A17** `batch` and `classify` use different default filters _(PD, AI; reviewer-verified)_  
  `classify` defaults to min-depth 10 / min-quality 20; `batch` has no such options and gets the constructor default 1. The module-level `classify()` defaults to 10 and the README says 1. Same VCF, different calls by subcommand. Fix: shared option set and one `ClassifierConfig` (I1).
- [ ] **A18** Malformed and polarity-conflicting SNP records are used as-is _(PG; reviewer-verified)_  
  97 database SNPs have ancestral == derived and always score derived. 347 (GRCh38) / 447 (GRCh37) node-positions have synonyms with opposite polarity (e.g. A00 chrY:7,038,148: `FGC25408 T>C` vs `V4393 C>T`). Fix: drop or quarantine at load with a report.

## B. Crashes, silent failures and input handling (P0)

- [ ] **B1** `--estimate-contamination` always crashes _(PG, PR, PD, AI, SR; reviewer-verified)_  
  `cli.py:378` calls `classifier._get_variants`, which doesn't exist (`_read_variants` does); a `# type: ignore` hid it from mypy and the CLI tests mock the classifier. Exit 99 after the classification finishes, nothing written. Fix the call, remove the ignore, add an unmocked CLI test.
- [ ] **B2** Contamination estimator is biased toward zero and compares the wrong alleles; no BAM support _(PG; suspected)_  
  `contamination.py:54-89` averages minor-allele fractions over all sites including monomorphic ones, uses AD[0]/AD[1] regardless of which alleles they are, and has no interval; BAM input prints 'not yet supported'. Fix: ML rate over sites where the called path predicts the allele, with a binomial CI and site count; BAM support. Hide the flag until then.
- [ ] **B3** Downloads leave truncated files that later count as valid; http; no checksums _(SR; reviewer-verified)_  
  `cli.py:751-791,860-881` and `scripts/download_*.py`: a truncated transfer leaves a 0-byte file that the next `download` skips; a response without Content-Length crashes `click.progressbar`; YBrowse is fetched over `http://` although https serves the same file (same ETag); no size or sha checks; `--force` re-downloads everything. Fix: `.part` + `os.replace`, https, size/sha checks, retries with Range resume, re-fetch only failures.
- [ ] **B4** `batch` output can't be joined to inputs and one bad file loses everything _(SR, PD; reviewer-verified)_  
  `cli.py:627-748`: rows written in `as_completed` order (two orders seen over three runs); no input-path column; one unindexed VCF gives exit 99 and no output at all; zero inputs with threads>1 crashes; all-NA exits 0 while `classify` exits 1. Fix: input order, `input`/`status`/`error` columns, keep going by default, non-zero exit if any row failed.
- [ ] **B5** Exit codes and errors hide what went wrong _(SR, PD; reviewer-verified)_  
  A garbage or HTML SNP DB looks like a real no-call (exit 1, NA); Ctrl-C exits 1 instead of 130; an unwritable `-o` fails only after the 12 s run; unindexed VCF/BAM errors don't say how to index; everything else is exit 99 with no traceback. Fix: input errors for empty DBs, 130 on SIGINT, check output early, actionable messages, `--debug`, exit codes in `--help`.
- [ ] **B6** `--max-tolerance` does nothing but is written into the output _(PG, PR, PD, AI, SR; reviewer-verified)_  
  `cli.py:221-226,396`: parsed, never passed on, echoed as `"max_tolerance"` in JSON; `traverse_with_tolerance` (`classifier.py:20-110`) is called only by tests, and its own logic favours the deepest heavily-genotyped path. **Decided 2026-10-28: wire it in.** Replace `traverse_with_tolerance` with a correct contradiction-tolerant traversal used by ancient mode, with tests that the call changes with the tolerance.
- [ ] **B7** ISOGG and liftover files are looked up relative to the working directory _(SR, AI; reviewer-verified)_  
  `cli.py:338,442-445`: `--isogg` only finds `./data/isogg_snps_grch38.txt`, so `download -o elsewhere` breaks it; the chain fallback resolves to `site-packages/../data/liftover`; the error points at `scripts/`, which isn't installed; `download` doesn't fetch chains; `--isogg-db` without `--isogg` is silently ignored. Fix: `--data-dir`/`YALLHAP_DATA` defaulting to `platformdirs`, `download --t2t`.

## C. Published claims and validation (P0, paper)

> Five of five reviewers found that `classify_batch` never runs the Bayesian model; every validation script uses it. All Bayesian-vs-heuristic numbers in README, VALIDATION_TESTING and the Zenodo manifest are heuristic output until C1 re-runs them.
> Validation inputs (1kG, AADR, gnomAD VCFs) are not on this machine, so no reviewer could re-run the published benchmarks. C1 needs them (razorback or the Zenodo draft).
> Order matters: A2, A3, A4 and A7 must land before C1, or the re-run reproduces known bugs (A3 alone turns sparse ancient samples into ROOT at posterior 1.0).

- [ ] **C1** Re-run every Bayesian-vs-heuristic and prior comparison after the A fixes _(PR, PD, AI, PG; reviewer-verified)_  
  Affected: README 90.7% vs 88.3% (AADR), '+12-24 pp at 4-10%', '71.7% vs 52.4%', 'both modes identical on modern samples' (identical because identical code; doc tables show identical runtimes 314/314, 1,508/1,508, 1,367/1,367 s), VALIDATION_TESTING tables, Zenodo `coalescent_prior_comparison.json`. PR's reading: the AADR gain compares transversions-only with damage-filtered transitions inside the heuristic (inferred). Needs A2, A3, A4, A7, A10 first, and the validation VCFs.
- [ ] **C2** Benchmark scripts don't parse; others fail `--help` _(AI, PR; reviewer-verified)_  
  `run_benchmarks.py:1195-1196,1212-1213` and `gather_validation_and_comparative_data.py:1491-1492` are IndentationErrors since 8560407 (CI lints only src/tests). `validate_aadr_stratified.py:406` has a bare `%` in help; `calculate_significance.py` imports undeclared scipy; `validate_isogg_subset.py` and `prep_for_zenodo.py` run on import with hard-coded paths. 53 ruff errors in `scripts/`.
- [ ] **C3** Headline numbers disagree with each other and the documented commands can't produce them _(PR; reviewer-verified)_  
  AADR bins sum to 7,343 not 7,333 (1-10% is 1,204 in one table, 1,214 in another); three AADR headline sets (1,991 @ 88.65%, 2,000 @ 86.8%, 7,333 @ 88.3/90.7%); gnomAD n given as 1,231, 200 and 10, with a CI that is exactly 200/200; 1kG CI upper bound 100% for 1230/1233 (Clopper-Pearson 99.29-99.95%); default samples-per-bin 300/100 can't give n=7,333; nothing writes the two root results JSONs; results dated v0.2.0; Table S3 shows +6.6 to +23.8 pp, not +12-24.
- [ ] **C4** Accuracy is first-letter match, defined differently per script; ROOT scores correct for every R sample _(PR; reviewer-verified)_  
  `run_benchmarks.py:360-365,722-727,772-777`, `validate_aadr_stratified.py:290-296`, `get_major_clade` elsewhere; NA handling differs in each. 42 of 50 listed AADR 'wrong' calls are correct ancestors; exact match is 8.84% (1kG), 7.3% (AADR), 20.1% (ISOGG). `ROOT (Y-Chromosome "Adam")` starts with R and the exclusion matches only `"ROOT"`. Fix: one tree-aware module: exact / ancestor (+depth deficit) / descendant / incompatible / no call, truth mapped by defining SNP, CIs for each.
- [ ] **C5** Frame results as concordance with published calls, and add an independent evaluation _(PR; suspected)_  
  Poznik 2016 called the same 1kG genotypes yallHap reads; gnomAD samples are the same men; AADR labels come from mixed pipelines on the same captures; YFull's tree likely includes these genomes. Fix: call it concordance; add down-sampled high-coverage samples (truth = full-coverage call) and coverage-response curves.
- [ ] **C6** Significance tests use an unpaired test on paired data, reconstructed counts, no correction _(PR; reviewer-verified)_  
  `calculate_significance.py:38-109`: pooled two-proportion z on the same samples, counts rebuilt from rounded percentages, 27 tests uncorrected. The 4-10% gap survives exact McNemar, but it isn't Bayesian vs heuristic. Fix: per-sample paired outcomes, exact McNemar + Holm, paired CI.
- [ ] **C7** The validated configuration isn't what users run by default _(PR; suspected)_  
  Validation went through `classify_batch` with no depth filter; `classify` defaults to min-depth 10 / GQ 20 and 1kG is ~4x. Validate the defaults (or change them) and store full CLI args in every results JSON.
- [ ] **C8** One command regenerates every published number _(PR, AI; reviewer-verified)_  
  `make validate` (or a workflow) writing `results/*.json` with yallHap version, git SHA, tree hash, SNP DB hash, CLI args, n, exclusions and CI method; doc tables rendered from the JSON; CI fails if docs and JSON disagree. Replaces hand-edited tables.
- [ ] **C9** Re-issue the Zenodo bundle _(SR, PR, AI; reviewer-verified)_  
  v4 likely ships the inverted chains (A1; check the archive's chain header tName size), the uniform-vs-uniform prior comparison, results from the wrong code path, and lists two scripts that don't exist (`generate_isogg_mismatch_table.py`, `generate_assets.py`). Poznik DOI fixed 2026-10-28.
- [ ] **C10** ISOGG 'compatible' 96.3% is a lenient prefix metric with a post-hoc density cutoff _(PR; suspected)_  
  `run_benchmarks.py:84-117`: exact 20.1% + prefix either direction 76.2%. Report tree-relation categories and depth difference, with and without the >=4% cutoff.
- [ ] **C11** `power_analysis_ancient.py` is a selective-accuracy curve, not a power analysis _(PR; suspected)_  
  Rename, and re-run after A2/G1: through `classify_batch` it thresholds heuristic confidence, which is ~1 regardless of evidence.

## D. Release blockers: docs, versions, dead code (P0)

- [ ] **D1** README exit codes, CLI reference and BAM docs are stale _(AI, PR; reviewer-verified)_  
  `README.md:376-385` still documents exit 2 (removed in d94e484); `README.md:396-450`: `VCF` not `INPUT_FILE`, `--min-depth` default 1 (is 10), `--min-quality` described as base quality (is GQ), ten options missing, `batch` missing three, `download` lists 3 files (writes 5); `grep -i bam README.md` finds nothing. Fix: generate the reference from `--help` with a test that diffs it.
- [ ] **D2** Smaller docs-vs-code drift _(AI; reviewer-verified)_  
  `aggressive` is 75% not 80% (`ancient.py:283`); QC4 is not a posterior in heuristic mode; `snp_stats` covers only the called node; the root is `ROOT (Y-Chromosome "Adam")`; Bayesian called both Experimental and Recommended; contamination docstring says C>T/G>A (excludes all transitions); REFERENCE_DATA names `ybrowse_snps.csv`/`_hg19.csv`; `--sample` ignored for BAM; `Classifying x.bam(BAM)` spacing.
- [ ] **D3** Version metadata disagrees _(AI, SR; reviewer-verified)_  
  pyproject, `__init__`, `--version`, tag v1.0.1 and bioconda say 1.0.1; `conda/meta.yaml` and the Docker label say 0.4.0; VALIDATION_TESTING says v0.2.0; classifier still 'Beta'; no CITATION.cff; README BibTeX has no version or DOI. Fix: single-source the version, CITATION.cff with the Zenodo concept DOI.
- [ ] **D4** Pipeline files say MIT; the project is PolyForm Noncommercial _(SR, AI; reviewer-verified)_  
  `pipelines/nextflow/main.nf:9`, `pipelines/nextflow/README.md:132-134`, `pipelines/snakemake/Snakefile:10`, `pipelines/snakemake/README.md:140-142`. **Decided 2026-10-28:** everything becomes MIT (D7).
- [ ] **D7** Relicense to MIT _(decision; suspected)_  
  Replace `LICENSE`; update `pyproject.toml` (SPDX `MIT`, see L3), README licence section and badge, `ZENODO_MANIFEST.md` licence table, `scripts/prep_for_zenodo.py`, and the pipeline headers. Note in the README and CHANGELOG that releases up to 1.0.1 were PolyForm Noncommercial. Needs confirmation that every copyright holder agrees, including any claim from the employer of the commit address `alaina@precisionnutrition.com` (27 commits).
- [ ] **D5** Remove dead code _(AI, PD; reviewer-verified)_  
  Zero callers: `BayesianClassifier._get_leaf_haplogroups`/`_get_all_haplogroups`, `use_haplogroup_prior`, `ISOGGMapper.from_isogg`, `SNPDatabase.from_ybrowse_vcf`, `VCFReader.iter_variants_at_positions`/`get_variant_at_position`, `read_vcf`, `_node_to_positions`/`_pos_to_snp`, `VariantScore.log_likelihood`. Tests-only: `DamageFilter`, `TransversionOnlyFilter`, `read_bam_variants`, `is_contaminated`, `to_isogg_from_snps`, several helpers. `validation.py` belongs with the scripts. Decide per item with B6.
- [ ] **D6** Module-level `classify()` is half-finished and exported _(AI; reviewer-verified)_  
  `classifier.py:1014-1063`: docstring says it loads defaults; code raises 'not yet implemented'; misses several options. Implement on `ClassifierConfig` or drop from `__all__`.
- [ ] **D8** The README is 3,499 words and mixes a tutorial, a reference and the validation _(decision; reported)_  
  Bring it to popmix's standard (about 1,400 words): what it does, install, a quick look with real output, how much to trust it, the agent skill, building, citation. Move Usage, Ancient DNA, Bayesian and Pipeline Integration to `docs/guide.md`; Output Format, Exit Codes and Confidence to `docs/output.md`; Python API to `docs/python-api.md`; the concordance prose to `docs/validation/README.md`. Each README check in `tests/test_docs.py` moves with its section, and every `yallhap` command in the docs runs in the tests. Links in the README are absolute, as it is the PyPI page.

## E. Reference data: current, versioned, verifiable (P0)

> As of 2026-10-28: YFull is at release 14.06.0 (2026-09-22); the shipped snapshot is Dec 2025. YBrowse hg38 is regenerated daily; hg19 is frozen at 2017-12-17. pathPhynder's ISOGG list is from 2021-11-08.

- [ ] **E1** Update the YFull tree and report its release number _(PG; reviewer-verified)_  
  Current YFull release is 14.06.0 (2026-09-22, `current_version.txt`); the validated snapshot is Dec 2025, and 623 AADR v62 YFull names are missing from it. `tree_version` prints a hash but no release. Fix: pin and print the release; re-validate after updating.
- [ ] **E2** Replace the 2017 GRCh37 SNP file _(PG; reviewer-verified)_  
  `snps_hg19.csv` is frozen at 2017-12-17: 301,775 SNPs covering 22,744 tree nodes, vs 3,197,193 / 43,265 for hg38. GRCh37 is the build used for the headline 1kG and AADR validation. Fix: lift the current hg38 set to GRCh37; warn when the 2017 file is used; state per-build counts and dates in output and REFERENCE_DATA.
- [ ] **E3** Versioned, checksummed reference bundle recorded in every result _(SR, PG; reviewer-verified)_  
  Tree from `master`, YBrowse regenerated daily (grew 408 to 452 MB during the review), ISOGG from `master`; the output records only a tree hash. Fix: `yallhap download --bundle YYYY.MM` from a manifest (URL, sha256, size, source date) mirrored on Zenodo; refuse to mix incompatible snapshots; write `reference_bundle`, `snp_db_sha256`, `chain_sha256` into results.
- [ ] **E4** ISOGG output: separate the 'unmapped' marker and handle composite labels _(PG; reviewer-verified)_  
  `isogg.py:388` appends `~` to the YFull name when unmapped, colliding with ISOGG's own approximate-placement `~` (4,064 genuine, 2 fallback). 303 list entries use `AorB` (e.g. `P1orK2b2a`) and pass through verbatim. Fix: `isogg_status: unmapped` field instead of decorating names; parse composites as ambiguous. Note the ISOGG list itself dates from 2021-11-08.
- [ ] **E5** A correct T2T-CHM13v2 marker set _(PG; suspected)_  
  After A1: ship lifted T2T positions in the reference bundle with strand handling and failure counts, so T2T support can be claimed. Depends on A1, E3.
- [ ] **E6** Publish the first reference bundle and accept `--bundle YYYY.MM` _(decision; reported)_  
  E3 added `bundle create` and `download --bundle <manifest>`, but no bundle is published yet. Upload the 2026.10 snapshot (YFull 14.06.0, YBrowse GRCh38 of 2026-10-28, lifted GRCh37, hg38ToHg19 chain, ISOGG lists) to a Zenodo record, then let `--bundle 2026.10` resolve to it, and make it the one C1 is re-run on. Needs the owner's Zenodo account.

## F. Performance and scalability (P1)

> Measured baseline: 15.7 s and 2.67 GB per single-sample CLI run, ~80% of it loading YBrowse; batch of 1,000 samples x 83k sites peaks at 12.1 GB and 448 s.

- [ ] **F1** Prebuilt reference cache (`yallhap index`) _(PD, SR, AI; reviewer-verified)_  
  Each run parses the 452 MB CSV (10.2 s, ~2 GB) though the tree uses 15% of its SNPs. A prototype keeping only tree-referenced, de-duplicated chrY SNPs cut startup to 1.36 s / 581 MB from 11.9 s / 2.65 GB with identical calls. Use `.npz`/parquet keyed by tree + DB + version hashes, not pickle. Also fixes A6 and F3.
- [ ] **F2** Bound `classify_batch` memory _(PD; reviewer-verified)_  
  `classifier.py:394-425` holds a `Variant` per sample per record: 1,000 x 83k sites peaks at 12.1 GB, 448 s. Fix: fetch tree positions only, int8 [positions x samples] state matrix, chunk with `subset_samples`; expected 50-100x less memory.
- [ ] **F3** Parallel workers each reload the reference _(PD; reviewer-verified)_  
  `cli.py:76-95,698-711`: ~12 s and ~2.7 GB per worker; `--threads 8` is ~21 GB of references. Fix: fork after load or load the F1 cache per worker (1.4 s / 0.6 GB).
- [ ] **F4** Vectorised scoring _(PD; suspected)_  
  Per sample the heuristic walks 43,265 nodes (0.59 s) and Bayesian computes 69,676 branch likelihoods (1.9 s) plus O(N x depth) `path_to_root` (0.37 s). Node x position CSR incidence, sparse mat-vecs, one DFS for path sums; expected milliseconds per sample.
- [ ] **F5** Threads give ~10% speed-up _(PD; reviewer-verified)_  
  `classifier.py:457-469` uses a ThreadPoolExecutor on GIL-bound work: 1,000 samples 447.7 s at 1 thread, 404.9 s at 8 (more memory). Results identical. Use processes over sample chunks, or F4.
- [ ] **F6** Per-sample `classify` on multi-sample VCFs decodes every sample _(PD; reviewer-verified)_  
  `vcf.py:192-207`: 3.28 s/sample on 1,000 x 83k (~55 min for all), and `classify()` opens the VCF twice (`classifier.py:495-500`). Use `subset_samples([sample])` and resolve the name in one pass.
- [ ] **F7** BAM pileup visits every DB position instead of tree positions _(PD; reviewer-verified)_  
  `classifier.py:563-568`, `bam.py:218-286`: 2.84M positions vs 410k; restricting is 6x faster (3.53 s to 0.59 s per Mb at 30x; whole chrY ~80 s to ~14 s). `snp_positions` is rebuilt from 3.2M SNPs every call.
- [ ] **F8** Small wins _(PD; reviewer-verified)_  
  `slots=True` on `SNP`, `Variant`, `Node`; cache `SNPDatabase.positions`; invert the ISOGG map once; avoid `content.decode` copies when reading the tree.

## G. Honest reporting and statistical guardrails (P1)

- [ ] **G1** The heuristic 'confidence' isn't a probability but is labelled as one _(PR, AI; reviewer-verified)_  
  `classifier.py:844-862` stores geomean(qc1..qc3) as `qc4_posterior`; README calls it likelihood-based. One derived SNP gives 1.0000; mean ~0.98 whether 100% or 1% of sites are called. 'Alternatives' (`:989-1011`) are mostly the call's own ancestors at 'posterior' 1.0. Rename (e.g. `support_score`), document, stop calling it a posterior.
- [ ] **G2** Say when a call is weak: `call_status`, warnings and a minimum-evidence policy _(PR, PG; reviewer-verified)_  
  Since d94e484 nothing replaces the old exit-code signal: ROOT at posterior 1.0 and 1-SNP calls exit 0 with all QC at 1.0, and the selection tier used is never reported. Add `call_status` (ok / low_evidence / fallback / no_call), human-readable warnings, `--min-terminal-derived`/`--min-path-derived` with back-off, and an opt-in `--fail-on`.
- [ ] **G3** Clade-level posteriors and a credible path _(PR, PD, PG; suspected)_  
  Report P(sample in subtree of X) along the MAP path and call the deepest node above a threshold (default 0.95), replacing the flat credible set of mutually exclusive leaves and `*` twins. Depends on A14.
- [ ] **G4** `snp_stats` and QC fields mean different things by mode _(PD, PR, AI, PG; reviewer-verified)_  
  Bayesian `snp_stats` loops over all DB SNPs (`classifier.py:675-697`: informative_tested 3,197,193, ancestral > number of VCF sites, ~0.5 s/sample); heuristic counts only the called node (`informative_tested` 446 genome-wide). Bayesian QC1-QC4 are copies of the posterior. `filtered_damage` is never incremented. Fix: path-level and terminal-branch counts in both modes; null QC fields that don't apply.
- [ ] **G5** Calibration harness _(PR; suspected)_  
  Simulate from the tree (down-sampling, error, strand-aware damage); publish reliability diagrams and ECE per density bin; fit an isotonic map to empirical P(compatible) and expose `calibrated_confidence`. PR's simulation shows posteriors under-confident at full data and over-confident under sparse noisy data (incompatible calls at >=0.95).
- [ ] **G6** Per-sample QC block _(PG, PR; suspected)_  
  Marker coverage, het-site count on a haploid chromosome (A12), damage rate, contamination with interval (B2), conflicting ancestral-on-path sites with names, transitions used/excluded, estimated per-sample error rate.
- [ ] **G7** Report achievable resolution at startup _(PG; reviewer-verified)_  
  34,880 of 533,731 tree SNP tokens are missing from YBrowse and 25,972 of 69,676 nodes have no SNPs, so they can never be called. Print/record how many nodes are callable for the chosen build.

## H. Practitioner features (P1)

- [ ] **H1** Per-branch path report _(PG; suspected)_  
  TSV with one row per branch on the called path: informative sites, derived, ancestral, missing, and where support stops. The data already exists inside `_score_haplogroups`. Lets users tell 'no coverage' from 'contradicted'.
- [ ] **H2** Interchange output formats and a versioned JSON schema _(PG, AI; suspected)_  
  `--format aadr|yleaf|pathphynder` (AADR annotation columns: YFull terminal + ISOGG), a published JSON Schema with `schema_version`, and no echoed parameters that had no effect.
- [ ] **H3** Estimate damage per sample from BAM _(PG; suspected)_  
  C>T rate by distance from read ends (mini-mapDamage) fed into the likelihood, keeping transitions where reliable instead of all-or-nothing `--transversions-only`. Transitions are 62% of markers.
- [ ] **H4** Detect mixed or multi-individual samples _(PG, PR; suspected)_  
  Flag derived calls on mutually exclusive branches with intermediate allele fractions, report the candidate lineages and read fractions instead of one confident call.
- [ ] **H5** Multi-sample VCF in the CLI, streamed _(AI, PD; suspected)_  
  `yallhap batch --multi-sample cohort.vcf.gz [--samples list.txt]` over the fixed `classify_batch` (A2, F2), chunked across processes sharing the F1 cache, rows written incrementally in input order. Today `batch` classifies only the first sample of each file.
- [ ] **H6** One run, both outputs; explicit exit policy _(AI, PR; suspected)_  
  `--format both` or `--tsv-out` so pipelines stop running `classify` twice; `--fail-on na|low-confidence|never`.
- [ ] **H7** `batch` parity with `classify` _(SR, AI, PD; reviewer-verified)_  
  `batch` lacks `--sample`, `--min-depth`, `--min-quality`, `--min-base-quality`, `--isogg`, `--format json`, BAM input and a manifest input (`--samples samples.tsv` with path and sample). Share option decorators.
- [ ] **H8** `yallhap doctor` _(SR; suspected)_  
  Versions (Python, pysam, htslib), data-dir and manifest checks, chain direction by tName size, index present, build from chrY contig length vs `-r`, sample names, Y contig, DB positions covered; actionable non-zero exits.
- [ ] **H9** aDNA-appropriate BAM defaults _(PG; suspected)_  
  `pysam.pileup` without `ignore_orphans=False` drops reads with unmapped mates (routine in aDNA); no terminal-base masking; `quality=None` makes every BAM call weight 0.5 regardless of base quality. Add masking, orphan handling, quality-aware weights.
- [ ] **H10** Structured logging _(SR; suspected)_  
  Replace `click.echo(err=True)` with `logging`; `--log-level`, `--log-format json`, `--quiet`.

## I. Code structure and API (P1)

- [ ] **I1** One `ClassifierConfig` and one classification pipeline _(AI, PD, PG; reviewer-verified)_  
  Frozen config with defaults defined once; `read_variants(source) -> filter(config) -> score(engine) -> build_result()` with VCF, multi-sample VCF and BAM sources and heuristic/Bayesian engines. Removes the four diverged copies behind A2, A5, A7, A17 (result construction x4, VCF parsing x2, TSV writer x2, DB loading x3, GQ conversion x2).
- [ ] **I2** Typed result object with one writer _(AI; suspected)_  
  Put ISOGG, contamination and status on a frozen `HaplogroupCall` instead of `extra_data`; `to_dict()`/`to_tsv_row()` shared by `classify` and `batch` (the batch TSV currently drops posterior, credible set, ISOGG and contamination).
- [ ] **I3** `SNPDatabase.load(path)` with format detection _(AI, SR; reviewer-verified)_  
  Replace `cli._load_snp_database` and the three load paths; raise on 0 SNPs. Fixes A5 and the README example.
- [ ] **I4** Split the large modules _(AI; reviewer-verified)_  
  `classifier.py` 1,063 and `cli.py` 898 lines, 20+ functions over 50 lines. Proposed: `cli/{classify,batch,download,resources}.py`; `result.py`, `heuristic.py`, `pipeline.py`, `index.py`; move `validation.py` to the scripts.
- [ ] **I5** Stop mutating shared state _(PD, AI; reviewer-verified)_  
  `lift_to_t2t` mutates SNPs in place and appends to `_by_position_t2t` without clearing (lifting twice doubles entries); `compute_all_t2t_positions` re-lifts every SNP from GRCh37 (`snps.py:446-451`); results alias `tree.get(hg).snps`, so callers can mutate the tree.

## K. Tests, CI and process (P1)

> Coverage 67%; the heuristic engine (`classifier.py:757-987`) and the `batch` command are not executed by any test. 10 of 19 mutants survived, including swapping derived/ancestral and forcing every call to NA.

- [ ] **K1** Real-format golden fixtures with exact expected calls _(AI, PD, PR; reviewer-verified)_  
  `tests/conftest.py` builds a tree with no SNPs, so every heuristic test returns NA and 'parallel matches sequential' compares NA with NA. Commit a ~30-node YFull slice, matching GFF-format CSV, and VCF/BAM inputs for 4-5 known haplogroups (modern, low-coverage, damaged, discordant, `./.`-heavy); assert exact calls for every path.
- [ ] **K2** Equivalence tests across entry points _(PD, PR; reviewer-verified)_  
  `classify == classify_batch` in both modes, thread/process invariance, VCF vs equivalent BAM, CLI `classify` vs `batch`, threads 1 vs 2. Every P0 here would have been caught by one of these.
- [ ] **K3** Replace placeholder tests _(AI, PR; reviewer-verified)_  
  `tests/test_cli.py:63-136` and `tests/test_classifier.py:267-282` test `--help` text or `isinstance`; `--ancient-level` doesn't exist; `test_bayesian.py:688` lacks `abs()`; stale semicolon comment in `conftest.py:56`.
- [ ] **K4** Coverage gate and mutation testing _(AI; reviewer-verified)_  
  67% now; add `--cov-fail-under=80` and run mutmut nightly on `classifier.py`/`bayesian.py` (10/19 mutants survive today).
- [ ] **K5** CI covers what ships _(SR, AI; reviewer-verified)_  
  Lint/compile `scripts/`; Python 3.13 and 3.14 (both pass today) and a minimum-pins job; sdist test; macOS reinstall test; Docker build + smoke; `nextflow -stub`, `snakemake -n`; shellcheck; weekly real-data golden run including T2T coordinates; actions pinned by SHA with a `permissions:` block; codecov `files:`.
- [ ] **K6** Property tests by simulation from the tree _(PR; suspected)_  
  Assert minimum exact recovery at 100% density, compatibility under down-sampling, and posterior monotonicity along the path.

## L. Packaging, pipelines and release (after A-E)

- [ ] **L1** Remove the duplicate `yallHap` console script _(SR; reviewer-verified)_  
  On macOS's case-insensitive filesystem both names map to one file, so `pip install --upgrade` and `pip uninstall` fail (pip 26.1.2, reproduced). Remove from pyproject and conda; document an alias if wanted.
- [ ] **L2** Ship test fixtures in the sdist _(SR; reviewer-verified)_  
  No MANIFEST.in: from the sdist, pytest gives 203 passed, 67 errors. Include `tests/conftest.py` and `tests/fixtures`.
- [ ] **L3** SPDX licence metadata _(SR; reviewer-verified)_  
  `license = {text=...}` and the License classifier are deprecated; setuptools stops supporting them after 2027-02-18. Use `license = "LicenseRef-PolyForm-Noncommercial-1.0.0"`, `license-files`, setuptools>=77.
- [ ] **L4** Trim runtime dependencies; declare analysis ones _(SR, AI; reviewer-verified)_  
  numpy and pandas are required but never imported by `src/yallhap` (~70 MB). Move them, scipy, matplotlib, tqdm and rich to an `analysis` extra; consider `pysam<0.25`.
- [ ] **L5** Container image that exists and is reproducible _(SR, AI; reviewer-verified)_  
  Neither `trianglegrrl/yallhap` (README) nor `yallhap/yallhap:latest` (Nextflow) exists on Docker Hub. Dockerfile: label 0.4.0, unneeded htslib/gcc (555 MB), no lock, unpinned base. Publish to GHCR or use the biocontainer, pin by digest.
- [ ] **L6** Fix the Nextflow and Snakemake pipelines _(SR, AI; reviewer-verified)_  
  Nextflow: VCF index not staged (suspected), nonexistent image, 2 GB memory vs 2.77 GB measured, runs `classify` twice, conda env file missing, version 0.2.0, NA exit kills the run. Snakemake: download output name doesn't match (`ybrowse_snps.csv`), config min_depth/min_quality unused, unquoted wildcards, `yallhap>=0.4.0` via pip instead of bioconda.
- [ ] **L7** Release workflow _(SR; suspected)_  
  Tag-triggered build with `SOURCE_DATE_EPOCH` (wheels aren't reproducible today), test from sdist, PyPI trusted publishing with attestations, CycloneDX SBOM, GHCR multi-arch image, bioconda auto-PR.
- [ ] **L8** Delete the stale in-repo conda recipe _(AI, SR; reviewer-verified)_  
  `conda/meta.yaml` pins 0.4.0 with its sha; bioconda-recipes already ships 1.0.1.
- [ ] **L9** CI runs the Nextflow and Snakemake workflows end to end _(decision; reported)_  
  Owner requirement for 2.0.0 (2026-10-28). Beyond K5's `nextflow -stub` / `snakemake -n`, CI runs both workflows for real on the minitree fixture: single- and multi-sample VCF, BAM, GRCh37/GRCh38/T2T, heuristic and Bayesian, `--ancient` with `--transversions-only` and `--damage-rescale`, and batch. Each run must exit 0 and its calls must equal the `yallhap` CLI's on the same inputs. Pin the Nextflow and Snakemake versions; run in the L5 container and in conda.
- [ ] **L10** Every CLI option can be set from Nextflow and Snakemake _(decision; reported)_  
  Owner requirement for 2.0.0 (2026-10-28). Each `classify` and `batch` option gets a Nextflow `params.*` and a Snakemake `config` key with the CLI's default. A test reads the options from the click commands and fails when one has no pipeline mapping (or a mapping points at a removed option), so new flags can't be left out. Both pipeline READMEs list the mapping; L9 exercises the non-default values.
- [ ] **L11** 2.0.0 release gate _(decision; reported)_  
  Owner decision (2026-10-28): 2.0.0 ships only when every task on this tracker is done, including N2. At release: force-push the rewritten history and tags (all authors alainahardie@gmail.com; backup bundle kept), which changes the `v0.2.0`-`v1.0.1` tag SHAs and GitHub tarball checksums, so add the 2.0.0 bioconda recipe from the new tag and note that the 1.0.1 recipe's sha256 no longer matches GitHub; publish to PyPI and GHCR (L7); post the revised bioRxiv version with the C1 numbers.

## M. Minor cleanups (P2)

- [ ] **M1** Y contig chosen by set iteration order _(PG, SR; reviewer-verified)_  
  `vcf.py:121,157`, `bam.py:66,113` iterate a set; with both `Y` and `chrY`, the choice varied with PYTHONHASHSEED (5 vs 3 of 8). Use an ordered tuple everywhere; error if two Y contigs have records.
- [ ] **M2** Path score uses a substring test for 'same major haplogroup' _(PR, PD; suspected)_  
  `classifier.py:946-947`: `major in ancestor` matches `I` in `HIJK` and `M` in `K-M9`. Compare clade letters properly.
- [ ] **M3** Shell scripts _(SR; reviewer-verified)_  
  Hard-coded `/home/a/...` and `/20tb/...` paths, unquoted `$OPTS`/`$YALLHAP` (SC2086 x9), no `set -e`, stale 'exit code 2' comment in `run_yallhap_ancient_comparison.sh:5`.
- [ ] **M4** Progress bar overshoots on gzip-encoded downloads _(SR; reviewer-verified)_  
  GitHub serves the tree gzip-encoded (2.9 MB) but the body is 15.4 MB.
- [ ] **M5** Statistical presentation _(PR; reviewer-verified)_  
  `same_major_lineage_pct` stored to 13 significant figures; means without spread.

## N. Agent skill for yallHap (P1)

- [ ] **N1** Ship an agent skill documenting every command _(AI; suspected)_  
  As popmix does: `SKILL.md` plus one file per command (options, defaults, examples, caveats), `yallhap install-skill [--force] [--dest]`, examples executed by the test suite so they can't drift. Cover which SNP DB and `-r` to use per build, flag sets for modern / low-coverage aDNA / BAM, how to read confidence vs posterior, exit codes, and the common failure modes.
- [ ] **N2** Build the skill with /skill-creator: progressive disclosure, tested and validated _(decision; reported)_  
  Owner requirement for 2.0.0 (2026-10-28). Use the skill-creator skill to author N1's content. `SKILL.md` stays short: when to use yallHap, a decision guide (input type, build, modern vs aDNA, heuristic vs Bayesian) and links; per-command and per-topic files under `references/` (classify, batch, BAM, ancient DNA, builds and T2T, reading the output, ISOGG, pipelines, troubleshooting) are loaded only when needed. Validate with skill-creator's evals: triggering tests (should and shouldn't fire) and task evals run with and without the skill, results recorded in the repo. Examples in the references are executed by the test suite (N1).

## O. popmix alignment (P1)

> popmix (github.com/trianglegrrl/popmix; in-progress copy on razorback) uses AADR v66.p1 as its reference and reads EIGENSTRAT, PACKEDANCESTRYMAP and PLINK natively.

- [ ] **O1** Read EIGENSTRAT, PACKEDANCESTRYMAP and PLINK directly _(decision; suspected)_  
  Users currently convert AADR with `scripts/eigenstrat_to_vcf.py` (whose `./.` output triggers A3). Native readers, possibly popmix's as an optional dependency, would let yallHap call Y haplogroups straight from AADR v66.p1 or a `popmix merge` output, with pseudo-haploid calls handled explicitly.
- [ ] **O2** AADR v66.p1 as the validation reference _(PG; suspected)_  
  Matches popmix's decision. v54.1 is five years behind and its ISOGG column uses an older nomenclature; v62 is on disk here, v66.p1 is on razorback. Runs with C1.
- [ ] **O3** Adopt popmix's project documents _(decision; suspected)_  
  `TESTING.md` (each mode checked against the reference tools: Yleaf, pathPhynder, yhaplo), `PROVENANCE.md` (every reference file, version, checksum), and a `DEVIATIONS.md`-style record of where yallHap knowingly differs from the reference tools.
