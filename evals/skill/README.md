# Skill evals

Task evals for the agent skill in `src/yallhap/skill/` (TASKS.md N2), in the layout
skill-creator and `claude plugin eval` read. Each case has the user's prompt
(`prompt.md`), what a good result looks like (`case.yaml`) and one check per file in
`graders/`. The inputs are built from the test fixtures and not committed:

```bash
python evals/skill/make_files.py
```

## Results, 2026-12-10

Each case ran once with the skill and once without it, on Claude Opus 5.5, in a
directory holding the case's files and a cut-down reference set.

| Case | What it tests | With skill | Without |
|------|---------------|-----------:|--------:|
| hg19-1000g-vcf | Picks the GRCh37 database for a 1000 Genomes VCF | 4/4 | 4/4 |
| ancient-low-coverage | Keeps low-depth calls on 1-2x ancient DNA (graded on `--ancient` then) | 4/4 | 4/4 |
| is-this-call-solid | Reads a 1.0 support score resting on six sites | 3/3 | 3/3 |
| pipeline-exit-one | Treats exit 1 as `NA`, not a crash | 3/3 | 3/3 |
| build-not-in-header | Infers the build when the header gives no chrY length | 3/3 | 3/3 |
| every-sample-of-a-cohort | Classifies every sample of one VCF | 2/2 | 2/2 |
| t2t-aligned-sample | Runs T2T offline from the GRCh38 file and the chain | 3/3 | 3/3 |

Mean time: 47 s with the skill against 61 s without (first four cases), and 35 s
against 43 s (last three). Tokens were the same.

Every check passed both ways, so none of these cases separates the two on this model.
yallHap's `--help`, its errors (a build mismatch names the `-r` to use) and its
exit-code list already carry what the cases test. The skill made runs about 20% faster,
and in the cohort case its run loaded the reference data once with `classify_batch()`
where the baseline ran `classify` five times. The next measure of the skill is a baseline
on a smaller model.
