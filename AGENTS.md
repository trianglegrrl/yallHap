# Working rules for yallHap

Rules for anyone, person or AI agent, who changes this repository or runs its benchmarks.

## The project

yallHap calls Y-chromosome haplogroups on the YFull tree from a VCF or a BAM, for modern
and ancient DNA. It is a Python package (3.11 to 3.14) with a command line, `yallhap`.

- Code: `src/yallhap/`. Helper and validation scripts: `scripts/`. Workflows: `pipelines/`.
- Tests: `tests/`, with a small slice of the real tree in `tests/fixtures/minitree/`.
- Docs: `README.md`, `docs/`, `VALIDATION_TESTING.md` and `REFERENCE_DATA.md`.
  `docs/cli.md` is generated: run `python scripts/render_cli_reference.py`.
- Committed results: `results/`. The tables in `docs/validation/` are rendered from them.

## Checking a change

Install with the pinned lint tools, then run what CI runs (`.github/workflows/ci.yml`):

```bash
pip install -c constraints-dev.txt -e ".[dev]"
pip install "git+https://github.com/trianglegrrl/harnesskit@$(cat harness/HARNESSKIT_COMMIT)"
black --check src tests scripts harness
ruff check src tests scripts harness
mypy src
shellcheck --severity=warning scripts/*.sh harness/wrappers/*.sh
hk bench check --imports
hk log check
pytest -n auto -W error --cov=src/yallhap --cov-report=xml --cov-fail-under=85
```

CI lints on Python 3.12, which the numpy pin in `constraints-dev.txt` needs. On a pull
request it also requires tests for 80% of the changed lines. CI also builds and
smoke-tests the package, and runs `pipelines/` when relevant files change.

CI tests on Linux. Before a pull request is approved, run `pytest -n 2 -W error` on
macOS yourself and say in the pull request that you did. CI tests macOS only for a
release: on a version tag, and when the workflow is started by hand on the commit about
to be tagged. Start it by hand, and see it pass, before the tag is pushed. Those jobs
run on the owner's own Mac. If its runner is off they wait, and GitHub cancels them
after 24 hours: ask the owner to start it.

Write the test first and watch it fail, then make it pass. When a test fails, fix the
implementation. Change a test only when the test is wrong, and say so in the commit.

`pytest` alone runs the fast tier. Tests marked `vm` need the full reference data and run
through `python scripts/vm_tier.py --data DIR --out summary.json` (`VALIDATION_TESTING.md`).

## Benchmarks and validation

- Do not tune on results.
- Run each compared tool at its authors' documented settings, and record their source.
- Report the results whichever tool wins.
- Record provenance: tool versions, commits, and checksums of the inputs.
- Validation figures come from `results/`. Render the dataset pages with
  `scripts/render_validation.py`. Tie any figure quoted elsewhere to its JSON in
  `tests/test_doc_numbers.py`.
- Add no fact that was not measured or read in a primary source.

## Data

- Commit no genotype files. Keep private genotypes only on machines the project controls,
  never where others can read them.
- The project's copy of the YBrowse SNP table is private. Do not commit or redistribute
  it. YBrowse states no licence, so reference bundles list its files by checksum only.
  The minitree's small slice is the one exception.
- For consent concerns, some individuals are left out of the ancient-read test, and their
  rows out of `results/aadr_v66p1/calls.tsv`; its summaries still count them. Keep both
  so. After a re-run, follow "After a re-run of AADR" in `VALIDATION_TESTING.md`; never
  commit the full `calls.tsv`. The owner keeps the list of these individuals. Do not
  name these samples in any file, commit message or pull request.
- Use AADR v66.p1 or later.
- Do not fetch from yfull.com: its robots.txt disallows all crawling. The YFull tree comes
  from the YFullTeam/YTree repository on GitHub, which `yallhap download` fetches.

## Compute

Do not run heavy work on a laptop. That covers the benchmarks, the `vm` tier, the
simulation tier (`scripts/sim_tier.py`) and the mutation run.

CI runs mutation testing nightly (`.github/workflows/mutation.yml`), with a limit of 300
minutes: mutmut mutates the modules named under `[tool.mutmut]` in `pyproject.toml`, and
`scripts/check_mutation.py` fails the run when a kill rate falls below
`.github/mutation-baseline.json` or a function gains a survivor. The control run
(`scripts/mutation_control.py`) runs each function's tests on unmutated code in a frozen
fork; a test that fails there would count as a kill whatever the mutant did. The memory
guard (`scripts/mutation_memory_guard.py`) kills a mutant's run that outgrows its memory
limit, because an endless loop otherwise fills the runner and the run leaves no results.

## Change process

- Every change is a pull request, reviewed in a fresh context before it is opened.
- The owner approves each merge, tag and release.
- Merge with a merge commit, not a squash or rebase: `results/` records the commits that
  runs were made at.
- Check CI on `main` after a merge. Some jobs run only there.
- Commit messages: `<type>: <description>`. Types: feat, fix, refactor, docs, test, chore, perf, ci.
- Never commit secrets.

## When to stop

Stop and ask the owner when a step needs a licence decision, paid data, or more compute
than agreed.
