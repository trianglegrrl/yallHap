# yallHap 2.1.0 review: PG (population genetics, Y phylogenetics, ancient DNA)

Commit 9166c4f (`2.2-work`). No tracked file was changed. Scratch scripts and outputs are in
`/private/tmp/claude-501/s/451346452474/scratchpad/review/PG/`. Run with
`PYTHONPATH=src .venv/bin/python`, using the shared reference data (YFull tree, YBrowse
GRCh38 CSV with the GRCh37 and T2T files lifted from it, pathPhynder ISOGG lists).

**Simulation used below** (`sim.py`, seed 7). The real tree and the GRCh38 database
(`reduce_db.py` keeps only the 478,281 SNPs the tree names) give 80 target nodes at depth
4 or more, each with at least one site. Each simulated man is derived at every site on his
path and ancestral everywhere else. A share *f* of the 409,950 tree positions is called
with one GT each, with no GQ, DP or AD, like AADR pseudo-haploid calls. Each call reads the
site's other allele with probability *flip*, and a C or G reads T or A with probability
*damage*. Every engine runs with `min_depth=1, min_quality=0`. Calls are scored with
`yallhap.evaluation.score`, against the truth and against the attainable node (the deepest
node on the true path with a called site, as `score_attainable.py` defines it).

```
scenario (f, flip, damage)          config     | vs truth: exact anc desc OTHER | vs attainable: exact anc desc OTHER
clean        (1,   0,     0)   N=20 heur       |  14   6  0  0 |
                                    heur_anc   |  11   9  0  0 |
                                    bayes(_anc)|  20   0  0  0 |
modern_noisy (1,   0.002, 0)   N=80 heur       |  58  22  0  0 |  58 22 0  0
                                    heur_anc   |  26  54  0  0 |  26 54 0  0
                                    bayes      |  80   0  0  0 |  80  0 0  0
                                    bayes_anc  |  80   0  0  0 |  80  0 0  0
adna_udg     (0.1, 0.005, 0.02)    heur       |  10  70  0  0 |  21 59 0  0
                                    heur_anc   |   3  77  0  0 |  12 68 0  0
                                    bayes      |  28  48  0  4 |  67  9 1  3
                                    bayes_anc  |  19  59  1  1 |  50 28 1  1
adna_nonudg  (0.1, 0.005, 0.15)    heur       |  10  69  0  1 |  13 66 1  0
                                    heur_anc   |   5  75  0  0 |   6 74 0  0
                                    bayes      |  32  35  0 13 |  61  6 1 12
                                    bayes_anc  |  20  58  1  1 |  43 35 1  1
adna_sparse  (0.02,0.005, 0.05)    heur       |   0  80  0  0 |   6 74 0  0
                                    heur_anc   |   0  80  0  0 |   4 76 0  0
                                    bayes      |   2  76  0  2 |  63 15 1  1
                                    bayes_anc  |   1  76  0  3 |  43 34 1  2
```

Runtime: about 4.9 s per simulated man for the four configurations with every site called,
and 1.3 s when 10% are called. Most of it is the Bayesian path sum over all 69,676 nodes.

Counts: **0 P0, 6 P1, 6 P2.**

---

## Findings

### PG-1 (P1, verified): `--max-tolerance` counts ancestral calls on the whole path, so heuristic `--ancient` loses depth as coverage rises

`src/yallhap/classifier.py:787-792`, `:867-871`. TASKS B6 (wired in, as decided) and A15.

Ancient mode drops every candidate with more than `max_tolerance` (default 3) ancestral
calls summed from the root down. That is a count, not a rate. A root-to-tip path holds
hundreds to thousands of sites, so the more of them are called, the more ordinary errors
fall on the path, and the deeper candidates are dropped first. In simulation with every
site called and a 0.2% allele flip, `--ancient` cut exact calls from 58/80 to 26/80, with
no damage at all (`modern_noisy`). With `flip=0` the damage filter alone cost 3/20
(`clean`). A man with fuller data therefore gets a *shallower* call. This also explains
part of the AADR result that the docs quote (heuristic 32.1% to 22.3%; see PG-3).
Fix: test contradictions as a rate, for example a binomial test of path ancestral against
path called at an error rate, or apply the tolerance per branch. Add a test in which a
sample at 100% coverage with 0.2% flips keeps its exact call under `--ancient`.

### PG-2 (P1, verified): The Bayesian engine without `--ancient` leaves the lineage on damaged calls, but the docs' default advice omits `--ancient`

`docs/guide.md:186-201`, `src/yallhap/skill/references/ancient-dna.md:16-22`; engine
`src/yallhap/bayesian.py:136-190`. TASKS A7 and A8 are fixed in the code. This is new and
concerns the advice.

The docs and the skill recommend `--bayesian --min-depth 1` without `--ancient` for
"genotype calls like the AADR's", and keep `--ancient` for calls "known to carry damage".
With 15% residual C to T and G to A (non-UDG, `adna_nonudg`), plain `--bayesian` placed
13/80 men on another lineage (16%), and `--ancient --bayesian` placed 1/80. At 2% damage
(`adna_udg`) the counts were 4/80 and 1/80. Without `--ancient`, every damage-induced
derived T or A is scored at the full LLR of log(999) times 0.5. A single such call on a
short side branch outweighs the missing evidence for the true path. The user usually can't
tell whether an AADR genotype still carries damage, because AADR mixes UDG-half, minus and
shotgun libraries. Advising against `--ancient` therefore trades a 1-2 point gain in
"reached" for a several-fold rise in wrong-lineage calls on non-UDG samples. Fix: in
`guide.md` and the skill, default to `--ancient --bayesian` unless the libraries are known
to be UDG-treated, and give these simulation numbers.

### PG-3 (P1, verified by reading the scoring script): The AADR "attainable node" metric is biased against `--ancient` and `--transversions-only` by construction

`scripts/score_attainable.py:73-82`, `src/yallhap/evaluation.py:110-126`; docs quoting it
are `docs/guide.md:170-184`, `CHANGELOG.md` 2.1.0 "Changed", and `skill/references/ancient-dna.md`.
This relates to TASKS C1 and C7.

`informative` is built from every called site of any allele, once per man, and the same
attainable node scores every configuration. `--ancient` sets aside T and A calls at
transition sites (`classifier.py:670-674`, 61% of tree sites are transitions), and
`--transversions-only` drops all transitions. Their reachable node is therefore often
shallower than the one they are scored against. The heuristic also can't reach a
single-site branch (PG-5), yet such a branch counts as attainable. The CHANGELOG sentence
"On AADR v66.p1, `--ancient` lowered how often both engines reached the deepest node the
data support" therefore measures discarded information as error. The labels also come
from a tool that ran without damage filtering. Fix: compute the attainable node per
configuration from the sites that configuration can use, and remove "did not help" from
the docs until it is re-scored.

### PG-4 (P1, verified): BAM mode drops the derived allele at the 5,287 tree positions where nodes disagree on the alleles

`src/yallhap/classifier.py:482-486` (`snp_positions.setdefault(pos, (anc, der))`),
`src/yallhap/bam.py:360-365`. This is TASKS A11, second half: **still open** (the first
half, ancestral when no read shows either allele, is fixed at `bam.py:381-393`).

A BAM is piled up for the alleles of the first SNP the tree index lists at each position.
At GRCh38 chrY:13,860,659 the tree has A2790 C>A (A00) and MF12209 C>T (E-FT192219,
R-FTA95271). A BAM with 8 reads showing T yields no variant (`bam_multiallelic.py`):

```
tree sites at pos: [('A00', 'A2790', 'C', 'A'), ('E-FT192219', 'MF12209', 'C', 'T'), ('R-FTA95271', 'MF12209', 'C', 'T')]
BAM variant at pos: None
E-FT192219 counts: {'derived': 0, 'ancestral': 0, 'missing': 10, 'damage': 0}
```

The same site in a VCF scores as derived, because the VCF path compares bases. Across the
tree, 5,287 of 409,950 positions have a different derived allele in different nodes
(`multiallelic.py`). A00 is listed first at many of them, so the minor lineage's evidence
is the part lost. Fix: pile up base counts once per position and build one Variant per
called base, or score each (node, SNP) against the raw counts. Add a test with this site.

### PG-5 (P1, verified): The heuristic can't call 10,258 single-site branches (15% of nodes), and the docs don't say so

`src/yallhap/classifier.py:32-38`, `:817-824`. TASKS A13 (decided on 2026-10-28; the
behaviour is intended, but undocumented).

`BRANCH_MIN_DERIVED = 2` means a branch with one mapped site is never called on its own
evidence (`multiallelic.py`: 69,676 nodes, 26,411 with no site, 10,258 with exactly one).
On noiseless data with every site called the heuristic reached the exact node for 14/20
men (`clean`) and 58/80 with 0.2% flips. The Bayesian engine reached 20/20 and 80/80. No
page in `docs/` or the skill says so: `grep -i "one SNP\|single SNP\|fewer than" docs src/yallhap/skill`
finds only an unrelated line. The "Bayesian vs heuristic exact" comparisons are dominated
by this design floor rather than by evidence handling. Fix: state the floor in
`docs/output.md` and in the skill's `reading-output.md`. Report `stopped_above` (the
deepest derived single-site child) so users can see the next step.

### PG-6 (P1, verified): ISOGG labels still come from another subclade for 1,184 YFull nodes

`src/yallhap/isogg.py:189-201` (`_fits_under` compares only the leading letters). TASKS
A9: **partly fixed**. The major-clade constraint holds, but nesting within a letter is not
checked.

A label is accepted when its leading letters match the parent's, so "E2b" fits under
"E1b1b1a1a1b1a1~". `isogg_check.py`:

```
E-BY7923     parent label E1b1b1a1a1b1a1~  -> E2b (mapped)
E-CTS462     parent label E1b1a1a1a2a1a2a  -> E2b1a1~ (approximate)
A-FGC40016   parent label A1b1b2b          -> A00 (mapped)
nodes whose label's first 3 characters differ from a same-letter ancestor's label: 1,184
```

Descendants inherit the wrong label. Fix: accept a label only when it extends the parent's
label (after stripping `~`). Where ISOGG and YFull topologies genuinely differ, allow a
listed exception rather than any same-letter label. Extend
`test_every_label_is_on_the_lineage` to the full tree in the slow tier.

### PG-7 (P2, verified): `--damage-rescale` and the scoring weight act only in the false-derived direction

`src/yallhap/classifier.py:715-720`, `src/yallhap/ancient.py` (`apply_damage_rescale`).
`apply_damage_rescale(quality, snp.ancestral, called)` penalises a called T from an
ancestral C. A derived C deaminated to an ancestral T (T>C sites, 25.8% of tree sites) is
compared as (T, T) and is not penalised. A8 is fixed in the Bayesian likelihood and in the
heuristic damage filter, but not in this option. The docs describe it correctly as
"calls that could be damage", which implies both directions. Fix: rescale any T or A call
at a C/T or G/A site.

### PG-8 (P2, verified by reading): The Bayesian likelihood ignores read depth, and missing GQ halves every LLR

`src/yallhap/scoring.py:96-128`, `bayesian.py:173-190`. AD enters only as a 0-1 weight on
a per-call LLR, so 1 read and 30 concordant reads weigh the same. With no GQ (AADR VCFs,
every BAM) `quality_factor = 0.5`, which silently turns `--error-rate 0.001` into an
effective rate of about 0.03. `--ancient` also raises it to at least 0.05
(`bayesian.py:138-141`), overriding a lower `--error-rate`. This is not wrong, but the docs
present `--error-rate` as if it set the likelihood (`guide.md`, "The Bayesian engine").
Fix: document it now. Later (H3), use a per-read binomial likelihood when AD is present.

### PG-9 (P2, verified by reading): QC3 matches the clade letter as a substring

`src/yallhap/classifier.py:887-889`. `major in ancestor` uses the first character of the
call: "R" matches `ROOT (Y-Chromosome "Adam")`, and "I" matches `IJK`/`HIJK` but not
`IJ-...`. QC3 feeds `confidence`. Fix: use `clade_letters` and the major-clade node.

### PG-10 (P2, verified by reading): The contamination estimate pools sites the contaminant shares

`src/yallhap/contamination.py:70-94`. Sites high on the path (A0-T, BT, CT, F...) are
derived in most contaminants too, so they dilute the estimate. The docstring calls it a
lower bound, which is honest, but the size of the bias depends on the call's depth. Fix:
report the estimate also from the deepest k branches only. Under `--ancient`, default to
`transversions_only=True` for it, since damage at T>C sites makes ancestral reads.

### PG-11 (P2, verified): `lift_ybrowse` doesn't check the chain direction

`src/yallhap/liftover.py:81-97`. `lift_to_t2t` checks it (`snps.py:609-623`), but the path
that writes `ybrowse_snps_t2t.csv` does not. It relies on the hard-coded URL. Positions are
correct today: M269 21,452,686, L21 14,449,238, P312 20,901,962 in
`refdata/ybrowse_snps_t2t.csv`. A1 is **fixed**. Fix: call `_check_chain_direction` in
`lift_ybrowse` as well.

### PG-12 (P2, verified): The A8 regression test accepts any ancestor, including ROOT

`tests/test_minitree.py:430-440` asserts `haplogroup in tree.path_to_root("R-L21")`, so a
ROOT or `A0-T` call passes. Assert the exact node, or a maximum depth deficit.

## First-review PG items at 9166c4f

| Item | TASKS | Status |
|---|---|---|
| P0-1 T2T chain direction | A1 | Fixed; known positions are pinned in `tests/test_snps.py:349` |
| P0-2 no-call scored as ancestral | A3 | Fixed (`bayesian.py:165-168`) |
| P0-3 synonyms counted separately | A4 | Fixed (`snps.py:552-582`; the Bayesian engine also dedupes by position) |
| P1-1 ancient flags ignored under Bayesian | A7 | Fixed (`site_filter`) |
| P1-2 false-ancestral damage | A8 | Fixed in the likelihood and the heuristic filter; open for `--damage-rescale` (PG-7) |
| P1-3 ISOGG cross-clade | A9 | Partly fixed (PG-6) |
| P1-4 `--max-tolerance` no-op | B6 | Wired in, but the count is wrong (PG-1) |
| P1-5 contamination crash | B | Fixed |
| P1-6 `--ancient` keeps depth 10 | A15 | Fixed, with `get_parameter_source` (`cli.py:98-115`) |
| P1-7 `classify_batch` weaker | A2 | Fixed (shared `_classify_variants`) |
| P1-8 coalescent prior equals uniform | A10 | Fixed (`edge-length`, `mutation_count`) |
| P1-9 het GT order | A12 | Fixed (AD majority of at least 0.7, else no-call; `vcf.py:332-345`) |
| P1-10 wrong build gives silent NA | A16 | Fixed when the header declares a known chrY length. With no length it can still fail silently (documented) |
| P1-11 contamination alleles | B | Fixed (by allele) |
| P1-12 GRCh37 frozen at 2017 | E | Fixed (lifted from current GRCh38) |
| A18 malformed and polarity-conflicting rows | A18 | Fixed: 97 rows with the same allele dropped, 345 sites in 104 nodes left out. No opposite-polarity pairs across nodes |
| A11 multi-allelic BAM | A11 | **Open** (PG-4) |
| E4 `~` decoration | E4 | Fixed (`isogg_status`) |
| H3 per-sample damage | H3 | Deferred. PG-2 makes it more pressing |

Checked and fine: YBrowse rows repeated by name are exact duplicates for every tree name.
chrY lengths are correct (GRCh37 59,373,566, GRCh38 57,227,415, CHM13v2 62,460,029). The
VCF path compares bases, not GT index, so hom-ref calls at sites where the reference
carries the derived allele (GRCh38 is R1b-like) score correctly. The damage LLRs in
`_damage_log_ratios` are correct in both directions. Summing branch LLRs along the path
gives the proper likelihood up to a constant. Transitions are 61.1% of tree sites (docs say
about 60%), split 35.3% C>T/G>A and 25.8% T>C/A>G.

## Tests, CI and verification

**What the fast suite misses (PG area):**
- Nothing pins heuristic ancient behaviour at high coverage (PG-1), or that more data
  never gives a shallower call.
- The BAM path is never run on a multi-allelic tree site (PG-4). No BAM test checks a
  final haplogroup equal to the VCF path's on the same reads.
- The ISOGG nesting check runs only on the minitree (PG-6).
- The damage tests assert "on the lineage", which ROOT satisfies (PG-12). No test checks
  the Bayesian engine without `--ancient` on damaged input against a wrong-lineage rate
  (PG-2).
- `--damage-rescale` is tested only as an arithmetic function, never as a call change,
  and not in the false-ancestral direction.
- The `skip`s are dead. `tests/test_integration.py:114-123` looks for
  `data/ybrowse_snps.csv`, which `download` no longer writes, so it always skips.
  `test_classifier.py:505` is an empty `pass`. `test_snps.py:243,251` look in the working
  directory's `data/`.

**Fast tier (every push, about 1 s added):** on the minitree fixture, with exact expected
calls:
1. A 100%-coverage sample with 3-6 scattered ancestral flips on the path: `--ancient`
   keeps the exact node (fails today).
2. A BAM built with pysam reading T at a two-allele tree site, and the same as a VCF: equal
   calls and counts (fails today).
3. A deaminated non-UDG sample (every C/G on T>C and C>T sites flipped at 30%): exact or at
   most 1 level short under `--ancient --bayesian`, and *not* on another lineage under
   `--ancient`. Assert the off-lineage outcome of plain `--bayesian` as a documented
   expectation.
4. `--damage-rescale moderate --min-quality 20`: a T at a T>C site with GQ 30 is set aside.
5. ISOGG on the minitree: every label extends its parent's label.

**Slow tier (per merge batch, on the 44-core VM, about 10 min):** `sim.py`-style
simulation on the real tree and current bundle. Use 1,000 targets × {modern 0.2% flip,
UDG 2% damage 10% sites, non-UDG 15% damage 10% sites, 2% sites} × 4 configurations,
parallel over targets. On one core this costs about 5 s per man at full coverage and
1.3 s at 10%, so about 2 h of CPU, or under 5 min on 40 workers. Gate on the rates:
- Bayesian exact at full coverage: at least 99%.
- Off-lineage: at most 2% for `--ancient` configurations at every damage level.
- `--ancient` exact at full coverage: not below the heuristic.

Commit the summary JSON so drift shows up in review. Also run the full-tree ISOGG nesting
count, with a ceiling that falls to near 0 after PG-6, and the T2T/GRCh37 known-marker
positions on the real lifted CSVs.

**Release only (VM, about 30 min):** re-score AADR v66.p1 with a per-configuration
attainable node (PG-3). Re-run 1000G and gnomAD and diff them against the committed
`calls.tsv`. Run a small real non-UDG BAM set with independently published haplogroups,
where licensing allows, to calibrate PG-2.
