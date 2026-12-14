"""
Seeded simulation on the minitree: noisy and sparse samples of known haplogroup.

`true_calls` makes every candidate perfectly consistent, so ranking never matters. Here each
of 40 targets is thinned to a share of its sites (density) and each kept call flips with
probability `error`. Each call is scored against the target: exact, on the true lineage
(ancestor), off it (descendant or incompatible), or NA. NA is counted apart from off-lineage:
the evidence floor (`min_path_derived`) turns a call with too few path-derived calls into NA.

Bounds are tripwires on seed 1, the only seed the test runs: a minimum exact count is
seed 1's count minus 3 targets, so one or two targets moving under a legitimate change
pass, and a real regression fails; change them on purpose, like PINNED. The comments give
the range over seeds 1-12 (40 targets each) for scale. Off-lineage maxima are the highest
seen over the 12 seeds plus 1 (the engines differ because they err differently). At error
0 the off-lineage bound is exactly 0: with no flips, nothing may land off the lineage, and
Bayesian full coverage at error 0 is exact for all 40.
"""

from __future__ import annotations

import random
from collections import Counter

import pytest
from minitree import (
    Call,
    as_variants,
    damaged_calls,
    load_snp_db,
    load_tree,
    noisy_calls,
    site_alleles,
    true_calls,
)

from yallhap.classifier import HaplogroupClassifier
from yallhap.evaluation import EXACT, ON_LINEAGE, score

SEED = 1
N_TARGETS = 40
DAMAGE_RATE = 0.15
ENGINES = {"heuristic": {}, "bayesian": {"bayesian": True}}

# (density, error, engine) -> (minimum exact, maximum off-lineage)
BOUNDS = {
    (1.0, 0.0, "heuristic"): (28, 0),  # seed 1: 31; 12 seeds: exact 28-34, off 0
    (1.0, 0.02, "heuristic"): (26, 1),  # seed 1: 29; exact 26-33, off 0
    (0.3, 0.0, "heuristic"): (17, 0),  # seed 1: 20; exact 12-21, off 0
    (0.3, 0.02, "heuristic"): (15, 1),  # seed 1: 18; exact 9-18, off 0
    (1.0, 0.0, "bayesian"): (40, 0),  # exact 40, off 0
    (1.0, 0.02, "bayesian"): (35, 2),  # seed 1: 38; exact 38-40, off 0-1
    (0.3, 0.0, "bayesian"): (24, 0),  # seed 1: 27; exact 27-32, off 0
    (0.3, 0.02, "bayesian"): (24, 3),  # seed 1: 27; exact 25-32, off 0-2
}
MAX_NA = 2  # seed 1 and all 12 seeds: none in any cell


@pytest.fixture(scope="module")
def tree():
    return load_tree()


@pytest.fixture(scope="module")
def classifiers(tree):
    snp_db = load_snp_db("grch38")
    return {
        name: HaplogroupClassifier(
            tree, snp_db, reference="grch38", min_depth=1, min_quality=0, **options
        )
        for name, options in {
            **ENGINES,
            "heuristic_ancient": {"ancient_mode": True},
            "bayesian_ancient": {"bayesian": True, "ancient_mode": True},
        }.items()
    }


@pytest.fixture(scope="module")
def alleles(classifiers):
    return site_alleles(classifiers["heuristic"])


@pytest.fixture(scope="module")
def targets(classifiers):
    nodes = sorted(classifiers["heuristic"]._node_to_snp_info)
    return random.Random(SEED).sample(nodes, N_TARGETS)


@pytest.fixture(scope="module")
def truth(classifiers):
    """Each minitree node's `true_calls`, computed once."""
    clf = classifiers["heuristic"]
    return {node: true_calls(clf, node) for node in clf._node_to_snp_info}


def _relation(tree, target: str, call: str) -> str:
    return "NA" if call == "NA" else score(tree, target, call).relation


def _tally(tree, clf, alleles, make_calls, seeds=(SEED,)) -> Counter:
    """
    Relation of each target's call to the target, pooled over `seeds` (40 targets each),
    plus 'off' (descendant or incompatible). `make_calls(target, rng)` builds a sample.
    """
    counts: Counter = Counter()
    nodes = sorted(clf._node_to_snp_info)
    for seed in seeds:
        for i, target in enumerate(random.Random(seed).sample(nodes, N_TARGETS)):
            calls = make_calls(target, random.Random(f"{seed}:{i}"))
            called = clf.classify_variants(as_variants(alleles, calls), f"s{i}").haplogroup
            relation = _relation(tree, target, called)
            counts[relation] += 1
            if relation not in (*ON_LINEAGE, "NA"):
                counts["off"] += 1
    return counts


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("error", [0.0, 0.02])
@pytest.mark.parametrize("density", [1.0, 0.3])
def test_noisy_sparse_samples_stay_within_measured_bounds(
    tree, classifiers, alleles, truth, density: float, error: float, engine: str
) -> None:
    clf = classifiers[engine]
    counts = _tally(
        tree,
        clf,
        alleles,
        lambda target, rng: noisy_calls(clf, target, density, error, rng, truth[target]),
    )
    min_exact, max_off = BOUNDS[(density, error, engine)]

    assert counts[EXACT] >= min_exact, counts
    assert counts["off"] <= max_off, counts
    assert counts["NA"] <= MAX_NA, counts


class TestFullCoverageNoError:
    """Density 1.0, error 0: the one cell where the right answer is known for every target."""

    def test_heuristic_is_exact_on_every_branch_with_two_sites(
        self, tree, classifiers, alleles, targets
    ) -> None:
        clf = classifiers["heuristic"]
        one_site = []
        for target in targets:
            called = clf.classify_variants(as_variants(alleles, true_calls(clf, target)), "s")
            if len(clf._node_to_snp_info[target]) >= 2:
                assert called.haplogroup == target
            else:
                one_site.append(_relation(tree, target, called.haplogroup))

        # At full coverage a single-site branch is never the heuristic's call (the A13
        # floor; sparse samples have the fallback exception, test_backbone_support); it
        # stops at the parent, which is still on the lineage
        assert one_site, "fixture: sample should include single-site branches"
        assert set(one_site) == {"ancestor"}

    def test_every_heuristic_miss_is_a_single_site_branch_and_stopped_above_names_it(
        self, classifiers, alleles
    ) -> None:
        # Every minitree node, not the sample: the single-site chains are long, so the
        # deepest derived single-site branch below the call is the target itself
        clf = classifiers["heuristic"]
        misses = 0
        for target in sorted(clf._node_to_snp_info):
            called = clf.classify_variants(as_variants(alleles, true_calls(clf, target)), "s")
            if called.haplogroup == target:
                assert called.stopped_above is None, target
                continue
            misses += 1
            assert len(clf._node_to_snp_info[target]) == 1, target
            assert called.stopped_above == target, target
            assert called.to_dict()["stopped_above"] == target
        assert misses > 10, "fixture: the minitree should have many single-site branches"

    def test_stopped_above_is_the_first_by_name_among_the_deepest(self, classifiers, alleles):
        clf = classifiers["heuristic"]
        calls = true_calls(clf, "J-Y9272")
        for sibling in ("J-Y518335", "J-Y10937", "J-Z20775"):
            calls.update({pos: 1 for pos, _ in clf._node_to_snp_info[sibling]})

        called = clf.classify_variants(as_variants(alleles, calls), "s")

        assert called.haplogroup == "J-Y9272"
        assert called.stopped_above == "J-Y10937"

    def test_stopped_above_does_not_cross_an_ancestral_branch_to_another_lineage(
        self, classifiers, alleles
    ) -> None:
        # A1b, with BT, CT, CF and F all ancestral, and one derived call at F3: F3 is
        # reachable only through branches the sample is ancestral at, so it is stray
        clf = classifiers["heuristic"]
        calls = true_calls(clf, "A1b")
        calls.update({pos: 1 for pos, _ in clf._node_to_snp_info["F3"]})
        for node in ("BT", "CT", "CF", "F"):
            assert all(calls[pos] == 0 for pos, _ in clf._node_to_snp_info[node]), node

        called = clf.classify_variants(as_variants(alleles, calls), "s")

        assert called.haplogroup == "A1b"
        assert called.stopped_above is None

    def test_a_child_single_site_branch_beats_a_deeper_stray_behind_an_ancestral_branch(
        self, classifiers, alleles
    ) -> None:
        clf = classifiers["heuristic"]
        calls = true_calls(clf, "J-Y9272")
        for node in ("J-Y10937", "J-FT195942"):  # a child, and a deeper one under J-Y9274
            calls.update({pos: 1 for pos, _ in clf._node_to_snp_info[node]})
        assert clf.tree.get("J-FT195942").depth > clf.tree.get("J-Y10937").depth

        called = clf.classify_variants(as_variants(alleles, calls), "s")

        assert called.haplogroup == "J-Y9272"
        assert called.stopped_above == "J-Y10937"

    def test_a_branch_with_two_sites_is_not_stopped_above_when_one_is_derived(
        self, classifiers, alleles
    ) -> None:
        clf = classifiers["heuristic"]
        calls = true_calls(clf, "J-Y9272")
        sites = [pos for pos, _ in clf._node_to_snp_info["J-Y9274"]]
        assert len(sites) >= 2
        # one site derived, the rest uncalled: no ancestral call blocks the branch, so
        # only its site count keeps it from being named
        calls[sites[0]] = 1
        for pos in sites[1:]:
            calls.pop(pos, None)

        called = clf.classify_variants(as_variants(alleles, calls), "s")

        assert called.haplogroup == "J-Y9272"
        assert called.stopped_above is None

    def test_bayesian_calls_have_no_stopped_above(self, classifiers, alleles) -> None:
        clf = classifiers["bayesian"]
        called = clf.classify_variants(as_variants(alleles, true_calls(clf, "R-U106")), "s")

        assert called.haplogroup == "R-U106"
        assert called.stopped_above is None
        assert called.to_dict()["stopped_above"] is None

    def test_bayesian_is_exact_on_every_target(self, classifiers, alleles, targets) -> None:
        clf = classifiers["bayesian"]
        for target in targets:
            called = clf.classify_variants(as_variants(alleles, true_calls(clf, target)), "s")
            assert called.haplogroup == target


@pytest.mark.parametrize("engine", ENGINES)
def test_a_derived_site_on_the_true_path_never_moves_the_call_off_it(
    tree, classifiers, alleles, targets, truth, engine: str
) -> None:
    clf = classifiers[engine]
    for i, target in enumerate(targets):
        rng = random.Random(f"{SEED}:{i}")
        calls: dict[int, Call] = noisy_calls(clf, target, 0.3, 0.0, rng, truth[target])
        full = truth[target]
        unseen = sorted(p for p, c in full.items() if c == 1 and p not in calls)
        rng.shuffle(unseen)
        for pos in unseen[:3]:
            calls = {**calls, pos: 1}
            called = clf.classify_variants(as_variants(alleles, calls), f"s{i}").haplogroup
            assert _relation(tree, target, called) in (*ON_LINEAGE, "NA"), (target, pos, called)


def test_damage_on_untreated_data_ancient_bayesian_stays_on_lineage_and_plain_does_not(
    tree, classifiers, alleles, truth
) -> None:
    """
    15% deamination at 30% of sites, 3 x 40 targets. The guide and ancient-dna.md say plain
    `--bayesian` puts more men on another lineage than `--ancient --bayesian` (16 against 6
    of 80 on the real tree); on the minitree the same direction holds, 43 against 14 of
    480 over seeds 1-12 (12 against 6 of 120 over seeds 1-3, the ones run here). Bounds for the
    ancient engines: the highest seen over seeds 1-3 (6 and 0) plus 1.
    """
    off = {
        name: _tally(
            tree,
            clf,
            alleles,
            lambda target, rng, clf=clf: damaged_calls(
                alleles, noisy_calls(clf, target, 0.3, 0.0, rng, truth[target]), DAMAGE_RATE, rng
            ),
            seeds=(1, 2, 3),
        )["off"]
        for name, clf in classifiers.items()
    }

    assert off["bayesian_ancient"] <= 7, off
    assert off["heuristic_ancient"] <= 1, off
    assert off["bayesian"] > off["bayesian_ancient"], off


# Pinned counts (exact, ancestor, descendant, incompatible, NA) over seeds 1-3 (120 targets)
# at cells where the ranking rules decide the call: the floors above cannot see a change
# that moves a few calls between exact and ancestor. Not bounds: any change to the engine's
# ranking moves these, so update them on purpose, from a run.
# The heuristic_ancient cell flips 10% of calls, twice the 5% its branch test assumes (B6c);
# it was (43, 73, 0, 2, 2) under the flat count of 3.
PINNED = {
    # G11 (walk down to a subtree with 2 derived calls): was (48, 71, 0, 1, 0)
    (1.0, 0.1, "heuristic_ancient"): (54, 65, 0, 1, 0),
    # M2 (QC1 per-branch majority, QC3 by major clade): was (32, 63, 4, 21, 0)
    (1.0, 0.2, "heuristic"): (33, 69, 2, 16, 0),
    (0.5, 0.2, "heuristic"): (27, 85, 0, 8, 0),  # G11: was (23, 90, 0, 7, 0)
    # M2: was (32, 88, 0, 0, 0); G11: was (31, 88, 0, 1, 0)
    (0.3, 0.1, "heuristic"): (35, 83, 0, 2, 0),
    (0.5, 0.2, "bayesian"): (69, 31, 6, 14, 0),  # M3 lineage back-off: was (74, 16, 7, 23, 0)
}


@pytest.mark.parametrize("cell", PINNED, ids=str)
def test_ranking_is_pinned_where_noise_decides_it(tree, classifiers, alleles, truth, cell):
    density, error, engine = cell
    clf = classifiers[engine]
    counts = _tally(
        tree,
        clf,
        alleles,
        lambda target, rng: noisy_calls(clf, target, density, error, rng, truth[target]),
        seeds=(1, 2, 3),
    )
    got = tuple(counts[k] for k in (EXACT, "ancestor", "descendant", "incompatible", "NA"))
    assert got == PINNED[cell]


def test_noisy_and_damaged_calls_do_not_depend_on_the_order_of_the_input(
    classifiers, alleles, truth
) -> None:
    """The draws follow position order, not whatever order a classifier built its dict in."""
    clf = classifiers["heuristic"]
    target = sorted(truth)[5]
    shuffled = dict(reversed(list(truth[target].items())))

    assert noisy_calls(clf, target, 0.3, 0.02, random.Random(1), shuffled) == noisy_calls(
        clf, target, 0.3, 0.02, random.Random(1), truth[target]
    )
    assert damaged_calls(alleles, shuffled, 0.15, random.Random(1)) == damaged_calls(
        alleles, truth[target], 0.15, random.Random(1)
    )
