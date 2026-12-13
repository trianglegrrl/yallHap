"""The heuristic's per-branch counts and the helpers built on them (K12).

_count_sites must read every call and every site at a shared position, however
the ones before them end; the helpers that rework its counts (_count_set_aside,
_damage_estimate, _na_status) are checked at the values they set.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from yallhap.classifier import (
    CALL_LOW_EVIDENCE,
    CALL_NO_CALL,
    HaplogroupClassifier,
    is_major_clade,
)
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree
from yallhap.vcf import Variant

# Two SNPs share position 100: a C>T transition and a C>A transversion. Two more
# share 400: a C>T site, where a T call could be damage, and a T>G site, where it
# is a plain ancestral call. The SNP at 300 is on a branch of its own.
SNPS_CSV = """name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup
TS1,,100,100,C,T,X
TV1,,100,100,C,A,X
LATE1,,300,300,G,A,C
DMG1,,400,400,C,T,X
TG1,,400,400,T,G,X
"""


def _classifier(tmp_path: Path, first: str, second: str, **kwargs) -> HaplogroupClassifier:
    """A tree whose branch A holds the SNP `first` and branch B the SNP `second`."""
    tree = Tree.from_dict(
        {
            "id": "",
            "children": [
                {"id": "A", "snps": first, "children": []},
                {"id": "B", "snps": second, "children": []},
                {"id": "C", "snps": "LATE1", "children": []},
            ],
        }
    )
    csv = tmp_path / "snps.csv"
    csv.write_text(SNPS_CSV)
    return HaplogroupClassifier(tree, SNPDatabase.from_csv(csv), **kwargs)


def _call(pos: int, ref: str, alt: str, genotype: int | None = 1) -> Variant:
    return Variant(chrom="Y", position=pos, ref=ref, alt=(alt,), genotype=genotype, quality=99)


class TestCountSitesReadsEverything:
    # Both orders, so the site that gives no evidence comes first in one of them
    ORDERS = pytest.mark.parametrize("first, second", [("TS1", "TV1"), ("TV1", "TS1")])

    @ORDERS
    def test_a_discordant_site_does_not_stop_the_next_site_at_its_position(
        self, tmp_path: Path, first: str, second: str
    ) -> None:
        # The A call is discordant at the C>T site and derived at the C>A site
        clf = _classifier(tmp_path, first, second)
        scores, _, _ = clf._count_sites({100: _call(100, "C", "A")}, damage_filter=False)

        holder = "A" if first == "TV1" else "B"
        assert scores[holder]["derived"] == 1

    @ORDERS
    def test_an_unusable_site_does_not_stop_the_next_site_at_its_position(
        self, tmp_path: Path, first: str, second: str
    ) -> None:
        # Under --transversions-only the C>T site is unusable, the C>A site is not
        clf = _classifier(tmp_path, first, second, transversions_only=True)
        scores, _, _ = clf._count_sites({100: _call(100, "C", "A")}, damage_filter=False)

        holder = "A" if first == "TV1" else "B"
        assert scores[holder]["derived"] == 1

    @pytest.mark.parametrize("first, second", [("DMG1", "TG1"), ("TG1", "DMG1")])
    def test_a_call_set_aside_as_damage_does_not_stop_the_next_site_at_its_position(
        self, tmp_path: Path, first: str, second: str
    ) -> None:
        # Without read counts the derived T at the C>T site is left for the sample to decide
        clf = _classifier(tmp_path, first, second)
        scores, set_aside, _ = clf._count_sites({400: _call(400, "C", "T")}, damage_filter=True)

        holder = "A" if first == "TG1" else "B"
        assert scores[holder]["ancestral"] == 1
        assert set_aside == {"B" if holder == "A" else "A": 1}

    @pytest.mark.parametrize(
        "before",
        [_call(50, "C", "T"), _call(100, "C", "A", genotype=None)],
        ids=["off-tree position", "no-call"],
    )
    def test_a_call_with_no_site_does_not_stop_the_calls_after_it(
        self, tmp_path: Path, before: Variant
    ) -> None:
        clf = _classifier(tmp_path, "TS1", "TV1")
        variants = {before.position: before, 300: _call(300, "G", "A")}

        scores, _, _ = clf._count_sites(variants, damage_filter=False)

        assert scores["C"]["derived"] == 1


class TestCountSetAside:
    def test_set_aside_calls_move_from_missing_and_damage_to_derived(self) -> None:
        scores = {
            "A": {"derived": 1, "ancestral": 2, "missing": 3, "damage": 2},
            "B": {"derived": 0, "ancestral": 1, "missing": 4, "damage": 0},
        }

        counted = HaplogroupClassifier._count_set_aside(scores, {"A": 2})

        assert counted == {
            "A": {"derived": 3, "ancestral": 2, "missing": 1, "damage": 0},
            "B": {"derived": 0, "ancestral": 1, "missing": 4, "damage": 0},
        }


class TestDamageEstimate:
    def test_one_ancestral_call_that_is_not_a_trial_admits_a_branch(self) -> None:
        scores = {"A": {"derived": 0, "ancestral": 1, "missing": 0, "damage": 1}}

        assert HaplogroupClassifier._damage_estimate(scores, {"A": 1}, {}) == (1, 1)

    def test_an_ancestral_call_that_is_a_trial_does_not_admit_it(self) -> None:
        scores = {"A": {"derived": 0, "ancestral": 1, "missing": 0, "damage": 1}}

        assert HaplogroupClassifier._damage_estimate(scores, {"A": 1}, {"A": 1}) == (0, 0)


class TestNaStatus:
    """A derived call, or a call set aside as possible damage, makes an NA low_evidence."""

    @pytest.mark.parametrize(
        "counts, status",
        [
            ({"derived": 1, "ancestral": 0, "missing": 2, "damage": 0}, CALL_LOW_EVIDENCE),
            ({"derived": 0, "ancestral": 0, "missing": 2, "damage": 1}, CALL_LOW_EVIDENCE),
            ({"derived": 1, "ancestral": 0, "missing": 2, "damage": 1}, CALL_LOW_EVIDENCE),
            ({"derived": 0, "ancestral": 3, "missing": 2, "damage": 0}, CALL_NO_CALL),
            # A branch's counts may leave out a zero: an absent count reads as 0
            ({"derived": 1}, CALL_LOW_EVIDENCE),
            ({"damage": 1}, CALL_LOW_EVIDENCE),
            ({"ancestral": 3}, CALL_NO_CALL),
        ],
    )
    def test_status(self, counts: dict[str, int], status: str) -> None:
        assert HaplogroupClassifier._na_status({"A": counts}) == status

    def test_no_branches_is_no_call(self) -> None:
        assert HaplogroupClassifier._na_status({}) == CALL_NO_CALL


class TestIsMajorClade:
    @pytest.mark.parametrize("name", ["B", "C", "R", "T", "A00", "A0", "A1a", "A1b1"])
    def test_major(self, name: str) -> None:
        assert is_major_clade(name)

    @pytest.mark.parametrize("name", ["A", "U", "Z", "t", "BT", "CT", "R1b", "A1"])
    def test_not_major(self, name: str) -> None:
        assert not is_major_clade(name)
