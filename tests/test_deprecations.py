"""
Decision 22: public names with no caller are deprecated in 2.2 and removed in 3.0.

Each warns on use (the module names on access), and names its replacement or says there
is none. HaplogroupCall.log_likelihood warns only when passed a value: it stays an
ordinary dataclass field, so equality, repr, asdict, fields and replace behave as they
did at 92f98c5 for everyone who doesn't use it. yallHap's own code warns about none of
them: pyproject's filterwarnings = ["error"] fails the suite on any warning it raises.
"""

from __future__ import annotations

import dataclasses
import os
import sys
import warnings
from pathlib import Path

import pytest
from minitree import MINITREE_DIR, load_snp_db, load_tree

from yallhap import ancient
from yallhap.classifier import HaplogroupCall
from yallhap.isogg import ISOGGDatabase, ISOGGMapper
from yallhap.snps import SNPDatabase

REMOVED_IN = "removed in 3.0"
MODULE_NAMES = {
    "DamageFilter": "ancient_mode=True",
    "TransversionOnlyFilter": "is_transversion",
    "DamagePattern": "no replacement",
    "DEAMINATION_DAMAGE": "no replacement",
}


@pytest.mark.parametrize(("name", "replacement"), sorted(MODULE_NAMES.items()))
def test_module_names_warn_on_access(name: str, replacement: str) -> None:
    with pytest.deprecated_call(match=rf"ancient\.{name}.*{REMOVED_IN}.*{replacement}"):
        value = getattr(ancient, name)
    assert value is not None


def test_from_import_warns_too() -> None:
    with pytest.deprecated_call(match="DamageFilter"):
        from yallhap.ancient import DamageFilter  # noqa: F401


def test_the_deprecated_classes_still_work() -> None:
    with pytest.deprecated_call():
        damage = ancient.DamageFilter()
        transversions = ancient.TransversionOnlyFilter()
    assert damage.is_damage_like("C", "T")
    assert transversions.is_allowed("A", "C") and not transversions.is_allowed("A", "G")


def test_an_unknown_module_name_is_still_an_attribute_error() -> None:
    with pytest.raises(AttributeError, match="no_such_name"):
        ancient.no_such_name  # noqa: B018


def test_from_ybrowse_vcf_warns_naming_the_csv_loader(tmp_path: Path) -> None:
    vcf = tmp_path / "snps.vcf"
    vcf.write_text("##fileformat=VCFv4.2\nchrY\t2781480\tM42\tC\tT\t.\t.\t.\n")
    with pytest.deprecated_call(match=rf"from_ybrowse_vcf.*{REMOVED_IN}.*SNPDatabase\.load"):
        db = SNPDatabase.from_ybrowse_vcf(vcf)
    assert len(db) == 1


def test_from_isogg_warns_saying_there_is_none() -> None:
    mapper = ISOGGMapper(load_tree(), ISOGGDatabase())
    with pytest.deprecated_call(match=rf"from_isogg.*{REMOVED_IN}.*no replacement"):
        assert mapper.from_isogg("R1b") is None


def test_building_an_ancient_classifier_warns_about_none() -> None:
    """The damage filtering yallHap uses itself doesn't go through the deprecated names."""
    from yallhap.classifier import HaplogroupClassifier

    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        db = SNPDatabase.load(MINITREE_DIR / "snps_grch38.csv")
        assert len(db) == len(load_snp_db("grch38"))
        HaplogroupClassifier(load_tree(), db, reference="grch38", ancient_mode=True)


LOG_LIKELIHOOD_MESSAGE = (
    "HaplogroupCall.log_likelihood is deprecated and will be removed in 3.0; "
    "there is no replacement"
)


def _under_mutmut() -> bool:
    return "MUTANT_UNDER_TEST" in os.environ or "mutmut.mutation.trampoline" in sys.modules


def _assert_points_at_this_file(warning: warnings.WarningMessage) -> None:
    """The warning names the caller's line (stacklevel), not yallHap's."""
    # mutmut's trampoline adds a frame to every mutated function, so under mutmut no
    # stacklevel is right; the plain suite checks it
    if _under_mutmut():
        return
    assert warning.filename == __file__


def _one_deprecation(record: pytest.WarningsRecorder) -> warnings.WarningMessage:
    assert [w.category for w in record] == [DeprecationWarning]
    return record[0]


def _call(**fields: object) -> HaplogroupCall:
    return HaplogroupCall(sample="S", haplogroup="R", confidence=1.0, **fields)  # type: ignore[arg-type]


class TestLogLikelihoodWarning:
    """Passing a value warns, with the whole message, at the caller's line."""

    def test_passing_a_value_warns(self) -> None:
        with pytest.warns(DeprecationWarning) as record:
            call = _call(log_likelihood=-2.0)
        warning = _one_deprecation(record)
        assert str(warning.message) == LOG_LIKELIHOOD_MESSAGE
        _assert_points_at_this_file(warning)
        assert call.log_likelihood == -2.0
        assert call.to_dict()["log_likelihood"] == -2.0

    def test_passing_none_does_not(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert _call(log_likelihood=None).log_likelihood is None


# HaplogroupCall as it was at 92f98c5, before the deprecation (measured on that commit)
FIELDS_AT_92F98C5 = [
    "sample", "haplogroup", "confidence", "confidence_type", "qc_scores", "path",
    "defining_snps", "alternatives", "snp_stats", "reference", "tree_version", "posterior",
    "credible_set_95", "log_likelihood", "reference_data", "call_status", "stopped_above",
]  # fmt: skip
REPR_AT_92F98C5 = (
    "HaplogroupCall(sample='S', haplogroup='R', confidence=1.0, confidence_type='support_score', "
    "qc_scores=QCScores(qc1_backbone=None, qc2_terminal=None, qc3_path=None), path=[], "
    "defining_snps=[], alternatives=[], snp_stats=SNPStats(informative_tested=0, derived=0, "
    "ancestral=0, missing=0, filtered_damage=0, path_tested=0, path_derived=0, "
    "path_ancestral=0, path_missing=0), reference='', tree_version='', posterior=None, "
    "credible_set_95=[], log_likelihood=None, reference_data={}, call_status='ok', "
    "stopped_above=None)"
)


class TestHaplogroupCallAsAt92f98c5:
    """For anyone who doesn't pass log_likelihood, nothing changed, and nothing warns."""

    @pytest.fixture(autouse=True)
    def _no_warnings(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            yield

    def test_fields(self) -> None:
        assert [f.name for f in dataclasses.fields(HaplogroupCall)] == FIELDS_AT_92F98C5

    def test_constructor_parameters(self) -> None:
        import inspect

        assert list(inspect.signature(HaplogroupCall).parameters) == FIELDS_AT_92F98C5

    def test_repr(self) -> None:
        assert repr(_call()) == REPR_AT_92F98C5

    def test_asdict(self) -> None:
        as_dict = dataclasses.asdict(_call())
        assert list(as_dict) == FIELDS_AT_92F98C5
        assert as_dict["log_likelihood"] is None

    def test_equality_includes_it(self) -> None:
        assert _call() == _call()
        with pytest.deprecated_call():
            other = _call(log_likelihood=-1.0)
        assert _call() != other

    def test_replace(self) -> None:
        call = _call()
        assert dataclasses.replace(call) == call
        assert dataclasses.replace(call, haplogroup="R1b").log_likelihood is None

    def test_reading_and_setting_it(self) -> None:
        call = _call()
        assert call.log_likelihood is None
        call.log_likelihood = -3.5
        assert call.log_likelihood == -3.5

    def test_to_dict_leaves_it_out(self) -> None:
        assert "log_likelihood" not in _call().to_dict()


def test_dir_lists_the_deprecated_names_without_warning() -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        names = dir(ancient)
    assert set(MODULE_NAMES) <= set(names)
    assert {"is_transversion", "apply_damage_rescale"} <= set(names)


def test_import_star_no_longer_exports_them() -> None:
    namespace: dict[str, object] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        exec("from yallhap.ancient import *", namespace)
    assert not set(MODULE_NAMES) & set(namespace)
    assert "is_transversion" in namespace


# F5 (Decision 13): classify_batch(threads=) is accepted, warns and runs single-threaded.
# 3.0 removes it, so any value passed warns, 1 included; only leaving it out is silent.

THREADS_MESSAGE = (
    "HaplogroupClassifier.classify_batch(threads=) is deprecated and will be removed in 3.0; "
    "it runs one sample after another whatever its value"
)


class TestClassifyBatchThreads:
    @pytest.fixture(scope="class")
    @classmethod
    def batch(cls, tmp_path_factory: pytest.TempPathFactory):
        from minitree import site_alleles, true_calls, write_vcf

        from yallhap.classifier import HaplogroupClassifier

        clf = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
        targets = ["R-L21", "E-M2", "I-FTB22815", "R-P312"]
        out = tmp_path_factory.mktemp("batch") / "multi.vcf.gz"
        vcf = write_vcf(out, site_alleles(clf), {t: true_calls(clf, t) for t in targets})
        return clf, vcf, ["R-P312", "R-L21", "I-FTB22815", "E-M2"]

    def test_threads_4_warns_at_the_callers_line(self, batch) -> None:
        clf, vcf, order = batch
        with pytest.warns(DeprecationWarning) as record:
            clf.classify_batch(vcf, order, threads=4)
        warning = _one_deprecation(record)
        assert str(warning.message) == THREADS_MESSAGE
        _assert_points_at_this_file(warning)

    def test_threads_4_and_1_give_the_calls_passing_nothing_does(self, batch) -> None:
        clf, vcf, order = batch
        serial = clf.classify_batch(vcf, order)
        with pytest.deprecated_call():
            parallel = clf.classify_batch(vcf, order, threads=4)
        with pytest.deprecated_call():
            assert [c.to_dict() for c in clf.classify_batch(vcf, order, threads=1)] == [
                c.to_dict() for c in serial
            ]

        assert [c.sample for c in parallel] == order
        assert [c.to_dict() for c in parallel] == [c.to_dict() for c in serial]
        assert {c.sample: c.haplogroup for c in parallel} == {t: t for t in order}

    def test_threads_4_runs_in_the_callers_thread_in_input_order(self, batch, monkeypatch) -> None:
        import threading

        clf, vcf, order = batch
        seen: list[tuple[str, int]] = []
        classify_variants = clf._classify_variants

        def spy(variants, sample):
            seen.append((sample, threading.get_ident()))
            return classify_variants(variants, sample)

        monkeypatch.setattr(clf, "_classify_variants", spy)
        progress: list[int] = []
        with pytest.deprecated_call():
            clf.classify_batch(vcf, order, threads=4, progress_callback=lambda: progress.append(1))

        assert seen == [(s, threading.get_ident()) for s in order]
        assert len(progress) == len(order)

    @pytest.mark.parametrize("threads", [1, 4, 0])
    def test_any_value_passed_warns(self, batch, threads) -> None:
        clf, vcf, order = batch
        with pytest.warns(DeprecationWarning) as record:
            clf.classify_batch(vcf, order, threads=threads)
        assert str(_one_deprecation(record).message) == THREADS_MESSAGE

    def test_passing_nothing_does_not_warn(self, batch) -> None:
        clf, vcf, order = batch
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert len(clf.classify_batch(vcf, order)) == len(order)


# D10 (Decision 22): score_variant_with_ad's damage arguments. Any value passed warns,
# the old defaults included, as 3.0 removes them. Reading VariantScore's
# quality_factor and damage_probability doesn't warn: equality, repr, asdict and replace
# read every field by attribute, so a warning on read would fire for everyone.

SCORE_MESSAGE = (
    "score_variant_with_ad(is_ancient=, damage_rate=) is deprecated and will be removed in "
    "3.0; HaplogroupClassifier(bayesian=True, ancient_mode=True) models damage itself"
)


def _score_inputs():
    from yallhap.snps import SNP
    from yallhap.vcf import Variant

    variant = Variant(
        chrom="Y", position=100, ref="C", alt=("T",), genotype=1, quality=99, allele_depth=(0, 30)
    )
    return variant, SNP(name="CT", position_grch38=100, ancestral="C", derived="T", haplogroup="R")


class TestScoreVariantWithAdDamageArguments:
    @pytest.mark.parametrize(
        "kwargs",
        [
            {"is_ancient": True},
            {"is_ancient": False},
            {"damage_rate": 0.2},
            {"damage_rate": 0.1},
            {"is_ancient": True, "damage_rate": 0.3},
            {"is_ancient": False, "damage_rate": 0.1},
        ],
        ids=[
            "is_ancient",
            "is_ancient=False",
            "damage_rate",
            "damage_rate=0.1",
            "both",
            "both defaults",
        ],
    )
    def test_passing_either_warns_once_at_the_callers_line(self, kwargs) -> None:
        from yallhap.scoring import score_variant_with_ad

        with pytest.warns(DeprecationWarning) as record:
            score_variant_with_ad(*_score_inputs(), **kwargs)
        warning = _one_deprecation(record)
        assert str(warning.message) == SCORE_MESSAGE
        _assert_points_at_this_file(warning)

    def test_the_result_is_unchanged(self) -> None:
        from yallhap.scoring import compute_damage_probability, score_variant_with_ad

        with pytest.deprecated_call():
            score = score_variant_with_ad(*_score_inputs(), is_ancient=True, damage_rate=0.3)
        assert score.damage_probability == compute_damage_probability("C", "T", 0.3)
        with pytest.deprecated_call():
            score = score_variant_with_ad(*_score_inputs(), is_ancient=True)
        assert score.damage_probability == compute_damage_probability("C", "T", 0.1)

    def test_the_old_defaults_give_the_score_passing_nothing_does(self) -> None:
        from yallhap.scoring import score_variant_with_ad

        with pytest.deprecated_call():
            explicit = score_variant_with_ad(*_score_inputs(), is_ancient=False, damage_rate=0.1)
        assert explicit == score_variant_with_ad(*_score_inputs())

    def test_passing_nothing_does_not_warn(self) -> None:
        from yallhap.scoring import score_variant_with_ad

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            score = score_variant_with_ad(*_score_inputs())
        assert score.damage_probability == 0.0

    def test_the_ancient_bayesian_engine_warns_about_none(self, tmp_path: Path) -> None:
        from minitree import site_alleles, true_calls, write_vcf

        from yallhap.classifier import HaplogroupClassifier

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            clf = HaplogroupClassifier(
                load_tree(), load_snp_db("grch38"), reference="grch38", bayesian=True,
                ancient_mode=True, min_depth=1, min_quality=0,
            )  # fmt: skip
            calls = true_calls(clf, "R-L21")
            vcf = write_vcf(tmp_path / "s.vcf.gz", site_alleles(clf), {"S1": calls})
            assert clf.classify(vcf, "S1").haplogroup.startswith("R")


class TestVariantScoreUnchanged:
    """Its fields stay ordinary: nothing about a VariantScore warns."""

    def test_fields_equality_repr_asdict_replace_and_reads(self) -> None:
        from yallhap.scoring import VariantScore

        with warnings.catch_warnings():
            warnings.simplefilter("error")
            score = VariantScore(-0.1, 0.9, True, 1.0, 0.99, 0.05)
            assert [f.name for f in dataclasses.fields(VariantScore)] == [
                "log_likelihood", "weight", "is_derived", "support_ratio", "quality_factor",
                "damage_probability",
            ]  # fmt: skip
            assert score == VariantScore(-0.1, 0.9, True, 1.0, 0.99, 0.05)
            assert repr(score) == (
                "VariantScore(log_likelihood=-0.1, weight=0.9, is_derived=True, "
                "support_ratio=1.0, quality_factor=0.99, damage_probability=0.05)"
            )
            assert dataclasses.asdict(score)["damage_probability"] == 0.05
            assert dataclasses.replace(score, weight=0.5).quality_factor == 0.99
            assert (score.quality_factor, score.damage_probability) == (0.99, 0.05)
