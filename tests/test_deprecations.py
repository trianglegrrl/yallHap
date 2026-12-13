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
