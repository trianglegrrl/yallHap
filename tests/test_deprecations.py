"""
Decision 22: public names with no caller are deprecated in 2.2 and removed in 3.0.

Each warns on use, or on access for the constant and the attribute, and names its
replacement or says there is none. yallHap's own code warns about none of them:
pyproject's filterwarnings = ["error"] fails the suite on any warning it raises.
"""

from __future__ import annotations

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


class TestLogLikelihood:
    def test_reading_it_warns(self) -> None:
        call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0)
        with pytest.deprecated_call(match=rf"log_likelihood.*{REMOVED_IN}.*no replacement"):
            assert call.log_likelihood is None

    def test_passing_it_warns_and_keeps_it(self) -> None:
        with pytest.deprecated_call(match="log_likelihood"):
            call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0, log_likelihood=-2.0)
        with pytest.deprecated_call():
            assert call.log_likelihood == -2.0
        assert call.to_dict()["log_likelihood"] == -2.0

    def test_an_ordinary_call_does_not_warn(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0)
            other = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0)
            assert call == other
            repr(call)
            assert "log_likelihood" not in call.to_dict()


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


def _assert_points_at_this_file(warning: warnings.WarningMessage) -> None:
    """The warning names the caller's line (stacklevel), not yallHap's."""
    # mutmut's trampoline adds a frame to every mutated function, so under mutmut no
    # stacklevel is right; the plain suite checks it
    if "mutmut.mutation.trampoline" in sys.modules:
        return
    assert warning.filename == __file__


def _one_deprecation(record: pytest.WarningsRecorder) -> warnings.WarningMessage:
    assert [w.category for w in record] == [DeprecationWarning]
    return record[0]


class TestLogLikelihoodWarnings:
    """The whole message, and that it points at the caller's line (stacklevel)."""

    def test_passing_it(self) -> None:
        with pytest.warns(DeprecationWarning) as record:
            HaplogroupCall(sample="S", haplogroup="R", confidence=1.0, log_likelihood=-2.0)
        warning = _one_deprecation(record)
        assert str(warning.message) == LOG_LIKELIHOOD_MESSAGE
        _assert_points_at_this_file(warning)

    def test_reading_it(self) -> None:
        call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0)
        with pytest.warns(DeprecationWarning) as record:
            call.log_likelihood  # noqa: B018
        warning = _one_deprecation(record)
        assert str(warning.message) == LOG_LIKELIHOOD_MESSAGE
        _assert_points_at_this_file(warning)

    def test_setting_it_warns_and_stores_it(self) -> None:
        call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0)
        with pytest.warns(DeprecationWarning) as record:
            call.log_likelihood = -3.5
        warning = _one_deprecation(record)
        assert str(warning.message) == LOG_LIKELIHOOD_MESSAGE
        _assert_points_at_this_file(warning)
        assert call.to_dict()["log_likelihood"] == -3.5

    def test_passing_none_stores_none_without_a_warning(self) -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            call = HaplogroupCall(sample="S", haplogroup="R", confidence=1.0, log_likelihood=None)
        assert call._log_likelihood is None
