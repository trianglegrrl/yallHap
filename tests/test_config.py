"""One frozen config holds the defaults of every entry point (task I1, Decision 24).

Each entry point takes its defaults from `yallhap.config.DEFAULTS` by
reference, so these tests pin every default to the config: changing a value
in the config moves every entry point with it, and an entry point that
grows its own default fails here.
"""

from __future__ import annotations

import dataclasses
import importlib.util
import inspect
import sys
from pathlib import Path
from typing import Any

import click
import pytest
from minitree import load_snp_db, load_tree

import yallhap
from yallhap import bam
from yallhap.classifier import HaplogroupClassifier
from yallhap.cli import _filter_options
from yallhap.cli import batch as cli_batch
from yallhap.cli import classify as cli_classify
from yallhap.config import DEFAULTS, ClassifierDefaults

REPO = Path(__file__).resolve().parents[1]

# CLI option name -> config field (the filters are checked separately, by mode)
CLI_FIELDS = {
    "reference": "reference",
    "damage_rescale": "damage_rescale",
    "prior_type": "prior_type",
    "error_rate": "error_rate",
    "damage_rate": "damage_rate",
    "branch_p_value": "branch_p_value",
    "branch_error_rate": "branch_error_rate",
    "min_depth": "min_depth",
    "min_quality": "min_quality",
}
# classify-only options: the BAM pileup filters
CLASSIFY_ONLY = {
    "min_base_quality": "min_base_quality",
    "min_mapping_quality": "min_mapping_quality",
}


def _params(command: Any) -> dict[str, Any]:
    return {p.name: p.default for p in command.params}


class TestTheConfig:
    def test_it_is_frozen(self) -> None:
        with pytest.raises(dataclasses.FrozenInstanceError):
            DEFAULTS.min_depth = 1  # type: ignore[misc]

    def test_it_holds_the_cli_defaults(self) -> None:
        assert ClassifierDefaults() == DEFAULTS
        assert DEFAULTS.filters(ancient=False) == (10, 20)
        assert DEFAULTS.filters(ancient=True) == (1, 0)


class TestEveryEntryPointUsesIt:
    @pytest.mark.parametrize("command", [cli_classify, cli_batch], ids=["classify", "batch"])
    def test_the_cli(self, command: Any) -> None:
        params = _params(command)
        for option, name in CLI_FIELDS.items():
            assert params[option] == getattr(DEFAULTS, name), option

    @pytest.mark.parametrize("command", [cli_classify, cli_batch], ids=["classify", "batch"])
    def test_the_cli_help_states_the_config(self, command: Any) -> None:
        helps = {p.name: getattr(p, "help", "") or "" for p in command.params}
        for option, name in {**CLI_FIELDS, **CLASSIFY_ONLY}.items():
            if option in helps and "[default: " in helps[option]:
                assert f"[default: {getattr(DEFAULTS, name)}" in helps[option], option
        for option, ancient, paired in (
            ("min_depth", DEFAULTS.ancient_min_depth, DEFAULTS.paired_min_depth),
            ("min_quality", DEFAULTS.ancient_min_quality, DEFAULTS.paired_min_quality),
        ):
            assert ancient == paired  # the help gives one number for both
            assert f"; {ancient} with --ancient, or for calls with a" in helps[option]

    @pytest.mark.parametrize("ancient", [False, True])
    def test_the_cli_ancient_filters(self, ancient: bool) -> None:
        with click.Context(cli_classify) as ctx:
            for name, value in _params(cli_classify).items():
                ctx.set_parameter_source(name, click.core.ParameterSource.DEFAULT)
                ctx.params[name] = value
            filters = _filter_options(ancient, DEFAULTS.min_depth, DEFAULTS.min_quality)

        # None leaves the choice to the classifier, which looks at what each call carries
        assert filters == (DEFAULTS.filters(ancient=True) if ancient else (None, None))

    def test_classify_pileup_filters(self) -> None:
        params = _params(cli_classify)
        for option, name in CLASSIFY_ONLY.items():
            assert params[option] == getattr(DEFAULTS, name), option

    @pytest.mark.parametrize("ancient", [False, True])
    def test_the_constructor(self, ancient: bool) -> None:
        clf = HaplogroupClassifier(load_tree(), load_snp_db(), ancient_mode=ancient)

        assert (clf.min_depth, clf.min_quality) == DEFAULTS.filters(ancient=ancient)
        assert clf.reference == DEFAULTS.reference
        assert clf.damage_rescale == DEFAULTS.damage_rescale
        assert clf.error_rate == DEFAULTS.error_rate
        assert clf.damage_rate == DEFAULTS.damage_rate
        assert clf.prior_type == DEFAULTS.prior_type
        assert clf.branch_p_value == DEFAULTS.branch_p_value
        assert clf.branch_error_rate == DEFAULTS.branch_error_rate

    def test_the_constructor_keeps_explicit_filters(self) -> None:
        clf = HaplogroupClassifier(
            load_tree(), load_snp_db(), ancient_mode=True, min_depth=4, min_quality=7
        )

        assert (clf.min_depth, clf.min_quality) == (4, 7)

    @pytest.mark.parametrize("ancient", [False, True])
    def test_yallhap_classify(self, ancient: bool, monkeypatch: pytest.MonkeyPatch) -> None:
        built: list[HaplogroupClassifier] = []

        class Capture(HaplogroupClassifier):
            def __init__(self, **kwargs: Any) -> None:
                super().__init__(**kwargs)
                built.append(self)

            def classify(self, *_: Any, **__: Any) -> Any:
                return None

        monkeypatch.setattr("yallhap.classifier.HaplogroupClassifier", Capture)
        yallhap.classify("x.vcf.gz", load_tree(), load_snp_db(), ancient=ancient)

        assert (built[0].min_depth, built[0].min_quality) == DEFAULTS.filters(ancient=ancient)
        signature = inspect.signature(yallhap.classify).parameters
        for name in ("reference", "damage_rescale", "error_rate", "damage_rate"):
            assert signature[name].default == getattr(DEFAULTS, name), name
        assert signature["prior"].default == DEFAULTS.prior_type
        assert signature["branch_p_value"].default == DEFAULTS.branch_p_value
        assert signature["branch_error_rate"].default == DEFAULTS.branch_error_rate

    def test_the_bam_readers(self) -> None:
        clf_bam = inspect.signature(HaplogroupClassifier.classify_from_bam).parameters
        for fn in (bam.BAMReader.__init__, bam.read_bam_variants):
            params = inspect.signature(fn).parameters
            assert params["min_base_quality"].default == DEFAULTS.min_base_quality
            assert params["min_mapping_quality"].default == DEFAULTS.min_mapping_quality
        assert clf_bam["min_base_quality"].default == DEFAULTS.min_base_quality
        assert clf_bam["min_mapping_quality"].default == DEFAULTS.min_mapping_quality

    def test_validate_concordance(self) -> None:
        spec = importlib.util.spec_from_file_location(
            "validate_concordance_i1", REPO / "scripts" / "validate_concordance.py"
        )
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)

        for name, options in module.config_options().items():
            ancient = bool(options.get("ancient_mode"))
            expected = DEFAULTS.filters(ancient=True) if ancient else (None, None)
            assert (options["min_depth"], options["min_quality"]) == expected, name
