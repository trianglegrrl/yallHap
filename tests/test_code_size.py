"""Size and immutability limits on ``src/yallhap/`` (task I4).

A module is at most 800 lines, a function at most 50 (its ``def`` line to its last line,
docstring included, decorators not), and a dataclass is frozen. Each exception is named
below with its reason. The lists may only shrink: a function that grows past the limit,
or a new mutable dataclass, fails here, and so does an entry that no longer applies.
"""

from __future__ import annotations

import ast
from collections.abc import Iterator
from pathlib import Path

PACKAGE = Path(__file__).parent.parent / "src" / "yallhap"
MAX_FILE_LINES = 800
MAX_FUNCTION_LINES = 50

_KEPT_WHOLE = "kept whole by I4, a pure move; split it when it next changes"
_A_COMMAND = "a click command, one sequence of steps; " + _KEPT_WHOLE

# module: reason
LONG_FILES: dict[str, str] = {}

# module:qualified name: reason
LONG_FUNCTIONS: dict[str, str] = {
    "bam.py:BAMReader.pileup_at_position": _KEPT_WHOLE,
    "bam.py:BAMReader.pileup_at_positions": _KEPT_WHOLE,
    "bayesian.py:BayesianClassifier.__init__": _KEPT_WHOLE,
    "bayesian.py:compute_branch_likelihood": _KEPT_WHOLE,
    "bayesian.py:BayesianClassifier.compute_posteriors": _KEPT_WHOLE,
    "classifier.py:HaplogroupClassifier.__init__": _KEPT_WHOLE,
    "classifier.py:HaplogroupClassifier._build_position_index": _KEPT_WHOLE,
    "classifier.py:HaplogroupClassifier._classify_bayesian": _KEPT_WHOLE,
    "classifier.py:HaplogroupClassifier._classify_variants": _KEPT_WHOLE,
    "classifier.py:classify": _KEPT_WHOLE,
    "cli.py:download": _A_COMMAND,
    "cli_batch.py:batch": _A_COMMAND,
    "cli_classify.py:classify": _A_COMMAND,
    "download.py:_fetch_once": _KEPT_WHOLE,
    "eigenstrat.py:write_haploid_vcf": _KEPT_WHOLE,
    "heuristic.py:_HeuristicEngine._find_best_haplogroup": _KEPT_WHOLE,
    "scoring.py:compute_variant_weight": _KEPT_WHOLE,
    "scoring.py:score_variant_with_ad": _KEPT_WHOLE,
    "snps.py:SNPDatabase._parse_ybrowse_gff_row": _KEPT_WHOLE,
    "snps.py:SNPDatabase.lift_to_t2t": _KEPT_WHOLE,
    "tree.py:Tree._build_from_yfull_nested": _KEPT_WHOLE,
}

_PUBLIC = (
    "public: freezing it would stop callers setting its fields and make it hashable, "
    "a change of behaviour a pure move can't make"
)

# module:class: reason
MUTABLE_DATACLASSES: dict[str, str] = {
    "ancient.py:_DamagePattern": "deprecated by Decision 22 and removed in 3.0",
    "bam.py:PileupResult": _PUBLIC,
    "bayesian.py:BranchLikelihood": _PUBLIC,
    "call.py:HaplogroupCall": (
        _PUBLIC + "; log_likelihood stays an ordinary field so that replace() and "
        "asdict() behave as before (Decision 22)"
    ),
    "call.py:QCScores": _PUBLIC,
    "call.py:SNPStats": _PUBLIC,
    "isogg.py:ISOGGSNP": _PUBLIC,
    "scoring.py:VariantScore": _PUBLIC,
    "snps.py:SNP": _PUBLIC,
    "tree.py:Node": _PUBLIC,
    "validation.py:ComparisonResult": _PUBLIC,
    "validation.py:ValidationMetrics": _PUBLIC,
    "validation.py:ValidationResult": _PUBLIC,
    "vcf.py:Variant": _PUBLIC,
}


def _modules() -> Iterator[tuple[str, str]]:
    for path in sorted(PACKAGE.rglob("*.py")):
        yield path.relative_to(PACKAGE).as_posix(), path.read_text(encoding="utf-8")


MODULES = dict(_modules())
TREES = {name: ast.parse(source) for name, source in MODULES.items()}


def _function_lengths(tree: ast.Module) -> Iterator[tuple[str, int]]:
    """(qualified name, lines from the def line) of every function, methods as Class.name."""

    def walk(node: ast.AST, prefix: str) -> Iterator[tuple[str, int]]:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                assert child.end_lineno is not None
                yield prefix + child.name, child.end_lineno - child.lineno + 1
                yield from walk(child, f"{prefix}{child.name}.")
            elif isinstance(child, ast.ClassDef):
                yield from walk(child, f"{prefix}{child.name}.")
            else:
                yield from walk(child, prefix)

    return walk(tree, "")


def _long_files() -> set[str]:
    return {name for name, source in MODULES.items() if len(source.splitlines()) > MAX_FILE_LINES}


def _long_functions() -> set[str]:
    return {
        f"{name}:{function}"
        for name, tree in TREES.items()
        for function, length in _function_lengths(tree)
        if length > MAX_FUNCTION_LINES
    }


def _is_frozen_dataclass(decorator: ast.expr) -> bool | None:
    """True for ``@dataclass(frozen=True)``, False for another ``@dataclass``, None for a
    decorator that is not ``dataclass``."""
    func = decorator.func if isinstance(decorator, ast.Call) else decorator
    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
    if name != "dataclass":
        return None
    keywords = decorator.keywords if isinstance(decorator, ast.Call) else []
    return any(
        k.arg == "frozen" and isinstance(k.value, ast.Constant) and k.value.value is True
        for k in keywords
    )


def _mutable_dataclasses() -> set[str]:
    return {
        f"{name}:{node.name}"
        for name, tree in TREES.items()
        for node in ast.walk(tree)
        if isinstance(node, ast.ClassDef)
        and any(_is_frozen_dataclass(d) is False for d in node.decorator_list)
    }


def test_no_module_is_over_800_lines_but_the_named_ones() -> None:
    assert _long_files() == set(LONG_FILES)


def test_no_function_is_over_50_lines_but_the_named_ones() -> None:
    assert _long_functions() == set(LONG_FUNCTIONS)


def test_every_dataclass_is_frozen_but_the_named_ones() -> None:
    assert _mutable_dataclasses() == set(MUTABLE_DATACLASSES)


def test_the_measure_counts_a_function_from_its_def_line() -> None:
    tree = ast.parse("@decorator\ndef f():\n" + "    x = 1\n" * 50)
    assert dict(_function_lengths(tree)) == {"f": 51}


def test_a_method_is_named_by_its_class() -> None:
    tree = ast.parse("class A:\n    def f(self):\n        pass\n\ndef f():\n    pass\n")
    assert dict(_function_lengths(tree)) == {"A.f": 2, "f": 2}


def test_a_dataclass_without_frozen_is_found_mutable() -> None:
    node = ast.parse("@dataclass\nclass A: pass").body[0]
    assert isinstance(node, ast.ClassDef)
    assert _is_frozen_dataclass(node.decorator_list[0]) is False


def test_a_frozen_dataclass_is_found_frozen() -> None:
    node = ast.parse("@dataclass(frozen=True, slots=True)\nclass A: pass").body[0]
    assert isinstance(node, ast.ClassDef)
    assert _is_frozen_dataclass(node.decorator_list[0]) is True
