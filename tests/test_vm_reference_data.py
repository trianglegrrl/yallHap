"""
The reference data itself, loaded as the VM tier finds it (K9).

Run by `scripts/vm_tier.py` (or `pytest -m vm` with YALLHAP_TEST_DATA set), never by the
default run. K6b and K11 add their own vm tests beside this one.
"""

from __future__ import annotations

import pytest
from conftest import require_data

from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

pytestmark = pytest.mark.vm


def test_full_yfull_tree_loads_and_has_the_published_scale() -> None:
    tree = Tree.from_json(require_data("yfull_tree.json"))
    assert len(tree) > 50_000


def test_grch38_snp_database_loads_and_places_snps_on_the_tree() -> None:
    tree = Tree.from_json(require_data("yfull_tree.json"))
    db = SNPDatabase.from_ybrowse_gff_csv(require_data("ybrowse_snps_grch38.csv"))
    assert len(db) > 100_000
    assert "M269" in db and "R-M269" in tree
