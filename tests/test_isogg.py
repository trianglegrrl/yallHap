"""
Tests for ISOGG SNP database and haplogroup mapping.

Following TDD - these tests are written first, before implementation.
"""

from __future__ import annotations

from pathlib import Path

import pytest


@pytest.fixture
def sample_isogg_file(fixtures_dir: Path) -> Path:
    """Return path to sample ISOGG file."""
    return fixtures_dir / "sample_isogg.txt"


@pytest.fixture
def full_isogg_file() -> Path:
    """Return path to full ISOGG file."""
    return Path(__file__).parent.parent / "data" / "isogg_snps_grch38.txt"


class TestISOGGDatabase:
    """Tests for ISOGG SNP database."""

    def test_load_from_pathphynder_format(self, sample_isogg_file: Path) -> None:
        """Loads ISOGG SNPs from pathPhynder format."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        assert len(db) > 50  # Sample file has ~100 SNPs

    def test_snp_has_haplogroup(self, sample_isogg_file: Path) -> None:
        """Each SNP has associated haplogroup."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        # A100 -> R1b1a1b1a1a2c1a1d5a
        snp = db.get_by_name("A100")
        assert snp is not None
        assert snp.haplogroup == "R1b1a1b1a1a2c1a1d5a"

    def test_position_lookup(self, sample_isogg_file: Path) -> None:
        """Can look up SNPs by position."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        # A100 is at position 11912037
        snp = db.get_by_position(11912037)
        assert snp is not None
        assert snp.name == "A100"

    def test_snp_attributes(self, sample_isogg_file: Path) -> None:
        """SNP has all expected attributes."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        snp = db.get_by_name("A100")
        assert snp is not None
        assert snp.position == 11912037
        assert snp.ancestral == "A"
        assert snp.derived == "T"

    def test_iteration(self, sample_isogg_file: Path) -> None:
        """Can iterate over all SNPs."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        snps = list(db)
        assert len(snps) > 0
        assert all(hasattr(snp, "name") for snp in snps)

    def test_full_database_size(self, full_isogg_file: Path) -> None:
        """Full ISOGG database has expected number of SNPs."""
        from yallhap.isogg import ISOGGDatabase

        if not full_isogg_file.exists():
            pytest.skip("Full ISOGG file not available")

        db = ISOGGDatabase.from_file(full_isogg_file)
        # Should have ~90k SNPs
        assert len(db) > 50000


class TestISOGGSNP:
    """Tests for ISOGG SNP dataclass."""

    def test_isogg_snp_creation(self) -> None:
        """ISOGGSNP can be created with all fields."""
        from yallhap.isogg import ISOGGSNP

        snp = ISOGGSNP(
            name="M269",
            haplogroup="R1b1a1b",
            position=2571333,
            ancestral="G",
            derived="A",
        )
        assert snp.name == "M269"
        assert snp.haplogroup == "R1b1a1b"
        assert snp.position == 2571333


class TestISOGGMapper:
    """Tests for YFull to ISOGG haplogroup mapping."""

    def test_yfull_to_isogg_major_groups(self, sample_isogg_file: Path) -> None:
        """Major YFull haplogroups map to ISOGG names."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        # Create a simple tree
        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["R"],
            "R": ["R1"],
            "R1": ["R1b"],
            "R1b": ["R-L21"],
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # These nodes carry no SNPs and the sample list has no R, R1 or R1b,
        # so nothing on the lineage has an ISOGG name
        assert mapper.to_isogg("R1b") is None
        assert mapper.lookup("R1b").status == "unmapped"

    def test_unmapped_has_no_isogg_name(self, sample_isogg_file: Path) -> None:
        """YFull nodes without an ISOGG match have no ISOGG name."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["R"],
            "R": ["R-XYZ123"],  # Made-up haplogroup not in ISOGG
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # Unknown haplogroup has no ISOGG name (E4: no "~" decoration)
        assert mapper.to_isogg("R-XYZ123") is None
        assert mapper.lookup("R-XYZ123").status == "unmapped"

    def test_multi_haplogroup_snp_prefers_matching_clade(self, sample_isogg_file: Path) -> None:
        """When SNP maps to multiple haplogroups, prefers one matching major clade."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        # L596 maps to both I2a2 and N1a1a1a1a1a6~ in sample file
        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["I"],
            "I": ["I2"],
            "I2": ["I-L596"],
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # I-L596 should map to I2a2 (matches I major clade), not N1a1a1a1a1a6~
        result = mapper.to_isogg("I-L596")
        assert result == "I2a2"

    def test_multi_haplogroup_snp_n_clade(self, sample_isogg_file: Path) -> None:
        """Multi-haplogroup SNP chooses N when that's the major clade."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        # Same L596 SNP but from N context
        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["N"],
            "N": ["N-L596"],
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # N-L596 should map to N1a1a1a1a1a6~ (matches N major clade)
        result = mapper.to_isogg("N-L596")
        assert result == "N1a1a1a1a1a6~"

    def test_get_isogg_haplogroups_at_position(self, sample_isogg_file: Path) -> None:
        """Can get all ISOGG haplogroups that have SNPs at a position."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        # Position 11912037 has SNP A100 for R1b1a1b1a1a2c1a1d5a
        haplogroups = db.get_haplogroups_at_position(11912037)
        assert len(haplogroups) >= 1
        assert "R1b1a1b1a1a2c1a1d5a" in haplogroups

    def test_direct_snp_lookup_priority(self, sample_isogg_file: Path) -> None:
        """Direct SNP name lookup takes priority over tree traversal."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        # A100 maps to R1b1a1b1a1a2c1a1d5a in sample ISOGG file
        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["R"],
            "R": ["R-A100"],  # SNP A100 in the haplogroup name
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # R-A100 should map to R1b1a1b1a1a2c1a1d5a via direct SNP lookup
        result = mapper.to_isogg("R-A100")
        assert result == "R1b1a1b1a1a2c1a1d5a"

    def test_to_isogg_from_snps_finds_most_specific(self, sample_isogg_file: Path) -> None:
        """to_isogg_from_snps finds the most specific haplogroup from SNP list."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict: dict[str, list[str]] = {'ROOT (Y-Chromosome "Adam")': []}
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # A100 -> R1b1a1b1a1a2c1a1d5a (very specific)
        # This should prefer the more specific haplogroup
        result = mapper.to_isogg_from_snps(["A100"])
        assert result is not None
        assert result == "R1b1a1b1a1a2c1a1d5a"

    def test_to_isogg_from_snps_empty_list(self, sample_isogg_file: Path) -> None:
        """to_isogg_from_snps returns None for empty SNP list."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict: dict[str, list[str]] = {'ROOT (Y-Chromosome "Adam")': []}
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        result = mapper.to_isogg_from_snps([])
        assert result is None

    def test_to_isogg_from_snps_unknown_snps(self, sample_isogg_file: Path) -> None:
        """to_isogg_from_snps returns None for unknown SNPs."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict: dict[str, list[str]] = {'ROOT (Y-Chromosome "Adam")': []}
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        result = mapper.to_isogg_from_snps(["FAKE_SNP_123", "UNKNOWN_456"])
        assert result is None

    def test_base_haplogroup_fallback(self, sample_isogg_file: Path) -> None:
        """Falls back to base haplogroup letter if in ISOGG database."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict = {
            'ROOT (Y-Chromosome "Adam")': ["I2"],
            "I2": [],
        }
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # The sample list has only I2 subclades, not I2 itself, and the node has
        # no SNPs: a subclade's name would claim too much, so there is none
        assert mapper.to_isogg("I2") is None

    def test_direct_snp_lookup_uses_major_clade_hint(self, sample_isogg_file: Path) -> None:
        """Direct SNP lookup in to_isogg uses major clade from YFull name."""
        from yallhap.isogg import ISOGGDatabase, ISOGGMapper
        from yallhap.tree import Tree

        tree_dict: dict[str, list[str]] = {'ROOT (Y-Chromosome "Adam")': []}
        tree = Tree.from_dict(tree_dict)

        db = ISOGGDatabase.from_file(sample_isogg_file)
        mapper = ISOGGMapper(tree, db)

        # M253 is I1-defining SNP
        result = mapper.to_isogg("I-M253")
        assert result == "I1"

        # M269 is R1b1a1b-defining SNP
        result = mapper.to_isogg("R-M269")
        assert result == "R1b1a1b"


class TestISOGGDatabaseMultiHaplogroup:
    """Tests for ISOGG database handling of multi-haplogroup SNPs."""

    def test_get_all_by_name_returns_multiple(self, sample_isogg_file: Path) -> None:
        """get_all_by_name returns all haplogroups for recurrent SNPs."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        # L596 is in both I2a2 and N1a1a1a1a1a6~
        snps = db.get_all_by_name("L596")
        assert len(snps) == 2
        haplogroups = {s.haplogroup for s in snps}
        assert "I2a2" in haplogroups
        assert "N1a1a1a1a1a6~" in haplogroups

    def test_get_by_name_returns_first(self, sample_isogg_file: Path) -> None:
        """get_by_name returns first SNP for multi-haplogroup entries."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        snp = db.get_by_name("L596")
        assert snp is not None
        # Returns first one encountered
        assert snp.haplogroup in ("I2a2", "N1a1a1a1a1a6~")

    def test_len_counts_all_entries(self, sample_isogg_file: Path) -> None:
        """len() counts all SNP entries including duplicates."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        # Should count L596 twice (once for each haplogroup)
        total = len(db)
        assert total > 100  # Sample file has ~100+ entries


class TestISOGGHaplogroups:
    """Tests for ISOGG haplogroup list."""

    def test_unique_haplogroups(self, sample_isogg_file: Path) -> None:
        """Can get list of unique haplogroups."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        haplogroups = db.get_all_haplogroups()
        assert len(haplogroups) > 0
        # All should be unique
        assert len(haplogroups) == len(set(haplogroups))

    def test_haplogroup_snp_count(self, sample_isogg_file: Path) -> None:
        """Can count SNPs per haplogroup."""
        from yallhap.isogg import ISOGGDatabase

        db = ISOGGDatabase.from_file(sample_isogg_file)
        counts = db.get_snp_counts_by_haplogroup()
        assert isinstance(counts, dict)
        # At least one haplogroup should have SNPs
        assert any(count > 0 for count in counts.values())


def _node(name: str, snps: str = "", children: list | None = None) -> dict:
    return {"id": name, "snps": snps, "children": children or []}


def _mapper(tmp_path: Path, rows: list[tuple[str, str]], root: dict):
    from yallhap.isogg import ISOGGDatabase, ISOGGMapper
    from yallhap.tree import Tree

    path = tmp_path / "isogg.txt"
    path.write_text("".join(f"{snp}\t{hg}\t{i + 1}\tA\tG\n" for i, (snp, hg) in enumerate(rows)))
    return ISOGGMapper(Tree.from_dict(_node("", children=[root])), ISOGGDatabase.from_file(path))


class TestISOGGLabelsStayInLineage:
    """Task A9: an ISOGG label must name the YFull node's own lineage."""

    def test_single_candidate_from_other_clade_is_rejected(self, tmp_path: Path) -> None:
        tree = _node("R", "M207", [_node("R-DF90", "DF90")])
        mapper = _mapper(tmp_path, [("M207", "R"), ("DF90", "I2b")], tree)

        assert mapper.to_isogg("R-DF90") == "R"

    def test_label_from_an_ancestor_clade_is_kept(self, tmp_path: Path) -> None:
        tree = _node("K", "M9", [_node("P", "M45", [_node("R", "M207")])])
        mapper = _mapper(tmp_path, [("M9", "K"), ("M45", "K2b2")], tree)

        assert mapper.to_isogg("P") == "K2b2"

    def test_one_stray_snp_does_not_outvote_the_node(self, tmp_path: Path) -> None:
        tree = _node("K", "M9", [_node("NO", "M214, F176, Y8475, Z4211")])
        rows = [("M9", "K"), ("M214", "NO"), ("F176", "NO"), ("Y8475", "NO"), ("Z4211", "I2a1b")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.to_isogg("NO") == "NO"

    def test_most_common_label_wins_over_the_longest(self, tmp_path: Path) -> None:
        tree = _node("K", "M9", [_node("K-X1", "S1, S2, S3")])
        rows = [("M9", "K"), ("S1", "K2a"), ("S2", "K2a"), ("S3", "K2a1b2c")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.to_isogg("K-X1") == "K2a"

    def test_no_label_when_nothing_on_the_lineage_matches(self, tmp_path: Path) -> None:
        tree = _node("A0-T", "", [_node("A-V3893", "V3893")])
        mapper = _mapper(tmp_path, [("V3893", "E1b1a1a1a1a3~")], tree)

        assert mapper.to_isogg("A-V3893") is None


class TestISOGGStatus:
    """Task E4: mapping status is a field, not a "~" on the name; "AorB" labels are aliases."""

    def test_isogg_approximate_placement_is_reported_as_such(self, tmp_path: Path) -> None:
        tree = _node("N", "M231", [_node("N-L596", "L596")])
        mapper = _mapper(tmp_path, [("M231", "N"), ("L596", "N1a1a1a1a1a6~")], tree)

        call = mapper.lookup("N-L596")

        assert call.haplogroup == "N1a1a1a1a1a6~"
        assert call.status == "approximate"

    def test_exact_label_is_mapped(self, tmp_path: Path) -> None:
        tree = _node("R", "M207", [_node("R-M269", "M269")])
        mapper = _mapper(tmp_path, [("M207", "R"), ("M269", "R1b1a1b")], tree)

        assert mapper.lookup("R-M269").haplogroup == "R1b1a1b"
        assert mapper.lookup("R-M269").status == "mapped"

    def test_alias_label_names_the_clade_by_its_short_form(self, tmp_path: Path) -> None:
        # ISOGG writes P as "PorK2b2" and P1 as "P1orK2b2a": two names for one clade
        tree = _node("K", "M9", [_node("P", "M45", [_node("P-P295", "P295")])])
        rows = [("M9", "K"), ("M45", "PorK2b2"), ("P295", "P1orK2b2a")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.to_isogg("P") == "P"
        assert mapper.to_isogg("P-P295") == "P1"

    def test_alias_with_approximate_placement(self, tmp_path: Path) -> None:
        tree = _node("K", "M9", [_node("P", "M45", [_node("P-X1", "X1")])])
        rows = [("M9", "K"), ("M45", "PorK2b2"), ("X1", "P1~orK2b2a~")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.lookup("P-X1").haplogroup == "P1~"
        assert mapper.lookup("P-X1").status == "approximate"

    def test_lowercase_or_inside_a_name_is_not_split(self) -> None:
        from yallhap.isogg import alias_names

        assert alias_names("P1orK2b2a") == ("P1", "K2b2a")
        assert alias_names("R1b1a1b") == ("R1b1a1b",)


class TestLabelFitsUnderParent:
    """Task A9b: a label names a node only if it extends its parent's label."""

    @pytest.mark.parametrize(
        ("label", "parent", "node"),
        [
            ("E1b1", "E1b", "E-X1"),
            ("E1b1b1a1a1b1a1a", "E1b1b1a1a1b1a1~", "E-X1"),
            ("E1b1b1a1a1b1a1~", "E1b1b1a1a1b1a1", "E-X1"),
            ("R1b1a", "R1b1a", "R-X1"),
            ("R1b", "R1b~", "R-X1"),
            ("R", "K2b2", "R"),  # a clade that starts its own letters
            ("P1", "K2b2", "P-X1"),
            ("K2b2a", "P1orK2b2a", "P-X1"),  # either alias name may be extended
            ("NO1", "NO[K2a]", "NO1"),
            ("A", None, "A-X1"),
            # "~" marks an approximate placement: a sibling clade's label fits too
            ("E1b1a2a~", "E1b1a1~", "E-M329"),
            ("E1b1a2", "E1b1a1~orE1b1a~", "E-M329"),
            # a range label covers every clade it spans
            ("A1", "A0-T", "A1"),
            ("A0", "A00-T", "A0-T"),
            ("A00", "A000-T", "A00"),
            ("O2a1b1a1a1a1ia", "O2a1b1a1a1a1i", "O-SK1692"),  # "ia" is two steps
            ("B", "A0-T", "B-M60"),
            ("R1", "K2b2", "R-X1"),  # letters plus one level start a clade
            ("DE", "CF", "DE"),
        ],
    )
    def test_extending_label_fits(self, label: str, parent: str | None, node: str) -> None:
        from yallhap.isogg import _fits_under

        assert _fits_under(label, parent, node)

    @pytest.mark.parametrize(
        ("label", "parent", "node"),
        [
            ("E2b", "E1b1b1a1a1b1a1~", "E-X1"),  # another subclade of E
            ("E1b10", "E1b1", "E-X1"),  # 10 is not 1 followed by 0
            ("E1b1", "E1b10", "E-X1"),
            ("R1a", "R1b", "R-X1"),
            ("R1b1a", "R1b1b", "R-X1"),
            ("R1", "R1b", "R-X1"),  # shorter than its parent's label
            ("E2b", "E1b1b1a1a1b1a1~", "E"),
            ("R1b", None, "E-X1"),
            ("E1b1a2a~", "E1b1a1", "E-M329"),  # an exact parent is a hard prefix
            ("E2b", "E1b1a1~", "E-M329"),
            ("R1b1a1b1a1a2c1a1d5a", "K2b2", "R"),  # too deep to start a clade
            ("E2b", "DE", "E-M96"),
            # "~" lets a near sibling in, not a deeper label from another subclade
            ("J1a2a1a2d2b2a2a1~", "J1a2a1a2d1~", "J-Z28195"),
            ("C2a1a3a1e2", "C2a1a3b~", "C-SK1074"),
            ("E1b1b1b2a1a1a1a1e~", "E1b1b1b2a1a1a2~", "E-PF6751"),
            ("R1b", "A0-T", "R-X1"),  # a range label does not cover other clades' labels
            ("B1a", "A0-T", "B-M60"),
        ],
    )
    def test_other_subclade_label_is_refused(
        self, label: str, parent: str | None, node: str
    ) -> None:
        from yallhap.isogg import _fits_under

        assert not _fits_under(label, parent, node)


class TestWeakParentLabelDoesNotSpread:
    """Task A9b review: a parent's vote-picked label must not refuse a child's own label."""

    def _tree(self):
        return _node(
            "A-M1",
            "M1",
            [_node("A-Y1", "S1, S2", [_node("A-P28", "P28"), _node("A-X9", "X9")])],
        )

    def test_child_own_label_fits_the_strong_grandparent(self, tmp_path: Path) -> None:
        rows = [("M1", "A1b1a"), ("S1", "A1b1a1a2b~"), ("S2", "A1b1a1a2b~"), ("P28", "A1b1a1a1")]
        mapper = _mapper(tmp_path, rows, self._tree())

        assert mapper.to_isogg("A-Y1") == "A1b1a1a2b~"
        assert mapper.to_isogg("A-P28") == "A1b1a1a1"

    def test_other_subclade_label_is_still_refused_under_a_weak_parent(
        self, tmp_path: Path
    ) -> None:
        rows = [("M1", "A1b1a"), ("S1", "A1b1a1a2b~"), ("S2", "A1b1a1a2b~"), ("X9", "A1b2")]
        mapper = _mapper(tmp_path, rows, self._tree())

        assert mapper.to_isogg("A-X9") == "A1b1a1a2b~"

    def test_parent_prefers_the_candidate_its_child_extends(self, tmp_path: Path) -> None:
        """N-Z16975 has two labels for its SNP; its child N-Z16976 is under the longer one."""
        tree = _node("N-M1", "M1", [_node("N-S1", "S1", [_node("N-S2", "S2")])])
        rows = [("M1", "N1"), ("S1", "N1a3"), ("S1", "N1a7~"), ("S2", "N1a7b~")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.to_isogg("N-S1") == "N1a7~"
        assert mapper.to_isogg("N-S2") == "N1a7b~"

    def test_parent_keeps_its_label_when_no_child_decides(self, tmp_path: Path) -> None:
        tree = _node("N-M1", "M1", [_node("N-S1", "S1", [_node("N-S2", "S2")])])
        rows = [("M1", "N1"), ("S1", "N1a3"), ("S1", "N1a7~"), ("S2", "N1b")]
        mapper = _mapper(tmp_path, rows, tree)

        assert mapper.to_isogg("N-S1") == "N1a3"

    def test_clear_vote_parent_is_not_overridden(self, tmp_path: Path) -> None:
        """M-M83: a parent label that won 6 votes to 0 keeps its children."""
        tree = _node(
            "M-M1", "M1", [_node("M-P", "S1, S2, S3, S4, S5, S6", [_node("M-M83", "M83")])]
        )
        rows = [("M1", "M1a")] + [(f"S{i}", "M1a2a2a2~") for i in range(1, 7)]
        mapper = _mapper(tmp_path, rows + [("M83", "M1a1a2a2b")], tree)

        assert mapper.to_isogg("M-P") == "M1a2a2a2~"
        assert mapper.to_isogg("M-M83") == "M1a2a2a2~"

    def test_close_vote_parent_is_weak(self, tmp_path: Path) -> None:
        """A-Y25015: 11 votes to 10 is no majority, so its children keep their own label."""
        votes = [(f"S{i}", "A1b1a1a2b~") for i in range(11)] + [
            (f"T{i}", "A1b1a1") for i in range(10)
        ]
        snps = ", ".join(snp for snp, _ in votes)
        tree = _node("A-M1", "M1", [_node("A-Y1", snps, [_node("A-P28", "P28")])])
        mapper = _mapper(tmp_path, [("M1", "A1b1a"), ("P28", "A1b1a1a1")] + votes, tree)

        assert mapper.to_isogg("A-Y1") == "A1b1a1a2b~"
        assert mapper.to_isogg("A-P28") == "A1b1a1a1"


class TestApproximateParentDepth:
    """Task A9b review 3: a deeper label under a "~" parent is kept when a child confirms it."""

    def _tree(self, with_child: bool):
        child = [_node("E-C1", "C1")] if with_child else []
        return _node("E-M1", "M1", [_node("E-X", "S1, S2, S3", child)])

    ROWS = [
        ("M1", "E1b1b1b2a1a1a2~"),
        ("S1", "E1b1b1b2a1a1a1a1e~"),
        ("S2", "E1b1b1b2a1a1a1a1e~"),
        ("S3", "E1b1b1b2a1a1a1a1e~"),
        ("C1", "E1b1b1b2a1a1a1a1e1~"),
    ]

    def test_child_confirms_the_deeper_label(self, tmp_path: Path) -> None:
        mapper = _mapper(tmp_path, self.ROWS, self._tree(with_child=True))

        assert mapper.to_isogg("E-X") == "E1b1b1b2a1a1a1a1e~"
        assert mapper.to_isogg("E-C1") == "E1b1b1b2a1a1a1a1e1~"

    def test_unconfirmed_deeper_label_is_refused(self, tmp_path: Path) -> None:
        mapper = _mapper(tmp_path, self.ROWS, self._tree(with_child=False))

        assert mapper.to_isogg("E-X") == "E1b1b1b2a1a1a2~"
