"""
A classifier's evidence sites as names and SNP objects, made when first asked for.

Classifying uses the same sites as arrays (yallhap.site_index), which are far quicker to
make than half a million SNP objects.
"""

from __future__ import annotations

from functools import cached_property

from yallhap.site_index import SiteIndex, TreeArrays, branch_names
from yallhap.snps import SNP, ReferenceGenome, SNPDatabase, consistent_sites, snps_by_name
from yallhap.tree import Tree


class _NamedSites:
    """A base of HaplogroupClassifier, which sets the attributes below."""

    tree: Tree
    snp_db: SNPDatabase
    reference: ReferenceGenome
    _index: SiteIndex
    _tree_arrays: TreeArrays

    @cached_property
    def _snp_name_to_snp(self) -> dict[str, SNP]:
        """Each name the tree lists -> its SNP."""
        return snps_by_name(self.snp_db, self.tree.snp_names(), self.reference)

    @cached_property
    def _node_to_snp_info(self) -> dict[str, list[tuple[int, str]]]:
        """Each branch's sites, as (position, SNP name)."""
        found: dict[str, list[tuple[int, str]]] = {}
        snps = self._snp_name_to_snp
        for node in self.tree.iter_depth_first():
            named = [(name, snps[name]) for name in branch_names(node.snps) if name in snps]
            sites, _ = consistent_sites(named, self.reference)
            if sites:
                found[node.name] = [(pos, name) for pos, name, _ in sites]
        return found

    @cached_property
    def _sites_at_pos(self) -> dict[int, list[tuple[str, SNP]]]:
        """Position -> (branch, SNP) for every site there."""
        found: dict[int, list[tuple[str, SNP]]] = {}
        for node_name, snp_info in self._node_to_snp_info.items():
            for pos, snp_name in snp_info:
                found.setdefault(pos, []).append((node_name, self._snp_name_to_snp[snp_name]))
        return found

    @cached_property
    def _site_alleles(self) -> list[tuple[str, ...]]:
        """Per index position, the alleles a BAM is read for."""
        return self._index.alleles()

    def _n_sites(self, haplogroup: str) -> int:
        """How many sites a branch has."""
        number = self._tree_arrays.number.get(haplogroup)
        return 0 if number is None else int(self._index.n_sites[number])

    def _bam_alleles(self) -> dict[int, list[str]]:
        """Position -> every allele the tree's SNPs there use, first SNP's ancestral first."""
        positions = self._index.positions.tolist()
        return {p: list(a) for p, a in zip(positions, self._site_alleles, strict=True)}

    def lineage_sites(self, haplogroup: str) -> list[tuple[int, SNP]]:
        """
        Evidence sites on the path from the root to a haplogroup.

        A sample of that haplogroup should be derived at every one of them.
        """
        return [
            (pos, self._snp_name_to_snp[name])
            for node in self.tree.path_to_root(haplogroup)
            for pos, name in self._node_to_snp_info.get(node, [])
        ]
