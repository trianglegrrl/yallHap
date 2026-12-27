"""
SNP database for Y-chromosome haplogroup-defining markers.

Loads and manages the YBrowse SNP database with position lookups
across multiple reference genomes (GRCh37, GRCh38, T2T).
"""

from __future__ import annotations

import csv
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from yallhap._deprecation import warn_deprecated
from yallhap._slotted import SlottedState
from yallhap.checksum import file_sha256
from yallhap.errors import InputError, parsing
from yallhap.liftover import BUILD_LABEL as _BUILD_LABEL
from yallhap.liftover import CHRY_LENGTH, LIFTED_PREFIX, check_chain, unpublished_chain

if TYPE_CHECKING:
    from yallhap.tree import Tree

ReferenceGenome = Literal["grch37", "grch38", "t2t"]

# YBrowse seqid -> build; any other seqid is a different assembly and is skipped
_YBROWSE_SEQIDS: dict[str, ReferenceGenome] = {
    "chry": "grch38",
    "y": "grch38",
    "hg38chry": "grch38",
    "hg19chry": "grch37",
    "t2tchry": "t2t",  # written by yallhap.liftover
}


@dataclass(slots=True)
class SNP(SlottedState):
    """
    A Y-chromosome SNP marker.

    Attributes:
        name: Primary SNP name
        aliases: Alternative names (L-series, M-series, etc.)
        position_grch37: Position in GRCh37 coordinates
        position_grch38: Position in GRCh38 coordinates
        position_t2t: Position in T2T-CHM13v2.0 coordinates
        ancestral: Ancestral allele
        derived: Derived allele
        haplogroup: Associated haplogroup
    """

    name: str
    aliases: list[str] = field(default_factory=list)
    position_grch37: int | None = None
    position_grch38: int | None = None
    position_t2t: int | None = None
    ancestral: str = ""
    derived: str = ""
    haplogroup: str = ""

    def __post_init__(self) -> None:
        # Alleles are compared with VCF and pileup bases, which are upper case
        self.ancestral = self.ancestral.upper()
        self.derived = self.derived.upper()

    def get_position(self, reference: ReferenceGenome) -> int | None:
        """Get position for specified reference genome."""
        if reference == "grch37":
            return self.position_grch37
        elif reference == "grch38":
            return self.position_grch38
        elif reference == "t2t":
            return self.position_t2t
        else:
            raise InputError(f"Unknown reference: {reference}")

    @property
    def all_names(self) -> list[str]:
        """Return primary name plus all aliases."""
        return [self.name] + self.aliases


def _csv_rows(path: Path) -> Iterator[dict[str, str]]:
    """A CSV file's rows by column name; a file that can't be decoded raises InputError."""
    with open(path, newline="") as f, parsing():
        yield from csv.DictReader(f)


def is_ybrowse_csv(path: Path) -> bool:
    """Whether a SNP database file is YBrowse's GFF-style CSV (first column `seqid`)."""
    with open(path, newline="") as f, parsing():  # e.g. a binary file
        header = next(csv.reader(f), [])
    return bool(header) and header[0].strip('"') == "seqid"


def refuse_unpublished_chain(path: Path) -> None:
    """Raise InputError if MANIFEST.json says `path` was lifted with an unpublished chain."""
    chain = unpublished_chain(path)
    if chain is not None:
        rebuild = "yallhap download --t2t" if "chm13" in chain else "yallhap download"
        raise InputError(
            f"{path.name} was lifted with {chain}, which is not the published chain, so its "
            f"positions may be wrong. Run '{rebuild}' to rebuild it."
        )


def _position(row: dict[str, str], column: str) -> int | None:
    """A simple-format row's position in `column`; one that isn't a number raises InputError."""
    value = row.get(column)
    if not value:
        return None
    with parsing():
        return int(value)


class SNPDatabase:
    """
    Database of Y-chromosome SNP markers.

    Provides efficient lookup by position and by name.
    """

    def __init__(self) -> None:
        self._snps: dict[str, SNP] = {}  # name -> SNP
        self._by_position_grch37: dict[int, list[SNP]] = {}
        self._by_position_grch38: dict[int, list[SNP]] = {}
        self._by_position_t2t: dict[int, list[SNP]] = {}
        self._alias_map: dict[str, str] = {}  # alias -> primary name
        self.last_lift_failures = 0
        # Rows not loaded, by reason (other_assembly, invalid, same_alleles, duplicate_name)
        self.skipped: Counter[str] = Counter()
        # Chain a YBrowse file's positions were lifted with ("hg38ToHg19"), or None
        self.lifted_from: str | None = None
        # File the database was loaded from, and T2T chains applied (name -> sha256)
        self.source_path: Path | None = None
        self.source_name: str | None = None
        self.source_sha256: str | None = None
        self.lift_chains: dict[str, str] = {}

    @classmethod
    def load(cls, path: Path | str) -> SNPDatabase:
        """
        Load a SNP database, detecting its format from the header.

        Reads the YBrowse GFF-style CSV that 'yallhap download' writes (first
        column `seqid`) and the simple CSV format (name, aliases, grch37_pos,
        grch38_pos, ancestral, derived, haplogroup).

        Raises:
            ValueError: If no SNP with a position could be read, as happens with
                an empty file, a saved error page or the wrong kind of file; or
                if MANIFEST.json beside the file records that it was lifted with
                a chain other than the published one
        """
        path = Path(path)
        refuse_unpublished_chain(path)
        ybrowse = is_ybrowse_csv(path)
        try:
            db = cls.from_ybrowse_gff_csv(path) if ybrowse else cls.from_csv(path)
        except (KeyError, csv.Error) as e:
            raise InputError(f"No SNPs with positions loaded from {path}: {e!r}") from e

        if not any(db.positions[build] for build in ("grch37", "grch38", "t2t")):
            raise InputError(
                f"No SNPs with positions loaded from {path}. "
                "Expected a YBrowse CSV such as one written by 'yallhap download'."
            )
        return db

    @classmethod
    def from_csv(cls, path: Path | str) -> SNPDatabase:
        """
        Load database from YBrowse-format CSV.

        Expected columns: name, aliases, grch37_pos, grch38_pos, ancestral, derived, haplogroup

        Args:
            path: Path to CSV file

        Returns:
            Populated SNPDatabase instance
        """
        db = cls()
        path = Path(path)
        db._record_source(path)

        for row in _csv_rows(path):
            db._add_snp(cls._parse_row(row))

        return db

    @classmethod
    def from_ybrowse_vcf(cls, path: Path | str) -> SNPDatabase:
        """
        Load database from YBrowse VCF format.

        Deprecated in 2.2, removed in 3.0 (Decision 22): it puts every position in
        GRCh38 whatever the file's build. Use `SNPDatabase.load` with a YBrowse CSV.

        Args:
            path: Path to VCF file (can be gzipped)

        Returns:
            Populated SNPDatabase instance
        """
        warn_deprecated(
            "SNPDatabase.from_ybrowse_vcf",
            "use SNPDatabase.load with a YBrowse CSV from 'yallhap download'",
        )
        import gzip

        db = cls()
        path = Path(path)
        db._record_source(path)

        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                snp = cls._parse_vcf_line(line)
                if snp:
                    db._add_snp(snp)

        return db

    @classmethod
    def from_ybrowse_gff_csv(cls, path: Path | str) -> SNPDatabase:
        """
        Load database from YBrowse GFF-style CSV format.

        This is the actual format of the YBrowse snps_hg38.csv file, which uses
        GFF-style columns rather than the simpler internal format.

        Expected columns:
            seqid, source, type, start, end, score, strand, phase,
            Name, ID, allele_anc, allele_der, YCC_haplogroup, ISOGG_haplogroup,
            mutation, count_tested, count_derived, ref, comment

        Args:
            path: Path to CSV file

        Returns:
            Populated SNPDatabase instance
        """
        db = cls()
        path = Path(path)
        db._record_source(path)
        db.add_ybrowse_rows(_csv_rows(path))
        return db

    def add_ybrowse_rows(self, rows: Iterable[dict[str, str]]) -> None:
        """Add YBrowse GFF-style CSV rows, counting those not loaded in `skipped`."""
        for row in rows:
            if (row.get("seqid") or "").strip().lower() not in _YBROWSE_SEQIDS:
                self.skipped["other_assembly"] += 1
                continue
            source = (row.get("source") or "").strip()
            if self.lifted_from is None and source.startswith(LIFTED_PREFIX):
                self.lifted_from = source.removeprefix(LIFTED_PREFIX)
            snp = self._parse_ybrowse_gff_row(row)
            if snp:
                self._add_snp(snp)
            else:
                self.skipped["invalid"] += 1

    def _record_source(self, path: Path) -> None:
        self.source_path = path
        self.source_name = path.name
        self.source_sha256 = file_sha256(path)

    @staticmethod
    def _parse_ybrowse_gff_row(
        row: dict[str, str], detected_reference: ReferenceGenome | None = None
    ) -> SNP | None:
        """
        Parse a YBrowse GFF-style CSV row into an SNP object.

        Skips indels (rows where alleles are not single nucleotides).

        Args:
            row: CSV row as dict
            detected_reference: Reference genome detected from seqid column
        """
        # Get alleles (handle None values from malformed CSV rows)
        ancestral = (row.get("allele_anc") or "").strip()
        derived = (row.get("allele_der") or "").strip()

        # Skip indels - alleles should be single nucleotides
        valid_alleles = {"A", "C", "G", "T"}
        if ancestral not in valid_alleles or derived not in valid_alleles:
            return None

        # Get position (start column is 1-based position)
        position_str = (row.get("start") or "").strip()
        if not position_str:
            return None

        try:
            position = int(position_str)
        except ValueError:
            return None

        # Get SNP name
        name = (row.get("Name") or "").strip() or (row.get("ID") or "").strip()
        if not name:
            return None

        # Get haplogroup (prefer YCC_haplogroup)
        haplogroup = (row.get("YCC_haplogroup") or "").strip()

        # Detect reference from seqid if not provided; rows on other assemblies
        # (YBrowse lists some on CP086569.1 / CM034974.1) are not chrY positions
        if detected_reference is None:
            detected_reference = _YBROWSE_SEQIDS.get((row.get("seqid") or "").strip().lower())
            if detected_reference is None:
                return None

        # Create SNP with position in correct reference
        if detected_reference == "grch37":
            return SNP(
                name=name,
                position_grch37=position,
                ancestral=ancestral,
                derived=derived,
                haplogroup=haplogroup,
            )
        elif detected_reference == "t2t":
            return SNP(
                name=name,
                position_t2t=position,
                ancestral=ancestral,
                derived=derived,
                haplogroup=haplogroup,
            )
        else:
            return SNP(
                name=name,
                position_grch38=position,
                ancestral=ancestral,
                derived=derived,
                haplogroup=haplogroup,
            )

    @staticmethod
    def _parse_row(row: dict[str, str]) -> SNP:
        """Parse a CSV row into an SNP object."""
        aliases = []
        if "aliases" in row and row["aliases"]:
            aliases = [a.strip() for a in row["aliases"].split(",")]

        return SNP(
            name=row.get("name", ""),
            aliases=aliases,
            position_grch37=_position(row, "grch37_pos"),
            position_grch38=_position(row, "grch38_pos"),
            position_t2t=_position(row, "t2t_pos"),
            ancestral=row.get("ancestral", ""),
            derived=row.get("derived", ""),
            haplogroup=row.get("haplogroup", ""),
        )

    @staticmethod
    def _parse_vcf_line(line: str) -> SNP | None:
        """Parse a VCF line into an SNP object."""
        parts = line.strip().split("\t")
        if len(parts) < 5:
            return None

        chrom, pos, snp_id, ref, alt = parts[:5]

        # Only Y chromosome
        if chrom.lower() not in ("y", "chry"):
            return None

        # Parse INFO field for additional data
        info = {}
        if len(parts) > 7:
            for item in parts[7].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    info[key] = value

        return SNP(
            name=snp_id,
            position_grch38=int(pos),  # VCF position
            ancestral=ref,
            derived=alt,
            haplogroup=info.get("HG", ""),
        )

    def _add_snp(self, snp: SNP) -> None:
        """
        Add SNP to database with all indexes.

        A repeated name keeps the first row, and a SNP whose ancestral and
        derived alleles are equal (it would always read as derived) is dropped.
        """
        if snp.ancestral == snp.derived:
            self.skipped["same_alleles"] += 1
            return
        if snp.name in self._snps:
            self.skipped["duplicate_name"] += 1
            return
        self._snps[snp.name] = snp

        # Index by position
        if snp.position_grch37:
            self._by_position_grch37.setdefault(snp.position_grch37, []).append(snp)
        if snp.position_grch38:
            self._by_position_grch38.setdefault(snp.position_grch38, []).append(snp)
        if snp.position_t2t:
            self._by_position_t2t.setdefault(snp.position_t2t, []).append(snp)

        # Index aliases
        for alias in snp.aliases:
            self._alias_map[alias] = snp.name

    def get_by_name(self, name: str) -> SNP:
        """
        Get SNP by name (including aliases).

        Args:
            name: SNP name or alias

        Returns:
            SNP object

        Raises:
            KeyError: If SNP not found
        """
        # Check primary name first
        if name in self._snps:
            return self._snps[name]

        # Check aliases
        if name in self._alias_map:
            return self._snps[self._alias_map[name]]

        raise KeyError(f"SNP not found: {name}")

    def get_by_position(self, position: int, reference: ReferenceGenome = "grch38") -> list[SNP]:
        """
        Get SNPs at a genomic position.

        Args:
            position: Genomic position
            reference: Reference genome

        Returns:
            List of SNPs at position (may be empty)
        """
        if reference == "grch37":
            return self._by_position_grch37.get(position, [])
        elif reference == "grch38":
            return self._by_position_grch38.get(position, [])
        elif reference == "t2t":
            return self._by_position_t2t.get(position, [])
        else:
            raise InputError(f"Unknown reference: {reference}")

    def __contains__(self, name: str) -> bool:
        """Check if SNP exists by name or alias."""
        return name in self._snps or name in self._alias_map

    def __len__(self) -> int:
        """Return number of SNPs in database."""
        return len(self._snps)

    def __iter__(self) -> Iterator[SNP]:
        """Iterate over all SNPs."""
        return iter(self._snps.values())

    def markers(
        self, tree: Tree, reference: ReferenceGenome
    ) -> dict[str, tuple[int, tuple[str, str]]]:
        """
        Position on `reference` and (ancestral, derived) alleles by SNP name, for at least
        every SNP the tree names that has them.
        """
        return marker_map(snps_by_name(self, tree.snp_names(), reference), reference)

    @property
    def positions(self) -> dict[ReferenceGenome, set[int]]:
        """Return set of all positions for each reference."""
        return {
            "grch37": set(self._by_position_grch37.keys()),
            "grch38": set(self._by_position_grch38.keys()),
            "t2t": set(self._by_position_t2t.keys()),
        }

    def lift_to_t2t(
        self,
        chain_file: Path | str,
        source_reference: ReferenceGenome = "grch38",
        only_missing: bool = False,
    ) -> int:
        """
        Compute T2T positions for SNPs using liftover.

        Uses pyliftover to convert positions from source reference to T2T-CHM13v2.0.
        Sites that map to the minus strand or to several places are left unlifted,
        because their alleles would need reverse-complementing; the count of
        failures is kept in `last_lift_failures`.

        Args:
            chain_file: Path to a chain whose source is the given reference
                (e.g., grch38-chm13v2.chain)
            source_reference: Source reference genome (grch37 or grch38)
            only_missing: Lift only SNPs that have no T2T position yet

        Returns:
            Number of SNPs successfully lifted over

        Raises:
            FileNotFoundError: If chain file doesn't exist
            ValueError: If source_reference is t2t, or the chain maps the wrong way
        """
        from pyliftover import LiftOver

        if source_reference == "t2t":
            raise InputError("Cannot liftover from T2T to T2T")

        chain_path = Path(chain_file)
        if not chain_path.exists():
            raise FileNotFoundError(f"Chain file not found: {chain_path}")
        _check_chain_direction(chain_path, source_reference)

        lo = LiftOver(str(chain_path))
        self.lift_chains = {**self.lift_chains, chain_path.name: file_sha256(chain_path)}
        lifted_count = 0
        failures = 0

        for snp in self._snps.values():
            if only_missing and snp.position_t2t is not None:
                continue
            source_pos = snp.get_position(source_reference)
            if source_pos is None:
                continue

            # pyliftover uses UCSC names and 0-based coordinates
            result = lo.convert_coordinate("chrY", source_pos - 1)
            if not result or len(result) != 1 or result[0][2] != "+":
                failures += 1
                continue

            snp.position_t2t = result[0][1] + 1
            lifted_count += 1

        self.last_lift_failures = failures
        self._rebuild_t2t_index()
        return lifted_count

    def _rebuild_t2t_index(self) -> None:
        """Rebuild the T2T position index from scratch, one entry per SNP."""
        self._by_position_t2t = {}
        for snp in self._snps.values():
            if snp.position_t2t is not None:
                self._by_position_t2t.setdefault(snp.position_t2t, []).append(snp)

    def compute_all_t2t_positions(
        self,
        grch38_chain: Path | str | None = None,
        grch37_chain: Path | str | None = None,
    ) -> dict[str, int]:
        """
        Compute T2T positions from available source references.

        Tries GRCh38 first if available, then lifts only the remaining SNPs
        from GRCh37. Returns statistics about the liftover process.

        Args:
            grch38_chain: Path to GRCh38-to-T2T chain file
            grch37_chain: Path to GRCh37-to-T2T chain file

        Returns:
            Dict with counts: lifted_from_grch38, lifted_from_grch37,
            failed (strand flips, multiple hits, unmapped), total_with_t2t
        """
        stats = {
            "lifted_from_grch38": 0,
            "lifted_from_grch37": 0,
            "failed": 0,
            "total_with_t2t": 0,
        }

        if grch38_chain and Path(grch38_chain).exists():
            stats["lifted_from_grch38"] = self.lift_to_t2t(grch38_chain, "grch38")
            stats["failed"] += self.last_lift_failures

        if grch37_chain and Path(grch37_chain).exists():
            stats["lifted_from_grch37"] = self.lift_to_t2t(
                grch37_chain, "grch37", only_missing=True
            )
            stats["failed"] += self.last_lift_failures

        stats["total_with_t2t"] = sum(1 for s in self._snps.values() if s.position_t2t)

        return stats


def snps_by_name(
    snp_db: SNPDatabase, names: set[str], reference: ReferenceGenome
) -> dict[str, SNP]:
    """
    The SNP each of `names` stands for on `reference`, by primary name or alias.

    Only SNPs with a position on `reference` count. Where several carry a name, the
    last in the database's order wins. Names nobody carries are left out. Both engines
    read the map one classifier builds, so the database is read once, and only for
    the names the tree lists.
    """
    by_name: dict[str, SNP] = {}
    for snp in snp_db:
        if snp.get_position(reference) is None:
            continue
        if snp.name in names:
            by_name[snp.name] = snp
        for alias in snp.aliases:
            if alias in names:
                by_name[alias] = snp
    return by_name


def marker_map(
    by_name: dict[str, SNP], reference: ReferenceGenome
) -> dict[str, tuple[int, tuple[str, str]]]:
    """Position and (ancestral, derived) alleles of each SNP placed on `reference`."""
    return {
        name: (position, (snp.ancestral, snp.derived))
        for name, snp in by_name.items()
        if (position := snp.get_position(reference)) is not None
    }


def consistent_sites(
    named_snps: Iterable[tuple[str, SNP]], reference: ReferenceGenome
) -> tuple[list[tuple[int, str, SNP]], list[int]]:
    """
    One evidence site per position for a tree node's SNPs.

    Synonyms at a position count once (the first listed is kept). A position
    whose synonyms disagree on the alleles (e.g. T>C and C>T) can't say which
    allele is derived, so it is left out and returned as a conflict.

    Args:
        named_snps: (name as listed in the tree, SNP) pairs for one node
        reference: Build whose positions to use

    Returns:
        ([(position, name, SNP)] in listing order, [conflicting positions])
    """
    by_position: dict[int, list[tuple[str, SNP]]] = {}
    for name, snp in named_snps:
        pos = snp.get_position(reference)
        if pos is not None:
            by_position.setdefault(pos, []).append((name, snp))
    sites: list[tuple[int, str, SNP]] = []
    conflicts: list[int] = []
    for pos, entries in by_position.items():
        if len({(snp.ancestral, snp.derived) for _, snp in entries}) > 1:
            conflicts.append(pos)
        else:
            name, snp = entries[0]
            sites.append((pos, name, snp))
    return sites, conflicts


def check_chry_length(length: int | None, reference: ReferenceGenome, source: str) -> None:
    """
    Raise ValueError when an input's chrY length belongs to another build.

    Args:
        length: chrY length from the VCF or BAM header (None if not declared)
        reference: Build the user asked for (-r)
        source: Input description for the message
    """
    if length is None or length == CHRY_LENGTH[reference]:
        return
    other = next((build for build, size in CHRY_LENGTH.items() if size == length), None)
    if other is not None:
        raise InputError(
            f"{source} has a {_BUILD_LABEL[other]} chrY ({length:,} bp) but the reference "
            f"is {_BUILD_LABEL[reference]}. Use -r {other} with a matching SNP database."
        )


def _check_chain_direction(chain_path: Path, source_reference: ReferenceGenome) -> None:
    """Raise ValueError unless the chain maps chrY from the given reference to T2T."""
    check_chain(chain_path, source_reference, "t2t")
