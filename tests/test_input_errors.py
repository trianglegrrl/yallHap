"""
Decision 23: an InputError, raised at each input check, is exit 11; anything else is 99.

InputError subclasses ValueError, so callers that catch ValueError still catch it.
A parser's own ValueError (pysam on a malformed VCF or BAM, int() on a bad SNP
position) is reported as InputError with its message unchanged; a ValueError from
yallHap's own code, a bug, exits 99.
"""

from __future__ import annotations

import gzip
import json
import shutil
from collections.abc import Callable
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner, Result
from minitree import (
    MINITREE_DIR,
    load_snp_db,
    load_tree,
    site_alleles,
    true_calls,
    write_bam,
    write_vcf,
)

from yallhap import bgzf, cli
from yallhap.bam import BAMReader
from yallhap.bundle import BUNDLE_FILE, bundle_of
from yallhap.checksum import file_sha256
from yallhap.classifier import HaplogroupClassifier
from yallhap.errors import InputError
from yallhap.liftover import check_chain
from yallhap.snps import SNPDatabase, check_chry_length
from yallhap.tree import Tree
from yallhap.vcf import VCFReader

TREE = MINITREE_DIR / "tree.json"
DB38 = MINITREE_DIR / "snps_grch38.csv"
GRCH37_CHRY = 59373566


@pytest.fixture(scope="module")
def clf() -> HaplogroupClassifier:
    return HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")


@pytest.fixture(scope="module")
def inputs(clf: HaplogroupClassifier, tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """One bad input per input check, by name (built once; the tests only read them)."""
    tmp = tmp_path_factory.mktemp("bad")
    alleles, calls = site_alleles(clf), true_calls(clf, "R-L21")
    good = write_vcf(tmp / "good.vcf.gz", alleles, {"S1": calls})
    text = gzip.decompress(good.read_bytes()).decode()
    header = [line for line in text.splitlines() if line.startswith("#")]
    body = [line for line in text.splitlines() if not line.startswith("#")]

    def indexed(name: str, lines: list[str]) -> Path:
        path = tmp / f"{name}.vcf"
        path.write_text("\n".join(lines) + "\n")
        return Path(pysam.tabix_index(str(path), preset="vcf", force=True))

    def first_record(*fields: str) -> list[str]:
        return [*header, "\t".join(fields), *body[1:]]

    record = body[0].split("\t")
    out = {"good": good}
    out["vcf_truncated"] = tmp / "cut.vcf.gz"
    out["vcf_truncated"].write_bytes(good.read_bytes()[: len(good.read_bytes()) // 2])
    shutil.copy(f"{good}.tbi", f"{out['vcf_truncated']}.tbi")
    out["vcf_plain_gzip"] = tmp / "plain.vcf.gz"
    out["vcf_plain_gzip"].write_bytes(gzip.compress(gzip.decompress(good.read_bytes())))
    out["vcf_unindexed"] = tmp / "unindexed.vcf.gz"
    shutil.copy(good, out["vcf_unindexed"])
    out["vcf_no_chry"] = indexed(
        "noy", [line.replace("ID=chrY", "ID=chr1") for line in header]
        + [line.replace("chrY", "chr1", 1) for line in body],
    )  # fmt: skip
    out["vcf_no_samples"] = indexed(
        "nosamples", [*header[:-1], "\t".join(header[-1].split("\t")[:8])]
        + ["\t".join(line.split("\t")[:8]) for line in body],
    )  # fmt: skip
    out["vcf_wrong_build"] = write_vcf(
        tmp / "g37.vcf.gz", alleles, {"S1": calls}, contig_length=GRCH37_CHRY
    )
    out["vcf_garbage"] = tmp / "garbage.vcf"
    out["vcf_garbage"].write_text("this is not a vcf\n")
    out["vcf_empty"] = tmp / "empty.vcf.gz"
    out["vcf_empty"].write_bytes(b"")
    out["vcf_bad_dp"] = indexed("baddp", first_record(*record[:9], "1:abc:99:0,30"))
    out["vcf_bad_gq"] = indexed("badgq", first_record(*record[:9], "1:30:abc:0,30"))
    out["vcf_short_record"] = indexed("short", first_record(*record[:9]))
    out["vcf_bad_header"] = indexed(
        "badheader", ["##fileformat=VCFv4.2", "##contig=<ID=chrY,length=57227415>", "#CHROM\tPOS"]
        + body,
    )  # fmt: skip
    bam = write_bam(tmp / "good.bam", alleles, calls)
    out["bam_good"] = bam
    out["bam_unindexed"] = tmp / "unindexed.bam"
    shutil.copy(bam, out["bam_unindexed"])
    out["bam_no_chry"] = write_bam(tmp / "noy.bam", alleles, calls, contig="chr1")
    out["bam_wrong_build"] = write_bam(tmp / "b37.bam", alleles, calls, contig_length=GRCH37_CHRY)
    out["bam_garbage"] = tmp / "garbage.bam"
    out["bam_garbage"].write_bytes(b"not a bam at all")
    out["bam_truncated"] = tmp / "cut.bam"
    out["bam_truncated"].write_bytes(bam.read_bytes()[: len(bam.read_bytes()) // 2])
    shutil.copy(f"{bam}.bai", f"{out['bam_truncated']}.bai")
    for name, content in {
        "tree_broken": "{not json",
        "tree_empty": "{}",
        "tree_list": json.dumps([1, 2, 3]),
    }.items():
        out[name] = tmp / f"{name}.json"
        out[name].write_text(content)
    for name, content in {
        "db_html": "<html><body>Not found</body></html>\n",
        "db_empty": "",
        "db_bad_position": "name,aliases,grch37_pos,grch38_pos,ancestral,derived,haplogroup\n"
        "L21,M529,x,y,C,G,R-L21\n",
    }.items():
        out[name] = tmp / f"{name}.csv"
        out[name].write_text(content)
    return out


def _classify(path: Path, *args: str, tree: Path = TREE, db: Path = DB38) -> Result:
    argv = ["classify", str(path), "-t", str(tree), "-s", str(db), *args]
    return CliRunner().invoke(cli.main, argv)


def _error(res: Result) -> str:
    lines = [line for line in res.output.splitlines() if line.startswith("Error:")]
    assert len(lines) == 1, res.output
    return lines[0]


def _pysam_version() -> tuple[int, ...]:
    return tuple(int(part) for part in pysam.__version__.split(".")[:2])


# htslib's message for a record with too few columns: pysam 0.22.x (htslib 1.18, the
# minimum pin) says "error in vcf_parse"; from 0.23.0 (htslib 1.21) it says "invalid
# number of columns" (checked on 0.22.0, 0.22.1, 0.23.0, 0.23.3, 0.24.0 and 0.24.1)
SHORT_RECORD_MESSAGE = (
    "invalid number of columns" if _pysam_version() >= (0, 23) else "error in vcf_parse"
)

# (input, extra arguments, a fragment of the message, which says what is wrong)
CLI_CASES = {
    "vcf_truncated": ("vcf_truncated", (), "is truncated"),
    "vcf_plain_gzip": ("vcf_plain_gzip", (), "not bgzip-compressed"),
    "vcf_unindexed": ("vcf_unindexed", (), "has no index"),
    "vcf_no_chry": ("vcf_no_chry", (), "No Y chromosome found in VCF"),
    "vcf_no_samples": ("vcf_no_samples", (), "No samples found in VCF"),
    "vcf_sample_name": ("good", ("--sample", "NOPE"), "Sample 'NOPE' not found"),
    "vcf_wrong_build": ("vcf_wrong_build", (), "GRCh37"),
    "vcf_garbage": ("vcf_garbage", (), "invalid file"),
    "vcf_empty": ("vcf_empty", (), "invalid file"),
    "vcf_bad_dp": ("vcf_bad_dp", (), "error in vcf_parse"),
    "vcf_bad_gq": ("vcf_bad_gq", (), "error in vcf_parse"),
    "vcf_short_record": ("vcf_short_record", (), SHORT_RECORD_MESSAGE),
    "vcf_bad_header": ("vcf_bad_header", (), "badheader"),
    "build_without_positions": ("vcf_wrong_build", ("-r", "grch37"), "No tree SNP has a grch37"),
    "bam_unindexed": ("bam_unindexed", (), "has no index (.bai)"),
    "bam_no_chry": ("bam_no_chry", (), "No Y chromosome found in BAM"),
    "bam_wrong_build": ("bam_wrong_build", (), "GRCh37"),
    "bam_garbage": ("bam_garbage", (), "does not contain alignment data"),
    "bam_truncated": ("bam_truncated", (), "is truncated"),
}


class TestEachInputCheckExits11:
    @pytest.mark.parametrize("case", list(CLI_CASES))
    def test_classify(self, inputs: dict[str, Path], case: str) -> None:
        name, args, fragment = CLI_CASES[case]
        res = _classify(inputs[name], *args)

        assert res.exit_code == 11, res.output
        assert _error(res).startswith("Error: Invalid input: ")
        assert fragment in _error(res)

    def test_a_wrong_build_names_the_vcf(self, inputs: dict[str, Path]) -> None:
        res = _classify(inputs["vcf_wrong_build"])

        assert res.exit_code == 11, res.output
        # The error line shortens a long path, so check the label and where it starts.
        assert _error(res).startswith(
            f"Error: Invalid input: VCF {inputs['vcf_wrong_build'].anchor}"
        )
        assert " has a GRCh37/hg19 chrY " in _error(res)

    @pytest.mark.parametrize(
        ("name", "fragment"),
        [
            ("tree_broken", "is not a YFull tree JSON file"),
            ("tree_empty", "is not a YFull tree JSON file"),
            ("tree_list", "is not a YFull tree JSON file"),
        ],
    )
    def test_the_tree(self, inputs: dict[str, Path], name: str, fragment: str) -> None:
        res = _classify(inputs["good"], tree=inputs[name])

        assert res.exit_code == 11, res.output
        assert fragment in _error(res)

    @pytest.mark.parametrize(
        ("name", "fragment"),
        [
            ("db_html", "No SNPs with positions loaded"),
            ("db_empty", "No SNPs with positions loaded"),
            ("db_bad_position", "invalid literal for int()"),
        ],
    )
    def test_the_snp_database(self, inputs: dict[str, Path], name: str, fragment: str) -> None:
        res = _classify(inputs["good"], db=inputs[name])

        assert res.exit_code == 11, res.output
        assert fragment in _error(res)


class TestTheLibraryRaisesInputError:
    """Each check raises InputError, which callers catching ValueError still catch."""

    def test_it_is_a_value_error(self) -> None:
        assert issubclass(InputError, ValueError)

    @pytest.mark.parametrize(
        "name",
        [
            "vcf_truncated",
            "vcf_plain_gzip",
            "vcf_unindexed",
            "vcf_no_chry",
            "vcf_no_samples",
            "vcf_garbage",
            "vcf_empty",
            "vcf_bad_header",
        ],
    )
    def test_opening_a_vcf(self, inputs: dict[str, Path], name: str) -> None:
        with pytest.raises(InputError), VCFReader(inputs[name]):
            pass

    @pytest.mark.parametrize("name", ["vcf_bad_dp", "vcf_bad_gq", "vcf_short_record"])
    def test_reading_a_vcf(
        self, inputs: dict[str, Path], clf: HaplogroupClassifier, name: str
    ) -> None:
        with pytest.raises(InputError):
            clf.classify(inputs[name])

    def test_a_sample_name(self, inputs: dict[str, Path]) -> None:
        with pytest.raises(InputError), VCFReader(inputs["good"], sample="NOPE"):
            pass
        with pytest.raises(InputError), VCFReader(inputs["good"]) as reader:
            list(reader.iter_sample_variants(["NOPE"], {}))

    @pytest.mark.parametrize(
        "name", ["bam_unindexed", "bam_no_chry", "bam_garbage", "bam_truncated"]
    )
    def test_opening_a_bam(self, inputs: dict[str, Path], name: str) -> None:
        with pytest.raises(InputError), BAMReader(inputs[name]):
            pass

    def test_bgzf(self, inputs: dict[str, Path]) -> None:
        with pytest.raises(InputError):
            bgzf.require_complete(inputs["vcf_truncated"])

    def test_the_build(self, inputs: dict[str, Path], clf: HaplogroupClassifier) -> None:
        with pytest.raises(InputError):
            check_chry_length(GRCH37_CHRY, "grch38", "VCF x")
        with pytest.raises(InputError):
            clf.classify(inputs["vcf_wrong_build"])
        with pytest.raises(InputError):
            clf.classify_from_bam(inputs["bam_wrong_build"])
        with pytest.raises(InputError):
            HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch37")

    @pytest.mark.parametrize("name", ["db_html", "db_empty", "db_bad_position"])
    def test_a_snp_database(self, inputs: dict[str, Path], name: str) -> None:
        with pytest.raises(InputError):
            SNPDatabase.load(inputs[name])

    @pytest.mark.parametrize(
        "content", [b"\x1f\x8b\x08\x00cut short", b"chain 1 chr1 10 + 0 10 chr1 10 + 0 10 1\n"]
    )
    def test_a_liftover_chain(self, tmp_path: Path, content: bytes) -> None:
        chain = tmp_path / "x.over.chain.gz"
        chain.write_bytes(content)

        with pytest.raises(InputError):
            check_chain(chain, "grch38", "t2t")

    def test_a_tree(self) -> None:
        with pytest.raises(InputError):
            Tree.from_dict({})

    def test_files_from_different_bundles(self, tmp_path: Path) -> None:
        manifests = []
        for name in ("one", "two"):
            folder = tmp_path / name
            folder.mkdir()
            data = folder / "yfull_tree.json"
            data.write_text("{}")
            sha = file_sha256(data)
            entry = {"sha256": sha, "size": data.stat().st_size}
            (folder / BUNDLE_FILE).write_text(
                json.dumps({"format": 1, "bundle": name, "files": {"yfull_tree.json": entry}})
            )
            manifests.append((data, sha))

        with pytest.raises(InputError):
            bundle_of(manifests)


def _raise_value_error(*_args: object, **_kwargs: object) -> None:
    raise ValueError("a bug, not bad input")


class TestOtherErrorsExit99:
    """A ValueError that no input check raised is an internal error."""

    @pytest.mark.parametrize(
        "target",
        [
            "yallhap.classifier.HaplogroupClassifier._classify_variants",
            "yallhap.classifier.HaplogroupClassifier._score_haplogroups",
            "yallhap.cli_classify.write_result",
            "yallhap.snps.SNPDatabase._add_snp",
        ],
    )
    def test_classify(
        self, inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch, target: str
    ) -> None:
        monkeypatch.setattr(target, _raise_value_error)
        res = _classify(inputs["good"])

        assert res.exit_code == 99, res.output
        assert _error(res) == "Error: ValueError: a bug, not bad input"

    def test_classify_a_bam(self, inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch) -> None:
        monkeypatch.setattr(
            "yallhap.classifier.HaplogroupClassifier._classify_variants", _raise_value_error
        )
        res = _classify(inputs["bam_good"])

        assert res.exit_code == 99, res.output

    def test_batch_before_any_file(
        self, inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        monkeypatch.setattr("yallhap.classifier.HaplogroupClassifier.__init__", _raise_value_error)
        argv = ["batch", str(inputs["good"]), "-t", str(TREE), "-s", str(DB38)]
        res = CliRunner().invoke(cli.main, [*argv, "-o", str(tmp_path / "b.tsv")])

        assert res.exit_code == 99, res.output

    def test_debug_shows_its_traceback(
        self, inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(
            "yallhap.classifier.HaplogroupClassifier._classify_variants", _raise_value_error
        )
        argv = ["--debug", "classify", str(inputs["good"]), "-t", str(TREE), "-s", str(DB38)]
        res = CliRunner().invoke(cli.main, argv)

        assert res.exit_code == 99
        assert "Traceback" in res.output


def test_a_value_error_raised_while_reading_our_own_code_is_not_input(
    inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only the parser's ValueError is input: a bug in filtering calls is 99."""
    bug: Callable[..., None] = _raise_value_error
    monkeypatch.setattr("yallhap.classifier.HaplogroupClassifier._passes_filters", bug)
    res = _classify(inputs["good"])

    assert res.exit_code == 99, res.output


def test_a_value_error_converting_a_record_is_internal(
    inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only pysam's reading of records is wrapped: a bug turning one into a Variant exits 99."""
    monkeypatch.setattr("yallhap.vcf.record_to_variant", _raise_value_error)
    res = _classify(inputs["good"])

    assert res.exit_code == 99, res.output
    assert _error(res) == "Error: ValueError: a bug, not bad input"
