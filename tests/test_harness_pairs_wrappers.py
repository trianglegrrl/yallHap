"""
The wrapper scripts of the `pairs` analysis (harness/wrappers), run here against stand-ins
for the tools: small scripts that record their arguments and write an output in the
tool's layout. What is tested is the wrapper: the command line it gives the tool, which
must be the preprint's, and that a tool output that is missing or short is an error and
not a result.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
HARNESS = REPO / "harness"
if not HARNESS.is_dir():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)
if shutil.which("bash") is None:
    pytest.skip("no bash", allow_module_level=True)

WRAPPERS = HARNESS / "wrappers"
PLACE = HARNESS / "place_calls.py"
MEN = ("S1", "S2")

TREE = {
    "id": "",
    "children": [
        {
            "id": "R",
            "snps": "M207",
            "children": [{"id": "R-M269", "snps": "M269/PF6517", "children": []}],
        }
    ],
}
SNP_TABLE = (
    '"seqid","source","type","start","end","score","strand","phase","Name","ID",'
    '"allele_anc","allele_der"\n'
    '"hg19ChrY","x","snp","100","100",".","+",".","M207","M207","A","G"\n'
    '"hg19ChrY","x","snp","200","200",".","+",".","M269","M269","T","C"\n'
)
YHAPLO_SNPS = "L23             R1b1a2                     200 T->C     L23\n"


def _script(path: Path, body: str) -> Path:
    path.write_text("#!/bin/bash\nset -euo pipefail\n" + body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture()
def box(tmp_path: Path) -> dict[str, Path]:
    """A tree, a SNP table and a sample list, and a `python3` that is this Python: the
    wrappers start the placement with the `python3` on PATH."""
    (tmp_path / "bin").mkdir()
    os.symlink(sys.executable, tmp_path / "bin" / "python3")
    files = {"tree": tmp_path / "tree.json", "table": tmp_path / "snps.csv"}
    files["tree"].write_text(json.dumps(TREE))
    files["table"].write_text(SNP_TABLE)
    files["samples"] = tmp_path / "samples"
    files["samples"].write_text("".join(f"{man}\n" for man in MEN))
    files["out"] = tmp_path / "output"
    files["out"].mkdir()  # `hk` makes the output directory
    files["cwd"] = tmp_path / "cwd"
    files["cwd"].mkdir()
    files["vcf"] = tmp_path / "in.vcf.gz"
    files["vcf"].write_text("#CHROM\tPOS\nchrY\t1200\n")
    files["log"] = tmp_path / "arguments"
    files["root"] = tmp_path
    return files


def _run(box: dict[str, Path], wrapper: str, *arguments: object) -> subprocess.CompletedProcess:
    environment = {
        "PATH": f"{box['root'] / 'bin'}{os.pathsep}{os.environ['PATH']}",
        "HOME": str(box["root"]),
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    return subprocess.run(
        ["bash", str(WRAPPERS / wrapper), *map(str, arguments)],
        cwd=box["cwd"],
        env=environment,
        capture_output=True,
        text=True,
        timeout=120,
    )


def _placed(box: dict[str, Path]) -> list[str]:
    return (box["out"] / "placed.tsv").read_text().splitlines()


# --- yallHap ------------------------------------------------------------------------------


@pytest.mark.parametrize("engine, extra", [("heuristic", []), ("bayesian", ["--bayesian"])])
def test_yallhap_is_run_as_batch_on_grch38_with_every_default(
    box: dict[str, Path], engine: str, extra: list[str]
) -> None:
    tool = _script(box["root"] / "yallhap", f'printf "%s\\n" "$@" > "{box["log"]}"\n')
    done = _run(box, "yallhap_vcf38_batch.sh", tool, engine, "T", "S", "V", "O", 22)
    assert done.returncode == 0, done.stderr
    expected = ["batch", "--all-samples", "-t", "T", "-s", "S", "-r", "grch38", "-o", "O"]
    assert box["log"].read_text().splitlines() == [*expected, "--threads", "22", *extra, "V"]


@pytest.mark.parametrize(
    "arguments", [[], ["y", "heuristic", "T", "S", "V", "O"], ["y", "fast", "T", "S", "V", "O", 1]]
)
def test_yallhap_wrapper_refuses_other_arguments(box: dict[str, Path], arguments: list) -> None:
    done = _run(box, "yallhap_vcf38_batch.sh", *arguments)
    assert done.returncode == 2 and "usage" in done.stderr


# --- yhaplo -------------------------------------------------------------------------------


def _yhaplo(box: dict[str, Path], rows: str) -> Path:
    """A stand-in that writes what yhaplo writes into its -o directory."""
    body = (
        f'printf "%s\\n" "$@" > "{box["log"]}"\n'
        '[ "$1" = -i ] && [ "$3" = -o ]\n'
        f"printf '%s' '{rows}' > \"$4/haplogroups.in.txt\"\n"
        f"printf '%s' '{YHAPLO_SNPS}' > \"$4/isogg.snps.unique.2016.01.04.txt\"\n"
    )
    return _script(box["root"] / "yhaplo", body)


def _yhaplo_arguments(box: dict[str, Path], tool: Path, sha256: str | None = None) -> list:
    digest = sha256 or hashlib.sha256(YHAPLO_SNPS.encode()).hexdigest()
    return [tool, box["vcf"], box["out"], PLACE, box["tree"], box["table"], box["samples"], digest]


def test_yhaplo_is_run_as_the_preprint_ran_it_and_then_placed(box: dict[str, Path]) -> None:
    tool = _yhaplo(box, "S1  R-L23  R-M269  R1b1a2\nS2  A  A  A\n")
    done = _run(box, "yhaplo_placed.sh", *_yhaplo_arguments(box, tool))
    assert done.returncode == 0, done.stderr
    assert box["log"].read_text().splitlines() == ["-i", str(box["vcf"]), "-o", str(box["out"])]
    assert _placed(box) == [
        "sample\traw\tnode\tstatus",
        "S1\tR-L23\tR-M269\tplaced",  # L23 is not a name of the tree: found by position 200
        "S2\tA\tNA\tno_call",
        "#rows\t2",
    ]
    assert "2 men" in done.stderr and "Python" in done.stderr


def test_a_short_yhaplo_output_is_an_error(box: dict[str, Path]) -> None:
    tool = _yhaplo(box, "S1  R-L23  R-M269  R1b1a2\n")
    done = _run(box, "yhaplo_placed.sh", *_yhaplo_arguments(box, tool))
    assert done.returncode != 0 and "1 missing" in done.stderr
    assert not (box["out"] / "placed.tsv").exists()


def test_a_yhaplo_that_fails_is_an_error_and_nothing_is_placed(box: dict[str, Path]) -> None:
    tool = _script(box["root"] / "yhaplo", "exit 3\n")
    done = _run(box, "yhaplo_placed.sh", *_yhaplo_arguments(box, tool))
    assert done.returncode == 3 and not (box["out"] / "placed.tsv").exists()


def test_yhaplos_snp_list_must_be_the_one_the_placement_was_checked_with(
    box: dict[str, Path],
) -> None:
    tool = _yhaplo(box, "S1  R-L23  R-M269  R1b1a2\nS2  A  A  A\n")
    done = _run(box, "yhaplo_placed.sh", *_yhaplo_arguments(box, tool, "0" * 64))
    assert done.returncode != 0 and "sha256" in done.stderr


def test_yhaplo_wrapper_refuses_other_arguments(box: dict[str, Path]) -> None:
    done = _run(box, "yhaplo_placed.sh", "yhaplo", box["vcf"])
    assert done.returncode == 2 and "usage" in done.stderr


# --- HaploGrouper -------------------------------------------------------------------------

HG_HEADER = "ID\tHaplogroup\tmismatchLoci\tbackMutLoci\tthirdAlleleLoci\n"


def _haplogrouper(box: dict[str, Path], rows: str) -> dict[str, Path]:
    """A stand-in for the environment's python running haploGrouper.py."""
    files = {
        "hgtree": "YRoot\t\nR\tYRoot\nR1b\tR\n",
        "b37": "name\tpos\tder\thg\nM269\t200\tC\tR1b\n",
        "b38": "name\tpos\tder\thg\nM269\t1200\tC\tR1b\n",
    }
    made = {}
    for name, text in files.items():
        made[name] = box["root"] / f"{name}.txt"
        made[name].write_text(text)
    body = (
        f'printf "%s\\n" "$@" > "{box["log"]}"\n'
        'while [ $# -gt 1 ]; do [ "$1" = -o ] && out=$2; shift; done\n'
        f"printf '%s' '{HG_HEADER}{rows}' > \"$out\"\n"
    )
    made["python"] = _script(box["root"] / "hgpython", body)
    return made


def _haplogrouper_arguments(box: dict[str, Path], made: dict[str, Path]) -> list:
    tool = [made["python"], "haploGrouper.py", box["vcf"], made["hgtree"], made["b38"], made["b37"]]
    return [*tool, box["out"], PLACE, box["tree"], box["table"], box["samples"]]


def test_haplogrouper_is_run_as_the_preprint_ran_it_and_then_placed(box: dict[str, Path]) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\nS2\tYRoot\tNA\tNA\tNA\n")
    done = _run(box, "haplogrouper_placed.sh", *_haplogrouper_arguments(box, made))
    assert done.returncode == 0, done.stderr
    assert box["log"].read_text().splitlines() == [
        "haploGrouper.py",
        "-v",
        str(box["vcf"]),
        "-t",
        str(made["hgtree"]),
        "-l",
        str(made["b38"]),
        "-m",
        "-o",
        str(box["out"] / "out.txt"),
    ]
    assert _placed(box)[1:] == ["S1\tR1b\tR-M269\tplaced", "S2\tYRoot\tNA\tno_call", "#rows\t2"]


def test_a_short_haplogrouper_output_is_an_error(box: dict[str, Path]) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\n")
    done = _run(box, "haplogrouper_placed.sh", *_haplogrouper_arguments(box, made))
    assert done.returncode != 0 and "1 missing" in done.stderr
    assert not (box["out"] / "placed.tsv").exists()


def test_haplogrouper_wrapper_refuses_other_arguments(box: dict[str, Path]) -> None:
    done = _run(box, "haplogrouper_placed.sh", "python", "haploGrouper.py")
    assert done.returncode == 2 and "usage" in done.stderr


# --- Yleaf --------------------------------------------------------------------------------

YLEAF_HEADER = "Sample_name\tHg\tHg_marker\tTotal_reads\n"


def _micromamba(box: dict[str, Path], table: str | None) -> Path:
    """A stand-in for micromamba: `run -n yleaf bcftools index -t F` and `run -n yleaf
    Yleaf ...`, which writes its table into the -o directory, or nothing, and exits 0."""
    write = "true"
    if table is not None:
        write = (
            f"mkdir -p \"$out/S1\"; printf '%s' '{YLEAF_HEADER}{table}' > \"$out/hg_prediction.hg\""
        )
    body = (
        f'echo "$MAMBA_ROOT_PREFIX" >> "{box["log"]}"\n'
        f'printf "%s " "$@" >> "{box["log"]}"; echo >> "{box["log"]}"\n'
        '[ "$1" = run ] && [ "$2" = -n ] && [ "$3" = yleaf ]\n'
        'if [ "$4" = bcftools ]; then [ -e "$7" ] && : > "$7.tbi"; exit 0; fi\n'
        '[ "$4" = Yleaf ] && [ -e "$6.tbi" ]\n'
        'while [ $# -gt 1 ]; do [ "$1" = -o ] && out=$2; shift; done\n'
        f"{write}\n"
    )
    return _script(box["root"] / "micromamba", body)


def _yleaf_arguments(box: dict[str, Path], tool: Path) -> list:
    install = box["root"] / "install"
    return [tool, install, box["vcf"], box["out"], 40, PLACE, box["tree"], box["samples"]]


def test_yleaf_is_run_as_the_preprint_ran_it_and_then_placed(box: dict[str, Path]) -> None:
    tool = _micromamba(box, "S1\tR-M269*(xR-L21)\tPF6517\tVCF\nS2\tNA\tNA\tVCF\n")
    done = _run(box, "yleaf_placed.sh", *_yleaf_arguments(box, tool))
    assert done.returncode == 0, done.stderr
    root, index, root_again, yleaf = box["log"].read_text().splitlines()
    assert root == root_again == str(box["root"] / "install" / "mm")
    copy = index.split()[-1]
    assert index.split()[:6] == ["run", "-n", "yleaf", "bcftools", "index", "-t"]
    assert Path(copy).name == "in.vcf.gz" and Path(copy).parent.parent == box["cwd"].resolve()
    out = str(Path(copy).parent / "out")
    assert yleaf.split() == ["run", "-n", "yleaf", "Yleaf", "-vcf", copy, "-o", out] + [
        "-rg",
        "hg38",
        "-t",
        "40",
        "-force",
        "--no-update-check",
    ]
    assert _placed(box)[1:] == [
        "S1\tR-M269*(xR-L21)\tR-M269\tplaced",
        "S2\tNA\tNA\tno_call",
        "#rows\t2",
    ]
    # Yleaf's table is kept beside the placed one; its per-sample folders are not
    assert sorted(path.name for path in box["out"].iterdir()) == ["hg_prediction.hg", "placed.tsv"]
    # nothing is written beside the input, which a manifest pins
    assert sorted(path.name for path in box["root"].iterdir() if "vcf" in path.name) == [
        "in.vcf.gz"
    ]


def test_a_yleaf_that_writes_nothing_and_exits_0_is_an_error(box: dict[str, Path]) -> None:
    """What Yleaf does when it runs out of open files (the preprint's DEVIATIONS.md)."""
    done = _run(box, "yleaf_placed.sh", *_yleaf_arguments(box, _micromamba(box, None)))
    assert done.returncode != 0 and "hg_prediction.hg" in done.stderr
    assert list(box["out"].iterdir()) == []


def test_a_short_yleaf_output_is_an_error(box: dict[str, Path]) -> None:
    tool = _micromamba(box, "S1\tR-M269\tM269\tVCF\n")
    done = _run(box, "yleaf_placed.sh", *_yleaf_arguments(box, tool))
    assert done.returncode != 0 and "1 missing" in done.stderr
    assert not (box["out"] / "placed.tsv").exists()


@pytest.mark.parametrize("threads", ["0", "x", "-4"])
def test_yleaf_wrapper_refuses_other_arguments(box: dict[str, Path], threads: str) -> None:
    arguments = _yleaf_arguments(box, _micromamba(box, None))
    arguments[4] = threads
    done = _run(box, "yleaf_placed.sh", *arguments)
    assert done.returncode == 2 and "usage" in done.stderr
    assert _run(box, "yleaf_placed.sh", "micromamba").returncode == 2


# --- installing Yleaf ---------------------------------------------------------------------

PACKAGE = b"the package bioconda serves"


def _installer(box: dict[str, Path], fetched: bytes | None) -> Path:
    """A stand-in for `micromamba create`: an environment with Yleaf's data folder, and
    the package file it fetched in its cache."""
    (box["root"] / "fetched").write_bytes(fetched or b"")
    data = '"$MAMBA_ROOT_PREFIX/envs/yleaf/lib/python3.12/site-packages/yleaf/data/hg38"'
    keep = f'cp "{box["root"] / "fetched"}" "$MAMBA_ROOT_PREFIX/pkgs/https/conda.anaconda.org/bioconda/noarch/yleaf-4.1.9-py_0.tar.bz2"'
    body = (
        f'printf "%s " "$@" >> "{box["log"]}"; echo >> "{box["log"]}"\n'
        '[ "$1" = create ] || exit 0\n'
        f'mkdir -p {data} "$MAMBA_ROOT_PREFIX/pkgs/https/conda.anaconda.org/bioconda/noarch"\n'
        f": > {data}/new_positions.bed\n"
        f"{keep if fetched is not None else 'true'}\n"
    )
    return _script(box["root"] / "micromamba", body)


def _install(
    box: dict[str, Path], tool: Path, version: str = "4.1.9"
) -> subprocess.CompletedProcess:
    package = box["root"] / "yleaf-4.1.9-py_0.tar.bz2"
    package.write_bytes(PACKAGE)
    fasta = box["root"] / "chrY.fa"
    fasta.write_text(">chrY\nACGT\n")
    whole = box["root"] / "hg38.fa"
    whole.write_text(">chr1\nAC\n>chrY\nACGT\n")
    install = box["root"] / "install"
    return _run(box, "install_yleaf.sh", tool, package, fasta, whole, install, version)


def test_yleaf_is_installed_from_bioconda_and_given_the_reference(box: dict[str, Path]) -> None:
    done = _install(box, _installer(box, PACKAGE))
    assert done.returncode == 0, done.stderr
    create = box["log"].read_text().splitlines()[0].split()
    assert create == ["create", "-c", "conda-forge", "-c", "bioconda"] + [
        "--strict-channel-priority",
        "-y",
        "-q",
        "-n",
        "yleaf",
        "yleaf=4.1.9",
    ]
    data = box["root"] / "install/mm/envs/yleaf/lib/python3.12/site-packages/yleaf/data/hg38"
    assert (data / "chrY.fa").read_text() == ">chrY\nACGT\n"
    # Yleaf fetches the whole reference on its first run if it is not there, and a run
    # has no network.
    assert (data / "full_reference.fa").read_text() == ">chr1\nAC\n>chrY\nACGT\n"


def test_the_package_installed_must_be_the_declared_one(box: dict[str, Path]) -> None:
    done = _install(box, _installer(box, b"another build"))
    assert done.returncode != 0 and "not the declared" in done.stderr
    done = _install(box, _installer(box, None))
    assert done.returncode != 0


def test_an_existing_install_directory_is_refused(box: dict[str, Path]) -> None:
    tool = _installer(box, PACKAGE)
    (box["root"] / "install" / "mm").mkdir(parents=True)
    done = _install(box, tool)
    assert done.returncode != 0 and "exists" in done.stderr


@pytest.mark.parametrize("version", ["latest", "4.1.9 samtools", ""])
def test_the_yleaf_version_must_be_a_pinned_number(box: dict[str, Path], version: str) -> None:
    done = _install(box, _installer(box, PACKAGE), version)
    assert done.returncode == 2 and not (box["root"] / "install").exists()


@pytest.mark.parametrize("name", ["yallhap_vcf38_batch", "yhaplo_placed", "haplogrouper_placed"])
def test_each_wrapper_parses(name: str) -> None:
    done = subprocess.run(["bash", "-n", str(WRAPPERS / f"{name}.sh")], capture_output=True)
    assert done.returncode == 0
