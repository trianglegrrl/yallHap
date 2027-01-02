"""
The wrapper scripts the `modern` analysis adds (harness/wrappers), run here against
stand-ins for the tools: small scripts that record their arguments and write an output in
the tool's layout. What is tested is the wrapper: the command line it gives the tool on
each build, which must be the preprint's, and that a tool output that is missing or short
is an error and not a result. yhaplo's wrapper is the one `pairs` uses, unchanged, and
tests/test_harness_pairs_wrappers.py covers it.
"""

from __future__ import annotations

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
HARNESS = REPO / "harness"
if not (HARNESS / "bench.toml").is_file():
    pytest.skip("no harness/ (running from the sdist)", allow_module_level=True)
if shutil.which("bash") is None:
    pytest.skip("no bash", allow_module_level=True)

WRAPPERS = HARNESS / "wrappers"
PLACE = HARNESS / "place_calls.py"
MEN = ("S1", "S2")
NEW = (
    "yallhap_vcf_batch",
    "haplogrouper_placed_build",
    "yleaf_placed_build",
    "install_yleaf_builds",
)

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
    files["log"] = tmp_path / "arguments"
    files["root"] = tmp_path
    return files


def _vcf(box: dict[str, Path], position: int) -> Path:
    """The file a tool reads, with its one record at `position`."""
    path = box["root"] / "in.vcf.gz"
    path.write_text(f"#CHROM\tPOS\nY\t{position}\n")
    return path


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


@pytest.mark.parametrize("build, table", [("grch37", "S37"), ("grch38", "S38")])
@pytest.mark.parametrize("engine, extra", [("heuristic", []), ("bayesian", ["--bayesian"])])
def test_yallhap_is_run_as_batch_on_the_files_build_with_that_builds_table(
    box: dict[str, Path], build: str, table: str, engine: str, extra: list[str]
) -> None:
    tool = _script(box["root"] / "yallhap", f'printf "%s\\n" "$@" > "{box["log"]}"\n')
    done = _run(box, "yallhap_vcf_batch.sh", tool, engine, build, "T", "S37", "S38", "V", "O", 22)
    assert done.returncode == 0, done.stderr
    expected = ["batch", "--all-samples", "-t", "T", "-s", table, "-r", build, "-o", "O"]
    assert box["log"].read_text().splitlines() == [*expected, "--threads", "22", *extra, "V"]


@pytest.mark.parametrize(
    "build, old", [("grch37", "yallhap_batch"), ("grch38", "yallhap_vcf38_batch")]
)
@pytest.mark.parametrize("engine", ["heuristic", "bayesian"])
def test_yallhap_gets_the_command_the_wrapper_of_one_build_gives(
    box: dict[str, Path], build: str, old: str, engine: str
) -> None:
    """The pilot's wrapper for GRCh37 and the pairs' for GRCh38 are held by locks and not
    changed; this one must give yallhap what they give it."""
    tool = _script(box["root"] / "yallhap", f'printf "%s\\n" "$@" > "{box["log"]}"\n')
    assert _run(box, f"{old}.sh", tool, engine, "T", "S", "V", "O", 22).returncode == 0
    before = box["log"].read_text()
    new = _run(box, "yallhap_vcf_batch.sh", tool, engine, build, "T", "S", "S", "V", "O", 22)
    assert new.returncode == 0, new.stderr
    assert box["log"].read_text() == before


@pytest.mark.parametrize(
    "arguments",
    [
        [],
        ["y", "heuristic", "grch38", "T", "S37", "S38", "V", "O"],
        ["y", "fast", "grch38", "T", "S37", "S38", "V", "O", 1],
        ["y", "heuristic", "hg38", "T", "S37", "S38", "V", "O", 1],
        ["y", "heuristic", "t2t", "T", "S37", "S38", "V", "O", 1],
    ],
)
def test_yallhap_wrapper_refuses_other_arguments(box: dict[str, Path], arguments: list) -> None:
    tool = _script(box["root"] / "yallhap", f'printf "%s\\n" "$@" > "{box["log"]}"\n')
    done = _run(box, "yallhap_vcf_batch.sh", *[tool if word == "y" else word for word in arguments])
    assert done.returncode == 2 and "usage" in done.stderr
    assert not box["log"].exists()


# --- HaploGrouper -------------------------------------------------------------------------

HG_HEADER = "ID\tHaplogroup\tmismatchLoci\tbackMutLoci\tthirdAlleleLoci\n"
# M269, the marker of R1b, is at 200 on GRCh37 and at 1200 on GRCh38
HG_POSITION = {"b37": 200, "b38": 1200}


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


def _haplogrouper_arguments(
    box: dict[str, Path], made: dict[str, Path], build: str, vcf: Path
) -> list:
    tool = [made["python"], "haploGrouper.py", vcf, made["hgtree"], build, made["b37"], made["b38"]]
    return [*tool, box["out"], PLACE, box["tree"], box["table"], box["samples"]]


@pytest.mark.parametrize("build", ["b37", "b38"])
def test_haplogrouper_gets_the_locus_file_of_the_inputs_build_and_is_placed_on_it(
    box: dict[str, Path], build: str
) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\nS2\tYRoot\tNA\tNA\tNA\n")
    vcf = _vcf(box, HG_POSITION[build])
    arguments = _haplogrouper_arguments(box, made, build, vcf)
    done = _run(box, "haplogrouper_placed_build.sh", *arguments)
    assert done.returncode == 0, done.stderr
    assert box["log"].read_text().splitlines() == [
        "haploGrouper.py",
        "-v",
        str(vcf),
        "-t",
        str(made["hgtree"]),
        "-l",
        str(made[build]),
        "-m",
        "-o",
        str(box["out"] / "out.txt"),
    ]
    assert _placed(box)[1:] == ["S1\tR1b\tR-M269\tplaced", "S2\tYRoot\tNA\tno_call", "#rows\t2"]


@pytest.mark.parametrize("build, other", [("b37", "b38"), ("b38", "b37")])
def test_the_placement_reads_the_markers_position_on_the_inputs_build(
    box: dict[str, Path], build: str, other: str
) -> None:
    """A file with a record at the marker's position on the other build does not hold the
    marker: the call then has no marker of its own that the man was typed at, and goes to
    the haplogroup its name begins with, which is not a placed call."""
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\nS2\tYRoot\tNA\tNA\tNA\n")
    vcf = _vcf(box, HG_POSITION[other])
    done = _run(
        box, "haplogrouper_placed_build.sh", *_haplogrouper_arguments(box, made, build, vcf)
    )
    assert done.returncode == 0, done.stderr
    assert _placed(box)[1] == "S1\tR1b\tR\tclade"


def test_haplogrouper_on_grch38_gets_the_command_the_pairs_wrapper_gives(
    box: dict[str, Path],
) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\nS2\tYRoot\tNA\tNA\tNA\n")
    vcf = _vcf(box, 1200)
    old = [made["python"], "haploGrouper.py", vcf, made["hgtree"], made["b38"], made["b37"]]
    old += [box["out"], PLACE, box["tree"], box["table"], box["samples"]]
    assert _run(box, "haplogrouper_placed.sh", *old).returncode == 0
    before, placed = box["log"].read_text(), _placed(box)
    (box["out"] / "placed.tsv").unlink()
    new = _haplogrouper_arguments(box, made, "b38", vcf)
    assert _run(box, "haplogrouper_placed_build.sh", *new).returncode == 0
    assert box["log"].read_text() == before and _placed(box) == placed


def test_a_short_haplogrouper_output_is_an_error(box: dict[str, Path]) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\n")
    arguments = _haplogrouper_arguments(box, made, "b37", _vcf(box, 200))
    done = _run(box, "haplogrouper_placed_build.sh", *arguments)
    assert done.returncode != 0 and "1 missing" in done.stderr
    assert not (box["out"] / "placed.tsv").exists()


@pytest.mark.parametrize("build", ["grch37", "b36", ""])
def test_haplogrouper_wrapper_refuses_other_arguments(box: dict[str, Path], build: str) -> None:
    made = _haplogrouper(box, "S1\tR1b\tNA\tNA\tNA\nS2\tYRoot\tNA\tNA\tNA\n")
    arguments = _haplogrouper_arguments(box, made, build, _vcf(box, 200))
    done = _run(box, "haplogrouper_placed_build.sh", *arguments)
    assert done.returncode == 2 and "usage" in done.stderr
    assert not box["log"].exists()
    assert _run(box, "haplogrouper_placed_build.sh", "python", "haploGrouper.py").returncode == 2


# --- Yleaf --------------------------------------------------------------------------------

YLEAF_HEADER = "Sample_name\tHg\tHg_marker\tTotal_reads\n"
YLEAF_TABLE = "S1\tR-M269*(xR-L21)\tPF6517\tVCF\nS2\tNA\tNA\tVCF\n"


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


def _yleaf_arguments(
    box: dict[str, Path], tool: Path, build: str = "hg19", inference: str = "inferred"
) -> list:
    install = box["root"] / "install"
    vcf = _vcf(box, 200)
    return [
        tool,
        install,
        vcf,
        box["out"],
        20,
        build,
        inference,
        PLACE,
        box["tree"],
        box["samples"],
    ]


@pytest.mark.parametrize("build", ["hg19", "hg38"])
@pytest.mark.parametrize(
    "inference, extra", [("inferred", []), ("not-inferred", ["--no-ref-inference"])]
)
def test_yleaf_is_run_as_the_preprint_ran_it_on_each_build_and_then_placed(
    box: dict[str, Path], build: str, inference: str, extra: list[str]
) -> None:
    arguments = _yleaf_arguments(box, _micromamba(box, YLEAF_TABLE), build, inference)
    done = _run(box, "yleaf_placed_build.sh", *arguments)
    assert done.returncode == 0, done.stderr
    root, index, root_again, yleaf = box["log"].read_text().splitlines()
    assert root == root_again == str(box["root"] / "install" / "mm")
    copy = index.split()[-1]
    assert index.split()[:6] == ["run", "-n", "yleaf", "bcftools", "index", "-t"]
    assert Path(copy).name == "in.vcf.gz" and Path(copy).parent.parent == box["cwd"].resolve()
    out = str(Path(copy).parent / "out")
    assert yleaf.split() == [
        *["run", "-n", "yleaf", "Yleaf", "-vcf", copy, "-o", out],
        *["-rg", build, "-t", "20", "-force", "--no-update-check"],
        *extra,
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
    assert "limit on open files" in done.stderr


def test_yleaf_is_given_more_open_files_than_the_shell_it_is_started_from(
    box: dict[str, Path],
) -> None:
    """Yleaf opens a file for each man and a default limit stops it at some hundreds
    (METHOD_LOG.md entry 10). The wrapper raises the limit as far as the system lets it."""
    arguments = _yleaf_arguments(box, _micromamba(box, YLEAF_TABLE))
    words = " ".join(f"'{word}'" for word in (WRAPPERS / "yleaf_placed_build.sh", *arguments))
    done = subprocess.run(
        ["bash", "-c", f"ulimit -Sn 64 && exec bash {words}"],
        cwd=box["cwd"],
        env={"PATH": os.environ["PATH"], "HOME": str(box["root"]), "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert done.returncode == 0, done.stderr
    stated = [line for line in done.stderr.splitlines() if "limit on open files: " in line]
    assert len(stated) == 1
    limit = stated[0].rsplit(" ", 1)[1]
    assert limit == "unlimited" or int(limit) > 64


def test_yleaf_on_grch38_with_inference_gets_the_command_the_pairs_wrapper_gives(
    box: dict[str, Path],
) -> None:
    tool = _micromamba(box, YLEAF_TABLE)
    new = _yleaf_arguments(box, tool, "hg38", "inferred")
    old = [*new[:5], *new[7:]]
    assert _run(box, "yleaf_placed.sh", *old).returncode == 0
    before, placed = box["log"].read_text(), _placed(box)
    shutil.rmtree(box["cwd"] / "yleaf-run")
    for path in box["out"].iterdir():
        path.unlink()
    box["log"].unlink()
    assert _run(box, "yleaf_placed_build.sh", *new).returncode == 0
    assert box["log"].read_text() == before and _placed(box) == placed


def test_a_yleaf_that_writes_nothing_and_exits_0_is_an_error(box: dict[str, Path]) -> None:
    """What Yleaf does when it runs out of open files (the preprint's DEVIATIONS.md)."""
    done = _run(box, "yleaf_placed_build.sh", *_yleaf_arguments(box, _micromamba(box, None)))
    assert done.returncode != 0 and "hg_prediction.hg" in done.stderr
    assert list(box["out"].iterdir()) == []


def test_a_short_yleaf_output_is_an_error(box: dict[str, Path]) -> None:
    tool = _micromamba(box, "S1\tR-M269\tM269\tVCF\n")
    done = _run(box, "yleaf_placed_build.sh", *_yleaf_arguments(box, tool))
    assert done.returncode != 0 and "1 missing" in done.stderr
    assert not (box["out"] / "placed.tsv").exists()


@pytest.mark.parametrize(
    "place, word", [(4, "0"), (4, "x"), (4, "-4"), (5, "hg18"), (5, "grch37"), (6, "off"), (6, "")]
)
def test_yleaf_wrapper_refuses_other_arguments(box: dict[str, Path], place: int, word: str) -> None:
    arguments = _yleaf_arguments(box, _micromamba(box, None))
    arguments[place] = word
    done = _run(box, "yleaf_placed_build.sh", *arguments)
    assert done.returncode == 2 and "usage" in done.stderr
    assert not box["log"].exists()
    assert _run(box, "yleaf_placed_build.sh", "micromamba").returncode == 2


# --- installing Yleaf with both references ------------------------------------------------

PACKAGE = b"the package bioconda serves"
BUILDS = ("hg19", "hg38")


def _installer(
    box: dict[str, Path], fetched: bytes | None, builds: tuple[str, ...] = BUILDS
) -> Path:
    """A stand-in for `micromamba create`: an environment with Yleaf's data folders, and
    the package file it fetched in its cache."""
    (box["root"] / "fetched").write_bytes(fetched or b"")
    data = '"$MAMBA_ROOT_PREFIX/envs/yleaf/lib/python3.12/site-packages/yleaf/data"'
    cache = '"$MAMBA_ROOT_PREFIX/pkgs/https/conda.anaconda.org/bioconda/noarch"'
    keep = f'cp "{box["root"] / "fetched"}" {cache}/yleaf-4.1.9-py_0.conda'
    folders = "".join(
        f"mkdir -p {data}/{build}; : > {data}/{build}/new_positions.bed\n" for build in builds
    )
    body = (
        f'printf "%s " "$@" >> "{box["log"]}"; echo >> "{box["log"]}"\n'
        '[ "$1" = create ] || exit 0\n'
        f"mkdir -p {cache}\n"
        f"{folders}"
        f"{keep if fetched is not None else 'true'}\n"
    )
    return _script(box["root"] / "micromamba", body)


def _install(
    box: dict[str, Path], tool: Path, version: str = "4.1.9", missing: str = ""
) -> subprocess.CompletedProcess:
    package = box["root"] / "yleaf-4.1.9-py_0.conda"
    package.write_bytes(PACKAGE)
    files = []
    for build in BUILDS:
        for kind in ("chrY", "whole"):
            path = box["root"] / f"{build}.{kind}.fa"
            if f"{build}.{kind}" != missing:
                path.write_text(f">{build} {kind}\nACGT\n")
            files.append(path)
    install = box["root"] / "install"
    return _run(box, "install_yleaf_builds.sh", tool, package, *files, install, version)


def test_yleaf_is_installed_from_bioconda_and_given_both_references(box: dict[str, Path]) -> None:
    done = _install(box, _installer(box, PACKAGE))
    assert done.returncode == 0, done.stderr
    create = box["log"].read_text().splitlines()[0].split()
    assert create == [
        *["create", "-c", "conda-forge", "-c", "bioconda", "--strict-channel-priority"],
        *["-y", "-q", "-n", "yleaf", "yleaf=4.1.9"],
    ]
    data = box["root"] / "install/mm/envs/yleaf/lib/python3.12/site-packages/yleaf/data"
    for build in BUILDS:
        assert (data / build / "chrY.fa").read_text() == f">{build} chrY\nACGT\n"
        # Yleaf fetches the whole reference on its first run if it is not there, and a
        # run has no network.
        assert (data / build / "full_reference.fa").read_text() == f">{build} whole\nACGT\n"


def test_the_create_command_is_the_one_the_pairs_install_gives(box: dict[str, Path]) -> None:
    assert _install(box, _installer(box, PACKAGE)).returncode == 0
    new = box["log"].read_text().splitlines()[0]
    box["log"].unlink()
    shutil.rmtree(box["root"] / "install")
    package, fasta = box["root"] / "yleaf-4.1.9-py_0.conda", box["root"] / "hg38.chrY.fa"
    whole, install = box["root"] / "hg38.whole.fa", box["root"] / "install"
    tool = box["root"] / "micromamba"
    done = _run(box, "install_yleaf.sh", tool, package, fasta, whole, install, "4.1.9")
    assert done.returncode == 0, done.stderr
    assert box["log"].read_text().splitlines()[0] == new


def test_the_package_installed_must_be_the_declared_one(box: dict[str, Path]) -> None:
    done = _install(box, _installer(box, b"another build"))
    assert done.returncode != 0 and "not the declared" in done.stderr
    shutil.rmtree(box["root"] / "install")
    done = _install(box, _installer(box, None))
    assert done.returncode != 0


def test_an_environment_without_a_builds_data_folder_is_refused(box: dict[str, Path]) -> None:
    done = _install(box, _installer(box, PACKAGE, builds=("hg38",)))
    assert done.returncode != 0 and "hg19" in done.stderr


@pytest.mark.parametrize("missing", ["hg19.chrY", "hg19.whole", "hg38.chrY", "hg38.whole"])
def test_a_reference_file_that_is_not_there_is_refused_before_anything_is_made(
    box: dict[str, Path], missing: str
) -> None:
    done = _install(box, _installer(box, PACKAGE), missing=missing)
    assert done.returncode == 2 and "no such file" in done.stderr
    assert not (box["root"] / "install").exists() and not box["log"].exists()


def test_an_existing_install_directory_is_refused(box: dict[str, Path]) -> None:
    tool = _installer(box, PACKAGE)
    (box["root"] / "install" / "mm").mkdir(parents=True)
    done = _install(box, tool)
    assert done.returncode != 0 and "exists" in done.stderr


@pytest.mark.parametrize("version", ["latest", "4.1.9 samtools", ""])
def test_the_yleaf_version_must_be_a_pinned_number(box: dict[str, Path], version: str) -> None:
    done = _install(box, _installer(box, PACKAGE), version)
    assert done.returncode == 2 and not (box["root"] / "install").exists()


# --- the scripts themselves ---------------------------------------------------------------


@pytest.mark.parametrize("name", NEW)
def test_each_wrapper_parses(name: str) -> None:
    done = subprocess.run(["bash", "-n", str(WRAPPERS / f"{name}.sh")], capture_output=True)
    assert done.returncode == 0


@pytest.mark.parametrize("name", NEW)
def test_no_wrapper_uses_what_bash_3_2_lacks(name: str) -> None:
    """macOS ships bash 3.2: no mapfile or readarray, no associative arrays, no ${x,,}."""
    text = (WRAPPERS / f"{name}.sh").read_text()
    for word in ("mapfile", "readarray", "declare -A", "local -A", ",,}", "^^}"):
        assert word not in text, word
