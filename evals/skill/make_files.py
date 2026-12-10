"""Write the input files of the skill evals (evals/skill/<case>/files/) from tests/fixtures.

Run from the repository root: python evals/skill/make_files.py
"""

import gzip
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pysam

sys.path.insert(0, "tests")
from minitree import MINITREE_DIR, load_snp_db, load_tree, site_alleles, true_calls, write_vcf

from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import LIFTED_PREFIX

E = Path("evals/skill")
FIX = Path("tests/fixtures")


def data(dest, builds, chain=False):
    d = dest / "data"
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy(MINITREE_DIR / "tree.json", d / "yfull_tree.json")
    for b in builds:
        src = MINITREE_DIR / f"snps_{b}.csv"
        if (
            b == "grch37"
        ):  # marked as lifted, as `yallhap download` writes it: no frozen-export warning
            import csv

            with (
                open(src, newline="") as fin,
                open(d / f"ybrowse_snps_{b}.csv", "w", newline="") as fout,
            ):
                r = csv.DictReader(fin)
                w = csv.DictWriter(fout, r.fieldnames, quoting=csv.QUOTE_ALL)
                w.writeheader()
                for row in r:
                    row["source"] = LIFTED_PREFIX + "grch38"
                    w.writerow(row)
        else:
            shutil.copy(src, d / f"ybrowse_snps_{b}.csv")
    if chain:
        (d / "liftover").mkdir(exist_ok=True)
        shutil.copy(FIX / "liftover/grch38-chm13v2.chrY.chain", d / "liftover/grch38-chm13v2.chain")


def strip_length(vcf_gz: Path):
    plain = vcf_gz.with_suffix("")
    with gzip.open(vcf_gz, "rt") as f:
        text = f.read()
    text = (
        "\n".join(
            "##contig=<ID=chrY>" if line.startswith("##contig") else line
            for line in text.splitlines()
        )
        + "\n"
    )
    vcf_gz.unlink()
    Path(str(vcf_gz) + ".tbi").unlink()
    plain.write_text(text)
    pysam.tabix_index(str(plain), preset="vcf", force=True)


c37 = HaplogroupClassifier(load_tree(), load_snp_db("grch37"), reference="grch37")
c38 = HaplogroupClassifier(load_tree(), load_snp_db("grch38"), reference="grch38")
GRCH37_CHRY = 59373566

# hg19-1000g-vcf: a modern GRCh37 VCF
f = E / "hg19-1000g-vcf/files"
data(f, ["grch37", "grch38"])
write_vcf(
    f / "HG00096.chrY.vcf.gz",
    site_alleles(c37),
    {"HG00096": true_calls(c37, "R-L21")},
    contig_length=GRCH37_CHRY,
)

# ancient-low-coverage: GRCh37, depth 2, GQ 10, about a third of sites called
f = E / "ancient-low-coverage/files"
data(f, ["grch37", "grch38"])
rng = random.Random(7)
calls = {p: c for p, c in true_calls(c37, "R-P312").items() if rng.random() < 0.35}
write_vcf(
    f / "I2457.chrY.vcf.gz",
    site_alleles(c37),
    {"I2457": calls},
    depth=2,
    quality=10,
    contig_length=GRCH37_CHRY,
)

# is-this-call-solid: a call resting on six derived sites
f = E / "is-this-call-solid/files"
f.mkdir(parents=True, exist_ok=True)
full = true_calls(c38, "R-L21")
keep = set(random.Random(3).sample([p for p, c in full.items() if c == 1], 6))
with tempfile.TemporaryDirectory() as tmp:
    vcf = write_vcf(
        Path(tmp) / "thin.vcf.gz", site_alleles(c38), {"S17": {p: full[p] for p in keep}}
    )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "yallhap.cli",
            "classify",
            str(vcf),
            "-t",
            str(MINITREE_DIR / "tree.json"),
            "-s",
            str(MINITREE_DIR / "snps_grch38.csv"),
            "--min-depth",
            "1",
            "-o",
            str(f / "S17.json"),
        ],
        check=False,
    )

# build-not-in-header: GRCh37 VCF whose header gives no chrY length
f = E / "build-not-in-header/files"
data(f, ["grch37", "grch38"])
v = write_vcf(
    f / "NA20502.chrY.vcf.gz",
    site_alleles(c37),
    {"NA20502": true_calls(c37, "J-Z2215")},
    contig_length=GRCH37_CHRY,
)
strip_length(v)

# every-sample-of-a-cohort: one GRCh38 VCF, five men
f = E / "every-sample-of-a-cohort/files"
data(f, ["grch38"])
truth = {
    "PN001": "R-L21",
    "PN002": "E-V38",
    "PN003": "I-L121",
    "PN004": "J-Z2215",
    "PN005": "R-L51",
}
write_vcf(
    f / "cohort.chrY.vcf.gz", site_alleles(c38), {s: true_calls(c38, h) for s, h in truth.items()}
)

# t2t-aligned-sample: T2T VCF; data/ has the GRCh38 file and the GRCh38-to-T2T chain only
f = E / "t2t-aligned-sample/files"
data(f, ["grch38"], chain=True)
db = load_snp_db("grch38")
db.compute_all_t2t_positions(f / "data/liftover/grch38-chm13v2.chain", None)
ct = HaplogroupClassifier(load_tree(), db, reference="t2t")
write_vcf(
    f / "HG002.chrY.t2t.vcf.gz",
    site_alleles(ct),
    {"HG002": true_calls(ct, "J-Z2215")},
    contig_length=62460029,
)
