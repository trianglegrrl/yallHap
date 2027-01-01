# yallHap Python API

The Python API runs the same classifier as the command line. Use `yallhap.classify()` for
one sample, and a `HaplogroupClassifier` when there are many.

## One sample

```python
import yallhap

result = yallhap.classify(
    "sample.vcf.gz",                    # or an indexed .bam
    "data/yfull_tree.json",
    "data/ybrowse_snps_grch38.csv",
    reference="grch38",
)
print(f"{result.sample}: {result.haplogroup} ({result.confidence_type} {result.confidence:.2f})")
```

`yallhap.classify()` uses the same defaults as `yallhap classify`, including the filters
`--ancient` relaxes, and takes its options by keyword (`sample`, `ancient`, `bayesian`,
`prior`, `transversions_only`, `min_depth`, ...). It reads a VCF or, by its `.bam`
extension, a BAM. It has no BAM base or mapping quality options; both stay at 20.

Unlike the command line, the Python API doesn't lift positions at run time: for
`reference="t2t"`, load `ybrowse_snps_t2t.csv` from `yallhap download --t2t`.

An input yallHap can't use (a truncated, unindexed or malformed VCF or BAM, a sample the
VCF doesn't have, the wrong build, an unusable tree, SNP database or bundle) raises
`yallhap.errors.InputError`, a `ValueError`, with a message saying what is wrong. The
command line exits 11 for it and 99 for any other error.
A malformed record is reported only where yallHap reads it: in a plain-text VCF that is
at the tree's sites, and wherever a position isn't a number.

## Many samples

Loading the tree and SNP database takes far longer than a classification. Load them once
and reuse the classifier:

```python
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

tree = Tree.from_json("data/yfull_tree.json")
snp_db = SNPDatabase.load("data/ybrowse_snps_grch38.csv")

classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch38",
)

result = classifier.classify("sample.vcf.gz")
result = classifier.classify_from_bam(
    "sample.bam", min_base_quality=20, min_mapping_quality=20
)
```

A classifier shared between threads classifies one sample at a time, since its methods
take a lock. To work in parallel, give each thread or process its own classifier; a
classifier can be pickled.

`classify()` reads VCFs; for a BAM, call `classify_from_bam()`. Pass it `threads=4` for a
large BAM: the threads past the first decompress it, which about halves the time, and the
call is the same.

`SNPDatabase.load` parses the whole YBrowse file, about 11 s for GRCh38. The command line,
and `yallhap.classify()` given the SNP database's path, load only the SNPs the tree names,
from a table kept beside the file, in about 2 s; the calls are the same. Each writes the
table when it is missing or out of date. To do the same, load the database with
`yallhap.snp_table.load_for_tree("data/ybrowse_snps_grch38.csv", tree)`, adding
`table="refs/grch38.snp-table.csv"` to keep the table elsewhere (as `--snp-table` does).

`HaplogroupClassifier` filters as the command line does. A call
needs 10 reads and GQ 20, for each of the two it carries, or 1 and 0 with
`ancient_mode=True`. In a well-covered VCF, a call with both a depth and a genotype quality
needs only one read: that is a sample in which at least half of such calls meet 10 and 20.
Giving `min_depth=` or `min_quality=` turns this off, and `min_depth=10, min_quality=20`
gives the filters of 2.2. A BAM site needs 3 reads in a well-covered file, one in which at
least half of the tree's sites with any read have 10 or more, and 10 reads in any other;
giving `min_depth=` turns that off too. Every entry point takes the defaults from
`yallhap.config.DEFAULTS`. Before 2.2 the class defaulted to `min_depth=1` and
`min_quality=20`, also in ancient mode; pass those to reproduce older results.

## Every sample of one VCF

`classify_batch()` reads a VCF once for all the samples named, and gives the same call
for each as `classify()` would:

```python
samples = ["NA12878", "NA12891", "NA12892"]
results = classifier.classify_batch("multi_sample.vcf.gz", samples)

for result in results:
    print(f"{result.sample}: {result.haplogroup}")
```

It holds every sample's calls in memory, so pass a large cohort in chunks of samples.

## Ancient DNA

Set the filters `--ancient` would, since the classifier doesn't relax them itself:

```python
# Recommended: Bayesian ancient mode
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch38",
    min_depth=1,
    min_quality=0,
    ancient_mode=True,
    bayesian=True,
)

# The strictest: transversions only
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch38",
    min_depth=1,
    min_quality=0,
    ancient_mode=True,
    transversions_only=True,
)
```

`reference` must match the SNP database loaded above (GRCh38 here); for a GRCh37 sample,
load `ybrowse_snps_grch37.csv` and pass `reference="grch37"`.
