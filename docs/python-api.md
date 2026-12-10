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
`prior`, `transversions_only`, `min_depth`, ...).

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
    min_depth=10,
    min_quality=20,
)

result = classifier.classify("sample.vcf.gz")
```

`HaplogroupClassifier` has its own defaults: `min_depth=1`, and no relaxed filters in
ancient mode. Pass the filters you want, as above.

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
