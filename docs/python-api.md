# yallHap Python API

## Python API

### Single Sample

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

`yallhap.classify` uses the same defaults as `yallhap classify` and takes its options by
keyword (`sample`, `ancient`, `bayesian`, `prior`, `transversions_only`, `min_depth`, ...).

### Many Samples

Loading the tree and SNP database takes far longer than a classification, so load them
once and reuse the classifier:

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

Unlike the command line, `HaplogroupClassifier` itself defaults to `min_depth=1`; pass the
filters you want.

### Batch Classification (Multi-Sample VCF)

`classify_batch()` reads a multi-sample VCF once for all the samples named and gives the
same calls as `classify()` on each:

```python
samples = ["NA12878", "NA12891", "NA12892"]
results = classifier.classify_batch("multi_sample.vcf.gz", samples)

for result in results:
    print(f"{result.sample}: {result.haplogroup}")
```

It holds every sample's calls in memory, so pass large cohorts in chunks of samples.

### Ancient DNA Mode

```python
# Recommended: Bayesian ancient mode
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    ancient_mode=True,
    bayesian=True,
)

# Alternative: transversions only (strictest filtering)
classifier = HaplogroupClassifier(
    tree=tree,
    snp_db=snp_db,
    reference="grch37",
    ancient_mode=True,
    transversions_only=True,
)
```
