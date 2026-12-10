# Python API

## One sample

```python
import yallhap

result = yallhap.classify(
    "sample.vcf.gz",                    # or an indexed .bam
    "data/yfull_tree.json",
    "data/ybrowse_snps_grch38.csv",
    reference="grch38",
)
print(result.sample, result.haplogroup, result.confidence_type, result.confidence)
```

`yallhap.classify` has the command line's defaults and takes its options by keyword
(`sample`, `ancient`, `bayesian`, `prior`, `transversions_only`, `min_depth`, ...).

## Many samples

Loading the tree and SNP database takes far longer than a classification, so load them
once:

```python
from yallhap.classifier import HaplogroupClassifier
from yallhap.snps import SNPDatabase
from yallhap.tree import Tree

tree = Tree.from_json("data/yfull_tree.json")
snp_db = SNPDatabase.load("data/ybrowse_snps_grch38.csv")
classifier = HaplogroupClassifier(
    tree=tree, snp_db=snp_db, reference="grch38", min_depth=10, min_quality=20
)

result = classifier.classify("sample.vcf.gz")
results = classifier.classify_batch("multi_sample.vcf.gz", ["NA12878", "NA12891"])
```

- `HaplogroupClassifier` defaults to `min_depth=1`, unlike the command line's 10, and
  doesn't relax the filters in ancient mode. Pass the filters you want.
- `yallhap.classify()` does relax them with `ancient=True`, as `--ancient` does.
- `classify_batch()` reads a multi-sample VCF once and gives the same calls as
  `classify()` on each sample. It holds every sample's calls in memory, so pass large
  cohorts in chunks.
- Ancient DNA: `ancient_mode=True`, `min_depth=1`, `min_quality=0`, with `bayesian=True`
  or `transversions_only=True`.
- Load SNP databases with `SNPDatabase.load`, which reads YBrowse files.
