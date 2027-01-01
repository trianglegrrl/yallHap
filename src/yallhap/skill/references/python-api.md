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
(`sample`, `ancient`, `bayesian`, `prior`, `transversions_only`, `min_depth`, ...). It
reads a VCF, or a BAM by its `.bam` extension, with base and mapping quality fixed at 20.

The Python API doesn't lift positions: for `reference="t2t"`, load `ybrowse_snps_t2t.csv`
from `yallhap download --t2t`.

Bad input (a broken VCF or BAM, a missing sample, the wrong build, an unusable tree or
SNP database) raises `yallhap.errors.InputError`, a `ValueError`; the CLI exits 11 for
it and 99 for anything else.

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
    tree=tree, snp_db=snp_db, reference="grch38"
)

result = classifier.classify("sample.vcf.gz")
result = classifier.classify_from_bam("sample.bam", min_base_quality=20, min_mapping_quality=20)
results = classifier.classify_batch("multi_sample.vcf.gz", ["NA12878", "NA12891"])
```

- `classifier.classify()` reads VCFs only; for a BAM, use `classify_from_bam()`. Its
  `threads=4` about halves the time a large BAM takes; the call is the same.
- `HaplogroupClassifier` filters as the command line does: 10 reads and GQ 20, or 1 and 0
  with `ancient_mode=True` (`yallhap.config.DEFAULTS`). A VCF call with both a depth and a
  GQ needs only one read if at least half of the sample's such calls meet 10 and 20. Giving
  `min_depth` or `min_quality` turns that off. A BAM site needs 3 reads in a well-covered
  file (at least half of the tree's sites with any read have 10 or more) and 10 in any
  other; giving `min_depth` turns that off too. Before 2.2 it defaulted
  to 1 and 20, also in ancient mode.
- `yallhap.classify()` relaxes them the same way with `ancient=True`, as `--ancient` does.
- `classify_batch()` reads a multi-sample VCF once and gives the same calls as
  `classify()` on each sample. It holds every sample's calls in memory, so pass large
  cohorts in chunks.
- Ancient DNA: `ancient_mode=True`, `min_depth=1`, `min_quality=0`, with `bayesian=True`
  or `transversions_only=True`.
- `SNPDatabase.load` reads the YBrowse SNP files.
