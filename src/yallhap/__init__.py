"""
yallHap: Modern Y-chromosome haplogroup inference.

A pipeline-friendly tool for Y-chromosome haplogroup classification
supporting modern and ancient DNA with probabilistic confidence scoring.
"""

# The one place the version is written: pyproject.toml and the CLI read it from here
__version__ = "2.0.0"

from yallhap.classifier import HaplogroupCall, classify
from yallhap.tree import Node, Tree

__all__ = ["Tree", "Node", "classify", "HaplogroupCall", "__version__"]
