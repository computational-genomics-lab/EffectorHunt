"""EffectorHunt - genome assembly to effector catalogue.

Pipeline: getorf -> SignalP -> TMHMM -> EffectorP 3.0, with RXLR / CRN / WYL /
user-defined HMM classification run in parallel over the full ORF set.
"""
from .config import Config, ModelSpec, Params, ToolPaths  # noqa: F401

__version__ = "0.1.0"
__all__ = ["Config", "ModelSpec", "Params", "ToolPaths", "__version__"]
