"""EffectorHunt - genome assembly to effector catalogue.

Pipeline: getorf -> SignalP -> TMHMM -> EffectorP 3.0, with RXLR / CRN / WY /
user-defined HMM classification run in parallel over the full ORF set.
"""
from .config import Config, ModelSpec, Params, ToolPaths  # noqa: F401

from importlib.metadata import version as _dist_version, PackageNotFoundError
try:
    # the installed distribution is authoritative, so pyproject.toml and
    # every manifest this package writes cannot drift apart again.
    __version__ = _dist_version("effectorhunt")
except PackageNotFoundError:  # running from an uninstalled source tree
    __version__ = "0.8.0"
__all__ = ["Config", "ModelSpec", "Params", "ToolPaths", "__version__"]
