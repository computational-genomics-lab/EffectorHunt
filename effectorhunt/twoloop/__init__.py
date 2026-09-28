"""EffectorHunt two-loop engine.

inflate.py           : THE loop. One implementation, one recruitment rule, two guard
                       policies. Both panels below are adapters around it.
Panel (a) build.py   : offline iterative library build -> frozen, versioned class library.
Panel (b) genome.py  : per-genome discovery, iterates per class until convergence.
motifs.py            : the class motif rules. 0.8.0 added cleavage anchoring and
                       motif chaining; because that changes what gets RECRUITED,
                       libraries frozen under 0.7.x are not reproducible from an
                       0.8.0 models.yaml. Rebuild under a new version rather than
                       overwriting.
The per-genome loop NEVER writes to a frozen library (sha256-verified before and after).
"""
from .. import __version__
