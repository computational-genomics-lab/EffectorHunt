"""Allow `python3 -m effectorhunt ...` without installing the console script.

Useful when the package cannot be installed (no write access to site-packages)
or before the environment is set up: run it straight from the repository root.
"""
import sys

from .cli import main

if __name__ == "__main__":
    sys.exit(main())
