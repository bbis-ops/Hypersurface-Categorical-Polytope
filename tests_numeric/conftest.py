"""Shared setup for the numeric checks (the `numeric` CI job).

Every file here may import numpy, scipy, sympy and mpmath, pinned in requirements.txt. A note's
numerical scripts live in experiments/<note>_numeric/; a test adds that folder to sys.path with
``numeric_dir``. The files in tests/ stay standard-library only and never import from here.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def numeric_dir(name: str) -> Path:
    """experiments/<name>/ on sys.path, for a note's numeric scripts."""
    path = ROOT / "experiments" / name
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))
    return path
