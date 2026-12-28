"""Kept for the scripts in this folder: the engine now lives in gitcalculator/polar3d.py."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gitcalculator import polar3d as _engine  # noqa: E402

globals().update({k: getattr(_engine, k) for k in dir(_engine) if not k.startswith("__")})
