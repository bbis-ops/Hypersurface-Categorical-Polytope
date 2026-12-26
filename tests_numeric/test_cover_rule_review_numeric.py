"""Checks for the independent review of the cover-rule proofs (docs/REVIEW_COVER_RULE.md).

1. PR 70's 9 cases and their 38 standard covers through `global_cut` after the review's fix (pieces
   where R has no qualifying weight and no zero need no (N1)). The expected rows are what the old
   `global_cut` (PR 77, adea55a), the fixed one and `piecewise()` all gave on 26 December: the same
   verdict on 38 of 38, and the same q and B on the 17 that decide.
2. The counterexamples to Lemma R (2) at q >= 1 (LR1, LR2), with the review's own exact checker.
"""
from __future__ import annotations

import importlib.util
from fractions import Fraction as Q

import pytest
import sympy as sp

from conftest import ROOT, numeric_dir

_spec = importlib.util.spec_from_file_location("propk_extensions", ROOT / "experiments" / "propk_extensions.py")
E = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(E)

numeric_dir("cover_rule_review")
from rcheck import piece_status  # noqa: E402

x1, x2, x3 = sp.symbols("x1 x2 x3")

CASES = {
    "E1": (x1**2 + x2**2 + x3**4, x3, "SQUARE"),
    "E2": (x1**2 + x2**2 + x3**4, x2, "SQUARE"),
    "E3": (x3**4 + (x1 - x2)**2, x1 + x2 - 2 * x3 + x3**2, "SQUARE"),
    "E4": (x3**6 + (x1 - x2)**2, -((x1 + x2) / 2)**2 + (x1 + x2) / 2 * x3**2, "SQUARE"),
    "N1-tie-edges": (x3**4 + (x1 - x2)**2, x1 * x2, "SQUARE"),
    "N2-channel-x2": (x3**6 + x2**2, -x1**2 + x1 * x3**2, "SQUARE"),
    "N3-unequal": (x3**4 + x1**2 + x2**2, x1 + x2 / 2, "SQUARE"),
    "K1-kite-axis": (x3**4 + x1**2 + x2**2, x1, "KITE"),
    "K2-kite-signed": (x3**6 + x2**2 + x1**4, -x1**2 + x1 * x3**2 + x2 * x3**3, "KITE"),
}

# (case, cover, global_cut status, q, B); identical for the old and new global_cut and for piecewise()
EXPECTED = [
    ("E1", "diag02", "base", None, None),
    ("E1", "diag13", "base", None, None),
    ("E1", "star", "law", '1/4', 1.0),
    ("E1", "star8", "law", '1/4', 1.0),
    ("E2", "diag02", "base", None, None),
    ("E2", "diag13", "base", None, None),
    ("E2", "star", "law", '1/2', 1.0),
    ("E2", "star8", "law", '1/2', 1.0),
    ("E3", "diag02", "law", '1/2', 1.0),
    ("E3", "diag13", "base", None, None),
    ("E3", "star", "law", '1/2', 1.0),
    ("E3", "star8", "law", '1/2', 1.0),
    ("E4", "diag02", "unresolved", None, None),
    ("E4", "diag13", "base", None, None),
    ("E4", "star", "law", '2/3', 0.25),
    ("E4", "star8", "law", '2/3', 0.25),
    ("N1-tie-edges", "diag02", "law", '1/2', 1.0),
    ("N1-tie-edges", "diag13", "base", None, None),
    ("N1-tie-edges", "star", "law", '1/2', 1.0),
    ("N1-tie-edges", "star8", "law", '1/2', 1.0),
    ("N2-channel-x2", "diag02", "base", None, None),
    ("N2-channel-x2", "diag13", "base", None, None),
    ("N2-channel-x2", "star", "base", None, None),
    ("N2-channel-x2", "star8", "law", '2/3', 0.25),
    ("N3-unequal", "diag02", "base", None, None),
    ("N3-unequal", "diag13", "base", None, None),
    ("N3-unequal", "star", "law", '1/2', 1.118033989),
    ("N3-unequal", "star8", "law", '1/2', 1.118033989),
    ("K1-kite-axis", "diag02", "base", None, None),
    ("K1-kite-axis", "diag13", "base", None, None),
    ("K1-kite-axis", "star", "base", None, None),
    ("K1-kite-axis", "star8", "base", None, None),
    ("K1-kite-axis", "axis8", "law", '1/2', 1.0),
    ("K2-kite-signed", "diag02", "base", None, None),
    ("K2-kite-signed", "diag13", "base", None, None),
    ("K2-kite-signed", "star", "base", None, None),
    ("K2-kite-signed", "star8", "base", None, None),
    ("K2-kite-signed", "axis8", "law", '2/3', 0.25),
]


def _poly(expr):
    p = sp.Poly(sp.expand(expr), x1, x2, x3)
    return E.poly({m: Q(int(c.p), int(c.q)) for m, c in p.terms()})


def test_the_table_covers_all_38():
    assert len(EXPECTED) == 38
    assert sum(1 for row in EXPECTED if row[2] == "law") == 17


@pytest.mark.parametrize("name, cover, status, q, B", EXPECTED, ids=[f"{r[0]}-{r[1]}" for r in EXPECTED])
def test_global_cut_on_pr70_covers(name, cover, status, q, B):
    D, R, poly = CASES[name]
    g = E.global_cut(_poly(D), _poly(R), E.covers(getattr(E, poly))[cover])
    assert g["status"] == status
    if q is not None:
        assert g["q"] == Q(q)
        assert abs(g["B"] - B) < 1e-9


def test_lemma_r2_lr1_q_drops_from_2_to_5_4():
    D, R = x1**4 + x2**4 + x3**4, -(x1 - x2)**4 + x1**5 + x3**8
    assert piece_status(D, R, ((1, 0, 0), (0, 1, 0), (0, 0, 1)))[:3] == ("decided", True, Q(2))
    for half in (((1, 1, 0), (0, 1, 0), (0, 0, 1)), ((1, 0, 0), (1, 1, 0), (0, 0, 1))):
        assert piece_status(D, R, half)[:3] == ("decided", True, Q(5, 4))


def test_lemma_r2_lr2_refinement_neither_silent_nor_decided():
    D, R = x1**2 + x2**2 + x3**2, -(x1 - x2)**2 + x3**4 - x3**2 * (x1 + x2)**2
    assert piece_status(D, R, ((1, 0, 0), (0, 1, 0), (0, 0, 1)))[:3] == ("decided", True, Q(2))
    status, n1, q_all, least_zero = piece_status(D, R, ((1, 0, 0), (0, 1, 0), (1, 1, 1)))
    assert status.startswith("unresolved") and n1 and q_all is None and least_zero == 1
