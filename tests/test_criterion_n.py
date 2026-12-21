"""Criterion N: faces set aside and faces < 0 must not share negative terms."""
from fractions import Fraction as F

from gitcalculator import newton


def cert(loss, gain):
    return newton.certificate({k: F(v) for k, v in loss.items()}, {k: F(v) for k, v in gain.items()})


def test_face_set_aside_does_not_lend_its_terms_to_another_face():
    # -s c1^2 (c0 - c1)^2 <= 0 is set aside; the face < 0 beside it shared s c0^2 c1^2.
    # Along c0 = c1 = t, P = s (3/2 t^5 - t^6) - t^12 - t^14 > 0: the response is not zero.
    loss = {(12, 0): 1, (0, 14): 1}
    gain = {(6, 0): -1, (4, 1): F(3, 2), (2, 2): -1, (1, 3): 2, (0, 4): -1}
    s, t = F(1, 10**4), F(1, 10)
    assert s * (F(3, 2) * t**5 - t**6) - t**12 - t**14 > 0
    assert cert(loss, gain)["status"] != "zero"


def test_two_faces_set_aside_do_not_share_a_term():
    loss = {(8, 0): 1, (0, 10): 1}
    gain = {(6, 0): -1, (4, 1): 2, (2, 2): -1, (1, 4): 2, (0, 6): -1}
    assert cert(loss, gain)["status"] != "zero"


def test_tape_verdicts_unchanged():
    assert cert({(4, 0): 1, (0, 4): 1, (1, 1): 1}, {(1, 1): 1, (0, 3): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(0, 2): -1, (1, 1): 2, (2, 0): -1, (3, 0): 1})["gamma"] == 4
    assert cert({(4, 0): 1, (0, 4): 1}, {(2, 0): F(-1, 2), (1, 1): F(1, 2), (0, 2): -1})["status"] == "zero"
