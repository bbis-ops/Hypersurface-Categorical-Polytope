"""Proposition CC (docs/RESEARCH_COVER_RULE.md, section 8.4): pulled-back pairs on the square
pyramid narrowed and widened by 1/10, through Proposition G with exact signs.

    python experiments/cover_rule_numeric/curved_sandwich.py [CE2 RV0 CE3 PR2]

CE2 and CE3 take seconds and run in tests_numeric; RV0 and PR2 (degree 8 and 12 after the shear) take
about half an hour each per cone, so they are run by hand."""
import sys
from fractions import Fraction as Q

import arrfan
from open_items import x1, x2, x3
from open_items2 import global_decide
from open_items3 import square

CC = {
    "CE2": (x1**2 + x2**2 + x3**6, x3, "star", Q(1, 6)),                        # Phi = (x1 + x3^2, x2, x3)
    "RV0": ((x1 + x3**2)**4 + x2**4 + x3**6, -x1**2 - x2**2 + x3**5, "star", Q(5, 6)),
    "CE3": (x2**2 + x1**6 + x3**8, x3, "quad", Q(1, 8)),                        # Phi = (x1, x2 + x1^2, x3)
    "PR2": (x1**6 + (x2 + x1**2)**6 + x3**6, -x2**2 + x3**5, "quad", Q(5, 6)),
}


def fan(kind, eps):
    poly = square(eps)
    if kind == "star":
        o = (Q(0), Q(0), Q(1))
        r = [(Q(p[0]), Q(p[1]), Q(1)) for p in poly]
        return [(r[i], r[(i + 1) % 4], o) for i in range(4)]
    return arrfan.fan(poly, [(1, 0, 0), (0, 1, 0)])


def check(name, eps):
    D, R, kind, q = CC[name]
    return global_decide(D, R, fan(kind, eps))[:2], q


if __name__ == "__main__":
    for name in sys.argv[1:] or CC:
        for eps in (Q(-1, 10), Q(1, 10)):
            (status, q_hat), q = check(name, eps)
            print(name, eps, status, q_hat, "expected", q, flush=True)
