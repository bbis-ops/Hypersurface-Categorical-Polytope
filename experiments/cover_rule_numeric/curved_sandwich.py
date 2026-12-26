"""Proposition CC (docs/RESEARCH_COVER_RULE.md, section 8.4): pulled-back pairs on the square
pyramid narrowed and widened by 1/10, through Proposition G with exact signs.

    python experiments/cover_rule_numeric/curved_sandwich.py [--jobs N] [CE2 RV0 CE3 PR2]

CE2 and CE3 take seconds and run in tests_numeric; RV0 and PR2 (degree 8 and 12 after the shear) are run
by hand. Measured on 26 December, one process per piece: RV0 917 and 946 CPU s for the narrowed and widened
cone, at most 476 MB per process; PR2 2,983 CPU s per cone, at most 1 GB per process. PR2's two pieces beside the shear's axis take about 1,185 s each, nearly all of
it in the pair sums of exactdecide.weights (62,053 candidate directions, 2,508,050 weights). --jobs N
works out the pieces of both cones N at a time (with 4 jobs on 4 cores, RV0 takes 8 minutes and PR2 26 to 31)."""
import sys
from fractions import Fraction as Q

import arrfan
from open_items import chart, x1, x2, x3
from open_items2 import global_decide, global_decide_rows, piece_rows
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


def _piece(job):
    name, eps, k = job
    D, R, kind, _ = CC[name]
    return piece_rows(D, R, fan(kind, eps)[k])


def check_parallel(name, jobs):
    """check(name, eps) for both cones, the pieces worked out `jobs` at a time."""
    from multiprocessing import Pool
    kind = CC[name][2]
    work = [(name, eps, k) for eps in (Q(-1, 10), Q(1, 10)) for k in range(len(fan(kind, eps)))]
    D = CC[name][0]
    work.sort(key=lambda w: -len(chart(D, fan(kind, w[1])[w[2]])))   # biggest pieces first
    with Pool(jobs) as pool:
        rows = dict(zip(work, pool.map(_piece, work, chunksize=1)))
    return {eps: global_decide_rows([rows[w] for w in work if w[1] == eps])[:2]
            for eps in (Q(-1, 10), Q(1, 10))}


if __name__ == "__main__":
    args = sys.argv[1:]
    jobs = 1
    if args[:1] == ["--jobs"]:
        jobs, args = int(args[1]), args[2:]
    for name in args or CC:
        if jobs > 1:
            out = check_parallel(name, jobs)
        else:
            out = {eps: check(name, eps)[0] for eps in (Q(-1, 10), Q(1, 10))}
        for eps, (status, q_hat) in out.items():
            print(name, eps, status, q_hat, "expected", CC[name][3], flush=True)
