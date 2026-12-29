"""Step 2 of the power-series route on cube germs: candidate branches at 0, real and complex.

    python3 experiments/complete_4d/ps_candidates_seeds.py --seed 4 --K 48 --param 3 --out-coord 0 --out c4.json
    python3 experiments/complete_4d/ps_candidates_seeds.py --seed 11 --piece nonlinear --K 24 \
        --param 3 --lam 0,0,1,1 --ell 0:1,1:1 --scale 37206319102,2,2 --out-coord 0 --out c11.json

The curve is the interior polar set: the six 2 x 2 minors of [grad D; grad R].  --piece nonlinear keeps,
of each minor, only its factors that are not coordinate monomials (the piece of the factor split that has no
linear factor, e.g. seed 11's degree-75 curve).  Needs Singular on PATH (discovery only; step 3 certifies).
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import families4d as F4  # noqa: E402
from gitcalculator import ps_candidates as PC  # noqa: E402


def deriv(p, i):
    out = {}
    for m, c in p.items():
        if m[i]:
            mm = list(m)
            mm[i] -= 1
            out[tuple(mm)] = out.get(tuple(mm), 0) + c * m[i]
    return out


def polar_minors(D, R):
    out = []
    for i in range(4):
        for j in range(i + 1, 4):
            out.append(F4.padd(F4.pmul(deriv(D, i), deriv(R, j)), F4.pscale(F4.pmul(deriv(D, j), deriv(R, i)), -1)))
    return out


def nonlinear_piece(minors):
    """Each minor without its factors x_i (Singular factorize; discovery only)."""
    sc = "ring r=0,(x1,x2,x3,x4),dp; poly f; list L; int k; poly h;\n"
    for m in minors:
        sc += "f=%s; L=factorize(f); h=1; for(k=1;k<=size(L[1]);k++){ if(deg(L[1][k])>0 && size(L[1][k])>1 || deg(L[1][k])>1){ h=h*L[1][k]^L[2][k]; } } print(h); print(\"@\");\n" % PC.poly_to_singular(m)
    out = PC.run_singular(sc, 600)
    return [s.strip() for s in out.split("@") if s.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--piece", default="all", choices=["all", "nonlinear"])
    ap.add_argument("--K", type=int, default=24)
    ap.add_argument("--param", type=int, default=3, help="index a of the parameter coordinate (0-based)")
    ap.add_argument("--lam", default=None, help="parameter y = sum lam_i x_i, e.g. 0,0,1,1 (lam[param] = 1)")
    ap.add_argument("--ell", default="0:1,1:2,2:-3", help="linear form l for W and the RUR, b:c,...")
    ap.add_argument("--scale", default=None, help="D,m,n: rescaling before rational reconstruction")
    ap.add_argument("--out-coord", type=int, default=0, help="coordinate a of the candidates (x_a = c tau^L)")
    ap.add_argument("--maxdeg", type=int, default=None)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--data", default=None, help="reuse saved Weierstrass data (JSON)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    case = F4.random_case(a.seed)
    mins = polar_minors(case["D"], case["R"])
    gens = nonlinear_piece(mins) if a.piece == "nonlinear" else [PC.poly_to_singular(m) for m in mins]
    lam = [int(x) for x in a.lam.split(",")] if a.lam else None
    ell = {int(k): int(v) for k, v in (kv.split(":") for kv in a.ell.split(","))}
    scale = [int(x) for x in a.scale.split(",")] if a.scale else None
    t0 = time.time()
    data = PC.data_from_json(json.load(open(a.data))) if a.data else None
    cands, exps, data = PC.candidates(",".join(gens), a.param, a.K, ell, a.out_coord, lam=lam, scale=scale,
                                      procs=a.procs, log=lambda s: print(s, flush=True), data=data,
                                      maxdeg=a.maxdeg)
    meta = {"seed": a.seed, "piece": a.piece, "generators": gens, "K": a.K, "param": a.param, "lam": lam,
            "ell": ell, "mu": data["mu"], "primes": data.get("primes"), "out_coord": a.out_coord,
            "expansions": [{k: v for k, v in e.items() if k != "coords"} | {"orders_of_W_Y": {str(b): (c or {}).get("v") for b, c in e["coords"].items()}} for e in exps],
            "seconds": time.time() - t0, "candidates": cands}
    json.dump(meta, open(a.out, "w"), indent=1)
    if not a.data:
        json.dump(PC.data_to_json(data), open(a.out + ".weierstrass.json", "w"))
    print("%d expansions, %d candidates, %.0fs" % (len(exps), len(cands), time.time() - t0))


if __name__ == "__main__":
    main()
