"""Step 1 of the power-series route on the cube germs (gitcalculator/ps_local.py): local equations of the polar
curve at 0 and their exact local multiplicities, one JSON line per piece.

Germs with an entry of grad R that is a unit at 0: the n - 1 minors with that column are exact local
generators, and the whole polar ideal is used.  Germs with grad R(0) = 0: the six minors also vanish on
surfaces where grad R = 0, so the ideal is split first, as polar4d.curve_arcs does, but here only on monomial
factors (V(x_i c, rest) = V(x_i, rest) u V(c, rest)); the pieces whose multiplicity is finite are curves at 0.
This splitting is an emulation for checking step 1 and not the engine's own (pari factors every equation).

Usage: python experiments/complete_4d/ps_step1_seeds.py OUT.jsonl SEED [SEED ...]
"""
import itertools
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import families4d as f  # noqa: E402
from gitcalculator import ps_local as L  # noqa: E402


def mono_split(eqs):
    for idx, e in enumerate(eqs):
        cont = tuple(min(t[i] for t in e) for i in range(4))
        if any(cont) and len(e) > 1:
            i = next(k for k in range(4) if cont[k])
            xi = {tuple(int(k == i) for k in range(4)): 1}
            rest = eqs[:idx] + eqs[idx + 1:]
            return mono_split([xi] + rest) + mono_split([L.exact_div(e, xi)] + rest)
    return [eqs]


def short(lc):
    return {"best": lc.best,
            "mu": {str(a): (x.mu if x else None) for a, x in lc.mu.items()},
            "exact": all(x.exact for x in lc.mu.values() if x),
            "mu_ideal": {str(a): (x.mu if x else None) for a, x in lc.mu_ideal.items()}}


def main(out, seeds):
    with open(out, "a") as fh:
        for s in seeds:
            c = f.random_case(s)
            D, R = L.normalize(c["D"], 4), L.normalize(c["R"], 4)
            minors, gF, gG = L.polar_minors(D, R, 4)
            gens = [minors[k] for k in itertools.combinations(range(4), 2) if minors[k]]
            t = time.time()
            if any(L.value_at_0(g) for g in gG):
                lc = L.polar_local_curve(D, R, 4)
                rec = {"seed": s, "piece": "polar ideal", **short(lc), "how": lc.how, "detail": lc.as_dict(),
                       "secs": round(time.time() - t, 2)}
                fh.write(json.dumps(rec, default=str) + "\n")
                print(s, rec["piece"], rec["mu"], rec["exact"], rec["secs"], flush=True)
                continue
            for k, pc in enumerate(mono_split(gens)):
                lin = sorted({next(iter(e)) for e in pc if len(e) == 1})
                t = time.time()
                try:
                    lc = L.local_curve_equations(pc, 4, tries=4, kmax=24, trial_kmax=14)
                    rec = {"seed": s, "piece": k, "linear_factors": lin, **short(lc), "how": lc.how,
                           "detail": lc.as_dict(), "secs": round(time.time() - t, 2)}
                except L.NotCertified as e:
                    rec = {"seed": s, "piece": k, "linear_factors": lin, "not_certified": str(e)[:200],
                           "secs": round(time.time() - t, 2)}
                fh.write(json.dumps(rec, default=str) + "\n")
                print(s, k, lin, rec.get("mu", "NOT A CURVE (no certificate)"), rec.get("mu_ideal"), rec["secs"],
                      flush=True)


if __name__ == "__main__":
    main(sys.argv[1], [int(a) for a in sys.argv[2:]])
