"""The certified power-series route: every branch at 0 of a local curve, real and complex, with a proof
that none is missing (steps 1-4 of docs/RESEARCH_COMPLETE_ND.md, put together for the engines).

    steps 1-4                         module                      what is proved
    1  n - 1 local equations g        ps_local.local_curve_equations  V(g) is a curve germ containing V(I);
       and e = dim O/(g, x_a)                                         e exactly (Lemma 5)
    2  candidate branches             ps_candidates.candidates        nothing (discovery; Singular, numpy)
    3  exact Hensel lifting           ps_lift.lift                    each kept candidate is a branch of V(g)
    4  completeness over C            ps_complete.check_completeness  sum of n over the distinct orbits = e:
                                                                     no branch of V(g) at 0 is missing

The result: the real half-branches at 0 of V(g), which contain those of V(I) (V(I) is inside V(g) near 0).
An arc of V(g) that is not on V(I) is an arc of R^n all the same, so in the open cone it only gives a valid
lower bound (superset principle): the engine's law, the best offer over the list, is unchanged.

Real branches.  Once step 4 has certified the orbits distinct (the d branches of an orbit over Q(alpha),
one per complex root of its minimal polynomial, are pairwise distinct, and distinct from every other
orbit's), complex conjugation maps the branch at alpha to the branch at conj(alpha); so a branch is real
exactly when alpha is real, and then its coefficients are real and its real points near 0 are the images of
real t (a real primitive parametrization takes real values at t = zeta s, s real, only for zeta = +-1).
So the real half-branches are t > 0 and t < 0 at each real root of each orbit's minimal polynomial, the
roots isolated exactly (Sturm).  Step 2's own numerical labels of embeddings are not used.

Everything here returns None (route not available, or nothing certified within the budget) rather than
raising, so that the engine falls back to its other routes.
"""

from __future__ import annotations

import os
import pickle
import signal
import time
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

Poly = Dict[tuple, Fraction]


class RouteFailed(Exception):
    pass


def available() -> bool:
    try:
        import numpy  # noqa: F401
        from . import ps_candidates as PC
    except ImportError:
        return False
    return PC.singular_available()


class RealHalfBranch:
    """t > 0 of t -> (x_a = c t^L, x_b = y_b(t)) at a real root of a lifted branch's field, sign s = +-1 for
    t -> s t (so the half-branch is t > 0 of x(s t))."""

    def __init__(self, br, root, sign: int, label: str):
        self.br, self.root, self.sign, self.label = br, root, int(sign), label
        self.a, self.L, self.n = br.a, br.L, br.n

    @property
    def field(self):
        return self.br.K

    def series(self, N) -> Dict[int, List[tuple]]:
        """Exact coefficients (elements of the lifted branch's field) of t^0..t^(N-1), after t -> sign t."""
        S = self.br.series(N)
        K = self.br.K
        if self.sign == 1:
            return S
        return {b: [x if k % 2 == 0 else K.neg(x) for k, x in enumerate(s)] for b, s in S.items()}


class RouteResult:
    def __init__(self, halves, info):
        self.halves = halves
        self.info = info


def _gens_singular(gens: Sequence[Poly]) -> str:
    from . import ps_candidates as PC
    return ",".join(PC.poly_to_singular({k: v for k, v in g.items()}) for g in gens)


def _group_key(c):
    ser = c["series"]
    return (str(c.get("minpoly")), str(c["c"]), c["a"], c["L"],
            tuple((b, tuple(map(str, ser[b]))) for b in sorted(ser)))


def _to_candidate(c, PL, fields):
    """Step 2's plain-data candidate as a ps_lift.Candidate; candidates over the same field share one Field
    object (ps_lift.same_branch compares branches over the same Field only)."""
    mp = c.get("minpoly")
    emb = c.get("embedding")
    e = None
    if mp is not None and emb is not None and emb[0] == "real":
        e = ("real", Fraction(emb[1]), Fraction(emb[2]))
    key = (None if mp is None else tuple(str(x) for x in mp), None if e is None else (str(e[1]), str(e[2])))
    if key not in fields:
        fields[key] = PL.Field(None) if mp is None else PL.Field([Fraction(x) for x in mp], e, irreducible=True)
    K = fields[key]

    def el(x):
        return [Fraction(v) for v in x] if isinstance(x, list) else Fraction(x)

    ser = {int(b): [el(x) for x in s] for b, s in c["series"].items()}
    return PL.Candidate(int(c["n"]), int(c["a"]), int(c["L"]), el(c["c"]), K, ser, c.get("exact_terms"),
                        c.get("label", ""))


def _orbits(branches, N, PL, PCOMP):
    out = []
    for br in branches:
        S = br.series(N)
        d = br.K.d
        ser = []
        for b in range(br.n):
            if b == br.a:
                ser.append(None)
            else:
                ser.append([list(x) if d > 1 else x[0] for x in S[b]])
        c = list(br.c) if d > 1 else br.c[0]
        mp = list(br.K.mod) if d > 1 else [Fraction(0), Fraction(1)]
        orb = PCOMP.BranchOrbit(a=br.a, n=br.L, series=ser, prec=N, minpoly=mp, c=c, label=br.label)
        orb2, _ = PCOMP.normal_form(orb)
        out.append(orb2)
    return out


def certified_branches(gens: Sequence[Poly], n: int, *, rows=None, deadline: Optional[float] = None, log=None,
                       Ks=None, ells=None, procs: int = 4) -> Optional[RouteResult]:
    """All real half-branches at 0 of a curve germ V(g) containing (V(gens), 0), with the completeness
    proof of step 4; None when the route is not available or does not certify within the deadline."""
    if not available():
        return None
    from . import ps_local as P1
    from . import ps_candidates as PC
    from . import ps_lift as PL
    from . import ps_complete as PCOMP
    t0 = time.time()
    if log is None and os.environ.get("PS_ROUTE_LOG"):
        def log(msg, _f=os.environ["PS_ROUTE_LOG"]):
            with open(_f, "a") as fh:
                fh.write("%d %.1f %s\n" % (os.getpid(), time.time() - t0, msg))
    say = log or (lambda s: None)
    say("start: %d generators" % len(gens))
    try:
        # rows = (grad F, grad G) when gens are the 2 x 2 minors of [grad F; grad G]: step 1 then takes the n - 1
        # minors with a column that is a unit at 0, which generate the ideal of all minors at 0 (Pluecker)
        LC = P1.local_curve_equations(list(gens), n, rows=rows)
    except Exception as ex:          # caps, not a curve, ...
        say("step 1: %s" % ex)
        return None
    eqs = [P1.normalize(g, n) for g in LC.eqs]
    say("step 1: %s; mu %s" % (LC.how[:80], {a: (L.mu if L else None) for a, L in LC.mu.items()}))
    coords = []
    for a in range(n):
        f = tuple(int(i == a) for i in range(n))
        Lm = LC.mu.get(f)
        if Lm is not None and Lm.exact:
            coords.append((Lm.mu, a))
    coords.sort()
    if not coords:
        say("step 1: no coordinate with a certified local multiplicity")
        return None
    gstr = _gens_singular(eqs)
    tried = []
    # step 2 chooses its parameter, linear form, rescaling and truncation order itself (and raises the order
    # until every root is isolated and step 3's Hensel orders are in reach); the candidates are written with
    # x_a = c t^L for the coordinate a with the least certified e, which vanishes on no branch (e finite)
    for e, a in coords[:1]:
        for K in (Ks or (None,)):
            for ell in (ells or (None,)):
                if deadline is not None and time.time() > deadline:
                    say("deadline")
                    return None
                rec = {"a": a, "e": e, "K": K, "ell": ell}
                tried.append(rec)
                try:
                    if K is None and ell is None:
                        cands, exps, data = PC.candidates(gstr, a_out=a, n=n, procs=procs, eqs=eqs)
                    else:
                        cands, exps, data = PC.candidates(gstr, a, K, ell, a, n=n, procs=procs, eqs=eqs)
                except Exception as ex:
                    rec["step2"] = "%s: %s" % (type(ex).__name__, str(ex)[:200])
                    say("step 2 (x%d): %s" % (a + 1, rec["step2"]))
                    continue
                say("step 2 (x%d, order %s): %d candidates" % (a + 1, data.get("K"), len(cands)))
                if data.get("a") == a and data.get("lam") is None and data.get("mu") != e:
                    rec["step2"] = "mu %s != e %d" % (data.get("mu"), e)
                    say("step 2: " + rec["step2"])
                    continue
                # one representative per orbit: y = + tau expansions (they meet every complex branch),
                # not the tau -> -tau copies, one embedding each
                reps = {}
                for c in cands:
                    lab = c.get("label", "")
                    if "tau<0" in lab or "(y = +1" not in lab:
                        continue
                    k = _group_key(c)
                    if k not in reps or (c.get("embedding") or [None])[0] == "real":
                        reps[k] = c
                branches, rejected, unc = [], 0, 0
                fields = {}
                for c in reps.values():
                    try:
                        br = PL.lift(eqs, _to_candidate(c, PL, fields), 0)
                    except PL.NotABranch:
                        rejected += 1
                        continue
                    except (PL.NotCertified, ValueError, ArithmeticError, ZeroDivisionError) as ex:
                        unc += 1
                        continue
                    if any(PL.same_branch(o, br) for o in branches if o.K.mod == br.K.mod):
                        continue
                    branches.append(br)
                rec.update(candidates=len(cands), orbits=len(reps), lifted=len(branches), rejected=rejected,
                           uncertified=unc)
                N = max([br.exact for br in branches] + [8])
                comp = None
                keep = list(range(len(branches)))
                dropped = 0
                for _ in range(6):
                    try:
                        orbs = _orbits([branches[i] for i in keep], N, PL, PCOMP)
                        comp = PCOMP.check_completeness(orbs, e, eqs)
                    except ValueError as ex:
                        rec["step4"] = str(ex)[:200]
                        comp = None
                        break
                    if comp.status != "not_certified_distinct":
                        break
                    if N < 4 * max([br.exact for br in branches] + [8]):
                        N *= 2
                        continue
                    # the same branch listed twice (e.g. one expansion over Q and one over a field with
                    # roots of unity), or an orbit not in normal form: leave such orbits out.  This can
                    # only lose completeness, never fake it: if the rest is certified distinct with sum
                    # e, every branch left out (each certified a branch of V(g) by step 3) is one of them
                    # (Lemma C: the distinct branches weigh at most e)
                    out = set(comp.repeated_orbits) | {j for _, j in comp.clashing_pairs}
                    if not out:
                        break
                    keep = [k for i, k in enumerate(keep) if i not in out]
                    dropped += len(out)
                rec["left_out_as_repeats"] = dropped
                if comp is None or not comp.complete:
                    rec["step4"] = rec.get("step4") or (comp.reason[:200] if comp else "")
                    say("step 4 (x%d, order %s): %s" % (a + 1, data.get("K"), rec["step4"]))
                    if unc:
                        break           # candidates not certified at this truncation: a larger K, not another l
                    continue
                halves = []
                for br in branches:
                    roots = PCOMP.real_roots(list(br.K.mod)) if br.K.d > 1 else [None]
                    for r in roots:
                        for s in (1, -1):
                            halves.append(RealHalfBranch(br, r, s, "%s%s, t %s 0" % (
                                br.label, "" if r is None else " at a real root", ">" if s == 1 else "<")))
                rec.update(complete=True, D=comp.D, real=len(halves), seconds=round(time.time() - t0, 2))
                say("certified: %d orbits, sum %d = e, %d real half-branches" % (len(branches), comp.D, len(halves)))
                return RouteResult(halves, {"eqs": LC.how, "exact_ideal": LC.exact_ideal, "tried": tried})
    return None


def certified_branches_within(gens: Sequence[Poly], n: int, seconds: Optional[float], **kw) -> Optional[RouteResult]:
    """certified_branches in a child process (its own process group, with step 2's helper processes and
    Singular), stopped after ``seconds``: then None, and the caller goes on with its other routes.
    seconds None: no limit, in this process."""
    if seconds is None:
        return certified_branches(gens, n, **kw)
    if not available():
        return None
    import multiprocessing as mp
    ctx = mp.get_context("fork")
    rd, wr = ctx.Pipe(duplex=False)

    def child():
        os.setsid()
        try:
            res = certified_branches(gens, n, **kw)
            wr.send_bytes(pickle.dumps(res))
        except BaseException as ex:          # noqa: BLE001 - reported to the parent as "no result"
            try:
                wr.send_bytes(pickle.dumps(None))
            except BaseException:
                pass
        os._exit(0)

    p = ctx.Process(target=child)
    p.start()
    wr.close()
    out = None
    try:
        if rd.poll(seconds):
            try:
                out = pickle.loads(rd.recv_bytes())
            except (EOFError, pickle.UnpicklingError):
                out = None
    finally:
        try:
            os.killpg(p.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass
        p.join(5)
        rd.close()
    return out
