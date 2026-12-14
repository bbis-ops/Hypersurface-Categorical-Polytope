"""Three-variable cornered polar procedure (procedure P3 of three_variables.md).

For a pair (D, R) of polynomials with rational coefficients on the closed
orthant c >= 0 in R^3 (vertex 0, D > 0 on the orthant minus 0 near 0, R(0)=0):

  1. For every open face S_I (3 axes, 3 coordinate quadrants, the open
     octant), build the candidate curve C_I:
       * axes: the whole axis;
       * a quadrant: the polar curve J_I = 0 of (R, D) on that face, or, when
         J_I vanishes identically, the polar curve of (D, N_w) on the face;
       * the octant: the common zeros of the three 2x2 minors of the Jacobian
         of (R, D); if the minors share a factor g (a surface of polar
         points), C_I is the residual curve plus, on {g = 0}, the polar curve
         of (D, N_w) and the singular points of g.
     N_w = sum w_i c_i^2 with fixed "generic" weights w.
  2. Eliminate c: for each piece, the ideal (piece, D - t, R - r), saturated
     by the product of the face coordinates, meets Q[t, r] in a principal
     ideal (P). This is the image curve of the piece under (D, R).
  3. Newton polygon of P on the quadrant t > 0, r > 0: each edge with a
     positive real root a of its edge polynomial gives a candidate leading
     term r ~ a t^q.  Axes give their candidate directly.
  4. Realization (numerical, not certified): at exact rational levels
     t0 = 10^-k, solve the zero-dimensional system (piece, D - t0) exactly
     by a lex Groebner basis, find its real points in the open face with
     |c| < RADIUS numerically, and record R there.  rho_C(t0) is the largest
     such R (or 0).  The candidate that matches rho_C(t0) at the smallest
     levels is reported as realized; q and B are read from its exact data.

Steps 1-3 are exact (sympy).  Step 4 uses exact Groebner bases at rational
levels but floating roots (mpmath, 60 digits) and a finite list of levels, so
the selection of the realized candidate is evidence, not proof.  See
three_variables.md, section 4, for what a certified version needs.
"""
import itertools
import sympy as sp
import mpmath as mp

c = sp.symbols("c0 c1 c2", positive=True)
t, r, z = sp.symbols("t r z")
W = (2, 3, 5)          # weights of N_w, fixed and "generic"
RADIUS = mp.mpf("0.5")
LEVELS = (6, 8, 10, 12)  # t0 = 10^-k
ELIM_SECONDS = 150       # give up on an eliminant after this long


def monomial_free(f, vars_):
    """Remove monomial factors and the content from a polynomial."""
    f = sp.factor_terms(sp.expand(f))
    if f == 0:
        return f
    _, f = sp.Poly(f, *vars_).primitive()
    f = f.as_expr()
    for v in vars_:
        while sp.expand(f).subs(v, 0) == 0 and f != 0:
            f = sp.cancel(f / v)
    return sp.expand(f)


def pieces_for_face(D, R, I):
    """Candidate curve pieces on open face S_I, as lists of generators in
    the face variables (other coordinates set to 0)."""
    sub = {c[j]: 0 for j in range(3) if j not in I}
    Df, Rf = sp.expand(D.subs(sub)), sp.expand(R.subs(sub))
    V = [c[i] for i in I]
    if Rf == 0:
        return Df, Rf, V, []      # R = 0 on the face: no points with R > 0
    if len(V) == 1:
        return Df, Rf, V, [("axis", [])]
    gR = [sp.diff(Rf, v) for v in V]
    gD = [sp.diff(Df, v) for v in V]
    gN = [sp.diff(sum(W[i] * c[i] ** 2 for i in I), v) for v in V]
    pairs = list(itertools.combinations(range(len(V)), 2))
    M = [sp.expand(gR[i] * gD[j] - gR[j] * gD[i]) for i, j in pairs]
    M = [m for m in M if m != 0]
    if not M:
        # R and D dependent on the whole face (or R constant on it)
        if len(V) == 2:
            J2 = monomial_free(gD[0] * gN[1] - gD[1] * gN[0], V)
            return Df, Rf, V, [("polar(D,N_w) on face", [J2])]
        raise NotImplementedError("polar set is the whole open octant")
    g = sp.gcd_list(M) if len(M) > 1 else M[0]
    g = monomial_free(g, V)
    if len(V) == 2:
        f = sp.sqf_part(g) if g.free_symbols else g
        return Df, Rf, V, [("polar curve", [f])] if f.free_symbols else []
    out = []
    if g.free_symbols:  # a surface of polar points
        g = sp.sqf_part(g)
        resid = [sp.cancel(m / g) for m in M]
        out.append(("residual curve", resid))
        gg = [sp.diff(g, v) for v in V]
        det = sp.Matrix([gg, gD, gN]).det()
        out.append(("polar(D,N_w) on surface", [g, sp.expand(det)]))
        out.append(("singular points of surface", [g] + gg))
    else:
        out.append(("polar curve", M))
    return Df, Rf, V, out


_SING = {}


def _ring(order):
    """A Singular ring (via passagemath) with variables z, c0, c1, c2, t, r."""
    if order not in _SING:
        from sage.all__sagemath_singular import PolynomialRing, QQ
        _SING[order] = PolynomialRing(QQ, "z,c0,c1,c2,t,r", order=order)
    return _SING[order]


_ALLV = None


def _to_sing(R_, e):
    from sage.all__sagemath_singular import QQ
    allv = (z, c[0], c[1], c[2], t, r)
    P = sp.Poly(sp.expand(e), *allv)
    out = R_(0)
    g = R_.gens()
    for mon, cf in P.terms():
        cf = sp.Rational(cf)
        term = R_(QQ(int(cf.p)) / QQ(int(cf.q)))
        for gi, k in zip(g, mon):
            if k:
                term *= gi ** k
        out += term
    return out


def _to_sympy(p):
    allv = (z, c[0], c[1], c[2], t, r)
    out = 0
    for mon, cf in p.dict().items():
        term = sp.Rational(int(cf.numerator()), int(cf.denominator()))
        for v, k in zip(allv, mon):
            term *= v ** int(k)
        out += term
    return sp.expand(out)


def _eliminant_inproc(gens, Df, Rf, V):
    R_ = _ring("degrevlex")
    I = R_.ideal([_to_sing(R_, g) for g in gens] +
                 [_to_sing(R_, Df - t), _to_sing(R_, Rf - r),
                  _to_sing(R_, 1 - z * sp.Mul(*V))])
    zc = [R_.gen(0)] + [R_.gen(1 + i) for i in range(3)]
    E = [e for e in I.elimination_ideal(zc).gens() if e != 0]
    if not E or E == [R_(1)]:
        return None
    # the 1-dimensional part of the image closure: gcd of the generators
    P = E[0]
    for e in E[1:]:
        P = P.gcd(e)
    if P.degree() <= 0:
        return None
    return _to_sympy(P)


def eliminant(gens, Df, Rf, V):
    """Generator of (gens, D - t, R - r) : (prod V)^oo  meet  Q[t, r]
    (Singular elimination).  Runs in a forked child that is killed after
    ELIM_SECONDS: interrupting Singular in-process (an alarm) leaves its
    interpreter in a broken state that corrupts later computations."""
    import multiprocessing as mpr
    ctx = mpr.get_context("fork")
    recv, send = ctx.Pipe(duplex=False)

    def child():
        try:
            P = _eliminant_inproc(gens, Df, Rf, V)
            send.send(("ok", None if P is None else sp.srepr(P)))
        except Exception as e:                      # pragma: no cover
            send.send(("err", repr(e)))
        send.close()

    proc = ctx.Process(target=child)
    proc.start()
    send.close()
    if not recv.poll(ELIM_SECONDS):
        proc.kill()
        proc.join()
        raise TimeoutError("elimination did not finish in %d s" % ELIM_SECONDS)
    status, payload = recv.recv()
    proc.join()
    if status != "ok":
        raise RuntimeError("elimination failed: " + payload)
    return None if payload is None else sp.sympify(payload, locals={"t": t, "r": r})


def candidates_from(P):
    """Leading terms r ~ a t^q (a > 0 real, q > 0) of the branches of P = 0
    in the open quadrant, from the edges of its Newton polygon."""
    poly = sp.Poly(P, t, r)
    terms = {m: cf for m, cf in poly.terms()}
    if (0, 0) in terms:
        return []
    pts = list(terms)
    out = []
    qs = set()
    for (i1, j1), (i2, j2) in itertools.combinations(pts, 2):
        if j1 != j2:
            q = sp.Rational(i1 - i2, j2 - j1)
            if q > 0:
                qs.add(q)
    a = sp.Symbol("a")
    for q in sorted(qs):
        vals = {m: m[0] + q * m[1] for m in pts}
        mn = min(vals.values())
        on = [m for m in pts if vals[m] == mn]
        if len({m[1] for m in on}) < 2:
            continue
        E = sp.expand(sum(terms[m] * a ** m[1] for m in on))
        jmin = min(m[1] for m in on)
        E = sp.expand(sp.cancel(E / a ** jmin))
        for fac, mult in sp.factor_list(E)[1]:
            for rt in sp.Poly(fac, a).real_roots():
                if rt > 0:
                    out.append({"q": q, "a": rt, "mult": mult,
                                "edge": sp.factor(E)})
    return out


def _flint_poly(p, k):
    """Univariate Singular polynomial in ring generator k -> flint fmpq_poly."""
    import flint
    d = p.dict()
    deg = max(m[k] for m in d)
    co = [flint.fmpq(0)] * (deg + 1)
    for m, cf in d.items():
        co[m[k]] += flint.fmpq(int(cf.numerator()), int(cf.denominator()))
    return flint.fmpq_poly(co)


def _arb_eval(p, k, x):
    """Evaluate a polynomial in ring generator k at the ball x."""
    import flint
    if p == 0:
        return flint.arb(0)
    q = _flint_poly(p, k)
    return flint.arb_poly([flint.arb(cf) for cf in q.coeffs()])(x)


def real_points(gens, Df, V, t0, dps=60):
    """Real points of (gens, Df - t0) in the open face with |c| < RADIUS.

    Exact lex Groebner basis (Singular); when it is in shape position
    (v_i - h_i(v_last) for the other face variables, plus P(v_last)), the
    roots of P are enclosed with arb balls (python-flint) and h_i evaluated
    in ball arithmetic.  Otherwise the generic triangular back-substitution
    below is used."""
    import flint
    R_ = _ring("lex")
    I = R_.ideal([_to_sing(R_, g) for g in gens] + [_to_sing(R_, Df - t0),
                                                     _to_sing(R_, 1 - z * sp.Mul(*V))]
                 + [_to_sing(R_, w) for w in (t, r) + tuple(x for x in c if x not in V)])
    GB = I.groebner_basis()          # lex with z first: z-free part = saturation
    if GB == [1] or (len(GB) == 1 and GB[0] == 1):
        return []
    if I.dimension() > 0:
        raise RuntimeError("fiber not zero-dimensional")
    G = [g for g in GB if g.degree(R_.gen(0)) == 0
         and any(g.degree(R_.gen(1 + i)) > 0 for i in range(3) if c[i] in V)]
    if not G:
        return []
    idx = [1 + i for i in range(3) if c[i] in V]
    last = idx[-1]
    uni = [g for g in G if all(g.degree(R_.gen(k)) == 0 for k in idx[:-1])]
    lin = {}
    for k in idx[:-1]:
        hs = [g for g in G if g.degree(R_.gen(k)) == 1
              and all(g.degree(R_.gen(j)) == 0 for j in idx[:-1] if j != k)]
        if len(hs) == 1:
            lin[k] = hs[0]
    shape = len(uni) == 1 and len(G) == len(idx) and len(lin) == len(idx) - 1
    if not shape:
        return _real_points_generic(G, R_, V, idx, dps)
    flint.ctx.dps = dps
    P = _flint_poly(uni[0], last)
    roots = [x for x, m in P.complex_roots()]
    reals = [x.real for x in roots if x.imag.contains(0) and abs(x.imag.mid()) < 1e-30]
    out = []
    for x in reals:
        if not x > 0:
            continue
        pt = {V[-1]: x}
        for k, v in zip(idx[:-1], V[:-1]):
            g = lin[k]
            a = g.coefficient({R_.gen(k): 1})
            b = g - a * R_.gen(k)
            av = _arb_eval(a, last, x)
            bv = _arb_eval(b, last, x)
            pt[v] = -bv / av
        if all(pt[v] > 0 for v in V):
            pt = {v: mp.mpf(pt[v].mid().str(50, radius=False)) for v in V}
            if sum(pt[v] ** 2 for v in V) ** 0.5 < RADIUS:
                out.append(pt)
    return out


def _real_points_generic(G, R_, V, idx, dps):
    basis = [_to_sympy(g) for g in G]
    with mp.workdps(dps):
        sols = [dict()]
        for k in range(len(V) - 1, -1, -1):
            v = V[k]
            later = set(V[k + 1:])
            polys = [g for g in basis if v in g.free_symbols
                     and not (g.free_symbols & set(V[:k]))]
            new = []
            for s in sols:
                cand = None
                for g in polys:
                    gs = sp.Poly(g.subs({w: sp.Float(s[w], dps) for w in later}), v)
                    co = [mp.mpf(str(x)) if x.is_real else mp.mpc(str(sp.re(x)), str(sp.im(x)))
                          for x in gs.all_coeffs()]
                    if all(abs(x) < mp.mpf(10) ** (-dps // 2) for x in co):
                        continue
                    while abs(co[0]) < mp.mpf(10) ** (-dps // 2):
                        co = co[1:]
                    if len(co) == 1:
                        cand = []
                        break
                    rts = mp.polyroots(co, maxsteps=400, extraprec=4 * dps)
                    rts = [complex(x) for x in rts]
                    rts = [x.real for x in rts if abs(x.imag) < 1e-25 * max(1, abs(x))]
                    if cand is None:
                        cand = rts
                    else:
                        cand = [x for x in cand if any(abs(x - y) < 1e-20 for y in rts)]
                if cand is None:
                    continue
                for x in cand:
                    if x > 0:
                        s2 = dict(s)
                        s2[v] = x
                        new.append(s2)
            sols = new
        out = []
        for s in sols:
            if sum(s[v] ** 2 for v in V) ** 0.5 < RADIUS:
                out.append(s)
        return out


def analyse(D, R, name="", verbose=True):
    D, R = sp.expand(D), sp.expand(R)
    report = {"name": name, "cands": [], "levels": {}}
    faces = [I for k in (1, 2, 3) for I in itertools.combinations(range(3), k)]
    allpieces = []
    for I in faces:
        Df, Rf, V, pieces = pieces_for_face(D, R, I)
        for label, gens in pieces:
            if label == "axis":
                v = V[0]
                pr, pdd = sp.Poly(Rf, v), sp.Poly(Df, v)
                if Rf == 0:
                    continue
                oR = min(m[0] for m in pr.monoms())
                oD = min(m[0] for m in pdd.monoms())
                aR, bD = pr.coeff_monomial(v ** oR), pdd.coeff_monomial(v ** oD)
                if aR > 0:
                    q = sp.Rational(oR, oD)
                    report["cands"].append({"face": I, "piece": "axis", "q": q,
                                            "a": sp.nsimplify(aR * bD ** (-q)), "mult": 1})
                allpieces.append((I, label, gens, Df, Rf, V))
                continue
            try:
                P = eliminant(gens, Df, Rf, V)
            except TimeoutError as e:
                report.setdefault("timeouts", []).append((I, label))
                if verbose:
                    print("   face", I, label, ":", e)
                P = None
            allpieces.append((I, label, gens, Df, Rf, V))
            if P is None:
                continue
            for cd in candidates_from(P):
                cd.update({"face": I, "piece": label})
                report["cands"].append(cd)
    # realization at small levels
    for k in LEVELS:
        t0 = sp.Rational(1, 10 ** k)
        best = (mp.mpf(0), None)
        vals = []
        for I, label, gens, Df, Rf, V in allpieces:
            if label == "axis":
                v = V[0]
                rts = sp.Poly(Df - t0, v).real_roots()
                pts = [{v: float(x)} for x in rts if 0 < x < RADIUS]
            else:
                pts = real_points(gens, Df, V, t0)
            Rl = sp.lambdify(V, Rf, "mpmath")
            for p in pts:
                with mp.workdps(60):
                    val = Rl(*[mp.mpf(p[v]) for v in V])
                vals.append((I, label, val))
                if val > best[0]:
                    best = (val, (I, label))
        report["levels"][k] = (best, vals)
    # select
    kmin = LEVELS[-1]
    rho = report["levels"][kmin][0][0]
    tf = mp.mpf(10) ** (-kmin)
    if rho <= 0:
        report["q"], report["B"] = sp.oo, None
    else:
        def err(cd):
            return abs(mp.log(rho / (mp.mpf(sp.N(cd["a"], 40)) * tf ** mp.mpf(sp.N(cd["q"], 40)))))
        if report.get("timeouts"):
            # some eliminant is missing: estimate (q, a) from the fibers too
            k1, k2 = LEVELS[-2], LEVELS[-1]
            r1, r2 = report["levels"][k1][0][0], rho
            qn = mp.log(r2 / r1) / mp.log(mp.mpf(10) ** (k1 - k2))
            report["numeric_estimate"] = (qn, rho / tf ** qn)
            report["cands"].append({"face": "fibers", "piece": "numerical estimate",
                                    "q": sp.nsimplify(float(qn), tolerance=1e-3, rational=True),
                                    "a": sp.Float(float(rho / tf ** sp.nsimplify(float(qn), tolerance=1e-3, rational=True)), 12),
                                    "mult": 0})
        exact = [cd for cd in report["cands"] if cd["mult"] > 0]
        pick = min(exact, key=err) if exact else None
        if report.get("timeouts") and (pick is None or err(pick) > 0.05):
            # no exact candidate explains the fibers: fall back to the estimate.
            # This is only as good as the fibers' convergence (see random 6 in the note).
            pick = report["cands"][-1]
        elif pick is None:
            pick = min(report["cands"], key=err)
        report["pick"], report["pick_err"] = pick, err(pick)
        qmin = pick["q"]
        report["q"] = qmin
        report["B"] = pick["a"] if qmin < 1 else None   # B only when q < 1
    if verbose:
        print("==", name)
        for cd in sorted(report["cands"], key=lambda x: (x["q"], -float(x["a"]))):
            print("   cand face", cd["face"], cd["piece"], "q =", cd["q"], "a =", sp.N(cd["a"], 10),
                  "(mult %d)" % cd["mult"])
        for k in LEVELS:
            (val, where), _ = report["levels"][k]
            print("   t0=1e-%d rho_C = %s at %s" % (k, mp.nstr(val, 12), where))
        print("   q_Gamma =", report["q"], " B =", report["B"] if report["B"] is None else sp.N(report["B"], 12),
              " match log-err", mp.nstr(report.get("pick_err", 0), 3))
    return report


if __name__ == "__main__":
    c0, c1, c2 = c
    analyse((c0 - c1 * c2) ** 2 + c1 ** 6 + c2 ** 6, c0, "E5 test")
