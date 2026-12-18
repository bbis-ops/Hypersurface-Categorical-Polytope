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
W = (2, 3, 5)          # weights of N_w; checked for genericity, see _weights_for
W_ALTERNATIVES = ((2, 3, 5), (3, 7, 11), (5, 11, 2), (7, 2, 13))
RADIUS = mp.mpf("0.5")
LEVELS = (6, 8, 10, 12)  # t0 = 10^-k
ELIM_SECONDS = 150       # give up on an eliminant after this long
MAX_DPS = 1000           # precision cap (decimal digits) for the fiber roots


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


def _divides(f, g):
    """True if the polynomial f divides g (exact, over Q)."""
    _, den = sp.fraction(sp.cancel(sp.expand(g) / f))
    return not den.free_symbols


def _weights_for(Df, V, g=None):
    """Weights w for N_w = sum w_i c_i^2 that are generic in the sense of
    Lemma S part 2, with the matching generators of the curve Z'.

    Face case (g is None, |I| = 2, J_I = 0 on the face): Z' is the polar
    curve det(grad D, grad N_w) = 0, which must not vanish identically.
    Surface case (|I| = 3, Z = V(g)): Z' lies on det(grad g, grad D,
    grad N_w) = 0, and w is generic for the component V(g_k) exactly when
    that determinant is not divisible by g_k.  Lemma S part 2 says the bad
    w form finitely many proper linear subspaces (one per component), so
    one of the fixed alternatives below works unless the example is
    unlucky; then this raises rather than solve a two-dimensional fiber.
    The check is over Q: a factor irreducible over Q but reducible over R
    is checked as one component."""
    gD = [sp.diff(Df, v) for v in V]
    idx = [i for i in range(3) if c[i] in V]
    for w in W_ALTERNATIVES:
        gN = [sp.diff(sum(w[i] * c[i] ** 2 for i in idx), v) for v in V]
        if g is None:
            J2 = monomial_free(gD[0] * gN[1] - gD[1] * gN[0], V)
            if J2 != 0:
                return w, [J2]
            continue
        gg = [sp.diff(g, v) for v in V]
        det = sp.expand(sp.Matrix([gg, gD, gN]).det())
        if det == 0:
            continue
        facs = [f for f, _ in sp.factor_list(g, *V)[1] if f.free_symbols]
        if all(not _divides(f, det) for f in facs):
            return w, [g, det]
    raise RuntimeError("no generic weights found among W_ALTERNATIVES (Lemma S)")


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
    pairs = list(itertools.combinations(range(len(V)), 2))
    M = [sp.expand(gR[i] * gD[j] - gR[j] * gD[i]) for i, j in pairs]
    M = [m for m in M if m != 0]
    if not M:
        # R and D dependent on the whole face (or R constant on it)
        if len(V) == 2:
            w, gens = _weights_for(Df, V)
            return Df, Rf, V, [("polar(D,N_w) on face", gens)]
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
        w, gens = _weights_for(Df, V, g)
        out.append(("polar(D,N_w) on surface", gens))
        out.append(("singular points of surface", [g] + [sp.diff(g, v) for v in V]))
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


def real_points(gens, Df, V, t0, dps=60, info=None):
    """Real points of (gens, Df - t0) in the open face with |c| < RADIUS.

    Exact lex Groebner basis (Singular); when it is in shape position
    (v_i - h_i(v_last) for the other face variables, plus P(v_last)), the
    roots of P are enclosed with arb balls (python-flint) and h_i evaluated
    in ball arithmetic.  Otherwise the generic triangular back-substitution
    below is used.

    A real root is kept or rejected only when the signs of all its
    coordinates are certain.  If a coordinate ball still contains 0, the
    whole fiber is recomputed at twice the precision, up to MAX_DPS; points
    that are still undecided are counted in info["undecided"] (and not
    returned), so that the caller can treat the level as unreliable instead
    of silently reading a fiber with points missing.  info["vdim"] is the
    number of complex points of the fiber with multiplicity, which bounds
    the r-degree of the eliminant P_I."""
    import flint
    if info is None:
        info = {}
    info.setdefault("undecided", 0)
    R_ = _ring("lex")
    I = R_.ideal([_to_sing(R_, g) for g in gens] + [_to_sing(R_, Df - t0),
                                                     _to_sing(R_, 1 - z * sp.Mul(*V))]
                 + [_to_sing(R_, w) for w in (t, r) + tuple(x for x in c if x not in V)])
    GB = I.groebner_basis()          # lex with z first: z-free part = saturation
    if GB == [1] or (len(GB) == 1 and GB[0] == 1):
        info["vdim"] = 0
        return []
    if I.dimension() > 0:
        raise RuntimeError("fiber not zero-dimensional")
    try:
        info["vdim"] = int(I.vector_space_dimension())   # reuses I's cached basis
    except Exception:                                # pragma: no cover
        info["vdim"] = None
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
        return _real_points_generic(G, R_, V, idx, dps, info)
    old_dps = flint.ctx.dps
    try:
        prec = dps
        while True:
            flint.ctx.dps = prec
            out, undecided = _shape_points(uni[0], lin, R_, V, idx, last)
            if undecided == 0 or 2 * prec > MAX_DPS:
                break
            prec *= 2
    finally:
        flint.ctx.dps = old_dps
    info["undecided"] += undecided
    info["dps"] = prec
    return out


def _shape_points(uni, lin, R_, V, idx, last):
    """Real points of a shape-position fiber at the current flint precision.
    Returns (points in the open face with |c| < RADIUS, number of real roots
    whose coordinate signs could not be decided at this precision)."""
    P = _flint_poly(uni, last)
    roots = [x for x, m in P.complex_roots()]
    # FLINT returns the real roots of a real polynomial with imaginary part
    # exactly 0, so this test does not depend on the size of the roots.
    reals = [x.real for x in roots if x.imag.contains(0) and abs(x.imag.mid()) < 1e-30]
    out, undecided = [], 0
    for x in reals:
        if x.contains(0):
            undecided += 1
            continue
        if not x > 0:
            continue
        pt = {V[-1]: x}
        bad = False
        for k, v in zip(idx[:-1], V[:-1]):
            g = lin[k]
            a = g.coefficient({R_.gen(k): 1})
            b = g - a * R_.gen(k)
            av = _arb_eval(a, last, x)
            if av.contains(0):
                bad = True
                break
            pt[v] = -_arb_eval(b, last, x) / av
        if bad or any(pt[v].contains(0) for v in V):
            undecided += 1            # sign not certain: refine, never drop
            continue
        if all(pt[v] > 0 for v in V):
            pt = {v: mp.mpf(pt[v].mid().str(50, radius=False)) for v in V}
            if sum(pt[v] ** 2 for v in V) ** 0.5 < RADIUS:
                out.append(pt)
    return out, undecided


def _real_points_generic(G, R_, V, idx, dps, info=None):
    """Triangular back-substitution in floating point (mpmath, dps digits).
    Thresholds are relative to the size of the coefficients and roots, since
    at t0 = 1e-12 and below the coordinates and coefficients are far below
    any fixed absolute threshold.  Evidence only, like the rest of step 4."""
    basis = [_to_sympy(g) for g in G]
    if info is not None:
        info["generic"] = info.get("generic", 0) + 1
    with mp.workdps(dps):
        eps = mp.mpf(10) ** (-dps // 2)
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
                    gs = sp.Poly(g.subs({w: sp.Float(str(s[w]), dps) for w in later}), v)
                    co = [mp.mpf(str(x)) if x.is_real else mp.mpc(str(sp.re(x)), str(sp.im(x)))
                          for x in gs.all_coeffs()]
                    big = max(abs(x) for x in co)
                    if big == 0:
                        continue
                    while abs(co[0]) < eps * big:
                        co = co[1:]
                    if len(co) == 1:
                        cand = []
                        break
                    rts = mp.polyroots(co, maxsteps=400, extraprec=4 * dps)
                    rts = [mp.re(x) for x in rts if abs(mp.im(x)) <= eps * abs(x)]
                    if cand is None:
                        cand = rts
                    else:
                        cand = [x for x in cand
                                if any(abs(x - y) <= eps * max(abs(x), abs(y)) for y in rts)]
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
            if mp.sqrt(sum(s[v] ** 2 for v in V)) < RADIUS:
                out.append(s)
        return out


FALLBACK_LEVELS = (14, 16, 18, 20, 22, 24)   # extra levels for a piece without eliminant
MATCH_TOL = 0.05        # |log| error within which an exact candidate explains a piece's fibers
Q_TOL = 2e-3            # largest accepted spread of the extrapolated exponent
NMAX_DEFAULT = 200      # denominator bound when the fiber size is unknown


def _aitken(xs):
    """Aitken delta-squared extrapolations of a sequence (one per triple).
    Where the differences do not shrink, the last term is used as is."""
    out = []
    for i in range(len(xs) - 2):
        d1, d2 = xs[i + 1] - xs[i], xs[i + 2] - xs[i + 1]
        den = d2 - d1
        if den == 0 or abs(d2) >= abs(d1):
            out.append(xs[i + 2])
        else:
            out.append(xs[i + 2] - d2 * d2 / den)
    return out


def _simplest_fraction(lo, hi, nmax):
    """The fraction p/m in [lo, hi] with 0 < m <= nmax and m smallest
    (closest to the middle among those), or None."""
    mid = (lo + hi) / 2
    for m in range(1, nmax + 1):
        p0 = int(mp.ceil(lo * m))
        ps = [p for p in range(p0, int(mp.floor(hi * m)) + 1) if p > 0]
        if ps:
            p = min(ps, key=lambda p: abs(mp.mpf(p) / m - mid))
            return sp.Rational(p, m)
    return None


def estimate_from_levels(rho, nmax):
    """Numerical (q, a) for one piece from its fiber maxima rho[k] at
    t = 10^-k.  Uses the trailing run of levels with rho > 0, local slopes
    of log rho against log t, and Aitken extrapolation of those slopes.
    q is rounded only to a fraction whose denominator is at most nmax (the
    Newton polygon bound: the denominator of an edge slope of P_I is at
    most deg_r P_I, which is at most the number of points of a fiber), and
    only when the last two extrapolations agree to Q_TOL; otherwise the
    result is 'undetermined', never a guess."""
    ks = sorted(rho)
    run = []
    for k in reversed(ks):
        if rho[k] is not None and rho[k] > 0:
            run.append(k)
        else:
            break
    run = run[::-1]
    out = {"status": "undetermined", "levels": run}
    if len(run) < 5:
        out["why"] = "fewer than 5 consecutive levels with a positive value"
        return out
    lt = [-k * mp.log(10) for k in run]
    lr = [mp.log(rho[k]) for k in run]
    qs = [(lr[i + 1] - lr[i]) / (lt[i + 1] - lt[i]) for i in range(len(run) - 1)]
    A = _aitken(qs)
    qhat, u = A[-1], max(abs(A[-1] - A[-2]), mp.mpf(10) ** -9)
    out.update({"q_est": qhat, "q_err": u, "slopes": qs})
    if u > Q_TOL:
        out["why"] = "extrapolated exponents disagree by %s" % mp.nstr(u, 3)
        return out
    frac = _simplest_fraction(qhat - 3 * u, qhat + 3 * u, nmax)
    if frac is None:
        out["why"] = "no fraction with denominator <= %d near %s" % (nmax, mp.nstr(qhat, 8))
        return out
    if abs(A[-2] - frac) > 4 * u:
        out["why"] = "the last two levels do not agree on %s" % frac
        return out
    fq = mp.mpf(frac.p) / frac.q
    av = [rho[k] / (mp.mpf(10) ** (-k)) ** fq for k in run]
    Aa = _aitken(av)
    ahat = Aa[-1]
    aerr = max(abs(Aa[-1] - Aa[-2]), abs(ahat) * mp.mpf(10) ** -12)
    out.update({"status": "numeric", "q": frac, "a": ahat, "a_err": aerr})
    return out


def _piece_levels(pc, levels):
    I, label, gens, Df, Rf, V = pc["face"], pc["piece"], pc["gens"], pc["Df"], pc["Rf"], pc["V"]
    Rl = sp.lambdify(V, Rf, "mpmath")
    for k in levels:
        if k in pc["rho"]:
            continue
        t0 = sp.Rational(1, 10 ** k)
        info = {"undecided": 0}
        if label == "axis":
            v = V[0]
            rts = sp.Poly(Df - t0, v).real_roots()
            pts = [{v: mp.mpf(str(sp.N(x, 60)))} for x in rts if 0 < x < RADIUS]
        else:
            pts = real_points(gens, Df, V, t0, info=info)
        vals = []
        for p in pts:
            with mp.workdps(60):
                vals.append(Rl(*[mp.mpf(p[v]) for v in V]))
        best = max(vals) if vals else None
        # a level with undecided points is unreliable: do not use it
        pc["rho"][k] = None if info["undecided"] else best
        pc["info"][k] = info


def _piece_result(pc):
    """Decide what one piece contributes: an exact candidate that explains
    its fibers, a numerical estimate, nothing, or 'undetermined'."""
    rho = pc["rho"]
    last2 = LEVELS[-2:]
    if all(rho[k] is None or rho[k] <= 0 for k in last2) and \
            not any(pc["info"][k]["undecided"] for k in last2):
        return {"status": "none"}       # no point with R > 0 at the two smallest levels
    kmin = LEVELS[-1]
    if pc["exact"] and rho.get(kmin) is not None and rho[kmin] > 0 and pc["cands"]:
        tf = mp.mpf(10) ** (-kmin)

        def err(cd):
            return abs(mp.log(rho[kmin] / (mp.mpf(sp.N(cd["a"], 40)) * tf ** mp.mpf(sp.N(cd["q"], 40)))))
        best = min(pc["cands"], key=err)
        if err(best) <= MATCH_TOL:
            return {"status": "exact", "q": best["q"], "a": best["a"], "cand": best, "err": err(best)}
    # no eliminant, or its candidates do not explain the fibers: go numerical
    _piece_levels(pc, FALLBACK_LEVELS)
    nmax = max([pc["info"][k].get("vdim") or 0 for k in pc["info"]] + [0]) or NMAX_DEFAULT
    est = estimate_from_levels(pc["rho"], nmax)
    est["nmax"] = nmax
    if pc["exact"]:
        est["why_numeric"] = "exact candidates do not explain the fibers"
    return est


def analyse(D, R, name="", verbose=True):
    D, R = sp.expand(D), sp.expand(R)
    report = {"name": name, "cands": [], "pieces": []}
    faces = [I for k in (1, 2, 3) for I in itertools.combinations(range(3), k)]
    for I in faces:
        Df, Rf, V, pieces = pieces_for_face(D, R, I)
        for label, gens in pieces:
            pc = {"face": I, "piece": label, "gens": gens, "Df": Df, "Rf": Rf, "V": V,
                  "cands": [], "exact": True, "rho": {}, "info": {}}
            if label == "axis":
                v = V[0]
                pr, pdd = sp.Poly(Rf, v), sp.Poly(Df, v)
                oR = min(m[0] for m in pr.monoms())
                oD = min(m[0] for m in pdd.monoms())
                aR, bD = pr.coeff_monomial(v ** oR), pdd.coeff_monomial(v ** oD)
                if aR > 0:
                    q = sp.Rational(oR, oD)
                    pc["cands"].append({"q": q, "a": sp.nsimplify(aR * bD ** (-q)), "mult": 1})
            else:
                try:
                    P = eliminant(gens, Df, Rf, V)
                except TimeoutError as e:
                    report.setdefault("timeouts", []).append((I, label))
                    if verbose:
                        print("   face", I, label, ":", e)
                    pc["exact"] = False
                    P = None
                if P is not None:
                    pc["cands"] = candidates_from(P)
            for cd in pc["cands"]:
                cd.update({"face": I, "piece": label})
                report["cands"].append(cd)
            report["pieces"].append(pc)
    for pc in report["pieces"]:
        _piece_levels(pc, LEVELS)
        pc["result"] = _piece_result(pc)
    # combine the pieces: smallest q, then largest a
    det = [pc for pc in report["pieces"] if pc["result"]["status"] in ("exact", "numeric")]
    und = [pc for pc in report["pieces"] if pc["result"]["status"] == "undetermined"]
    report["status"] = "exact" if not report.get("timeouts") and \
        all(pc["result"]["status"] in ("exact", "none") for pc in report["pieces"]) else "numerical"
    if not det and not und:
        report["q"], report["B"], report["B_err"] = sp.oo, None, None
    else:
        qmin = min([pc["result"]["q"] for pc in det], default=None)
        blocking = []
        for pc in und:
            # an undetermined piece only matters if it might beat the winner
            r = pc["result"]
            if qmin is None or "slopes" not in r or r["slopes"][-1] < qmin + Q_TOL:
                blocking.append(pc)
        if qmin is None or blocking:
            report["q"], report["B"], report["B_err"] = None, None, None
            report["status"] = "undetermined"
            report["blocking"] = [(pc["face"], pc["piece"], pc["result"].get("why")) for pc in blocking]
        else:
            win = [pc for pc in det if pc["result"]["q"] == qmin]
            top = max(win, key=lambda pc: mp.mpf(sp.N(pc["result"]["a"], 40)))
            report["pick"] = top
            report["q"] = qmin
            if qmin < 1:
                res = top["result"]
                report["B"] = res["a"]
                report["B_err"] = None if res["status"] == "exact" else res["a_err"]
                # a numerical B is only as good as its error bar: say so when
                # another winning piece comes within it
                for pc in win:
                    if pc is top or (res["status"] == "exact" and pc["result"]["status"] == "exact"):
                        continue
                    gap = abs(mp.mpf(sp.N(pc["result"]["a"], 40)) - mp.mpf(sp.N(res["a"], 40)))
                    tol = 3 * (res.get("a_err") or 0) + 3 * (pc["result"].get("a_err") or 0)
                    if gap <= tol:
                        report["B_note"] = "tie within error with %s %s" % (pc["face"], pc["piece"])
            else:
                report["B"], report["B_err"] = None, None
    if verbose:
        _print_report(report)
    return report


def _print_report(report):
    print("==", report["name"])
    for cd in sorted(report["cands"], key=lambda x: (x["q"], -float(x["a"]))):
        print("   cand face", cd["face"], cd["piece"], "q =", cd["q"], "a =", sp.N(cd["a"], 10),
              "(mult %d)" % cd["mult"])
    for pc in report["pieces"]:
        res = pc["result"]
        vals = ", ".join("1e-%d: %s" % (k, "undecided" if pc["info"][k]["undecided"] else
                                        ("-" if pc["rho"][k] is None else mp.nstr(pc["rho"][k], 10)))
                         for k in sorted(pc["rho"]))
        print("   piece", pc["face"], pc["piece"], "(eliminant)" if pc["exact"] else "(no eliminant)")
        print("      fiber max of R:", vals)
        if res["status"] == "exact":
            print("      realized: exact candidate q = %s, a = %s (log-err %s)" % (
                res["q"], sp.N(res["a"], 12), mp.nstr(res["err"], 3)))
        elif res["status"] == "numeric":
            print("      numerical: q = %s (extrapolated %s +- %s, denominators <= %d), a = %s +- %s%s" % (
                res["q"], mp.nstr(res["q_est"], 10), mp.nstr(res["q_err"], 2), res["nmax"],
                mp.nstr(res["a"], 12), mp.nstr(res["a_err"], 2),
                "; " + res["why_numeric"] if "why_numeric" in res else ""))
        elif res["status"] == "undetermined":
            print("      undetermined:", res.get("why"))
        else:
            print("      no point with R > 0")
    B = report["B"]
    print("   status:", report["status"], " q_Gamma =", report["q"], " B =",
          None if B is None else sp.N(B, 12),
          "" if not report.get("B_err") else "+- %s" % mp.nstr(report["B_err"], 2),
          report.get("B_note", ""), report.get("blocking", ""))


if __name__ == "__main__":
    c0, c1, c2 = c
    analyse((c0 - c1 * c2) ** 2 + c1 ** 6 + c2 ** 6, c0, "E5 test")
