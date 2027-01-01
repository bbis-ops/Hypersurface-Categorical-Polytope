"""Candidate branches at 0 of a local space curve, real and complex (step 2 of the power-series route).

Step 2 of the certified power-series route of docs/RESEARCH_COMPLETE_ND.md.  Nothing here is a proof: the
output is a list of *candidates* in the plain-data format of step 3 (gitcalculator/ps_lift.py,
Candidate.from_dict), which step 3 certifies (or rejects) exactly by Hensel's lemma, and step 4 counts
against the local multiplicity.  Singular (an outside program, called as a subprocess) is used for local
standard bases modulo primes and for plane Puiseux expansions; numpy for linear algebra modulo primes.

Input: generators of an ideal I in Q[x_1, ..., x_n] whose zero set near 0 is a curve C (any number of
generators: the six polar minors, or step 1's equations), and a parameter y = sum lam_i x_i (a linear form,
lam[a] = 1) that is finite on C near 0: mu = dim_Q O/(I + y) < oo (O the local ring at 0).

Method
------
1. Local algebra over the parameter.  For a prime p and a truncation K, A_K = O/(I + y^K) (over F_p).  When
   O/I is Cohen-Macaulay (a curve with no embedded point at 0), A_K is free over F_p[s]/(s^K), s = y, of rank
   mu, with basis the monomials m_1..m_mu of a monomial basis of O/(I + y) (Nakayama); dim A_K = mu K is
   checked.  A local standard basis of I + y^K (Singular, ordering ds, coordinates changed so that y is a
   variable) gives a monomial basis B of A_K and its highest corner HC.  Normal forms are computed here, not
   by Singular: every monomial below HC lies in I + y^K and is dropped, and above HC the reduction is ordinary
   (finitely many monomials).  (Singular's own local reduce was both slow and, at higher K, incomplete on the
   hard germs; the commutation check below caught it.)  The matrices M_b of multiplication by x_b on A_K, over
   F_p[s]/(s^K), follow; they must commute (checked, exactly mod p).
2. Local Weierstrass polynomial and a rational representation.  For a linear form l = sum c_b x_b,
   W(s, Y) = det(Y - M_l) mod s^K is the local Weierstrass polynomial of the plane projection (y, l) of C
   (its roots over the field of Puiseux series are the values of l at the mu points of the fibre over y = s,
   with multiplicity), and for each coordinate the numerator g_b with
       x_b = g_b(s, l) / W_Y(s, l)    at every point of the fibre (W squarefree),
   g_b(Y) = sum_k w_k sum_{j<k} tr(x_b l^j) Y^(k-1-j) (traces by Newton's identities).  Both are computed
   modulo several primes and reconstructed over Q (CRT and rational reconstruction, stopped when two prime
   counts agree).  An optional rescaling (D, m, n) multiplies the coefficient of s^k Y^j by D^(m k + n j - n mu)
   before reconstruction (the germs' denominators are often powers of one constant).
3. Branches.  When every Newton edge of W has an integer slope q and a squarefree edge polynomial (seed 11),
   each root c of an edge factor lifts to Y = s^q Z(s), Z(0) = c, by Newton's method in Q(c)[[s]]
   (newton_branches: seconds).  Otherwise Puiseux expansions of W at 0 (Singular, puiseuxexpansions.lib;
   slow on large coefficients), for y = +tau^e and y = -tau^e:
   each gives l = phi(tau) over a number field Q(a), and x_b = g_b(sigma tau^e, phi) / W_Y(sigma tau^e, phi) as a
   series in tau (division in Q(a)[[tau]]; the order v of W_Y along the branch is lost to precision, so about
   K e - v - 1 terms are kept).
4. Candidates.  The coordinate chosen for step 3 (x_a with a = a_out) is made a monomial, x_a = c tau'^L, by
   tau' = tau (x_a / (c tau^L))^(1/L) and series reversion (exact in Q(a)).  One candidate per embedding of
   Q(a): a real embedding gives the two real half-branches (tau' > 0 and tau' < 0), a complex one a branch
   over C (c in Q(a)).  Duplicates (conjugates that are rotations of one branch, the y < 0 expansions of a real
   branch) are left to step 3's same_branch and step 4's orbit count.

5. Automatic choices and checks (candidates(), when they are not given):
   * parameter (choose_parameter): the sparsest linear form y with dim O/(I + y) = e, the generic value (a
     dense random form; the multiplicity of O/I when it is Cohen-Macaulay), and dim O/(I + y^2) = 2 mu (no
     embedded point).  Only zero-dimensional local standard bases are computed (I + y, I + y^2, I + y^K):
     one of I itself has no highest corner and ran past 10 minutes on seed 99;
   * linear form l (choose_linear_form): separates the fibre, disc W != 0, by the order of det of the Hermite
     matrix tr(l^(i+j)) over F_p[s]/(s^K) (exact elimination in the DVR); least discriminant order kept;
   * rescaling (detect_scale): D = product of the primes in the denominators of order-8 data, (m, n) by least
     height, kept only if heights drop by 10 percent;
   * truncation order K, per branch (isolation_check): with v = ord W_Y and d_max the largest contact with
     another root of W_K (Newton polygon of W_K(phi + Y)), K fr - v > d_max proves that W (not only W_K) has
     exactly one root agreeing with phi on K fr - v terms and that the truncation merged no branches; K is
     raised until every root passes (seed 4 at K = 16, where the rational branch and the complex pair merge
     into one cycle of degree 3, fails it: K fr - v = 10, d_max = 10);
   * enough terms for step 3 (hensel_simulate, with step 1's equations): step 3's certification loop (its
     uncertified Newton steps, then (T) m >= 2e + 1) run modulo two primes with the same limits; K is raised
     until every candidate passes (hensel="reachable", m > e by hensel_orders, missed seed 4's rational branch
     at K = 28; "strict" asks m >= 2e + 1 of the candidate itself).

6. What is certified, and what W contributes.  W and the g_b are reconstructed (discovery): no a priori bound on
   their heights is known without an exact standard basis over Q, so no prime count proves them; the last
   batch of primes, not used by the reconstruction that predicted it, is the self-check (data["self_check"]).
   Step 3 certifies each candidate on its own (Hensel's lemma on step 1's equations), whatever W was.  What
   only W gave is completeness, and completeness_check certifies it without W: dim F_p[[x]]/(I + y) (= mu, at
   every prime used) bounds dim_Q O/(I + y), which bounds the sum of ord_y over the branches; certified
   distinct branches reaching that sum are all of them.  So a wrong W can only cost a candidate (step 3 then
   fails to certify it, and the count falls short); it cannot add a false branch or hide a missing one.

7. Cost.  The normal forms of the local algebra use the product basis x_a^k m_j (NF(x_a^t u) = s^t NF(u)), so
   only x_a-free monomials are reduced, level by level with numpy (nf_monomials_free); the Newton route shares
   the powers of each root between W_Y and every g_b (rational rows times powers), doubles its precision, and
   gets y < 0 from y > 0 by s -> -s.  Seed 11 (nonlinear piece): 2204 s before, 107 s now; seed 99: 37 s.

9. Modular route (modular_branches, the default when the Newton route applies).  W over Q is never formed: W
   and the g_b modulo each prime give the Newton polygon and the edge polynomials (its lowest coefficients,
   reconstructed over Q and factored), then the roots and x_b = g_b / W_Y are computed modulo p in
   F_p[c]/(edge factor) inside the worker processes, and only the coordinates are reconstructed.  The branches'
   coefficients are far smaller than W's (seed 11's combined equations: W's coefficients pass 6000 bits and
   240 primes do not reconstruct them; the coordinates need 144 primes at order 34).  The isolation estimate
   is then modulo p (orders can only rise there); the certificate is step 3 with completeness_check.

8. Ramified cycles (Singular route).  Precisions are counted in tau (y = tau^fr): W is known mod s^K =
   tau^(K fr), and the coordinates x_b = g_b(phi) / W_Y(phi) need W_Y's order v < K fr (run5d's case 17 in five
   variables: fr = 3, v = 70, which a precision of K = 32 in s had cut off).  Several embeddings of one
   field can be one branch (tau -> zeta tau): completeness_check merges them.

Everything that matters is checked downstream: a wrong candidate is rejected or not certified by step 3.
"""

from __future__ import annotations

import heapq
import json
import math
import os
import re
import subprocess
import tempfile
import time
from fractions import Fraction
from typing import Dict, List, Optional, Sequence

import numpy as np

from .realalg import count_roots

SINGULAR = os.environ.get("SINGULAR", "Singular")


class SingularError(RuntimeError):
    pass


def run_singular(script: str, timeout: float) -> str:
    with tempfile.NamedTemporaryFile("w", suffix=".sing", delete=False) as f:
        f.write(script + "\nquit;\n")
        path = f.name
    try:
        r = subprocess.run([SINGULAR, "-q", "--no-warn", path], capture_output=True, text=True,
                           timeout=timeout)
        return r.stdout
    finally:
        os.unlink(path)


def singular_available() -> bool:
    try:
        return "ok" in run_singular('print("ok");', 30)
    except (OSError, subprocess.SubprocessError):
        return False


def poly_to_singular(p: Dict[tuple, object]) -> str:
    """{exponent tuple: coefficient} (as in experiments/complete_4d) -> Singular string in x1..xn."""
    terms = []
    for e, c in p.items():
        c = Fraction(str(c))
        if c:
            terms.append("(%s)*%s" % (c, "*".join("x%d^%d" % (i + 1, k) for i, k in enumerate(e))))
    return "+".join(terms) if terms else "0"


# ------------------------------------------------------------------- normal forms below the highest corner

def ds_key(e):
    """Sort key for Singular's ds: x^e > x^f iff key(e) < key(f) (lower degree first; equal degree: the
    last nonzero entry of e - f is negative)."""
    return (sum(e), tuple(reversed(e)))


# entries of the vectors gathered at once by LocalNF.nf_monomials and nf_monomials_free (memory per chunk); the
# terms of one monomial are never split across chunks.  The tests lower them to cross many chunk boundaries.
_NF_CHUNK = 4_000_000
_NF_FREE_CHUNK = 2_000_000
# The parameter's own axis {x_b = 0, b != a} on V(I) (set by ps_route, inherited by forked workers): when it
# lies on the curve with length m there (possibly non-reduced), every x_b is nilpotent on its block of A_K, so
# W = Y^m W_t and g_b = Y^m g_t exactly (the block adds nothing to the traces tr(x_b l^k)).  With
# _STRIP_AXIS = m, rur_mod_p returns W_t and g_t, the RUR of the other mu - m points, and step 4 counts against
# e - m.  5D seed 6: the x4-axis has length 25 in the route's 4 equations, of their 75 points, and made every
# discriminant vanish.
_STRIP_AXIS = 0


def _mu_of(B0) -> int:
    return len(B0) - _STRIP_AXIS


def strip_axis_factor(w, g, m: int):
    """(W / Y^m, g / Y^m).  ArithmeticError when Y^m does not divide W and every g_b modulo s^K (the axis
    block is smaller at this prime than m: then m is not the axis length there)."""
    def low(rows):
        return next((j for j, c in enumerate(rows) if any(int(x) for x in c)), len(rows))
    if min([low(w)] + [low(gb) for gb in g.values()]) < m:
        raise ArithmeticError("Y^%d does not divide W and g: the axis block is smaller than %d" % (m, m))
    return w[m:], {b: gb[m:] for b, gb in g.items()}


# the last structure of LocalNF.nf_monomials_free (its key: parameter, order, B0, corner, targets, supports)
_FREE_CACHE: dict = {}


class LocalNF:
    """Normal forms mod p with respect to a local standard basis G (ds) that has a highest corner HC.

    Every monomial below HC lies in the ideal and is dropped; above HC each reduction step replaces the leading
    monomial by smaller ones, and there are finitely many monomials above HC, so the reduction stops.  The
    result is congruent to the input modulo the ideal and lies in the span of the standard monomials, so it is
    the normal form."""

    def __init__(self, G: Sequence[Dict[tuple, int]], hc: tuple, p: int):
        self.p = p
        self.hckey = ds_key(hc)
        self.G = []
        for g in G:
            lm = min(g, key=ds_key)
            inv = pow(g[lm], -1, p)
            self.G.append((lm, {m: c * inv % p for m, c in g.items() if ds_key(m) <= self.hckey}))
        self.G.sort(key=lambda t: sum(t[0]))
        self._div = {}

    def below(self, e):
        return ds_key(e) > self.hckey

    def divisor(self, e):
        r = self._div.get(e, 0)
        if r == 0:
            r = None
            for lm, g in self.G:
                if all(a >= b for a, b in zip(e, lm)):
                    r = (lm, g)
                    break
            self._div[e] = r
        return r

    def nf(self, f: Dict[tuple, int]) -> Dict[tuple, int]:
        p = self.p
        f = {m: c % p for m, c in f.items() if c % p and not self.below(m)}
        heap = [(ds_key(m), m) for m in f]
        heapq.heapify(heap)
        out = {}
        while heap:
            _, m = heapq.heappop(heap)
            c = f.pop(m, 0)
            if not c:
                continue
            d = self.divisor(m)
            if d is None:
                out[m] = c
                continue
            lm, g = d
            q = tuple(a - b for a, b in zip(m, lm))
            for mg, cg in g.items():
                mm = tuple(a + b for a, b in zip(q, mg))
                if mm == m or self.below(mm):
                    continue
                old = f.get(mm)
                if old is None:
                    f[mm] = (-c * cg) % p
                    heapq.heappush(heap, (ds_key(mm), mm))
                else:
                    f[mm] = (old - c * cg) % p
        return out

    def nf_monomials(self, targets, idx: Dict[tuple, int]) -> Dict[tuple, "np.ndarray"]:
        """Normal forms of single monomials, as vectors over the standard monomials idx (monomial -> position),
        all at once: NF(m) = m for a standard m, NF(m) = -sum_{m' != lm} c' NF(q m') for m = q lm(g) (terms
        below the highest corner dropped).  Every monomial met is reduced once and its normal form reused, so
        the cost is the number of distinct monomials met times the length of g, with numpy vectors; the result
        is the same as nf() (the normal form is unique)."""
        p, N = self.p, len(idx)
        t0 = time.time()
        need, todo = {}, [m for m in targets if not self.below(m)]
        while todo:
            m = todo.pop()
            if m in need:
                continue
            if m in idx:
                need[m] = None
                continue
            d = self.divisor(m)
            if d is None:
                raise ArithmeticError("standard monomial outside the basis: %s" % (m,))
            lm, g = d
            q = tuple(a - b for a, b in zip(m, lm))
            terms = []
            for mg, cg in g.items():
                mm = tuple(a + b for a, b in zip(q, mg))
                if mm == m or self.below(mm):
                    continue
                terms.append((mm, (-cg) % p))
                if mm not in need:
                    todo.append(mm)
            need[m] = terms
        # every term q m' is smaller than m, so sorting smallest first puts each monomial after the ones its
        # normal form uses; the monomials are then done level by level (level = longest chain of reductions
        # below it), each level as one vectorized gather-and-sum
        t1 = time.time()
        order = sorted(need, key=ds_key, reverse=True)
        pos = {m: i for i, m in enumerate(order)}
        V = np.zeros((len(order), N), dtype=np.int64)
        level = np.zeros(len(order), dtype=np.int64)
        rows_by_level: Dict[int, list] = {}
        for i, m in enumerate(order):
            terms = need[m]
            if terms is None:
                V[i, idx[m]] = 1
                continue
            lv = 1 + max((level[pos[mm]] for mm, _ in terms), default=0)
            level[i] = lv
            rows_by_level.setdefault(int(lv), []).append(i)
        chunk = max(1, _NF_CHUNK // max(N, 1))
        for lv in sorted(rows_by_level):
            rows = rows_by_level[lv]
            r_, c_, k_ = [], [], []
            for i in rows:
                for mm, c in need[order[i]]:
                    r_.append(i)
                    c_.append(pos[mm])
                    k_.append(c)
            r_ = np.array(r_, dtype=np.int64)
            c_ = np.array(c_, dtype=np.int64)
            k_ = np.array(k_, dtype=np.int64)
            s0 = 0
            while s0 < len(r_):
                s1 = s0 + chunk
                while s1 < len(r_) and r_[s1] == r_[s1 - 1]:
                    s1 += 1                                 # keep the terms of one monomial together
                rr, cc, kk = r_[s0:s1], c_[s0:s1], k_[s0:s1]
                s0 = s1                                     # the next chunk starts where this one ended
                prod = (kk[:, None] * V[cc]) % p
                starts = np.flatnonzero(np.r_[True, rr[1:] != rr[:-1]])
                V[rr[starts]] = np.add.reduceat(prod, starts, axis=0) % p
        self.last_stats = {"monomials": len(order), "levels": len(rows_by_level),
                           "terms": sum(len(t) for t in need.values() if t), "closure_s": t1 - t0,
                           "solve_s": time.time() - t1}
        zero = np.zeros(N, dtype=np.int64)
        return {m: (V[pos[m]] if m in pos else zero) for m in targets}

    def _free_structure(self, targets, a: int, b0pos, K: int):
        """The closure of nf_monomials_free and its ordering into levels: which monomials are reduced, by which
        terms, in which order.  It depends only on the supports of the basis elements (not on their
        coefficients), so it is the same for every prime with the same standard basis shape; the last one is
        kept (_FREE_CACHE) and each term records the position of its coefficient (in self.G, each element's
        monomials sorted) in place of the coefficient."""
        from array import array
        gterms = {}
        off = 0
        for lm, g in self.G:
            gterms[id(g)] = [(mg, off + i) for i, mg in enumerate(sorted(g))]
            off += len(g)
        ids: Dict[tuple, int] = {}
        mons: List[tuple] = []
        std = array("b")
        own, tv, tt, gs = array("i"), array("i"), array("h"), array("i")   # compact: 14 bytes a term
        todo = []

        def getid(u):
            i = ids.get(u)
            if i is None:
                i = len(mons)
                ids[u] = i
                mons.append(u)
                std.append(1 if u in b0pos else 0)
                if u not in b0pos:
                    todo.append(i)
            return i

        for m in targets:
            if not self.below(m) and m[a] < K:
                u = list(m)
                u[a] = 0
                getid(tuple(u))
        while todo:
            i = todo.pop()
            u = mons[i]
            d = self.divisor(u)
            if d is None:
                raise ArithmeticError("standard monomial outside the product basis: %s" % (u,))
            lm, g = d
            q = tuple(x - y for x, y in zip(u, lm))
            for mg, src in gterms[id(g)]:
                mm = tuple(x + y for x, y in zip(q, mg))
                if mm == u or self.below(mm):
                    continue
                t = mm[a]
                if t >= K:
                    continue
                if t:
                    mm = mm[:a] + (0,) + mm[a + 1:]
                j = getid(mm)
                own.append(i)
                tv.append(j)
                tt.append(t)
                gs.append(src)                              # which coefficient of which basis element
        self._div.clear()
        nm = len(mons)
        order = sorted(range(nm), key=lambda i: ds_key(mons[i]), reverse=True)    # smallest monomials first
        if nm >= 1 << 31 or K >= 1 << 15:
            raise ValueError("too many monomials for the compact arrays")
        pos = np.empty(nm, dtype=np.int32)
        pos[np.array(order, dtype=np.int64)] = np.arange(nm, dtype=np.int32)
        del order
        # the term arrays are the bulk of the memory (seed 1 of the 5D germs: 18 million terms at K = 36), so
        # they are kept in 32- and 16-bit integers and each copy is dropped as soon as it has been used
        nterms = len(own)
        own = np.frombuffer(own, dtype=np.int32)
        tv = np.frombuffer(tv, dtype=np.int32)
        tt = np.frombuffer(tt, dtype=np.int16)
        gsrc = np.frombuffer(gs, dtype=np.int32)
        R_own, R_v = pos[own], pos[tv]
        del own, tv
        if len(R_own) and np.any((tt == 0) & (R_v >= R_own)):
            raise ArithmeticError("reduction does not decrease the monomial")
        # level of a monomial: 1 + the largest level among its t' = 0 terms (standard monomials: 0), by rank
        srt = np.argsort(R_own, kind="stable")
        R_own_s, R_v_s, tt_s, gs_s = R_own[srt], R_v[srt], tt[srt], gsrc[srt]
        del R_own, R_v, tt, gsrc, srt
        starts = np.searchsorted(R_own_s, np.arange(nm + 1))
        level = np.zeros(nm, dtype=np.int64)
        stdr = np.zeros(nm, dtype=bool)
        stdr[pos[np.flatnonzero(np.frombuffer(std, dtype=np.int8))]] = True
        for r in range(nm):
            if stdr[r]:
                continue
            s0, s1 = starts[r], starts[r + 1]
            zv = R_v_s[s0:s1][tt_s[s0:s1] == 0]
            level[r] = 1 + (int(level[zv].max()) if len(zv) else 0)
        del starts
        lev_t = level[R_own_s].astype(np.int32)
        order_t = np.argsort(lev_t, kind="stable")     # by level, and by rank within a level (already sorted)
        R_own_s, R_v_s, tt_s, gs_s, lev_t = R_own_s[order_t], R_v_s[order_t], tt_s[order_t], gs_s[order_t], lev_t[order_t]
        del order_t
        lv_starts = np.flatnonzero(np.r_[True, lev_t[1:] != lev_t[:-1]]) if len(lev_t) else np.array([], dtype=np.int64)
        lv_bounds = list(lv_starts) + [len(lev_t)]
        packed = [(R_own_s[x:y], R_v_s[x:y], tt_s[x:y], gs_s[x:y]) for x, y in zip(lv_bounds[:-1], lv_bounds[1:])]
        return {"ids": ids, "mons": mons, "std": np.frombuffer(std, dtype=np.int8).copy(), "pos": pos, "nm": nm,
                "nterms": nterms, "packed": packed}

    def nf_monomials_free(self, targets, idx: Dict[tuple, int], a: int, B0, K: int) -> Dict[tuple, "np.ndarray"]:
        """nf_monomials when the standard monomials are x_a^k m_j (k < K, m_j in B0; the product basis), so that
        NF(x_a^t u) = s^t NF(u) (A_K is a module over F_p[x_a] = F_p[s]/s^K).  Only the x_a-free monomials u are
        reduced, with NF(u) kept as a K x mu array (one row per power of s): NF(u) = -sum c' s^t' NF(u'), where
        q m' = x_a^t' u'.  The terms with t' = 0 are smaller than u, so each power of s is solved by one sweep in
        increasing order, using the lower powers for t' > 0.  About K times less work than nf_monomials.
        The reduction terms are kept in flat integer arrays (not Python tuples): 5D case 17 at K = 44 has tens of
        millions of them, which as tuples took about 5 GB per worker."""
        p, mu = self.p, len(B0)
        t0 = time.time()
        b0pos = {m: j for j, m in enumerate(B0)}
        coef = np.array([g[m] for lm, g in self.G for m in sorted(g)], dtype=np.int64)
        key = (a, K, tuple(B0), self.hckey, tuple(targets), tuple((lm, tuple(sorted(g))) for lm, g in self.G))
        cached = _FREE_CACHE.get("key") == key
        if cached:
            S = _FREE_CACHE["struct"]
        else:
            _FREE_CACHE.clear()                             # free the old structure before building the new one
            S = self._free_structure(targets, a, b0pos, K)
            _FREE_CACHE.update(key=key, struct=S)
        t1 = time.time()
        ids, mons, pos, nm, nterms = S["ids"], S["mons"], S["pos"], S["nm"], S["nterms"]
        V = np.zeros((nm, K, mu), dtype=np.int32)       # entries < p < 2^28
        for i in np.flatnonzero(S["std"]):
            V[pos[i], 0, b0pos[mons[i]]] = 1
        packed = [(rr, cc, ttl, ((-coef[gs]) % p).astype(np.int32)) for rr, cc, ttl, gs in S["packed"]]
        chunk = max(1, _NF_FREE_CHUNK // max(mu, 1))
        for k in range(K):
            for rr, cc, ttl, kk in packed:
                ok = ttl <= k
                if not ok.all():
                    rr, cc, ttl, kk = rr[ok], cc[ok], ttl[ok], kk[ok]
                if not len(rr):
                    continue
                s0 = 0
                while s0 < len(rr):
                    s1 = min(len(rr), s0 + chunk)
                    while s1 < len(rr) and rr[s1] == rr[s1 - 1]:
                        s1 += 1                             # keep the terms of one monomial together
                    r2, c2, t2, k2 = rr[s0:s1], cc[s0:s1], ttl[s0:s1], kk[s0:s1]
                    s0 = s1                                 # the next chunk starts where this one ended
                    prod = (k2[:, None] * V[c2, k - t2].astype(np.int64)) % p
                    st = np.flatnonzero(np.r_[True, r2[1:] != r2[:-1]])
                    V[r2[st], k] = np.add.reduceat(prod, st, axis=0) % p
        self.last_stats = {"monomials": nm, "levels": len(packed), "terms": nterms, "closure_s": t1 - t0,
                           "solve_s": time.time() - t1, "route": "x_a-free", "structure_cached": cached}
        N = len(idx)
        col = np.zeros((K, mu), dtype=np.int64)
        for j, m in enumerate(B0):
            for k in range(K):
                e = list(m)
                e[a] += k
                col[k, j] = idx[tuple(e)]
        out = {}
        for m in targets:
            vec = np.zeros(N, dtype=np.int64)
            if not self.below(m) and m[a] < K:
                t = m[a]
                u = m[:a] + (0,) + m[a + 1:]
                vec[col[t:].ravel()] = V[pos[ids[u]], :K - t].ravel().astype(np.int64)
            out[m] = vec
        return out


# ------------------------------------------------------------------- linear algebra over F_p[s]/(s^K)

def matmul_mod(A, B, p):
    """A B mod p for int64 arrays with entries < 2^28 (A split in 14-bit halves: no overflow)."""
    lo = A & 0x3FFF
    hi = A >> 14
    return ((hi.dot(B) % p) * (1 << 14) + lo.dot(B)) % p


def inv_mod(A, p):
    n = A.shape[0]
    M = np.concatenate([A % p, np.eye(n, dtype=np.int64)], axis=1)
    for c in range(n):
        nzr = np.nonzero(M[c:, c])[0]
        if len(nzr) == 0:
            raise ArithmeticError("singular matrix mod p")
        piv = c + nzr[0]
        if piv != c:
            M[[c, piv]] = M[[piv, c]]
        M[c] = M[c] * pow(int(M[c, c]), -1, p) % p
        col = M[:, c].copy()
        col[c] = 0
        nz = np.nonzero(col)[0]
        if len(nz):
            M[nz] = (M[nz] - (col[nz, None] * M[c][None, :]) % p) % p
    return M[:, n:]


def matmul_trunc(A, B, p):
    """Product of matrices over F_p[s]/(s^K), arrays of shape (rows, cols, K)."""
    K = A.shape[2]
    R = np.zeros((A.shape[0], B.shape[1], K), dtype=np.int64)
    for d in range(K):
        Ad = A[:, :, d]
        if not Ad.any():
            continue
        R[:, :, d:] = (R[:, :, d:] + np.einsum('il,ljk->ijk', Ad, B[:, :, :K - d]) % p) % p
    return R


def trace_prod(A, B, p):
    K = A.shape[2]
    out = np.zeros(K, dtype=np.int64)
    for d in range(K):
        Ad = A[:, :, d]
        if not Ad.any():
            continue
        out[d:] = (out[d:] + np.einsum('il,lik->k', Ad, B[:, :, :K - d]) % p) % p
    return out


def _pmul(a, b, p, K):
    return [int(x) % p for x in np.convolve(np.array(a, dtype=object), np.array(b, dtype=object))[:K]]


_DUMP = r'''proc dumppoly(poly f) { poly g=f; string s=""; while(g!=0){ s=s+string(leadcoef(g))+":"+string(leadexp(g))+";"; g=g-lead(g);} return(s); }
'''


def local_matrices(gens: str, a: int, K: int, p: int, n: int = 4, lam=None, timeout: float = 1800,
                   order=None, product_only: bool = False):
    """Multiplication matrices of x_b (b != a) on A_K = O/(I + y^K) over F_p[s]/(s^K), y = sum lam_i x_i
    (lam = None: y = x_a).  gens: Singular string of the generators of I in x1..xn.  Returns (mats, B0, info),
    mats[b] of shape (mu, mu, K) with mats[b][i, j, k] the coefficient of s^k m_i in x_b m_j.

    order: the ring's variables, as a permutation of range(n) (None: x1..xn).  When the standard monomials of
    I + y^K in x1..xn are not the product basis {x_a^k m_j} (the slow path below: the normal forms of every
    monomial met, as dense vectors), the computation is redone with x_a as the last variable, where ds puts
    the powers of x_a last among the monomials of one degree and the basis is often a product (5D seed 0:
    352 of 384 standard monomials outside the product at K = 24 in x1..x5, none with x1 last; the slow path
    took 7 GB and 457 s there).  product_only: None unless the basis is a product.  The matrices and B0 are returned in x1..xn either way: the same module up to
    the choice of basis B0, so W = det(Y - M_l) and everything computed from it is unchanged."""
    xs = ["x%d" % (i + 1) for i in range(n)]
    perm = list(range(n)) if order is None else list(order)
    if sorted(perm) != list(range(n)):
        raise ValueError("order must be a permutation of range(n)")
    if perm != list(range(n)):
        # work in the ring's own coordinates (position r holds x_{perm[r]}), then map back
        ra = perm.index(a)
        rlam = None if lam is None else [lam[perm[r]] for r in range(n)]
        names = [xs[i] for i in perm]
        r = _local_matrices_in(gens, ra, K, p, n, rlam, timeout, names, product_only)
        if r is None:
            return None
        mats_r, B0_r, info = r
        back = lambda e: tuple(e[perm.index(i)] for i in range(n))
        mats = {perm[rb]: M for rb, M in mats_r.items()}
        info = dict(info, order=perm)
        return mats, [back(e) for e in B0_r], info
    if order is None and a != n - 1:
        # the product basis in x1..xn first, then with x_a last, then the slow path in x1..xn (the bases are
        # read before any normal form is computed, so the first two tries cost one Singular call each)
        r = _local_matrices_in(gens, a, K, p, n, lam, timeout, xs, True)
        if r is None:
            r = local_matrices(gens, a, K, p, n=n, lam=lam, timeout=timeout,
                               order=[i for i in range(n) if i != a] + [a], product_only=True)
        if r is not None:
            return r
    return _local_matrices_in(gens, a, K, p, n, lam, timeout, xs, product_only)


def _local_matrices_in(gens, a, K, p, n, lam, timeout, xs, product_only=False):
    """local_matrices with the ring's variables named xs in that order (a and lam in the ring's positions).
    product_only: return None, before any normal form, when the basis is not the product basis."""
    others = [b for b in range(n) if b != a]
    sub = ""
    if lam is not None:
        if lam[a] != 1:
            raise ValueError("lam[a] must be 1")
        imgs = list(xs)
        imgs[a] = xs[a] + "".join("%+d*%s" % (-lam[i], xs[i]) for i in range(n) if i != a and lam[i])
        sub = "map phi=r," + ",".join(imgs) + "; I=phi(I); "
    sc = _DUMP + ("ring r=%d,(%s),ds; ideal I=%s; %sideal B0=kbase(std(I+%s)); ideal J=std(I+%s^%d); "
                  "ideal B=kbase(J);\n" % (p, ",".join(xs), gens, sub, xs[a], xs[a], K))
    sc += 'print("VDIM "+string(vdim(J))); poly HC=highcorner(J); print("HC "+string(leadexp(HC))); int i;\n'
    sc += 'for(i=1;i<=size(B0);i++){ print("B0 "+string(leadexp(B0[i]))); }\n'
    sc += 'for(i=1;i<=size(B);i++){ print("B "+string(leadexp(B[i]))); }\n'
    sc += 'for(i=1;i<=size(J);i++){ print("G "+dumppoly(J[i])); }\n'
    t0 = time.time()
    out = run_singular(sc, timeout)
    ts = time.time() - t0
    B0, B, G, vdim, hc = [], [], [], None, None

    def terms(body):
        d = {}
        for tt in body.split(";"):
            if tt:
                c, e = tt.split(":")
                d[tuple(int(x) for x in e.split(","))] = int(c) % p
        return d

    for ln in out.split("\n"):
        if ln.startswith("VDIM"):
            vdim = int(ln.split()[1])
        elif ln.startswith("HC "):
            hc = tuple(int(x) for x in ln[3:].split(","))
        elif ln.startswith("B0 "):
            B0.append(tuple(int(x) for x in ln[3:].split(",")))
        elif ln.startswith("B "):
            B.append(tuple(int(x) for x in ln[2:].split(",")))
        elif ln.startswith("G "):
            G.append(terms(ln[2:]))
    mu, N = len(B0), len(B)
    if vdim is None or hc is None:
        raise SingularError("no local standard basis: %s" % out[-1000:])
    if vdim != mu * K or N != vdim:
        raise ValueError("A_K is not free of rank %d over the parameter (vdim %s): embedded point or "
                         "parameter not finite" % (mu, vdim))
    L = LocalNF(G, hc, p)
    idx = {e: i for i, e in enumerate(B)}

    def vec(d):
        v = np.zeros(N, dtype=np.int64)
        for e, c in d.items():
            if e not in idx:
                raise ArithmeticError("normal form outside the monomial basis: %s" % (e,))
            v[idx[e]] = c
        return v

    def shift(e, b, k=1):
        e = list(e)
        e[b] += k
        return tuple(e)

    t0 = time.time()
    product = all(shift(m, a, k) in idx for m in B0 for k in range(K))
    if product_only and not product:
        return None
    targets = [shift(m, b) for m in B0 for b in others]
    if not product:
        targets += [shift(e, a) for e in B]
    NF = L.nf_monomials_free(targets, idx, a, B0, K) if product else L.nf_monomials(targets, idx)
    Tinv = None
    if not product:
        S = np.zeros((N, N), dtype=np.int64)
        for i, e in enumerate(B):
            S[:, i] = NF[shift(e, a)]
        T = np.zeros((N, N), dtype=np.int64)
        for j, m in enumerate(B0):
            v = np.zeros(N, dtype=np.int64)
            v[idx[m]] = 1
            for k in range(K):
                T[:, k * mu + j] = v
                v = matmul_mod(S, v[:, None], p)[:, 0]
        Tinv = inv_mod(T, p)
    mats = {}
    for b in others:
        V = np.zeros((N, mu), dtype=np.int64)
        for j, m in enumerate(B0):
            V[:, j] = NF[shift(m, b)]
        if Tinv is None:
            Mb = np.zeros((mu, mu, K), dtype=np.int64)
            for j, m in enumerate(B0):
                for k in range(K):
                    Mb[j, :, k] = V[idx[shift(m, a, k)], :]
            mats[b] = Mb
        else:
            W = matmul_mod(Tinv, V, p)
            mats[b] = np.transpose(W.reshape(K, mu, mu), (1, 2, 0)).copy()
    bs = sorted(mats)
    for i in range(len(bs)):
        for j in range(i + 1, len(bs)):
            if not np.array_equal(matmul_trunc(mats[bs[i]], mats[bs[j]], p),
                                  matmul_trunc(mats[bs[j]], mats[bs[i]], p)):
                raise ArithmeticError("multiplication matrices do not commute")
    return mats, B0, {"singular_s": ts, "nf_s": time.time() - t0, "product_basis": product, "N": N}


def rur_mod_p(mats, ell: Dict[int, int], p: int):
    """W = det(Y - M_l) and the numerators g_b (x_b = g_b(l) / W_Y(l) on the fibre), over F_p[s]/(s^K).
    Returns (w, g): w[j] the coefficient list (length K) of Y^j, g[b][j] likewise."""
    b0 = next(iter(mats))
    mu, _, K = mats[b0].shape
    Ml = np.zeros_like(mats[b0])
    for b, c in ell.items():
        Ml = (Ml + int(c) % p * mats[b]) % p
    P = np.zeros_like(Ml)
    for i in range(mu):
        P[i, i, 0] = 1
    trl, trb = [], {b: [] for b in mats}
    for j in range(mu + 1):
        trl.append([int(x) for x in np.trace(P, axis1=0, axis2=1) % p])
        if j < mu:
            for b in mats:
                trb[b].append([int(x) for x in trace_prod(mats[b], P, p)])
            P = matmul_trunc(P, Ml, p)
    e = [[1] + [0] * (K - 1)]
    for k in range(1, mu + 1):
        acc = [0] * K
        for i in range(1, k + 1):
            t = _pmul(e[k - i], trl[i], p, K)
            sg = 1 if i % 2 else -1
            acc = [(x + sg * y) % p for x, y in zip(acc, t)]
        inv = pow(k, -1, p)
        e.append([x * inv % p for x in acc])
    w = [None] * (mu + 1)
    for k in range(mu + 1):
        w[mu - k] = [(x if k % 2 == 0 else -x) % p for x in e[k]]
    g = {}
    for b in mats:
        gb = [[0] * K for _ in range(mu)]
        for k in range(1, mu + 1):
            for j in range(k):
                t = _pmul(w[k], trb[b][j], p, K)
                gb[k - 1 - j] = [(x + y) % p for x, y in zip(gb[k - 1 - j], t)]
        g[b] = gb
    if _STRIP_AXIS:
        w, g = strip_axis_factor(w, g, _STRIP_AXIS)
    return w, g


# ------------------------------------------------------------------- reconstruction over Q

def ratrec(u: int, m: int) -> Optional[Fraction]:
    u %= m
    if u == 0:
        return Fraction(0)
    bound = math.isqrt(m // 2)
    r0, r1, s0, s1 = m, u, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > bound or math.gcd(r1, abs(s1)) != 1:
        return None
    return Fraction(r1, s1)


def primes_below(N: int, count: int) -> List[int]:
    out, x = [], N
    while len(out) < count:
        x -= 1
        if x % 2 and all(x % q for q in range(3, math.isqrt(x) + 1, 2)):
            out.append(x)
    return out


_PRIME_CACHE: Dict[tuple, tuple] = {}         # (gens, a, K, p, lam, ell, n) -> _one_prime's result


def _cached_map(pool, args_list):
    """pool.map(_one_prime, ...) through _PRIME_CACHE: the modular route and weierstrass_data use the same
    primes, so W and g modulo p computed by one are not computed again by the other (case 17: the modular route
    stops at a fractional Newton slope after its first batch, and the exact route then needs those primes)."""
    def key(t):
        gens, a, K, p, lam, ell, n = t
        return (gens, a, K, p, tuple(lam) if lam is not None else None, tuple(sorted(ell.items())), n, _STRIP_AXIS)
    todo = [t for t in args_list if key(t) not in _PRIME_CACHE]
    for t, r in zip(todo, pool.map(_one_prime, todo) if todo else []):
        _PRIME_CACHE[key(t)] = r
    out = [_PRIME_CACHE[key(t)] for t in args_list]
    if len(_PRIME_CACHE) > 4000:
        _PRIME_CACHE.clear()
    return out


def _one_prime(args):
    gens, a, K, p, lam, ell, n = args
    t0 = time.time()
    mats, B0, info = local_matrices(gens, a, K, p, n=n, lam=lam)
    w, g = rur_mod_p(mats, ell, p)
    flat = [x for c in w for x in c] + [x for b in sorted(g) for c in g[b] for x in c]
    return p, B0, flat, sorted(g), time.time() - t0


def weierstrass_data(gens: str, a: int, K: int, ell: Dict[int, int], lam=None, n: int = 4, procs: int = 4,
                     max_primes: int = 240, scale=None, log=None) -> dict:
    """W and g_b over Q (mod s^K) by CRT + rational reconstruction over primes below 2^28 (several primes in
    parallel).  scale = (D, m, n): reconstruct coefficient (j, k) times D^(m k + n j - n mu) (then undone)."""
    from multiprocessing import Pool
    P = primes_below(1 << 28, max_primes)
    acc, mod, prev, B0, bs, done, skipped = None, 1, None, None, None, 0, 0
    t0 = time.time()
    with Pool(procs) as pool:
        for start in range(0, len(P), procs):
            batch = P[start:start + procs]
            for p, B0p, flat, bsp, dt in _cached_map(pool, [(gens, a, K, q, lam, ell, n) for q in batch]):
                if B0 is None:
                    B0, bs = B0p, bsp
                elif B0p != B0:
                    skipped += 1
                    continue                       # another fibre basis modulo this prime: skipped
                if acc is None:
                    acc, mod = flat, p
                else:
                    acc = [r + mod * ((x - r) * pow(mod, -1, p) % p) for r, x in zip(acc, flat)]
                    mod *= p
                done += 1
            mu = _mu_of(B0)
            if scale:
                D, m, nn = scale
                ex = [m * k + nn * j - nn * mu for j in range(mu + 1) for k in range(K)]
                ex += [m * k + nn * j - nn * mu for _ in bs for j in range(mu) for k in range(K)]
                rec = []
                for x, e in zip(acc, ex):
                    r = ratrec(x * pow(D, e, mod) % mod, mod)
                    rec.append(None if r is None else r / Fraction(D) ** e)
            else:
                rec = [ratrec(x, mod) for x in acc]
            ok = all(r is not None for r in rec)
            if log:
                log("%d primes (%d bits), %.0fs: %s" % (done, mod.bit_length(), time.time() - t0,
                                                        "reconstructed" if ok else "not yet"))
            if ok and rec == prev:
                W = [rec[i * K:(i + 1) * K] for i in range(mu + 1)]
                off, g = (mu + 1) * K, {}
                for b in bs:
                    g[b] = [rec[off + i * K: off + (i + 1) * K] for i in range(mu)]
                    off += mu * K
                # self-checks (discovery, not proofs): the reconstruction from the earlier primes already gave
                # these values, so it agrees with W and g modulo the last batch's primes, which it did not use;
                # and dim F_p[[x]]/(I + y) = mu at every prime used, each an upper bound for the dimension over
                # Q, hence for the number of branches counted by their order of y (completeness_check)
                return {"a": a, "K": K, "ell": ell, "lam": lam, "W": W, "g": g, "B0": B0, "mu": mu,
                        "primes": done, "seconds": time.time() - t0,
                        "self_check": {"fresh_primes_agreeing": len(batch), "local_degree_bound": mu,
                                       "primes_with_that_degree": done, "primes_skipped": skipped}}
            prev = rec if ok else None
    raise ArithmeticError("no stable reconstruction with %d primes" % len(P))


# ------------------------------------------------------------------- Puiseux expansions (Singular)

def _bivar(rows, xv="x", yv="y"):
    t = []
    for k, row in enumerate(rows):
        for i, c in enumerate(row):
            c = Fraction(c)
            if c:
                t.append("(%s)*%s^%d*%s^%d" % (c, xv, i, yv, k))
    return "+".join(t) if t else "0"


_PUISEUX_PROCS = r'''
proc sdiv(poly G, poly D, int N)
{
  int v=0; while(jet(D,v)==0){ v++; if(v>N){ return(list(-1)); } }
  if(G==0){ return(list(v, poly(0))); }
  int vg=0; while(jet(G,vg)==0){ vg++; }
  if(vg<v){ return(list(-2)); }
  poly G1=G/(x^v); poly U=D/(x^v); number u0=leadcoef(jet(U,0)); poly Inv=1/u0; int it;
  for(it=1;it<=N;it=it*2){ Inv=jet(Inv*(2-U*Inv),N); }
  Inv=jet(Inv*(2-U*Inv),N);
  return(list(v, jet(G1*Inv,N-1)));
}
proc dumpser(poly f)
{ int k; string s=""; matrix C=coeffs(f,x); for(k=1;k<=nrows(C);k++){ if(C[k,1]!=0){ s=s+string(k-1)+"="+string(C[k,1])+";"; } } return(s); }
proc doexp(poly phi, int fr, int K, list gs, poly W)
{
  // orders and precisions in tau (x = tau^fr): W is known mod s^K = tau^(K fr)
  int N=K*fr;
  poly Wy=diff(W,y); poly D=jet(subst(subst(Wy,x,x^fr),y,phi),N+80);
  poly Wv=subst(subst(W,x,x^fr),y,phi);
  int vw=0; while(jet(Wv,vw)==0 && vw<=N+200){ vw++; }
  print("EXP fr="+string(fr)+" resid_order="+string(vw)+" minpoly="+string(minpoly));
  print("PHI "+dumpser(phi));
  int b; list q;
  for(b=1;b<=size(gs);b++){ q=sdiv(jet(subst(subst(gs[b],x,x^fr),y,phi),N+80), D, N);
     if(q[1]<0){ print("COORD "+string(b)+" FAIL "+string(q[1])); } else { print("COORD "+string(b)+" v="+string(q[1])+" "+dumpser(q[2])); } }
}
'''


def puiseux_branches(data: dict, sigma: int = 1, maxdeg: Optional[int] = None, timeout: float = 7200):
    """Puiseux expansions at 0 of W(sigma s, Y) and the coordinates x_b along each (see the module doc)."""
    W, g, K = data["W"], data["g"], data["K"]
    bs = sorted(g)
    maxdeg = maxdeg or K
    sc = 'LIB "puiseuxexpansions.lib"; short=0;\nring R=0,(x,y),dp;\n'
    sc += "poly W=%s;\n" % _bivar(W)
    if sigma == -1:
        sc += "W=subst(W,x,-x);\n"
    for j, b in enumerate(bs):
        sc += "poly g%d=%s;\n" % (j, _bivar(g[b]))
        if sigma == -1:
            sc += "g%d=subst(g%d,x,-x);\n" % (j, j)
    sc += _PUISEUX_PROCS
    gl = ",".join("g%d" % j for j in range(len(bs)))
    hl = ",".join("h%d" % j for j in range(len(bs)))
    sc += 'list p=puiseux(W,%d,1); int n=size(p); int i; int j; print("NEXP "+string(n));\n' % maxdeg
    sc += ('for(i=1;i<=n;i++){ if(typeof(p[i])=="list"){ doexp(p[i][1], p[i][2], %d, list(%s), W); } '
           'else { def SS=p[i]; setring SS; %s poly WW=imap(R,W); for(j=1;j<=size(PE);j++){ '
           'doexp(PE[j][1], PE[j][2], %d, list(%s), WW); } setring R; kill SS; } }\n'
           % (K, gl, " ".join("poly h%d=imap(R,g%d);" % (j, j) for j in range(len(bs))), K, hl))
    out = run_singular(sc, timeout)
    if "NEXP" not in out:
        raise SingularError(out[-2000:])
    res, cur = [], None
    for ln in out.split("\n"):
        if ln.startswith("EXP "):
            d = dict(kv.split("=", 1) for kv in ln[4:].split(" "))
            cur = {"fr": int(d["fr"]), "resid_order": int(d["resid_order"]), "minpoly": d["minpoly"],
                   "sigma": sigma, "coords": {}, "maxdeg": maxdeg}
            res.append(cur)
        elif ln.startswith("PHI "):
            cur["phi"] = _parse_ser(ln[4:])
        elif ln.startswith("COORD "):
            parts = ln.split(" ", 3)
            b = bs[int(parts[1]) - 1]
            cur["coords"][b] = None if parts[2] == "FAIL" else \
                {"v": int(parts[2][2:]), "ser": _parse_ser(parts[3] if len(parts) > 3 else "")}
    return res


def _parse_ser(s):
    out = {}
    for t in s.split(";"):
        if t:
            k, c = t.split("=", 1)
            out[int(k)] = c
    return out


# ------------------------------------------------------------------- number fields (for step 4 of the method)

def parse_nf(s: str) -> Dict[int, Fraction]:
    """Singular's '(-64/891*@a^3+1/2)' -> {power: coefficient}."""
    s = s.strip().replace(" ", "")
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1]
    out = {}
    for m in re.finditer(r'([+-]?)([0-9/]*)\*?(@a(\^([0-9]+))?)?', s):
        sign, num, var, _, pw = m.groups()
        if not num and not var:
            continue
        c = Fraction(num) if num else Fraction(1)
        if sign == '-':
            c = -c
        k = (int(pw) if pw else 1) if var else 0
        out[k] = out.get(k, 0) + c
    return out


def minpoly_list(s: str) -> Optional[List[Fraction]]:
    if s.strip() in ("0", ""):
        return None
    d = parse_nf(s)
    return [d.get(k, Fraction(0)) for k in range(max(d) + 1)]


class NumberField:
    """Q[w]/(mod) (mod irreducible, lowest degree first); elements: tuples of d Fractions."""

    def __init__(self, mod: Optional[Sequence[Fraction]]):
        if mod is None:
            mod = [Fraction(0), Fraction(1)]
        lc = Fraction(mod[-1])
        self.mod = [Fraction(c) / lc for c in mod]
        self.d = len(self.mod) - 1
        self.zero = tuple([Fraction(0)] * self.d)
        self.one = tuple([Fraction(1)] + [Fraction(0)] * (self.d - 1))

    def elt(self, coeffs: Dict[int, Fraction]):
        return self._red([coeffs.get(k, Fraction(0)) for k in range(max(list(coeffs) + [0]) + 1)])

    def _red(self, c):
        c = list(c) + [Fraction(0)] * max(0, self.d - len(c))
        for k in range(len(c) - 1, self.d - 1, -1):
            t = c[k]
            if t:
                for i in range(self.d + 1):
                    c[k - self.d + i] -= t * self.mod[i]
        return tuple(c[:self.d])

    def add(self, x, y):
        return tuple(a + b for a, b in zip(x, y))

    def sub(self, x, y):
        return tuple(a - b for a, b in zip(x, y))

    def neg(self, x):
        return tuple(-a for a in x)

    def scal(self, q, x):
        return tuple(q * a for a in x)

    def is_zero(self, x):
        return not any(x)

    def mul(self, x, y):
        if not any(x) or not any(y):
            return self.zero
        c = [Fraction(0)] * (2 * self.d - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    if b:
                        c[i + j] += a * b
        return self._red(c)

    def inv(self, x):
        # extended Euclid in Q[w]: u x + v mod = 1
        def trim(p):
            p = list(p)
            while p and p[-1] == 0:
                p.pop()
            return p

        def divmod_(a, b):
            a = list(a)
            q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
            while len(a) >= len(b) and a:
                f = a[-1] / b[-1]
                k = len(a) - len(b)
                q[k] = f
                for i, c in enumerate(b):
                    a[k + i] -= f * c
                a = trim(a)
            return trim(q), a

        def pmul(a, b):
            if not a or not b:
                return []
            c = [Fraction(0)] * (len(a) + len(b) - 1)
            for i, u in enumerate(a):
                for j, v in enumerate(b):
                    c[i + j] += u * v
            return trim(c)

        def psub(a, b):
            n = max(len(a), len(b))
            return trim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])

        r0, r1 = trim(self.mod), trim(x)
        s0, s1 = [], [Fraction(1)]
        while r1:
            q, r = divmod_(r0, r1)
            r0, r1 = r1, r
            s0, s1 = s1, psub(s0, pmul(q, s1))
        if len(r0) != 1:
            raise ZeroDivisionError("not invertible (modulus not irreducible?)")
        return self._red([c / r0[0] for c in s0])

    def div(self, x, y):
        return self.mul(x, self.inv(y))


class _Ser:
    def __init__(self, K: NumberField, P: int):
        self.K, self.P = K, P

    def mul(self, a, b):
        K, P = self.K, self.P
        out = [K.zero] * P
        for i, x in enumerate(a[:P]):
            if K.is_zero(x):
                continue
            for j, y in enumerate(b[:P - i]):
                if not K.is_zero(y):
                    out[i + j] = K.add(out[i + j], K.mul(x, y))
        return out

    def mul_q(self, r, b):
        """r * b for a series r with rational coefficients: d times cheaper than mul."""
        K, P = self.K, self.P
        d = K.d
        acc = [[Fraction(0)] * d for _ in range(P)]
        for i, x in enumerate(r[:P]):
            if not x:
                continue
            for j, y in enumerate(b[:P - i]):
                row = acc[i + j]
                for t, c in enumerate(y):
                    if c:
                        row[t] += x * c
        return [tuple(row) for row in acc]

    def inv(self, a):
        K, P = self.K, self.P
        a0 = K.inv(a[0])
        out = [K.zero] * P
        out[0] = a0
        for n in range(1, P):
            acc = K.zero
            for k in range(1, n + 1):
                if not K.is_zero(a[k]) and not K.is_zero(out[n - k]):
                    acc = K.add(acc, K.mul(a[k], out[n - k]))
            out[n] = K.neg(K.mul(acc, a0))
        return out

    def powers(self, a, m):
        """[1, a, a^2, ..., a^m]."""
        out = [[self.K.one] + [self.K.zero] * (self.P - 1)]
        for _ in range(m):
            out.append(self.mul(out[-1], a))
        return out

    def poly_at(self, rows, pw):
        """sum_j rows[j](s) * a^j with rational series rows[j], from pw = powers(a, len(rows) - 1)."""
        K, P = self.K, self.P
        acc = [K.zero] * P
        for r, p in zip(rows, pw):
            if any(r[:P]):
                t = self.mul_q(r, p)
                acc = [K.add(u, w) for u, w in zip(acc, t)]
        return acc

    def compose(self, f, t):
        out = [self.K.zero] * self.P
        for c in reversed(f[:self.P]):
            out = self.mul(out, t)
            out[0] = self.K.add(out[0], c)
        return out

    def root(self, a, L):
        """a^(1/L) for a[0] = 1 (binomial series)."""
        K, P = self.K, self.P
        h = list(a)
        h[0] = K.zero
        out = [K.zero] * P
        out[0] = K.one
        term = [K.one] + [K.zero] * (P - 1)
        coef = Fraction(1)
        for k in range(1, P):
            coef = coef * (Fraction(1, L) - (k - 1)) / k
            term = self.mul(term, h)
            if all(K.is_zero(x) for x in term):
                break
            out = [K.add(u, K.scal(coef, v)) for u, v in zip(out, term)]
        return out


def embeddings(mp):
    """('real', lo, hi) with an exact Sturm-isolated rational interval, or ('complex', re, im) labels."""
    if mp is None:
        return [None]
    roots = np.roots([float(c) for c in reversed(mp)])
    out = []
    for r in roots:
        if abs(r.imag) < 1e-9 * max(1.0, abs(r)):
            x = r.real
            for w in (1e-6, 1e-8, 1e-10, 1e-12):
                lo = Fraction(x - w * max(1.0, abs(x))).limit_denominator(10 ** 15)
                hi = Fraction(x + w * max(1.0, abs(x))).limit_denominator(10 ** 15)
                if count_roots(mp, lo, hi) == 1:
                    out.append(("real", lo, hi))
                    break
            else:
                raise ArithmeticError("could not isolate a real root of %s" % mp)
        else:
            out.append(("complex", Fraction(r.real).limit_denominator(10 ** 12),
                        Fraction(r.imag).limit_denominator(10 ** 12)))
    return out


def isolation_of_expansion(e: dict, W, K: int) -> dict:
    """isolation_check for a puiseux_branches record (Singular route)."""
    sigma, fr = e["sigma"], e["fr"]
    mp = minpoly_list(e["minpoly"])
    F = NumberField(mp)
    # Singular develops the expansion up to s^maxdeg: the coefficients of tau^0 .. tau^(maxdeg fr) are those
    # of the root of W_K (an expansion that stops earlier, as l = 0, is exact)
    P = max(max(list(e["phi"]) + [0]) + 1, e.get("maxdeg", K) * fr + 1)
    phi = [F.elt(parse_nf(e["phi"].get(k, "0"))) for k in range(P)]
    return isolation_check(W, F, phi, fr, sigma, K)


def candidates_from_expansions(exps, K_trunc: int, lam, a_par: int, a_out: int, n: int = 4,
                               complex_ok: bool = True, label: str = "") -> List[dict]:
    """Step-3 plain-data candidates (ps_lift.Candidate.from_dict) from puiseux_branches records."""
    out = []
    for ix, e in enumerate(exps):
        fr, sigma = e["fr"], e["sigma"]
        if any(c is None for c in e["coords"].values()):
            continue
        vmax = max(c["v"] for c in e["coords"].values())
        P = K_trunc * fr - vmax - 1          # coefficients of tau^0 .. tau^(P-1) are kept
        if P < 3:
            continue
        mp = minpoly_list(e["minpoly"])
        F = NumberField(mp)
        xs = {b: [F.elt(parse_nf(c["ser"].get(k, "0"))) for k in range(P)] for b, c in e["coords"].items()}
        out += candidates_from_series(F, mp, fr, sigma, xs, P, lam, a_par, a_out, n=n, complex_ok=complex_ok,
                                      label="%sexp %d (y = %+d tau^%d)" % (label, ix, sigma, fr))
    return out


def candidates_from_series(F: NumberField, mp, fr: int, sigma: int, xs: Dict[int, list], P: int, lam,
                           a_par: int, a_out: int, n: int = 4, complex_ok: bool = True, label: str = "",
                           yscale=1) -> List[dict]:
    """Candidates from one branch given by the series xs[b] (b != a_par, coefficients of tau^0..tau^(P-1) in
    F = Q(a)) with y = sigma * yscale * tau^fr; x_{a_out} is made c tau'^L by exact series reversion."""
    out = []
    S = _Ser(F, P)
    xs = {b: list(v[:P]) + [F.zero] * max(0, P - len(v)) for b, v in xs.items()}
    y = [F.zero] * P
    if fr < P:
        y[fr] = F.elt({0: Fraction(sigma) * Fraction(yscale)})
    xa = list(y)
    if lam is not None:
        for i in range(n):
            if i != a_par and lam[i]:
                xa = [F.sub(u, F.scal(Fraction(lam[i]), v)) for u, v in zip(xa, xs[i])]
    xs[a_par] = xa
    X = xs[a_out]
    L = next((k for k, v in enumerate(X) if not F.is_zero(v)), None)
    if L is None or L == 0 or L >= P - 2:
        return out
    c = X[L]
    unit = [F.div(X[L + k], c) if L + k < P else F.zero for k in range(P)]
    r = S.root(unit, L)                    # tau' = tau r(tau)
    tau = [F.zero] * P
    tau[1] = F.one
    tp = list(tau)
    for _ in range(P):
        new = S.mul(tp, S.inv(S.compose(r, tau)))
        if new == tau:
            break
        tau = new
    Pout = P - L
    series = {b: S.compose(xs[b], tau)[:Pout] for b in range(n) if b != a_out}

    def enc(x):
        return [str(q) for q in x] if F.d > 1 else str(x[0])

    for emb in embeddings(mp):
        if emb is not None and emb[0] == "complex" and not complex_ok:
            continue
        kind = "Q" if emb is None else emb[0]
        emb_out = None if emb is None else [emb[0]] + [str(q) for q in emb[1:]]
        base = {"n": n, "a": a_out, "L": L, "minpoly": [str(q) for q in mp] if mp else None,
                "embedding": emb_out, "exact_terms": None}
        lab = "step2 %s %s" % (label, kind)
        out.append(dict(base, c=enc(c), series={str(b): [enc(x) for x in s_] for b, s_ in series.items()},
                        label=lab))
        if kind in ("Q", "real"):
            sg = {str(b): [enc(x if k % 2 == 0 else F.neg(x)) for k, x in enumerate(s_)]
                  for b, s_ in series.items()}
            out.append(dict(base, c=enc(c if L % 2 == 0 else F.neg(c)), series=sg, label=lab + " tau<0"))
    return out



# ------------------------------------------------------------------- is the truncation order high enough?

def isolation_check(W, F: NumberField, phi: list, fr: int, sigma: int, K: int, pw=None) -> dict:
    """Certify, relative to W mod s^K, that the root phi of W_K(sigma tau^fr, Y) (phi: its coefficients in F,
    tau^0 .. tau^(P-1), an exact truncation of a root of the polynomial W_K) belongs to one root of the true
    W and is separated from every other root.

    With c_j = (1/j!) d^j W_K / dY^j at phi, v = ord c_1 and d_max = max_{j >= 2} (v - ord c_j) / (j - 1) (the
    largest contact of phi with another root of W_K, from the Newton polygon of W_K(phi + Y)), the true W
    differs from W_K by O(s^K) = O(tau^(K fr)), so the Newton polygon of W(phi + Y) has the extra edge from
    (0, >= K fr) to (1, v) and is otherwise unchanged.  If K fr - v > d_max, W has exactly one root alpha with
    ord(alpha - phi) > d_max, and ord(alpha - phi) >= K fr - v: alpha and phi agree on tau^0 .. tau^(K fr - v - 1),
    and these terms separate alpha from all other roots.  When this holds for every root, the roots of W_K and
    of W correspond one to one and no two branches of W have been merged by the truncation (two true roots that
    W_K merges into one cycle would both sit within d_max of phi).  The orders are exact (field arithmetic);
    they are reliable below P (checked: v and the orders used must be < P).

    Only orders are needed, so each c_j is computed coefficient by coefficient up to its first nonzero one, and
    for j >= 2 only below v (an order >= v does not enter d_max; it is recorded as ">= v").  pw: the powers
    phi^0 .. phi^mu if the caller has them (to any precision >= P)."""
    mu = len(W) - 1
    P = len(phi)
    S = _Ser(F, P)
    # rows of W(sigma tau^fr, Y) in tau
    rows = []
    for j in range(mu + 1):
        r = [Fraction(0)] * P
        for k, c in enumerate(W[j]):
            e = k * fr
            if e < P and c:
                r[e] = c * (sigma ** k)
        rows.append(r)
    if pw is None:
        pw = S.powers(list(phi), mu)
    else:
        pw = [list(x[:P]) + [F.zero] * max(0, P - len(x)) for x in pw]
    d = F.d

    def coeff(j, k):
        # coefficient of tau^k in c_j = sum_i binom(i, j) rows[i] phi^(i - j)
        acc = [Fraction(0)] * d
        for i in range(j, mu + 1):
            r = rows[i]
            t = pw[i - j]
            bc = math.comb(i, j)
            for a_ in range(k + 1):
                ca = r[a_]
                if ca:
                    y = t[k - a_]
                    if any(y):
                        f = bc * ca
                        for u, cu in enumerate(y):
                            if cu:
                                acc[u] += f * cu
        return any(acc)

    def order(j, limit):
        return next((k for k in range(limit) if coeff(j, k)), None)

    orders = {1: order(1, P)}
    v = orders[1]
    for j in range(2, mu + 1):
        o = order(j, v if v is not None else P)
        orders[j] = o if o is not None else (">= %d" % v if v is not None else None)
    out = {"K": K, "fr": fr, "precision": P, "v": v, "orders": orders}
    if v is None or v >= P:
        out.update(ok=False, reason="W_Y vanishes to the computed precision along the root (repeated root, or "
                                    "too few terms of the root)")
        return out
    dmax = Fraction(0)
    for j in range(2, mu + 1):
        o = orders[j]
        if isinstance(o, int) and o < v:
            dmax = max(dmax, Fraction(v - o, j - 1))
    out["d_max"] = str(dmax)
    out["exact_terms_of_l"] = K * fr - v
    out["ok"] = (K * fr - v > dmax)
    if not out["ok"]:
        out["reason"] = ("K fr - v = %d is not above the contact %s with another root of W_K: the truncation "
                         "order may merge branches" % (K * fr - v, dmax))
    return out


# ------------------------------------------------------------------- Newton route (simple edge roots)

class NeedsPuiseux(Exception):
    """W has a Newton edge with fractional slope or a repeated edge factor: use puiseux_branches."""


def _lower_hull(pts):
    pts = sorted(pts)
    hull = []
    for p in pts:
        while len(hull) >= 2 and (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0]) >= \
                (p[1] - hull[-2][1]) * (hull[-1][0] - hull[-2][0]):
            hull.pop()
        hull.append(p)
    return hull


def _factor_q(coeffs, timeout=600):
    """Irreducible factors over Q (Singular) of a univariate polynomial (coefficients lowest first)."""
    f = "+".join("(%s)*c^%d" % (c, i) for i, c in enumerate(coeffs) if c)
    out = run_singular('ring r=0,(c),dp; short=0; list L=factorize(%s); int i; for(i=1;i<=size(L[1]);i++){ '
                       'if(deg(L[1][i])>0){ print(string(L[2][i])+"|"+string(L[1][i])); } }' % f, timeout)
    res = []
    for ln in out.strip().split("\n"):
        if "|" not in ln:
            continue
        m, p = ln.split("|", 1)
        d = parse_nf(p.replace("c", "@a"))
        res.append(([d.get(k, Fraction(0)) for k in range(max(d) + 1)], int(m)))
    return res


def _flip_sign(recs, sigma):
    """The branches of W(-s, Y) from those of W(s, Y): the roots of W(-s, Y) are the phi(-s), so every series
    in s changes the sign of its odd coefficients; field, minimal polynomial and every order stay."""
    out = []
    for r in recs:
        F = r["field"]
        coords = {}
        for b, c in r["coords"].items():
            if c is None:
                coords[b] = None
                continue
            coords[b] = dict(c, ser=[x if k % 2 == 0 else F.neg(x) for k, x in enumerate(c["ser"])])
        out.append(dict(r, sigma=sigma, coords=coords, isolation=dict(r["isolation"])))
    return out


def newton_branches(data: dict, sigma: int = 1, base: Optional[List[dict]] = None) -> List[dict]:
    """Branches of W(sigma s, Y) at 0 when every edge of its Newton polygon (Y-degree against s-order) has an
    integer slope q and a squarefree edge polynomial: each root c of an irreducible edge factor lifts to the
    unique Y = s^q Z(s), Z(0) = c, by Newton's method in Q(c)[[s]] (W(s, s^q Z) / s^v0 has c as a simple root
    at s = 0).  Then x_b = g_b / W_Y along it.  No field extension beyond Q(c) and no ramification (fr = 1).
    Raises NeedsPuiseux otherwise.  Coefficients of s^0 .. s^(K - v - 2) are kept (v = order of W_Y).

    sigma = -1 is obtained from the branches for sigma = +1 (base, computed if not given) by s -> -s.
    Newton's method doubles its precision at each step, and the powers of each root are computed once and
    shared by W_Y and every g_b (rational coefficients times powers: mul_q)."""
    if sigma == -1:
        return _flip_sign(base if base is not None else newton_branches(data, 1), -1)
    W, g, K = data["W"], data["g"], data["K"]
    mu = len(W) - 1
    pts = [(j, next(k for k, c in enumerate(r) if c)) for j, r in enumerate(W) if any(r)]
    if pts[0][0] != 0:
        raise NeedsPuiseux("W(s, 0) vanishes to the truncation order")
    hull = _lower_hull(pts)
    recs = []
    for (j0, k0), (j1, k1) in zip(hull, hull[1:]):
        if (k0 - k1) % (j1 - j0):
            raise NeedsPuiseux("edge of fractional slope")
        q = (k0 - k1) // (j1 - j0)
        v0 = k0 + q * j0
        edge = [W[j][v0 - q * j] if 0 <= v0 - q * j < K else Fraction(0) for j in range(j0, j1 + 1)]
        for fac, mult in _factor_q(edge):
            if mult != 1:
                raise NeedsPuiseux("repeated edge factor")
            if len(fac) == 2:
                F, mp, c0 = NumberField(None), None, (-fac[0] / fac[1],)
            else:
                F, mp = NumberField(fac), fac
                c0 = F.elt({1: Fraction(1)})
            P = K + 4 - q            # Z is an exact root of the polynomial W_K: any precision is available
            Wq = []                  # W(s, s^q Z) / s^v0 = sum_j Wq[j](s) Z^j (rational rows)
            for j in range(mu + 1):
                row = [Fraction(0)] * P
                for k, c in enumerate(W[j]):
                    e = k + q * j - v0
                    if 0 <= e < P and c:
                        row[e] += c
                Wq.append(row)
            dWq = [[Fraction(j) * x for x in Wq[j]] for j in range(1, mu + 1)]
            Z = [c0]
            prec = 1
            while prec < P:
                prec = min(P, 2 * prec)
                S = _Ser(F, prec)
                Zp = Z + [F.zero] * (prec - len(Z))
                pw = S.powers(Zp, mu)
                f0 = S.poly_at(Wq, pw)
                f1 = S.poly_at(dWq, pw)
                Z = [F.sub(a, b) for a, b in zip(Zp, S.mul(f0, S.inv(f1)))]
            Pf = K + mu + 4
            while True:
                S2 = _Ser(F, Pf)
                phi = [F.zero] * Pf
                for k, z in enumerate(Z):
                    if k + q < Pf:
                        phi[k + q] = z
                pw = S2.powers(phi, mu)
                WY = S2.poly_at([[Fraction(j) * c for c in W[j]] for j in range(1, mu + 1)], pw)
                v = next((k for k, x in enumerate(WY) if not F.is_zero(x)), None)
                if v is not None and v + K <= Pf:
                    break
                Pf = (v if v is not None else Pf) + K + 4
                if Pf > 8 * (K + mu + 4):
                    raise ArithmeticError("W_Y vanishes along a root to order %d" % Pf)
            coords = {}
            Sx = _Ser(F, K)
            for b, gb in g.items():
                G = S2.poly_at(gb, pw)
                vg = next((k for k, x in enumerate(G) if not F.is_zero(x)), Pf)
                if vg < v:
                    coords[b] = None
                    continue
                coords[b] = {"v": v, "ser": Sx.mul(G[v:v + K], Sx.inv(WY[v:v + K]))}
            iso = isolation_check(W, F, phi[:K + 4], 1, 1, K, pw=pw)
            recs.append({"fr": 1, "sigma": sigma, "slope": q, "minpoly": mp, "field": F, "coords": coords,
                         "field_degree": len(fac) - 1, "keep": K - v - 1, "isolation": iso})
    return recs


# ------------------------------------------------------------------- modular Newton route

class _ModRing:
    """F_p[c]/(f), f the reduction of a rational minimal polynomial (monic after dividing by its leading
    coefficient); series are numpy int64 arrays of shape (P, d).  Products are exact: the factor is split into
    14-bit halves, so every convolution sum stays below 2^63 (p < 2^28, P d < 2^9)."""

    def __init__(self, p: int, fq):
        self.p = p
        if fq is None:
            fq = [Fraction(0), Fraction(1)]
        fq = [Fraction(x) for x in fq]
        lc = fq[-1]
        if any(x.denominator % p == 0 for x in fq) or lc.numerator % p == 0:
            raise ZeroDivisionError
        inv = pow(lc.numerator * pow(lc.denominator, -1, p) % p, -1, p)
        self.f = [x.numerator * pow(x.denominator, -1, p) * inv % p for x in fq]
        self.d = d = len(self.f) - 1
        self.W = 2 * d - 1
        R = np.zeros((self.W, d), dtype=np.int64)       # c^k reduced mod f, k < 2d - 1
        cur = [0] * d
        for k in range(self.W):
            if k < d:
                cur = [0] * d
                cur[k] = 1
            else:
                top = cur[-1]
                cur = [0] + cur[:-1]
                cur = [(cur[i] - top * self.f[i]) % p for i in range(d)]
            R[k] = cur
        self.R = R

    def red(self, x):
        p = self.p
        if isinstance(x, Fraction):
            if x.denominator % p == 0:
                raise ZeroDivisionError
            return x.numerator * pow(x.denominator, -1, p) % p
        return int(x) % p

    def mul(self, A, B, P):
        p, d, Wd = self.p, self.d, self.W
        A = A[:P]
        B = B[:P]
        fa = np.zeros(len(A) * Wd, dtype=np.int64)
        fb = np.zeros(len(B) * Wd, dtype=np.int64)
        for t in range(d):
            fa[t::Wd][:len(A)] = A[:, t]
            fb[t::Wd][:len(B)] = B[:, t]
        lo = fb & 0x3FFF
        hi = fb >> 14
        c = (np.convolve(fa, lo) % p + (np.convolve(fa, hi) % p) * (1 << 14)) % p
        need = P * Wd
        if len(c) < need:
            c = np.concatenate([c, np.zeros(need - len(c), dtype=np.int64)])
        C = c[:need].reshape(P, Wd)
        return (C @ self.R) % p

    def mul_row(self, r, B, P):
        """(rational series r, as ints mod p) times B."""
        A = np.zeros((min(len(r), P), self.d), dtype=np.int64)
        A[:, 0] = r[:P]
        return self.mul(A, B, P)

    def elt_inv(self, x):
        """Inverse of an element of F_p[c]/(f) (extended Euclid); ZeroDivisionError if not a unit."""
        p = self.p

        def trim(a):
            a = [int(v) % p for v in a]
            while a and a[-1] == 0:
                a.pop()
            return a

        def divmod_(a, b):
            a = list(a)
            q = [0] * max(1, len(a) - len(b) + 1)
            ib = pow(b[-1], -1, p)
            while len(a) >= len(b) and a:
                fct = a[-1] * ib % p
                k = len(a) - len(b)
                q[k] = fct
                for i, cc in enumerate(b):
                    a[k + i] = (a[k + i] - fct * cc) % p
                a = trim(a)
            return trim(q), a

        def pmul(a, b):
            if not a or not b:
                return []
            out = [0] * (len(a) + len(b) - 1)
            for i, u in enumerate(a):
                for j, v in enumerate(b):
                    out[i + j] = (out[i + j] + u * v) % p
            return trim(out)

        r0, r1 = trim(self.f), trim(list(x))
        s0, s1 = [], [1]
        while r1:
            q, r = divmod_(r0, r1)
            r0, r1 = r1, r
            n_ = max(len(s0), len(pmul(q, s1)))
            qs = pmul(q, s1)
            s0, s1 = s1, trim([(s0[i] if i < len(s0) else 0) - (qs[i] if i < len(qs) else 0) for i in range(n_)])
        if len(r0) != 1:
            raise ZeroDivisionError
        ic = pow(r0[0], -1, p)
        out = np.zeros(self.d, dtype=np.int64)
        for i, v in enumerate(s0[:self.d]):
            out[i] = v * ic % p
        if len(s0) > self.d:                      # reduce (cannot happen: deg s0 < deg f)
            raise ArithmeticError("inverse of too high degree")
        return out

    def inv(self, A, P):
        a0 = self.elt_inv(A[0])
        B = np.zeros((1, self.d), dtype=np.int64)
        B[0] = a0
        prec = 1
        while prec < P:
            prec = min(P, 2 * prec)
            Bp = np.zeros((prec, self.d), dtype=np.int64)
            Bp[:len(B)] = B
            AB = self.mul(A, Bp, prec)
            corr = (-AB) % self.p
            corr[0, 0] = (corr[0, 0] + 2) % self.p
            B = self.mul(Bp, corr, prec)
        return B

    def order(self, A):
        nz = np.flatnonzero(A.any(axis=1))
        return int(nz[0]) if len(nz) else None


def _newton_mod_p(Wp, gp, K, q, v0, fac, p):
    """The root Y = s^q Z of W(s, Y) (W, g_b modulo p: lists of rows of ints) with Z(0) a root of the edge
    factor fac (rational), computed in F_p[c]/(fac) as in newton_branches, and x_b = g_b(phi) / W_Y(phi).
    Returns (v, keep, {b: (K - v - 1) x d array}, orders of the c_j for the isolation estimate) or None at a
    prime where fac is not squarefree / a needed element is not a unit."""
    R = _ModRing(p, fac)
    d = R.d
    mu = len(Wp) - 1
    P = K + 4 - q
    Wq = []
    for j in range(mu + 1):
        row = np.zeros(P, dtype=np.int64)
        for k, cval in enumerate(Wp[j]):
            e = k + q * j - v0
            if 0 <= e < P and cval:
                row[e] = (row[e] + cval) % p
        Wq.append(row)
    dWq = [(j * Wq[j]) % p for j in range(1, mu + 1)]
    Z = np.zeros((1, d), dtype=np.int64)
    if d == 1:
        Z[0, 0] = (-R.red(Fraction(fac[0])) * pow(R.red(Fraction(fac[1])), -1, p)) % p
    else:
        Z[0, 1] = 1
    prec = 1
    try:
        while prec < P:
            prec = min(P, 2 * prec)
            Zp = np.zeros((prec, d), dtype=np.int64)
            Zp[:len(Z)] = Z[:prec]
            pw = [None] * (mu + 1)
            pw[0] = np.zeros((prec, d), dtype=np.int64)
            pw[0][0, 0] = 1
            for j in range(1, mu + 1):
                pw[j] = R.mul(pw[j - 1], Zp, prec)
            f0 = np.zeros((prec, d), dtype=np.int64)
            f1 = np.zeros((prec, d), dtype=np.int64)
            for j in range(mu + 1):
                if Wq[j][:prec].any():
                    f0 = (f0 + R.mul_row(Wq[j], pw[j], prec)) % p
            for j in range(1, mu + 1):
                if dWq[j - 1][:prec].any():
                    f1 = (f1 + R.mul_row(dWq[j - 1], pw[j - 1], prec)) % p
            Z = (Zp - R.mul(f0, R.inv(f1, prec), prec)) % p
        Pf = K + mu + 4
        while True:
            phi = np.zeros((Pf, d), dtype=np.int64)
            n_ = min(len(Z), Pf - q)
            phi[q:q + n_] = Z[:n_]
            pw = [np.zeros((Pf, d), dtype=np.int64)]
            pw[0][0, 0] = 1
            for j in range(1, mu + 1):
                pw.append(R.mul(pw[-1], phi, Pf))
            WY = np.zeros((Pf, d), dtype=np.int64)
            for j in range(1, mu + 1):
                r = np.array([(j * x) % p for x in Wp[j]] + [0] * max(0, Pf - len(Wp[j])), dtype=np.int64)
                if r.any():
                    WY = (WY + R.mul_row(r, pw[j - 1], Pf)) % p
            v = R.order(WY)
            if v is not None and v + K <= Pf:
                break
            Pf = (v if v is not None else Pf) + K + 4
            if Pf > 8 * (K + mu + 4):
                return None
        coords = {}
        iWY = R.inv(WY[v:v + K], K)
        for b, gb in gp.items():
            G = np.zeros((Pf, d), dtype=np.int64)
            for j in range(len(gb)):
                r = np.array(list(gb[j]) + [0] * max(0, Pf - len(gb[j])), dtype=np.int64)
                if r.any():
                    G = (G + R.mul_row(r, pw[j], Pf)) % p
            vg = R.order(G)
            if vg is not None and vg < v:
                return None
            coords[b] = R.mul(G[v:v + K], iWY, K)
    except ZeroDivisionError:
        return None
    keep = K - v - 1
    return v, keep, {b: c[:keep] for b, c in coords.items()}, pw


def _isolation_mod_p(Wp, pw, K, p, v):
    """The isolation estimate of isolation_check from the powers of phi modulo p: orders of the Taylor
    coefficients c_j (j >= 2) below v, hence d_max.  Orders can only rise modulo p, so this is a discovery
    estimate (the certificate is step 3 plus completeness_check)."""
    mu = len(Wp) - 1
    P = K + 4
    d = pw[0].shape[1]
    dmax = Fraction(0)
    orders = {1: v}
    for j in range(2, mu + 1):
        best = None
        for k in range(min(v, P)):
            acc = np.zeros(d, dtype=np.int64)
            for i in range(j, mu + 1):
                bc = math.comb(i, j) % p
                for a_ in range(k + 1):
                    if a_ < len(Wp[i]) and Wp[i][a_]:
                        acc = (acc + bc * Wp[i][a_] % p * pw[i - j][k - a_]) % p
            if acc.any():
                best = k
                break
        orders[j] = best if best is not None else ">= %d" % v
        if best is not None and best < v:
            dmax = max(dmax, Fraction(v - best, j - 1))
    return {"K": K, "fr": 1, "v": v, "orders": orders, "d_max": str(dmax), "exact_terms_of_l": K - v,
            "ok": K - v > dmax, "modular": True,
            "reason": None if K - v > dmax else "K - v = %d is not above the contact %s" % (K - v, dmax)}


def _accumulate(acc, orbits, p, res):
    for oi, r in enumerate(res):
        st = acc.setdefault(oi, {"res": None, "mod": 1, "prev": None, "v": None, "iso": None, "primes": 0})
        if r is None:
            continue
        v, keep, coords, iso = r
        if st["v"] is None or v < st["v"]:
            if st["v"] is not None:          # a lower order: the earlier primes were bad for this root
                st.update(res=None, mod=1, prev=None, primes=0, iso=None)
            st["v"], st["keep"] = v, keep
        if v != st["v"]:
            continue
        if iso is not None and st["iso"] is None:
            st["iso"] = iso
        flat = [x for b in sorted(coords) for row in coords[b] for x in row]
        if st["res"] is None:
            st["res"], st["mod"] = flat, p
            st["shape"] = {b: (len(coords[b]), len(coords[b][0]) if coords[b] else 0) for b in coords}
        else:
            m = st["mod"]
            st["res"] = [rr + m * ((x - rr) * pow(m, -1, p) % p) for rr, x in zip(st["res"], flat)]
            st["mod"] = m * p
        st["primes"] += 1


def _try_reconstruct(acc, orbits):
    ok_all = True
    for oi in range(len(orbits)):
        st = acc.get(oi)
        if st is None or st["res"] is None:
            ok_all = False
            continue
        rec = [ratrec(x, st["mod"]) for x in st["res"]]
        good = all(r is not None for r in rec)
        if good and rec == st["prev"]:
            st["rec"] = rec
        else:
            st["prev"] = rec if good else None
            st.pop("rec", None)
            ok_all = False
    return ok_all


def _newton_task(args):
    """Worker: the coordinates along every edge factor modulo one prime (from W, g modulo p)."""
    Wp, gp, K, orbits, p, want_iso = args
    out = []
    for o, wi in zip(orbits, want_iso):
        r = _newton_mod_p(Wp, gp, K, o["q"], o["v0"], o["fac"], p)
        if r is None:
            out.append(None)
            continue
        v, keep, coords, pw = r
        iso = _isolation_mod_p(Wp, pw, K, p, v) if wi else None
        out.append((v, keep, {b: c.tolist() for b, c in coords.items()}, iso))
    return p, out


def _one_prime_branches(args):
    """Worker: local matrices, W and g modulo p, then the coordinates along every edge factor."""
    gens, a, K, p, lam, ell, n, orbits, B0 = args
    mats, B0p, info = local_matrices(gens, a, K, p, n=n, lam=lam)
    if B0p != B0:
        return p, None
    w, g = rur_mod_p(mats, ell, p)
    return _newton_task((w, g, K, orbits, p, [False] * len(orbits)))


def modular_branches(gens: str, a: int, K: int, ell: Dict[int, int], lam=None, n: int = 4, procs: int = 4,
                     max_primes: int = 400, batch: int = 8, log=None) -> dict:
    """The Newton route without W over Q.  W and the g_b are computed modulo each prime only (local_matrices,
    rur_mod_p); the Newton polygon and the edge polynomials (W's lowest coefficients, small) are reconstructed
    over Q and factored; then for every prime the roots and the coordinates x_b = g_b / W_Y along them are
    computed in F_p[c]/(edge factor), and only these coordinates are reconstructed (CRT and rational
    reconstruction, coefficient by coefficient in the basis 1, c, ..., c^(d-1)), until two prime counts agree.

    Worth it because W's coefficients grow far faster than the branches': seed 11's combined equations
    (local degree 22) have W coefficients of about 2300 bits at order 10 and a third of that by order 30 short
    of reconstruction with 240 primes, while the branches' coefficients stay near the heights of their own
    fields.  Raises NeedsPuiseux like newton_branches (fractional slope, repeated edge factor).  Returns
    {"records": [...], "primes", "mu", "seconds", ...}: records as newton_branches (sigma = +1) with exact
    coordinates in Q(c)."""
    from multiprocessing import Pool
    P_all = primes_below(1 << 28, max_primes)
    t0 = time.time()
    per = []                         # (p, Wrows, g dict) for every prime used
    B0 = None
    hull = edges = None
    acc = {}                         # orbit index -> (accumulated residues, modulus, previous reconstruction)
    orbits = None
    done = 0
    skipped = 0
    with Pool(procs) as pool:
        for start in range(0, len(P_all), batch):
            ps = P_all[start:start + batch]
            if orbits is not None:
                # phase 2: everything modulo p in the workers; only the coordinates come back
                results = pool.map(_one_prime_branches, [(gens, a, K, q, lam, ell, n, orbits, B0) for q in ps])
                for p, res in results:
                    if res is None:
                        skipped += 1
                        continue
                    done += 1
                    _accumulate(acc, orbits, p, res)
                ok_all = _try_reconstruct(acc, orbits)
                if log:
                    log("modular route: %d primes (%d bits), %.0fs: %s" % (
                        done, max((acc[i]["mod"].bit_length() for i in acc), default=0), time.time() - t0,
                        "reconstructed" if ok_all else "not yet"))
                if ok_all:
                    break
                continue
            for p, B0p, flat, bs, dt in _cached_map(pool, [(gens, a, K, q, lam, ell, n) for q in ps]):
                if B0 is None:
                    B0, bsl = B0p, bs
                elif B0p != B0:
                    skipped += 1
                    continue
                mu = _mu_of(B0)
                Wp = [flat[i * K:(i + 1) * K] for i in range(mu + 1)]
                off, gp = (mu + 1) * K, {}
                for b in bs:
                    gp[b] = [flat[off + i * K: off + (i + 1) * K] for i in range(mu)]
                    off += mu * K
                per.append((p, Wp, gp))
                done += 1
            mu = _mu_of(B0)
            if orbits is None:
                # Newton polygon from the orders modulo the primes (the least order seen is the true one for
                # all but finitely many primes), edge coefficients by CRT and rational reconstruction
                ords = []
                for j in range(mu + 1):
                    o = [next((k for k, c in enumerate(Wp_[j]) if c), None) for _, Wp_, _ in per]
                    o = [x for x in o if x is not None]
                    ords.append(min(o) if o else None)
                pts = [(j, o) for j, o in enumerate(ords) if o is not None]
                if not pts or pts[0][0] != 0:
                    raise NeedsPuiseux("W(s, 0) vanishes to the truncation order")
                hull = _lower_hull(pts)
                need = set()
                eds = []
                for (j0, k0), (j1, k1) in zip(hull, hull[1:]):
                    if (k0 - k1) % (j1 - j0):
                        raise NeedsPuiseux("edge of fractional slope")
                    q = (k0 - k1) // (j1 - j0)
                    v0 = k0 + q * j0
                    eds.append((j0, j1, q, v0))
                    for j in range(j0, j1 + 1):
                        if 0 <= v0 - q * j < K:
                            need.add((j, v0 - q * j))
                need = sorted(need)
                mod = 1
                res = {jk: 0 for jk in need}
                for p, Wp_, _ in per:
                    for jk in need:
                        x = Wp_[jk[0]][jk[1]]
                        res[jk] = res[jk] + mod * ((x - res[jk]) * pow(mod, -1, p) % p)
                    mod *= p
                rec = {jk: ratrec(res[jk], mod) for jk in need}
                if any(r is None for r in rec.values()) or mod.bit_length() < 8 * max(
                        [_height(r) for r in rec.values() if r is not None] + [1]):
                    continue                  # more primes for the edge coefficients
                orbits = []
                for (j0, j1, q, v0) in eds:
                    edge = [rec.get((j, v0 - q * j), Fraction(0)) for j in range(j0, j1 + 1)]
                    for fac, mult in _factor_q(edge):
                        if mult != 1:
                            raise NeedsPuiseux("repeated edge factor")
                        orbits.append({"q": q, "v0": v0, "fac": fac})
                if log:
                    log("modular route: %d edge factors (degrees %s) from %d primes"
                        % (len(orbits), [len(o["fac"]) - 1 for o in orbits], done))
                results = pool.map(_newton_task, [(Wp_, gp_, K, orbits, p, [i < 2 for _ in orbits])
                                                   for i, (p, Wp_, gp_) in enumerate(per)])
                for p, res in results:
                    _accumulate(acc, orbits, p, res)
                ok_all = _try_reconstruct(acc, orbits)
                per = []
            else:
                continue
            if log:
                log("modular route: %d primes (%d bits), %.0fs: %s" % (
                    done, max((acc[i]["mod"].bit_length() for i in acc), default=0), time.time() - t0,
                    "reconstructed" if ok_all and orbits else "not yet"))
            if orbits is not None and ok_all:
                break
        else:
            raise ArithmeticError("no stable reconstruction of the branches with %d primes" % len(P_all))
    records = []
    for oi, o in enumerate(orbits):
        st = acc[oi]
        fac = o["fac"]
        F = NumberField(fac) if len(fac) > 2 else NumberField(None)
        mp = fac if len(fac) > 2 else None
        d = F.d
        rec = st["rec"]
        coords, off = {}, 0
        for b in sorted(st["shape"]):
            rows, dd = st["shape"][b]
            vals = rec[off:off + rows * dd]
            off += rows * dd
            coords[b] = {"v": st["v"], "ser": [tuple(vals[i * dd:(i + 1) * dd]) for i in range(rows)]}
        records.append({"fr": 1, "sigma": 1, "slope": o["q"], "minpoly": mp, "field": F, "coords": coords,
                        "field_degree": len(fac) - 1, "keep": st["keep"], "isolation": st["iso"],
                        "primes": st["primes"], "modular": True})
    return {"records": records, "primes": done, "skipped": skipped, "mu": _mu_of(B0), "B0": B0,
            "seconds": time.time() - t0, "W_lowest": None, "K": K, "a": a, "ell": ell, "lam": lam}


# ------------------------------------------------------------------- automatic choices

def _forms(idx: Sequence[int], n: int, rng_seed: int = 7, extra: int = 12):
    """Linear forms on the coordinates idx, sparsest first: single coordinates, sums and differences of two,
    of three, all of them with signs, then a few random ones with entries in -3..3."""
    import itertools
    import random
    out = []
    for r in range(1, len(idx) + 1):
        for sub in itertools.combinations(idx, r):
            for signs in itertools.product((1, -1), repeat=r - 1):
                v = [0] * n
                v[sub[0]] = 1
                for i, sg in zip(sub[1:], signs):
                    v[i] = sg
                out.append(v)
    rng = random.Random(rng_seed)
    for _ in range(extra):
        v = [0] * n
        for i in idx:
            v[i] = rng.randint(-3, 3)
        if any(v):
            out.append(v)
    return out


def choose_parameter(gens: str, n: int = 4, p: Optional[int] = None, timeout: float = 600, avoid=()) -> dict:
    """A linear parameter y = sum lam_i x_i that is transversal to C at 0: dim O/(I + y) equals the
    multiplicity e of O/I (Hilbert-Samuel, from a local standard basis).  Forms are tried sparsest first (a
    sparse y keeps the normal forms cheap) and the first transversal one is kept (the search stops there; std(I)
    is computed once and each form is added to it); dim O/(I + y^2) = 2 mu is checked too (no embedded point
    at 0).  Modulo one large prime (discovery: local_matrices re-checks the
    rank mu K over every prime used, and step 4 counts against the local degree)."""
    p = p or primes_below(1 << 28, 1)[0]
    xs = ["x%d" % (i + 1) for i in range(n)]
    forms = _forms(list(range(n)), n)
    # avoid: coordinates x_i with O/(I + x_i) not finite (from step 1): a form in those alone is skipped, since
    # a local standard basis of such a non-zero-dimensional ideal has no highest corner and can run for hours
    # (5D seed 6: step 2's 600 s went to x1 before x4, the one coordinate with finite length, was tried)
    if avoid:
        forms = [v for v in forms if any(c and i not in avoid for i, c in enumerate(v))] or forms
    # one Singular run: std(I) once, then each form against that standard basis, stopping at the first
    # transversal one (the forms come sparsest first)
    # e = dim O/(I + y) for a dense random y: the generic local degree (= the multiplicity e(O/I) when O/I is
    # Cohen-Macaulay, which the checks below need anyway).  A local standard basis of I itself is avoided: it
    # has no highest corner (I is one-dimensional) and can run for hours (seed 99: past 10 minutes), while
    # every ideal used here, I + y and I + y^2, is zero-dimensional at 0 and quick.
    import random
    rng = random.Random(11)
    yr = "+".join("(%d)*%s" % (rng.choice([c for c in range(-7, 8) if c]), x) for x in xs)
    sc = ("ring r=%d,(%s),ds; ideal I=%s; ideal J=I; int e=vdim(std(I+(%s))); int e2=vdim(std(I+(%s)^2)); "
          "int d=1; if(e<0 || e2!=2*e){ d=-1; } print(\"E \"+string(d)+\" \"+string(e)); "
          "poly y; int m1; int m2; int k;\n" % (p, ",".join(xs), gens, yr, yr))
    sc += "list Y;\n"
    for k, v in enumerate(forms):
        y = "+".join("(%d)*%s" % (c, xs[i]) for i, c in enumerate(v) if c)
        sc += "Y[%d]=%s;\n" % (k + 1, y)
    sc += ('for(k=1;k<=size(Y);k++){ y=Y[k]; m1=vdim(std(J+y)); m2=-1; if(m1==e){ m2=vdim(std(J+y^2)); } '
           'print("F "+string(k-1)+" "+string(m1)+" "+string(m2)); if(m1==e && m2==2*m1){ break; } }\n')
    out = run_singular(sc, timeout)
    e, table = None, []
    for ln in out.split("\n"):
        if ln.startswith("E "):
            d, e = map(int, ln.split()[1:3])
            if d != 1:
                raise ValueError("V(I) is not a curve at 0 with a free fibre: dim O/(I + y) = %d for a random "
                                 "linear y, and dim O/(I + y^2) is not twice that" % e)
        elif ln.startswith("F "):
            k, m1, m2 = map(int, ln.split()[1:4])
            table.append((k, m1, m2))
    good = [(sum(1 for c in forms[k] if c), k, m1) for k, m1, m2 in table if m1 == e and m2 == 2 * m1]
    if not good:
        raise ValueError("no transversal linear parameter among %d forms (multiplicity %s)" % (len(forms), e))
    _, k, mu = min(good)
    lam = list(forms[k])
    a = next(i for i, c in enumerate(lam) if c)
    if lam[a] == -1:
        lam = [-c for c in lam]
    a = max(i for i, c in enumerate(lam) if c == 1)
    return {"lam": lam, "a": a, "mu": mu, "multiplicity": e, "forms_tried": len(table), "prime": p}


def _series_div_unit(a, u, p, prec):
    """a / u mod (p, s^prec), u a unit (u[0] != 0)."""
    inv = [0] * prec
    u0 = pow(int(u[0]), -1, p)
    inv[0] = u0
    for k in range(1, prec):
        acc = 0
        for i in range(1, k + 1):
            if i < len(u) and u[i]:
                acc += int(u[i]) * inv[k - i]
        inv[k] = (-acc * u0) % p
    return _pmul(a, inv, p, prec)


def discriminant_order(mats, ell: Dict[int, int], p: int, drop: int = 0) -> Optional[int]:
    """Order in s of disc(W), W = det(Y - M_l), from the Hermite matrix H_ij = tr(l^(i+j)) (det H = disc W),
    over F_p[s]/(s^K) by elimination with pivots of least order (exact in the DVR: every pivot row has all its
    entries of order >= the pivot's, so the precision K is kept).  None: det H = 0 mod s^K (l does not separate
    the fibre, or K is too small to see it).  drop: the dimension of a block where l is nilpotent (the stripped
    axis): the Hermite matrix of W_t = W / Y^drop is that of the power sums tr(l^k), k >= 1, with p_0 = mu - drop."""
    b0 = next(iter(mats))
    mu_all, _, K = mats[b0].shape
    mu = mu_all - drop
    Ml = np.zeros_like(mats[b0])
    for b, c in ell.items():
        Ml = (Ml + int(c) % p * mats[b]) % p
    P = np.zeros_like(Ml)
    for i in range(mu_all):
        P[i, i, 0] = 1
    tr = []
    for k in range(2 * mu - 1):
        tr.append([int(x) for x in np.trace(P, axis1=0, axis2=1) % p])
        if k < 2 * mu - 2:
            P = matmul_trunc(P, Ml, p)
    if drop:
        tr[0] = [mu % p] + [0] * (K - 1)
    H = [[list(tr[i + j]) for j in range(mu)] for i in range(mu)]

    def order(x):
        return next((k for k, c in enumerate(x) if c), None)

    total = 0
    rows = list(range(mu))
    cols = list(range(mu))
    while rows:
        best = None
        for i in rows:
            for j in cols:
                o = order(H[i][j])
                if o is not None and (best is None or o < best[0]):
                    best = (o, i, j)
        if best is None:
            return None
        o, r, c = best
        total += o
        piv = H[r][c][o:] + [0] * o
        for i in rows:
            if i == r:
                continue
            x = H[i][c]
            if order(x) is None:
                continue
            f = _series_div_unit(x[o:] + [0] * o, piv, p, K - o)
            f = f + [0] * (K - len(f))
            for j in cols:
                t = _pmul(f, H[r][j], p, K)
                H[i][j] = [(u - w) % p for u, w in zip(H[i][j], t)]
        rows.remove(r)
        cols.remove(c)
    return total


def choose_linear_form(gens: str, a: int, K: int, lam, n: int = 4, p: Optional[int] = None,
                       candidates=None, tries: int = 6) -> dict:
    """A linear form l in the coordinates other than x_a that separates the points of the generic fibre
    (disc W != 0, checked modulo a prime at order K by discriminant_order).  Among the first separating
    sparse forms (up to `tries` of them) the one of least discriminant order is kept: the order of W_Y along
    each root, which the truncation order must exceed, adds up to it."""
    p = p or primes_below(1 << 28, 1)[0]
    mats, B0, _ = local_matrices(gens, a, K, p, n=n, lam=lam)
    others = [b for b in range(n) if b != a]
    forms = candidates or [{b: v[b] for b in others if v[b]} for v in _forms(others, n)]
    drop = _STRIP_AXIS
    found = []
    tried = []
    for ell in forms:
        d = discriminant_order(mats, ell, p, drop=drop)
        tried.append((ell, d))
        if d is not None:
            found.append((d, len(ell), ell))
            if len(found) >= tries:
                break
    if not found:
        return {"ell": None, "disc_order": None, "K": K, "tried": len(tried), "axis_stripped": drop}
    d, _, ell = min(found, key=lambda t: (t[0], t[1]))
    return {"ell": ell, "disc_order": d, "K": K, "mu": _mu_of(B0), "tried": len(tried), "axis_stripped": drop}


def _small_prime_factors(n: int, bound: int = 10 ** 6):
    out = []
    d = 2
    while d * d <= n and d <= bound:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1 and n <= bound * bound:
        out.append(n)                 # no factor <= bound, and n <= bound^2: n is prime
    return out


def _height(r: Fraction) -> int:
    return abs(r.numerator).bit_length() + r.denominator.bit_length()


def detect_scale(data0: dict, grid=range(0, 4)) -> dict:
    """From Weierstrass data at a low order: D = product of the primes dividing the denominators (each
    < 10^12, found by trial division), and (m, n) minimizing the largest height of D^(m k + n j - n mu) times the
    coefficient (j, k) of W and of every g_b.  Kept only when the largest height drops by at least 10 percent."""
    W, g = data0["W"], data0["g"]
    mu = len(W) - 1
    coeffs = [(j, k, c) for j, r in enumerate(W) for k, c in enumerate(r) if c]
    coeffs += [(j, k, c) for b in g for j, r in enumerate(g[b]) for k, c in enumerate(r) if c]
    primes = set()
    for _, _, c in coeffs:
        if c.denominator > 1:
            primes.update(_small_prime_factors(c.denominator))
    base = max(_height(c) for _, _, c in coeffs)
    if not primes:
        return {"scale": None, "height": base, "reason": "no denominators"}
    D = 1
    for q in sorted(primes):
        D *= q
    best = (base, 0, 0)
    for m in grid:
        for nn in grid:
            if m == 0 and nn == 0:
                continue
            h = max(_height(c * Fraction(D) ** (m * k + nn * j - nn * mu)) for j, k, c in coeffs)
            if h < best[0]:
                best = (h, m, nn)
    if best[0] > 0.9 * base:
        return {"scale": None, "D": D, "height": base, "best_height": best[0],
                "reason": "rescaling lowers the heights by less than 10 percent"}
    return {"scale": [D, best[1], best[2]], "D": D, "height": base, "scaled_height": best[0],
            "primes": sorted(primes)}


# ------------------------------------------------------------------- how many terms will step 3 need?

def _root_mod_p(mp, p):
    """A root of the minimal polynomial modulo p (Singular's factorization over F_p), or None."""
    if any(Fraction(c).denominator % p == 0 for c in mp):
        return None
    f = "+".join("(%d)*c^%d" % (Fraction(c).numerator * pow(Fraction(c).denominator, -1, p) % p, i)
                 for i, c in enumerate(mp) if c)
    out = run_singular('ring r=%d,(c),dp; short=0; list L=factorize(%s); int i; for(i=1;i<=size(L[1]);i++){ '
                       'if(deg(L[1][i])==1){ print(string(L[1][i])); } }' % (p, f), 120)
    for ln in out.split("\n"):
        ln = ln.strip()
        if not ln:
            continue
        d = parse_nf(ln.replace("c", "@a"))
        a1, a0 = d.get(1, Fraction(0)), d.get(0, Fraction(0))
        if a1:
            return int(-a0 * pow(int(a1) % p, -1, p)) % p if a0.denominator == 1 and a1.denominator == 1 else None
    return None


def _poly_deriv(f: Dict[tuple, Fraction], i: int):
    out = {}
    for e, c in f.items():
        if e[i]:
            ee = list(e)
            ee[i] -= 1
            out[tuple(ee)] = out.get(tuple(ee), 0) + Fraction(c) * e[i]
    return out


def hensel_orders(eqs, cand: dict, p_list=None):
    """(m, e) of step 3's Hensel condition (T) m >= 2e + 1 (ps_lift) for a candidate (plain data): m = least
    order in tau' of the equations along it, e = order of det(d f_i / d x_b) (b != a).  Computed modulo primes
    at which the field's minimal polynomial has a root (an order can only rise modulo p; the least over two
    primes is kept): a prediction of whether step 3 certifies the candidate as it stands.  None for an order
    beyond the candidate's precision."""
    n, a, L = cand["n"], cand["a"], cand["L"]
    mp = [Fraction(x) for x in cand["minpoly"]] if cand.get("minpoly") else None
    others = [b for b in range(n) if b != a]
    P0 = min(len(v) for v in cand["series"].values())
    if P0 < 2:
        return None, None
    P = 3 * P0          # the candidate padded with zeros, as step 3 evaluates it: F can vanish beyond P0
    p_list = p_list or primes_below(1 << 28, 12)
    best, bestm, used = None, None, 0
    for p in p_list:
        if mp is None:
            r = 0
        else:
            r = _root_mod_p(mp, p)
            if r is None:
                continue

        def red(x):
            if isinstance(x, list):
                acc = 0
                for i, c in enumerate(x):
                    c = Fraction(c)
                    if c.denominator % p == 0:
                        raise ZeroDivisionError
                    acc += c.numerator * pow(c.denominator, -1, p) * pow(r, i, p)
                return acc % p
            c = Fraction(x)
            if c.denominator % p == 0:
                raise ZeroDivisionError
            return c.numerator * pow(c.denominator, -1, p) % p

        try:
            X = {}
            ca = red(cand["c"])
            X[a] = [0] * P
            if L < P:
                X[a][L] = ca
            for b in others:
                X[b] = [red(x) for x in cand["series"][str(b)][:P0]] + [0] * (P - P0)
        except ZeroDivisionError:
            continue

        def mul(u, w):
            return _pmul(u, w, p, P)

        pw = {i: [[1] + [0] * (P - 1)] for i in range(n)}

        def power(i, k):
            while len(pw[i]) <= k:
                pw[i].append(mul(pw[i][-1], X[i]))
            return pw[i][k]

        def ev(f):
            acc = [0] * P
            for e, c in f.items():
                t = [red(c)] + [0] * (P - 1)
                for i, k in enumerate(e):
                    if k:
                        t = mul(t, power(i, k))
                acc = [(u + w) % p for u, w in zip(acc, t)]
            return acc

        J = [[ev(_poly_deriv(f, b)) for b in others] for f in eqs]

        def det(M):
            if len(M) == 1:
                return M[0][0]
            acc = [0] * P
            for j in range(len(M)):
                minor = [row[:j] + row[j + 1:] for row in M[1:]]
                t = mul(M[0][j], det(minor))
                acc = [(u + (w if j % 2 == 0 else -w)) % p for u, w in zip(acc, t)]
            return acc

        d = det(J)
        o = next((k for k, x in enumerate(d) if x), None)
        if o is not None:
            best = o if best is None else min(best, o)
        m = min((next((k for k, x in enumerate(ev(f)) if x), P) for f in eqs), default=P)
        bestm = m if bestm is None else min(bestm, m)
        used += 1
        if used >= 2:
            break
    return bestm, best


def _cand_mod_p(cand: dict, p: int, r):
    """The candidate's x_a coefficient and series modulo p, with the field generator sent to the root r of its
    minimal polynomial mod p (r = 0 for Q).  Raises ZeroDivisionError at a prime dividing a denominator."""
    def red(x):
        if isinstance(x, list):
            acc = 0
            for i, c in enumerate(x):
                c = Fraction(c)
                if c.denominator % p == 0:
                    raise ZeroDivisionError
                acc += c.numerator * pow(c.denominator, -1, p) * pow(r, i, p)
            return acc % p
        c = Fraction(x)
        if c.denominator % p == 0:
            raise ZeroDivisionError
        return c.numerator * pow(c.denominator, -1, p) % p
    ca = red(cand["c"])
    ser = {int(b): [red(x) for x in v] for b, v in cand["series"].items()}
    return ca, ser, red


def _split_primes(cand: dict, count: int = 2, p_list=None):
    """Primes (below 2^28) at which the candidate's minimal polynomial has a root, with that root."""
    mp = [Fraction(x) for x in cand["minpoly"]] if cand.get("minpoly") else None
    out = []
    for p in p_list or primes_below(1 << 28, 24):
        r = 0 if mp is None else _root_mod_p(mp, p)
        if r is None:
            continue
        out.append((p, r))
        if len(out) >= count:
            break
    return out


def hensel_simulate(eqs, cand: dict, p_list=None, max_unc: int = 8, min_prec: int = 8,
                    max_prec: int = 512) -> dict:
    """Run step 3's certification loop (ps_lift._lift: evaluate F and J, uncertified Newton steps while
    e < m < 2e + 1, then the Hensel condition (T) m >= 2e + 1) on the candidate modulo two primes at which its
    field has a root, with the same precisions and limits.  ok: (T) was reached at both primes, so step 3 is
    expected to certify the candidate as it stands; otherwise m, e and the reason at the first failure.  A
    prediction (orders can only rise modulo p), which replaces the rule m > e of hensel_orders: that rule
    missed seed 4's rational branch at order 28 ((m, e) = (14, 11): Newton's steps do not converge there)."""
    n, a, L = cand["n"], cand["a"], cand["L"]
    others = [b for b in range(n) if b != a]
    P0 = max(len(v) for v in cand["series"].values())
    res = []
    for p, r in _split_primes(cand, 2, p_list):
        try:
            ca, ser, red = _cand_mod_p(cand, p, r)
            F = [{e: red(c) for e, c in f.items()} for f in eqs]
            DF = [[{e: red(c) for e, c in _poly_deriv(f, b).items()} for b in others] for f in eqs]
        except ZeroDivisionError:
            continue
        y = {b: list(ser[str(b)] if str(b) in ser else ser.get(b, [])) for b in others}

        def mul(u, w, P):
            return _pmul(u[:P], w[:P], p, P) + [0] * max(0, P - len(u) - len(w) + 1)

        def evaluate(y, P, PJ=None):
            X = {a: [0] * P}
            if L < P:
                X[a][L] = ca
            for b in others:
                X[b] = (y[b] + [0] * P)[:P]
            pw = {i: [[1] + [0] * (P - 1)] for i in range(n)}

            def power(i, k):
                while len(pw[i]) <= k:
                    pw[i].append(mul(pw[i][-1], X[i], P)[:P])
                return pw[i][k]

            def ev(f, Q):
                acc = [0] * Q
                for e, c in f.items():
                    if not c:
                        continue
                    t = [c] + [0] * (Q - 1)
                    for i, k in enumerate(e):
                        if k:
                            t = mul(t, power(i, k)[:Q], Q)[:Q]
                    acc = [(u + w) % p for u, w in zip(acc, t)]
                return acc
            fv = [ev(f, P) for f in F]
            Q = P if PJ is None else PJ
            J = [[ev(d, Q) for d in row] for row in DF]
            return fv, J

        def det(M, Q):
            if len(M) == 1:
                return M[0][0][:Q]
            acc = [0] * Q
            for j in range(len(M)):
                minor = [row[:j] + row[j + 1:] for row in M[1:]]
                t = mul(M[0][j], det(minor, Q), Q)[:Q]
                acc = [(u + (w if j % 2 == 0 else -w)) % p for u, w in zip(acc, t)]
            return acc

        def order(x):
            return next((k for k, c in enumerate(x) if c), None)

        def sinv(u, Q):
            return _series_div_unit([1] + [0] * (Q - 1), u, p, Q)

        prec = max(2 * P0, min_prec)
        unc = 0
        out = None
        while out is None:
            fv, J = evaluate(y, prec)
            m = min((order(x) if order(x) is not None else prec) for x in fv)
            d = det(J, prec)
            e = order(d)
            if e is None:
                if prec >= max_prec:
                    out = {"ok": False, "m": m, "e": None, "reason": "det J vanishes to the precision"}
                    break
                prec = min(2 * prec, max_prec)
                continue
            if m >= 2 * e + 1:
                out = {"ok": True, "m": m, "e": e, "steps": unc}
                break
            if m == prec and prec < max_prec:
                prec = min(max(2 * prec, 2 * e + 2), max_prec)
                continue
            if m <= e or unc >= max_unc or m == prec:
                out = {"ok": False, "m": m, "e": e, "steps": unc,
                       "reason": "order of F %d, order of det J %d, need %d" % (m, e, 2 * e + 1)}
                break
            if prec < 4 * (m - e) + e:
                prec = 4 * (m - e) + e
                continue
            # step 3's uncertified Newton step y - adj(J) F / det J, correct to t = prec - e terms
            t = prec - e
            rr = t - (m - e)
            if rr > 0:
                Jr = [[x[:rr + e] for x in row] for row in J]
                dd = det(Jr, rr + e)
                if order(dd) != e:
                    out = {"ok": False, "m": m, "e": e, "steps": unc, "reason": "det J order changed"}
                    break
                u = sinv(dd[e:e + rr] + [0] * max(0, rr - len(dd[e:e + rr])), rr)
                fs = [(x[m:m + rr] + [0] * rr)[:rr] for x in fv]
                k = len(others)
                Ja = [[x[:rr] for x in row] for row in Jr]
                num = []
                for j in range(k):           # (adj J) F' : j-th entry = sum_i cofactor(i, j) F'_i
                    acc = [0] * rr
                    for i in range(k):
                        minor = [row[:j] + row[j + 1:] for ii, row in enumerate(Ja) if ii != i]
                        cof = det(minor, rr) if minor else [1] + [0] * (rr - 1)
                        sg = 1 if (i + j) % 2 == 0 else -1
                        t2 = mul(cof, fs[i], rr)[:rr]
                        acc = [(x + sg * w) % p for x, w in zip(acc, t2)]
                    num.append(acc)
                for j, b in enumerate(others):
                    dl = mul(num[j], u, rr)[:rr]
                    delta = [0] * (m - e) + dl
                    yb = (y[b] + [0] * t)[:t]
                    y[b] = [(x - w) % p for x, w in zip(yb, (delta + [0] * t)[:t])]
            else:
                for b in others:
                    y[b] = (y[b] + [0] * t)[:t]
            unc += 1
            prec = max(prec, 2 * e + 2)
        out["prime"] = p
        res.append(out)
    if not res:
        return {"ok": False, "reason": "no usable prime", "m": None, "e": None}
    bad = [r for r in res if not r["ok"]]
    return dict(bad[0] if bad else res[0], primes=len(res))


def _embedded_root(K):
    """The complex number that K's embedding picks among the roots of its modulus (double precision)."""
    if getattr(K, "d", 1) == 1:
        return 0j
    mod = [float(Fraction(c)) for c in K.mod]
    roots = np.roots(list(reversed(mod)))
    emb = K.embedding
    if emb is None:
        return complex(roots[0])
    if emb[0] == "real":
        z = (float(Fraction(emb[1])) + float(Fraction(emb[2]))) / 2
    else:
        z = complex(float(Fraction(emb[1])), float(Fraction(emb[2])))
    return complex(min(roots, key=lambda r: abs(r - z)))


def _numeric(K, x, w):
    cs = list(x)
    acc = 0j
    for c in reversed(cs):
        acc = acc * w + float(Fraction(c))
    return acc


def _same_up_to_rotation(A, B, terms: int = 10, tol: float = 1e-7) -> bool:
    """Numerically: is B(tau) = A(zeta tau) for some zeta with zeta^L = c_B / c_A (the reparametrizations
    that keep x_a = c tau^L)?  Used only to merge entries (a wrong merge can only lower the count)."""
    if (A["a"], A["L"]) != (B["a"], B["L"]):
        return False
    L = A["L"]
    if abs(A["c"]) == 0 or abs(B["c"]) == 0:
        return False
    r = (B["c"] / A["c"]) ** (1.0 / L)
    for k in range(L):
        z = r * np.exp(2j * np.pi * k / L)
        ok = True
        for b in A["series"]:
            sa, sb = A["series"][b], B["series"].get(b)
            if sb is None:
                ok = False
                break
            scale = max([abs(x) for x in sa[:terms]] + [abs(x) for x in sb[:terms]] + [1.0])
            for j in range(min(terms, len(sa), len(sb))):
                if abs(sb[j] - sa[j] * z ** j) > tol * scale * max(1.0, abs(z) ** j):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return True
    return False


def completeness_check(branches, lam, bound: int, same_branch=None, N: Optional[int] = None) -> dict:
    """Certify that a list of certified branches (step 3's LiftedBranch objects, or anything with the same
    attributes: n, a, L, c, K with is_zero/add/scal/mod/embedding/d, label, exact and series(N)) holds every
    branch of C at 0, without using W.

    The count.  y = sum lam_i x_i is a parameter of C at 0 (choose_parameter).  For distinct branches B_1..B_r
    of C at 0 over C, sum ord_y(B_i) <= e(y; O_C) <= dim_Q O/(I + y) (multiplicity of a one-dimensional local
    ring: each branch counts its order of y once, times the length of O_C at its prime; and e(y; M) =
    dim M/yM - dim (0 :_M y)).  And for a prime p that divides no denominator of I and lam,
    dim_Q O/(I + y) <= dim_{F_p} F_p[[x]]/(I + y): Z_p[[x]]/(I + y) is generated over Z_p by that many
    elements (Nakayama), and the local algebra at 0 over Q_p is a quotient of a direct factor of its tensor
    with Q_p.  So `bound` = dim_{F_p} at any such prime (mu: every prime used by weierstrass_data finds it) is
    an upper bound, and branches with sum ord_y = bound are all of them (and then C is reduced and
    Cohen-Macaulay at 0, and y is transversal).

    Counting each complex branch once.  An entry is one embedding of its field; two entries are one branch
    when one parametrization is the other after tau -> zeta tau with zeta^L = c'/c (the only changes of
    parameter that keep x_a = c tau^L): the two halves tau > 0, tau < 0 of a real branch, and the L
    conjugates of a ramified Puiseux cycle (case 17 of run5d: a field of degree 12 whose 12 embeddings are
    4 branches with ord_y = 3).  This is tested numerically on the first exact terms (double precision); a
    wrong merge can only lower the sum (then complete is False), a missed one raises it above the bound
    (overcount), so neither can give a false "complete".  same_branch (step 3's ps_lift.same_branch, if
    given) is checked on top: two representatives it calls equal are reported in "same".  ord_y is read from
    the exact terms (N, default each branch's own exact count).

    Returns {"sum", "bound", "complete", "orders", ...}; complete is True only when the sum equals the bound,
    every order was found within the exact terms and no two representatives coincide.  sum > bound means two
    entries are one branch (or the bound's prime is bad)."""
    num = []
    for br in branches:
        K = br.K
        M = N or br.exact
        S = br.series(M)
        w = _embedded_root(K)
        ent = {"a": br.a, "L": br.L, "c": _numeric(K, br.c, w), "br": br, "S": S, "M": M,
               "series": {b: [_numeric(K, x, w) for x in S[b][:12]] for b in S if b != br.a}}
        num.append(ent)
    rep = list(range(len(num)))

    def find(i):
        while rep[i] != i:
            rep[i] = rep[rep[i]]
            i = rep[i]
        return i
    for i in range(len(num)):
        for j in range(i):
            if find(i) != find(j) and _same_up_to_rotation(num[find(j)], num[i]):
                rep[find(i)] = find(j)
    reps = [num[i] for i in range(len(num)) if find(i) == i]
    dup = []
    if same_branch is not None:
        for i in range(len(reps)):
            for j in range(i + 1, len(reps)):
                if same_branch(reps[i]["br"], reps[j]["br"]):
                    dup.append((reps[i]["br"].label, reps[j]["br"].label))
    orders = []
    undetermined = []
    for ent in reps:
        br, S, M = ent["br"], ent["S"], ent["M"]
        K = br.K
        found = None
        for k in range(M):
            acc = K.zero
            for i, c in enumerate(lam):
                if c:
                    acc = K.add(acc, K.scal(Fraction(c), S[i][k]))
            if not K.is_zero(acc):
                found = k
                break
        if found is None:
            undetermined.append(br.label)
        orders.append({"label": br.label, "y_order": found,
                       "entries": sum(1 for i in range(len(num)) if find(i) == num.index(ent))})
    total = sum(o["y_order"] or 0 for o in orders)
    complete = not undetermined and not dup and total == bound
    return {"sum": total, "bound": bound, "complete": complete, "branches_counted": len(reps),
            "entries": len(branches), "orders": orders, "undetermined": undetermined, "same": dup,
            "overcount": total > bound}


class TruncationTooLow(ArithmeticError):
    """Some root of W_K could not be isolated (root isolation check) up to K_max."""

    def __init__(self, msg, checks):
        super().__init__(msg)
        self.checks = checks


def _branches_at(data: dict, lam, a_par: int, a_out: int, n: int, maxdeg):
    """Branches and candidates from Weierstrass data (both signs of y), with the root isolation check of
    every branch.  Returns (cands, records, isolation list)."""
    K = data["K"]
    cands, exps_all, isos = [], [], []
    mu = data["mu"] if "W" not in data else len(data["W"]) - 1
    base = data.get("_newton_records")
    for sigma in (1, -1):
        try:
            if base is not None:
                recs = base if sigma == 1 else _flip_sign(base, -1)
            else:
                recs = newton_branches(data, sigma, base=base)
                if sigma == 1:
                    base = recs
        except NeedsPuiseux:
            recs = None
        if recs is not None:
            if sum(r["field_degree"] for r in recs) != mu:
                raise ArithmeticError("Newton route found %d roots of a W of degree %d"
                                      % (sum(r["field_degree"] for r in recs), mu))
            for r in recs:
                iso = dict(r["isolation"], sigma=sigma, route="newton", slope=r["slope"],
                           field_degree=r["field_degree"])
                isos.append(iso)
                rec = {"route": "newton", "sigma": sigma, "fr": 1, "slope": r["slope"],
                       "minpoly": [str(x) for x in r["minpoly"]] if r["minpoly"] else None,
                       "order_of_W_Y": max((c or {}).get("v", -1) for c in r["coords"].values()),
                       "terms_kept": r["keep"], "isolation": iso}
                exps_all.append(rec)
                if any(c is None for c in r["coords"].values()):
                    continue
                xs = {b: c["ser"] for b, c in r["coords"].items()}
                cands += candidates_from_series(r["field"], r["minpoly"], 1, sigma, xs, r["keep"], lam, a_par,
                                                a_out, n=n, complex_ok=(sigma == 1),
                                                label="edge slope %d, field degree %d (y = %+d tau)"
                                                      % (r["slope"], r["field_degree"], sigma))
            continue
        exps = puiseux_branches(data, sigma=sigma, maxdeg=maxdeg)
        for e in exps:
            iso = dict(isolation_of_expansion(e, data["W"], K), sigma=sigma, route="singular puiseux",
                       minpoly=e["minpoly"])
            isos.append(iso)
            exps_all.append(dict({k: v for k, v in e.items() if k != "coords"}, route="singular puiseux",
                                 order_of_W_Y=max((c or {}).get("v", -1) for c in e["coords"].values()),
                                 isolation=iso))
        cands += candidates_from_expansions(exps, K, lam, a_par, a_out, n=n, complex_ok=(sigma == 1))
    return cands, exps_all, isos


def candidates(gens: str, a_par: Optional[int] = None, K: Optional[int] = None,
               ell: Optional[Dict[int, int]] = None, a_out: int = 0, lam=None, n: int = 4,
               scale="auto", procs: int = 4, log=None, data: Optional[dict] = None, maxdeg=None,
               auto_K: bool = True, K_max: int = 160, min_terms: int = 8, eqs=None, hensel: str = "simulate",
               route: str = "auto", avoid=()):
    """The whole of step 2.  Every choice can be given or left to the checks below (None / "auto"):

    * the parameter y = sum lam_i x_i (lam, a_par): choose_parameter (transversal: dim O/(I + y) = e);
    * the linear form l (ell): choose_linear_form (separates the fibre: disc W != 0 at the order checked);
    * the rescaling (scale="auto"): detect_scale on order-8 data, kept only if it lowers the heights;
    * the truncation order K: starts at max(K, ceil(disc order / mu) + min_terms + 1) and is raised until every
      root passes isolation_check (no merged branches) and keeps >= min_terms terms (auto_K; K_max caps it, and
      the search for the linear form; 5D seed 6's 4-variable facet curve separates its 10 points only between
      orders 81 and 128, discriminant order 440).
    * with eqs (step 1's n - 1 equations): K is also raised until hensel_simulate predicts that step 3
      certifies every candidate (hensel="simulate"; "reachable" and "strict" are the older rules).
    * route: "auto" (modular_branches when every Newton edge is simple, else W over Q), "modular", "exact"
      (W over Q always, the earlier behaviour).

    Returns (candidates, branch records, data); data["checks"] records every choice and check.  Raises
    TruncationTooLow when some root is still not isolated at K_max (or at K, with auto_K False)."""
    checks = {"K_history": [], "seconds": {}}
    sec = checks["seconds"]
    tstart = time.time()
    data_given = data
    if data is not None:
        lam = lam if lam is not None else data.get("lam")
        a_par = a_par if a_par is not None else data["a"]
        ell = ell or data["ell"]
        K = K or data["K"]
    if lam is None and a_par is None:
        t0 = time.time()
        par = choose_parameter(gens, n=n, avoid=tuple(avoid))
        sec["parameter"] = time.time() - t0
        checks["parameter"] = par
        lam, a_par = par["lam"], par["a"]
        if log:
            log("parameter: y = %s (local degree %d = multiplicity %d)" % (lam, par["mu"], par["multiplicity"]))
    elif a_par is None:
        a_par = max(i for i, c in enumerate(lam) if c == 1)
    disc = None
    if ell is None:
        t0 = time.time()
        Kc = max(K or 16, 16)
        while True:
            ch = choose_linear_form(gens, a_par, Kc, lam, n=n)
            if ch["ell"] is not None or Kc >= K_max:
                break
            Kc = min(K_max, (3 * Kc + 1) // 2)
        checks["linear_form"] = ch
        if ch["ell"] is None:
            raise ArithmeticError("no separating linear form found up to order %d" % Kc)
        ell, disc = ch["ell"], ch["disc_order"]
        sec["linear_form"] = time.time() - t0
        if log:
            log("linear form: l = %s (discriminant order %d, seen at order %d)" % (ell, disc, Kc))
    if K is None:
        mu0 = checks.get("parameter", {}).get("mu") or checks.get("linear_form", {}).get("mu") or 1
        K = max(16, (disc // mu0 if disc else 0) + min_terms + 1)
    while True:
        modular_done = False
        if (data is None or data["K"] != K) and route in ("auto", "modular") and data_given is None:
            t0 = time.time()
            try:
                md = modular_branches(gens, a_par, K, ell, lam=lam, n=n, procs=procs, log=log)
                data = {"a": a_par, "K": K, "ell": ell, "lam": lam, "mu": md["mu"], "B0": md["B0"],
                        "primes": md["primes"], "route": "modular", "_newton_records": md["records"],
                        "self_check": {"local_degree_bound": md["mu"], "primes_with_that_degree": md["primes"],
                                       "primes_skipped": md["skipped"],
                                       "fresh_primes_agreeing": "last batch of %d" % 8}}
                modular_done = True
            except NeedsPuiseux as ex:
                if route == "modular":
                    raise
                checks.setdefault("route_notes", []).append("K = %d: %s, exact W instead" % (K, ex))
            sec["modular_K%d" % K] = time.time() - t0
            checks["self_check"] = data.get("self_check") if modular_done else checks.get("self_check")
        if not modular_done and (data is None or data["K"] != K or "W" not in data):
            if scale == "auto":
                t0 = time.time()
                d8 = weierstrass_data(gens, a_par, 8, ell, lam=lam, n=n, procs=procs)
                sc = detect_scale(d8)
                checks["scale"] = sc
                scale = sc["scale"]
                sec["scale"] = time.time() - t0
                if log:
                    log("rescaling: %s" % {k: v for k, v in sc.items() if k != "primes"})
            t0 = time.time()
            data = weierstrass_data(gens, a_par, K, ell, lam=lam, n=n, procs=procs, scale=scale, log=log)
            sec["weierstrass_K%d" % K] = time.time() - t0
            checks["self_check"] = data.get("self_check")
        t0 = time.time()
        cands, exps_all, isos = _branches_at(data, lam, a_par, a_out, n, maxdeg)
        sec["branches_K%d" % K] = time.time() - t0
        t0 = time.time()
        bad = [i for i in isos if not i.get("ok")]
        short = [i for i in isos if i.get("ok") and i["K"] * i["fr"] - i["v"] - 1 < min_terms]
        jac_short = []
        if eqs is not None and not bad:
            seen = set()
            for cd in cands:
                key = (cd["label"].split(" tau<0")[0], cd.get("minpoly") and tuple(cd["minpoly"]))
                if key in seen:
                    continue
                seen.add(key)
                terms = min(len(v) for v in cd["series"].values())
                if hensel == "simulate":
                    sim = hensel_simulate(eqs, cd)
                    if not sim["ok"]:
                        m, e = sim.get("m"), sim.get("e")
                        # one more term of the candidate raises m by about one, and each Newton step at
                        # most doubles m - e: half of the shortfall, at least 2 (one more round if short;
                        # a quarter took four rounds on 5D seed 6's facet curve)
                        miss = None if e is None or m is None else max(2, (2 * e + 1 - m) // 2 + 1)
                        jac_short.append({"label": cd["label"], "m": m, "e": e, "terms": terms,
                                          "missing": miss, "reason": sim.get("reason")})
                    continue
                m, e = hensel_orders(eqs, cd)
                target = None if e is None else (2 * e + 1 if hensel == "strict" else e + 1)
                if e is None or m is None or m < target:
                    jac_short.append({"label": cd["label"], "m": m, "e": e, "terms": terms,
                                      "missing": None if e is None or m is None else target - m})
            checks.setdefault("jacobian", []).append({"K": K, "short": jac_short})
        sec["hensel_K%d" % K] = time.time() - t0
        checks["K_history"].append({"K": K, "primes": data.get("primes"), "not_isolated": len(bad),
                                    "too_few_terms": len(short), "roots_checked": len(isos),
                                    "too_few_for_hensel": len(jac_short)})
        if log:
            log("K = %d: %d branch records, %d not isolated, %d with fewer than %d terms"
                % (K, len(isos), len(bad), len(short), min_terms))
        if not bad and not short and not jac_short:
            break
        if not auto_K or K >= K_max:
            checks["isolation"] = isos
            data["checks"] = checks
            if bad:
                raise TruncationTooLow("%d branch(es) not isolated at K = %d: %s"
                                       % (len(bad), K, bad[0].get("reason")), checks)
            break                                   # isolated, only short: return what there is
        need = K
        for i in bad + short:
            v = i.get("v") or 0
            dm = Fraction(i.get("d_max", "0"))
            need = max(need, math.ceil((v + dm + 1) / i["fr"]) + 1, math.ceil((v + 1 + min_terms) / i["fr"]))
        for j in jac_short:
            need = max(need, K + (j["missing"] + 1 if j["missing"] is not None else j["terms"] + 2))
        # the orders measured at this K give the order needed; a merged root (not isolated) gives no reliable
        # estimate, so then K grows by at least a quarter
        K = min(K_max, max(need, K + 1, (5 * K + 3) // 4 if bad else 0))
    checks["isolation"] = isos
    checks["all_isolated"] = all(i.get("ok") for i in isos)
    sec["total"] = time.time() - tstart
    data["checks"] = checks
    return cands, exps_all, data


def data_to_json(data: dict) -> dict:
    d = dict(data)
    d.pop("_newton_records", None)
    if "W" not in data:                       # modular route: W was never formed over Q
        d["ell"] = {str(k): v for k, v in data["ell"].items()}
        d.pop("checks", None)
        return d
    d["W"] = [[str(x) for x in r] for r in data["W"]]
    d["g"] = {str(b): [[str(x) for x in r] for r in v] for b, v in data["g"].items()}
    d["ell"] = {str(k): v for k, v in data["ell"].items()}
    d.pop("checks", None)
    return d


def data_from_json(d: dict) -> dict:
    d = dict(d)
    d["W"] = [[Fraction(x) for x in r] for r in d["W"]]
    d["g"] = {int(b): [[Fraction(x) for x in r] for r in v] for b, v in d["g"].items()}
    d["ell"] = {int(k): v for k, v in d["ell"].items()}
    d["B0"] = [tuple(m) for m in d["B0"]]
    return d
