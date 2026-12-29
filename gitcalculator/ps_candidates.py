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


def local_matrices(gens: str, a: int, K: int, p: int, n: int = 4, lam=None, timeout: float = 1800):
    """Multiplication matrices of x_b (b != a) on A_K = O/(I + y^K) over F_p[s]/(s^K), y = sum lam_i x_i
    (lam = None: y = x_a).  gens: Singular string of the generators of I in x1..xn.  Returns (mats, B0, info),
    mats[b] of shape (mu, mu, K) with mats[b][i, j, k] the coefficient of s^k m_i in x_b m_j."""
    xs = ["x%d" % (i + 1) for i in range(n)]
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
    Tinv = None
    if not product:
        S = np.zeros((N, N), dtype=np.int64)
        for i, e in enumerate(B):
            S[:, i] = vec(L.nf({shift(e, a): 1}))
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
            V[:, j] = vec(L.nf({shift(m, b): 1}))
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
    acc, mod, prev, B0, bs, done = None, 1, None, None, None, 0
    t0 = time.time()
    with Pool(procs) as pool:
        for start in range(0, len(P), procs):
            batch = P[start:start + procs]
            for p, B0p, flat, bsp, dt in pool.map(_one_prime, [(gens, a, K, q, lam, ell, n) for q in batch]):
                if B0 is None:
                    B0, bs = B0p, bsp
                elif B0p != B0:
                    continue                       # another fibre basis modulo this prime: skipped
                if acc is None:
                    acc, mod = flat, p
                else:
                    acc = [r + mod * ((x - r) * pow(mod, -1, p) % p) for r, x in zip(acc, flat)]
                    mod *= p
                done += 1
            mu = len(B0)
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
                return {"a": a, "K": K, "ell": ell, "lam": lam, "W": W, "g": g, "B0": B0, "mu": mu,
                        "primes": done, "seconds": time.time() - t0}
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
proc doexp(poly phi, int fr, int N, list gs, poly W)
{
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
                   "sigma": sigma, "coords": {}}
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


def newton_branches(data: dict, sigma: int = 1) -> List[dict]:
    """Branches of W(sigma s, Y) at 0 when every edge of its Newton polygon (Y-degree against s-order) has an
    integer slope q and a squarefree edge polynomial: each root c of an irreducible edge factor lifts to the
    unique Y = s^q Z(s), Z(0) = c, by Newton's method in Q(c)[[s]] (W(s, s^q Z) / s^v0 has c as a simple root
    at s = 0).  Then x_b = g_b / W_Y along it.  No field extension beyond Q(c) and no ramification (fr = 1).
    Raises NeedsPuiseux otherwise.  Coefficients of s^0 .. s^(K - v - 2) are kept (v = order of W_Y)."""
    W, g, K = data["W"], data["g"], data["K"]
    mu = len(W) - 1
    if sigma == -1:
        W = [[c * (-1) ** k for k, c in enumerate(r)] for r in W]
        g = {b: [[c * (-1) ** k for k, c in enumerate(r)] for r in v] for b, v in g.items()}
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
            P = K - v0 + 2
            S = _Ser(F, P)
            Wh = []
            for j in range(mu + 1):
                row = [F.zero] * P
                for k, c in enumerate(W[j]):
                    e = k + q * j - v0
                    if 0 <= e < P and c:
                        row[e] = F.add(row[e], F.scal(c, F.one))
                Wh.append(row)

            def ev(Z, rows):
                acc = [F.zero] * P
                for r in reversed(rows):
                    acc = S.mul(acc, Z)
                    acc = [F.add(a, b) for a, b in zip(acc, r)]
                return acc

            dWh = [[F.scal(Fraction(j), x) for x in Wh[j]] for j in range(1, mu + 1)]
            Z = [c0] + [F.zero] * (P - 1)
            for _ in range(max(2, P.bit_length() + 1)):
                Z = [F.sub(a, b) for a, b in zip(Z, S.mul(ev(Z, Wh), S.inv(ev(Z, dWh))))]
            Pf = K + 40
            S2 = _Ser(F, Pf)
            phi = [F.zero] * Pf
            for k, z in enumerate(Z):
                if k + q < K:
                    phi[k + q] = z

            def evp(rows):
                acc = [F.zero] * Pf
                for r in reversed(rows):
                    acc = S2.mul(acc, phi)
                    rr = [F.scal(c, F.one) for c in r] + [F.zero] * (Pf - len(r))
                    acc = [F.add(a, b) for a, b in zip(acc, rr)]
                return acc

            WY = evp([[Fraction(j) * c for c in W[j]] for j in range(1, mu + 1)])
            v = next(k for k, x in enumerate(WY) if not F.is_zero(x))
            coords = {}
            Sx = _Ser(F, K)
            for b, gb in g.items():
                G = evp(gb)
                vg = next((k for k, x in enumerate(G) if not F.is_zero(x)), Pf)
                if vg < v:
                    coords[b] = None
                    continue
                coords[b] = {"v": v, "ser": Sx.mul(G[v:v + K], Sx.inv(WY[v:v + K]))}
            recs.append({"fr": 1, "sigma": sigma, "slope": q, "minpoly": mp, "field": F, "coords": coords,
                         "field_degree": len(fac) - 1, "keep": K - v - 1})
    return recs


def candidates(gens: str, a_par: int, K: int, ell: Dict[int, int], a_out: int, lam=None, n: int = 4,
               scale=None, procs: int = 4, log=None, data: Optional[dict] = None, maxdeg=None):
    """The whole of step 2: Weierstrass data, Puiseux expansions for y = +-tau^e, candidates (complex ones
    from y > 0 only; real half-branches from both signs)."""
    if data is None:
        data = weierstrass_data(gens, a_par, K, ell, lam=lam, n=n, procs=procs, scale=scale, log=log)
    cands, exps_all = [], []
    for sigma in (1, -1):
        try:
            recs = newton_branches(data, sigma)
        except NeedsPuiseux:
            recs = None
        if recs is not None:
            for i, r in enumerate(recs):
                if any(c is None for c in r["coords"].values()):
                    continue
                xs = {b: c["ser"] for b, c in r["coords"].items()}
                cands += candidates_from_series(r["field"], r["minpoly"], 1, sigma, xs, r["keep"], lam, a_par,
                                                a_out, n=n, complex_ok=(sigma == 1),
                                                label="edge slope %d, field degree %d (y = %+d tau)"
                                                      % (r["slope"], r["field_degree"], sigma))
                exps_all.append({"route": "newton", "sigma": sigma, "fr": 1, "slope": r["slope"],
                                 "minpoly": [str(x) for x in r["minpoly"]] if r["minpoly"] else None,
                                 "order_of_W_Y": max((c or {}).get("v", -1) for c in r["coords"].values()),
                                 "terms_kept": r["keep"]})
            continue
        exps = puiseux_branches(data, sigma=sigma, maxdeg=maxdeg)
        cands += candidates_from_expansions(exps, K, lam, a_par, a_out, n=n, complex_ok=(sigma == 1))
        exps_all += [dict({k: v for k, v in e.items() if k != "coords"}, route="singular puiseux",
                          order_of_W_Y=max((c or {}).get("v", -1) for c in e["coords"].values()))
                     for e in exps]
    return cands, exps_all, data


def data_to_json(data: dict) -> dict:
    d = dict(data)
    d["W"] = [[str(x) for x in r] for r in data["W"]]
    d["g"] = {str(b): [[str(x) for x in r] for r in v] for b, v in data["g"].items()}
    d["ell"] = {str(k): v for k, v in data["ell"].items()}
    return d


def data_from_json(d: dict) -> dict:
    d = dict(d)
    d["W"] = [[Fraction(x) for x in r] for r in d["W"]]
    d["g"] = {int(b): [[Fraction(x) for x in r] for r in v] for b, v in d["g"].items()}
    d["ell"] = {int(k): v for k, v in d["ell"].items()}
    d["B0"] = [tuple(m) for m in d["B0"]]
    return d
