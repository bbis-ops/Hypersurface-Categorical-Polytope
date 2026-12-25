/* gitcalculator browser engine.
 *
 * An independent, exact implementation of the face-selection calculator in
 * JavaScript, so the calculator runs anywhere a page does. It mirrors
 * gitcalculator/certify.py, measure.py and counter.py, and the repository's
 * V.22 reduction, using BigInt rationals throughout. It does not run the
 * Python backend's numerical predictor; where the Python receipt reports
 * backend evidence, this engine reports its own exact evidence instead.
 * tests/test_gitcalculator.py checks it against the Python implementation.
 */
(function (global) {
  "use strict";

  // ===== exact rationals ======================================================
  function gcd(a, b) { if (a < 0n) a = -a; if (b < 0n) b = -b; while (b) { const r = a % b; a = b; b = r; } return a; }
  class Q {
    constructor(n, d = 1n) {
      if (d === 0n) throw new RangeError("division by zero");
      if (d < 0n) { n = -n; d = -d; }
      const g = gcd(n, d) || 1n;
      this.n = n / g; this.d = d / g;
    }
    static of(v) {
      if (v instanceof Q) return v;
      if (typeof v === "bigint") return new Q(v);
      if (typeof v === "number") { if (!Number.isFinite(v)) throw new RangeError("numbers must be finite"); return Q.parse(String(v)); }
      return Q.parse(String(v));
    }
    static parse(text) {
      const s = String(text).trim();
      const frac = s.match(/^([+-]?\d+)\s*\/\s*(\d+)$/);
      if (frac) return new Q(BigInt(frac[1]), BigInt(frac[2]));
      const m = s.match(/^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/);
      if (!m || (m[2] === "" && (m[3] === undefined || m[3] === ""))) throw new SyntaxError(`not a number: ${s}`);
      const digits = (m[2] || "0") + (m[3] || "");
      let exp = (m[4] ? parseInt(m[4], 10) : 0) - (m[3] || "").length;
      let n = BigInt(digits), d = 1n;
      if (exp >= 0) n *= 10n ** BigInt(exp); else d = 10n ** BigInt(-exp);
      return new Q(m[1] === "-" ? -n : n, d);
    }
    add(o) { return new Q(this.n * o.d + o.n * this.d, this.d * o.d); }
    sub(o) { return new Q(this.n * o.d - o.n * this.d, this.d * o.d); }
    mul(o) { return new Q(this.n * o.n, this.d * o.d); }
    div(o) { if (o.n === 0n) throw new RangeError("division by zero"); return new Q(this.n * o.d, this.d * o.n); }
    neg() { return new Q(-this.n, this.d); }
    abs() { return this.n < 0n ? this.neg() : this; }
    pow(k) {
      if (k < 0) return Q.ONE.div(this.pow(-k));
      return new Q(this.n ** BigInt(k), this.d ** BigInt(k));
    }
    cmp(o) { const l = this.n * o.d, r = o.n * this.d; return l < r ? -1 : l > r ? 1 : 0; }
    eq(o) { return this.n === o.n && this.d === o.d; }
    lt(o) { return this.cmp(o) < 0; } le(o) { return this.cmp(o) <= 0; }
    gt(o) { return this.cmp(o) > 0; } ge(o) { return this.cmp(o) >= 0; }
    sign() { return this.n > 0n ? 1 : this.n < 0n ? -1 : 0; }
    isZero() { return this.n === 0n; }
    isInt() { return this.d === 1n; }
    floor() { const q = this.n / this.d; return (this.n < 0n && q * this.d !== this.n) ? q - 1n : q; }
    toString() { return this.d === 1n ? String(this.n) : `${this.n}/${this.d}`; }
    toNumber() {
      if (this.n === 0n) return 0;
      const neg = this.n < 0n, n = neg ? -this.n : this.n;
      // Small terms: one correctly rounded division.
      if (n <= 9007199254740991n && this.d <= 9007199254740991n) return Number(this.n) / Number(this.d);
      const k = 17 - (n.toString().length - this.d.toString().length);
      const scaled = k >= 0 ? (n * 10n ** BigInt(k)) / this.d : n / (this.d * 10n ** BigInt(-k));
      const v = k >= 0 ? Number(scaled) / Math.pow(10, k) : Number(scaled) * Math.pow(10, -k);
      return neg ? -v : v;
    }
  }
  Q.ZERO = new Q(0n); Q.ONE = new Q(1n); Q.MINUS_ONE = new Q(-1n);
  const label = (x) => (x == null ? null : x.toString());

  function log10Q(x) {
    const part = (b) => { const s = b.toString(); return Math.log10(Number(s.slice(0, 17))) + Math.max(0, s.length - 17); };
    return part(x.n < 0n ? -x.n : x.n) - part(x.d);
  }
  function floorDecimal(x, digits = 12) {
    if (x.sign() <= 0) return "0";
    const ten = (k) => (k >= 0 ? new Q(10n ** BigInt(k)) : new Q(1n, 10n ** BigInt(-k)));
    let e = x.n.toString().length - x.d.toString().length;
    while (ten(e).gt(x)) e--;
    while (ten(e + 1).le(x)) e++;
    const m = x.mul(ten(digits - 1 - e)).floor().toString();
    return `${m[0]}.${m.slice(1)}e${e >= 0 ? "+" : ""}${e}`;
  }

  // ===== expressions ==========================================================
  const FUNCTIONS = new Set(["sin", "cos", "exp", "log", "sqrt", "abs", "tanh", "atan"]);
  class NonPolynomial extends Error {}
  function parseExpression(text, dimension, allowParameter = false) {
    if (typeof text !== "string" || !text.trim()) throw new SyntaxError("expression must be a non-empty string");
    if (text.length > 20000) throw new SyntaxError("expression exceeds 20000 characters");
    const tokens = [];
    const re = /\s*(?:(\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?)|([A-Za-z_][A-Za-z_0-9]*)|(\*\*|[-+*/^(),]))/y;
    let pos = 0;
    while (pos < text.length) {
      if (/^\s*$/.test(text.slice(pos))) break;
      re.lastIndex = pos;
      const m = re.exec(text);
      if (!m) throw new SyntaxError(`cannot read the expression near "${text.slice(pos, pos + 12)}"`);
      pos = re.lastIndex;
      tokens.push(m[1] !== undefined ? { t: "num", v: m[1] } : m[2] !== undefined ? { t: "name", v: m[2] } : { t: "op", v: m[3] === "^" ? "**" : m[3] });
    }
    let i = 0;
    const peek = () => tokens[i], take = () => tokens[i++];
    const expect = (v) => { const tok = take(); if (!tok || tok.v !== v) throw new SyntaxError(`expected "${v}"`); };
    function atom() {
      const tok = take();
      if (!tok) throw new SyntaxError("unexpected end of expression");
      if (tok.t === "num") return { k: "num", v: Q.parse(tok.v) };
      if (tok.t === "op" && tok.v === "(") { const e = expr(); expect(")"); return e; }
      if (tok.t === "name") {
        if (peek() && peek().v === "(") {
          if (!FUNCTIONS.has(tok.v)) throw new SyntaxError(`unknown function ${tok.v}`);
          take(); const args = [expr()]; while (peek() && peek().v === ",") { take(); args.push(expr()); } expect(")");
          return { k: "fn", name: tok.v, args };
        }
        const x = tok.v.match(/^x(\d+)$/);
        if (x) { const index = parseInt(x[1], 10); if (index >= dimension) throw new SyntaxError(`${tok.v} exceeds the dimension ${dimension}`); return { k: "var", i: index }; }
        if (tok.v === "t" && allowParameter) return { k: "par" };
        if (tok.v === "t") throw new SyntaxError("the parameter t is only allowed in Sweep");
        if (tok.v === "pi" || tok.v === "e") return { k: "const", name: tok.v };
        throw new SyntaxError(`unknown name ${tok.v}`);
      }
      throw new SyntaxError(`unexpected "${tok.v}"`);
    }
    function power() { const base = atom(); if (peek() && peek().v === "**") { take(); return { k: "pow", a: base, b: unary() }; } return base; }
    function unary() { const tok = peek(); if (tok && (tok.v === "-" || tok.v === "+")) { take(); const a = unary(); return tok.v === "-" ? { k: "neg", a } : a; } return power(); }
    function term() { let left = unary(); while (peek() && (peek().v === "*" || peek().v === "/")) { const op = take().v; left = { k: op === "*" ? "mul" : "div", a: left, b: unary() }; } return left; }
    function expr() { let left = term(); while (peek() && (peek().v === "+" || peek().v === "-")) { const op = take().v; left = { k: op === "+" ? "add" : "sub", a: left, b: term() }; } return left; }
    const tree = expr();
    if (i !== tokens.length) throw new SyntaxError(`unexpected "${tokens[i].v}"`);
    return tree;
  }
  function constValue(node) {
    switch (node.k) {
      case "num": return node.v;
      case "neg": { const a = constValue(node.a); return a && a.neg(); }
      case "add": case "sub": case "mul": case "div": {
        const a = constValue(node.a), b = constValue(node.b);
        if (!a || !b) return null;
        return node.k === "add" ? a.add(b) : node.k === "sub" ? a.sub(b) : node.k === "mul" ? a.mul(b) : a.div(b);
      }
      case "pow": { const a = constValue(node.a), b = constValue(node.b); return a && b && b.isInt() ? a.pow(Number(b.n)) : null; }
      default: return null;
    }
  }
  function evalQ(node, point, t) {
    switch (node.k) {
      case "num": return node.v;
      case "var": return point[node.i];
      case "par": if (!t) throw new Error("no value for t"); return t;
      case "neg": return evalQ(node.a, point, t).neg();
      case "add": return evalQ(node.a, point, t).add(evalQ(node.b, point, t));
      case "sub": return evalQ(node.a, point, t).sub(evalQ(node.b, point, t));
      case "mul": return evalQ(node.a, point, t).mul(evalQ(node.b, point, t));
      case "div": return evalQ(node.a, point, t).div(evalQ(node.b, point, t));
      case "pow": { const k = constValue(node.b); if (!k || !k.isInt()) throw new NonPolynomial("non-integer exponent"); return evalQ(node.a, point, t).pow(Number(k.n)); }
      default: throw new NonPolynomial(`${node.name} is not rational`);
    }
  }
  function curvature(node) {
    const negate = (k) => (k === "convex" ? "concave" : k === "concave" ? "convex" : k);
    const add = (l, r) => { const ks = new Set([l, r]); ks.delete("constant"); if (!ks.size) return "constant"; if (ks.has("unknown") || (ks.has("convex") && ks.has("concave"))) return "unknown"; if (ks.size === 1 && ks.has("affine")) return "affine"; ks.delete("affine"); return [...ks][0]; };
    const scale = (k, f) => (f.isZero() ? "constant" : f.sign() > 0 ? k : negate(k));
    function walk(n) {
      if (constValue(n)) return "constant";
      switch (n.k) {
        case "var": return "affine";
        case "const": return "constant";
        case "neg": return negate(walk(n.a));
        case "add": return add(walk(n.a), walk(n.b));
        case "sub": return add(walk(n.a), negate(walk(n.b)));
        case "mul": { const fa = constValue(n.a), fb = constValue(n.b); if (fa) return scale(walk(n.b), fa); if (fb) return scale(walk(n.a), fb); return "unknown"; }
        case "div": { const f = constValue(n.b); return f && !f.isZero() ? scale(walk(n.a), Q.ONE.div(f)) : "unknown"; }
        case "pow": { const k = constValue(n.b); const base = walk(n.a); if (k && k.eq(Q.ONE)) return base; if (base === "affine" && k && k.isInt() && k.n >= 2n && k.n % 2n === 0n) return "convex"; return "unknown"; }
        default: return "unknown";
      }
    }
    return walk(node);
  }

  // ===== polynomials ==========================================================
  const MAX_MONOMIALS = 4096;
  const key = (e) => e.join(",");
  const exps = (k) => k.split(",").map(Number);
  const zeroKey = (m) => key(new Array(m).fill(0));
  function pconst(c, m) { const p = new Map(); if (!c.isZero()) p.set(zeroKey(m), c); return p; }
  function pvar(j, m) { const e = new Array(m).fill(0); e[j] = 1; return new Map([[key(e), Q.ONE]]); }
  function padd(a, b, sign = 1) {
    const r = new Map(a);
    for (const [k, v] of b) { const s = (r.get(k) || Q.ZERO).add(sign < 0 ? v.neg() : v); if (s.isZero()) r.delete(k); else r.set(k, s); }
    return r;
  }
  function pscale(a, c) { const r = new Map(); if (c.isZero()) return r; for (const [k, v] of a) r.set(k, v.mul(c)); return r; }
  function pmul(a, b) {
    const r = new Map();
    for (const [ka, va] of a) {
      const ea = exps(ka);
      for (const [kb, vb] of b) {
        const eb = exps(kb), k = key(ea.map((x, i) => x + eb[i]));
        const s = (r.get(k) || Q.ZERO).add(va.mul(vb));
        if (s.isZero()) r.delete(k); else r.set(k, s);
      }
    }
    if (r.size > MAX_MONOMIALS) throw new RangeError(`more than ${MAX_MONOMIALS} monomials`);
    return r;
  }
  function ppow(a, k, m) { let r = pconst(Q.ONE, m), base = a; while (k > 0) { if (k & 1) r = pmul(r, base); k >>= 1; if (k) base = pmul(base, base); } return r; }
  function isConstPoly(p, m) { return p.size === 0 || (p.size === 1 && p.has(zeroKey(m))); }
  function evalPoly(node, ctx) {
    const m = ctx.m;
    switch (node.k) {
      case "num": return pconst(node.v, m);
      case "var": return ctx.xs[node.i];
      case "par": if (!ctx.t) throw new Error("the parameter t is only allowed in Sweep"); return ctx.t;
      case "neg": return pscale(evalPoly(node.a, ctx), Q.MINUS_ONE);
      case "add": return padd(evalPoly(node.a, ctx), evalPoly(node.b, ctx));
      case "sub": return padd(evalPoly(node.a, ctx), evalPoly(node.b, ctx), -1);
      case "mul": return pmul(evalPoly(node.a, ctx), evalPoly(node.b, ctx));
      case "div": {
        const d = evalPoly(node.b, ctx);
        if (!isConstPoly(d, m)) throw new NonPolynomial("division by a non-constant");
        if (d.size === 0) throw new RangeError("division by zero");
        return pscale(evalPoly(node.a, ctx), Q.ONE.div(d.get(zeroKey(m))));
      }
      case "pow": {
        const k = constValue(node.b);
        if (!k || !k.isInt() || k.n < 0n) throw new NonPolynomial("exponents must be nonnegative integers");
        return ppow(evalPoly(node.a, ctx), Number(k.n), m);
      }
      default: throw new NonPolynomial(`${node.name} is not a polynomial`);
    }
  }
  function pevalQ(p, point) {
    let total = Q.ZERO;
    for (const [k, c] of p) { let term = c; exps(k).forEach((e, i) => { if (e) term = term.mul(point[i].pow(e)); }); total = total.add(term); }
    return total;
  }
  function floatPlan(p) { return [...p].map(([k, c]) => [c.toNumber(), exps(k)]); }
  function pevalF(plan, point) {
    let total = 0;
    for (const [c, e] of plan) { let term = c; for (let i = 0; i < e.length; i++) if (e[i]) term *= Math.pow(point[i], e[i]); total += term; }
    return total;
  }
  const wdeg = (e, w) => e.reduce((acc, a, i) => (a ? acc.add(w[i].mul(new Q(BigInt(a)))) : acc), Q.ZERO);
  function monomialText(e, axes) { return e.map((p, i) => (p ? (p === 1 ? axes[i] : `${axes[i]}^${p}`) : null)).filter(Boolean).join("·") || "1"; }
  function polyText(p, axes, limit = 12) {
    const items = [...p].map(([k, c]) => [exps(k), c]).filter(([, c]) => !c.isZero())
      .sort((a, b) => { const sa = a[0].reduce((x, y) => x + y, 0), sb = b[0].reduce((x, y) => x + y, 0); if (sa !== sb) return sa - sb; for (let i = 0; i < a[0].length; i++) if (a[0][i] !== b[0][i]) return a[0][i] - b[0][i]; return 0; });
    if (!items.length) return "0";
    const pieces = items.slice(0, limit).map(([e, c], index) => {
      const mag = c.abs(), body = monomialText(e, axes);
      const text = body === "1" ? label(mag) : mag.eq(Q.ONE) ? body : `${label(mag)}·${body}`;
      return index === 0 ? (c.sign() < 0 ? "-" : "") + text : ` ${c.sign() < 0 ? "-" : "+"} ${text}`;
    });
    if (items.length > limit) pieces.push(` + … (${items.length - limit} more)`);
    return pieces.join("");
  }
  const divides = (s, l) => s.some((x, i) => x !== l[i]) && s.every((x, i) => x <= l[i]);

  // ===== geometry =============================================================
  function parseSystem(text) {
    let raw;
    try { raw = JSON.parse(String(text).trim().replace(/\(/g, "[").replace(/\)/g, "]")); }
    catch { throw new SyntaxError("write the polyhedron as ([[a11, a12, …], …], [b1, …])"); }
    if (!Array.isArray(raw) || raw.length !== 2 || !Array.isArray(raw[0]) || !Array.isArray(raw[1])) throw new SyntaxError("write the polyhedron as ([[...]], [...])");
    const rows = raw[0].map((r) => r.map((v) => Q.of(v))), rhs = raw[1].map((v) => Q.of(v));
    if (!rows.length || rows.length !== rhs.length || new Set(rows.map((r) => r.length)).size !== 1) throw new SyntaxError("A must have one row per entry of b, all of equal length");
    if (rows[0].length > 6) throw new RangeError("dimension above 6 is not supported here");
    return { rows, rhs };
  }
  const dot = (a, b) => a.reduce((acc, x, i) => acc.add(x.mul(b[i])), Q.ZERO);
  function solveQ(A, b) {
    const n = A.length, M = A.map((r, i) => [...r, b[i]]);
    for (let c = 0; c < n; c++) {
      let p = c; while (p < n && M[p][c].isZero()) p++;
      if (p === n) return null;
      [M[c], M[p]] = [M[p], M[c]];
      const lead = M[c][c]; M[c] = M[c].map((v) => v.div(lead));
      for (let r = 0; r < n; r++) if (r !== c && !M[r][c].isZero()) { const f = M[r][c]; M[r] = M[r].map((v, j) => v.sub(f.mul(M[c][j]))); }
    }
    return M.map((r) => r[n]);
  }
  function* combinations(m, k, start = 0, acc = []) {
    if (acc.length === k) { yield acc.slice(); return; }
    for (let i = start; i < m; i++) { acc.push(i); yield* combinations(m, k, i + 1, acc); acc.pop(); }
  }
  function binom(m, k) { let r = 1; for (let i = 1; i <= k; i++) r = (r * (m - k + i)) / i; return r; }
  function vertexEnum(rows, rhs, limit = 6000) {
    const m = rows.length, n = rows[0].length;
    if (binom(m, n) > limit) return null;
    const found = [], seen = new Set();
    for (const subset of combinations(m, n)) {
      const x = solveQ(subset.map((i) => rows[i]), subset.map((i) => rhs[i]));
      if (!x) continue;
      const k = x.map(String).join("|");
      if (seen.has(k)) continue;
      if (rows.every((r, j) => dot(r, x).le(rhs[j]))) { seen.add(k); found.push(x); }
    }
    return found;
  }
  function fmFeasible(rows, bounds, budget = 6000) {
    const norm = (r, b) => { const s = r.find((a) => !a.isZero()); if (!s) return [r, b]; const f = s.abs(); return [r.map((a) => a.div(f)), b.div(f)]; };
    let system = new Map();
    const put = (map, r, b) => { const [rr, bb] = norm(r, b); const k = rr.map(String).join(","); const old = map.get(k); if (!old || bb.lt(old[1])) map.set(k, [rr, bb]); };
    rows.forEach((r, i) => put(system, r, bounds[i]));
    const n = rows[0].length;
    for (let k = n - 1; k >= 0; k--) {
      const all = [...system.values()], pos = all.filter(([r]) => r[k].sign() > 0), neg = all.filter(([r]) => r[k].sign() < 0);
      const next = new Map();
      all.filter(([r]) => r[k].isZero()).forEach(([r, b]) => put(next, r, b));
      for (const [p, pb] of pos) for (const [q, qb] of neg) {
        const fp = p[k], fq = q[k].neg();
        put(next, p.map((a, j) => a.div(fp).add(q[j].div(fq))), pb.div(fp).add(qb.div(fq)));
        if (next.size > budget) throw new RangeError("feasibility budget exceeded");
      }
      system = next;
      for (const [r, b] of system.values()) if (r.every((a) => a.isZero()) && b.sign() < 0) return false;
    }
    return [...system.values()].every(([r, b]) => !r.every((a) => a.isZero()) || b.sign() >= 0);
  }
  function isBounded(rows) {
    const n = rows[0].length;
    try {
      for (let i = 0; i < n; i++) for (const sign of [1, -1]) {
        const unit = new Array(n).fill(Q.ZERO); unit[i] = new Q(BigInt(-sign));
        if (fmFeasible([...rows, unit], [...rows.map(() => Q.ZERO), Q.MINUS_ONE])) return false;
      }
    } catch { return null; }
    return true;
  }

  // ===== the exact certificate ================================================
  const THEOREM = "docs/FORMAL_FACE_SELECTION.md";
  const LINKS = {
    standing: ["§0 Standing assumptions", `${THEOREM}#0-standing-assumptions`, "P is a bounded full-dimensional polyhedron; F and G are real analytic near v."],
    vertex: ["§1 Setup", `${THEOREM}#1-setup`, "v is a simple vertex; Φ(c) = v + Σ cᵢuᵢ identifies the orthant with the tangent cone."],
    transport: ["V.20 Feasible-chart transport", "docs/FORMAL_AMBIENT_FACE_TRANSPORT.md#statement", "The Newton data are the exact pullbacks D(c) = F(v) − F(Φ(c)) and R(c) = G(Φ(c)) − G(v)."],
    H0: ["Hypothesis 0 · global isolation", `${THEOREM}#2-global-isolation`, "v is the unique maximizer of F on P, so Lemma 1 localizes every perturbed maximizer."],
    H1: ["Hypothesis 1 · strict local maximality", `${THEOREM}#4-hypotheses-with-uniform-remainders`, "D(c) ≥ 0 near zero, with equality only at zero."],
    H2: ["Hypothesis 2 · diagonal principal part", `${THEOREM}#4-hypotheses-with-uniform-remainders`, "in_w(D) = D₀ = Σ Aᵢcᵢ^βᵢ with Aᵢ > 0, βᵢ > 1, and a uniform weighted remainder."],
    H3: ["Hypothesis 3 · polynomial perturbation", `${THEOREM}#4-hypotheses-with-uniform-remainders`, "R is a finite polynomial with R(0) = 0."],
    faces: ["§5 Faces and admissibility", `${THEOREM}#5-faces-and-admissibility-defined-from-the-data-alone`, "Restrict the combined R to each face; qualify its first nonzero layer if 0 < q_S < 1 and it is positive in the relative interior."],
    H5: ["Hypothesis 5 · positive-gain envelope", `${THEOREM}#6-upper-control-on-unqualified-faces`, "R₊ ≤ K·D₀^q* near zero (with q* = 1 and Lemma 2 when no face qualifies)."],
    selection: ["§8 Selection, qualified", `${THEOREM}#8-selection-qualified`, "Under Hypotheses 0–5, Δ(s) = Θ(s^γ) with γ = 1/(1 − q*)."],
    absorption: ["Lemma A · absorption by the loss", "docs/FORMAL_LOSS_ABSORPTION.md#statement", "If every coefficient of D is nonnegative and each positive monomial of R is divisible by a positive monomial of D, then s·R ≤ D near zero for small s; with Hypothesis 0, Δ(s) = 0."],
    reduction: ["Edge reduction · response on a face", "docs/CRITERION_N.md#edges-that-can-only-lower-the-response", "Setting an edge coordinate that occurs in no positive term of −D + sR to 0 never lowers −D + sR, so with Hypothesis 0, Δ(s) is the response on the face of P where that coordinate is 0."],
    newton: ["Criterion N · Newton polygon of −D + sR", "docs/CRITERION_N.md#the-criterion", "Two edges: every positive term of −D + sR is covered by weighted AM-GM with the negative terms (faces decided exactly), and one monomial curve reaches the same exponent."],
  };
  const ORDER = Object.keys(LINKS);
  function link(id, status, method, detail, values) {
    const [clause, doc, statement] = LINKS[id];
    const out = { id, clause, doc, statement, status, method, detail };
    if (values) out.values = values;
    return out;
  }

  function transport(tree, model, t, withParameter = false) {
    const n = model.n, m = n + (withParameter ? 1 : 0);
    const xs = model.vertex.map((v, k) => {
      let p = pconst(v, m);
      model.axes.forEach((_, i) => { const u = model.generators[i][k]; if (!u.isZero()) p = padd(p, pscale(pvar(i, m), u)); });
      return p;
    });
    const ctx = { m, xs, t: withParameter ? pvar(n, m) : t ? pconst(t, m) : null };
    return evalPoly(tree, ctx);
  }
  function centered(p, n) { const r = new Map(); for (const [k, c] of p) if (!exps(k).slice(0, n).every((e) => e === 0)) r.set(k, c); return r; }

  /* Localize at the base maximizer and certify everything that depends on F. */
  function localize(request) {
    const links = [];
    const result = { status: "not_applicable", conclusion: null, links };
    let rows, rhs, n, baseTree;
    try {
      ({ rows, rhs } = parseSystem(request.system));
      n = rows[0].length;
      baseTree = parseExpression(request.base, n);
    } catch (error) { result.reason = `input is outside the exact checker: ${error.message}`; return { result, model: null }; }
    const bounded = isBounded(rows);
    const corners = vertexEnum(rows, rhs);
    if (bounded === false) { links.push(link("standing", "failed", "exact Fourier–Motzkin recession test", "P is unbounded: some direction d ≠ 0 has A·d ≤ 0.")); result.status = "incomplete"; return { result, model: null }; }
    if (!corners || !corners.length) { links.push(link("standing", corners ? "failed" : "unresolved", "exact vertex enumeration", corners ? "P has no vertices." : "too many constraints to enumerate vertices exactly.")); result.status = "incomplete"; return { result, model: null }; }
    let values;
    try { values = corners.map((c) => evalQ(baseTree, c)); }
    catch (error) { result.reason = "The browser engine handles polynomial F and G; run the Python engine for other inputs."; return { result, model: null }; }
    let best = values[0]; values.forEach((v) => { if (v.gt(best)) best = v; });
    const bestCorners = corners.filter((_, i) => values[i].eq(best));
    const vertex = bestCorners[0];
    const active = rows.map((r, j) => (dot(r, vertex).eq(rhs[j]) ? j : -1)).filter((j) => j >= 0);
    // The polyhedron itself, for pictures: each constraint's facet as the exact
    // list of vertices on it, recorded before the simplicity check.
    result.geometry = {
      n, vertices: corners.map((c) => c.map((x) => x.toNumber())), vertex: vertex.map((x) => x.toNumber()),
      vertex_index: corners.indexOf(vertex), active,
      facets: rows.map((r, j) => corners.map((c, i) => (dot(r, c).eq(rhs[j]) ? i : -1)).filter((i) => i >= 0)),
    };
    if (active.length !== n) {
      links.push(link("standing", bounded ? "exact" : "unresolved", "exact recession test and vertex enumeration", `P is bounded with ${corners.length} vertices.`));
      links.push(link("vertex", "failed", "exact active-set count", `The best vertex (${vertex.map(String).join(", ")}) has ${active.length} active constraints in dimension ${n}: its tangent cone is not simplicial, which the theorem excludes.`, { active }));
      result.status = "incomplete"; return { result, model: null };
    }
    const AS = active.map((j) => rows[j]);
    const generators = [];
    for (let i = 0; i < n; i++) generators.push(solveQ(AS, AS.map((_, r) => (r === i ? Q.MINUS_ONE : Q.ZERO))));
    const axes = generators.map((_, i) => `c${i}`);
    let rho = Q.ONE;
    rows.forEach((r, j) => {
      if (active.includes(j)) return;
      const slack = rhs[j].sub(dot(r, vertex));
      const growth = generators.reduce((acc, u) => { const g = dot(r, u); return g.sign() > 0 ? acc.add(g) : acc; }, Q.ZERO);
      if (growth.sign() > 0) { const cand = slack.div(growth); if (cand.lt(rho)) rho = cand; }
    });
    const half = rho.div(new Q(2n));
    const interior = vertex.map((v, k) => generators.reduce((acc, u) => acc.add(half.mul(u[k])), v));
    const fullDimensional = rows.every((r, j) => dot(r, interior).lt(rhs[j]));
    const model = { rows, rhs, n, baseTree, base: request.base, vertex, active, axes, generators, rho, interior, corners, bounded };
    model.point = (c) => vertex.map((v, k) => c.reduce((acc, ci, i) => acc.add(ci.mul(generators[i][k])), v));
    model.contains = (x) => rows.every((r, j) => dot(r, x).le(rhs[j]));
    // The browser engine pulls back by its own exact substitution: independent of the Python compiler.
    let basePull;
    try { basePull = transport(baseTree, model); } catch (error) { result.reason = `F is not a polynomial: ${error.message}`; return { result, model: null }; }
    model.baseAtVertex = evalQ(baseTree, vertex);
    model.loss = pscale(centered(basePull, n), Q.MINUS_ONE);
    const standingOk = bounded && fullDimensional;
    links.push(link("standing", standingOk ? "exact" : (fullDimensional ? "unresolved" : "failed"), "exact recession test, interior point, polynomial degree",
      standingOk ? "P is bounded and full-dimensional; F and G are polynomials, hence analytic." : (fullDimensional ? "Boundedness was not decided." : "P has empty interior."),
      { vertices: corners.length, interior_point: interior.map(String) }));
    links.push(link("vertex", "exact", "exact active-constraint solve A_S·v = b_S, A_S·uᵢ = −eᵢ",
      `v = (${vertex.map(String).join(", ")}) with active constraints [${active.join(", ")}]; Φ([0, ${rho}]ⁿ) ⊂ P.`, { vertex: vertex.map(String), active }));
    // H2 first: its exact form also discharges H1.
    const orders = [], coefficients = [];
    let h1Problem = null, h2Problem = null;
    for (let i = 0; i < n && !h1Problem; i++) {
      const pure = [...model.loss].map(([k, c]) => [exps(k), c]).filter(([e]) => e[i] && e.reduce((a, b) => a + b, 0) === e[i]).map(([e, c]) => [e[i], c]).sort((a, b) => a[0] - b[0]);
      if (!pure.length) { h1Problem = `D has no pure term along ${axes[i]}: F is constant on that edge to every order.`; break; }
      const [beta, coef] = pure[0];
      orders.push(beta); coefficients.push(coef);
      if (coef.sign() < 0) h1Problem = `F increases along ${axes[i]} (leading coefficient ${coef.neg()} > 0 in F).`;
      else if (beta === 1) h2Problem = `β = 1 along ${axes[i]}: the base decays linearly, but the theorem needs βᵢ > 1.`;
    }
    if (!h1Problem) model.principal = axes.map((a, i) => [orders[i], coefficients[i]]);
    if (!h1Problem && !h2Problem) {
      const w = orders.map((b) => new Q(1n, BigInt(b)));
      model.weights = w;
      const principal = new Set(axes.map((_, i) => key(axes.map((__, j) => (j === i ? orders[i] : 0)))));
      const low = [...model.loss.keys()].filter((k) => !principal.has(k) && wdeg(exps(k), w).le(Q.ONE));
      if (low.length) h2Problem = `in_w(D) is not diagonal: ${low.map((k) => `${monomialText(exps(k), axes)} (weight ${wdeg(exps(k), w)})`).join(", ")} sits at or below the principal weight 1.`;
    }
    const lossText = polyText(model.loss, axes);
    if (h1Problem) {
      links.push(link("H0", "not_reached", "—", "Global isolation needs strict local maximality first."));
      links.push(link("H1", "failed", "exact Newton data of D", h1Problem));
      links.push(link("H2", "not_reached", "exact Newton data of D", h1Problem));
    } else {
      const d0 = axes.map((a, i) => `${coefficients[i].eq(Q.ONE) ? "" : coefficients[i] + "·"}${a}^${orders[i]}`).join(" + ");
      const tie = bestCorners.length > 1;
      const positiveLoss = [...model.loss.values()].every((c) => c.sign() >= 0);
      const shape = curvature(baseTree);
      let h0;
      if (tie) h0 = link("H0", "failed", "exact vertex comparison", `F attains its maximum ${best} at ${bestCorners.length} vertices.`);
      else if (positiveLoss) h0 = link("H0", "exact", "global positivity of the base loss", "Every coefficient of D is nonnegative and each edge carries a positive pure term, so D > 0 on the whole cone minus 0; since P ⊂ v + T_vP, F(x) < F(v) for every x ∈ P other than v.");
      else if ((shape === "concave" || shape === "affine") && !h2Problem) h0 = link("H0", "exact", "concavity certificate plus strict local maximality", `F is ${shape} by structural rules; a strict local maximum of a concave function on a convex set is its unique global maximum.`);
      else h0 = link("H0", "unresolved", "no exact route", "No exact certificate; the Python engine adds the backend's isolation probe. A finite probe cannot prove uniqueness.");
      links.push(h0);
      links.push(link("H1", h2Problem ? "unresolved" : "exact", "implied by the exact H2", h2Problem ? "Not implied without H2." : "D ≥ a·D₀ > 0 near zero on the cone, by compactness of the section D₀ = 1."));
      links.push(link("H2", h2Problem ? "failed" : "exact", "exact weighted Newton polygon of D", h2Problem || `D₀ = ${d0}; every other monomial of D has weighted degree > 1, so the remainder is uniform on compact sets.`, { orders }));
    }
    result.model = describe(model, lossText);
    return { result, model };
  }

  function describe(model, lossText) {
    return {
      vertex: model.vertex.map(String), active_constraints: model.active, edge_axes: model.axes,
      generators: Object.fromEntries(model.axes.map((a, i) => [a, model.generators[i].map(String)])),
      released_by_axis: Object.fromEntries(model.axes.map((a, i) => [a, model.active[i]])),
      local_box_radius: String(model.rho), loss: lossText,
      weights: model.weights ? Object.fromEntries(model.axes.map((a, i) => [a, String(model.weights[i])])) : null,
    };
  }

  // ===== The sign of a univariate polynomial on z > 0, as exact.positive_point =====
  // Dense coefficient arrays of Q, lowest degree first.
  const utrim = (p) => { const r = p.slice(); while (r.length && r[r.length - 1].isZero()) r.pop(); return r; };
  const uval = (p, x) => { let t = Q.ZERO; for (let i = p.length - 1; i >= 0; i--) t = t.mul(x).add(p[i]); return t; };
  function urem(a, b) {
    a = utrim(a);
    while (a.length >= b.length) { const f = a[a.length - 1].div(b[b.length - 1]), sh = a.length - b.length; b.forEach((c, i) => { a[i + sh] = a[i + sh].sub(f.mul(c)); }); a = utrim(a); }
    return a;
  }
  function uquo(a, b) {
    a = utrim(a); const q = new Array(Math.max(a.length - b.length + 1, 1)).fill(Q.ZERO);
    while (a.length >= b.length) { const f = a[a.length - 1].div(b[b.length - 1]), sh = a.length - b.length; q[sh] = f; b.forEach((c, i) => { a[i + sh] = a[i + sh].sub(f.mul(c)); }); a = utrim(a); }
    return utrim(q);
  }
  const uder = (p) => utrim(p.map((c, k) => c.mul(new Q(BigInt(k)))).slice(1));
  function ugcd(a, b) { a = utrim(a); b = utrim(b); while (b.length) { const r = urem(a, b); a = b; b = r; } return a; }
  function usturm(p) { const chain = [p, uder(p)]; while (chain[chain.length - 1].length) chain.push(urem(chain[chain.length - 2], chain[chain.length - 1]).map((c) => c.neg())); return chain.filter((q) => q.length); }
  function uchanges(chain, x) { const s = chain.map((q) => uval(q, x).sign()).filter((v) => v !== 0); let n = 0; for (let i = 1; i < s.length; i++) if (s[i] !== s[i - 1]) n++; return n; }
  function positivePoint(coefficients) { // Map degree -> Q; returns { z: Q | null, roots }
    const ks = [...coefficients].filter(([, c]) => !c.isZero()).map(([k]) => k);
    if (!ks.length) return { z: null, roots: 0 };
    const low = Math.min(...ks), top = Math.max(...ks), g = [];
    for (let k = low; k <= top; k++) g.push(coefficients.get(k) || Q.ZERO);
    const gt = utrim(g), p = gt.length > 1 ? uquo(gt, ugcd(gt, uder(gt))) : gt;
    if (p.length === 1) return { z: gt[0].sign() > 0 ? Q.ONE : null, roots: 0 };
    let mu = Q.ZERO; p.slice(0, -1).forEach((c) => { const v = c.div(p[p.length - 1]).abs(); if (v.gt(mu)) mu = v; });
    let ml = Q.ZERO; p.slice(1).forEach((c) => { const v = c.div(p[0]).abs(); if (v.gt(ml)) ml = v; });
    const upper = Q.ONE.add(mu), lower = Q.ONE.div(Q.ONE.add(ml)).div(new Q(2n)), chain = usturm(p);
    const count = (a, b) => uchanges(chain, a) - uchanges(chain, b);
    const split = (a, b) => { for (const k of [2n, 3n, 4n, 5n, 6n, 7n, 8n]) { const m = a.add(b.sub(a).div(new Q(k))); if (!uval(p, m).isZero()) return m; } throw new Error("a square-free polynomial has too many roots"); };
    const ends = [lower, upper], stack = [[lower, upper]];
    while (stack.length) { const [a, b] = stack.pop(); if (count(a, b) <= 1) continue; const m = split(a, b); ends.push(m); stack.push([a, m], [m, b]); }
    const roots = count(lower, upper);
    ends.sort((a, b) => a.cmp(b));
    for (const z of ends) if (uval(gt, z).sign() > 0) return { z, roots };
    return { z: null, roots };
  }
  // As certify._binary_sign: the form on the open two-edge face {i, j}, scaled to c_j = 1.
  function binarySign(initial, face, n) {
    const [i, j] = face, g = new Map();
    for (const [k, c] of initial) { const e = exps(k); g.set(e[i], (g.get(e[i]) || Q.ZERO).add(c)); }
    const { z, roots } = positivePoint(g);
    if (!z) return { point: null, roots };
    return { point: new Array(n).fill(Q.ZERO).map((_, k) => (k === i ? z : k === j ? Q.ONE : Q.ZERO)), roots };
  }
  // As certify._sign_envelope: R <= 0 on the whole orthant for a two-edge vertex whose R is one weighted layer.
  function signEnvelope(model, gain) {
    if (model.n !== 2 || !gain.size) return null;
    const degs = new Set([...gain.keys()].map((k) => String(wdeg(exps(k), model.weights))));
    if (degs.size !== 1) return null;
    const { point, roots } = binarySign(gain, [0, 1], 2);
    return point ? null : roots;
  }

  // ===== Criterion N, as gitcalculator/newton.py =================================
  // Points [h, i, j] of -D + sR; exact rationals throughout.
  const N = (() => {
    const cmpPt = (a, b) => (a[0] - b[0]) || (a[1] - b[1]) || (a[2] - b[2]);
    const ptKey = (p) => p.join(",");
    const RANK = { x0: 1, x1: 2, s: 0 };
    const GRID = [];
    for (let k = 0; k <= 20; k++) GRID.push(new Q(1n, 2n ** BigInt(k)));
    for (let k = 1; k <= 3; k++) GRID.push(new Q(2n ** BigInt(k)));
    const SEARCH = 10;
    const qn = (v) => new Q(BigInt(v));
    function termsOf(loss, gain) {
      const t = new Map();
      const add = (p, c) => { const k = ptKey(p); const v = (t.has(k) ? t.get(k).c : Q.ZERO).add(c); t.set(k, { p, c: v }); };
      for (const [k, c] of loss) { const e = exps(k); add([0, e[0], e[1]], c.neg()); }
      for (const [k, c] of gain) { const e = exps(k); add([1, e[0], e[1]], c); }
      return [...t.values()].filter((x) => !x.c.isZero()).sort((a, b) => cmpPt(a.p, b.p));
    }
    function solve(matrix, rhs) {
      const n = matrix.length, a = matrix.map((row, r) => [...row.map(qn), Q.of(rhs[r])]);
      for (let col = 0; col < n; col++) {
        let pivot = -1; for (let r = col; r < n; r++) if (!a[r][col].isZero()) { pivot = r; break; }
        if (pivot < 0) return null;
        [a[col], a[pivot]] = [a[pivot], a[col]];
        for (let r = 0; r < n; r++) if (r !== col && !a[r][col].isZero()) { const f = a[r][col].div(a[col][col]); a[r] = a[r].map((x, i) => x.sub(f.mul(a[col][i]))); }
      }
      return a.map((row, r) => row[n].div(row[r]));
    }
    function solveQ2(matrix, rhs) { // rational matrix entries
      const n = matrix.length, a = matrix.map((row, r) => [...row.map((x) => Q.of(x)), Q.of(rhs[r])]);
      for (let col = 0; col < n; col++) {
        let pivot = -1; for (let r = col; r < n; r++) if (!a[r][col].isZero()) { pivot = r; break; }
        if (pivot < 0) return null;
        [a[col], a[pivot]] = [a[pivot], a[col]];
        for (let r = 0; r < n; r++) if (r !== col && !a[r][col].isZero()) { const f = a[r][col].div(a[col][col]); a[r] = a[r].map((x, i) => x.sub(f.mul(a[col][i]))); }
      }
      return a.map((row, r) => row[n].div(row[r]));
    }
    const sumQ = (xs) => xs.reduce((acc, x) => acc.add(x), Q.ZERO);
    function dominate(point, negatives) {
      const [h, m0, m1] = point, rhs = { x0: m0, x1: m1, s: h };
      const out = { zero: null, critical: [], gamma: null, support: null };
      const names = ["x0", "x1", "s", "sum"];
      for (let size = 1; size <= 4; size++) {
        for (const idx of combinations(negatives.length, size)) {
          const chosen = idx.map((i) => negatives[i]);
          for (const ti of combinations(4, size)) {
            const tight = ti.map((i) => names[i]);
            const a = solve(tight.map((t) => (t === "sum" ? new Array(size).fill(1) : chosen.map((n) => n[RANK[t]]))), tight.map((t) => (t === "sum" ? 1 : rhs[t])));
            if (!a || a.some((x) => x.sign() < 0) || sumQ(a).gt(Q.ONE)) continue;
            const c0 = sumQ(a.map((x, k) => x.mul(qn(chosen[k][1])))), c1 = sumQ(a.map((x, k) => x.mul(qn(chosen[k][2])))), cs = sumQ(a.map((x, k) => x.mul(qn(chosen[k][0]))));
            if (c0.gt(qn(m0)) || c1.gt(qn(m1))) continue;
            const support = a.map((x, k) => [x, chosen[k]]).filter(([x]) => x.sign() > 0);
            const total = sumQ(a);
            if (total.eq(Q.ONE)) {
              if (cs.gt(qn(h))) continue;
              if (c0.lt(qn(m0)) || c1.lt(qn(m1)) || cs.lt(qn(h))) out.zero = out.zero || support;
              else out.critical.push(support);
              continue;
            }
            if (qn(h).sub(cs).sign() <= 0) continue;
            const g = qn(h).sub(cs).div(Q.ONE.sub(total));
            if (out.gamma === null || g.gt(out.gamma)) { out.gamma = g; out.support = support; }
          }
        }
      }
      return out;
    }
    function faceSign(point, support, terms) {
      const pts = [point, ...support.map(([, n]) => n)], h = point[0], [i0, j0] = [point[1], point[2]];
      const other = pts.slice(1).map((q) => [q[1], q[2]]);
      const d = other.find(([i, j]) => i !== i0 || j !== j0);
      if (!d) return [null, []];
      let w0 = d[1] - j0, w1 = -(d[0] - i0);
      if (w0 < 0 || (w0 === 0 && w1 < 0)) { w0 = -w0; w1 = -w1; }
      if (w0 <= 0 || w1 <= 0) return [null, []];
      const level = i0 * w0 + j0 * w1;
      if (other.some(([i, j]) => i * w0 + j * w1 !== level)) return [null, []];
      const face = terms.filter((t) => t.p[0] === h && t.p[1] * w0 + t.p[2] * w1 === level);
      const g = new Map(); face.forEach((t) => g.set(t.p[1], (g.get(t.p[1]) || Q.ZERO).add(t.c)));
      const { z, roots } = positivePoint(g);
      if (z) return ["positive", face];
      return [roots ? "zeros" : "negative", face];
    }
    function upper(terms) {
      let rest = terms.slice();
      const faces = [];
      // 1. Faces <= 0 with a zero inside are set aside whole, one at a time, each
      //    decided on the terms still in play; nothing set aside is used again.
      for (;;) {
        let found = null;
        const negs = rest.filter((t) => t.c.sign() < 0).map((t) => t.p);
        for (const t of rest.filter((x) => x.c.sign() > 0)) {
          const d = dominate(t.p, negs);
          if (d.zero) continue;
          for (const support of d.critical) {
            const [sign, face] = faceSign(t.p, support, rest);
            if (sign === "zeros") found = face;
            if (sign === "zeros" || sign === "negative") break;
          }
          if (found) break;
        }
        if (!found) break;
        const gone = new Set(found.map((f) => ptKey(f.p)));
        rest = rest.filter((t) => !gone.has(ptKey(t.p)));
        faces.push({ face: found.map((f) => f.p), sign: "≤ 0, vanishing inside" });
      }
      // 2. Faces < 0 on the remaining terms; each negative term serves at most one face.
      let negatives = rest.filter((t) => t.c.sign() < 0).map((t) => t.p);
      const covered = new Set(), used = new Set();
      for (const t of rest.filter((x) => x.c.sign() > 0)) {
        const p = t.p;
        if (covered.has(ptKey(p))) continue;
        const d = dominate(p, negatives);
        if (d.zero) continue;
        for (const support of d.critical) {
          const [sign, face] = faceSign(p, support, rest);
          if (sign !== "negative") continue;
          const own = face.filter((f) => f.c.sign() < 0).map((f) => ptKey(f.p));
          if (own.some((k) => used.has(k))) continue;
          own.forEach((k) => used.add(k));
          face.filter((f) => f.c.sign() > 0).forEach((f) => covered.add(ptKey(f.p)));
          faces.push({ face: face.map((f) => f.p), sign: "< 0" });
          break;
        }
      }
      rest = rest.filter((t) => !covered.has(ptKey(t.p)));
      negatives = rest.filter((t) => t.c.sign() < 0).map((t) => t.p);
      const rows = []; let gamma = null, binding = null;
      for (const t of rest.filter((x) => x.c.sign() > 0)) {
        const d = dominate(t.p, negatives);
        if (d.zero) rows.push({ term: t.p, kind: "absorbed", support: d.zero });
        else if (d.gamma !== null) {
          rows.push({ term: t.p, kind: "gamma", gamma: d.gamma, support: d.support });
          if (gamma === null || d.gamma.lt(gamma)) { gamma = d.gamma; binding = [t.p, d.support]; }
        } else rows.push({ term: t.p, kind: "uncovered" });
      }
      const status = rows.some((r) => r.kind === "uncovered") ? "open" : gamma === null ? "zero" : "gamma";
      return { status, gamma, rows, faces, binding };
    }
    const bgcd = (a, b) => { while (b) { [a, b] = [b, a % b]; } return a; };
    function integer(ws) { let l = 1n; ws.forEach((w) => { l = (l * w.d) / bgcd(l, w.d); }); return ws.map((w) => Number(w.mul(new Q(l)).n)); }
    function dualWeights(binding, gamma, terms) {
      const [p, support] = binding;
      const eqs = [p, ...support.map(([, n]) => n)].map((q) => [q[1], q[2], gamma.sub(qn(q[0]))]);
      const cands = []; let unique = null;
      for (const [e1, e2] of combinations(eqs.length, 2)) {
        const sol = solveQ2([[eqs[e1][0], eqs[e1][1]], [eqs[e2][0], eqs[e2][1]]].map((r) => r.map(qn)), [eqs[e1][2], eqs[e2][2]]);
        if (sol) { unique = sol; break; }
      }
      if (unique) cands.push(unique);
      else {
        const [a, b, r] = eqs[0];
        for (let k = 1; k <= 4 * SEARCH; k++) {
          const v = new Q(BigInt(k), 2n);
          if (b !== 0) cands.push([v, r.sub(qn(a).mul(v)).div(qn(b))]);
          if (a !== 0) cands.push([r.sub(qn(b).mul(v)).div(qn(a)), v]);
        }
      }
      void terms;
      return cands.filter(([w0, w1]) => w0.sign() > 0 && w1.sign() > 0).map(([w0, w1]) => integer([w0, w1, Q.ONE]));
    }
    // An exact point where a layer is positive, on the first line c1 = y or c0 = y of GRID that has one.
    function linePoint(layer) {
      const positive = (part, free, fixed, y) => {
        const line = new Map();
        for (const t of part) line.set(t.p[free], (line.get(t.p[free]) || Q.ZERO).add(t.c.mul(y.pow(t.p[fixed]))));
        return positivePoint(line).z;
      };
      // The layer's terms of one height are weighted-homogeneous, so the line c1 = 1 decides their
      // sign on the whole quadrant. If neither height is positive there, the layer is positive nowhere.
      if (![0, 1].some((h) => positive(layer.filter((t) => t.p[0] === h), 1, 2, Q.ONE))) return null;
      for (const y of GRID) for (const [free, fixed] of [[1, 2], [2, 1]]) {
        const z = positive(layer, free, fixed, y);
        if (z) return free === 1 ? [z, y] : [y, z];
      }
      return null;
    }
    // The first point where a layer is positive, with its value there, and the points where it vanishes.
    // points are those where every lower layer vanishes, or null for the lowest layer.
    function signs(layer, points) {
      if (!points) {
        const first = linePoint(layer); // without one the layer is <= 0 on every line, so on the whole grid
        points = first ? [first] : GRID.slice(0, 12).flatMap((a) => GRID.slice(0, 12).map((b) => [a, b]));
      }
      const values = points.map(([x, y]) => [[x, y], sumQ(layer.map((t) => t.c.mul(x.pow(t.p[1])).mul(y.pow(t.p[2]))))]);
      return { found: values.find(([, v]) => v.sign() > 0), zeros: values.filter(([, v]) => v.isZero()).map(([p]) => p) };
    }
    // The weights only sort the terms into layers of one exponent, and at a point the lowest layer that does
    // not vanish there decides. seen keeps the signs for all other weights that put the layers in the same order.
    function curve(terms, [w0, w1, sigma], seen) {
      const layers = new Map();
      terms.forEach((t, k) => { const e = t.p[0] * sigma + t.p[1] * w0 + t.p[2] * w1; if (layers.has(e)) layers.get(e).push(k); else layers.set(e, [k]); });
      let order = "", points = null;
      for (const e of [...layers.keys()].sort((a, b) => a - b)) {
        order += `${layers.get(e)};`;
        if (!seen.has(order)) seen.set(order, signs(layers.get(e).map((k) => terms[k]), points));
        const { found, zeros } = seen.get(order);
        if (found) return [new Q(BigInt(e), BigInt(sigma)), ...found];
        if (!zeros.length) break;
        points = zeros;
      }
      return null;
    }
    function lower(terms, target, binding) {
      const tried = binding && target ? dualWeights(binding, target, terms) : [];
      const seen = new Map();
      let best = null;
      const consider = (weights) => {
        const f = curve(terms, weights, seen);
        if (f && (!best || f[0].lt(best.gamma))) best = { gamma: f[0], weights, point: f[1], coefficient: f[2] };
        return best && target && best.gamma.le(target);
      };
      for (const w of tried) if (consider(w)) return best;
      for (let w0 = 1; w0 <= SEARCH; w0++) for (let w1 = 1; w1 <= SEARCH; w1++) for (let sigma = 1; sigma <= 2 * SEARCH; sigma++) {
        const m = Math.min(...terms.map((t) => t.p[0] * sigma + t.p[1] * w0 + t.p[2] * w1));
        if (best && new Q(BigInt(m), BigInt(sigma)).ge(best.gamma)) continue;
        if (consider([w0, w1, sigma])) return best;
      }
      return best;
    }
    function monomial([h, ...powers], axes) {
      return [...(h ? ["s"] : []), ...powers.map((e, i) => (e > 1 ? `${axes[i]}^${e}` : e ? axes[i] : "")).filter(Boolean)].join("·") || "1";
    }
    function certificate(loss, gain) {
      const terms = termsOf(loss, gain), up = upper(terms), result = { upper: up };
      if (up.status === "zero") result.status = "zero";
      else if (up.status === "gamma") {
        const low = lower(terms, up.gamma, up.binding);
        result.lower = low;
        if (low && low.gamma.eq(up.gamma)) Object.assign(result, { status: "gamma", gamma: up.gamma });
        else result.status = "abstain";
      } else result.status = "abstain";
      return result;
    }
    function describe(cert, axes) { // the two edges are named by axes
      const up = cert.upper, pieces = [], mono = (q) => monomial(q, axes);
      for (const f of up.faces) pieces.push(`the face {${f.face.map(mono).join(", ")}} is ${f.sign} (Sturm)`);
      for (const r of up.rows) {
        const w = (r.support || []).map(([a, n]) => `${a}·[${mono(n)}]`).join(" + ");
        if (r.kind === "absorbed") pieces.push(`${mono(r.term)} ≥ ${w} with room to spare`);
        else if (r.kind === "gamma") pieces.push(`${mono(r.term)} = ${w} + ${Q.ONE.sub(sumQ(r.support.map(([a]) => a)))}·[s^γ], γ = ${r.gamma}`);
      }
      const low = cert.lower;
      if (cert.status === "gamma" && low) {
        const [[x, y], [w0, w1, sigma]] = [low.point, low.weights];
        const curve = axes.join() === "c0,c1" ? "c" : `(${axes.join(", ")})`;
        pieces.push(`lower bound along ${curve} = (${x}·λ^${w0}, ${y}·λ^${w1}), s = λ^${sigma}: leading coefficient ${low.coefficient} > 0`);
      }
      return pieces.join("; ");
    }
    return { certificate, describe, termsOf };
  })();

  function faceTable(model, gain) {
    const n = model.n, w = model.weights, table = [];
    const grid = [new Q(1n, 4n), new Q(1n, 2n), Q.ONE, new Q(2n), new Q(4n)];
    for (let size = 1; size <= n; size++) for (const face of combinations(n, size)) {
      const restricted = [...gain].map(([k, c]) => [exps(k), c]).filter(([e]) => e.every((x, i) => !x || face.includes(i)));
      const entry = { face: face.map((i) => model.axes[i]), edges: face };
      if (!restricted.length) { table.push(Object.assign(entry, { status: "inactive", reason: "the perturbation vanishes on this face" })); continue; }
      let q = null; restricted.forEach(([e]) => { const d = wdeg(e, w); if (!q || d.lt(q)) q = d; });
      const initial = new Map(restricted.filter(([e]) => wdeg(e, w).eq(q)).map(([e, c]) => [key(e), c]));
      Object.assign(entry, { degree: String(q), initial_form: polyText(initial, model.axes), _q: q, _initial: initial });
      const signs = new Set([...initial.values()].map((c) => c.sign() > 0));
      if (q.ge(Q.ONE)) Object.assign(entry, q.eq(Q.ONE) ? { status: "critical", reason: "q_S = 1 needs a different balance" } : { status: "subleading", reason: "q_S > 1: dominated by the base" });
      else if (signs.size === 1 && !signs.has(true)) Object.assign(entry, { status: "non_positive", reason: "every initial coefficient is negative" });
      else {
        const candidates = [new Array(n).fill(Q.ZERO).map((_, i) => (face.includes(i) ? Q.ONE : Q.ZERO))];
        if (face.length <= 4) {
          const walk = (depth, acc) => { if (depth === face.length) { const pt = new Array(n).fill(Q.ZERO); face.forEach((i, j) => { pt[i] = acc[j]; }); candidates.push(pt); return; } for (const g of grid) walk(depth + 1, [...acc, g]); };
          walk(0, []);
        }
        let witness = candidates.find((pt) => face.every((i) => pt[i].sign() > 0) && pevalQ(initial, pt).sign() > 0), decided = null;
        if (!witness && face.length === 2) { const b = binarySign(initial, face, n); witness = b.point; decided = b.roots; }
        if (!witness && decided !== null) Object.assign(entry, { status: "non_positive", sign_method: "exact root isolation", positive_roots: decided,
          reason: `the initial form is ≤ 0 on the open face: on ${model.axes[face[1]]} = 1 it is a polynomial in ${model.axes[face[0]]} with ${decided} positive root(s) and no positive value (Sturm's theorem, exact)` });
        else if (witness) Object.assign(entry, { status: "qualified", witness: witness.map(String), witness_value: String(pevalQ(initial, witness)), reason: "0 < q_S < 1 with an exact positive relative-interior witness" + (decided !== null ? " (found by exact root isolation)" : "") });
        else Object.assign(entry, { status: "unresolved", reason: "mixed signs and no rational witness found" });
      }
      table.push(entry);
    }
    const qualified = table.filter((e) => e.status === "qualified");
    let qStar = null; qualified.forEach((e) => { if (!qStar || e._q.lt(qStar)) qStar = e._q; });
    table.forEach((e) => { e.winning = !!qStar && e.status === "qualified" && e._q.eq(qStar); });
    return { table, qStar };
  }

  // Lemma A, as certify._absorption: can a nonnegative loss absorb every positive term of the gain?
  const cmpExps = (a, b) => { for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return a[i] - b[i]; return 0; };
  function absorption(model, gain) {
    const loss = [...model.loss].map(([k, c]) => [exps(k), c]);
    if (!loss.length || loss.some(([, c]) => c.sign() < 0)) return { ok: false };
    const divisors = loss.filter(([, d]) => d.sign() > 0).sort((a, b) => cmpExps(a[0], b[0]));
    const positives = [...gain].map(([k, c]) => [exps(k), c]).filter(([, r]) => r.sign() > 0).sort((a, b) => cmpExps(a[0], b[0]));
    const demand = new Map(), pairs = [];
    for (const [alpha, r] of positives) {
      const options = divisors.filter(([beta]) => beta.every((b, i) => b <= alpha[i]));
      if (!options.length) return { ok: false };
      let best = options[0]; // largest coefficient, then least exponent
      for (const o of options.slice(1)) { const c = o[1].cmp(best[1]); if (c > 0 || (c === 0 && cmpExps(o[0], best[0]) < 0)) best = o; }
      demand.set(key(best[0]), (demand.get(key(best[0])) || Q.ZERO).add(r));
      pairs.push(`${monomialText(alpha, model.axes)} by ${monomialText(best[0], model.axes)}`);
    }
    if (!demand.size) return { ok: true, pairs: [], s0: null };
    let s0 = null;
    for (const [bk, total] of demand) { const v = model.loss.get(bk).div(total); if (!s0 || v.lt(s0)) s0 = v; }
    return { ok: true, pairs, s0 };
  }
  // Theorem 3 of docs/RESEARCH_FEASIBLE_GERM_LAW.md, ported from experiments/feasible_germ_check.decide:
  // exact rational arithmetic, two or three variables. Polynomials are Maps from "a,b" keys to Q.
  const T3 = (() => {
    const igcd = (a, b) => { a = Math.abs(a); b = Math.abs(b); while (b) [a, b] = [b, a % b]; return a; };
    const dotI = (w, m) => w.reduce((acc, x, i) => acc + x * m[i], 0);
    const part = (f, w) => { // weighted order and lowest-weight part
      let low = Infinity;
      for (const m of f.keys()) low = Math.min(low, dotI(w, exps(m)));
      return [low, new Map([...f].filter(([m]) => dotI(w, exps(m)) === low))];
    };
    const trim = (p) => { p = p.slice(); while (p.length && p[p.length - 1].isZero()) p.pop(); return p; };
    const derivative = (p) => trim(p.slice(1).map((c, k) => c.mul(Q.of(k + 1))));
    const subtract = (p, q) => trim(Array.from({ length: Math.max(p.length, q.length) }, (_, i) => (p[i] || Q.ZERO).sub(q[i] || Q.ZERO)));
    const divide = (a, b) => {
      a = trim(a); b = trim(b);
      const quotient = Array.from({ length: Math.max(a.length - b.length + 1, 0) }, () => Q.ZERO);
      while (a.length >= b.length) {
        const shift = a.length - b.length, factor = a[a.length - 1].div(b[b.length - 1]);
        quotient[shift] = factor;
        b.forEach((c, i) => { a[i + shift] = a[i + shift].sub(factor.mul(c)); });
        a = trim(a);
      }
      return [quotient, a];
    };
    const monicGcd = (a, b) => { a = trim(a); b = trim(b); while (b.length) [a, b] = [b, divide(a, b)[1]]; const lc = a[a.length - 1]; return a.map((c) => c.div(lc)); };
    const positiveRoots = (p) => { // Sturm's theorem on (0, ∞); p(0) ≠ 0
      const chain = [trim(p), derivative(p)];
      while (chain[chain.length - 1].length) chain.push(divide(chain[chain.length - 2], chain[chain.length - 1])[1].map((c) => c.neg()));
      const used = chain.filter((q) => q.length);
      const changes = (values) => { const signs = values.filter((v) => !v.isZero()).map((v) => v.sign() > 0); let k = 0; for (let i = 1; i < signs.length; i++) if (signs[i] !== signs[i - 1]) k++; return k; };
      return changes(used.map((q) => q[0])) - changes(used.map((q) => q[q.length - 1]));
    };
    const squarefreeFactors = (p) => { // Yun
      let a = monicGcd(p, derivative(p)), b = divide(p, a)[0], d = subtract(divide(derivative(p), a)[0], derivative(b));
      const factors = []; let multiplicity = 1;
      while (b.length > 1) {
        a = monicGcd(b, d); b = divide(b, a)[0]; d = subtract(divide(d, a)[0], derivative(b));
        factors.push([a, multiplicity]); multiplicity++;
      }
      return factors;
    };
    const faceSigns2 = (f) => { // (positive somewhere, has a zero) on the open quadrant
      if (f.size === 1) return [[...f.values()][0].sign() > 0, false];
      const monomials = [...f.keys()].map(exps).sort(cmpExps);
      const first = monomials[0], last = monomials[monomials.length - 1];
      const steps = igcd(last[0] - first[0], Math.abs(last[1] - first[1]));
      const step = [(last[0] - first[0]) / steps, (last[1] - first[1]) / steps];
      const p = Array.from({ length: steps + 1 }, () => Q.ZERO);
      for (const [mk, c] of f) {
        const m = exps(mk), k = (m[0] - first[0]) / step[0];
        if (first[0] + k * step[0] !== m[0] || first[1] + k * step[1] !== m[1]) throw new Error("a face part in two variables must lie on a segment");
        p[k] = c;
      }
      let odd = 0;
      for (const [a, k] of squarefreeFactors(p)) if (k % 2) odd += positiveRoots(a);
      return [p[0].sign() > 0 || odd > 0, positiveRoots(p) > 0];
    };
    const DIRECTIONS = [];
    for (let a = -3; a <= 3; a++) for (let b = -3; b <= 3; b++) for (let c = -3; c <= 3; c++) if (a || b || c) DIRECTIONS.push([a, b, c]);
    // As feasible_germ_check._segment: the univariate polynomial of a part on one lattice line, or null.
    const segment = (ms) => { // ms: [[exponents, coefficient]]
      const sorted = [...ms].sort((a, b) => cmpExps(a[0], b[0]));
      const first = sorted[0][0], last = sorted[sorted.length - 1][0];
      const steps = first.reduce((g, a, i) => igcd(g, Math.abs(last[i] - a)), 0);
      const step = first.map((a, i) => (last[i] - a) / steps);
      const p = Array.from({ length: steps + 1 }, () => Q.ZERO);
      for (const [m, c] of ms) {
        const i0 = step.findIndex((d) => d !== 0), k = (m[i0] - first[i0]) / step[i0];
        if (!Number.isInteger(k) || m.some((a, i) => first[i] + k * step[i] !== a)) return null;
        p[k] = c;
      }
      return p;
    };
    const univariateSigns = (p) => {
      let odd = 0;
      for (const [a, k] of squarefreeFactors(p)) if (k % 2) odd += positiveRoots(a);
      return [p[0].sign() > 0 || odd > 0, positiveRoots(p) > 0];
    };
    // As feasible_germ_check._positive_blocks: f > 0 shown by positive lattice-segment blocks plus positive monomials.
    const positiveBlocks = (ms) => {
      const left = new Map(ms.map(([m, c]) => [key(m), [m, c]]));
      for (const [m] of [...ms].sort((a, b) => cmpExps(a[0], b[0]))) {
        const here = left.get(key(m));
        if (!here || here[1].sign() > 0) continue;
        let covered = false;
        for (const [o] of [...left.values()].sort((a, b) => cmpExps(a[0], b[0]))) {
          if (key(o) === key(m)) continue;
          const step = m.map((a, i) => o[i] - a);
          const line = [...left.values()].filter(([k]) => step.every((_, i) => step.every((__, j) => step[i] * (k[j] - m[j]) === step[j] * (k[i] - m[i]))));
          const p = segment(line);
          if (p) { const sg = univariateSigns(p); if (sg[0] && !sg[1]) { for (const [k] of line) left.delete(key(k)); covered = true; break; } }
        }
        if (!covered) return false;
      }
      return [...left.values()].every(([, c]) => c.sign() > 0);
    };
    // As feasible_germ_check's polygon parts: a cylindrical decomposition in two variables.
    const pmulU = (p, q) => {
      if (!p.length || !q.length) return [];
      const out = Array.from({ length: p.length + q.length - 1 }, () => Q.ZERO);
      p.forEach((a, i) => { if (!a.isZero()) q.forEach((b, j) => { out[i + j] = out[i + j].add(a.mul(b)); }); });
      return trim(out);
    };
    const pevalU = (p, x) => { let v = Q.ZERO; for (let i = p.length - 1; i >= 0; i--) v = v.mul(x).add(p[i]); return v; };
    const stripX = (p) => { p = trim(p); let k = 0; while (k < p.length && p[k].isZero()) k++; return p.slice(k); };
    // Univariate work in integers (BigInt), as in Python: primitive integer polynomials,
    // primitive pseudo-remainder Sturm chains, and signs of d^deg p(n/d).
    const bigGcd = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };
    const primitiveInt = (p) => { let c = 0n; for (const v of p) c = bigGcd(c, v); return c ? p.map((v) => v / c) : []; };
    const integerPoly = (p) => { // Q[] -> primitive BigInt[]
      p = trim(p.map(Q.of));
      if (!p.length) return [];
      let scale = 1n;
      for (const c of p) scale = scale / bigGcd(scale, c.d) * c.d;
      return primitiveInt(p.map((c) => c.n * (scale / c.d)));
    };
    const signValue = (p, x) => { // p: BigInt[], x: Q or null (+oo)
      if (!p.length) return 0;
      if (x === null) return p[p.length - 1] > 0n ? 1 : -1;
      const n = x.n, d = x.d, k = p.length - 1;
      let v = 0n, np = 1n;
      const dp = [1n]; for (let i = 1; i <= k; i++) dp.push(dp[i - 1] * d);
      for (let i = 0; i <= k; i++) { v += p[i] * np * dp[k - i]; np *= n; }
      return v > 0n ? 1 : v < 0n ? -1 : 0;
    };
    const premStep = (a, b) => {
      a = a.slice();
      const lead = b[b.length - 1] < 0n ? -b[b.length - 1] : b[b.length - 1], sb = b[b.length - 1] > 0n ? 1n : -1n;
      while (a.length >= b.length && a.length) {
        const shift = a.length - b.length, top = a[a.length - 1];
        a = a.map((c) => c * lead);
        b.forEach((c, i) => { a[i + shift] -= top * sb * c; });
        while (a.length && a[a.length - 1] === 0n) a.pop();
      }
      return a;
    };
    const intSturm = (p) => {
      p = integerPoly(p);
      const chain = [p, primitiveInt(p.slice(1).map((c, k) => c * BigInt(k + 1)))];
      while (chain[chain.length - 1].length) chain.push(primitiveInt(premStep(chain[chain.length - 2], chain[chain.length - 1]).map((c) => -c)));
      return chain.filter((q) => q.length);
    };
    const countIn = (p, lo, hi) => { // distinct roots in (lo, hi]; hi null = +oo
      const chain = intSturm(p);
      const changes = (x) => {
        const signs = chain.map((q) => signValue(q, x)).filter((v) => v);
        let k = 0; for (let i = 1; i < signs.length; i++) if (signs[i] !== signs[i - 1]) k++; return k;
      };
      return changes(lo) - changes(hi);
    };
    const toQ = (p) => p.map((c) => new Q(c));
    const intGcd = (a, b) => {
      a = integerPoly(a); b = integerPoly(b);
      while (b.length) [a, b] = [b, primitiveInt(premStep(a, b))];
      return a.length && a[a.length - 1] < 0n ? a.map((c) => -c) : a;
    };
    const squarefreeU = (p) => {
      p = integerPoly(p);
      if (p.length <= 1) return p;
      const g = intGcd(p, p.slice(1).map((c, k) => c * BigInt(k + 1)));
      return g.length > 1 ? integerPoly(divide(toQ(p), toQ(g))[0]) : p;
    };
    const rootIntervals = (p) => {
      p = integerPoly(p);
      if (p.length <= 1) return [];
      let bound = Q.ZERO;
      const lead = p[p.length - 1] < 0n ? -p[p.length - 1] : p[p.length - 1];
      for (const c of p.slice(0, -1)) { const r = new Q(c < 0n ? -c : c, lead); if (r.gt(bound)) bound = r; }
      const out = [], stack = [[Q.ZERO, bound.add(Q.ONE)]];
      while (stack.length) {
        const [lo, hi] = stack.pop();
        const n = countIn(p, lo, hi);
        if (n === 0) continue;
        if (n === 1 && lo.sign() > 0) { out.push([lo, hi]); continue; }
        const mid = lo.add(hi).div(Q.of(2));
        if (signValue(p, mid) === 0) {
          out.push([mid, mid]);
          let eps = hi.sub(lo).div(Q.of(1024));
          while (countIn(p, mid.sub(eps), mid.add(eps)) > 1 || signValue(p, mid.sub(eps)) === 0 || signValue(p, mid.add(eps)) === 0) eps = eps.div(Q.of(2));
          stack.push([lo, mid.sub(eps)], [mid.add(eps), hi]);
        } else stack.push([lo, mid], [mid, hi]);
      }
      return out.sort((x, y) => x[0].cmp(y[0]));
    };
    const gapSamples = (intervals) => {
      const points = []; let previous = Q.ZERO;
      for (const [lo, hi] of intervals) { points.push(lo.gt(previous) ? previous.add(lo).div(Q.of(2)) : lo); previous = hi; }
      points.push(previous.add(Q.ONE));
      return points;
    };
    const signAt = (P, interval, crit) => {
      P = integerPoly(P);
      if (!P.length) return 0;
      crit = integerPoly(crit);
      let [lo, hi] = interval;
      if (lo.eq(hi)) return signValue(P, lo);
      const common = intGcd(P, crit);
      if (common.length > 1 && countIn(common, lo, hi) > 0) return 0;
      while (countIn(P, lo, hi) > 0 || signValue(P, hi) === 0) {
        const mid = lo.add(hi).div(Q.of(2));
        if (signValue(crit, mid) === 0) return signValue(P, mid);
        if (countIn(crit, lo, mid)) hi = mid; else lo = mid;
      }
      return signValue(P, hi);
    };
    const lineSigns = (u) => { // (positive somewhere, has a zero) on (0, oo), u(0) != 0
      u = integerPoly(u);
      const sq = squarefreeU(u);
      const zero = countIn(sq, Q.ZERO, null) > 0;
      if (u[0] > 0n) return [true, zero];
      return [gapSamples(rootIntervals(sq)).some((x) => signValue(u, x) > 0), zero];
    };
    const detQ = (M) => { // integer matrix (Q entries with denominator 1), Bareiss
      const A = M.map((row) => row.map((v) => { if (v.d !== 1n) throw new Error("integer matrix expected"); return v.n; }));
      const n = A.length; let sign = 1n, previous = 1n;
      if (!n) return Q.ONE;
      for (let c = 0; c < n - 1; c++) {
        let pivot = -1;
        for (let r = c; r < n; r++) if (A[r][c] !== 0n) { pivot = r; break; }
        if (pivot < 0) return Q.ZERO;
        if (pivot !== c) { [A[c], A[pivot]] = [A[pivot], A[c]]; sign = -sign; }
        for (let r = c + 1; r < n; r++) {
          for (let k = c + 1; k < n; k++) A[r][k] = (A[r][k] * A[c][c] - A[r][c] * A[c][k]) / previous;
          A[r][c] = 0n;
        }
        previous = A[c][c];
      }
      return new Q(sign * A[n - 1][n - 1]);
    };
    const interpolateQ = (xs, ys) => {
      const coef = ys.slice();
      for (let j = 1; j < xs.length; j++) for (let i = xs.length - 1; i >= j; i--) coef[i] = coef[i].sub(coef[i - 1]).div(xs[i].sub(xs[i - j]));
      let p = [];
      for (let k = xs.length - 1; k >= 0; k--) p = subtract(pmulU(p, [xs[k].neg(), Q.ONE]), [coef[k].neg()]);
      return trim(p);
    };
    const subresultantMinor = (P, R, j, i) => {
      const p = P.length - 1, r = R.length - 1, width = p + r - j, rows = [];
      for (const [poly, count] of [[P, r - j], [R, p - j]])
        for (let k = count - 1; k >= 0; k--) {
          const row = Array.from({ length: width }, () => Q.ZERO);
          poly.forEach((c, e) => { row[width - 1 - (e + k)] = c; });
          rows.push(row);
        }
      const columns = [...Array.from({ length: p + r - 2 * j - 1 }, (_, c) => c), width - 1 - i];
      return detQ(rows.map((row) => columns.map((c) => row[c])));
    };
    const subresultantMemo = new Map();
    const subresultantX = (G, H, j, i) => {
      const memoKey = JSON.stringify([G.map((c) => c.map((v) => v.toString())), H.map((c) => c.map((v) => v.toString())), j, i]);
      if (subresultantMemo.has(memoKey)) return subresultantMemo.get(memoKey);
      if (subresultantMemo.size > 4096) subresultantMemo.clear();
      const value = subresultantRaw(G, H, j, i);
      subresultantMemo.set(memoKey, value);
      return value;
    };
    const subresultantRaw = (G, H, j, i) => {
      const p = G.length - 1, r = H.length - 1;
      const degree = (B) => Math.max(0, ...B.filter((c) => c.length).map((c) => c.length - 1));
      const bound = (r - j) * degree(G) + (p - j) * degree(H);
      const xs = Array.from({ length: bound + 1 }, (_, k) => Q.of(k));
      const ys = xs.map((x) => subresultantMinor(G.map((c) => pevalU(c, x)), H.map((c) => pevalU(c, x)), j, i));
      return interpolateQ(xs, ys);
    };
    const pseudoQuotient = (A, B) => {
      A = A.map((c) => c.slice());
      const leadB = B[B.length - 1], m = B.length - 1; let quotient = [];
      while (A.length - 1 >= m && A.some((c) => trim(c).length)) {
        const d = A.length - 1, lead = A[A.length - 1];
        A = A.map((c) => pmulU(leadB, c));
        B.forEach((c, i) => { A[d - m + i] = subtract(A[d - m + i], pmulU(lead, c)); });
        quotient = quotient.map((c) => pmulU(leadB, c));
        while (quotient.length <= d - m) quotient.push([]);
        quotient[d - m] = subtract(quotient[d - m], lead.map((c) => c.neg()));
        while (A.length && !trim(A[A.length - 1]).length) A.pop();
      }
      return quotient;
    };
    const primitivePart = (B) => {
      let content = [];
      for (const a of B) if (trim(a).length) content = content.length ? monicGcd(content, a) : trim(a);
      return B.map((a) => divide(a, content)[0]);
    };
        const bivariateSigns = (f, transposed = false) => { // f: Map "i,j" -> Q
      const out = bivariateOnce(f);
      if ((out === null || out[1] === null) && !transposed) {
        const other = bivariateSigns(new Map([...f].map(([k, c]) => { const [i, j] = exps(k); return [key([j, i]), c]; })), true);
        if (other !== null && other[1] !== null) return other;
      }
      return out;
    };
    const bivariateOnce = (f0) => {
      const ms = [...f0].map(([k, c]) => [exps(k), c]).filter(([, c]) => !c.isZero());
      const lowI = Math.min(...ms.map(([m]) => m[0])), lowJ = Math.min(...ms.map(([m]) => m[1]));
      const terms = ms.map(([m, c]) => [[m[0] - lowI, m[1] - lowJ], c]);
      const dx = Math.max(...terms.map(([m]) => m[0])), dy = Math.max(...terms.map(([m]) => m[1]));
      if (dx === 0 || dy === 0) {
        const k = dx === 0 ? 1 : 0, p = Array.from({ length: Math.max(...terms.map(([m]) => m[k])) + 1 }, () => Q.ZERO);
        for (const [m, c] of terms) p[m[k]] = c;
        return lineSigns(p);
      }
      let scale = 1n;
      for (const [, c] of terms) scale = scale / bigGcd(scale, c.d) * c.d;
      let G = Array.from({ length: dy + 1 }, () => Array.from({ length: dx + 1 }, () => Q.ZERO));
      for (const [[i, j], c] of terms) G[j][i] = c.mul(new Q(scale)); // integer coefficients
      G = G.map(trim);
      const Gy = G.slice(1).map((col, k) => col.map((a) => a.mul(Q.of(k + 1))));
      let content = [];
      for (const c of G) content = content.length ? monicGcd(content, c) : c;
      content = stripX(content);
      const zeroLine = content.length > 1 && countIn(squarefreeU(content), Q.ZERO, null) > 0;
      let k = 0;
      while (!subresultantX(G, Gy, k, k).length) k++;
      const psc = subresultantX(G, Gy, k, k);
      const crit = squarefreeU(stripX(pmulU(pmulU(G[G.length - 1], G[0]), psc)));
      const intervals = rootIntervals(crit);
      const lines = gapSamples(intervals).map((s) => trim(G.map((c) => pevalU(c, s))));
      const pos = lines.some((u) => lineSigns(u)[0]);
      if (zeroLine) return [pos, true];
      if (k > 0) {
        let quotient = primitivePart(pseudoQuotient(G, Array.from({ length: k + 1 }, (_, i) => trim(subresultantX(G, Gy, k, i)))).map(trim));
        while (quotient.length && !trim(quotient[quotient.length - 1]).length) quotient.pop();
        const reduced = new Map();
        quotient.forEach((col, j) => col.forEach((c, i) => { if (!c.isZero()) reduced.set(key([i, j]), c); }));
        const sub = reduced.size ? bivariateSigns(reduced, true) : null;
        if (sub === null || sub[1] === null) return pos ? [true, null] : null;
        return [pos, sub[1]];
      }
      if (lines.some((u) => lineSigns(u)[1])) return [pos, true];
      for (const interval of intervals) {
        if (signAt(G[G.length - 1], interval, crit) === 0) return pos ? [true, null] : null;
        let kk = null;
        for (let j = 0; j < dy; j++) if (signAt(subresultantX(G, Gy, j, j), interval, crit)) { kk = j; break; }
        if (kk === 0) continue;
        if (kk === 1) {
          if (signAt(subresultantX(G, Gy, 1, 0), interval, crit) * signAt(subresultantX(G, Gy, 1, 1), interval, crit) < 0) return [pos, true];
          continue;
        }
        if (kk === 2) {
          const [a0, a1, a2] = [0, 1, 2].map((i) => subresultantX(G, Gy, 2, i));
          const c02 = signAt(pmulU(a0, a2), interval, crit), c12 = signAt(pmulU(a1, a2), interval, crit);
          const disc = signAt(subtract(pmulU(a1, a1), pmulU(a0, a2).map((c) => c.mul(Q.of(4)))), interval, crit);
          if (c02 < 0 || (c02 === 0 && c12 < 0) || (c02 > 0 && disc >= 0 && c12 < 0)) return [pos, true];
          continue;
        }
        return pos ? [true, null] : null;
      }
      return [pos, false];
    };
    const latticeBasis = (vectors) => {
      let rows = vectors.filter((v) => v.some((x) => x)).map((v) => v.slice());
      const basis = [], n = vectors.length ? vectors[0].length : 0;
      for (let col = 0; rows.length && col < n; col++) {
        for (;;) {
          const nonzero = rows.filter((r) => r[col]);
          if (nonzero.length <= 1) break;
          nonzero.sort((a, b) => Math.abs(a[col]) - Math.abs(b[col]));
          const pivot = nonzero[0];
          for (const r of nonzero.slice(1)) {
            const factor = Math.floor(r[col] / pivot[col]);
            for (let k = 0; k < n; k++) r[k] -= factor * pivot[k];
          }
          rows = rows.filter((r) => r.some((x) => x));
        }
        const nonzero = rows.filter((r) => r[col]);
        if (nonzero.length) { basis.push(nonzero[0]); rows = rows.filter((r) => r !== nonzero[0]); }
      }
      return basis;
    };
    const polygonPart = (ms) => { // ms: [[exponents, coefficient]], three variables
      const sorted = [...ms].sort((a, b) => cmpExps(a[0], b[0]));
      const first = sorted[0][0];
      const basis = latticeBasis(sorted.slice(1).map(([m]) => m.map((a, i) => a - first[i])));
      if (basis.length !== 2) return null;
      let [b1, b2] = basis;
      for (;;) { // Lagrange-Gauss reduction, as in Python
        let n1 = dotI(b1, b1); const n2 = dotI(b2, b2);
        if (n2 < n1) { [b1, b2] = [b2, b1]; n1 = n2; }
        const mu = new Q(BigInt(dotI(b1, b2)), BigInt(n1));
        const num = mu.n * 2n + mu.d, den = 2n * mu.d; // nearest integer: floor(mu + 1/2)
        const k = Number(num >= 0n ? num / den : -((-num + den - 1n) / den));
        if (k === 0) break;
        b2 = b2.map((y, i) => y - k * b1[i]);
      }
      let pair = null;
      for (let i = 0; i < 3 && !pair; i++) for (let j = i + 1; j < 3; j++) if (b1[i] * b2[j] - b1[j] * b2[i]) { pair = [i, j]; break; }
      const [i, j] = pair, det2 = b1[i] * b2[j] - b1[j] * b2[i];
      const g = new Map();
      for (const [m, c] of ms) {
        const d = m.map((a, t) => a - first[t]);
        const n1 = d[i] * b2[j] - d[j] * b2[i], n2 = b1[i] * d[j] - b1[j] * d[i];
        if (n1 % det2 || n2 % det2) return null;
        const k1 = n1 / det2, k2 = n2 / det2;
        if (d.some((e, t) => k1 * b1[t] + k2 * b2[t] !== e)) return null;
        g.set(key([k1, k2]), c);
      }
      return g;
    };
    const faceSigns3 = (f) => {
      const signs = new Set([...f.values()].map((c) => c.sign() > 0));
      if (signs.size === 1) return [[...signs][0], false];
      const ms = [...f].map(([k, c]) => [exps(k), c]);
      const p = segment(ms);
      if (p) return univariateSigns(p);
      if (positiveBlocks(ms)) return [true, false];
      if (positiveBlocks(ms.map(([m, c]) => [m, c.neg()]))) return [false, false];
      const g = polygonPart(ms);
      if (g) {
        const sg = bivariateSigns(g);
        if (sg !== null && sg[1] !== null) return sg;
        if (sg !== null && sg[0]) return [true, null];
      }
      for (const [m, c] of ms)
        if (c.sign() > 0 && DIRECTIONS.some((d) => ms.every(([o]) => o === m || dotI(d, m) < dotI(d, o)))) return [true, null];
      return null;
    };
    const crossI = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    const pairs = (xs) => { const out = []; for (let i = 0; i < xs.length; i++) for (let j = i + 1; j < xs.length; j++) out.push([xs[i], xs[j]]); return out; };
    const candidateRays = (D, R, n) => {
      const vectors = new Map();
      for (const f of [D, R]) for (const [p, q] of pairs([...f.keys()].map(exps).sort(cmpExps))) { const v = p.map((x, i) => x - q[i]); vectors.set(key(v), v); }
      for (let i = 0; i < n; i++) { const v = Array.from({ length: n }, (_, j) => +(i === j)); vectors.set(key(v), v); }
      const vs = [...vectors.values()];
      const normals = n === 2 ? vs.map((d) => [d[1], -d[0]]) : pairs(vs).map(([a, b]) => crossI(a, b));
      const rays = new Map();
      for (let w of normals) {
        if (w.every((x) => x <= 0)) w = w.map((x) => -x);
        if (w.some((x) => x < 0) || !w.some((x) => x)) continue;
        const g = w.reduce((acc, x) => igcd(acc, x), 0);
        const r = w.map((x) => x / g); rays.set(key(r), r);
      }
      return [...rays.values()];
    };
    function decide(D, R) { // [status, q_all as Q or null], as feasible_germ_check.decide
      const n = exps([...D.keys()][0]).length;
      for (let i = 0; i < n; i++)
        if (![...D.keys()].map(exps).some((m) => m[i] && m.reduce((a, b) => a + b, 0) === m[i])) throw new Error("the base must contain a pure power of every coordinate");
      const rays = candidateRays(D, R, n);
      const weights = new Map(rays.filter((w) => Math.min(...w) > 0).map((w) => [key(w), w]));
      if (n > 2) for (const [a, b] of pairs(rays)) { const w = a.map((x, i) => x + b[i]); if (Math.min(...w) > 0) weights.set(key(w), w); }
      const signs = n === 2 ? faceSigns2 : faceSigns3;
      const cache = new Map(), rows = [];
      const sig = (f) => [...f].map(([k, c]) => `${k}:${c}`).sort().join(";");
      for (const w of weights.values()) {
        const [orderD, dPart] = part(D, w), [orderR, rPart] = part(R, w);
        const kd = "D" + sig(dPart), kr = "R" + sig(rPart);
        if (!cache.has(kd)) cache.set(kd, signs(dPart));
        if (!cache.has(kr)) cache.set(kr, signs(rPart));
        const dSign = cache.get(kd), rSign = cache.get(kr);
        if (dSign == null || rSign == null || dSign[1] == null) return ["undecided", null];
        rows.push({ r: new Q(BigInt(orderR), BigInt(orderD)), rPart, rSign, dSign });
      }
      let qAll = null;
      for (const row of rows) if (row.rSign[0] && (!qAll || row.r.lt(qAll))) qAll = row.r;
      if (rows.some((row) => row.dSign[1])) return ["base", qAll];
      const cut = !qAll ? Q.ONE : (qAll.lt(Q.ONE) ? qAll : Q.ONE);
      const zeros = rows.filter((row) => row.rSign[1]).map((row) => new Set(row.rPart.keys()));
      if (zeros.length) {
        const low = rows.filter((row) => row.r.lt(cut)).map((row) => new Set(row.rPart.keys()));
        if (zeros.some((z) => low.some((face) => [...z].every((m) => face.has(m))))) return ["unresolved", qAll];
      }
      return qAll && qAll.lt(Q.ONE) ? ["law", qAll] : ["zero", qAll];
    }
    const REASONS = {
      law: "(N1) and (N2) hold and q_all < 1: Δ(s) ~ C s^γ with γ = 1/(1 − q_all); Theorem 3 gives no C",
      zero: "(N1) and (N2) hold and q_all ≥ 1 (or no weight qualifies): Δ(s) = 0 for all small s",
      unresolved: "(N2) fails: a face part of R with a zero lies below the selected degree",
      base: "(N1) fails: a face part of D vanishes in the open orthant; q_all only bounds q above",
      undecided: "a three-variable sign question that the exact test cannot settle",
    };
    const outside = (reason) => ({ status: "outside", reason, q_all: null, gamma: null });
    // As gitcalculator.germ.theorem3, on the certificate's exact local model.
    function theorem3(model, gain, status) {
      if (!model) return outside("no simple vertex with an edge chart");
      const D = new Map([...model.loss].filter(([, c]) => !c.isZero())), R = new Map([...(gain || new Map())].filter(([, c]) => !c.isZero()));
      if (!D.size || !R.size) return outside("D or R is not a nonzero polynomial in the edge chart");
      if (status("H0") !== "exact") return outside("v is not shown to be the unique maximizer of F (Hypothesis 0)");
      if (model.n !== 2 && model.n !== 3) return outside("the exact sign tests are implemented for two and three variables");
      let found;
      try { found = decide(D, R); } catch (error) { return outside(error.message); }
      const [st, q] = found;
      const gamma = st === "law" ? Q.ONE.div(Q.ONE.sub(q)) : null;
      const law = { status: st, reason: REASONS[st], q_all: q ? String(q) : null, gamma: gamma ? String(gamma) : null };
      if (st === "law") law.constant = constant(D, R, q); // Proposition K: the constant Theorem 3 leaves out
      return law;
    }
    // Proposition K (docs/PROPOSITION_K.md), as gitcalculator.propk.constant, step for step: the constant of the
    // law, exact in two variables wherever the maximizer reduces to a rational power, numeric in three.
    const PK = {
      SOURCE: "Proposition K of docs/PROPOSITION_K.md (proved there and read by one reviewing session, not independently reviewed; it rests on Theorem 3, whose note is not independently reviewed either)",
      NUMERIC_3D: "numeric: deterministic search in log coordinates on (0,∞)², a lower estimate of the sup, typically about 12 significant digits, not certified",
      NUMERIC_2D: "numeric: the maximizer is an irrational root, so C is algebraic; 12 significant digits",
      SPAN: 40.0, GRID: 25, POLISH: 6, ITERATIONS: 400, TIE: 1e-9,
    };
    const text12 = (x) => { // Python's format(x, ".12g")
      if (x === 0) return "0";
      const [mant, e] = x.toExponential(11).split("e"), E = parseInt(e, 10);
      if (E < -4 || E >= 12) {
        const m = mant.includes(".") ? mant.replace(/\.?0+$/, "") : mant;
        return `${m}e${E < 0 ? "-" : "+"}${String(Math.abs(E)).padStart(2, "0")}`;
      }
      const f = x.toFixed(11 - E);
      return f.includes(".") ? f.replace(/\.?0+$/, "") : f;
    };
    const logBig = (b) => { const t = b.toString(); return t.length <= 300 ? Math.log(Number(b)) : Math.log(Number(t.slice(0, 17))) + (t.length - 17) * Math.LN10; };
    const logQ = (x) => logBig(x.n) - logBig(x.d);
    const blcm = (a, b) => (a / bgcdT(a, b)) * b;
    const bgcdT = (a, b) => { if (a < 0n) a = -a; if (b < 0n) b = -b; while (b) [a, b] = [b, a % b]; return a; };
    const valueAt = (p, x) => { let acc = Q.ZERO; for (let i = p.length - 1; i >= 0; i--) acc = acc.mul(x).add(p[i]); return acc; };
    const mulP = (p, q) => {
      if (!p.length || !q.length) return [];
      const out = Array.from({ length: p.length + q.length - 1 }, () => Q.ZERO);
      p.forEach((a, i) => { if (!a.isZero()) q.forEach((b, j) => { out[i + j] = out[i + j].add(a.mul(b)); }); });
      return out;
    };
    const maxQ = (a, b) => (a.gt(b) ? a : b);
    const simplest = (lo, hi) => { // least denominator in [lo, hi], 0 < lo < hi
      const whole = lo.floor(), w = new Q(whole);
      if (w.eq(lo)) return w;
      const up = new Q(whole + 1n);
      if (up.le(hi)) return up;
      return up.sub(Q.ONE).add(Q.ONE.div(simplest(Q.ONE.div(hi.sub(w)), Q.ONE.div(lo.sub(w)))));
    };
    const sturmChain = (p) => { const chain = [trim(p), derivative(p)]; while (chain[chain.length - 1].length) chain.push(divide(chain[chain.length - 2], chain[chain.length - 1])[1].map((c) => c.neg())); return chain.filter((q) => q.length); };
    const signChanges = (chain, x) => { const signs = chain.map((q) => valueAt(q, x)).filter((v) => !v.isZero()).map((v) => v.sign() > 0); let k = 0; for (let i = 1; i < signs.length; i++) if (signs[i] !== signs[i - 1]) k++; return k; };
    const rootsOf = (p) => { // [lo, hi, exact]: lo == hi for a rational root, else a 2^-100-wide bracket
      p = trim(p);
      while (p.length && p[0].isZero()) p = p.slice(1);
      if (p.length < 2) return [];
      const sf = trim(divide(p, monicGcd(p, derivative(p)))[0]);
      const scale = sf.reduce((acc, c) => blcm(acc, c.d), 1n);
      const lead = sf[sf.length - 1].mul(new Q(scale)).abs();
      let bound = Q.ZERO;
      for (const c of sf.slice(0, -1)) bound = maxQ(bound, c.div(sf[sf.length - 1]).abs());
      bound = bound.add(Q.ONE);
      const chain = sturmChain(sf), count = (lo, hi) => signChanges(chain, lo) - signChanges(chain, hi);
      const narrow = new Q(1n).div(lead.mul(lead).mul(Q.of(2))), tiny = new Q(1n, 2n ** 100n);
      const pending = [[Q.ZERO, bound]], found = [];
      while (pending.length) {
        let [lo, hi] = pending.pop();
        const roots = count(lo, hi);
        if (roots === 0) continue;
        if (roots > 1) {
          const mid = lo.add(hi).div(Q.of(2));
          if (valueAt(sf, mid).isZero()) {
            found.push([mid, mid, true]);
            let gap = hi.sub(lo).div(Q.of(4));
            while (valueAt(sf, mid.sub(gap)).isZero() || valueAt(sf, mid.add(gap)).isZero() || count(mid.sub(gap), mid.add(gap)) > 1) gap = gap.div(Q.of(2));
            pending.push([mid.add(gap), hi], [lo, mid.sub(gap)]);
          } else pending.push([mid, hi], [lo, mid]);
          continue;
        }
        const lowPositive = valueAt(sf, lo).sign() > 0;
        while (hi.sub(lo).gt(narrow) || hi.sub(lo).gt(tiny.mul(maxQ(hi, Q.ONE)))) {
          const mid = lo.add(hi).div(Q.of(2)), v = valueAt(sf, mid);
          if (v.isZero()) { lo = hi = mid; break; }
          if ((v.sign() > 0) === lowPositive) lo = mid; else hi = mid;
        }
        if (lo.eq(hi)) { found.push([lo, lo, true]); continue; }
        const guess = simplest(lo, hi);
        found.push(valueAt(sf, guess).isZero() ? [guess, guess, true] : [lo, hi, false]);
      }
      return found.sort((x, y) => x[0].cmp(y[0]) || x[1].cmp(y[1]));
    };
    class Infinite extends Error {}
    const reduceFace = (rPart, dPart, a, b) => { // R_w^b / D_w^a on (z, 1) as y^m F(y)^b / G(y)^a, y = z^g
      const collect = (part) => { const out = new Map(); for (const [k, c] of part) { const e = exps(k)[0]; out.set(e, (out.get(e) || Q.ZERO).add(c)); } return new Map([...out].filter(([, c]) => !c.isZero())); };
      const f = collect(rPart), g = collect(dPart);
      const lowF = Math.min(...f.keys()), lowG = Math.min(...g.keys());
      let step = 0;
      for (const e of f.keys()) step = igcd(step, e - lowF);
      for (const e of g.keys()) step = igcd(step, e - lowG);
      step = igcd(step, b * lowF - a * lowG);
      if (step === 0) return [0, [f.get(lowF)], [g.get(lowG)]];
      const spread = (h, low) => { const out = Array.from({ length: (Math.max(...h.keys()) - low) / step + 1 }, () => Q.ZERO); for (const [e, c] of h) out[(e - low) / step] = c; return out; };
      return [(b * lowF - a * lowG) / step, spread(f, lowF), spread(g, lowG)];
    };
    const radical = (h, lo, hi, F, G, m, a, b) => { // B^b = kappa * rho^(E/p) at an irrational root, or null
      for (let p = 2; p < h.length; p++) {
        const rho = simplest(lo.pow(p), hi.pow(p));
        const binomial = [rho.neg(), ...Array.from({ length: p - 1 }, () => Q.ZERO), Q.ONE];
        if (trim(divide(h, binomial)[1]).length) continue;
        const reduced = [];
        for (const P of [F, G]) {
          const classes = new Map();
          P.forEach((c, i) => { if (!c.isZero()) classes.set(i % p, (classes.get(i % p) || Q.ZERO).add(c.mul(rho.pow(Math.floor(i / p))))); });
          const live = [...classes].filter(([, c]) => !c.isZero());
          if (live.length !== 1) return null;
          reduced.push(live[0]);
        }
        const [[rf, cf], [rg, cg]] = reduced;
        return [cf.pow(b).div(cg.pow(a)), rho, m + b * rf - a * rg, p];
      }
      return null;
    };
    const sup2 = (dPart, rPart, a, b) => {
      const [m, F, G] = reduceFace(rPart, dPart, a, b);
      const at = (y) => y.pow(m).mul(valueAt(F, y).pow(b)).div(valueAt(G, y).pow(a));
      const candidates = [];
      for (const top of [false, true]) {
        const [leadF, leadG] = top ? [F[F.length - 1], G[G.length - 1]] : [F[0], G[0]];
        if (leadF.sign() <= 0) continue;
        const power = top ? m + b * (F.length - 1) - a * (G.length - 1) : m;
        if (top ? power > 0 : power < 0) throw new Infinite("the ratio grows without bound at an end of the orthant");
        if (power === 0) { const v = leadF.pow(b).div(leadG.pow(a)); candidates.push([v.toNumber(), [v, Q.ONE, 0, 1]]); }
      }
      const dF = derivative(F), dG = derivative(G);
      const h = subtract(subtract(mulP(F, G).map((c) => c.mul(Q.of(m))), [Q.ZERO, ...mulP(dF.length ? dF : [Q.ZERO], G).map((c) => c.mul(Q.of(-b)))]),
        [Q.ZERO, ...mulP(F, dG.length ? dG : [Q.ZERO]).map((c) => c.mul(Q.of(a)))]);
      const roots = h.length ? rootsOf(h) : [[Q.ONE, Q.ONE, true]];
      for (const [lo, hi, exact] of roots) {
        const y = exact ? lo : lo.add(hi).div(Q.of(2));
        if (valueAt(F, y).sign() > 0) {
          const v = at(y);
          candidates.push([v.toNumber(), exact ? [v, Q.ONE, 0, 1] : radical(h, lo, hi, F, G, m, a, b)]);
        }
      }
      if (!candidates.length) return null;
      let best = candidates[0];
      for (const c of candidates) if (c[0] > best[0]) best = c;
      return best;
    };
    const nelderMead = (f, start, step) => {
      let simplex = [[start[0], start[1]], [start[0] + step, start[1]], [start[0], start[1] + step]];
      let values = simplex.map((p) => f(p[0], p[1]));
      for (let it = 0; it < PK.ITERATIONS; it++) {
        const order = [0, 1, 2].sort((i, j) => values[j] - values[i]);
        simplex = order.map((i) => simplex[i]); values = order.map((i) => values[i]);
        if (Math.abs(simplex[0][0] - simplex[2][0]) + Math.abs(simplex[0][1] - simplex[2][1]) < 1e-13) break;
        const cx = (simplex[0][0] + simplex[1][0]) / 2, cy = (simplex[0][1] + simplex[1][1]) / 2;
        const rx = 2 * cx - simplex[2][0], ry = 2 * cy - simplex[2][1], fr = f(rx, ry);
        if (fr > values[0]) {
          const ex = 3 * cx - 2 * simplex[2][0], ey = 3 * cy - 2 * simplex[2][1], fe = f(ex, ey);
          if (fe > fr) { simplex[2] = [ex, ey]; values[2] = fe; } else { simplex[2] = [rx, ry]; values[2] = fr; }
        } else if (fr > values[1]) { simplex[2] = [rx, ry]; values[2] = fr; }
        else {
          const kx = (cx + simplex[2][0]) / 2, ky = (cy + simplex[2][1]) / 2, fk = f(kx, ky);
          if (fk > values[2]) { simplex[2] = [kx, ky]; values[2] = fk; }
          else for (const i of [1, 2]) { simplex[i] = [(simplex[0][0] + simplex[i][0]) / 2, (simplex[0][1] + simplex[i][1]) / 2]; values[i] = f(simplex[i][0], simplex[i][1]); }
        }
      }
      let best = 0;
      for (const i of [1, 2]) if (values[i] > values[best]) best = i;
      return [values[best], simplex[best][0], simplex[best][1]];
    };
    const clamp = (x) => (x < -PK.SPAN ? -PK.SPAN : x > PK.SPAN ? PK.SPAN : x);
    const sup3 = (dPart, rPart, q) => {
      const qf = Number(q.n) / Number(q.d);
      const terms = (part) => [...part].map(([k, c]) => [exps(k), c]).sort((x, y) => cmpExps(x[0], y[0])).map(([e, c]) => [e[0], e[1], c.toNumber()]);
      const dm = terms(dPart), rm = terms(rPart);
      const ratio = (u, v) => {
        u = clamp(u); v = clamp(v);
        let r = 0;
        for (const [i, j, c] of rm) r += c * Math.exp(i * u + j * v);
        if (r <= 0) return 0;
        let d = 0;
        for (const [i, j, c] of dm) d += c * Math.exp(i * u + j * v);
        return r / Math.pow(d, qf);
      };
      const points = Array.from({ length: PK.GRID }, (_, k) => -PK.SPAN * 0.9 + 1.8 * PK.SPAN * k / (PK.GRID - 1));
      const grid = [];
      for (const u of points) for (const v of points) grid.push([ratio(u, v), u, v]);
      grid.sort((x, y) => y[0] - x[0]);
      if (grid[0][0] <= 0) return null;
      let best = grid[0][0];
      for (const [, u, v] of grid.slice(0, PK.POLISH)) best = Math.max(best, nelderMead(ratio, [u, v], 1.8 * PK.SPAN / (PK.GRID - 1))[0]);
      return best;
    };
    const iroot = (n, k) => { // integer k-th root of n >= 0 when n is a perfect power, else null
      let lo = 0n, hi = 1n << BigInt(Math.floor(n.toString(2).length / k) + 1);
      while (lo < hi) { const mid = (lo + hi + 1n) / 2n; if (mid ** BigInt(k) <= n) lo = mid; else hi = mid - 1n; }
      return lo ** BigInt(k) === n ? lo : null;
    };
    const rationalRoot = (x, k) => { if (k === 1) return x; const t = iroot(x.n, k), b = iroot(x.d, k); return t != null && b != null ? new Q(t, b) : null; };
    function constant(D, R, q) {
      const n = exps([...D.keys()][0]).length, a = Number(q.n), b = Number(q.d), k = b - a;
      const failed = (reason) => ({ status: "failed", reason, C: null, C_power: null, value: null, precision: null, weights: [], pairs: 0, source: PK.SOURCE });
      const rows = [];
      for (const w of candidateRays(D, R, n).filter((w) => Math.min(...w) > 0).sort(cmpExps)) {
        const [orderD, dPart] = part(D, w), [orderR, rPart] = part(R, w);
        if (!new Q(BigInt(orderR), BigInt(orderD)).eq(q)) continue;
        let found;
        try {
          if (n === 2) found = sup2(dPart, rPart, a, b);
          else { const v = sup3(dPart, rPart, q); found = v == null ? null : [Math.pow(v, b), null]; }
        } catch (error) { if (error instanceof Infinite) return failed(error.message); throw error; }
        if (found) rows.push([w, dPart, rPart, found]);
      }
      if (!rows.length) return failed("no ray with r(w) = q has R_w > 0 somewhere");
      let [best, form] = rows[0][3];
      for (const row of rows) if (row[3][0] > best) [best, form] = row[3];
      const deciding = rows.filter((row) => row[3][0] >= best * (1 - PK.TIE));
      const weights = deciding.map((row) => row[0].slice());
      const sig = (f) => [...f].map(([kk, c]) => `${kk}:${c}`).sort().join(";");
      const pairs = new Set(deciding.map((row) => sig(row[1]) + "|" + sig(row[2]))).size;
      const factor = new Q(BigInt(k), BigInt(b)).pow(k).mul(q.pow(a)); // C^k = factor * B^b
      if (form && deciding.every((row) => row[3][1] != null)) {
        const [kappa, rho, E0, p0] = form, d = igcd(E0, p0), p = p0 / d, E = E0 / d;
        const power = factor.mul(kappa).pow(p).mul(rho.pow(E)), N = k * p, root = rationalRoot(power, N);
        return { status: "exact", C: root != null ? String(root) : `(${power})**(1/${N})`, C_power: { k: N, value: String(power) },
          value: text12(Math.exp(logQ(power) / N)), precision: "exact", weights, pairs, source: PK.SOURCE };
      }
      return { status: "numeric", C: null, C_power: null, value: text12(Math.exp((Math.log(factor.toNumber()) + Math.log(best)) / k)),
        precision: n === 3 ? PK.NUMERIC_3D : PK.NUMERIC_2D, weights, pairs, source: PK.SOURCE };
    }
    return { decide, theorem3, constant, text12, faceSigns3 };
  })();

  function envelope(model, gain, cutoff) {
    const entries = [...gain].map(([k, c]) => [exps(k), c]);
    const negatives = entries.filter(([, c]) => c.sign() < 0).map(([e]) => e);
    const uncontrolled = [], absorbed = [];
    entries.sort((a, b) => (key(a[0]) < key(b[0]) ? -1 : 1)).forEach(([e, c]) => {
      if (c.sign() <= 0 || wdeg(e, model.weights).ge(cutoff)) return;
      const divisor = negatives.find((nmono) => divides(nmono, e));
      const text = monomialText(e, model.axes);
      if (divisor) absorbed.push(`${text} by −${monomialText(divisor, model.axes)}`);
      else uncontrolled.push(`${text} (degree ${wdeg(e, model.weights)})`);
    });
    return { ok: !uncontrolled.length, uncontrolled, absorbed };
  }

  // The edges that occur in some positive term of −D + sR, as certify.positive_edges; the others can only lower it.
  function positiveEdges(loss, gain, n) {
    const positive = [...[...loss].filter(([, c]) => c.sign() < 0), ...[...gain].filter(([, c]) => c.sign() > 0)].map(([k]) => exps(k));
    return Array.from({ length: n }, (_, i) => i).filter((i) => positive.some((e) => e[i]));
  }
  // The edge reduction, as certify._kept_edges: D and R on the face spanned by the positive edges, or null when that is all of them.
  function keptEdges(model, gain) {
    const kept = positiveEdges(model.loss, gain, model.n);
    if (kept.length === model.n) return null;
    const restrict = (p) => new Map([...p].map(([k, c]) => [exps(k), c]).filter(([e]) => e.every((x, i) => !x || kept.includes(i))).map(([e, c]) => [key(kept.map((i) => e[i])), c]));
    return { n: kept.length, axes: kept.map((i) => model.axes[i]), loss: restrict(model.loss), gain: restrict(gain), weights: null };
  }
  // Hypotheses 1–5 on the kept edges, as certify._face_law: { qStar } when all of them hold exactly (null for zero response), else null.
  function faceLaw(kept) {
    const orders = [];
    for (let i = 0; i < kept.n; i++) {
      const pure = [...kept.loss].map(([k, c]) => [exps(k), c]).filter(([e]) => e[i] && e.every((x, j) => j === i || !x)).sort((a, b) => a[0][i] - b[0][i])[0];
      if (!pure || pure[0][i] < 2 || pure[1].sign() <= 0) return null;
      orders.push(pure[0][i]);
    }
    kept.weights = orders.map((b) => new Q(1n, BigInt(b)));
    const principal = new Set(orders.map((b, i) => key(orders.map((_, j) => (j === i ? b : 0)))));
    if ([...kept.loss.keys()].some((k) => !principal.has(k) && wdeg(exps(k), kept.weights).le(Q.ONE))) return null;
    const { table, qStar } = faceTable(kept, kept.gain);
    if (table.some((e) => e.status === "unresolved")) return null;
    if (!envelope(kept, kept.gain, qStar || Q.ONE).ok && signEnvelope(kept, kept.gain) === null) return null;
    return { qStar };
  }

  /* Certify everything that depends on G, for a fixed value of the parameter t. */
  function analyze(local, request, t) {
    const { model } = local;
    const result = JSON.parse(JSON.stringify(local.result));
    const links = result.links;
    if (!model) return { result, gain: null };
    let pertTree;
    try { pertTree = parseExpression(request.perturbation, model.n, !!t); }
    catch (error) { result.status = "not_applicable"; result.reason = error.message; return { result, gain: null }; }
    let gain;
    try { gain = centered(transport(pertTree, model, t), model.n); }
    catch (error) { result.reason = `G is not a polynomial: ${error.message}`; result.status = "incomplete"; return { result, gain: null }; }
    model.perturbationTree = pertTree; model.t = t || null;
    model.perturbationAtVertex = evalQ(pertTree, model.vertex, t);
    model.gain = gain; model.kept = null;
    const at = (id) => links.findIndex((l) => l.id === id);
    links.splice(at("H0"), 0, link("transport", "exact", "exact symbolic substitution (independent of the repository's compiler)",
      `D(c) = ${polyText(model.loss, model.axes)}, R(c) = ${polyText(gain, model.axes)}.`, { loss: polyText(model.loss, model.axes), gain: polyText(gain, model.axes) }));
    const status = (id) => (links.find((l) => l.id === id) || {}).status;
    links.push(link("H3", "exact", "exact pullback", gain.size ? `R(c) = ${polyText(gain, model.axes)} is a finite polynomial with R(0) = 0.` : "R ≡ 0 near v: the perturbation is constant there, so Δ(s) = 0."));
    const concludeByAbsorption = () => { // Lemma A decides zero response where the face law cannot (Hypothesis 2 may fail)
      if (["standing", "vertex", "transport", "H0", "H3"].some((id) => status(id) !== "exact")) return false;
      const a = absorption(model, gain);
      if (!a.ok) return false;
      links.push(link("absorption", "exact", "monomial division by a nonnegative loss",
        (a.pairs.length ? `Every positive monomial of R is divisible by a positive monomial of D (${a.pairs.join("; ")}), ` : "R has no positive monomial, ") +
        "and every coefficient of D is nonnegative, so s·R ≤ D on [0, min(ρ, 1)]ⁿ" + (a.s0 ? ` for 0 < s ≤ ${a.s0}` : " for every s > 0") +
        "; with Hypothesis 0, Δ(s) = 0 for all sufficiently small s > 0.", { pairs: a.pairs, s0: a.s0 ? String(a.s0) : null }));
      delete result.open_links;
      Object.assign(result, { status: "zero_response", conclusion: "Δ(s) = 0 for all sufficiently small s > 0", q_star: null, gamma: null });
      return true;
    };
    const concludeByNewton = () => { // Criterion N decides two-edge vertices where the face law and Lemma A cannot
      const problem = model.kept || model;
      if (problem.n !== 2 || !problem.gain.size) return false;
      if (["standing", "vertex", "transport", "H0", "H3"].some((id) => status(id) !== "exact")) return false;
      const v22 = curvedReduction(problem); // V.22 already decides its own family; keep its answer and its receipt
      if (v22 && v22.status === "licensed") return false;
      const faceQ = result.q_star ?? null;
      const cert = N.certificate(problem.loss, problem.gain);
      if (cert.status === "abstain") return false;
      const detail = N.describe(cert, problem.axes);
      delete result.open_links;
      if (cert.status === "zero") {
        links.push(link("newton", "exact", "weighted AM-GM with exact face signs", `Every positive term is covered: ${detail}. With Hypothesis 0, Δ(s) = 0 for small s > 0.`, { certificate: detail }));
        Object.assign(result, { status: "zero_response", conclusion: "Δ(s) = 0 for all sufficiently small s > 0", q_star: null, gamma: null, basis: "Criterion N", face_q_star: faceQ });
        return true;
      }
      const gamma = String(cert.gamma);
      links.push(link("newton", "exact", "weighted AM-GM and a monomial curve", `${detail}. So Δ(s) = Θ(s^${gamma}).`, { certificate: detail, gamma }));
      Object.assign(result, { status: "theorem", conclusion: `Δ(s) = Θ(s^${gamma})`, q_star: null, gamma, basis: "Criterion N", face_q_star: faceQ });
      return true;
    };
    const concludeByReduction = () => { // drop the edges that can only lower the response; the face law, V.22 or Criterion N may decide the rest
      if (["standing", "vertex", "transport", "H0", "H3"].some((id) => status(id) !== "exact")) return false;
      const kept = model.kept = keptEdges(model, gain);
      if (!kept) return false;
      const dropped = model.axes.filter((a) => !kept.axes.includes(a)), lossText = polyText(kept.loss, kept.axes), gainText = polyText(kept.gain, kept.axes);
      const reduction = link("reduction", "exact", "signs of the terms of −D + sR",
        `${dropped.join(" and ")} occur${dropped.length === 1 ? "s" : ""} in no positive term of −D + sR, so for all sufficiently small s > 0, Δ(s) is the response on the face ${dropped.join(" = ")} = 0, where D = ${lossText} and R = ${gainText}.`,
        { dropped, kept: kept.axes, loss: lossText, gain: gainText });
      links.push(reduction);
      const law = faceLaw(kept);
      if (!law) return concludeByNewton();
      delete result.open_links;
      if (!law.qStar) {
        reduction.detail += " Hypotheses 1–5 hold there exactly and no face qualifies, so Δ(s) = 0 for all sufficiently small s > 0 (Lemma 2).";
        Object.assign(result, { status: "zero_response", conclusion: "Δ(s) = 0 for all sufficiently small s > 0", q_star: null, gamma: null });
        return true;
      }
      const gamma = String(Q.ONE.div(Q.ONE.sub(law.qStar)));
      reduction.detail += ` Hypotheses 1–5 hold there exactly with q* = ${law.qStar}, so Δ(s) = Θ(s^${gamma}).`;
      Object.assign(result, { status: "theorem", conclusion: `Δ(s) = Θ(s^${gamma})`, q_star: String(law.qStar), gamma });
      return true;
    };
    if (!model.weights) {
      ["faces", "H5", "selection"].forEach((id) => links.push(link(id, "not_reached", "—", "Face weights need the exact principal part (H1/H2).")));
      result.status = "incomplete"; concludeByAbsorption() || concludeByNewton() || concludeByReduction(); return { result, gain };
    }
    if (!gain.size) {
      links.push(link("faces", "exact", "exact face restriction", "Every face is inactive."));
      links.push(link("H5", "exact", "trivial", "R ≡ 0."));
      links.push(link("selection", "exact", "trivial", "Δ(s) = 0 for every s ≥ 0."));
      Object.assign(result, { status: "zero_response", conclusion: "Δ(s) = 0 for every s ≥ 0", q_star: null, gamma: null });
      return { result, gain };
    }
    const { table, qStar } = faceTable(model, gain);
    const counts = {}; table.forEach((e) => { counts[e.status] = (counts[e.status] || 0) + 1; });
    const unresolved = table.some((e) => e.status === "unresolved");
    const publicTable = table.map(({ _q, _initial, ...rest }) => rest);
    const nWinning = table.filter((e) => e.winning).length;
    links.push(link("faces", unresolved ? "unresolved" : "exact", "exact face restriction and rational witnesses",
      (qStar ? `q* = ${qStar} on ${nWinning} face(s); ` : "No face qualifies; ") + Object.keys(counts).sort().map((k) => `${counts[k]} ${k}`).join(", ") + ".", { faces: publicTable }));
    const cutoff = qStar || Q.ONE;
    const env = envelope(model, gain, cutoff);
    const signRoots = env.ok ? null : signEnvelope(model, gain);
    if (signRoots !== null) links.push(link("H5", "exact", "exact sign of R on the orthant (Sturm's theorem)",
      `R is one weighted layer and R ≤ 0 on the whole orthant: on ${model.axes[1]} = 1 it is a polynomial in ${model.axes[0]} with ${signRoots} positive root(s) and no positive value. So R₊ = 0 ≤ K·D₀^${cutoff}; the monomial test alone leaves ${env.uncontrolled.join(", ")} uncontrolled.`,
      { uncontrolled: [], absorbed: env.absorbed, sign_roots: signRoots }));
    else links.push(link("H5", env.ok ? "exact" : "unresolved", "monomial domination and absorption (sufficient test)",
      env.ok ? `Every positive monomial has weighted degree ≥ ${cutoff}` + (env.absorbed.length ? ` or is absorbed (${env.absorbed.join("; ")})` : "") + "."
        : `Positive terms below ${cutoff} are not controlled: ${env.uncontrolled.join(", ")}. A curved approach can open a channel that no coordinate face sees.`,
      { uncontrolled: env.uncontrolled, absorbed: env.absorbed }));
    const open = ["standing", "vertex", "transport", "H0", "H1", "H2", "H3", "faces", "H5"].filter((id) => status(id) !== "exact");
    if (qStar && !open.length) {
      const gamma = Q.ONE.div(Q.ONE.sub(qStar));
      links.push(link("selection", "exact", "Hypotheses 0–5 discharged exactly", `q* = ${qStar}, so Δ(s) = Θ(s^${gamma}).`, { q_star: String(qStar), gamma: String(gamma) }));
      Object.assign(result, { status: "theorem", conclusion: `Δ(s) = Θ(s^${gamma})`, q_star: String(qStar), gamma: String(gamma) });
    } else if (!qStar && !open.length) {
      links.push(link("selection", "exact", "Lemma 2 with R₊ ≤ K·D₀", "No face qualifies and the positive part is dominated by the base: Δ(s) = 0 for all small s > 0."));
      Object.assign(result, { status: "zero_response", conclusion: "Δ(s) = 0 for all sufficiently small s > 0", q_star: null, gamma: null });
    } else {
      const gamma = qStar ? Q.ONE.div(Q.ONE.sub(qStar)) : null;
      links.push(link("selection", qStar ? "unresolved" : "not_reached", "conditional on the open links",
        (qStar ? `The exact face data give q* = ${qStar} and γ = ${gamma}, but ` : "No qualified face; ") + `open links: ${open.join(", ")}.`, { open_links: open }));
      Object.assign(result, { status: "incomplete", conclusion: null, open_links: open, q_star: qStar ? String(qStar) : null, gamma: gamma ? String(gamma) : null });
      if (qStar) result.face_gamma = String(gamma);
      concludeByAbsorption() || concludeByNewton() || concludeByReduction();
    }
    result._table = table; result._qStar = qStar;
    return { result, gain };
  }

  // ===== V.22: exact quadratic elimination ====================================
  function curvedReduction(model) {
    if (model && model.n !== 2) { // only on two edges that the edge reduction left, and only where V.22 applies
      const found = model.kept && model.kept.n === 2 ? curvedReduction(model.kept) : null;
      return found && found.status === "licensed" ? Object.assign(found, { proof_basis: "edge reduction to two edges, then quadratic elimination on them" }) : null;
    }
    if (!model || model.n !== 2 || !model.gain) return null;
    const base = [...model.loss].map(([k, c]) => [exps(k), c]), pert = [...model.gain].map(([k, c]) => [exps(k), c]);
    const out = (reason) => ({ status: "outside_scope", blockers: [reason] });
    if (base.length !== 2 || base.some(([e]) => e.filter((x) => x > 0).length !== 1)) return out("the full base loss must be exactly two pure powers");
    const terms = {};
    for (const [e, c] of base) { const i = e[0] ? 0 : 1; if (terms[i] || e[i] <= 1 || c.sign() <= 0) return out("each base axis needs one positive power of order > 1"); terms[i] = [e[i], c]; }
    const reasons = [];
    for (const xi of [0, 1]) {
      const yi = 1 - xi, [p] = terms[xi], [q, B] = terms[yi];
      const driver = new Map(), remainder = new Map(); let a = Q.ZERO, bad = false;
      for (const [e, c] of pert) { const i = e[xi], j = e[yi]; if (i === 2 && j === 0) a = c.neg(); else if (i === 1 && j > 0) driver.set(j, c); else if (i === 0) remainder.set(j, c); else bad = true; }
      if (bad || a.sign() <= 0 || !driver.size) { reasons.push(`${model.axes[xi]}: requires -a*x**2+x*H(y)+K(y), a>0, H(0)=0`); continue; }
      const r = Math.min(...driver.keys());
      if (driver.get(r).sign() <= 0) { reasons.push(`${model.axes[xi]}: square-center curve is not positive near the origin`); continue; }
      const reduced = new Map(remainder);
      for (const [i, ci] of driver) for (const [j, cj] of driver) reduced.set(i + j, (reduced.get(i + j) || Q.ZERO).add(ci.mul(cj).div(a.mul(new Q(4n)))));
      [...reduced].forEach(([k, c]) => { if (c.isZero()) reduced.delete(k); });
      if (!reduced.size) { reasons.push(`${model.axes[xi]}: reduced gain has no positive initial layer`); continue; }
      const alpha = Math.min(...reduced.keys()), C = reduced.get(alpha);
      if (C.sign() <= 0) { reasons.push(`${model.axes[xi]}: reduced gain has no positive initial layer`); continue; }
      if (!(alpha > 0 && alpha < q)) { reasons.push(`${model.axes[xi]}: reduced order must lie strictly between 0 and ${q}`); continue; }
      if (p * r <= q) { reasons.push(`${model.axes[xi]}: omitted base cost is not subleading (p*r=${p * r} <= q=${q})`); continue; }
      const gamma = new Q(BigInt(q), BigInt(q - alpha));
      const prefactor = C.mul(new Q(BigInt(q - alpha), BigInt(q)));
      const scaleBase = C.mul(new Q(BigInt(alpha))).div(new Q(BigInt(q)).mul(B));
      const power = new Q(BigInt(alpha), BigInt(q - alpha));
      const exact = power.isInt() ? String(prefactor.mul(scaleBase.pow(Number(power.n)))) : `(${prefactor}) * (${scaleBase})**(${power})`;
      const value = prefactor.toNumber() * Math.pow(scaleBase.toNumber(), power.toNumber());
      return { status: "licensed", gamma: String(gamma), coefficient: exact, coefficient_value: value, effective_weight: String(new Q(BigInt(alpha), BigInt(q))),
        eliminated_axis: model.axes[xi], identity: "R = S(y) - a*(x - H(y)/(2*a))**2", proof_basis: "exact full-polynomial transport and quadratic elimination" };
    }
    return out(reasons.join("; "));
  }

  // ===== the ambient-axis counterfactual =======================================
  function ambientAxes(model) {
    if (!model || !model.gain) return null;
    const n = model.n, corners = model.corners;
    const signs = model.vertex.map((v, k) => (corners.every((c) => c[k].ge(v)) ? 1 : -1));
    const ghost = Object.assign({}, model, { generators: signs.map((s, k) => model.vertex.map((_, j) => (j === k ? new Q(BigInt(s)) : Q.ZERO))), axes: signs.map((_, k) => `a${k}`) });
    let loss, gain;
    try {
      loss = pscale(centered(transport(model.baseTree, ghost), n), Q.MINUS_ONE);
      gain = centered(transport(model.perturbationTree, ghost, model.t), n);
    } catch { return null; }
    const orders = [];
    for (let k = 0; k < n; k++) {
      const pure = [...loss].map(([kk, c]) => [exps(kk), c]).filter(([e]) => e[k] && e.reduce((a, b) => a + b, 0) === e[k]).sort((a, b) => a[0][k] - b[0][k]);
      if (!pure.length || pure[0][1].sign() <= 0 || pure[0][0][k] < 2) return null;
      orders.push(pure[0][0][k]);
    }
    if (!gain.size) return null;
    ghost.weights = orders.map((b) => new Q(1n, BigInt(b)));
    const { qStar } = faceTable(ghost, gain);
    const activeRows = model.rows.filter((r, j) => dot(r, model.vertex).eq(model.rhs[j]));
    const infeasible = ghost.generators.map((u, k) => (activeRows.every((r) => dot(r, u).sign() <= 0) ? null : ghost.axes[k])).filter(Boolean);
    return { directions: Object.fromEntries(ghost.axes.map((a, k) => [a, ghost.generators[k].map(String)])), infeasible_directions: infeasible,
      orders: Object.fromEntries(ghost.axes.map((a, k) => [a, orders[k]])), q_star: qStar ? String(qStar) : null, gamma: qStar ? String(Q.ONE.div(Q.ONE.sub(qStar))) : null };
  }

  // ===== certified measurement ===============================================
  const BUDGETS = { quick: { steps: 12, need: 6, starts: 2, iterations: 80 }, standard: { steps: 17, need: 7, starts: 3, iterations: 140 } };
  const DEEPEN = 10; // half-decades searched beyond the budget before a contradiction is reported, as measure.DEEPEN
  const DECADES = 16, GRID_STEP = { 1: 0.25, 2: 0.8, 3: 1.6, 4: 2.67 };
  function nelderMead(f, start, step, iterations) {
    const n = start.length;
    let simplex = [start.slice(), ...start.map((_, i) => start.map((x, j) => (j === i ? x + step : x)))];
    let values = simplex.map(f);
    for (let it = 0; it < iterations; it++) {
      const order = values.map((v, i) => i).sort((a, b) => values[a] - values[b]);
      simplex = order.map((i) => simplex[i]); values = order.map((i) => values[i]);
      let spread = 0; for (let k = 1; k <= n; k++) for (let j = 0; j < n; j++) spread = Math.max(spread, Math.abs(simplex[k][j] - simplex[0][j]));
      if (spread < 1e-7) break;
      const centroid = new Array(n).fill(0).map((_, j) => simplex.slice(0, n).reduce((a, p) => a + p[j], 0) / n);
      const worst = simplex[n];
      const reflected = centroid.map((c, j) => c + (c - worst[j])), fr = f(reflected);
      if (fr < values[0]) { const expanded = centroid.map((c, j) => c + 2 * (c - worst[j])), fe = f(expanded); if (fe < fr) { simplex[n] = expanded; values[n] = fe; } else { simplex[n] = reflected; values[n] = fr; } }
      else if (fr < values[n - 1]) { simplex[n] = reflected; values[n] = fr; }
      else {
        const towards = fr >= values[n] ? worst : reflected;
        const contracted = centroid.map((c, j) => c + 0.5 * (towards[j] - c)), fc = f(contracted);
        if (fc < Math.min(fr, values[n])) { simplex[n] = contracted; values[n] = fc; }
        else { const best = simplex[0]; simplex = [best, ...simplex.slice(1).map((p) => p.map((x, j) => best[j] + 0.5 * (x - best[j])))]; values = [values[0], ...simplex.slice(1).map(f)]; }
      }
    }
    let bi = 0; values.forEach((v, i) => { if (v < values[bi]) bi = i; });
    return [simplex[bi], values[bi]];
  }
  function measure(model, predictions, budgetName = "standard") {
    if (!model || !model.gain || model.baseAtVertex == null) return { status: "not_available", reason: "certified bounds need a simple vertex and polynomial F and G" };
    if (model.n > 4) return { status: "not_available", reason: "the search supports dimension ≤ 4" };
    if (!model.gain.size) return { status: "complete", rows: [], verdicts: [], summary: "R ≡ 0 near v: no gain at any s" };
    const budget = BUDGETS[budgetName], n = model.n, rho = model.rho.toNumber();
    const loss = floatPlan(model.loss), gainPlan = floatPlan(model.gain);
    const faces = []; for (let k = 1; k <= n; k++) for (const f of combinations(n, k)) faces.push(f);
    const champions = [];
    const point = (face, u) => { const c = new Array(n).fill(0); face.forEach((i, j) => { c[i] = rho * Math.pow(10, -Math.min(DECADES, Math.max(0, u[j]))); }); return c; };
    function best(s) {
      let champion = new Array(n).fill(0), championValue = 0;
      const continuations = champions.slice(-2).map(([, c]) => c);
      if (champions.length >= 2) {
        const [[s1, c1], [s2, c2]] = champions.slice(-2), r = Math.log(s / s2) / Math.log(s2 / s1);
        continuations.push(c1.map((a, i) => (a > 0 && c2[i] > 0 ? Math.min(rho, c2[i] * Math.pow(c2[i] / a, r)) : 0)));
      }
      for (const face of faces) {
        const objective = (u) => { const c = point(face, u); return pevalF(loss, c) - s * pevalF(gainPlan, c); };
        const step = GRID_STEP[face.length], axis = [];
        for (let k = 0; k <= Math.floor(DECADES / step); k++) axis.push(k * step);
        let grid = axis.map((a) => [a]);
        for (let d = 1; d < face.length; d++) grid = grid.flatMap((g) => axis.map((a) => [...g, a]));
        const scored = grid.map((u) => [objective(u), u]).sort((a, b) => a[0] - b[0]).slice(0, budget.starts);
        const starts = scored.map(([, u]) => u).concat(continuations.filter((c) => c.every((x, i) => (x > 0) === face.includes(i))).map((c) => face.map((i) => Math.log10(rho / c[i]))));
        for (const start of starts) {
          const [u, value] = nelderMead(objective, start, 1.0, budget.iterations * face.length);
          if (-value > championValue) { champion = point(face, u); championValue = -value; }
        }
      }
      const gainF = (c) => s * pevalF(gainPlan, c) - pevalF(loss, c);
      let bestValue = gainF(champion);
      const orderIdx = champion.map((v, i) => i).sort((a, b) => champion[a] - champion[b]);
      for (const i of orderIdx) if (champion[i] > 0) { const trial = champion.slice(); trial[i] = 0; const v = gainF(trial); if (v >= bestValue - 1e-9 * Math.abs(bestValue)) { champion = trial; bestValue = Math.max(bestValue, v); } }
      if (championValue > 0) champions.push([s, champion]);
      return champion;
    }
    function certifyPoint(cFloat, s) {
      const c = cFloat.map((ci) => (ci > 0 ? (() => { const v = Q.parse(ci.toExponential(11)); return v.lt(model.rho) ? v : model.rho; })() : Q.ZERO));
      const x = model.point(c), feasible = model.contains(x);
      const gain = evalQ(model.baseTree, x).sub(model.baseAtVertex).add(s.mul(evalQ(model.perturbationTree, x, model.t).sub(model.perturbationAtVertex)));
      const chartGain = pevalQ(model.loss, c).neg().add(s.mul(pevalQ(model.gain, c)));
      const lower = feasible && gain.sign() > 0 ? gain : Q.ZERO;
      return { s: floorDecimal(s, 6), lower_bound: floorDecimal(lower), witness_c: c.map((v) => (v.isZero() ? "0" : floorDecimal(v))),
        witness_x: x.map((v) => v.toNumber()), support: model.axes.filter((_, i) => !c[i].isZero()), feasible, pullback_consistent: gain.eq(chartGain), interior: c.every((v) => v.le(model.rho.div(new Q(4n)))) };
    }
    const rows = [];
    const step = (k) => {
      const s = Q.parse(Math.pow(10, -k / 2).toExponential(5));
      const row = certifyPoint(best(s.toNumber()), s);
      row.s_value = String(s.toNumber());
      rows.push(row);
    };
    for (let k = 0; k < budget.steps; k++) {
      step(k);
      if (rows.length >= budget.need && rows.slice(-budget.need).every((r) => r.lower_bound !== "0")) break;
    }
    const trailing = () => {
      const out = [];
      for (let i = rows.length - 1; i >= 0; i--) { if (rows[i].lower_bound === "0") { if (out.length) break; continue; } out.unshift(rows[i]); }
      return out;
    };
    const slopes = (ser) => {
      const pts = ser.map((p) => [Math.log10(Number(p.s_value)), log10Q(Q.parse(p.lower_bound))]);
      const sl = pts.slice(1).map((p, i) => (p[1] - pts[i][1]) / (p[0] - pts[i][0]));
      const tail = sl.slice(-3).sort((a, b) => a - b);
      return [pts, tail.length ? tail[Math.floor(tail.length / 2)] : null];
    };
    const judge = (series) => predictions.map((pr) => {
      const [pts, measured] = slopes(series);
      const out = { id: pr.id, label: pr.label, gamma: String(pr.gamma) };
      if (measured == null || series.length < 3) return Object.assign(out, { verdict: "insufficient" });
      const g = pr.gamma.toNumber(), tol = Math.max(0.15, 0.1 * g);
      const ratios = pts.map(([a, b]) => b - g * a), tail = ratios.slice(-4), growth = tail[tail.length - 1] - tail[0];
      const rising = tail.every((v, i) => i === 0 || v > tail[i - 1]);
      if (measured < g - tol && rising && growth >= 0.2) Object.assign(out, { verdict: "contradicted", detail: `certified lower bounds grow like s^${+measured.toPrecision(3)}, faster than s^${out.gamma}: L(s)/s^γ rises by a factor of 10^${growth.toFixed(1)} as s decreases` });
      else if (Math.abs(measured - g) <= tol) Object.assign(out, { verdict: "consistent", detail: `local slopes approach ${measured.toFixed(3)} (prediction ${g.toFixed(3)})` });
      else Object.assign(out, { verdict: "inconclusive", detail: measured > g ? `lower bounds decay like s^${+measured.toPrecision(3)}; a lower bound below the predicted order may only mean the search missed the optimum` : `slopes near ${measured.toFixed(3)} but the ratio to s^γ has not separated yet` });
      out.ratio_growth_decades = +growth.toFixed(3);
      if (pr.coefficient) out.coefficient_ratio = +(Math.pow(10, ratios[ratios.length - 1]) / pr.coefficient).toFixed(6);
      return out;
    });
    let series = trailing(), verdicts = judge(series), deepened = null;
    if (verdicts.some((v) => v.verdict === "contradicted")) { // as measure.measure: search deeper before calling it
      const start = rows[rows.length - 1].s;
      for (let k = rows.length; k < budget.steps + DEEPEN; k++) step(k);
      const before = new Map(verdicts.map((v) => [v.id, v.verdict]));
      series = trailing(); verdicts = judge(series);
      const to = rows[rows.length - 1].s;
      const cleared = [...before].filter(([id, v]) => v === "contradicted" && verdicts.find((w) => w.id === id).verdict !== "contradicted").map(([id]) => id).sort();
      deepened = { from: start, to, cleared };
      for (const v of verdicts) {
        if (cleared.includes(v.id)) v.detail += `; at s down to ${start} the bounds outgrew s^${v.gamma}, which faded when the search went on to s = ${to}`;
        else if (v.verdict === "contradicted") v.detail += `; it persists down to s = ${to}`;
      }
    }
    const smallest = series.length ? series[series.length - 1] : rows[rows.length - 1];
    const [, measured] = series.length >= 2 ? slopes(series) : [null, null];
    return { status: "complete", method: "log-coordinate face search; witnesses certified by exact rational evaluation in P", budget: budgetName, rows,
      series_length: series.length, measured_exponent: measured == null ? null : +measured.toFixed(4), positive_gain_found: rows.some((r) => r.lower_bound !== "0"),
      support_at_smallest_s: smallest ? smallest.support : [], boundary_dominated: !!smallest && !smallest.interior,
      all_witnesses_feasible: rows.every((r) => r.feasible), pullback_consistent: rows.every((r) => r.pullback_consistent), verdicts,
      ...(deepened ? { deepened } : {}) };
  }

  global.GitCalc = Object.assign(global.GitCalc || {}, {
    Q, floorDecimal, log10Q, parseExpression, parseSystem, evalQ, curvature, transport, centered, polyText, monomialText, exps, key, wdeg,
    pconst, pvar, padd, pscale, pmul, ppow, pevalQ, dot, solveQ, vertexEnum, isBounded, combinations, LINKS, ORDER, link,
    localize, analyze, faceTable, envelope, absorption, positiveEdges, positivePoint, curvedReduction, ambientAxes, measure, NonPolynomial, theorem3: T3.theorem3, decideTheorem3: T3.decide, faceSigns3: T3.faceSigns3, propKConstant: T3.constant,
  });
  global.GitCalc.poly = { uval, uquo, uder, ugcd, usturm, uchanges }; // dense polynomials, for the phase fan
})(typeof globalThis !== "undefined" ? globalThis : this);
