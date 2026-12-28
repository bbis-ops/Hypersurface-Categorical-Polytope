# germ3d: the exact law of any cornered germ in up to three variables

`python -m gitcalculator germ3d` decides Δ(s) = sup (sR − D) near a vertex for **every** pair of
polynomials D, R in one, two or three variables with rational coefficients, on any pointed polyhedral cone
with rational rays, or at an interior point. It does not use covers or Theorem 3, so it also decides the
germs that no straight cover decides (CE1, CE2, CE3, RV0, PR2 of the cover-rule notes). The proofs are in
[RESEARCH_COMPLETE_3D.md](RESEARCH_COMPLETE_3D.md).

## Install

The rest of the calculator uses the standard library only. This command needs PARI/GP:

```bash
python -m pip install cypari2==2.2.9          # the exact engine
python -m pip install python-flint==0.9.0     # only for the independent direct check in experiments/
```

Without cypari2 the command answers `UNDECIDED` and claims nothing.

## Use

```bash
python -m gitcalculator germ3d --D "x1^4+x2^2+x3^6" --R="-x1^2+x1*x3^2+x2*x3^3" --cone kite
python -m gitcalculator germ3d --D "(x1^2+x2^2-x3^2/4)^2+x3^6" --R x3                 # CE1, square cone
python -m gitcalculator germ3d --D "2*x1^2+2*x2^2" --R="-x1-x2-x1*x2" --interior 2       # interior point
python -m gitcalculator germ3d --D "x1^2+x2^2+x3^2" --R "x1*x2+x3^2-x3^3" --rays "1,0,0;0,1,0;0,0,1"
```

- `--D`, `--R`: polynomials in x1, x2, x3 in PARI syntax (`^` for powers). Write `--R=-x1...` when R
  starts with a minus sign.
- `--cone`: `square` (|x1|, |x2| ≤ x3, the default), `kite`, `orthant`, `quadrant` (two variables), `ray`
  (one variable); or `--rays "a,b,c;d,e,f;…"` with the rays in cyclic order.
- `--interior n`: the vertex is an interior point of R^n; the command covers R^n by its 2^n orthants and
  glues the laws (Proposition S2).
- `--json`: the whole receipt as JSON.

## Reading a receipt

```
PROVED   Delta(s) = C s^3 (1 + o(1)),  C = 0.00231481481481481481
pair       D = x1^4+x2^2+x3^6
           R = -x1^2+x1*x3^2+x2*x3^3
cone       cone(2,0,1; 0,1,1; -1,0,1; 0,-1,1)
rho        rho(t) = B t^q (1 + o(1)),  q = 2/3,  B = 0.25000000000000000000
exact      B is the root of 4*X - 1 in (0.249999…, 0.250000…)
           C is a root of 432*X - 1 (C = 1/432)
check      (H) holds; D >= c|x|^6 on the cone, and no smaller exponent works: D > 0 along every polar arc
           of (l, D) with l = (6)*x3 (Proposition H')
           law rho ~ 0.25 t^2/3; Delta ~ 0.0023148 s^3   [1.4 s]
           carried by a half-branch in interior (polar curve): D ~ 0.148 tau^6, R ~ 0.0699 tau^4, field of degree 1
           12 half-branches examined
proved by  Proposition H or H' (exact test of (H), and D >= c|x|^L), or a Polya certificate; Theorem PC
           with Lemmas M, S and N; Theorem T; Theorem A
code       9653fce99c13 gitcalculator/polar3d.py  …
```

| Line | Meaning |
| :--- | :--- |
| verdict | `PROVED` (every step ran exactly), `OUTSIDE` (the hypothesis below fails, so the question is not posed), `UNDECIDED` (a step could not run; no claim) |
| rho | ρ(t) = sup{R : x in the cone, D(x) ≤ t}. The law is q and B, or ρ = 0 near 0 |
| exact | B and C as real algebraic numbers: an integer polynomial and an interval holding exactly one root |
| check | (H): D > 0 on the cone minus 0 near 0, tested exactly (Proposition H), with the Łojasiewicz exponent L |
| carried by | the half-branch(es) of the polar curve where the supremum is attained; its leading terms give q and B |
| proved by | the statements (Proposition H or H′ or the Pólya certificate, Theorem PC with Lemmas M, S, N, Theorem T, Theorem A, and S2 for glued answers) in [RESEARCH_COMPLETE_3D.md](RESEARCH_COMPLETE_3D.md) that make the verdict a theorem |
| code | git blob ids of the files that produced the answer (`git cat-file -p <id>` shows them) |

Δ follows from ρ by Theorem A: Δ(s) = C s^{1/(1−q)} (1 + o(1)) with C = (1 − q) q^{q/(1−q)} B^{1/(1−q)} when
q < 1, and Δ(s) = 0 for small s when q ≥ 1 or ρ = 0 (zero response).

**Fail closed.** The command never prints a law it did not prove. If PARI is missing, if (H) fails, or if
the engine gives up (it draws up to 60 projections, see below), the verdict is not `PROVED` and there
is no law in the receipt. The exit code is 0 for `PROVED`, 3 for `OUTSIDE`, 2 otherwise.

## The exact site (`gitcalculator/cone_site.py`)

Laws are sections over closed cones of directions:

```python
from gitcalculator.cone_site import Cone, GermSite, polar_engine, refine, star, orthants, glue
S = GermSite("(x1^2+x2^2-x3^2/4)^2+x3^6", "x3", polar_engine)
sq = Cone([(1, 1, 1), (-1, 1, 1), (-1, -1, 1), (1, -1, 1)])
S.law(sq)                                   # rho ~ 1 t^(1/6)
S.check_gluing(sq, refine([sq], 2))         # (True, law, law): exact max gluing over a checked cover
S.check_restriction(sq, Cone([(1, 1, 1), (0, 1, 1), (0, 0, 1)]))
```

- `Law`: q (Fraction) and B (`RealAlg`), or zero; totally ordered by the size of ρ. `join` (union of
  cones), `times` (separable blocks on a product of cones), `C()`, `gamma()`.
- `glue(laws)`: the join, exact (Proposition S2). `covers(cone, pieces)` checks a cover exactly;
  `star`, `refine` and `orthants` build covers.
- `GermSite.stalk_sequence`: laws on cones shrinking to a direction. A stalk can be a limit that is not a
  law (Proposition S4), so the module reports the sequence instead of a single value.
- `gitcalculator/realalg.py`: exact real algebraic numbers (order, sums, products, rational powers) in
  the standard library.

## Running times

One core, PARI 2.17 through cypari2 2.2.9:

| Input | median | 90 % | max |
| :--- | ---: | ---: | ---: |
| 21 named cases of the notes | 0.1 s | 2.6 s | 87 s (DR1) |
| 300 random germs, D of degree 4–8, R of degree 1–6 | 1.8 s | 47 s | 198 s |

73 % of the random germs take under 10 s and 93 % under a minute; all 300 finish under 200 s. The time goes
to exact elimination (resultants and subresultants in two variables, and factoring them). When D's lowest form is positive on the cone, the test of (H) is a Pólya certificate
and takes milliseconds; otherwise it is a polar computation for D and a linear form that is positive on the
cone (Proposition H′), usually well under a second.

## Limits

- Polynomial input with rational coefficients. Analytic germs are covered by Proposition J: their law is
  that of a finite jet once the jet's order reaches the Łojasiewicz exponent L that the receipt prints.
- Cones are pointed, with rays in cyclic order (any polygon of rays in three variables; two rays in two).
  Interior points use `--interior`.
- The browser calculator does not have this engine: it needs PARI, which the browser build does not ship.
- The projection step draws up to 60 projections (12 from a small range, then from growing ranges). A
  projection that fails an exact check is discarded, so a drawn projection never gives a wrong answer;
  Theorem T needs an unbounded sequence, so 60 is a practical cap, after which the verdict is UNDECIDED.
- The command is exact throughout: signs, real roots, B and its comparison between half-branches are
  decided from isolating intervals, not from floating point. The 20-digit decimals in a receipt are for
  reading only.
