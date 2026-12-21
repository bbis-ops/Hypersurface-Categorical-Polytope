# Known-bad fixture

Every construct below is one that GitHub renders wrongly. Each is tagged with
the rule id that must fire on it.

banned-macro, inline: $\operatorname{ext}(H)$

banned-macro, starred:

$$
p\in\operatorname*{argmax}_{t\in T}C(t)
$$

left-right-brace:

$$
\max_{x\geq0}\left\lbrace s g^\top x-\frac12x^\top Qx\right\rbrace
$$

escaped-brace: $P=\{x:Ax\le b\}$

unknown-spacing: $1-u^2,\thickspace 1-w^2\geq \frac34$

literal-asterisk: $q_*(\theta)$ and $s^{*}=0$

raw-angle: $0<q<1$ and $a,b>0$

tag (manual fix only):

$$
R(c)\le K D_0(c)^{q}\tag{U}
$$

double-backslash-newline (warn only):

$$
\begin{aligned}
a &= b\\
  &= c
\end{aligned}
$$

indented-display-math, nested under a list item with ragged indentation:

- whenever $\mathcal Q$ is nonempty,

  $$
 \Delta(s;\theta)=
 \Theta\left(s^{1/(1-q)}\right).
 $$

latex-delimiters. GitHub renders this as literal text, and any bug inside is
invisible to a scanner that does not recognise the block:

\[
q_*=\min_{F}q_F,\qquad 0<q_F<1
\]

and inline \(a\le b\) too.

A ```math fence is math, so this must fire:

```math
\operatorname{Hom}(L,Z)\cong\operatorname{Hom}(Y,A\sqcup Z)
```

## Markdown-pass rules (GitHub's inline parser, before the math renderer)

underscore-emphasis: an opener after punctuation and a closer after a letter
pair up across two formulas, $\mathrm{ord}_w(R)\le r$ and $q_{\mathrm{all}}$.

math-in-emphasis: *the bound $k\gt0$ holds*.

escaped-punctuation, inline: $s\,t$.

escaped-punctuation, display:

$$
\Delta(s)\sim(1-q)\,q^{q/(1-q)}
$$

inline-math-context: the degree-$N$ jets, a "$\asymp$" sign, the pair
$(c_0+c_1,P)$), and slope $\Delta/$pred; also $\begin{smallmatrix}4&1\\1&4\end{smallmatrix}$.

oneline-display-math, written inside a paragraph:
$$L=\min\lbrace\lambda:\ D\ge a|c|^\lambda\rbrace$$
which GitHub prints as text.

pipe-in-table-math:

| Condition | Formula |
| :--- | :--- |
| Active | $R|_{C}$ is not zero |

## Regions that must NOT be flagged

A fenced code block is code, not math:

```python
x = {"a": 1}
if 0 < x["a"] < 2:
    print(a * b)
```

A shell block:

```bash
grep -c '\thickspace' *.md
```

Inline code spans are not math: `$0<q<1$` and `\operatorname{ext}`.

Ordinary prose with a < b and c > d is untouched, as is an unmatched dollar
sign like $5 in a sentence.

1.3.0: inside a fold-out, display math does not render.

<details>
<summary><strong>Read the proof</strong></summary>

$$
A_Sv=b_S,\qquad A_Su_i=-e_i.
$$

```math
\rho=\|D\|_2\lt 1.
```

</details>

A space just inside a dollar: grid max $\gt $ vertex max.

A typo that leaves a dollar open: $(1,3/4)`. Both points.
