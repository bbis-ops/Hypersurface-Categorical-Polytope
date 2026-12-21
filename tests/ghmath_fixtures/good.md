# Hardened fixture

Every construct below is the GitHub-safe form of its counterpart in bad.md.
This file must always scan clean.

banned-macro, inline: $\mathrm{ext}(H)$

banned-macro, starred:

$$
p\in\mathrm{argmax}_{t\in T}C(t)
$$

left-right-brace:

$$
\max_{x\geq0}\lbrace s g^\top x-\frac12x^\top Qx\rbrace
$$

escaped-brace: $P=\lbrace x:Ax\le b\rbrace$

unknown-spacing: $1-u^2,\quad 1-w^2\geq \frac34$

literal-asterisk: $q_\ast(\theta)$ and $s^{\ast}=0$

raw-angle: $0\lt q\lt 1$ and $a,b\gt 0$

tag, resolved by numbering in prose instead. Call the following condition (U):

$$
R(c)\le K D_0(c)^{q}
$$

double-backslash-newline, resolved with the \cr convention:

$$
\begin{aligned}
a &= b\cr
  &= c
\end{aligned}
$$

indented-display-math, resolved by left-aligning the block:

- whenever $\mathcal Q$ is nonempty,

$$
\Delta(s;\theta)=
\Theta\left(s^{1/(1-q)}\right).
$$

latex-delimiters, resolved by using GitHub's own delimiters:

$$
q_\ast=\min_{F}q_F,\qquad 0\lt q_F\lt 1
$$

and inline $a\le b$ too.

A ```math fence is math, and is written safely here:

```math
\mathrm{Hom}(L,Z)\cong\mathrm{Hom}(Y,A\sqcup Z)
```

## Markdown-pass rules, written safely

underscore-emphasis: protected, $`\mathrm{ord}_w(R)\le r`$ and $`q_{\mathrm{all}}`$.

math-in-emphasis: *the bound $`k\gt0`$ holds*.

escaped-punctuation, inline: $`s\,t`$.

escaped-punctuation, display:

```math
\Delta(s)\sim(1-q)\,q^{q/(1-q)}
```

inline-math-context: the degree-$`N`$ jets, a "$`\asymp`$" sign, the pair
$`(c_0+c_1,P)`$), and slope $\Delta$/pred; also $`\begin{smallmatrix}4&1\\1&4\end{smallmatrix}`$.

oneline-display-math, on its own lines:

$$
L=\min\lbrace\lambda:\ D\ge a|c|^\lambda\rbrace
$$

which GitHub renders.

pipe-in-table-math:

| Condition | Formula |
| :--- | :--- |
| Active | $R\vert_{C}$ is not zero |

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

Inside a fold-out, a display is written in the inline backtick form:

<details>
<summary><strong>Read the proof</strong></summary>

$`\displaystyle A_Sv=b_S,\qquad A_Su_i=-e_i.`$

</details>
