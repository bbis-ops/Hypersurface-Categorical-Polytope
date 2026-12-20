"""Tests for the ghmath publication control.

Run with pytest, or directly:  python tests/test_ghmath.py
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FIXTURES = os.path.join(HERE, "ghmath_fixtures")
sys.path.insert(0, os.path.join(ROOT, "experiments"))

import ghmath  # noqa: E402


def read(name):
    with open(os.path.join(FIXTURES, name), encoding="utf-8") as fh:
        return fh.read()


# --- the fixtures pin the whole catalogue -----------------------------------

def test_every_rule_fires_on_the_bad_fixture():
    found = {f["rule"] for f in ghmath.check_text(read("bad.md"))}
    missing = {r.id for r in ghmath.ALL_RULES} - found
    assert not missing, "rules never exercised by bad.md: %s" % sorted(missing)


def test_good_fixture_is_clean():
    assert ghmath.check_text(read("good.md")) == []


def test_fix_leaves_only_manual_rules():
    fixed, _ = ghmath.fix_text(read("bad.md"))
    remaining = {f["rule"] for f in ghmath.check_text(fixed)}
    manual = {r.id for r in ghmath.RULES if not r.fixable} | ghmath.MANUAL_DOC_RULES
    assert remaining == manual


def test_fix_is_idempotent():
    once, _ = ghmath.fix_text(read("bad.md"))
    twice, changed = ghmath.fix_text(once)
    assert once == twice and changed == 0


# --- span detection ---------------------------------------------------------

def test_code_fences_are_not_math():
    text = "```python\nif 0 < x:\n    y = a * b\n```\n"
    assert ghmath.check_text(text) == []


def test_inline_code_is_not_math():
    assert ghmath.check_text("see `$0<q<1$` here\n") == []


def test_math_fence_is_math():
    text = "```math\n0<q<1\n```\n"
    rules = {f["rule"] for f in ghmath.check_text(text)}
    assert "raw-angle" in rules


def test_prose_angles_are_untouched():
    assert ghmath.check_text("a < b and c > d\n") == []


def test_display_and_inline_both_scanned():
    assert ghmath.check_text("$$0<1$$\n") != []
    assert ghmath.check_text("value $0<1$ here\n") != []


# --- individual fixes -------------------------------------------------------

def fix1(body):
    """Fix a bare inline-math body and return just the math."""
    out, _ = ghmath.fix_text("$" + body + "$")
    return out[1:-1]


def test_escaped_brace_does_not_capture_following_letter():
    # \{x must not become \lbracex, which is an undefined control word
    assert fix1(r"P=\{x:Ax\le b\}") == r"P=\lbrace x:Ax\le b\rbrace"


def test_asterisk_gets_no_spurious_space():
    assert fix1(r"q_*(\theta)") == r"q_\ast(\theta)"


def test_angles_become_lt_gt():
    assert fix1("0<q<1") == r"0\lt q\lt 1"
    assert fix1("a>0") == r"a\gt 0"


def test_operatorname_becomes_mathrm():
    assert fix1(r"\operatorname{ext}(H)") == r"\mathrm{ext}(H)"
    assert fix1(r"\operatorname*{argmax}_t") == r"\mathrm{argmax}_t"


def test_left_right_brace_stripped():
    assert fix1(r"\left\lbrace a\right\rbrace") == r"\lbrace a\rbrace"


def test_unknown_spacing_replaced():
    assert fix1(r"a\thickspace b") == r"a\quad b"


def test_latex_delimiters_are_detected_and_converted():
    text = "Text\n\n\\[\na=b\n\\]\n\nand \\(c\\) inline.\n"
    assert "latex-delimiters" in {f["rule"] for f in ghmath.check_text(text)}
    out, _ = ghmath.fix_text(text)
    assert out == "Text\n\n$$\na=b\n$$\n\nand $c$ inline.\n"


def test_content_inside_latex_delimiters_is_scanned():
    # the whole point: a bug inside \[...\] must not be invisible
    rules = {f["rule"] for f in ghmath.check_text("\\[\n0<q<1\n\\]\n")}
    assert "raw-angle" in rules


def test_latex_delimiters_in_code_are_left_alone():
    text = "```tex\n\\[\na=b\n\\]\n```\n"
    assert ghmath.check_text(text) == []
    out, _ = ghmath.fix_text(text)
    assert out == text


def test_indented_display_math_is_detected_and_left_aligned():
    text = "- item,\n\n  $$\n a=b\n $$\n\nafter\n"
    assert "indented-display-math" in {f["rule"] for f in ghmath.check_text(text)}
    out, _ = ghmath.fix_text(text)
    assert out == "- item,\n\n$$\na=b\n$$\n\nafter\n"


def test_well_formed_display_block_is_not_reindented():
    # internal alignment inside a flush-left block must survive untouched
    text = "$$\n\\begin{aligned}\na &= b\\cr\n  &= c\n\\end{aligned}\n$$\n"
    out, _ = ghmath.fix_text(text)
    assert out == text


def test_indented_display_in_code_fence_is_ignored():
    text = "```markdown\n  $$\n a=b\n $$\n```\n"
    assert ghmath.check_text(text) == []


def test_tag_is_detected_but_not_auto_fixed():
    body = r"x=1\tag{A}"
    assert "tag" in {f["rule"] for f in ghmath.check_text("$$" + body + "$$")}
    assert fix1(body) == body


# --- housekeeping -----------------------------------------------------------

def test_rule_ids_are_unique():
    ids = [r.id for r in ghmath.ALL_RULES]
    assert len(ids) == len(set(ids))


def test_every_rule_documents_provenance():
    for rule in ghmath.ALL_RULES:
        assert rule.since and rule.why
        assert rule.severity in (ghmath.ERROR, ghmath.WARN)


def test_only_markdown_is_collected():
    files = list(ghmath.iter_markdown([ROOT]))
    assert files
    assert all(f.lower().endswith(".md") for f in files)


def test_exit_codes():
    assert ghmath.main([os.path.join(FIXTURES, "good.md"), "--quiet"]) == 0
    assert ghmath.main([os.path.join(FIXTURES, "bad.md"), "--quiet"]) == 1


def test_warnings_alone_do_not_fail_unless_strict(tmpdir=None):
    import tempfile
    warn_only = "$$\n\\begin{aligned}\na &= b\\\\\n  &= c\n\\end{aligned}\n$$\n"
    found = ghmath.check_text(warn_only)
    assert found and all(f["severity"] == ghmath.WARN for f in found)
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "warn.md")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(warn_only)
        assert ghmath.main([p, "--quiet"]) == 0
        assert ghmath.main([p, "--quiet", "--strict"]) == 1


def test_unknown_rule_id_is_rejected():
    assert ghmath.main([FIXTURES, "--only", "no-such-rule", "--quiet"]) == 2



# --- the Markdown pass, seen from outside a formula (1.2.0) -------------------
# Each case below printed as raw text on GitHub's rendered page on 18 December
# 2026 (PRs 47, 48 and 50) and rendered once rewritten as the fix does.

def _rules(text):
    return {f["rule"] for f in ghmath.check_text(text)}


def test_span_after_hyphen_or_quote_is_reported_and_protected():
    for src, want in (("the degree-$N$ jets", "the degree-$`N`$ jets"),
                      ('a "$\\asymp$" sign', 'a "$`\\asymp`$" sign'),
                      ("under the $a$\u2013$c$ diagonal", "under the $a$\u2013$`c`$ diagonal")):
        assert "inline-math-context" in _rules(src), src
        assert ghmath.fix_text(src)[0] == want


def test_paren_before_closing_paren_is_reported():
    src = "| Corollary E (under (N1), $L=\\max(a,b)$) | Proved |"
    assert "inline-math-context" in _rules(src)
    assert "$`L=\\max(a,b)`$)" in ghmath.fix_text(src)[0]


def test_letter_after_closing_dollar_is_reported():
    assert "inline-math-context" in _rules("slope, $\\Delta/$pred")


def test_ordinary_spans_are_not_context_findings():
    ok = "Take $x$, then ($n=2$, $J\\not\\equiv0$) and $q$-order; see $(t,\\ell)$ maps."
    assert "inline-math-context" not in _rules(ok)


def test_span_across_a_line_break_is_not_misread():
    src = "since $\\lvert x\\rvert^2\\le\n3x_3^2$ there ($N=4$). The"
    assert "inline-math-context" not in _rules(src)


def test_oneline_display_in_paragraph_is_split():
    src = "the exponent\n$$L=\\min\\lbrace\\lambda\\rbrace$$\n$D$ is needed"
    assert "oneline-display-math" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "\n\n$$\nL=\\min\\lbrace\\lambda\\rbrace\n$$\n\n" in fixed
    assert _rules(fixed) == set()


def test_oneline_display_on_its_own_is_fine():
    assert _rules("text\n\n$$s^{\\ast}=0.$$\n\nmore") == set()


def test_pipe_in_table_math_becomes_vert():
    src = "| A | B |\n| :--- | :--- |\n| x | $R|_{C}$ is zero |\n"
    assert "pipe-in-table-math" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "$R\\vert _{C}$" in fixed and _rules(fixed) == set()


def test_pipe_outside_tables_is_left_alone():
    assert "pipe-in-table-math" not in _rules("norm $|x|$ here")


def test_underscore_pairs_are_protected_by_fix():
    src = "so $\\mathrm{ord}_w(R)\\le r$ and $q_{\\mathrm{all}}$ agree."
    assert "underscore-emphasis" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "$`\\mathrm{ord}_w(R)\\le r`$" in fixed and _rules(fixed) == set()


def test_math_in_emphasis_is_protected_by_fix():
    src = "*On $C^0$-sufficiency of jets*, Topology"
    assert "math-in-emphasis" in _rules(src)
    assert _rules(ghmath.fix_text(src)[0]) == set()


def test_escaped_punctuation_in_display_becomes_math_fence():
    src = "x\n\n$$\na\\,b\n$$\n\ny"
    assert "escaped-punctuation" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "```math\na\\,b\n```" in fixed and _rules(fixed) == set()


def test_backtick_form_is_never_reported():
    assert _rules("the degree-$`N`$ jets, $`q_{\\rm all}`$, $`a\\,b`$") == set()


# --- fold-outs, edge spaces and stray backticks (1.3.0) --------------------

DETAILS = ("<details>\n<summary><strong>Proof</strong></summary>\n\n"
           "Then\n\n%s\n\nso done.\n\n</details>\n")


def test_display_block_in_details_becomes_displaystyle():
    src = DETAILS % "$$\nA_Sv=b_S,\\qquad\nA_Su_i=-e_i.\n$$"
    assert "display-math-in-details" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "\n$`\\displaystyle A_Sv=b_S,\\qquad A_Su_i=-e_i.`$\n" in fixed
    assert _rules(fixed) == set()


def test_math_fence_in_details_becomes_displaystyle():
    src = DETAILS % "```math\na\\,b\n```"
    assert "display-math-in-details" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "$`\\displaystyle a\\,b`$" in fixed and "```" not in fixed
    assert _rules(fixed) == set()


def test_display_block_outside_details_is_left_alone():
    src = "<details>\n<summary>S</summary>\n\nx\n\n</details>\n\n$$\na=b\n$$\n"
    assert "display-math-in-details" not in _rules(src)


def test_details_in_code_does_not_count():
    src = "`<details>`\n\n$$\na=b\n$$\n"
    assert "display-math-in-details" not in _rules(src)


def test_space_inside_dollar_is_removed():
    src = "shows grid max $\\gt $ vertex max"
    assert "inline-math-space" in _rules(src)
    fixed = ghmath.fix_text(src)[0]
    assert "$\\gt$ vertex" in fixed and _rules(fixed) == set()


def test_dollar_amounts_are_not_spaced_formulas():
    assert "inline-math-space" not in _rules("costs $5 and $10 now")


def test_unpaired_backtick_is_reported_not_fixed():
    src = "gives $(1,3/4)`. Both points\nlie in $[0,1]^2$. The"
    assert "unpaired-backtick" in _rules(src)
    assert ghmath.fix_text(src)[0] == src
    assert "unpaired-backtick" not in _rules("gives $(1,3/4)$ and `code` and $`x`$.")


if __name__ == "__main__":
    failures = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print("PASS %s" % name)
            except AssertionError as exc:
                failures += 1
                print("FAIL %s: %s" % (name, exc))
    print("\n%d failure(s)" % failures)
    sys.exit(1 if failures else 0)
