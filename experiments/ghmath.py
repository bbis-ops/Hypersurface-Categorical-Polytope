#!/usr/bin/env python3
"""ghmath - publication control for GitHub-rendered mathematics in Markdown.

GitHub does not render LaTeX the way a local KaTeX or pdflatex build does. Its
Markdown pass runs *before* the math renderer and rewrites some characters; its
KaTeX instance then refuses a set of macros outright. Both failures are silent
in local preview and visible only once the file is on github.com.

Every rule below was extracted from a real fix commit, not from documentation.
Run --list-rules to see the catalogue with provenance.

Scope: Markdown only. LaTeX sources (.tex) are compiled by pdflatex and follow
the opposite conventions -- notably `\\\\` is correct there and wrong here - so
this tool never touches them.

Usage:
    python ghmath.py                 # scan ./**/*.md, exit 1 on findings
    python ghmath.py docs README.md  # scan specific paths
    python ghmath.py --fix           # apply the auto-fixable rules in place
    python ghmath.py --list-rules    # print the bug catalogue
    python ghmath.py --json          # machine-readable findings

Stdlib only. Copy this single file into any repository.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import unicodedata

__version__ = "1.3.0"

ERROR = "error"   # known to render wrongly on GitHub
WARN = "warn"     # context-dependent; a human should look


class Rule:
    def __init__(self, rid, severity, since, why, detect, fix=None):
        self.id = rid
        self.severity = severity
        self.since = since
        self.why = why
        self._detect = detect
        self._fix = fix

    @property
    def fixable(self):
        return self._fix is not None

    def detect(self, body):
        return self._detect(body)

    def fix(self, body):
        return self._fix(body) if self._fix else body


def _find(pattern):
    rx = re.compile(pattern)
    return lambda body: [m.group(0) for m in rx.finditer(body)]


def _contains(*needles):
    return lambda body: [n for n in needles if n in body]


def _sub(pattern, repl):
    rx = re.compile(pattern)
    return lambda body: rx.sub(repl, body)


def _sub_macro(pattern, macro):
    """Replace pattern with a control word, guarding against name capture.

    A TeX control word runs to the next non-letter, so a naive `\\{` -> `\\lbrace`
    turns `\\{x` into `\\lbracex`, an undefined macro. Emit a separating space
    only when the following character is a letter, which keeps diffs minimal.
    """
    rx = re.compile(pattern)

    def repl(m):
        nxt = m.string[m.end():m.end() + 1]
        return macro + (" " if nxt.isalpha() else "")

    return lambda body: rx.sub(repl, body)


def _chain(*fixers):
    def run(body):
        for f in fixers:
            body = f(body)
        return body
    return run


def _angle_repl(m):
    return "\\lt " if m.group(1) == "<" else "\\gt "


# Order matters: operatorname is repaired before the literal-asterisk rule, so
# that \operatorname* does not first become \operatorname\ast.
RULES = [
    Rule(
        "banned-macro", ERROR, "2681481, d8813b4",
        "GitHub's KaTeX refuses these outright: 'The following macros are not "
        "allowed'. \\operatorname is rejected in both its plain and starred "
        "forms; \\mathrm is the supported replacement.",
        _contains("\\operatorname", "\\gdef", "\\newcommand", "\\htmlClass",
                  "\\htmlId", "\\htmlStyle", "\\includegraphics", "\\url"),
        _chain(_sub(r"\\operatorname\*\{", "\\\\mathrm{"),
               _sub(r"\\operatorname\{", "\\\\mathrm{")),
    ),
    Rule(
        "left-right-brace", ERROR, "f0085e9",
        "GitHub rejects \\left/\\right wrapped around \\lbrace/\\rbrace. Use "
        "the bare \\lbrace and \\rbrace.",
        _find(r"\\left\\lbrace|\\right\\rbrace|\\left\\\{|\\right\\\}"),
        _chain(_sub_macro(r"\\left\\lbrace", "\\lbrace"),
               _sub_macro(r"\\right\\rbrace", "\\rbrace"),
               _sub_macro(r"\\left\\\{", "\\lbrace"),
               _sub_macro(r"\\right\\\}", "\\rbrace")),
    ),
    Rule(
        "escaped-brace", ERROR, "602f9e1, f221a5f",
        "The Markdown pass eats the backslash in \\{ and \\}, leaving a bare "
        "brace that KaTeX then reads as a group delimiter. Use \\lbrace and "
        "\\rbrace.",
        _find(r"(?<!\\)\\\{|(?<!\\)\\\}"),
        _chain(_sub_macro(r"(?<!\\)\\\{", "\\lbrace"),
               _sub_macro(r"(?<!\\)\\\}", "\\rbrace")),
    ),
    Rule(
        "unknown-spacing", ERROR, "a0f5d89",
        "GitHub's KaTeX build does not know these spacing macros. \\quad is "
        "safe, and so is \\, where Markdown does not see it: in a ```math "
        "fence or in $`...`$ (see escaped-punctuation).",
        _contains("\\thickspace", "\\medspace", "\\thinspace", "\\negthinspace"),
        _chain(_sub_macro(r"\\thickspace", "\\quad"),
               _sub_macro(r"\\medspace", "\\quad"),
               _sub_macro(r"\\thinspace", "\\,"),
               _sub_macro(r"\\negthinspace", "\\!")),
    ),
    Rule(
        "literal-asterisk", ERROR, "8c4c08c, 7fb893b",
        "A literal * inside math is consumed by Markdown emphasis before the "
        "renderer sees it. Use \\ast.",
        _find(r"(?<!\\operatorname)\*"),
        _sub_macro(r"\*", "\\ast"),
    ),
    Rule(
        "raw-angle", ERROR, "5f19e14",
        "Bare < and > let GitHub inject alignment characters into the math. "
        "Inside a table cell this also breaks the row. Use \\lt and \\gt.",
        _find(r"(?<!\\)[<>]"),
        _sub(r"(?<!\\)([<>])", _angle_repl),
    ),
    Rule(
        "tag", ERROR, "d8813b4",
        "\\tag does not render. Number the equation in surrounding prose "
        "instead.",
        _contains("\\tag"),
        None,
    ),
    Rule(
        "double-backslash-newline", WARN, "7fb893b, f221a5f",
        "A \\\\ line break in display math can be swallowed by GitHub's "
        "backslash escaping, collapsing the rows. The hardened documents in "
        "this project use \\cr instead. Context-dependent, so review by hand.",
        _find(r"\\\\(\[[^\]]*\])?\s*(?=\n|$)"),
        None,
    ),
]

RULES_BY_ID = {r.id: r for r in RULES}

_FENCE = re.compile(r"^[ \t]*(```+|~~~+)[ \t]*([^\n`]*)\n(.*?)^[ \t]*\1[ \t]*$",
                    re.S | re.M)
_INLINE_CODE = re.compile(r"`[^`\n]*`")
_DISPLAY = re.compile(r"\$\$(.+?)\$\$", re.S)
_INLINE_MATH = re.compile(r"(?<![\$\\])\$([^\$\n]+?)(?<!\\)\$(?!\$)")
# GitHub does not treat these as math, but authors write them and the content
# inside still needs checking, so they are recognised as spans.
_LATEX_DISPLAY = re.compile(r"\\\[(.+?)\\\]", re.S)
_LATEX_INLINE = re.compile(r"\\\((.+?)\\\)", re.S)


def _blank(text, start, end):
    """Replace a slice with spaces, preserving newlines so offsets stay valid."""
    chunk = text[start:end]
    return "".join(c if c == "\n" else " " for c in chunk)


def math_spans(text):
    """Yield (start, end) of every math body GitHub will hand to KaTeX.

    ```math fences are math. All other fenced blocks and inline code spans are
    masked out first so their contents are never mistaken for math.
    """
    return [(a, b) for a, b, _ in _math_spans(text)]


def _math_spans(text):
    """(start, end, kind) of every math body, kind being fence, latex,
    display ($$) or inline ($, which includes GitHub's $`...`$ form)."""
    spans = []
    masked = list(text)

    def blank_range(a, b):
        for i in range(a, b):
            if masked[i] != "\n":
                masked[i] = " "

    for m in _FENCE.finditer(text):
        info = (m.group(2) or "").strip().lower()
        if info == "math":
            spans.append((m.start(3), m.end(3), "fence"))
        blank_range(m.start(), m.end())

    masked = "".join(masked)
    masked = _INLINE_CODE.sub(lambda m: " " * len(m.group(0)), masked)

    for rx, kind in ((_LATEX_DISPLAY, "latex"), (_LATEX_INLINE, "latex"),
                     (_DISPLAY, "display")):
        for m in rx.finditer(masked):
            spans.append((m.start(1), m.end(1), kind))
        masked = rx.sub(lambda m: _blank(m.group(0), 0, len(m.group(0))), masked)

    for m in _INLINE_MATH.finditer(masked):
        spans.append((m.start(1), m.end(1), "inline"))

    return sorted(spans)


def _outside_code(text):
    """The document with fenced blocks and inline code blanked out."""
    masked = _FENCE.sub(lambda m: _blank(m.group(0), 0, len(m.group(0))), text)
    return _INLINE_CODE.sub(lambda m: " " * len(m.group(0)), masked)


_DELIMS = re.compile(r"\\[\[\]()]")

DOC_RULES = [
    Rule(
        "latex-delimiters", ERROR, "FORMAL_AMBIENT_FACE_TRANSPORT.md",
        "GitHub Markdown recognises only $...$, $$...$$ and ```math fences. "
        "The LaTeX delimiters \\[ \\] \\( \\) are not math to GitHub, so the "
        "formula renders as literal text rather than as mathematics. This is "
        "silent: no error appears, the page is simply wrong.",
        lambda text: _DELIMS.findall(_outside_code(text)),
        None,  # applied by fix_document, which must not touch code blocks
    ),
    Rule(
        "indented-display-math", ERROR, "FORMAL_QUALIFIED_SELECTION_STRATIFICATION.md",
        "A $$ block whose delimiters are indented does not render - typically "
        "when the block is nested under a list item, and especially when the "
        "indentation is ragged. Left-align the block. This can lift it out of "
        "the list item, which is the intended trade: rendered mathematics "
        "beats nesting.",
        lambda text: _INDENTED_DD.findall(_outside_code(text)),
        None,  # applied by fix_indented_display
    ),
]


DOC_RULES.append(Rule(
    "unpaired-backtick", ERROR, "ORIGINAL_NOTE_REVIEW.md, 20 Dec 2026",
    "A backtick outside any code span, as in $(1,3/4)` typed for "
    "$(1,3/4)$, leaves its dollar unclosed. GitHub then pairs that dollar "
    "with the next one, often on another line, and prints the text between "
    "as a formula and the formula after it as raw TeX. Find the typo and "
    "fix it by hand.",
    lambda text: _unpaired_backticks(text),
    None,
))
_UNPAIRED = re.compile(r"(?<![`$])`(?![`$])")


def _unpaired_backticks(text):
    """Lone backticks outside code that follow an unclosed $ on their line."""
    hits = []
    for ln in _outside_code(text).split("\n"):
        for m in _UNPAIRED.finditer(ln):
            dollars = len(re.findall(r"(?<![\\$])\$(?!\$)", ln[:m.start()]))
            if dollars % 2:
                hits.append(ln[max(0, m.start() - 12):m.end()].strip())
    return hits
# Doc rules that no --fix repairs: a human has to read the sentence.
MANUAL_DOC_RULES = {"unpaired-backtick"}

_FENCE_LINE = re.compile(r"^[ \t]*(```+|~~~+)")
_INDENTED_DD = re.compile(r"^[ \t]+\$\$[ \t]*$", re.M)


def _display_blocks(text):
    """Yield (open_index, close_index) line pairs for $$ blocks outside code."""
    lines = text.split("\n")
    in_fence, opened = False, None
    for i, line in enumerate(lines):
        if _FENCE_LINE.match(line):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        if line.strip() == "$$":
            if opened is None:
                opened = i
            else:
                yield opened, i
                opened = None


def fix_indented_display(text):
    """Left-align $$ blocks whose delimiters carry leading whitespace.

    GitHub does not render an indented display block. Only offending blocks are
    touched, and the block's *relative* indentation is preserved by removing the
    common prefix rather than stripping every line.
    """
    lines = text.split("\n")
    for a, b in list(_display_blocks(text)):
        block = lines[a:b + 1]
        if not any(ln[:1] in (" ", "\t") for ln in (lines[a], lines[b])):
            continue
        widths = [len(ln) - len(ln.lstrip()) for ln in block if ln.strip()]
        cut = min(widths) if widths else 0
        for i in range(a, b + 1):
            ln = lines[i]
            if ln.strip():
                lead = len(ln) - len(ln.lstrip())
                lines[i] = ln[min(cut, lead):]
        # the delimiters themselves must end up flush left
        lines[a], lines[b] = lines[a].strip(), lines[b].strip()
    return "\n".join(lines)


def fix_document(text):
    """Convert LaTeX delimiters to GitHub's, leaving code blocks alone."""
    masked = _outside_code(text)
    out, last = [], 0
    for m in _DELIMS.finditer(masked):
        repl = {"\\[": "$$", "\\]": "$$", "\\(": "$", "\\)": "$"}[m.group(0)]
        out.append(text[last:m.start()])
        out.append(repl)
        last = m.end()
    out.append(text[last:])
    return "".join(out)


# --- the Markdown pass, seen from inside a formula ---------------------------
#
# GitHub runs CommonMark's inline parser over each paragraph, list item,
# heading and table cell before it looks for $...$, and that parser knows
# nothing of dollars. Two of its steps reach into a formula. A backslash before
# ASCII punctuation is an escape, so \, arrives as a comma, in $$ blocks too.
# And an underscore that CommonMark lets open or close emphasis pairs with the
# next one that fits, formula or not: the text between them becomes <em>, the
# dollars land in different text nodes, and no formula they touch renders. A
# formula inside *...* or _..._ emphasis does not render either.
#
# A $$ block that is a paragraph of its own is exempt from emphasis, not from
# escapes. A ```math fence and GitHub's $`...`$ form, a code span, are exempt
# from both. The model follows CommonMark 0.29, which cmark-gfm implements;
# the cases in tests/test_ghmath.py were rendered by GitHub's Markdown API.

_ASCII_PUNCT = frozenset("!\"#$%&'()*+,-./:;<=>?@[\\]^_`{|}~")
# {} [] () \ $ and * have rules of their own; every other escape is reported.
_CONSUMED = _ASCII_PUNCT - frozenset("{}[]()\\$*")
_ESCAPE = re.compile(r"\\(.)", re.S)

_QUOTE = re.compile(r" {0,3}> ?")
_ATX = re.compile(r" {0,3}#{1,6}(?=[ \t]|$)")
_ITEM = re.compile(r"[ \t]*(?:[-+*]|(\d{1,9})[.)])(?=[ \t]|$)")
_BREAK = re.compile(r" {0,3}(?:(?:\*[ \t]*){3,}|(?:-[ \t]*){3,}|(?:_[ \t]*){3,})$")
_SETEXT = re.compile(r" {0,3}(?:=+|-+)[ \t]*$")
_DELIM_ROW = re.compile(r"[ \t]*\|?[ \t]*:?-+:?[ \t]*(?:\|[ \t]*:?-+:?[ \t]*)*\|?[ \t]*$")
_REFDEF = re.compile(r"^ {0,3}\[((?:[^\]\\\n]|\\.)+)\]:", re.M)
_HTML = re.compile(r"<!--.*?-->|</?[A-Za-z][A-Za-z0-9-]*(?:\s[^<>]*)?/?>"
                   r"|<[A-Za-z][A-Za-z0-9.+-]{1,31}:[^<>\s]*>"
                   r"|<[^<>@\s]+@[^<>@\s]+>", re.S)
_TICKS = {}


def _punct(c):
    return c in _ASCII_PUNCT or unicodedata.category(c).startswith("P")


def _label(s):
    return " ".join(s.split()).casefold()


def _cells(s, a, b):
    """(start, end) of each cell of the table row s[a:b]."""
    seps = [i for i in range(a, b) if s[i] == "|" and s[i - 1] != "\\"]
    bounds = list(zip([a - 1] + seps, seps + [b]))
    if seps and not s[a:seps[0]].strip():
        bounds = bounds[1:]
    if seps and not s[seps[-1] + 1:b].strip():
        bounds = bounds[:-1]
    return [(x + 1, y) for x, y in bounds]


def _inline_units(text):
    """(scan, units): the text as the inline parser sees it, and the (start,
    end) ranges it parses one at a time.

    A small block parser. Blank lines, headings, thematic breaks, list items
    and tables end a unit; a table row splits into its cells; fences and the
    block-quote, list and heading markers are blanked. A $$ block that is a
    paragraph of its own is left out, since GitHub keeps emphasis out of it.
    """
    s = _FENCE.sub(lambda m: _blank(m.group(0), 0, len(m.group(0))), text)
    lines, pos = [], 0
    for line in s.split("\n"):
        lines.append((pos, pos + len(line)))
        pos += len(line) + 1

    def content(ls, le):
        k, marks = ls, []
        m = _QUOTE.match(s, k, le)
        while m and m.end() > k:
            marks.append((k, m.end()))
            k = m.end()
            m = _QUOTE.match(s, k, le)
        return k, marks

    def header(n, k, le):
        """Whether line n starts a table: a delimiter row follows it."""
        if "|" not in s[k:le] or n + 1 == len(lines):
            return False
        nk, nle = content(*lines[n + 1])[0], lines[n + 1][1]
        return bool(_DELIM_ROW.match(s, nk, nle)) and \
            len(_cells(s, k, le)) == len(_cells(s, nk, nle))

    units, blank, para, table = [], [], None, False
    for n, (ls, le) in enumerate(lines):
        k, marks = content(ls, le)
        blank += marks
        body = s[k:le]
        brk = _BREAK.match(body)
        heading = _ATX.match(body)
        item = None if brk else _ITEM.match(body)
        if para and item and (item.group(1) not in (None, "1")
                              or not body[item.end():].strip()):
            item = None  # this list item cannot interrupt a paragraph
        if table and body.strip() and not (brk or heading or item):
            units += _cells(s, k, le)
            continue
        table = False
        starts = heading or item or header(n, k, le)
        if not body.strip() or brk or starts or (para and _SETEXT.match(body)):
            if para:
                units.append(tuple(para))
            para = None
            if heading:
                blank.append((k, k + heading.end()))
                units.append((k + heading.end(), le))
            elif item:
                blank.append((k, k + item.end()))
                para = [k + item.end(), le]
            elif starts:
                units += _cells(s, k, le)
                table = True
        elif para:
            para[1] = le
        elif not _REFDEF.match(body):
            para = [k, le]
    if para:
        units.append(tuple(para))

    chars = list(s)
    for a, b in blank:
        chars[a:b] = " " * (b - a)
    scan = "".join(chars)

    def display(a, b):
        body = scan[a:b].strip()
        return len(body) >= 4 and body.startswith("$$") and body.endswith("$$")

    return scan, [(a, b) for a, b in units if not display(a, b)]


def _link_end(scan, j, hi, text, refs):
    """Where the link ends if the ']' just before scan[j] closes one."""
    if j < hi and scan[j] == "(":
        depth, k = 0, j
        while k < hi:
            if scan[k] == "\\":
                k += 1
            elif scan[k] == "(":
                depth += 1
            elif scan[k] == ")":
                depth -= 1
                if not depth:
                    return k + 1
            k += 1
    if j < hi and scan[j] == "[":
        k = scan.find("]", j + 1, hi)
        if k != -1 and _label(scan[j + 1:k] or text) in refs:
            return k + 1
    return j if _label(text) in refs else None


def _process_emphasis(stack):
    """Pair the delimiter runs in stack as CommonMark 0.29 does.

    A run is [char, start, length, remaining, can_open, can_close]. Returns
    (char, use, positions of the characters used, (inner start, inner end))
    for each pair; use 1 makes <em>, 2 makes <strong>.
    """
    pairs, floor, k = [], {}, 0
    while k < len(stack):
        closer = stack[k]
        char, length = closer[0], closer[2]
        if not closer[5]:
            k += 1
            continue
        key, o, found = (char, length % 3), k - 1, False
        while o >= 0 and stack[o] is not floor.get(key):
            op = stack[o]
            if op[0] == char and op[4] and (
                    not (closer[4] or op[5]) or length % 3 == 0
                    or (op[2] + length) % 3):
                found = True
                break
            o -= 1
        if not found:
            floor[key] = stack[k - 1] if k else None
            if closer[4]:
                k += 1
            else:
                del stack[k]
            continue
        op = stack[o]
        use = 2 if closer[3] >= 2 and op[3] >= 2 else 1
        inner = (op[1] + op[3], closer[1] + length - closer[3])
        used = list(range(inner[0] - use, inner[0])) + list(range(inner[1], inner[1] + use))
        pairs.append((char, use, used, inner))
        op[3] -= use
        closer[3] -= use
        del stack[o + 1:k]
        k = o + 1
        if not op[3]:
            del stack[o]
            k = o
        if not closer[3]:
            del stack[k]
    return pairs


def _emphasis(scan, lo, hi, refs):
    """The emphasis pairs the inline parser makes in scan[lo:hi]."""
    pairs, delims, brackets, i = [], [], [], lo
    while i < hi:
        c = scan[i]
        if c == "\\" and i + 1 < hi and scan[i + 1] in _ASCII_PUNCT:
            i += 2
        elif c == "`":
            j = i
            while j < hi and scan[j] == "`":
                j += 1
            rx = _TICKS.get(j - i)
            if rx is None:
                rx = _TICKS[j - i] = re.compile(r"(?<!`)`{%d}(?!`)" % (j - i))
            close = rx.search(scan, j, hi)
            i = close.end() if close else j
        elif c == "<":
            m = _HTML.match(scan, i, hi)
            i = m.end() if m else i + 1
        elif c in "*_":
            j = i
            while j < hi and scan[j] == c:
                j += 1
            before = scan[i - 1] if i > lo else " "
            after = scan[j] if j < hi else " "
            left = not after.isspace() and (
                not _punct(after) or before.isspace() or _punct(before))
            right = not before.isspace() and (
                not _punct(before) or after.isspace() or _punct(after))
            if c == "*":
                opens, closes = left, right
            else:
                opens = left and (not right or _punct(before))
                closes = right and (not left or _punct(after))
            if opens or closes:
                delims.append([c, i, j - i, j - i, opens, closes])
            i = j
        elif c == "[" or (c == "!" and i + 1 < hi and scan[i + 1] == "["):
            i += 1 if c == "[" else 2
            brackets.append([i, len(delims), True, c == "!"])
        elif c == "]" and brackets:
            start, bottom, active, image = brackets.pop()
            end = _link_end(scan, i + 1, hi, scan[start:i], refs) if active else None
            if end is None:
                i += 1
                continue
            pairs += _process_emphasis(delims[bottom:])
            del delims[bottom:]
            if not image:  # no links inside links
                for b in brackets:
                    b[2] = False
            i = end
        else:
            i += 1
    return pairs + _process_emphasis(delims)


def markdown_findings(text):
    """{math body start: [(rule id, hits)]} for the Markdown-pass rules."""
    spans = [(a, b) for a, b, kind in _math_spans(text)
             if kind == "display" or (kind == "inline" and not (
                 text[a:a + 1] == "`" and text[b - 1:b] == "`"))]
    if not spans:
        return {}
    scan, units = _inline_units(text)
    refs = {_label(m.group(1)) for m in _REFDEF.finditer(scan)}
    pairs = [p for lo, hi in units for p in _emphasis(scan, lo, hi, refs)]
    used = sorted(p for _, _, ps, _ in pairs for p in ps if text[p] == "_")
    ems = [(lo, hi, c) for c, use, _, (lo, hi) in pairs if use == 1]
    out = {}
    for a, b in spans:
        found = []
        split = [text[p - 1:p + 2] for p in used if a <= p < b]
        inside = [c for lo, hi, c in ems if lo < a and b < hi]
        if split:
            found.append(("underscore-emphasis", split))
        elif inside:
            found.append(("math-in-emphasis", ["inside %s...%s" % (c, c) for c in inside]))
        escapes = [m.group(0) for m in _ESCAPE.finditer(text, a, b)
                   if m.group(1) in _CONSUMED]
        if escapes:
            found.append(("escaped-punctuation", escapes))
        if found:
            out[a] = found
    return out


def _markdown_detect(rid):
    return lambda text: [h for found in markdown_findings(text).values()
                         for r, hits in found if r == rid for h in hits]


def _BY_FIX_MARKDOWN(body):
    """Marks a rule as auto-fixed. The repair needs the whole document, so
    fix_markdown applies it; on a single formula this does nothing."""
    return body


# Reported per formula by check_text, from one pass over the whole document:
# whether an underscore pairs depends on the rest of its paragraph.
MARKDOWN_RULES = [
    Rule(
        "underscore-emphasis", ERROR, "RESEARCH_FEASIBLE_GERM_LAW.md",
        "GitHub's Markdown pass pairs underscores for emphasis before the "
        "math renderer runs, and it does not see dollars. An underscore after "
        "punctuation, as in \\mathrm{ord}_\\tau, D|_{S_I} or (x)_+, can open "
        "emphasis; one after a letter, as in q_{\\mathrm{all}} or q_\\Gamma, "
        "can close it. When two pair up in one paragraph, list item, heading "
        "or table cell, the text between them becomes <em> and the formulas "
        "they touch show as raw TeX. Write | as \\vert, or protect the "
        "formula as $`...`$. A $$ block that is a paragraph of its own is "
        "not affected.",
        _markdown_detect("underscore-emphasis"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "math-in-emphasis", ERROR, "RESEARCH_FEASIBLE_GERM_LAW.md",
        "A $...$ formula inside *...* or _..._ emphasis does not render: "
        "GitHub leaves it as text. The emphasis can also come from "
        "underscores in the formulas on either side (underscore-emphasis). "
        "$`...`$ renders inside emphasis; so does a formula moved out of it.",
        _markdown_detect("math-in-emphasis"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "escaped-punctuation", ERROR, "RESEARCH_FEASIBLE_GERM_LAW.md",
        "Markdown drops the backslash before ASCII punctuation, inside $...$ "
        "and $$...$$ too: \\, arrives as a comma, \\; as a semicolon, \\| as "
        "a single bar, \\_ as a subscript and \\% as a comment. Write \\, as "
        "\\  (a control space), or protect the formula: $`...`$ inline, a "
        "```math fence for a display. Both keep every backslash.",
        _markdown_detect("escaped-punctuation"),
        _BY_FIX_MARKDOWN,
    ),
]


# --- the Markdown pass, seen from outside a formula --------------------------
#
# Whether GitHub parses $...$ as math at all depends on the characters around
# it, and a | in a table row is a cell boundary before it is anything else.
# These rules come from spans that GitHub's rendered HTML showed as raw text on
# 18 December 2026; each was fixed by rewriting the span as below, and the
# fixed page was read back from GitHub.

_BAD_BEFORE = frozenset('"\u2013\u2014-')
_DETAILS_OPEN = re.compile(r"<details[\s>]", re.I)
_DETAILS_CLOSE = re.compile(r"</details\s*>", re.I)
_ONELINE_DD = re.compile(r"^\$\$[^\n]+\$\$[ \t]*$", re.M)


def _backticked(text, a, b):
    return text[a:a + 1] == "`" and text[b - 1:b] == "`"


def _context_problems(text, a, b):
    """Why GitHub's parser leaves the inline formula text[a:b] as text."""
    before = text[a - 2] if a >= 2 else "\n"
    after = text[b + 1] if b + 1 < len(text) else "\n"
    body = text[a:b]
    out = []
    if before in _BAD_BEFORE:
        out.append("after %s" % before)
    if after == ")" and body.rstrip().endswith(")"):
        out.append(")$)")
    if after.isalpha():
        out.append("letter after $")
    if "\\\\" in body:
        out.append("\\\\ in inline math")
    return out


def _table_rows(text):
    """Line numbers of table rows (outside code), header and body."""
    lines = _outside_code(text).split("\n")
    rows, in_table = set(), False
    for i, ln in enumerate(lines):
        if _DELIM_ROW.match(ln) and "-" in ln and i and "|" in lines[i - 1]:
            rows.update((i - 1, i))
            in_table = True
        elif in_table and "|" in ln and ln.strip():
            rows.add(i)
        else:
            in_table = False
    return rows


def _oneline_displays(text):
    """Line numbers of one-line $$...$$ with text directly above or below."""
    lines = _outside_code(text).split("\n")
    out = []
    for i, ln in enumerate(lines):
        if _ONELINE_DD.match(ln) and ln.strip() != "$$":
            above = lines[i - 1].strip() if i else ""
            below = lines[i + 1].strip() if i + 1 < len(lines) else ""
            if above or below:
                out.append(i)
    return out


def _details_lines(text):
    """Line numbers (0-based) that lie inside an HTML <details> block,
    outside code. GitHub renders $...$ there but not $$ blocks or ```math
    fences (19-20 December 2026, checked on github.com)."""
    lines = _outside_code(text).split("\n")
    inside, depth = set(), 0
    for i, ln in enumerate(lines):
        if depth > 0:
            inside.add(i)
        depth += len(_DETAILS_OPEN.findall(ln)) - len(_DETAILS_CLOSE.findall(ln))
        depth = max(depth, 0)
    return inside


def _texlike(body):
    return any(c in body for c in "\\^_{")


def context_findings(text):
    """{math body start: [(rule id, hits)]} for the context rules."""
    out = {}
    details = _details_lines(text)
    rows = _table_rows(text)
    starts = [0]
    for ln in text.split("\n"):
        starts.append(starts[-1] + len(ln) + 1)
    lineof = lambda pos: next(i for i in range(len(starts) - 1) if starts[i + 1] > pos)
    oneline = {starts[i] for i in _oneline_displays(text)}
    for a, b, kind in _math_spans(text):
        found = []
        body = text[a:b]
        real = body[:1].strip() and body[-1:].strip()  # $ x$ is not a formula
        if kind == "inline" and real and not _backticked(text, a, b):
            why = _context_problems(text, a, b)
            if why:
                found.append(("inline-math-context", why))
        if kind == "inline" and lineof(a) in rows:
            body = text[a:b]
            if re.search(r"(?<!\\)\|", body.strip("`")):
                found.append(("pipe-in-table-math", ["| in a table cell"]))
        if kind == "display" and (a - 2) in oneline:
            found.append(("oneline-display-math", ["one-line $$ inside a paragraph"]))
        if kind in ("display", "fence") and lineof(a) in details:
            found.append(("display-math-in-details", ["display math in <details>"]))
        if (kind == "inline" and body.strip() and not _backticked(text, a, b)
                and body[:1].isspace() != body[-1:].isspace() and _texlike(body)):
            found.append(("inline-math-space", ["space inside $ ... $"]))
        if found:
            out[a] = found
    return out


def _context_detect(rid):
    return lambda text: [h for found in context_findings(text).values()
                         for r, hits in found if r == rid for h in hits]


CONTEXT_RULES = [
    Rule(
        "inline-math-context", ERROR, "16517bb, fb13618, c5b5122",
        "An inline $...$ right after a quote, hyphen or dash, written as "
        "...)$), followed directly by a letter, or holding a \\\\ is not "
        "parsed as math: GitHub prints it as literal text. Write it as "
        "$`...`$.",
        _context_detect("inline-math-context"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "oneline-display-math", ERROR, "fb13618",
        "A $$...$$ written on one line with text directly above or below it "
        "is not a display block on GitHub; it prints as text. Put $$, the "
        "formula and $$ on their own lines, with blank lines around them.",
        _context_detect("oneline-display-math"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "display-math-in-details", ERROR, "README.md, 20 Dec 2026",
        "Inside an HTML <details> fold-out, GitHub renders $...$ but not a "
        "$$ block, which prints as raw TeX, nor a ```math fence, which "
        "prints as a code block. Write the display as a paragraph of its "
        "own holding $`\\displaystyle ...`$.",
        _context_detect("display-math-in-details"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "inline-math-space", ERROR, "PAPER_OUTLINE.md, 20 Dec 2026",
        "An inline formula with a space just inside one dollar, as in "
        "$\\gt $, is not math to GitHub: it prints as text. Remove the "
        "space.",
        _context_detect("inline-math-space"),
        _BY_FIX_MARKDOWN,
    ),
    Rule(
        "pipe-in-table-math", ERROR, "FORMAL_FACE_SELECTION.md",
        "A bare | inside math in a table row is a cell boundary to GitHub "
        "before the math renderer sees it, also inside $`...`$: the row "
        "breaks and the formula prints as text. Write \\vert.",
        _context_detect("pipe-in-table-math"),
        _BY_FIX_MARKDOWN,
    ),
]


_PROTECT = {"underscore-emphasis", "math-in-emphasis", "escaped-punctuation",
            "inline-math-context"}


def fix_markdown(text, enabled=None):
    """Repair what the Markdown-pass and context rules report.

    A table cell's | becomes \vert; a one-line $$...$$ inside a paragraph gets
    its own lines; an inline formula reported by any of _PROTECT becomes
    GitHub's $`...`$ form, which Markdown leaves alone; a $$ block with an
    escape or an emphasis problem becomes a ```math fence. Repeats until stable,
    since protecting one formula can change how the rest of its paragraph
    pairs underscores. A formula that holds a backtick is left for a human.
    """
    on = lambda rid: not enabled or rid in enabled
    for _ in range(6):
        before = text
        lines = text.split("\n")
        if on("pipe-in-table-math"):
            ctx = context_findings(text)
            for a, b, kind in sorted(_math_spans(text), reverse=True):
                if any(r == "pipe-in-table-math" for r, _ in ctx.get(a, ())):
                    text = text[:a] + re.sub(r"(?<!\\)\|", r"\\vert ", text[a:b]) + text[b:]
            lines = text.split("\n")
        if on("oneline-display-math"):
            todo = set(_oneline_displays(text))
            out = []
            for i, ln in enumerate(lines):
                if i in todo:
                    if out and out[-1].strip():
                        out.append("")
                    out += ["$$", ln.strip()[2:-2].strip(), "$$"]
                    if i + 1 < len(lines) and lines[i + 1].strip():
                        out.append("")
                else:
                    out.append(ln)
            text = "\n".join(out)
        ctx = context_findings(text)
        edits = []
        for a, b, kind in _math_spans(text):
            rids = {r for r, _ in ctx.get(a, ()) if on(r)}
            body = text[a:b]
            if "inline-math-space" in rids:
                edits.append((a, b, body.strip()))
            elif "display-math-in-details" in rids and "`" not in body:
                if kind == "display":
                    ls = text.rfind("\n", 0, a - 2) + 1
                    le = text.find("\n", b + 2)
                    le = len(text) if le == -1 else le
                    alone = (text[ls:a - 2].strip() == ""
                             and text[b + 2:le].strip() == "")
                else:  # fence: body runs from after the opening line to the closing line
                    ls = text.rfind("\n", 0, a - 1) + 1
                    le = text.find("\n", b)
                    le = len(text) if le == -1 else le
                    alone = True
                if alone:
                    one = " ".join(body.split())
                    edits.append((ls, le, "$`\\displaystyle " + one + "`$"))
        for a, b, new in sorted(edits, reverse=True):
            text = text[:a] + new + text[b:]
        found = {}
        for a, f in list(markdown_findings(text).items()) + list(context_findings(text).items()):
            found.setdefault(a, []).extend(r for r, _ in f if on(r))
        edits = []
        for a, b, kind in _math_spans(text):
            rids = set(found.get(a, ())) & _PROTECT
            if not rids:
                continue
            body = text[a:b]
            if kind == "inline" and "`" not in body:
                edits.append((a - 1, b + 1, "$`" + body + "`$"))
            elif kind == "display" and "`" not in body and text[a - 2:a] == "$$":
                ls = text.rfind("\n", 0, a - 2) + 1
                le = text.find("\n", b + 2)
                le = len(text) if le == -1 else le
                if text[ls:a - 2].strip() == "" and text[b + 2:le].strip() == "":
                    edits.append((ls, le, "```math\n" + body.strip("\n") + "\n```"))
        for a, b, new in sorted(edits, reverse=True):
            text = text[:a] + new + text[b:]
        if text == before:
            break
    return text

ALL_RULES = RULES + DOC_RULES + MARKDOWN_RULES + CONTEXT_RULES
RULES_BY_ID = {r.id: r for r in ALL_RULES}


def check_text(text, enabled=None):
    """Return a list of findings: dicts with line, rule, severity, sample."""
    findings = []
    masked = _outside_code(text)
    for rule in DOC_RULES:
        if enabled and rule.id not in enabled:
            continue
        hits = rule.detect(text)
        if not hits:
            continue
        probe, note = {
            "latex-delimiters": (_DELIMS, "%d LaTeX delimiter(s); GitHub needs $$ and $"),
            "indented-display-math": (_INDENTED_DD, "%d indented $$ delimiter line(s); must be flush left"),
            "unpaired-backtick": (_UNPAIRED, "%d backtick(s) outside any code span; fix by hand"),
        }[rule.id]
        first = probe.search(masked)
        line = text.count("\n", 0, first.start()) + 1 if first else 1
        if rule.id == "unpaired-backtick":
            line = next(i + 1 for i, ln in enumerate(text.split("\n"))
                        if _unpaired_backticks(ln))
        findings.append({
            "line": line,
            "rule": rule.id,
            "severity": rule.severity,
            "since": rule.since,
            "hits": sorted(set(h.strip() for h in hits)),
            "sample": note % len(hits),
        })
    markdown = {}
    if not enabled or any(r.id in enabled for r in MARKDOWN_RULES):
        markdown = markdown_findings(text)
    if not enabled or any(r.id in enabled for r in CONTEXT_RULES):
        for a, found in context_findings(text).items():
            markdown.setdefault(a, []).extend(found)
    for a, b in math_spans(text):
        body = text[a:b]
        line = text.count("\n", 0, a) + 1
        found = [(rule, rule.detect(body)) for rule in RULES
                 if not enabled or rule.id in enabled]
        found += [(RULES_BY_ID[rid], hits) for rid, hits in markdown.get(a, ())
                  if not enabled or rid in enabled]
        for rule, hits in found:
            if hits:
                findings.append({
                    "line": line,
                    "rule": rule.id,
                    "severity": rule.severity,
                    "since": rule.since,
                    "hits": sorted(set(hits)),
                    "sample": " ".join(body.split())[:90],
                })
    return findings


def fix_text(text, enabled=None):
    """Apply every auto-fixable rule inside math spans. Returns (text, n)."""
    doc_changed = 0
    for rid, fixer in (("latex-delimiters", fix_document),
                       ("indented-display-math", fix_indented_display)):
        if enabled and rid not in enabled:
            continue
        converted = fixer(text)
        if converted != text:
            text, doc_changed = converted, doc_changed + 1

    converted = fix_markdown(text, enabled)
    if converted != text:
        text, doc_changed = converted, doc_changed + 1

    pieces, last, changed = [], 0, doc_changed
    for a, b in math_spans(text):
        body = text[a:b]
        new = body
        for rule in RULES:
            if enabled and rule.id not in enabled:
                continue
            if rule.fixable:
                new = rule.fix(new)
        if new != body:
            changed += 1
        pieces.append(text[last:a])
        pieces.append(new)
        last = b
    pieces.append(text[last:])
    return "".join(pieces), changed


def iter_markdown(paths):
    for p in paths:
        if os.path.isfile(p):
            if p.lower().endswith(".md"):
                yield p
        else:
            for root, dirs, files in os.walk(p):
                # Skip dot-directories (.git, .claude worktrees, .venv, caches)
                # and vendored trees. Copies of the source would otherwise be
                # reported twice.
                dirs[:] = [d for d in dirs
                           if not d.startswith(".")
                           and d not in {"node_modules", "__pycache__", "vendor"}
                           and not d.startswith("pytest-cache-files-")]
                for f in sorted(files):
                    if f.lower().endswith(".md"):
                        yield os.path.join(root, f)


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="ghmath",
        description="Publication control for GitHub-rendered math in Markdown.")
    ap.add_argument("paths", nargs="*", default=["."],
                    help="files or directories to scan (default: .)")
    ap.add_argument("--fix", action="store_true",
                    help="rewrite files, applying the auto-fixable rules")
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    ap.add_argument("--list-rules", action="store_true",
                    help="print the bug catalogue and exit")
    ap.add_argument("--only", metavar="ID", action="append",
                    help="restrict to a rule id (repeatable)")
    ap.add_argument("--quiet", action="store_true", help="only print the summary")
    ap.add_argument("--strict", action="store_true",
                    help="also exit non-zero for advisory warnings")
    args = ap.parse_args(argv)

    if args.list_rules:
        for r in ALL_RULES:
            fixable = "auto-fix" if r.fixable else "manual"
            print("%-24s %-5s %-8s  first fixed in %s" %
                  (r.id, r.severity, fixable, r.since))
            for line in _wrap(r.why, 74):
                print("    " + line)
            print()
        return 0

    enabled = set(args.only) if args.only else None
    if enabled:
        unknown = enabled - set(RULES_BY_ID)
        if unknown:
            sys.stderr.write("unknown rule id(s): %s\n" % ", ".join(sorted(unknown)))
            return 2

    files = sorted(set(iter_markdown(args.paths)))
    report, total, fixed_files = {}, 0, 0

    for path in files:
        try:
            text = open(path, encoding="utf-8").read()
        except (OSError, UnicodeDecodeError) as exc:
            sys.stderr.write("skipped %s: %s\n" % (path, exc))
            continue

        if args.fix:
            new, n = fix_text(text, enabled)
            if n:
                open(path, "w", encoding="utf-8", newline="").write(new)
                fixed_files += 1
            text = new

        found = check_text(text, enabled)
        if found:
            report[path] = found
            total += len(found)

    errors = sum(1 for fs in report.values() for f in fs
                 if f["severity"] == ERROR)

    if args.json:
        print(json.dumps({"version": __version__, "files": report,
                          "findings": total, "errors": errors,
                          "warnings": total - errors}, indent=2))
    else:
        if not args.quiet:
            for path in sorted(report):
                print("%s" % path)
                for f in report[path]:
                    print("  L%-5d %-24s %-5s %s" %
                          (f["line"], f["rule"], f["severity"], f["sample"]))
                print()
        if args.fix:
            print("rewrote %d file(s)" % fixed_files)
        print("%d finding(s) in %d of %d file(s); %d error, %d warn"
              % (total, len(report), len(files), errors, total - errors))

    # Errors are known to render wrongly and fail the run. Warnings are
    # advisory and need a human, so they only fail under --strict.
    return 1 if (errors or (args.strict and total)) else 0


def _wrap(text, width):
    words, line, out = text.split(), "", []
    for w in words:
        if line and len(line) + 1 + len(w) > width:
            out.append(line)
            line = w
        else:
            line = (line + " " + w).strip()
    if line:
        out.append(line)
    return out


if __name__ == "__main__":
    sys.exit(main())
