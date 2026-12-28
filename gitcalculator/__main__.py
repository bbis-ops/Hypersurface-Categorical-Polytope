"""Command line for the gitcalculator. Run ``python -m gitcalculator --help``."""

from __future__ import annotations

import argparse
import codecs
import json
import re
import sys
from pathlib import Path

from .presets import MAP_PRESETS, PRESETS, preset_request


def _utf8_output() -> None:
    """Print UTF-8 into pipes and files too. Windows gives a redirected stream its ANSI code page,
    which cannot encode the γ, Δ and ≤ that receipts and sheets print."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure") and codecs.lookup(stream.encoding).name != "utf-8":
            stream.reconfigure(encoding="utf-8", errors=stream.errors)


def _request(args: argparse.Namespace) -> dict:
    if args.preset:
        request = preset_request(args.preset)
    else:
        missing = [name for name in ("system", "base", "perturbation") if not getattr(args, name)]
        if missing:
            raise SystemExit(f"give --preset, or all of --system --base --perturbation (missing: {', '.join(missing)})")
        request = {"system": args.system, "base": args.base, "perturbation": args.perturbation}
    if getattr(args, "observed", None):
        from fractions import Fraction
        request["observed_exponent"] = float(Fraction(args.observed))
    return request


def _inputs(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--preset", choices=sorted(PRESETS), help="a canonical example or counterexample")
    parser.add_argument("--system", help='the polyhedron A·x <= b as "([[...]], [...])"')
    parser.add_argument("--base", help="the base objective F in x0, x1, ...")
    parser.add_argument("--perturbation", help="the perturbation G")
    parser.add_argument("--json", action="store_true", help="print JSON instead of the tape")


def main(argv: list[str] | None = None) -> int:
    _utf8_output()
    parser = argparse.ArgumentParser(prog="python -m gitcalculator", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    calc = sub.add_parser("calc", help="compute, certify, attack, and pin one calculation")
    _inputs(calc)
    calc.add_argument("--observed", help="an observed exponent, such as 4/3, for the inverse check")
    calc.add_argument("--budget", choices=("quick", "standard"), default="standard")
    calc.add_argument("--full", action="store_true", help="include the complete backend response")
    calc.add_argument("--history", action="store_true", help="also replay the input across git history")
    calc.add_argument("--markdown", action="store_true",
                      help="print a proof sheet in GitHub Markdown, for an issue or a pull request")

    design = sub.add_parser("design", help="the exponent spectrum of a vertex, and perturbations that reach a target")
    design.add_argument("--preset", choices=sorted(PRESETS), help="take P and F from a preset")
    design.add_argument("--system")
    design.add_argument("--base")
    design.add_argument("--target", help="a response exponent to synthesize, such as 3/2")
    design.add_argument("--json", action="store_true")

    sweep = sub.add_parser("sweep", help="the exact phase fan of a family G(t)")
    _inputs(sweep)
    sweep.add_argument("--from", dest="low", default="-1")
    sweep.add_argument("--to", dest="high", default="1")

    phase = sub.add_parser("map", help="the exact phase map of a two-parameter family G(t, u)")
    phase.add_argument("--preset", choices=sorted(MAP_PRESETS), help="a canonical family")
    phase.add_argument("--system")
    phase.add_argument("--base")
    phase.add_argument("--perturbation", help="G written with the parameters t and u")
    phase.add_argument("--t-from", default="-1")
    phase.add_argument("--t-to", default="1")
    phase.add_argument("--u-from", default="-1")
    phase.add_argument("--u-to", default="1")
    phase.add_argument("--resolution", type=int, default=24, help="cells along each axis (at most 128)")
    phase.add_argument("--json", action="store_true")

    conj = sub.add_parser("conjecture", help="test a candidate law against everything the calculator can certify")
    conj.add_argument("action", choices=("test", "record", "verify", "features"))
    conj.add_argument("name", nargs="?", help="record: the file name in conjectures/ (lowercase letters, digits, dashes)")
    conj.add_argument("--rule", help="the prediction, such as 'min(face_gamma, curved_gamma)'; see 'conjecture features'")
    conj.add_argument("--title", help="a short name for the law")
    conj.add_argument("--statement", help="the law in words (Markdown, with $math$)")
    conj.add_argument("--system", help="test on a family instead of the presets: the polyhedron")
    conj.add_argument("--base", help="the base objective F")
    conj.add_argument("--perturbation", help="the family G, written with t, or t and u")
    conj.add_argument("--t-from", default="-1")
    conj.add_argument("--t-to", default="1")
    conj.add_argument("--u-from", default="-1")
    conj.add_argument("--u-to", default="1")
    conj.add_argument("--points", type=int, default=5, help="rational points per parameter (at most 15)")
    conj.add_argument("--budget", choices=("quick", "standard"), default="standard")
    conj.add_argument("--markdown", action="store_true", help="print the conjecture sheet in GitHub Markdown")
    conj.add_argument("--json", action="store_true")

    attack = sub.add_parser("attack", help="generate counterexamples to one answer")
    _inputs(attack)

    g3 = sub.add_parser("germ3d", help="the exact law of a cornered germ in 1-3 variables, by polar curves (needs cypari2)")
    g3.add_argument("--D", required=True, help="the loss D, a polynomial in x1, x2, x3 (PARI syntax)")
    g3.add_argument("--R", required=True, help="the gain R, a polynomial in x1, x2, x3")
    g3.add_argument("--cone", choices=("square", "kite", "orthant", "quadrant", "ray"), default="square")
    g3.add_argument("--rays", help="rays of the cone in cyclic order, 'a,b,c;d,e,f;...' (overrides --cone)")
    g3.add_argument("--interior", type=int, choices=(1, 2, 3), help="an interior point in R^n: cover by orthants and glue")
    g3.add_argument("--json", action="store_true")

    sub.add_parser("presets", help="list the canonical calculations")

    counter = sub.add_parser("counter", help="list the counter-arguments and run their witnesses")
    counter.add_argument("--json", action="store_true")

    history = sub.add_parser("history", help="replay one input across every code state in git")
    _inputs(history)

    tape = sub.add_parser("tape", help="record or verify calculations kept in calculations/")
    tape.add_argument("action", choices=("record", "verify"))
    tape.add_argument("names", nargs="*", help="presets to record (default: all), or one new name with --system --base --perturbation")
    tape.add_argument("--system", help="record a new calculation: the polyhedron")
    tape.add_argument("--base", help="the base objective F")
    tape.add_argument("--perturbation", help="the perturbation G")

    site = sub.add_parser("site", help="build the static web calculator")
    site.add_argument("--out", type=Path, default=Path("tmp/gitcalculator/site"))
    site.add_argument("--pyodide", type=Path, help="a local Pyodide directory to vendor instead of the CDN")
    site.add_argument("--fragment", action="store_true", help="omit the document skeleton (for a Claude artifact)")
    site.add_argument("--recorded-only", action="store_true", help="ship recorded receipts without the live engine")

    visit = sub.add_parser("visit", help="load a published web calculator as a browser does and check every file")
    visit.add_argument("url", help="where the calculator is published, such as https://OWNER.github.io/REPOSITORY/")
    visit.add_argument("--commit", help="require this build, and check it against this clone's git objects")
    visit.add_argument("--wait", type=float, default=0.0, metavar="SECONDS",
                       help="retry for up to this long, for a deployment that is still reaching every server")
    visit.add_argument("--json", action="store_true", help="print JSON instead of the report")

    serve = sub.add_parser("serve", help="build the web calculator and open it at http://127.0.0.1:PORT")
    serve.add_argument("--port", type=int, default=8000)
    serve.add_argument("--pyodide", type=Path, help="a local Pyodide directory to vendor instead of the CDN")

    # An expression such as -(x0**4+x1**4) starts like an option; bind it to its flag.
    raw = list(sys.argv[1:] if argv is None else argv)
    valued = {"--system", "--base", "--perturbation", "--target", "--from", "--to", "--observed",
              "--t-from", "--t-to", "--u-from", "--u-to", "--rule"}
    bound: list[str] = []
    while raw:
        token = raw.pop(0)
        bound.append(f"{token}={raw.pop(0)}" if token in valued and raw else token)
    args = parser.parse_args(bound)

    if args.command == "design":
        from .modes import design as run_design
        system, base = args.system, args.base
        if args.preset:
            preset = preset_request(args.preset)
            system, base = system or preset["system"], base or preset["base"]
        if not (system and base):
            raise SystemExit("give --preset, or both --system and --base")
        result = run_design(system, base, args.target)
        if args.json:
            print(json.dumps(result, indent=2, ensure_ascii=False))
            return 0
        if result["status"] != "complete":
            print(f"not applicable: {result['reason']}")
            return 1
        print(f"vertex ({', '.join(result['vertex'])}) · edge weights {', '.join(result['weights'])} · "
              f"base {'proved' if result['base_proved'] else 'not proved'} (H0–H2)")
        print("edge coordinates are the active constraints' slacks: "
              + ", ".join(f"{s['axis']} = {s['expression']}" for s in result["slacks"]))
        print("\nexponent spectrum (γ = 1/(1 − q))")
        for entry in result["spectrum"]:
            examples = ", ".join(m["perturbation"] for m in entry["mechanisms"][:3])
            print(f"  γ = {entry['gamma']:<6} q = {entry['q']:<6} {entry['mechanism_count']} mechanism(s), e.g. G = {examples}")
        target = result.get("target")
        if target:
            if "error" in target:
                print(f"\ntarget: {target['error']}")
            elif target["achievable"]:
                print(f"\ntarget γ = {target['gamma']} is reachable:")
                for c in target["candidates"]:
                    print(f"  G = {c['perturbation']:<28} → {c['check']['verdict']} γ = {c['check']['gamma']}")
            else:
                print(f"\ntarget γ = {target['gamma']} is not reachable by any qualified face or V.22 channel here; "
                      f"nearest: {target['nearest_below']} below, {target['nearest_above']} above")
        return 0

    if args.command == "germ3d":
        from .germ3d import main as germ3d_main
        return germ3d_main(args)

    if args.command == "conjecture":
        from . import conjecture as C
        if args.action == "features":
            print("Features a rule can use (unknown where the calculator cannot compute one):")
            for name, meaning in C.FEATURES.items():
                print(f"  {name:<15} {meaning}")
            print("\nFunctions: min, max (skip unknown values), abs, if(condition, then, else), known(x).")
            print("Constants: none (zero response, an infinite exponent), unknown (no claim), true, false.")
            print("Operators: + - * / ^ (integer powers), < <= > >= == !=, and, or, not.")
            return 0
        if args.action == "verify":
            report = C.verify()
            for row in report:
                print(f"{'same ' if row['unchanged'] else 'DRIFT'}  {row['name']:<28} {C.STATUS_TEXT[row['status']]}")
                for line in row["changed"]:
                    print(f"         {line}")
            print(f"{sum(r['unchanged'] for r in report)}/{len(report)} recorded conjectures unchanged")
            return 0 if all(r["unchanged"] for r in report) else 1
        stored_path = C.FOLDER / f"{args.name}.json" if args.name else None
        if args.action == "record" and not args.rule and stored_path and stored_path.is_file():
            stored = json.loads(stored_path.read_text(encoding="utf-8"))  # re-record from its own definition
            path = C.record_conjecture(stored, stored["corpus"], stored["budget"])
            print(f"recorded {path.relative_to(C.ROOT)}: {C.STATUS_TEXT[json.loads(path.read_text(encoding='utf-8'))['status']]}")
            return 0
        if not args.rule:
            raise SystemExit("give the law as --rule, for example --rule 'min(face_gamma, curved_gamma)'")
        family = {k: getattr(args, k) for k in ("system", "base", "perturbation")}
        if any(family.values()) and not all(family.values()):
            raise SystemExit("a family needs all of --system --base --perturbation")
        # A family records only the parameters its G uses, so an unused window cannot mislead a reader.
        windows = {p: [getattr(args, f"{p}_from"), getattr(args, f"{p}_to")] for p in ("t", "u")
                   if all(family.values()) and re.search(rf"\b{p}\b", family["perturbation"])}
        corpus = ({"kind": "family", **family, **windows, "points": args.points}
                  if all(family.values()) else {"kind": "presets"})
        meta = {"name": args.name, "title": args.title or args.name, "statement": args.statement or "", "rule": args.rule}
        try:
            if args.action == "record":
                path = C.record_conjecture(meta, corpus, args.budget)
                stored = json.loads(path.read_text(encoding="utf-8"))
                print(f"recorded {path.relative_to(C.ROOT)}: {C.STATUS_TEXT[stored['status']]}")
                return 0
            result = C.run(meta, corpus, args.budget)
        except C.RuleError as error:
            raise SystemExit(f"conjecture: {error}")
        if args.json:
            print(json.dumps(result, indent=2, ensure_ascii=False))
        elif args.markdown:
            from .provenance import git_state
            from .sheet import github_repository, pages_url
            print(C.sheet(result, calculator=pages_url(github_repository(git_state().get("remote")))), end="")
        else:
            print(C.render_text(result))
        return 0

    if args.command == "map":
        from .modes import phase_map, render_map
        family = dict(MAP_PRESETS[args.preset]) if args.preset else {}
        for name in ("system", "base", "perturbation"):
            if getattr(args, name):
                family[name] = getattr(args, name)
        missing = [name for name in ("system", "base", "perturbation") if not family.get(name)]
        if missing:
            raise SystemExit(f"give --preset, or all of --system --base --perturbation (missing: {', '.join(missing)})")
        result = phase_map(family["system"], family["base"], family["perturbation"], (args.t_from, args.t_to),
                           (args.u_from, args.u_to), args.resolution)
        print(json.dumps(result, indent=2, ensure_ascii=False) if args.json else render_map(result, family["perturbation"]))
        return 0 if result["status"] == "complete" else 1

    if args.command == "sweep":
        from .modes import sweep as run_sweep
        request = _request(args)
        result = run_sweep(request["system"], request["base"], request["perturbation"], args.low, args.high)
        if args.json:
            print(json.dumps(result, indent=2, ensure_ascii=False))
            return 0
        if result["status"] != "complete":
            print(f"not applicable: {result['reason']}")
            return 1
        print("transported coefficient laws: " + "; ".join(f"{law['monomial']}: {law['law']}" for law in result["coefficient_laws"]))
        for wall in result["walls"]:
            where = wall["at"] or f"[{wall['lo']}, {wall['hi']}]"
            print(f"  wall t = {where}  ({wall['kind']}{', ' + wall['monomial'] if wall['monomial'] else ''})")
        for chamber in result["chambers"]:
            o = chamber["outcome"]
            print(f"  t in ({chamber['from']}, {chamber['to']}): {o['verdict']} γ = {o['gamma']} {o['winners']}")
        return 0

    if args.command == "attack":
        from .modes import attack as run_attack
        request = _request(args)
        result = run_attack(request["system"], request["base"], request["perturbation"])
        if args.json:
            print(json.dumps(result, indent=2, ensure_ascii=False))
            return 0
        if result["status"] != "complete":
            print(f"not applicable: {result['reason']}")
            return 1
        b = result["base"]
        print(f"answer under attack: {b['verdict']} γ = {b['gamma']} {b['winners']}")
        for m in result["mutations"]:
            o = m["outcome"]
            print(f"  {'BREAKS' if m['changed'] else 'holds '}  {m['kind']:<16} {m['description']}  → {o['verdict']} γ = {o['gamma']}")
        s = result["summary"]
        print(f"{s['changed']} of {s['total']} mutations change the answer")
        return 0

    if args.command == "presets":
        for name, preset in PRESETS.items():
            print(f"{name:<22} {preset['title']}: {preset['note']}")
        return 0

    if args.command == "calc":
        from .receipt import calculate, render_text
        receipt = calculate(_request(args), budget=args.budget, include_backend=args.full)
        if args.history:
            from .history import replay
            receipt["history"] = replay(receipt["input"])
        if args.json:
            print(json.dumps(receipt, indent=2, ensure_ascii=False))
        elif args.markdown:
            from .sheet import sheet
            from .site import link_target
            ref, linkable = link_target(receipt["provenance"]["git"])
            print(sheet(receipt, ref=ref, linkable=linkable or None), end="")
        else:
            print(render_text(receipt))
            if args.history:
                from .history import render_history
                print("\n" + render_history(receipt["history"]))
        return 2 if receipt["answer"]["verdict"] == "contradicted" else 0

    if args.command == "counter":
        from .counter import check_witnesses
        from .receipt import backend, counter_catalogue
        report = check_witnesses(backend().handle)
        if args.json:
            print(json.dumps({"counterarguments": counter_catalogue(), "witnesses": report}, indent=2, ensure_ascii=False))
        else:
            catalogue = {c["id"]: c for c in counter_catalogue()}
            for row in report:
                c = catalogue[row["id"]]
                print(f"{'PASS' if row['passed'] else 'FAIL'}  {row['id']:<18} {c['title']}")
                print(f"      claim      {c['claim']}")
                print(f"      refutation {c['refutation']}")
                print(f"      witness    expects {row['expect']}; got {row['status']}")
        return 0 if all(r["passed"] for r in report) else 1

    if args.command == "history":
        from .history import render_history, replay
        result = replay(_request(args))
        print(json.dumps(result, indent=2, ensure_ascii=False) if args.json else render_history(result))
        return 0

    if args.command == "tape":
        from . import tape
        if args.action == "record":
            given = {k: getattr(args, k) for k in ("system", "base", "perturbation") if getattr(args, k)}
            if given:
                if len(given) < 3 or len(args.names) != 1 or not re.fullmatch(r"[a-z0-9][a-z0-9-]{0,63}", args.names[0]):
                    raise SystemExit("a new calculation needs one name (lowercase letters, digits and dashes) "
                                     "and all of --system --base --perturbation")
                print(f"recorded {tape.record(args.names[0], given).relative_to(tape.ROOT)}")
                return 0
            for name in args.names or list(PRESETS):
                print(f"recorded {tape.record(name, preset_request(name)).relative_to(tape.ROOT)}")
            return 0
        report = tape.verify()
        for row in report:
            print(f"{'same ' if row['unchanged'] else 'DRIFT'}  {row['name']:<22} {row['current_receipt']}")
            for line in row["drift"]:
                print(f"         {line}")
        print(f"{sum(r['unchanged'] for r in report)}/{len(report)} recorded calculations unchanged")
        return 0 if all(r["unchanged"] for r in report) else 1

    if args.command == "site":
        from .site import build
        out = build(args.out, pyodide=args.pyodide, fragment=args.fragment, live=not args.recorded_only)
        print(f"web calculator written to {out}")
        return 0

    if args.command == "visit":
        from .visit import render, visit_until

        def progress(attempt: int, report: dict) -> None:
            print(f"attempt {attempt}: {report['problems'][0]}; retrying", file=sys.stderr, flush=True)

        report = visit_until(args.url, commit=args.commit, wait=args.wait, progress=progress)
        print(json.dumps(report, indent=2) if args.json else render(report))
        return 0 if report["ok"] else 1

    if args.command == "serve":
        from .site import build, server
        httpd = server(build(Path("tmp/gitcalculator/serve"), pyodide=args.pyodide), args.port)
        print(f"gitcalculator running at http://127.0.0.1:{args.port}/  (Ctrl+C stops it)", flush=True)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
