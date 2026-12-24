#!/usr/bin/env python3
"""Compare nimblecas.risch with sympy over some hundred integrands of all kinds.

@author Olumuyiwa Oluwasanmi

    python crosscheck_integrals.py <path of nimblecas_mcp> [--jobs 4] [--only TEXT] [--all] [--cache FILE]

Needs sympy. Our antiderivatives are judged by sympy's derivative and mpmath with 50 digits, not by our own
zero test. The classes are compared with those of sympy.integrals.risch.risch_integrate, which proves that an integral is
not elementary, and of sympy.integrate, which finds special functions. Prints a table of the counts, then every
case in which the two differ and every one that we refuse; --all prints all cases. The answers of sympy take
most of the time: --cache keeps their classes in a file.
"""

import argparse
import collections
import json
import multiprocessing
import pathlib
import re
import signal
import subprocess
import sys

import mpmath
import sympy as sp
from sympy.integrals.risch import NonElementaryIntegral, risch_integrate

x = sp.Symbol("x")
SPECIAL = (sp.erf, sp.erfi, sp.erfc, sp.Ei, sp.li, sp.Si, sp.Ci, sp.Shi, sp.Chi, sp.polylog, sp.fresnels, sp.fresnelc,
           sp.uppergamma, sp.lowergamma, sp.expint, sp.gamma, sp.hyper, sp.meijerg, sp.elliptic_e, sp.elliptic_f,
           sp.elliptic_pi, sp.elliptic_k)
SECONDS = 40


def integrands():
    """{kind: [integrand]}; the syntax is that of our reader."""
    k = collections.OrderedDict()
    k["polynomial"] = ["x^3 - 2*x + 1", "(x + 1)^5", "x^7/7", "3", "(2*x - 1)^3*(x + 2)"]
    k["rational, rational residues"] = [
        "1/x", "1/(x - 1)", "1/(x^2 - 1)", "x/(x^2 - 1)", "(x^3 + 1)/(x^2 - 4)", "1/(x*(x + 1)*(x + 2))", "x^2/(x - 1)^3",
        "1/(x^2*(x + 1))", "(3*x + 5)/(x^2 - 3*x + 2)", "1/(x^3 - x)", "(x^4 + 1)/(x^3 - x)", "1/(4*x^2 - 9)", "x^5/(x^2 - 1)^2",
        "(x + 1)/(x^2 + 2*x)^2", "1/((x - 1)^2*(x + 1)^2)"]
    k["rational, quadratic residues"] = [
        "1/(x^2 + 1)", "1/(x^2 + 2)", "1/(x^2 - 2)", "1/(x^2 + x + 1)", "x/(x^2 + x + 1)", "(2*x + 3)/(x^2 + 4*x + 5)",
        "1/((x - 1)*(x^2 + 1))", "1/(x^2 + 1)^2", "x^2/(x^2 + 1)^3", "1/(x^3 + 1)", "1/(x^3 - 1)", "x/(x^3 + 1)", "1/(x^4 - 1)",
        "1/(x^4 - 4)", "(x^2 + 1)/(x^4 - 5*x^2 + 6)", "1/(3*x^2 + 5)", "1/(x^2 - x - 1)", "x^3/(x^2 + 3)", "1/(x*(x^2 + 2))",
        "1/((x^2 + 1)*(x^2 + 4))", "(x + 1)/(x^2 - 3)^2", "1/(x^6 - 1)"]
    k["rational, higher residues"] = [
        "1/(x^3 - 2)", "1/(x^4 + 1)", "x^2/(x^4 + 1)", "1/(x^3 + x + 1)", "x/(x^3 - x + 1)", "1/(x^5 + 1)", "1/(x^5 - x - 1)",
        "1/(x^4 + x + 1)", "(x^2 + 1)/(x^4 + 1)", "1/(x^6 + 1)", "1/(x^4 + 4*x^2 + 1)", "1/(x^8 - 1)", "x^3/(x^4 + 1)", "1/(x^3 + 3)",
        "1/(x^4 - 2)"]
    k["rational with a parameter"] = [
        "1/(x^2 - a^2)", "1/(x^2 + a^2)", "1/(x^2 + a)", "1/(x + a)", "x/(x^2 + a*x)", "1/((x + a)*(x + b))", "a*x + b", "1/(a*x^2 + b)",
        "1/(x + a)^2", "x/(x + a)"]
    k["exponential, elementary"] = [
        "exp(x)", "x*exp(x)", "x^3*exp(-x)", "exp(2*x + 1)", "x*exp(x^2)", "(1 + 2*x^2)*exp(x^2)", "exp(x)*(1/x - 1/x^2)", "exp(1/x)/x^2",
        "(x - 1)*exp(x)/x^2", "exp(x)/(1 + exp(x))", "1/(1 + exp(x))", "exp(2*x)/(1 + exp(x))", "exp(x)/(exp(2*x) - 1)", "1/(exp(x) + exp(-x))",
        "exp(x)/(1 + exp(2*x))", "x*exp(x)/(x + 1)^2", "exp(exp(x))*exp(x)", "exp(x + exp(x))", "exp(x)/(exp(x) + 1)^2", "exp(3*x) - exp(-x)",
        "(1 - 1/x^2)*exp(x + 1/x)", "exp(x/2)", "exp(x/2)*x", "exp(x)*exp(x/2)", "2^x", "x*3^x", "exp(x^2 + x)*(2*x + 1)",
        "(exp(x) - 1)/(exp(x) + 1)", "exp(x)*(x^2 + 2*x)", "x/(1 - exp(x))^2*exp(x) + 1/(1 - exp(x))"]
    k["exponential, not elementary"] = [
        "exp(x^2)", "exp(-x^2)", "exp(x)/x", "exp(-x)/x", "exp(2*x)/(x - 1)", "exp(x)/x^2", "exp(x)/(x + 1)", "exp(x^3)", "exp(-x^4)", "x*exp(x^4)",
        "x^2*exp(-x^2)", "exp(1/x)", "exp(1/x)/x", "exp(exp(x))", "x*exp(exp(x))", "x/(1 + exp(x))", "x/(exp(x) - 1)", "exp(x)/(x^2 + 1)",
        "exp(x)/(x^2 - 1)", "exp(-2*x^2 + 3*x)", "exp(x^2)/x", "exp(x^2)/x^2", "exp(x + 1/x)", "exp(-1/x^2)", "x^2/(exp(x) - 1)", "exp(x^2 + x)*x",
        "exp(x)*(1 + 1/x)", "(x + 1)*exp(x)/(x + 2)", "exp(x)/(1 + x*exp(x))", "exp(x^3)*x", "exp(3*x)/x^3", "exp(-x)/(x - 2)^2"]
    k["logarithm, elementary"] = [
        "log(x)", "x*log(x)", "log(x)^2", "log(x)/x", "1/(x*log(x))", "log(x)^3", "log(x)/x^2", "log(x + 1)", "log(x^2 + 1)", "x*log(x + 1)",
        "1/(x*log(x)^2)", "log(log(x))/x", "1/(x*log(x)*log(log(x)))", "(log(x) - 1)/log(x)^2", "x^2*log(x)^2", "log(2*x + 3)", "log(x)/(x + 1)^2",
        "log(x^2)", "log(x)*log(x^2)", "log(x*(x + 1))", "log((x - 1)/(x + 1))", "log(x)/(x*(1 + log(x)^2))", "1/(x*(log(x)^2 - 2))", "log(x^2 - 1)",
        "(1 + log(x))/(x*log(x))", "log(x + 1)/x^2", "log(x)^2/x^3", "1/(x + x*log(x))", "log(x) + 1/log(x) - 1/log(x)^2 - 1/log(x)", "log(3*x)/x"]
    k["logarithm, not elementary"] = [
        "1/log(x)", "x/log(x)", "1/log(x)^2", "log(x)/(x + 1)", "log(x + 1)/x", "log(1 - x)/x", "log(log(x))", "1/(1 + log(x))", "log(x)/(x - 1)",
        "log(x)^2/(x - 1)", "log(x^2 + 1)/x", "1/log(2*x + 1)", "log(x)/log(x + 1)", "x^2/log(x)^2", "log(1 - x^2)/x", "log(x + 2)/(x + 1)",
        "1/(x + log(x))", "log(x)/(x^2 - 1)", "log(x)/(x^2 + 1)", "1/log(x)^3", "x*log(log(x))", "sqrt(x)/log(x)"]
    k["towers"] = [
        "x^x", "x^x*(1 + log(x))", "exp(x)*log(x) + exp(x)/x", "exp(x)*log(x)", "log(1 + exp(x))", "exp(x)*log(1 + exp(x))", "log(exp(x) + 1)/exp(x)",
        "exp(x*log(x) + x)*(2 + log(x))", "(exp(x)/x + exp(x)*log(x))/(1 + exp(x)*log(x))", "exp(log(x)^2)", "exp(log(x)^2)*log(x)/x", "log(x)*exp(-x)",
        "exp(x)/log(x)", "(x*exp(x)*log(x) + exp(x))/x", "1/(exp(x) + log(x))", "exp(2*log(x) + x)", "exp(x)*exp(exp(x))*(1 + exp(x))", "log(x*exp(x))",
        "log(x)*log(x + 1)", "x^(2*x)", "exp(sqrt(2)*x)", "x^a", "x^a*log(x)", "exp(a*x)", "x*exp(a*x)", "exp(a*x)/x", "log(a*x)", "a^x"]
    k["trigonometric, elementary"] = [
        "sin(x)", "cos(3*x + 1)", "tan(x)", "cot(x)", "sec(x)", "csc(x)", "sin(x)^2", "cos(x)^3", "sin(x)*cos(x)", "sin(x)*cos(3*x)", "tan(x)^2", "sec(x)^2",
        "sec(x)^3", "1/(2 + cos(x))", "1/(1 + sin(x))", "1/(sin(x) + cos(x))", "x*sin(x)", "x^2*cos(x)", "exp(x)*sin(x)", "exp(-x)*cos(2*x)", "x*sin(x)^2",
        "sin(x)/(1 + cos(x))", "1/(1 + sin(x)^2)", "sin(x)^2*cos(x)^2", "cos(x)/(1 + sin(x)^2)", "1/(1 - cos(x))", "tan(x)^3", "x*sec(x)^2",
        "sin(log(x))", "cos(log(x))/x", "sin(x)*exp(cos(x))", "sin(x/2)*cos(x)", "1/(5 + 4*sin(x))", "sin(x)^4", "cot(x)^2", "1/(sin(x)*cos(x))", "x*cos(x^2)",
        "sin(2*x)/(1 + sin(x)^2)", "exp(x)*x*sin(x)", "1/(1 + tan(x))"]
    k["trigonometric, not elementary"] = [
        "sin(x)/x", "cos(x)/x", "sin(2*x)/x", "sin(x)/x^2", "sin(x^2)", "cos(x^2)", "x*tan(x)", "x/sin(x)", "sin(x)^2/x", "cos(x)/(x + 1)", "exp(x)*sin(x)/x",
        "sin(x)*log(x)", "sin(exp(x))", "sin(1/x)", "x^2*sin(x^2)", "x*cot(x)", "exp(sin(x))", "sin(x)/(x^2 + 1)", "log(sin(x))", "cos(sin(x))"]
    k["hyperbolic"] = [
        "sinh(x)", "cosh(2*x)", "tanh(x)", "sech(x)", "coth(x)", "csch(x)", "sinh(x)^2", "x*cosh(x)", "1/cosh(x)^2", "tanh(x)^2", "sinh(x)/x", "cosh(x)/x",
        "x*tanh(x)", "1/(1 + cosh(x))", "sinh(x)*cos(x)", "exp(x)*sinh(x)"]
    k["inverse functions"] = [
        "atan(x)", "x*atan(x)", "atan(x)/x^2", "atan(x)/(1 + x^2)", "asin(x)", "acos(x)", "x*asin(x)", "asinh(x)", "acosh(x)", "atanh(x)", "atan(x)/x",
        "atan(x)^2", "atan(1/x)", "x^2*atan(x)", "asin(x)/sqrt(1 - x^2)", "atan(2*x)", "acot(x)", "log(x)*atan(x)"]
    k["root of a quadratic"] = [
        "1/sqrt(x^2 + 1)", "1/sqrt(1 - x^2)", "1/sqrt(2 - x^2)", "sqrt(x^2 + 1)", "sqrt(1 - x^2)", "x^2/sqrt(x^2 - 1)", "1/(x*sqrt(x^2 + 1))", "1/(x*sqrt(1 - x^2))",
        "1/(x^2*sqrt(x^2 + 1))", "x^3*sqrt(x^2 + 1)", "1/((x + 1)*sqrt(x^2 + 1))", "1/(x^2 + 1)^(3/2)", "sqrt(x^2 + 1)/x", "1/sqrt(x^2 + x + 1)", "sqrt(4 - 3*x^2)",
        "1/((x^2 + 1)*sqrt(1 - x^2))", "x/sqrt(3*x^2 + 2)", "1/(1 + sqrt(x^2 + 1))", "sqrt(x^2 - 1)/x^2", "1/sqrt(-x^2 + 4*x)", "(x + 1)*sqrt(x^2 + 2*x + 3)",
        "log(x + sqrt(x^2 + 1))"]
    k["root of a linear fraction"] = [
        "sqrt(x)", "1/sqrt(x)", "1/(1 + sqrt(x))", "sqrt(x + 1)/x", "x*sqrt(x + 1)", "1/(x + sqrt(x))", "x^(1/3)", "1/(1 + x^(1/3))", "sqrt((x + 1)/(x - 1))",
        "1/(sqrt(x) + x^(1/3))", "sqrt(x)/(1 + x)", "exp(sqrt(x))", "exp(sqrt(x))/sqrt(x)", "log(1 + sqrt(x))", "sin(sqrt(x))", "sqrt(1 + sqrt(x))", "sqrt(x)*log(x)",
        "1/(x*sqrt(x + 1))", "x/(2*x + 3)^(1/3)", "sqrt(x)*exp(-x)", "exp(-x)/sqrt(x)", "log(x)/sqrt(x)", "sqrt(1 + exp(x))", "1/sqrt(1 + exp(x))"]
    k["genus above 0"] = [
        "1/sqrt(x^3 + 1)", "sqrt(1 - x^4)", "1/sqrt(1 - x^4)", "x/sqrt(1 - x^4)", "1/sqrt((1 - x^2)*(4 - x^2))", "sqrt(1 + x^3)", "x^2/sqrt(x^3 + 1)", "1/sqrt(x^4 + 1)"]
    return k


class TimeOut(Exception):
    pass


def limited(seconds, call):
    def expired(*_):
        raise TimeOut

    signal.signal(signal.SIGALRM, expired)
    signal.alarm(seconds)
    try:
        return call()
    finally:
        signal.alarm(0)


NAMES = {"ln": sp.log, "log": sp.log, "Si": sp.Si, "Ci": sp.Ci, "Shi": sp.Shi, "Chi": sp.Chi, "Ei": sp.Ei, "li": sp.li, "erf": sp.erf, "erfi": sp.erfi,
         "dilog": lambda z: sp.polylog(2, z), "abs": sp.Abs, "sign": sp.sign, "fresnelC": sp.fresnelc, "fresnelS": sp.fresnels,
         "gamma": sp.gamma, "uppergamma": sp.uppergamma, "x": x, "pi": sp.pi, "e": sp.E}


def read(text):
    return sp.sympify(text.replace("^", "**"), locals=NAMES, rational=True)


def ours(server, text):
    """(antiderivative as text or None, certainty, class, error) from the MCP server; a new process for each case, so that
    one that hangs is no loss."""
    calls = [f"risch.risch_integrate({text}, x)", f"risch.integral_class({text}, x)"]
    lines = [json.dumps({"jsonrpc": "2.0", "id": 0, "method": "initialize", "params": {"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "crosscheck", "version": "1"}}})]
    lines += [json.dumps({"jsonrpc": "2.0", "id": i + 1, "method": "tools/call", "params": {"name": "evaluate", "arguments": {"text": c}}}) for i, c in enumerate(calls)]
    try:
        out = subprocess.run([server], input="\n".join(lines) + "\n", capture_output=True, text=True, timeout=SECONDS, check=False).stdout
    except subprocess.TimeoutExpired:
        return None, "", "", "time out"
    texts = {}
    for line in out.splitlines():
        reply = json.loads(line)
        if reply.get("id"):
            texts[reply["id"]] = reply.get("result", {}).get("content", [{}])[0].get("text", "no answer")
    return texts.get(1, "no answer"), texts.get(2, "no answer")


def split_answer(answer):
    """(value, certainty) of an answer such as {value: ..., certainty: proved}; (None, reason) for an error."""
    m = re.search(r"value\"?\s*[:=]\s*(.*),\s*\"?certainty\"?\s*[:=]\s*\"?(\w+)", answer, re.S)
    return (m[1].strip().strip('"'), m[2]) if m else (None, answer.strip())


def agrees(value, f):
    """'yes', 'no' or 'not evaluated': sympy's derivative of value against f with 50 digits at points of several intervals."""
    slope = sp.diff(value, x)
    if slope.has(sp.Derivative, sp.Subs) or value.has(sp.core.function.AppliedUndef):
        return "unknown function"
    names = sorted((slope.free_symbols | f.free_symbols) - {x}, key=str)
    seen = 0
    with mpmath.workdps(60):
        for point in ("0.3137", "0.8291", "1.2345", "2.7182", "5.4321", "-0.4567", "-1.6543", "-3.3333", "0.0457", "11.873"):
            at = {x: sp.Rational(point)} | {n: sp.Rational(7 + 4 * i, 5) for i, n in enumerate(names)}
            want = complex_value(f.subs(at))
            if want is None or abs(want.imag) > 1e-40:
                continue  # outside the real domain of f
            have = complex_value(slope.subs(at))
            if have is None:
                continue
            seen += 1
            if abs(have - want) > mpmath.mpf(10) ** -35 * (1 + abs(want)):
                return f"no, at x = {point}: {mpmath.nstr(have, 8)} for {mpmath.nstr(want, 8)}"
    return "yes" if seen >= 2 else "not evaluated"


def complex_value(e):
    try:
        v = mpmath.mpmathify(sp.N(e, 55))
        return mpmath.mpc(v) if mpmath.isfinite(v) else None
    except (TypeError, ValueError, ZeroDivisionError, ArithmeticError):
        return None


def theirs(f):
    """(class, how) by sympy: elementary, special, nonelementary (proved by its Risch algorithm) or none."""
    proved = None
    try:
        answer = limited(SECONDS, lambda: risch_integrate(f, x))
        if isinstance(answer, NonElementaryIntegral) or answer.has(NonElementaryIntegral):
            proved = True
        elif not answer.has(sp.Integral):
            return "elementary", "risch_integrate"
    except TimeOut:
        pass
    except Exception:  # NotImplementedError for roots and circular functions, and defects of its own
        pass
    try:
        answer = limited(SECONDS, lambda: sp.integrate(f, x))
    except Exception as error:
        return ("nonelementary", "risch_integrate") if proved else ("none", type(error).__name__)
    pieces = [e for e, _ in answer.args] if isinstance(answer, sp.Piecewise) else [answer]
    if any(p.has(sp.Integral) for p in pieces):
        return ("nonelementary", "risch_integrate") if proved else ("none", "integrate")
    if any(p.has(*SPECIAL) for p in pieces):
        return "special", "integrate" + (" and risch_integrate" if proved else "")
    return ("conflict in sympy", "elementary by integrate, not by risch_integrate") if proved else ("elementary", "integrate")


def case(work):
    server, kind, text, cached = work
    f = read(text)
    other = cached or theirs(f)
    first, second, *rest = ours(server, text) if server else ("", "")
    if rest:
        return kind, text, None, "time out", "time out", "", *other
    value, certainty = split_answer(first)
    judged = ""
    if value is not None:
        try:
            judged = limited(3 * SECONDS, lambda: agrees(read(value), f))
        except TimeOut:
            judged = "not evaluated"
        except Exception as error:
            judged = f"not read: {error!r}"[:150]
    return kind, text, value, certainty, second.strip().strip('"'), judged, *other


def verdict(value, own, judged, other):
    if value is not None and judged != "yes":
        return "WRONG" if judged.startswith("no,") else "unjudged"
    if value is None and own == "nonelementary":
        return {"elementary": "WRONG CLASS", "conflict in sympy": "differs", "special": "agrees, sympy has a special function", "nonelementary": "agrees"}.get(other, "we prove, sympy is silent")
    if value is None:
        return "refused, sympy also" if other == "none" else "refused"
    if own == "elementary":
        return {"nonelementary": "differs", "special": "ours is elementary", "none": "sympy has none"}.get(other, "agrees")
    return {"elementary": "differs", "none": "sympy has none", "nonelementary": "agrees, ours has a special function"}.get(other, "agrees")


def main():
    options = argparse.ArgumentParser()
    options.add_argument("server")
    options.add_argument("--jobs", type=int, default=4)
    options.add_argument("--only", default="")
    options.add_argument("--all", action="store_true")
    options.add_argument("--cache", type=pathlib.Path)
    given = options.parse_args()
    cache = json.loads(given.cache.read_text("utf-8")) if given.cache and given.cache.exists() else {}
    work = [(given.server, kind, text, cache.get(text)) for kind, texts in integrands().items() for text in texts if given.only in kind + ": " + text]
    print(f"{len(work)} integrands", flush=True)
    counts, by_kind, listed = collections.Counter(), collections.defaultdict(collections.Counter), []
    with multiprocessing.Pool(given.jobs, maxtasksperchild=8) as pool:
        for kind, text, value, certainty, own, judged, other, how in pool.imap(case, work):
            result = verdict(value, own, judged, other)
            cache[text] = (other, how)
            counts[result] += 1
            by_kind[kind][result] += 1
            if value is not None:
                counts["  returned as " + certainty] += 1
            if given.all or not result.startswith("agrees"):
                listed.append(f"{result:34} {kind}: {text}\n{'':35}ours {own} [{certainty}] {str(value)[:160]}  {judged}\n{'':35}sympy {other} by {how}")
    if given.cache:
        given.cache.write_text(json.dumps(cache), "utf-8")
    for result, n in sorted(counts.items(), key=lambda item: -item[1]):
        print(f"{n:5}  {result}")
    for kind, parts in by_kind.items():
        print(f"{kind}: " + ", ".join(f"{n} {r}" for r, n in parts.most_common()))
    print("\n".join(sorted(listed)))
    return 1 if any(r.startswith(("WRONG", "differs")) for r in counts) else 0


if __name__ == "__main__":
    sys.exit(main())
