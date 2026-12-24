#!/usr/bin/env python3
"""Enforce the mechanically checkable rules of config/cpp_details.txt. Run by ctest (policy_check).

@author Olumuyiwa Oluwasanmi

    python scripts/policy_check.py            # the gate: exit 1 on any violation
    python scripts/policy_check.py --list raw-pointer [path]   # every occurrence of a rule
    python scripts/policy_check.py --shrink   # lower the baseline to today's counts

Occurrences that predate the gate are counted for each file in config/policy_baseline.txt. A file
may not exceed its count, a file without an entry must have none, and an entry that is too high is
an error too, so the debt can only shrink. --shrink never raises a count: new code is fixed.

The checks read text with the comments and the contents of literals removed. They do not see
through macros, and they do not replace a review. Where a module writes programs, the raw-pointer
rule reads its literals as well.
"""

import re
import subprocess
import sys
from collections import Counter
from functools import cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fuzz_tests import strip  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "config" / "policy_baseline.txt"
SUFFIXES = {".cppm", ".cpp", ".cu", ".cuh", ".h", ".hpp", ".inc", ".mm", ".metal"}
OWNER = "Olumuyiwa Oluwasanmi"

RULES = {
    # A `*` attached to a type, a pointer to function, and what only raw pointers need.
    "raw-pointer": (
        "3, 4",
        r"[\w>]\*+(?=\s*(?:const\b|[)>,;&{]|\w|$))(?!\s*=)|\(\s*\*\s*\w*\s*\)\s*\("
        r"|\bnullptr\b|\breinterpret_cast\b|\bNULL\b"
        # The same under another name: a trait, a system handle, or `auto` for an address.
        r"|\b(?:add|remove)_pointer(?:_t)?\b|\bto_address\b|\bu?intptr_t\b|::(?:const_)?pointer\b|\bdecltype\s*\(\s*&"
        r"|\b(?:HMODULE|HINSTANCE|HANDLE|FARPROC|LPC?VOID|LPC?W?STR|PVOID)\b"
        r"|\bauto\s*&{0,2}\s*\w+\s*(?:=|\{|\()\s*(?:&(?!\w+::)\s*\w|[^;{}]*\.(?:data|c_str|release)\(\)\s*[;})])"
        r"|\bauto\s*\[[^\]]*\]\s*=\s*std::(?:from|to)_chars"
        # A deleter that takes whatever it is given: the function itself serves, by reference.
        r"|\boperator\(\)\s*\(\s*\w+\s+\w+\s*\)[^;{]*\{\s*(?:::)?\w*(?:[Ff]ree|[Dd]estroy|[Cc]lose|finish|clear)\w*\s*\(",
    ),
    "new-delete": ("3, 6", r"\bnew\s+[\w:<(]|\bdelete\s*(?:\[\s*\])?\s+?\w"),
    "printf": ("2", r"\b(?:std::)?(?:v?[sf]?n?printf|puts|fputs|putchar)\s*\("),
    "malloc": ("62", r"\b(?:std::)?(?:malloc|calloc|realloc|free|aligned_alloc)\s*\("),
    "c-header": ("12, 63", r"#\s*include\s*<(?:c(?:stdio|stdlib|string|math)|\w+\.h)>"),
    "extern-c": ("74", r'\bextern\s+""'),
    "leading-return-type": (
        "31",
        r"^[ \t]*(?:\[\[nodiscard\]\]\s*)?(?:static\s+|inline\s+|constexpr\s+)*"
        r"(?:void|bool|int|double|float|std::[\w:]+(?:<[^;{}()]*>)?)\s+\w+\s*\([^;{}\[]*\)\s*"
        r"(?:const\s*)?(?:noexcept\s*)?\{",
    ),
    # What the MSVC library has and libc++ 23 has not, on Linux and macOS (probed on 2026-12-22).
    "not-in-libcxx": (
        "50",
        r"\bviews::(?:as_const|cartesian_product|chunk|slide)\b|\bstd::(?:generator|move_only_function|stacktrace)\b"
        r"|\bstd::(?:cyl_\w+|sph_\w+|assoc_\w+|legendre|laguerre|expint|riemann_zeta|ellint_\w+|comp_ellint_\w+)\b",
    ),
    # What Linux takes and another platform does not: _BitInt above 128 bits (clang on arm64), long double (64 bits with
    # Microsoft's library and on the Mac), an optional of a 128 bit integer (clang on Windows), headers of one system.
    "not-portable": (
        "50",
        r"\b_BitInt\s*\(\s*(?:12[9]|1[3-9]\d|[2-9]\d\d|\d{4,})\s*\)|\blong\s+double\b|\boptional<\s*(?:unsigned\s+)?__int128"
        r"|#\s*include\s*<(?:unistd|sys/\w+|windows|dlfcn|pthread)\.h>",
    ),
    # These in an interface crash clang on Windows in every file that imports it.
    "interface-crash": ("50", r"\bviews::(?:zip|zip_transform|adjacent|adjacent_transform|pairwise)\b"),
    # Reading the error of a result that holds a value is undefined; `r == std::unexpected(e)` asks
    # the same and is false then.
    "error-comparison": ("32", r"\.error\(\)\s*==\s*(?:nimblecas::)?MathError::"),
    # An error handed on by hand, where and_then, transform or or_else say it.
    "error-by-hand": (
        "32",
        r"\breturn\s+(?:std::unexpected|make_error<[^;{}]*?>)\s*[({]\s*[\w.:>-]*?(?:\.|->)error\(\)\s*[)}]",
    ),
    # value() throws when there is none, so it has no place on the railway.
    "unchecked-value": ("32", r"\.value\(\)"),
    # The same read by another way: std::invoke, std::mem_fn or a pointer to the member function value or
    # error. A pointer to a data member of that name, as in ranges::sort(v, {}, &Tick::value), is none.
    "hidden-read": (
        "3, 32",
        r"\b(?:invoke|mem_fn)\s*\(\s*&\s*[\w:<>, ]*::\s*(?:value|error)\b|&\s*(?:\w+(?:<[^;(){}]*>)?\s*::\s*)+(?:value|error)\b",
    ),
    # views::iota(first, n + 1) for a parameter n that nothing has bounded from above: the sum may not fit, and
    # an unsigned one wraps to an empty loop. See unbounded_ends.
    "unbounded-end": ("30, 32", ""),
    "computed-subscript": ("73", r"(?<=[\w)\]])\[[^\[\]\n]*[\w)]\s*[-+*/%]\s*[\w(][^\[\]\n]*\]"),
}


# Members named value() that are no read of a result: the file, the type, the receivers and their number.
# A call on another receiver is a violation, and when there are more calls than this, all of them count. An
# entry with too large a number is an error. A new module names its accessor otherwise, or is entered here.
ACCESSORS = {
    "src/bigsplitfield/bigsplitfield.cpp": ("BigAlgebraicNumber", r"c", 1),
    "src/bindings/bindings.cpp": ("AlgebraicNumber", r"a", 1),
    "src/field_tower/field_tower.cppm": ("AlgebraicNumber and BigAlgebraicNumber", r"c|x", 3),
    "src/graph_algorithms/routes.cpp": ("the node of a std::set", r"next", 1),
    "src/hypergeometric_functions/hypergeometric_functions.cpp": ("WideBall", r"b|z|first", 5),
    "src/hypergeometric_functions/pfq_continued.cpp": ("WideBall", r"v|factor|log_of_minus\(-?\w+\)", 4),
    "src/infinite_products/infinite_products.cpp": ("GammaQuotient, which makes a result", r"GammaQuotient\(above, below\)", 1),
    "src/integer_programming/integer_programming.cpp": ("Dictionary", r"d", 4),
    "src/mathieu_functions/mathieu_functions.cpp": ("WideBall", r"above|first|start\([01]\.0\)", 4),
    "src/matrix_argument_functions/matrix_argument_functions.cpp": ("WideBall", r"ball_pi\(\)", 2),
    "src/meijer_g/meijer_g.cpp": ("WideBall", r"x|factor", 2),
    "src/odesolve/explicit.cpp": ("TableauEntry", r"t\.\w+\.at\([^()]+\)", 7),
    "src/odesolve/geometric.cpp": ("TableauEntry", r"tableau\.\w+\.at\([^()]+\)", 4),
    "src/oscillatory/oscillatory.cpp": ("Panel", r"p", 1),
    "src/parabolic_cylinder_w/parabolic_cylinder_w.cpp": ("WideBall", r"v|quotient", 2),
    "src/pricing/plots.cpp": ("Portfolio, which makes a result", r"book", 1),
    "src/q_functions/q_functions.cpp": ("Total, which makes a result", r"total", 7),
    "src/risch/risch.cpp": ("AlgebraicNumber, the residue as a polynomial in the generator", r"c", 2),
    "src/riemann_theta/riemann_theta.cpp": ("Sum", r"sum", 1),
    "src/sorting/sorting.cppm": ("Tracked", r"a|b|e", 3),
    "src/spheroidal_functions/spheroidal_functions.cpp": ("WideBall", r"e\.at_zero|ball_pi\(\)|above|top", 4),
    "src/wide_linear_ode/wide_linear_ode.cpp": ("WideBall", r"start\.(?:value|derivative)", 4),
    "src/zeta_functions/zeta_functions.cpp": ("WideBall", r"term", 2),
}

# Modules that write programs. Their literals are code too, so the raw-pointer rule reads them.
EMITTERS = re.compile(r"src/(?:\w+_compile|jit|tape|gpu)/|tools/")


def sources():
    for folder in ("src", "tests", "examples", "tools"):
        for path in sorted((ROOT / folder).rglob("*")):
            if path.suffix in SUFFIXES and path.is_file():
                yield path.relative_to(ROOT).as_posix(), path


@cache
def without_comments(path):
    # Blank comments and literals line by line, so that line numbers stay right.
    text = path.read_text("utf-8", errors="replace").replace("\r\n", "\n").replace(MAIN, "", 1)
    return strip(re.sub(r"/\*.*?\*/", lambda m: "\n" * m[0].count("\n"), text, flags=re.S))


def occurrences(path, pattern):
    clean = without_comments(path)
    # An include directive names a header, which strip() leaves alone.
    return [clean.count("\n", 0, m.start()) + 1 for m in re.finditer(pattern, clean, re.M)]


# The language itself fixes the parameters of main; a program turns them into a vector at once.
MAIN = "auto main(int argc, char** argv) -> int {"


def emitted(path, pattern):
    """The lines of the literals in which the pattern occurs."""
    text = path.read_text("utf-8", errors="replace").replace("\r\n", "\n")
    text = re.sub(r"^[ \t]*//[^\n]*", "", text, flags=re.M)
    found = []
    for m in re.finditer(r'R"(\w*)\(((?:.|\n)*?)\)\1"|"((?:\\.|[^"\\\n])*)"', text):
        literal = m[2] if m[2] is not None else m[3].replace("\\n", "\n")
        if re.fullmatch(r"\w+", literal):
            continue  # a list of words, not code
        code = re.sub(r"//[^\n]*", "", literal)
        found += [text.count("\n", 0, m.start()) + 1 for _ in re.finditer(pattern, code, re.M)]
    return found


# The functions at the left margin.
HEAD = re.compile(r"^(?:template <[^\n]*\n)?(?:\[\[nodiscard\]\] )?(?:(?:static|inline|constexpr) )*auto ((?:\w+::)*\w+)\(", re.M)


def arguments(text, start):
    """The arguments of the call whose bracket opens before start, and where it closes."""
    depth, found, begin = 0, [], start
    for i in range(start, len(text)):
        c = text[i]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            if depth == 0:
                return [*found, text[begin:i]], i
            depth -= 1
        elif c == "," and depth == 0:
            found.append(text[begin:i])
            begin = i + 1
    return found, len(text)


def bounded(name, body):
    word = rf"(?<![\w.]){re.escape(name)}\b\)?"
    cast = r"(?:static_cast<[\w:]+>\()?"
    # A comparison with a digit, as in n < 1 or n > 0, bounds from below.
    for m in re.finditer(rf"{word}\s*([<>])=?\s*([\w.:]+)|([\w.:]+)\)?\s*([<>])=?\s*{cast}{word}", body):
        other = m[2] or m[3]
        above = (m[1] or {"<": ">", ">": "<"}[m[4]]) == ">"
        if not re.fullmatch(r"\d", other) or (above and int(other) > 1):
            return True
    if re.search(rf"\b(?:min|clamp)(?:<[\w:]+>)?\([^;]*{word}", body):
        return True
    # As an argument of a check in a condition.
    return any(re.search(rf"\w\([^()]*{word}", arguments(body, m.end())[0][0]) for m in re.finditer(r"\bif \(", body))


def unbounded_ends(name, path):
    """The iotas whose end adds to a parameter without a bound. Only functions that an interface declares are
    read, since the callers of the others are known. A comparison with more than a digit, a minimum, or a check in a
    condition before the loop is a bound."""
    if not name.startswith("src/"):
        return []
    text = without_comments(path)
    declared = set()
    for interface in path.parent.glob("*.cppm"):
        declared |= set(re.findall(r"\bauto (\w+)\(", without_comments(interface)))
    heads = [m for m in HEAD.finditer(text) if m[1].split("::")[-1] in declared]
    lines = []
    for m in re.finditer(r"\biota\(", text):
        ends, _ = arguments(text, m.end())
        head = next((h for h in reversed(heads) if h.end() < m.start()), None)
        if len(ends) != 2 or not head or "\n}\n" in text[head.end() : m.start()] or not re.search(r"\+", ends[1]):
            continue
        parameters, body = arguments(text, head.end())
        names = {p.split("=")[0].split()[-1] for p in parameters if p.split("=")[0].split()}
        for root in set(re.findall(r"(?<![\w.:<])[A-Za-z_]\w*(?:\.\w+)*(?![\w(:<.])", ends[1])):
            if root.split(".")[0] in names and not bounded(root, text[body : m.start()]):
                lines.append(text.count("\n", 0, m.start()) + 1)
                break
    return lines


def accessor_calls(name, clean):
    """The ends of the calls that ACCESSORS names."""
    return {m.end() for m in re.finditer(rf"(?<![\w.>)\]])(?:{ACCESSORS[name][1]})\.value\(\)", clean)}


@cache
def data_members():
    """The types with a data member named value or error and no function of that name: {(type, member)}."""
    data, functions = set(), set()
    for _, path in sources():
        text = without_comments(path)
        for m in re.finditer(r"\b(?:struct|class)\s+(\w+)[^;{}()=]*\{", text):
            depth, end = 1, m.end()
            while depth and end < len(text):
                depth += {"{": 1, "}": -1}.get(text[end], 0)
                end += 1
            body = text[m.end() : end]
            for member in ("value", "error"):
                if re.search(rf"\bauto\s+{member}\s*\(", body):
                    functions.add((m[1], member))
                elif re.search(rf"\b{member}\s*(?:=[^;]*|\{{[^;]*\}})?;", body):
                    data.add((m[1], member))
    return data - functions


def is_data_member(text):
    owner, member = re.search(r"(\w+)\s*(?:<[^;(){}]*>)?\s*::\s*(value|error)$", text).groups()
    return "invoke" not in text and "mem_fn" not in text and (owner, member) in data_members()


def found_in(name, path, rule):
    pattern = RULES[rule][1]
    if rule == "unbounded-end":
        return unbounded_ends(name, path)
    if rule == "hidden-read":
        clean = without_comments(path)
        return [clean.count("\n", 0, m.start()) + 1 for m in re.finditer(pattern, clean) if not is_data_member(m[0])]
    if rule == "unchecked-value" and name in ACCESSORS:
        clean = without_comments(path)
        known = accessor_calls(name, clean)
        if len(known) > ACCESSORS[name][2]:
            known = set()
        return [clean.count("\n", 0, m.start()) + 1 for m in re.finditer(pattern, clean) if m.end() not in known]
    found = occurrences(path, pattern)
    if rule == "raw-pointer" and EMITTERS.match(name):
        found += emitted(path, pattern)
    return found


def count_all():
    counts = Counter()
    for name, path in sources():
        for rule in RULES:
            if rule == "error-comparison" and not name.startswith("tests/"):
                continue
            if rule == "interface-crash" and not name.endswith(".cppm"):
                continue
            if found := len(found_in(name, path, rule)):
                counts[rule, name] = found
    return counts


def read_baseline():
    counts = Counter()
    for line in BASELINE.read_text("utf-8").splitlines():
        if line and not line.startswith("#"):
            rule, count, name = line.split(maxsplit=2)
            counts[rule, name] = int(count)
    return counts


def write_baseline(counts):
    header = (
        "# Violations of config/cpp_details.txt that predate scripts/policy_check.py.\n"
        "# The counts may only shrink: fix a file, then run policy_check.py --shrink.\n"
    )
    rows = "".join(f"{r} {n} {f}\n" for (r, f), n in sorted(counts.items()) if n)
    BASELINE.write_text(header + rows, "utf-8", newline="\n")


def authorship():
    """Every file header and every commit names the owner, and no one else (AGENTS.md)."""
    problems = []
    for name, path in sources():
        for author in re.findall(r"^[ \t]*(?://+|/?\*)[ \t]*@author\s+([^\n\r]+)", path.read_text("utf-8", errors="replace"), re.M):
            if author.strip(" */") != OWNER:
                problems.append(f"{name}: @author {author.strip()}")
    log = subprocess.run(
        ["git", "log", "-200", "--format=%h%x00%an%x00%B%x01"],
        cwd=ROOT, capture_output=True, text=True, encoding="utf-8", check=False,
    )  # fmt: skip
    for entry in log.stdout.split("\x01") if log.returncode == 0 else []:
        fields = entry.strip().split("\x00")
        if len(fields) == 3:
            commit, author, body = fields
            if author != OWNER or re.search(r"^co-authored-by:|generated with", body, re.I | re.M):
                problems.append(f"commit {commit}: attributed to someone other than {OWNER}")
    return problems


def main(arguments):
    if arguments[:1] == ["--list"] and len(arguments) >= 2 and arguments[1] in RULES:
        for name, path in sources():
            if len(arguments) == 2 or name.startswith(arguments[2]):
                lines = path.read_text("utf-8", errors="replace").splitlines()
                for number in found_in(name, path, arguments[1]):
                    print(f"{name}:{number}: {lines[number - 1].strip()[:140]}")
        return 0
    counts = count_all()
    if arguments == ["--create"] and not BASELINE.exists():
        write_baseline(counts)
        return 0
    baseline = read_baseline()
    if arguments == ["--shrink"]:
        write_baseline(Counter({key: min(n, counts[key]) for key, n in baseline.items()}))
        baseline = read_baseline()
    elif arguments:
        print(__doc__)
        return 2
    problems = authorship()
    for name, (_, _, expected) in ACCESSORS.items():
        path = ROOT / name
        present = len(accessor_calls(name, without_comments(path))) if path.exists() else 0
        if present < expected:
            problems.append(f"{name}: {present} of the {expected} accessors that ACCESSORS lists")
    for key in sorted(set(counts) | set(baseline)):
        rule, name = key
        if counts[key] > baseline[key]:
            problems.append(
                f"{name}: {counts[key]} x {rule} (Rule {RULES[rule][0]}), {baseline[key]} allowed; "
                f"see --list {rule} {name}"
            )
        elif counts[key] < baseline[key]:
            problems.append(f"{name}: {rule} improved to {counts[key]}; run --shrink to record it")
    print("\n".join(problems))
    totals = Counter()
    for (rule, _), n in counts.items():
        totals[rule] += n
    print("remaining debt: " + ", ".join(f"{r} {totals[r]}" for r in RULES))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    sys.exit(main(sys.argv[1:]))
