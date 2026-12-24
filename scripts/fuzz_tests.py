#!/usr/bin/env python3
"""Generate fuzz tests for a module, and check that every module has them (Code Policy Rule 76).

@author Olumuyiwa Oluwasanmi

    python scripts/fuzz_tests.py generate special   # write tests/fuzz/special_fuzz.cpp
    python scripts/fuzz_tests.py missing special    # exported names without a fuzz test
    python scripts/fuzz_tests.py check              # the gate, run by ctest: every module has
                                                    # fuzz tests and tests with known answers

`generate` reads the module's exported declarations and writes one `.function(...)` line for each
function, with argument domains deduced from the parameter types by nimblecas.fuzz. It is a
starting point: narrow the domains, and add laws. It never overwrites a file.

`check` fails when a module has an exported function, or a public member function of an exported
class, that its fuzz file does not name, or names in .function("...") without calling it: a law about
something else belongs into .law("..."). Modules not fuzzed yet are listed in tests/fuzz/PENDING.txt;
the list may only shrink, and a listed module that is complete must be removed from it.

The parser is textual. It proves that a test names and calls a function, not that the test is good.
"""

import re
import sys
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FUZZ = ROOT / "tests" / "fuzz"
PENDING = FUZZ / "PENDING.txt"
# Test infrastructure: it is exercised by every test, and nimblecas.fuzz by tests/fuzz_tests.cpp.
EXEMPT = {"testing", "fuzz"}


@cache
def interfaces():
    """Module name (without the nimblecas. prefix) -> interface file."""
    found = {}
    for path in sorted((ROOT / "src").rglob("*.cppm")):
        match = re.search(r"^export module nimblecas\.([\w.]+);", path.read_text("utf-8"), re.M)
        if match:
            found[match[1]] = path
    return found


def whole(module):
    """The module that `module` is a part of, or itself. nimblecas.library.matrix is a part of nimblecas.library: a small
    interface of its own, so that only its users see the types that it brings. Tests, page and row in docs/Index.md are
    those of the whole."""
    parts = module.split(".")
    return next((name for n in range(1, len(parts)) if (name := ".".join(parts[:n])) in interfaces()), module)


def strip(text):
    """Remove comments and blank out the contents of literals, keeping everything else."""
    pattern = r'//[^\n]*|/\*.*?\*/|R"(?P<mark>\w*)\((?:.|\n)*?\)(?P=mark)"|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])\''
    return re.sub(pattern, lambda m: " " if m[0][0] == "/" else '""', text, flags=re.S)


def exported_regions(text):
    """The bodies of `export namespace ... { }`, and single `export` declarations."""
    regions = []
    for match in re.finditer(r"\bexport\s+namespace\s+[\w:]+\s*\{", text):
        depth, end = 1, match.end()
        while depth and end < len(text):
            depth += {"{": 1, "}": -1}.get(text[end], 0)
            end += 1
        regions.append(text[match.end() : end - 1])
    regions += re.findall(r"\bexport\s+(?!namespace|module|import)[^;{]*[;{]", text)
    return regions


def exports(path):
    """({function name: [signature]}, {class: {public member function}})."""
    functions, classes = {}, {}
    # A braced default or initializer would end the declaration for the scan below.
    text = strip(path.read_text("utf-8"))
    while (plain := re.sub(r"=\s*[\w:<>, ]*\{[^{}]*\}", "= 0", text)) != text:
        text = plain
    for region in exported_regions(text):
        depth, start, owner, public = 0, 0, None, True
        for i, char in enumerate(region):
            if char not in "{};":
                continue
            head = region[start:i]
            if depth == 0 and char != "}":
                record(head, functions)
                kind = re.search(
                    r"\b(class|struct)\s+(?:alignas\([^)]*\)\s*)?(\w+)[^()=]*$", head
                )
                owner = kind[2] if char == "{" and kind and "enum" not in head else None
                public = bool(kind) and kind[1] == "struct"
            elif depth == 1 and owner:
                labels = re.findall(r"\b(public|private|protected)\s*:(?!:)", head)
                public = labels[-1] == "public" if labels else public
                member = re.search(r"\bauto\s+(\w+)\s*\(", head)
                if public and member and "friend" not in head and "delete" not in head:
                    classes.setdefault(owner, set()).add(member[1])
            depth += {"{": 1, "}": -1}.get(char, 0)
            start = i + 1
    return functions, classes


def record(head, functions):
    """Note a free function declared by `head`. Operators are left to the laws of their type."""
    match = re.search(r"\bauto\s+(\w+)\s*\((.*)\)\s*(?:const\s*)?(?:noexcept\s*)?->\s*(.+)$", head, re.S)
    if match and "using" not in head[: match.start()]:
        signature = (" ".join(match[2].split()), " ".join(match[3].split()), "template" in head)
        functions.setdefault(match[1], []).append(signature)


def split_parameters(text):
    """Split at top-level commas."""
    parts, depth, current = [], 0, ""
    for char in text:
        depth += {"<": 1, "(": 1, "{": 1, ">": -1, ")": -1, "}": -1}.get(char, 0)
        if char == "," and depth == 0:
            parts.append(current)
            current = ""
        else:
            current += char
    return [p.strip() for p in parts + [current] if p.strip()]


def parameter_type(parameter):
    """The type of `double x = 1.0`, `const T& a`, `std::span<const double> v`."""
    declared = parameter.split("=")[0].strip()
    return re.sub(r"\s*\b\w+$", "", declared) if re.search(r"[\s&>*]\w+$", declared) else declared


def fuzz_file(module):
    return FUZZ / (whole(module).replace(".", "_") + "_fuzz.cpp")


def missing(module, path):
    functions, classes = exports(path)
    target = fuzz_file(module)
    text = target.read_text("utf-8") if target.exists() else ""
    named = set(re.findall(r'\.(?:function|excluded)(?:<[^"]*>)?\(\s*"(\w+)', text))
    # A law named after a function, `f` or `f_what`, counts when the file calls the function.
    laws = re.findall(r'\.law(?:<[^"]*>)?\(\s*"(\w+)', text)
    absent = [
        name
        for name in functions
        if name not in named
        and not (any(f"{law}_".startswith(f"{name}_") for law in laws) and re.search(rf"\b{name}\(", text))
    ]
    return absent + [
        f"{owner}::{member}"
        for owner, members in sorted(classes.items())
        for member in sorted(members)
        if not re.search(rf"(?:\.|->|::)(?:template )?{member}\b", text)
        and not re.search(rf'excluded\(\s*"{owner}::{member}"', text)
    ]


def uncalled(module, path):
    """Exported functions that .function("name", ...) names and the file never calls or passes on."""
    target = fuzz_file(module)
    if not target.exists():
        return []
    text = target.read_text("utf-8")
    code = strip(text)
    functions, classes = exports(path)
    members = set(classes).union(*classes.values())  # called on an object, which missing() looks for
    names = dict.fromkeys(re.findall(r'\.function(?:<[^"]*>)?\(\s*"(\w+)', text))
    return [
        n
        for n in names
        if n in functions
        and n not in members
        and not re.search(rf"(?<![.\w>]){n}\s*(?:<[^;(){{}}]*>)?\s*\(|[,(]\s*(?:\w+::)*{n}\s*[,)]", code)
    ]


def generate(module, path):
    target = fuzz_file(module)
    if target.exists():
        sys.exit(f"{target} exists; edit it, or use `missing {module}` to see what it lacks")
    functions, classes = exports(path)
    lines = []
    for name, signatures in functions.items():
        for index, (parameters, _, is_template) in enumerate(signatures):
            types = [parameter_type(p) for p in split_parameters(parameters)]
            label = name if len(signatures) == 1 else f"{name} #{index + 1}"
            if is_template or not types:
                lines.append(f'        // TODO: `{name}` needs a hand-written case.')
                continue
            if len(signatures) == 1:
                lines.append(f'        .function("{name}", {name})')
                continue
            # One overload: call it through a lambda with its parameter types.
            names = [f"a{k + 1}" for k in range(len(types))]
            declared = ", ".join(f"{t} {n}" for t, n in zip(types, names))
            values = ", ".join(re.sub(r"\bconst\b|&", "", t).strip() for t in types)
            lines.append(
                f'        .function<{values}>("{label}", []({declared}) {{'
                f' return {name}({", ".join(names)}); }})'
            )
    lines += [
        f"        // TODO: {owner}: {', '.join(sorted(members))}."
        for owner, members in sorted(classes.items())
    ]
    body = "\n".join(lines)
    target.write_text(
        f"""// Fuzz tests for nimblecas.{module} (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.{module};

using namespace nimblecas;

auto main() -> int {{
    return fuzz::Suite("fuzz: nimblecas.{module}")
{body}
        .run();
}}
""",
        "utf-8",
        newline="\n",
    )
    print(f"wrote {target.relative_to(ROOT)}; add it to CMakeLists.txt with nimblecas_add_fuzz")


def check(modules):
    lines = PENDING.read_text("utf-8").splitlines()
    pending = {line.strip() for line in lines if line.strip() and not line.startswith("#")}
    problems = [f"PENDING.txt names {name}, which is not a module" for name in pending - set(modules)]
    # Both kinds of test are required: known answers, and drawn arguments.
    written = "".join(p.read_text("utf-8") for p in sorted((ROOT / "tests").glob("*.cpp")))
    for module, path in modules.items():
        if module in EXEMPT:
            continue
        if f"import nimblecas.{module};" not in written and (whole(module) == module or exports(path)[0]):
            problems.append(f"{module} has no test with known answers in tests/")
        absent = missing(module, path)
        if idle := uncalled(module, path):
            problems.append(f"{module} names functions in its fuzz tests that it never calls: {', '.join(idle)}")
        if module in pending and not absent:
            problems.append(f"{module} is fully fuzzed: remove it from PENDING.txt")
        elif module not in pending and absent:
            problems.append(f"{module} lacks fuzz tests for: {', '.join(absent)}")
    print("\n".join(sorted(problems)))
    print(f"{len(modules) - len(EXEMPT) - len(pending)} modules fuzzed, {len(pending)} pending")
    return 1 if problems else 0


def main(arguments):
    modules = interfaces()
    if arguments == ["check"]:
        return check(modules)
    if len(arguments) == 2 and arguments[0] in {"generate", "missing"} and arguments[1] in modules:
        if arguments[0] == "generate":
            generate(arguments[1], modules[arguments[1]])
        else:
            print("\n".join(missing(arguments[1], modules[arguments[1]])))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
