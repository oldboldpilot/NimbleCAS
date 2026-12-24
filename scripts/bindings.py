#!/usr/bin/env python3
"""Generate the bindings of nimblecas.standard_library: every function that text can call.

@author Olumuyiwa Oluwasanmi

    python scripts/bindings.py write     # write src/standard_library/bind_*.cpp, bindings.cpp, sources.cmake
    python scripts/bindings.py check     # the gate, run by ctest: those files are up to date
    python scripts/bindings.py missing   # the functions that are not bound, and why

A free function is bound when each parameter type can be read from a Value and the result can be
made into one. An enumeration is read and written by the names of its values. A result that is a
struct with public data becomes a record of its fields; a class with to_string() becomes text.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from catalog import blank, tidy  # noqa: E402
from fuzz_tests import EXEMPT, ROOT, interfaces, split_parameters, whole  # noqa: E402

OUT = ROOT / "src" / "standard_library"
# Modules that act outside the program, start threads or devices, or are this machinery itself.
EXCLUDED = EXEMPT | {
    "cache", "catalog", "core", "csp_compile", "execdoc", "gpu", "graphics", "jit", "library", "logic_compile",
    "logic_index", "marketdata", "mcp", "memo", "memo_dist", "memo_postgres", "parallel", "plot", "diagram", "plugin", "sat_compile",
    "standard_library", "wasm",
}
EXCLUDED_PREFIXES = ("library.", "port.", "taskdag", "plugin")
SCALARS = {
    "bool", "double", "int", "unsigned", "std::int64_t", "std::uint64_t", "std::int32_t", "std::uint32_t",
    "std::size_t", "std::string", "BigInt", "Rational", "BigRational", "Expr", "RationalPoly",
    "BigRationalPoly", "Matrix", "BigMatrix", "RealMatrix", "lti::RealMatrix", "DenseMatrix",
    "std::complex<double>",
}
FUNCTION = "std::function<double(double)>"


class Type:
    def __init__(self, module, space, kind, members):
        self.module, self.space, self.kind, self.members = module, space, kind, members


# `using a::B;` in an exported namespace: the qualified name it introduces -> (namespace, "a::B").
USINGS = {}


class Scope:
    """The types by qualified name, looked up as C++ does from inside a namespace."""

    def __init__(self, types, space):
        self.types, self.space = types, space

    def resolve(self, kind):
        parts = self.space.split("::")
        names = ("::".join([*parts[:n], kind]) for n in range(len(parts), -1, -1))
        for name in names:
            if name in self.types:
                return name
            if name in USINGS and USINGS[name][1] != kind:
                space, target = USINGS[name]
                return Scope(self.types, space).resolve(target)
        return None

    def __getitem__(self, name):
        return self.types[name]


def spaces(code):
    """(namespace, start, end) of each `export namespace` body."""
    for match in re.finditer(r"\bexport\s+namespace\s+([\w:]+)\s*\{", code):
        depth, end = 1, match.end()
        while depth and end < len(code):
            depth += {"{": 1, "}": -1}.get(code[end], 0)
            end += 1
        yield match[1], match.end(), end - 1


def statements(code, begin, end):
    """(start, stop, opener) of each statement at the top level, with the body range of a block."""
    depth, start, opened = 0, begin, None
    for i in range(begin, end):
        char = code[i]
        if char == "{":
            opened = i if depth == 0 else opened
            depth += 1
        elif char == "}":
            depth -= 1
            if depth == 0 and not re.search(r"[\w>]\s*$", code[start:opened]) or (
                depth == 0 and re.search(r"\b(class|struct|enum|namespace)\b|\)|->", code[start:opened])
            ):
                yield start, opened, (opened + 1, i)
                start = i + 1
        elif char == ";" and depth == 0:
            if code[start:i].strip():
                yield start, i, None
            start = i + 1


def fields_of(code, body):
    """The public data members of a struct, or None when it has something else to say."""
    names = []
    for start, stop, block in statements(code, *body):
        head = code[start:stop]
        if re.search(r"\b(private|protected)\s*:(?!:)", head):
            return None
        head = re.sub(r"\bpublic\s*:(?!:)", "", head)
        if block or re.search(r"\b(auto|using|static|friend|enum|struct|class|template|operator)\b", head):
            continue
        plain = re.sub(r"\{[^{}]*\}|=.*", "", head, flags=re.S)
        if "(" in re.sub(r"<[^;]*>", "", plain):
            continue
        member = re.search(r"[\s>&](\w+)\s*(?:\[\w*\]\s*)?$", plain)
        if member and " " in plain.strip():
            names.append(member[1])
    return names


def survey():
    """({qualified type name: Type}, [(module, namespace, name, parameters, result)])."""
    types, functions = {}, []
    for module, path in interfaces().items():
        if module in EXCLUDED or module.startswith(EXCLUDED_PREFIXES):
            continue
        text = path.read_text("utf-8")
        code = blank(text)
        for space, begin, end in spaces(code):
            for start, stop, block in statements(code, begin, end):
                head = code[start:stop]
                if using := re.fullmatch(r"\s*using\s+([\w:]+::(\w+))\s*", head):
                    USINGS[f"{space}::{using[2]}"] = space, using[1]
                    continue
                kind = re.search(r"\b(enum\s+class|class|struct)\s+(\w+)[^()=]*$", head)
                if block and kind and "template" not in head:
                    body = code[slice(*block)]
                    if kind[1].startswith("enum"):
                        members = re.findall(r"(\w+)\s*(?:=[^,]*)?(?:,|$)", body.strip().rstrip(","))
                        types[f"{space}::{kind[2]}"] = Type(module, space, "enum", members)
                    else:
                        members = fields_of(code, block) if kind[1] == "struct" else None
                        shown = re.search(r"\bauto\s+to_string\s*\((?:[^()]*=[^()]*)?\)\s*const", body)
                        what = "record" if members else "text" if shown else "opaque"
                        types[f"{space}::{kind[2]}"] = Type(module, space, what, members)
                    continue
                function = re.search(r"\bauto\s+(\w+)\s*\(", head)
                if not function or kind or "template" in head or "delete" in head or "using" in head:
                    continue
                signature = tidy(text[start:stop])
                parts = re.search(r"\bauto\s+\w+\s*\((.*)\)\s*(?:noexcept\s*)?->\s*(.+)$", signature)
                if parts:
                    functions.append((module, space, function[1], split_parameters(parts[1]), parts[2].strip()))
    return types, functions


def bare(parameter):
    """(type without const and &, has a default) of a parameter, or None when it is written to."""
    declared, _, default = parameter.partition("=")
    declared = re.sub(r"\s*\b\w+\s*$", "", declared.strip()) if re.search(r"[\s&>]\w+\s*$", declared) else declared
    if "&&" in declared or "*" in declared or ("&" in declared and not declared.startswith("const ")):
        return None, False
    return re.sub(r"^const\s+|\s*&$", "", declared.strip()).strip(), bool(default)


def wrapped(kind, names):
    return re.fullmatch(rf"std::({names})<(.*)>", kind)


def readable(kind, types, used, inner=False):
    """Whether a Value converts to this parameter type. Adds the named types to `used`.

    Within a list a view is refused: nothing would own what it refers to.
    """
    if kind in SCALARS or (not inner and kind in {"std::string_view", FUNCTION}):
        return True
    span = re.fullmatch(r"std::span<\s*const\s+(.*)>", kind)
    vector = wrapped(kind, "vector")
    if (span and not inner) or vector:
        return readable(span[1] if span else vector[2], types, used, True)
    found = types.resolve(kind)
    if found and types[found].kind == "enum":
        used.add(found)
        return True
    return False


def writable(kind, types, used, inner=False):
    """Whether this result type converts to a Value."""
    kind = re.sub(r"^const\s+|\s*&$", "", kind.strip()).strip()
    result = re.fullmatch(r"Result<(.*)>", kind)
    if result and not inner:
        return writable(result[1], types, used, True)
    if kind == "void":
        return False
    if kind in SCALARS or kind in {"std::string_view", "Scene", "graphics::Scene"}:
        return True
    one = wrapped(kind, "vector|optional")
    if one:
        return writable(one[2], types, used, True)
    many = wrapped(kind, "pair|tuple")
    if many:
        return all(writable(item, types, used, True) for item in split_parameters(many[2]))
    array = wrapped(kind, "array")
    if array:
        return writable(split_parameters(array[2])[0], types, used, True)
    found = types.resolve(kind)
    if found and types[found].kind in {"enum", "record", "text"}:
        used.add(found)
        return True
    return False


FIELDS = {}  # record -> the types of its fields, as written


def member_types(name, types, cache={}):
    """The types named by the fields of a record, or None when a field cannot be written."""
    if name in cache:
        return cache[name]
    cache[name] = set()  # a recursive struct ends here
    found = types[name]
    path = interfaces()[found.module]
    code = blank(path.read_text("utf-8"))
    body = re.search(rf"\bstruct\s+{name.rsplit('::', 1)[-1]}\b[^;{{]*\{{", code)
    used, scope = set(), Scope(types, name.rsplit("::", 1)[0])
    end, depth = body.end(), 1
    while depth:
        depth += {"{": 1, "}": -1}.get(code[end], 0)
        end += 1
    for start, stop, _ in statements(code, body.end(), end - 1):
        plain = re.sub(r"\{[^{}]*\}|=.*", "", code[start:stop], flags=re.S).strip()
        declared = re.match(rf"(.*[\s>&])({'|'.join(found.members)})$", plain, re.S)
        if declared and not writable(tidy(declared[1]), scope, used, True):
            cache[name] = None
            return None
        if declared:
            FIELDS.setdefault(name, []).append(declared[1])
    for other in list(used):
        if types[other].kind == "record":
            more = member_types(other, types)
            if more is None or other == name:
                cache[name] = None
                return None
            used |= more
    cache[name] = used
    return used


def plan():
    """({module: [(namespace, name, [types])]}, {module: used types}, {module: [result]}, types, [unbound])."""
    types, functions = survey()
    bound, needs, results, unbound = {}, {}, {}, []
    for module, space, name, parameters, result in functions:
        used, scope = set(), Scope(types, space)
        kinds = [bare(p) for p in parameters]
        bad = [p for p, (kind, _) in zip(parameters, kinds) if kind is None or not readable(kind, scope, used)]
        if bad:
            unbound.append((module, name, "parameter: " + "; ".join(bad)))
            continue
        if not writable(result, scope, used):
            unbound.append((module, name, "result: " + result))
            continue
        extra = [member_types(t, types) for t in used if types[t].kind == "record"]
        if None in extra:
            unbound.append((module, name, "a field of the result: " + result))
            continue
        needs.setdefault(module, set()).update(used, *extra)
        results.setdefault(module, []).append(result)
        required = sum(not default for _, default in kinds)
        for count in range(len(kinds), required - 1, -1):
            bound.setdefault(module, []).append((space, name, [kind for kind, _ in kinds[:count]]))
    return bound, needs, results, types, unbound


def conversion(name, found):
    kind = name
    if found.kind == "enum":
        table = ", ".join(f'{{"{m}", {kind}::{m}}}' for m in found.members)
        lines = [
            f"    static constexpr std::string_view name = \"one of {', '.join(found.members)}, as text\";",
            f"    static constexpr auto table = std::to_array<std::pair<std::string_view, {kind}>>({{{table}}});",
            f"    static inline auto from(const Value& v) -> std::optional<{kind}> {{ return enumerator_from(v, table); }}",
            f"    static inline auto to({kind} x) -> Value {{ return enumerator_to(x, table); }}",
        ]
    elif found.kind == "record":
        items = ", ".join(
            f'Field{{"{m}", Conversion<std::remove_cvref_t<decltype(x.{m})>>::to(x.{m})}}' for m in found.members
        )
        lines = [f"    static inline auto to(const {kind}& x) -> Value {{ return Value{{Record{{{items}}}}}; }}"]
    else:
        lines = [f"    static inline auto to(const {kind}& x) -> Value {{ return Value{{x.to_string()}}; }}"]
    return ["template <>", f"struct Conversion<{kind}> {{", *lines, "};"]


def ordered(names, types):
    """Records after the types of their fields."""
    out = []

    def visit(name):
        if name not in out:
            for other in sorted(member_types(name, types) or ()) if types[name].kind == "record" else ():
                visit(other)
            out.append(name)

    for name in sorted(names):
        visit(name)
    return out


HEAD = ["// Generated by scripts/bindings.py from the module interfaces. Do not edit.", "// @author Olumuyiwa Oluwasanmi", ""]
# The module of each type that a parameter or a result can name; nimblecas.library.<module> converts it.
HOMES = {
    "BigInt": "bigint", "Rational": "ratpoly.rational", "BigRational": "bigrational", "Expr": "symbolic", "RationalPoly": "ratpoly",
    "BigRationalPoly": "bigratpoly", "Matrix": "matrix", "BigMatrix": "bigmatrix",
    "RealMatrix": "dense_matrix", "DenseMatrix": "dense_matrix", "Scene": "graphics",
}
CONVERTED_WITH = {"bigint": "bigrational", "ratpoly.rational": "rational"}  # an integer is an exact number


def homes(kinds):
    """The modules of the exact, symbolic and graphic types that these types name."""
    return sorted({HOMES[word] for kind in kinds for word in re.findall(r"\w+", kind) if word in HOMES})


def plain(module):
    """The name of a module within an identifier."""
    return module.replace(".", "_")


def render():
    """{file name: text}."""
    bound, needs, results, types, _ = plan()
    files = {}
    for module, functions in bound.items():
        named = homes(kind for _, _, kinds in functions for kind in kinds)
        written = [*results[module], *(field for t in needs[module] for field in FIELDS.get(t, ()))]
        converted = sorted({CONVERTED_WITH.get(m, m) for m in [*named, *homes(written)]})
        imports = dict.fromkeys([*named, "library", *(f"library.{m}" for m in converted), module,
                                 *sorted(types[t].module for t in needs[module])])
        lines = [*HEAD, "module nimblecas.standard_library;", "", "import std;"]
        lines += [f"import nimblecas.{name};" for name in imports]
        lines += ["", "namespace nimblecas {"]
        for name in ordered(needs[module], types):
            lines += conversion(name, types[name])
        lines += ["}  // namespace nimblecas"]
        calls = []
        for number, space in enumerate(dict.fromkeys(f[0] for f in functions)):
            hook = f"bind_{plain(module)}_{number}"
            calls.append(f"    {space}::{hook}(library);")
            lines += [f"namespace {space} {{", f"static auto {hook}(nimblecas::Library& library) -> void {{"]
            for _, name, kinds in (f for f in functions if f[0] == space):
                declared = ", ".join(f"const {kind}& a{i}" for i, kind in enumerate(kinds))
                given = ", ".join(f"a{i}" for i in range(len(kinds)))
                lines.append(f'    library.add("{whole(module)}", "{name}", []({declared}) {{ return {name}({given}); }});')
            lines += ["}", f"}}  // namespace {space}"]
        lines += ["namespace nimblecas {", f"auto bind_{plain(module)}(Library& library) -> void {{", *calls, "}"]
        files[f"bind_{plain(module)}.cpp"] = "\n".join([*lines, "}  // namespace nimblecas", ""])
    names = sorted(bound)
    files["bindings.cpp"] = "\n".join([
        *HEAD, "module nimblecas.standard_library;", "", "import std;", "import nimblecas.library;", "",
        "namespace nimblecas {", *(f"auto bind_{plain(m)}(Library& library) -> void;" for m in names),
        "auto bind_all(Library& library) -> void {", *(f"    bind_{plain(m)}(library);" for m in names), "}",
        "}  // namespace nimblecas", ""])
    linked = sorted({whole(m) for m in [*names, *(types[t].module for used in needs.values() for t in used)]})
    files["sources.cmake"] = "\n".join([
        "# Generated by scripts/bindings.py. Do not edit.", "set(NIMBLECAS_BINDING_SOURCES",
        *(f"  src/standard_library/{f}" for f in sorted(files)), ")", "set(NIMBLECAS_BINDING_LIBRARIES",
        *(f"  nimblecas_{m}" for m in linked), ")", ""])
    return files


def main(arguments):
    if arguments == ["missing"]:
        for module, name, reason in plan()[4]:
            print(f"{module}.{name}: {reason}")
        return 0
    if arguments not in (["write"], ["check"]):
        print(__doc__)
        return 2
    files = render()
    present = {p.name: p for pattern in ("bind*.cpp", "sources.cmake") for p in OUT.glob(pattern)}
    if arguments == ["check"]:
        same = present.keys() == files.keys() and all(present[f].read_text("utf-8") == files[f] for f in files)
        if not same:
            print("src/standard_library is out of date: run python scripts/bindings.py write")
        return 0 if same else 1
    OUT.mkdir(parents=True, exist_ok=True)
    for name in present.keys() - files.keys():
        present[name].unlink()
    for name, text in files.items():
        if name not in present or present[name].read_text("utf-8") != text:
            (OUT / name).write_text(text, "utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
