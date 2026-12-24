#!/usr/bin/env python3
"""Generate the bindings of nimblecas.standard_library: every function that text can call.

@author Olumuyiwa Oluwasanmi

    python scripts/bindings.py write     # write src/standard_library/bind_*.cpp, bindings.cpp, sources.cmake
    python scripts/bindings.py check     # the gate, run by ctest: those files are up to date
    python scripts/bindings.py missing   # the functions that are not bound, and why

A free function is bound when each parameter type can be read from a Value and the result can be
made into one. An enumeration is read and written by the names of its values. A result that is a
struct with public data becomes a record of its fields; a class with to_string() becomes text.

A struct is read from a record or a list when it is in READ, or in a module of FIGURES; the types of
HAND are converted by the modules named there, which a binding imports when it names such a type. The functions of FIGURES take every parameter
with a default by its name, and the members of a struct of options (one with the default {}) by theirs.
The member functions of BUILDERS that add a layer become functions that give a figure.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from catalog import blank, tidy  # noqa: E402
from fuzz_tests import EXEMPT, ROOT, interfaces, split_parameters, whole  # noqa: E402

OUT = ROOT / "src" / "standard_library"
# Modules that act outside the program, start threads or devices, or are this machinery itself.
READERS = {f"{area}_arguments" for area in (
    "function", "color", "chart", "space", "graph", "unit", "system", "date", "tensor", "root", "solid", "link")}
EXCLUDED = EXEMPT | READERS | {
    "cache", "catalog", "core", "csp_compile", "execdoc", "gpu", "jit", "library", "logic_compile",
    "logic_index", "marketdata", "mcp", "memo", "memo_dist", "memo_postgres", "parallel", "plugin", "sat_compile",
    "standard_library", "wasm",
}
TYPES_ONLY = {"graphics"}  # of which no function is bound
FIGURES = {"animation", "plot", "charts", "field_plots", "space_plot", "diagram", "draw", "control_plots", "knot_diagrams", "phase_diagrams", "model_diagrams"}
# Classes with a render() and member functions that return the object: class -> the struct of options of the page.
BUILDERS = {"nimblecas::plot::Plot": "nimblecas::plot::Options", "nimblecas::space_plot::Plot3": "nimblecas::space_plot::Options3"}
# Structs of other modules that text may give. Their functions check what they are given.
READ = {f"nimblecas::{name}" for name in (
    "graphics::Point", "graphics::Rect", "graphics::Style", "graphics::Timing", "PlotOptions", "pricing::OptionSpec", "futures::FuturesSpec", "futures::FuturesLeg", "lti::StateSpace",
    "lti::ZeroPoleGain", "ClusterMerge", "Metric", "geometry::PlanePoint", "geometry::SpacePoint", "geometry::PlaneLine",
    "geometry::PlaneCircle", "geometry::SpacePlane", "geometry::SpaceLine")}
EXCLUDED_PREFIXES = ("library.", "standard_library.", "port.", "taskdag", "plugin")
SCENES = {"Scene", "graphics::Scene", "Animation", "graphics::Animation"}
# Functions whose result is a file of bytes, which is no text.
BINARY = {"animation.to_apng"}
SCALARS = {
    "bool", "double", "int", "unsigned", "std::int64_t", "std::uint64_t", "std::int32_t", "std::uint32_t",
    "std::size_t", "std::string", "BigInt", "Rational", "BigRational", "Expr", "RationalPoly",
    "BigRationalPoly", "Matrix", "BigMatrix", "RealMatrix", "lti::RealMatrix", "DenseMatrix", "ZMatrix",
    "std::complex<double>",
}
FUNCTION = "std::function<double(double)>"
# The module that converts each type which needs code of its own.
HAND = {f"nimblecas::{name}": reader for name, reader in {
    "graphics::Color": "color_arguments", "charts::Interval": "chart_arguments", "Graph": "graph_arguments",
    "units::Quantity": "unit_arguments", "units::Unit": "unit_arguments",
    "lti::TransferFunction": "system_arguments", "finance::Date": "date_arguments",
    "Tensor": "tensor_arguments", "RootSum": "root_arguments", "geometry::Polyhedron": "solid_arguments", "topology::Link": "link_arguments"}.items()}
# These functions only for figures: their arguments have names there.
FIGURE_FUNCTIONS = {f"std::function<{kind}>": reader for kind, reader in {
    "double(double, double)": "function_arguments", "std::complex<double>(std::complex<double>)": "function_arguments",
    "std::complex<double>(double)": "function_arguments", "bool(double, double)": "function_arguments",
    "bool(std::complex<double>)": "function_arguments", "double(Vec3)": "space_arguments", "Vec3(Vec3)": "space_arguments",
    "Vec3(double)": "space_arguments", "Vec3(double, double)": "space_arguments", "bool(Vec3)": "space_arguments"}.items()}
HAND |= {FUNCTION: "function_arguments"} | FIGURE_FUNCTIONS


class Type:
    def __init__(self, module, space, kind, members):
        self.module, self.space, self.kind, self.members = module, space, kind, members


# `using a::B;` in an exported namespace: the qualified name it introduces -> (namespace, "a::B").
USINGS = {}
# `using X = ...;` there: the qualified name -> (namespace, the type it stands for, module).
ALIASES = {}


class Scope:
    """The types by qualified name, looked up as C++ does from inside a namespace."""

    def __init__(self, types, space):
        self.types, self.space = types, space

    def alias(self, kind):
        """The (scope, type) that a name stands for, or None."""
        parts = self.space.split("::")
        for n in range(len(parts), -1, -1):
            name = "::".join([*parts[:n], kind])
            if name in self.types:
                return None
            if name in ALIASES:
                space, target, module = ALIASES[name]
                return Scope(self.types, space), target, module
            if name in USINGS and USINGS[name][1] != kind:
                space, target = USINGS[name]
                return Scope(self.types, space).alias(target)
        return None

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
    """(start, stop, opener) of each statement at the top level, with the body range of a block.

    Braces between parentheses are the default of a parameter, and no block.
    """
    depth, start, opened, round_ = 0, begin, None, 0
    for i in range(begin, end):
        char = code[i]
        if depth == 0 and char in "()":
            round_ += 1 if char == "(" else -1
        elif round_ > 0:
            continue
        elif char == "{":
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
        names += [name for name, _, _ in declared_members(head)]
    return names


def declared_members(head):
    """[(name, type, whether it has a default)] of one declaration, which can declare several."""
    parts = split_parameters(re.sub(r"=[^,]*$", "=", head.strip()) if "," not in head else head)
    out, kind = [], ""
    for i, part in enumerate(parts):
        plain = re.sub(r"\{.*\}|=.*", "", part, flags=re.S).strip()
        if "(" in re.sub(r"<.*>", "", plain, flags=re.S):
            return []
        member = re.search(r"^(.*[\s>&])?(\w+)\s*(\[\w*\])?$", plain, re.S)
        if not member or (i == 0 and not (member[1] or "").strip()):
            return []
        kind = tidy(member[1]).strip() if i == 0 else kind
        out.append((member[2], kind, bool(re.search(r"[{=]", part))))
    return out


def survey():
    """({qualified type name: Type}, [(module, namespace, name, parameters, result)])."""
    types = {kind: Type(reader, "", "function", None) for kind, reader in HAND.items() if kind.startswith("std::")}
    functions, layers = [], []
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
                if alias := re.fullmatch(r"\s*using\s+(\w+)\s*=\s*(.+?)\s*", head, re.S):
                    ALIASES[f"{space}::{alias[1]}"] = space, tidy(alias[2]), module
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
                        if f"{space}::{kind[2]}" in BUILDERS:
                            layers += layers_of(module, space, kind[2], text, code, block)
                    continue
                if module in TYPES_ONLY:
                    continue
                function = re.search(r"\bauto\s+(\w+)\s*\(", head)
                if not function or kind or "template" in head or "delete" in head or "using" in head:
                    continue
                signature = tidy(text[start:stop])
                parts = re.search(r"\bauto\s+\w+\s*\((.*)\)\s*(?:noexcept\s*)?->\s*(.+)$", signature)
                if parts:
                    functions.append((module, space, function[1], split_parameters(parts[1]), parts[2].strip()))
    return types, functions + layers


def layers_of(module, space, name, text, code, block):
    """The member functions that return the object: as functions with the class as their result."""
    out = []
    for start, stop, _ in statements(code, *block):
        signature = tidy(re.sub(r"\b(public|private)\s*:(?!:)", "", text[start:stop]))
        parts = re.search(rf"\bauto\s+(\w+)\s*\((.*)\)\s*->\s*{name}\s*&$", signature)
        if re.search(r"\bprivate\s*:(?!:)", code[start:stop]):
            break
        if parts:
            out.append((module, space, f"{name}::{parts[1]}", split_parameters(parts[2]), name))
    return out


def default_of(parameter):
    """The text of the default of a parameter, or None."""
    declared, sign, default = parameter.partition("=")
    return default.strip() if sign else None


def name_of(parameter):
    return re.search(r"(\w+)\s*$", parameter.partition("=")[0].strip())[1]


def bare(parameter):
    """(type without const and &, has a default) of a parameter, or None when it is written to."""
    declared, _, default = parameter.partition("=")
    declared = re.sub(r"\s*\b\w+\s*$", "", declared.strip()) if re.search(r"[\s&>]\w+\s*$", declared) else declared
    if "&&" in declared or "*" in declared or ("&" in declared and not declared.startswith("const ")):
        return None, False
    return re.sub(r"^const\s+|\s*&$", "", declared.strip()).strip(), bool(default)


def wrapped(kind, names):
    return re.fullmatch(rf"std::({names})<(.*)>", kind)


def readable(kind, types, used, inner=False, figure=False):
    """Whether a Value converts to this parameter type. Adds the named types to `used`, also those of HAND.

    Within a list a view is refused: nothing would own what it refers to.
    """
    if alias := kind not in SCALARS and types.alias(kind):  # RealMatrix is an alias, and has a conversion
        return readable(alias[1], alias[0], used, inner, figure)
    if types.types.get(kind) and types[kind].kind == "function":
        if not (kind in FIGURE_FUNCTIONS and figure or kind == FUNCTION and not inner):
            return False
        used.add(kind)
        return True
    if kind in SCALARS or (not inner and kind == "std::string_view") or (figure and kind in {*SCENES, "Value"}):
        return True
    span = re.fullmatch(r"std::span<\s*const\s+(.*)>", kind)
    vector = wrapped(kind, "vector")
    if (span and not inner) or vector:
        return readable(span[1] if span else vector[2], types, used, True, figure)
    many = wrapped(kind, "optional|pair|variant|map|array")
    if many:
        items = split_parameters(many[2])
        if many[1] == "map" and items[0] != "std::string":
            return False
        items = items[1:] if many[1] == "map" else items[:1] if many[1] == "array" else items
        return all(readable(item, types, used, True, figure) for item in items)
    found = types.resolve(kind)
    if not found:
        return False
    if types[found].kind == "enum":
        used.add(found)
        return True
    if found in HAND:
        used.add(found)
        return True
    if (found in READ or types[found].module in FIGURES) and types[found].kind == "record" and found not in BUILDERS:
        return read_record(found, types, used)
    return False


READING = {}  # {record: the types its members need, or None}


def read_record(name, types, used):
    if name not in READING:
        READING[name] = set()  # a recursive struct ends here
        needs, scope = set(), Scope(types.types, types[name].space)
        figure = types[name].module in FIGURES
        if not all(readable(kind, scope, needs, True, figure) for _, kind, _ in members_of(name, types)):
            READING[name] = None
        else:
            READING[name] = needs
    if READING[name] is None:
        return False
    used |= {name, *READING[name]}
    READ_USED.add(name)
    return True


READ_USED = set()  # the records that some function takes


def writable(kind, types, used, inner=False):
    """Whether this result type converts to a Value."""
    kind = re.sub(r"^const\s+|\s*&$", "", kind.strip()).strip()
    result = re.fullmatch(r"Result<(.*)>", kind)
    if result and not inner:
        return writable(result[1], types, used, True)
    if alias := kind not in SCALARS and types.alias(kind):
        return writable(alias[1], alias[0], used, inner)
    if kind == "void":
        return False
    if kind in SCALARS or kind in {"std::string_view", *SCENES}:
        return True
    one = wrapped(kind, "vector|optional")
    if one:
        return writable(one[2], types, used, True)
    many = wrapped(kind, "pair|tuple|variant")
    if many:
        return all(writable(item, types, used, True) for item in split_parameters(many[2]))
    array = wrapped(kind, "array")
    if array:
        return writable(split_parameters(array[2])[0], types, used, True)
    found = types.resolve(kind)
    if found in HAND and types[found].kind != "function":
        used.add(found)
        return True
    if found and types[found].kind in {"enum", "record", "text"}:
        used.add(found)
        return True
    return False


def members_of(name, types, cache={}):
    """[(name, type, whether it has a default)] of the public data of a record."""
    if name in cache:
        return cache[name]
    found = types[name]
    path = interfaces()[found.module]
    code = blank(path.read_text("utf-8"))
    body = re.search(rf"\bstruct\s+{name.rsplit('::', 1)[-1]}\b[^;{{]*\{{", code)
    end, depth = body.end(), 1
    while depth:
        depth += {"{": 1, "}": -1}.get(code[end], 0)
        end += 1
    out = []
    for start, stop, block in statements(code, body.end(), end - 1):
        head = re.sub(r"\bpublic\s*:(?!:)", "", code[start:stop])
        if not block and not re.search(r"\b(auto|using|static|friend|enum|struct|class|template|operator)\b", head):
            out += [member for member in declared_members(head) if member[0] in found.members]
    cache[name] = out
    return out


def member_types(name, types, cache={}):
    """The types named by the fields of a record, or None when a field cannot be written."""
    if name in cache:
        return cache[name]
    cache[name] = set()  # a recursive struct ends here
    used, scope = set(), Scope(types, name.rsplit("::", 1)[0])
    for _, kind, _ in members_of(name, types):
        if not writable(kind, scope, used, True):
            cache[name] = None
            return None
    for other in used - HAND.keys():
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
    # What a file can see besides its module: the types that many bindings name.
    seen = {"core", "library", "graphics", *HOMES.values(), *(types[t].module for t in HAND)}
    owners = {}  # of each name: a call without the defaults can be ambiguous with a function of an outer namespace
    for module, space, name, parameters, _ in functions:
        kinds = [bare(p) for p in parameters]
        owners.setdefault(name, []).append((module, space, [kind for kind, _ in kinds], sum(not default for _, default in kinds)))
    for module, space, name, parameters, result in functions:
        if f"{module}.{name}" in BINARY:
            unbound.append((module, name, "result: a file of bytes"))
            continue
        used, scope = set(), Scope(types, space)
        kinds = [bare(p) for p in parameters]
        figure = module in FIGURES
        bad = [p for p, (kind, _) in zip(parameters, kinds) if kind is None or not readable(kind, scope, used, False, figure)]
        if bad:
            unbound.append((module, name, "parameter: " + "; ".join(bad)))
            continue
        if "::" in name:
            if not read_record(BUILDERS[f"{space}::{result}"], scope, used):
                sys.exit(f"the options of {result} cannot be read")
            needs.setdefault(module, set()).update(used)
            bound.setdefault(module, []).append((space, name, parameters))
            continue
        written = set()
        if not writable(result, scope, written):
            unbound.append((module, name, "result: " + result))
            continue
        extra = [member_types(t, types) for t in written - HAND.keys() if types[t].kind == "record"]
        used |= written
        if None in extra:
            unbound.append((module, name, "a field of the result: " + result))
            continue
        needs.setdefault(module, set()).update(used, *extra)
        results.setdefault(module, []).append(result)
        if figure:
            bound.setdefault(module, []).append((space, name, parameters))
            continue
        required = sum(not default for _, default in kinds)
        for count in range(len(kinds), required - 1, -1):
            given = [kind for kind, _ in kinds[:count]]
            if count < len(kinds) and any(other != module and other in seen and space.startswith(outer) and given == all_kinds[:count] and least <= count <= len(all_kinds)
                                          for other, outer, all_kinds, least in owners[name]):
                continue
            bound.setdefault(module, []).append((space, name, [kind for kind, _ in kinds[:count]]))
    return bound, needs, results, types, unbound


def conversion(name, found, types):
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
        lines = []
        if name in READ_USED:
            members = members_of(name, types)
            free = re.compile(r"(std::(string|vector|optional|function|map|variant)\b|Field\b|Slice\b|\w*(Function|Field\d?|Scalar3)$)")
            scope = Scope(types, found.space)

            def needed(kind_, default):
                inner = scope.resolve(kind_)
                nested = inner and types[inner].kind == "record" and inner not in HAND
                plain = nested and any(k != "double" for _, k, _ in members_of(inner, types))  # options in options; a point is needed
                return not (default or free.match(kind_) or plain)

            visits = " ".join(f'f("{m}", x.{m}, {"true" if needed(kind_, default) else "false"});' for m, kind_, default in members)
            names = ", ".join(f'"{m}"' for m, _, _ in members)
            flat = "true" if all(kind_ == "double" for _, kind_, _ in members) else "false"
            lines += [
                f"    static constexpr std::string_view name = \"a record of {', '.join(m for m, _, _ in members)}\";",
                f"    static constexpr auto members = std::to_array<std::string_view>({{{names}}});",
                f"    static constexpr bool flat = {flat};",
                f"    static inline auto visit(auto& x, auto& f) -> void {{ {visits} }}",
                f"    static inline auto from(const Value& v) -> std::optional<{kind}> {{ return read_struct<{kind}>(v); }}",
            ]
        if member_types(name, types) is not None:
            items = ", ".join(
                f'Field{{"{m}", Conversion<std::remove_cvref_t<decltype(x.{m})>>::to(x.{m})}}' for m in found.members
            )
            lines.append(f"    static inline auto to(const {kind}& x) -> Value {{ return Value{{Record{{{items}}}}}; }}")
    else:
        lines = [f"    static inline auto to(const {kind}& x) -> Value {{ return Value{{x.to_string()}}; }}"]
    return ["template <>", f"struct Conversion<{kind}> {{", *lines, "};"]


def ordered(names, types):
    """Records after the types of their fields."""
    out, seen = [], set()

    def visit(name):
        if name not in out:
            seen.add(name)
            inner = set()
            if types[name].kind == "record":
                inner = (member_types(name, types) or set()) | (READING.get(name) or set() if name in READ_USED else set())
            for other in sorted(inner - HAND.keys()):
                if other not in seen:
                    visit(other)
            out.append(name)

    for name in sorted(names - HAND.keys()):
        visit(name)
    return out


HEAD = ["// Generated by scripts/bindings.py from the module interfaces. Do not edit.", "// @author Olumuyiwa Oluwasanmi", ""]
# The module of each type that a parameter or a result can name; nimblecas.library.<module> converts it.
HOMES = {
    "BigInt": "bigint", "Rational": "ratpoly.rational", "BigRational": "bigrational", "Expr": "symbolic", "RationalPoly": "ratpoly",
    "BigRationalPoly": "bigratpoly", "Matrix": "matrix", "BigMatrix": "bigmatrix",
    "RealMatrix": "dense_matrix", "DenseMatrix": "dense_matrix", "ZMatrix": "dense_matrix", "Scene": "graphics", "Animation": "graphics",
}
CONVERTED_WITH = {"bigint": "bigrational", "ratpoly.rational": "rational"}  # an integer is an exact number


def homes(kinds):
    """The modules of the exact, symbolic and graphic types that these types name, themselves or through an alias."""
    behind = {}
    for name, (_, target, _) in ALIASES.items():
        behind.setdefault(name.rsplit("::", 1)[-1], []).append(target)
    left, seen = list(kinds), set()
    while left:
        for word in set(re.findall(r"\w+", left.pop())) - seen:
            seen.add(word)
            left += behind.get(word, []) if word not in HOMES else []
    return sorted({HOMES[word] for word in seen & HOMES.keys()})


def braced(kind, default):
    """A value of the type that owns the parameter, from the text of its default."""
    return f"nimblecas::OwnerOf<{kind}>{default if default.startswith('{') else '{' + default + '}'}"


def reading(parameters, scope):
    """(lines that read the arguments, lines that describe the options, how many are needed); the last options first."""
    kinds = [bare(p)[0] for p in parameters]
    defaults = [default_of(p) for p in parameters]
    needed = sum(d is None for d in defaults)
    options = [d == "{}" and (scope.resolve(k) or "") in READ_USED and types_kind(scope, k) == "record" for k, d in zip(kinds, defaults)]
    lines, shown = {}, []
    for i, (kind, default, spread) in enumerate(zip(kinds, defaults, options)):
        if spread:
            lines[i] = f"const auto a{i} = in.spread<{kind}>({i});"
            shown.append(f"nimblecas::describe_members<{kind}>(out);")
        elif default is None:
            otherwise = ", nimblecas::Expr::integer(0)" if kind == "Expr" else ""  # which has no default constructor
            lines[i] = f"const auto a{i} = in.take<nimblecas::OwnerOf<{kind}>>({i}{otherwise});"
        else:
            lines[i] = f"const auto a{i} = in.take<nimblecas::OwnerOf<{kind}>>({i}, {braced(kind, default)});"
            shown.append(f'nimblecas::describe_option<nimblecas::OwnerOf<{kind}>>(out, "{name_of(parameters[i])}");')
    last = [i for i, spread in enumerate(options) if spread][-1:]
    return [lines[i] for i in [*last, *(i for i in lines if i not in last)]], shown, needed


def types_kind(scope, kind):
    return scope[scope.resolve(kind)].kind


def figure_call(module, space, name, parameters, types):
    """The registration of a function or of a layer whose arguments can be given by name."""
    scope = Scope(types, space)
    lines, shown, needed = reading(parameters, scope)
    names = ", ".join(f'"{name_of(p)}"' for p in parameters)
    kinds = ", ".join(f"nimblecas::Conversion<nimblecas::OwnerOf<{bare(p)[0]}>>::name" for p in parameters[:needed])
    given = ", ".join(f"a{i}" for i in range(len(parameters)))
    describe = "[] { std::vector<std::string> out; " + " ".join(shown)
    if "::" in name:
        builder, method = name.split("::")
        page = BUILDERS[f"{space}::{builder}"]
        return [
            f'    nimblecas::add_layer<{builder}, {page}>(library, "{module}", "{builder}", "{method}",',
            f"        {{.parameters = {{{names}}}, .needed = {needed}, .add = []({builder}& builder, nimblecas::CallReader& in) {{",
            *(f"            {line}" for line in lines),
            f"            if (!in.problem()) {{ builder.{method}({given}); }}",
            f"        }}}}, {{{kinds}}}, {describe} nimblecas::describe_members<{page}>(out); return out; }}());",
        ]
    return [
        f'    library.add(nimblecas::LibraryFunction{{.module_name = "{module}", .name = "{name}", .parameters = {{{kinds}}},',
        "        .invoke = [](std::span<const nimblecas::Value> given) -> nimblecas::CallResult<nimblecas::Value> {",
        f"            static constexpr std::array<std::string_view, {len(parameters)}> names{{{names}}};",
        f"            nimblecas::CallReader in(given, names, {needed});",
        *(f"            {line}" for line in lines),
        "            if (auto bad = in.problem()) { return std::unexpected(*std::move(bad)); }",
        f"            return nimblecas::to_result({name}({given}));",
        f"        }}, .options = {describe} return out; }}()}});",
    ]



def aliased(functions, types):
    """The modules of the aliases that the parameters are spelled with."""
    out = set()
    for space, _, kinds in functions:
        for word in re.findall(r"[\w:]+", " ".join(kinds)):
            if found := Scope(types, space).alias(word):
                out.add(found[2])
    return sorted(out)


def plain(module):
    """The name of a module within an identifier."""
    return module.replace(".", "_")


def render():
    """{file name: text}."""
    bound, needs, results, types, _ = plan()
    for used in needs.values():  # a record that is read brings the types of its members
        used |= set().union(*(READING[t] or () for t in used & READ_USED))
    files = {}
    for module, functions in bound.items():
        named = homes(kind for _, _, kinds in functions for kind in kinds)
        written = [*results.get(module, ()), *(kind for t in needs[module] if types[t].kind == "record" for _, kind, _ in members_of(t, types))]
        converted = sorted({CONVERTED_WITH.get(m, m) for m in [*named, *homes(written)]})
        readers = sorted({HAND[t] for t in needs[module] if t in HAND})
        imports = dict.fromkeys([*named, "library", *(f"library.{m}" for m in converted), module, *sorted(types[t].module for t in needs[module]), *aliased(functions, types), *readers])
        lines = ["", "namespace nimblecas {"]
        for name in ordered(needs[module], types):
            lines += conversion(name, types[name], types)
        lines += ["}  // namespace nimblecas"]
        calls = []
        for number, space in enumerate(dict.fromkeys(f[0] for f in functions)):
            hook = f"bind_{plain(module)}_{number}"
            calls.append(f"    {space}::{hook}(library);")
            lines += [f"namespace {space} {{", f"static auto {hook}(nimblecas::Library& library) -> void {{"]
            for _, name, kinds in (f for f in functions if f[0] == space):
                if module in FIGURES:
                    lines += figure_call(module, space, name, kinds, types)
                    continue
                declared = ", ".join(f"const {kind}& a{i}" for i, kind in enumerate(kinds))
                given = ", ".join(f"a{i}" for i in range(len(kinds)))
                lines.append(f'    library.add("{whole(module)}", "{name}", []({declared}) {{ return {name}({given}); }});')
            lines += ["}", f"}}  // namespace {space}"]
        lines += ["namespace nimblecas {", f"auto bind_{plain(module)}(Library& library) -> void {{", *calls, "}"]
        # The calls of figures also spell the types of defaults.
        spelled = [m for m in ("graphics", "plot", "space_plot") if module in FIGURES and re.search(rf"\b{m}::", "\n".join(lines))]
        layers = ["standard_library.figures"] if any("::" in name for _, name, _ in functions) else []
        imports |= dict.fromkeys([*spelled, *layers])
        lines = [*HEAD, "module nimblecas.standard_library;", "", "import std;", *(f"import nimblecas.{name};" for name in imports), *lines]
        files[f"bind_{plain(module)}.cpp"] = "\n".join([*lines, "}  // namespace nimblecas", ""])
    names = sorted(bound)
    files["bindings.cpp"] = "\n".join([
        *HEAD, "module nimblecas.standard_library;", "", "import std;", "import nimblecas.library;", "",
        "namespace nimblecas {", *(f"auto bind_{plain(m)}(Library& library) -> void;" for m in names),
        "auto bind_all(Library& library) -> void {", *(f"    bind_{plain(m)}(library);" for m in names), "}",
        "}  // namespace nimblecas", ""])
    linked = sorted({whole(m) for m in [*names, *READERS, *(types[t].module for used in needs.values() for t in used)]})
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
