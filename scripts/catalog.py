#!/usr/bin/env python3
"""Generate the catalogue of every exported function, for people and agents to search.

@author Olumuyiwa Oluwasanmi

    python scripts/catalog.py write    # write src/catalog/data.cpp
    python scripts/catalog.py check    # the gate, run by ctest: that file is up to date
    python scripts/catalog.py find <words>       # what answers a question in words
    python scripts/catalog.py questions [program]  # the known-answer test of the search; with a
                                       # program, that catalog_search gives the same answers
    python scripts/catalog.py features [<area or module>]
                                       # the areas; the features of one, with their functions
    python scripts/catalog.py similar "<name, declaration or description>"
                                       # before a function is written: what the library has already
    python scripts/catalog.py duplicates [--shrink]
                                       # the gate, run by ctest: no declaration is near one of another
                                       # module, except the pairs in config/catalog_known_pairs.txt,
                                       # which only gets shorter, and config/catalog_meant_pairs.txt

The source is the module interfaces: the declaration, and the comment directly above it. The summary
of a module comes from docs/Index.md. Nothing is written by hand, so nothing can go stale.
"""

import re
import subprocess
import sys
from functools import cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from catalog_features import feature_records  # noqa: E402
from catalog_index import WORDS, Index, index_records, places  # noqa: E402
from catalog_similar import KNOWN, NEAR, Similarity, compared, given, known_pairs, unexplained  # noqa: E402
from fuzz_tests import EXEMPT, ROOT, exported_regions, interfaces, strip  # noqa: E402

DATA = ROOT / "src" / "catalog" / "data.cpp"
INDEX = ROOT / "src" / "catalog" / "index.cpp"
QUESTIONS = ROOT / "tests" / "catalog_questions.txt"
ANSWERED = 0.95  # the least share of those questions that must be answered
# More questions on which both searches must agree: odd words, no words, and many.
ODD = ["", "the of", "a", "zqxjkv", "HTTPServer2x getXYZ_abC3", "nullspace of matricies", "Hôpital's rule", "interp", "x" * 300,
       "eigenvaule", "number theory", " ".join(["matrix of the root"] * 20), "covarience matrx estmation", "2f1", "SVD", "!?",
       "constellaiton", "Raditaion of a black body", "Triangleeasures", "intrepolation", "!".join("abcdefgh"), "a1b2 c3", "x86 AVX512 simd"]
TOKEN = r'//[^\n]*|/\*.*?\*/|R"(?P<mark>\w*)\((?:.|\n)*?\)(?P=mark)"|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])\''

TEMPLATE = re.compile(r"\btemplate\s*<(?:[^<>]|<(?:[^<>]|<[^<>]*>)*>)*>")


def blank(text):
    """The text with comments and literals replaced by spaces, every offset unchanged."""
    return re.sub(TOKEN, lambda m: re.sub(r"[^\n]", " ", m[0]), text, flags=re.S)


def regions(code):
    """(start, end) of the bodies of `export namespace`, and of single exported declarations."""
    for match in re.finditer(r"\bexport\s+namespace\s+[\w:]+\s*\{", code):
        depth, end = 1, len(code)
        for brace in re.compile(r"[{}]").finditer(code, match.end()):
            depth += 1 if brace[0] == "{" else -1
            if depth == 0:
                end = brace.start()
                break
        yield match.end(), end
    for match in re.finditer(r"\bexport\s+(?!namespace|module|import)[^;{]*[;{]", code):
        yield match.start() + len("export"), match.end()


def comment_above(text, start):
    """The // lines that end on the line before offset `start`, as one line of text."""
    lines = []
    for line in reversed(text[: text.rfind("\n", 0, start) + 1].split("\n")[:-1]):
        if not line.strip().startswith("//"):
            break
        lines.append(line.strip().lstrip("/").strip())
    lines = [line for line in reversed(lines) if not re.fullmatch(r"[-=*\s]*", line)]
    return " ".join(lines) if not lines or not re.match(r"-{2,} .* -{2,}$", lines[0]) else " ".join(lines[1:])


def tidy(text):
    """A declaration on one line, without comments and attributes."""
    text = " ".join(re.sub(r"//[^\n]*|\[\[nodiscard\]\]", "", text).split())
    return text.replace("( ", "(").replace(" )", ")")


def declarations(path):
    """(qualified name, signature, description, offset) of each exported function and class. A call
    operator has no name to search for."""
    text = path.read_text("utf-8")
    code = blank(text)
    for begin, finish in regions(code):
        depth, start, owner, public, value = 0, begin, None, True, 0
        for mark in re.compile(r"[{};]").finditer(code, begin, finish):
            i, char = mark.start(), mark[0]
            head = code[start:i]
            # The braces of a default argument, as in `(Options options = {})`, end no declaration.
            if value or (char == "{" and head.count("(") > head.count(")")):
                value += {"{": 1, "}": -1}.get(char, 0)
                continue
            first = start + len(head) - len(head.lstrip())
            if depth == 0 and char != "}":
                # The parameters of a template are no declarations of classes.
                plain = TEMPLATE.sub(lambda m: " " * len(m[0]), head)
                kind = re.search(r"\b(class|struct)\s+(?:alignas\([^)]*\)\s*)?(\w+)[^()=]*$", plain)
                owner = kind[2] if char == "{" and kind and "enum" not in head else None
                public = bool(kind) and kind[1] == "struct"
                if owner:
                    yield owner, tidy(head), comment_above(text, first), first
                function = re.search(r"\bauto\s+(?!operator\b)(\w+)\s*\(", head)
                if function and not owner and "using" not in head[: function.start()]:
                    yield function[1], tidy(text[first:i]), comment_above(text, first), first
            elif depth == 1 and owner:
                labels = list(re.finditer(r"\b(public|private|protected)\s*:(?!:)", head))
                if labels:
                    public = labels[-1][1] == "public"
                    rest = head[labels[-1].end() :]
                    first = i - len(rest.lstrip())
                member = re.search(r"\bauto\s+(?!operator\b)(\w+)\s*\(", code[first:i])
                if public and member and "friend" not in head and "delete" not in head:
                    yield f"{owner}::{member[1]}", tidy(text[first:i]), comment_above(text, first), first
            depth += {"{": 1, "}": -1}.get(char, 0)
            start = i + 1


def summaries():
    """Module name -> (reference page, summary), from the rows of docs/Index.md."""
    found = {}
    for line in (ROOT / "docs" / "Index.md").read_text("utf-8").splitlines():
        row = re.match(r"\|\s*`nimblecas\.([\w.]+)`\s*\|\s*(.*?)\s*\|\s*(.*?)\s*\|\s*$", line)
        if row:
            link = re.search(r"\(([^)]+\.md)\)", row[2])
            found.setdefault(row[1], (f"docs/{link[1]}" if link else "", row[3]))
    return found


def record(*fields):
    line = "\t".join(" ".join(field.split()) for field in fields)
    if ')text"' in line:
        raise SystemExit(f"the catalogue cannot hold its own delimiter: {line[:200]}")
    return line


OFFSETS = {}  # module name -> [(offset in the interface, name)] of its declarations, filled by modules


@cache
def modules():
    """Module name -> the lines of its record."""
    known = summaries()
    if missing := [n for n in interfaces() if n not in EXEMPT and n not in known]:
        raise SystemExit("no row in docs/Index.md: " + ", ".join(f"nimblecas.{n}" for n in missing))
    out = {}
    for name, path in interfaces().items():
        if name in EXEMPT:
            continue
        page, summary = known[name]
        seen = {}
        for *entry, offset in declarations(path):
            seen.setdefault(record(*entry), (offset, entry[0]))
        OFFSETS[name] = list(seen.values())
        out[name] = [record(name, page, summary), *seen]
    return out


# Declarations that do not exist, on which both must find the same like ones.
DECLARED = [
    "auto det(const Matrix& m) -> Result<Rational>; // the determinant", "matrix_determinant", "quick_sort_parallel",
    "auto edit_steps(std::string_view a, std::string_view b) -> std::size_t; // the Levenshtein distance of two strings",
    "template <class T> auto quick(std::span<const T> v, std::function<bool(const T&, const T&)> less = {}) -> std::vector<T>",
    "auto f() -> void", "class BigIntegerMatrix", "auto broken(", "a description in words", "",
    "[[nodiscard]] auto root_of(const std::function<double(double)>& f, double a, double b) -> std::expected<double, MathError>",
]


def table(name, comment, records):
    """A C++ function that returns the records, each a list of lines."""
    return "\n".join([
        *(f"// {line}" for line in comment.split("\n")),
        f"auto {name}() -> std::span<const std::string_view> {{",
        "    static constexpr auto records = std::to_array<std::string_view>({",
        *('R"text(' + "\n".join(lines) + ')text",' for lines in records),
        "    });",
        "    return records;",
        "}",
    ])


def unit(*functions):
    head = """// Generated by scripts/catalog.py. Do not edit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.catalog;

import std;

namespace nimblecas {
"""
    return "\n".join([head, "\n\n".join(functions), "", "}  // namespace nimblecas", ""])


def files():
    """Path -> the text of each generated file."""
    known = modules()
    lines = WORDS.read_text("utf-8").splitlines()
    words = [line for line in lines if line and not line.startswith("#")]
    records = index_records(known)
    index = [[name + head, *rest] for name, (head, *rest) in records.items()]
    texts = {name: path.read_text("utf-8") for name, path in interfaces().items() if name in known}
    features = feature_records(known, Index(known, records), OFFSETS, texts)
    return {
        DATA: unit(table("catalog_records", "A module per element: its name, page and summary, then a line for each"
                         " declaration.", known.values())),
        INDEX: unit(
            table("catalog_index_records", "A module per element: its name and noted declarations, then a word and its"
                  " postings on each line.\nThe form is explained in scripts/catalog_index.py.", index),
            table("catalog_feature_records", "A module per element: its name, area, tests and limits, then the title,"
                  " anchor and declarations of each\nfeature. scripts/catalog_features.py makes them.", features),
            'auto catalog_words() -> std::string_view {\n    return R"text(' + "\n".join(words) + ')text";\n}',
        ),
    }


# Declared by two modules before the check below existed (BL-032).
DUPLICATES = {"factorial", "binomial", "catalan", "fibonacci", "stirling_second"}


def duplicates():
    """Functions of namespace nimblecas that two modules declare with the same parameters, and types
    that two modules define. A program that links both does not build, or its linker takes the
    implicit members of one type for those of the other."""
    owners = {}
    for module, path in interfaces().items():
        text = strip(path.read_text("utf-8", errors="replace"))
        for region in re.finditer(r"\bexport\s+namespace\s+nimblecas\s*\{", text):
            body = exported_regions(text[region.start() :])[0]
            found = re.finditer(
                r"^(?:\[\[nodiscard\]\]\s*)?(?:inline\s+|constexpr\s+)*auto\s+(\w+)\s*"
                r"\(((?:[^()]|\([^()]*\))*)\)", body, re.M)  # fmt: skip
            for name, parameters in (match.groups() for match in found):
                types = (re.sub(r"\s*=.*", "", " ".join(p.split())) for p in parameters.split(","))
                key = name, ",".join(re.sub(r"(?<=[\w>&\]])\s+\w+$", "", t) for t in types)
                owners.setdefault(key, set()).add(module)
            for name in re.findall(r"^(?:struct|class|enum(?:\s+class)?)\s+(\w+)\b(?!\s*<)[^;{]*\{", body, re.M):
                owners.setdefault((name, None), set()).add(module)
    return [
        f"{name}{'' if types is None else f'({types})'} is declared by {' and '.join(sorted(found))}"
        for (name, types), found in sorted(owners.items(), key=str)
        if len(found) > 1 and name not in DUPLICATES
    ]


def questions():
    """[(question, the functions that answer it)] of tests/catalog_questions.txt."""
    lines = (line for line in QUESTIONS.read_text("utf-8").splitlines() if " = " in line and line[0] != "#")
    return [(asked, answers.split(", ")) for asked, _, answers in (line.rpartition(" = ") for line in lines)]


def features(asked):
    """Prints the areas with their modules, or the features of an area or a module."""
    known = modules()
    texts = {name: path.read_text("utf-8") for name, path in interfaces().items() if name in known}
    records = feature_records(known, Index(known, index_records(known)), OFFSETS, texts)
    if not asked:
        areas = {}
        for head, *_ in records:
            module, area = head.split("\t")[:2]
            areas.setdefault(area, []).append(module)
        print("\n".join(f"{area}: {', '.join(areas[area])}" for area in sorted(areas)))
        return 0
    found = False
    for head, *groups in records:
        module, area, tested, limited = head.split("\t")
        if asked not in (module, area.lower()):
            continue
        found = True
        _, page, summary = known[module][0].split("\t")
        print(f"{module}: {summary}\n    page: {page}\n    tests: {tested or 'none'}\n    limits: {limited or 'see the page'}")
        for title, anchor, marks in (group.split("\t") for group in groups):
            names = dict.fromkeys(known[module][place].split("\t")[0] for place in places(marks))
            free = [name for name in names if "::" not in name]
            print(f"  - {title or 'the module'} {anchor}\n      {', '.join(free or names)}")
    if not found:
        print(f"there is no area or module {asked}; without a name, features lists them")
    return 0 if found else 1


def similar(text):
    known = modules()
    everything = compared(known)
    asked = given(text, everything)
    near = Similarity(everything).near(asked, 0.45)[:8] if asked else []
    index = Index(known, index_records(known))
    words = f"{asked.name} {' '.join(re.findall(r'//+ ?(.*)', text))}" if asked else text
    found = [".".join(index.entries[n][:2]) for _, n in index.search(words, 8)]
    said = {".".join(entry[:2]): entry for entry in index.entries}
    listed = [(f"{score:.2f}", d.full) for score, d in near]
    names = {name for _, name in listed} | {asked.full if asked else ""}
    listed += [("    ", name) for name in found if name not in names][: 10 - len(listed)]
    for score, name in listed:
        _, _, signature, description = said[name]
        print(f"{score} {name}\n     {signature}" + (f"\n     {description[:300]}" if description else ""))
    if near and near[0][0] >= NEAR:
        print(f"\nThe first may do the same: from {NEAR} on the gate refuses a new declaration in another module.")
    return 0


def main(arguments):
    command, *rest = arguments or [""]
    if arguments == ["write"]:
        for path, text in files().items():
            path.write_text(text, "utf-8", newline="\n")
        return 0
    if arguments == ["check"]:
        old = [path.name for path, text in files().items() if not path.exists() or path.read_text("utf-8") != text]
        if old:
            print(f"{' and '.join(old)} in src/catalog: out of date, run python scripts/catalog.py write")
            return 1
        print("\n".join(repeated := duplicates()), end="")
        return 1 if repeated else 0
    if command == "duplicates" and rest in ([], ["--shrink"]):
        new, gone = unexplained(modules())
        if rest:
            head = [line for line in KNOWN.read_text("utf-8").splitlines() if line.startswith("#")]
            pairs = sorted(set(map(tuple, known_pairs())) - set(gone))
            KNOWN.write_text("\n".join([*head, "", *(" ".join(pair) for pair in pairs), ""]), "utf-8", newline="\n")
        for score, a, b in new:
            print(f"{a.full} is near {b.full} ({score:.2f})\n    {a.signature}\n    {b.signature}")
        if new:
            print("Use the function that exists, or enter the pair with its reason in config/catalog_meant_pairs.txt.")
        if gone and not rest:
            print(f"{len(gone)} known pairs are near no more: run python scripts/catalog.py duplicates --shrink")
        return 1 if new or (gone and not rest) else 0
    if command == "features":
        return features(" ".join(rest).lower())
    if command == "similar" and rest:
        return similar(" ".join(rest))
    if command in ("find", "questions"):
        known = modules()
        index = Index(known, index_records(known))
        name = lambda entry: ".".join(index.entries[entry][:2])  # noqa: E731
        if command == "find" and rest:
            for _, entry in index.search(" ".join(rest), 12):
                module, own, signature, description = index.entries[entry]
                print("\n    ".join(filter(None, [f"{module}.{own}", signature, description])))
            return 0
        if command == "questions":
            asked = questions()
            faults = {a for _, answers in asked for a in answers} - {name(n) for n in range(len(index.entries))}
            faults = [f"does not exist: {function}" for function in sorted(faults)]
            answered = 0
            for question, answers in asked:
                found = [name(entry) for _, entry in index.search(question, 5)]
                answered += bool(set(found) & set(answers))
                if not set(found) & set(answers):
                    print(f"no answer: {question}: {', '.join(found)}")
            print(f"{answered} of {len(asked)} questions answered")
            if answered < ANSWERED * len(asked):
                faults.append(f"less than {ANSWERED:.0%}")
            if rest:
                everything = compared(known)
                likeness = Similarity(everything)
                texts = [d.full for d in everything[::20]] + [d.signature for d in everything[7::20]] + DECLARED
                extra = [question for question, _ in asked] + ODD + [f"similar:{text}" for text in texts]
                run = subprocess.run(str(Path(rest[0]).resolve()), input="\n".join(extra), capture_output=True, text=True, encoding="utf-8")
                theirs = run.stdout.splitlines()
                ours = ["\t".join(name(entry) for _, entry in index.search(question, 5)) for question in extra[: -len(texts)]]
                near = (likeness.near(d, 0.45)[:5] if (d := given(text, everything)) else [] for text in texts)
                ours += ["\t".join(f"{d.full} {score:.3f}" for score, d in found) for found in near]
                faults += [f"{rest[0]} exits with {run.returncode}"] if run.returncode else []
                faults += [f"{rest[0]} answers {a!r} with {c} and not {b}" for a, b, c in zip(extra, ours, theirs) if b != c]
                faults += ["it does not answer all"] if len(ours) != len(theirs) else []
            print("\n".join(faults), end="")
            return 1 if faults else 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")  # a Windows console may use a code page
    sys.exit(main(sys.argv[1:]))
