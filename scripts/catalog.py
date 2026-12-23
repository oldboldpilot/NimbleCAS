#!/usr/bin/env python3
"""Generate the catalogue of every exported function, for people and agents to search.

@author Olumuyiwa Oluwasanmi

    python scripts/catalog.py write    # write src/catalog/data.cpp
    python scripts/catalog.py check    # the gate, run by ctest: that file is up to date
    python scripts/catalog.py find <words>

The source is the module interfaces: the declaration, and the comment directly above it. The summary
of a module comes from docs/Index.md. Nothing is written by hand, so nothing can go stale.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fuzz_tests import EXEMPT, ROOT, exported_regions, interfaces, strip  # noqa: E402

DATA = ROOT / "src" / "catalog" / "data.cpp"
TOKEN = r'//[^\n]*|/\*.*?\*/|R"(?P<mark>\w*)\((?:.|\n)*?\)(?P=mark)"|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])\''


def blank(text):
    """The text with comments and literals replaced by spaces, every offset unchanged."""
    return re.sub(TOKEN, lambda m: re.sub(r"[^\n]", " ", m[0]), text, flags=re.S)


def regions(code):
    """(start, end) of the bodies of `export namespace`, and of single exported declarations."""
    for match in re.finditer(r"\bexport\s+namespace\s+[\w:]+\s*\{", code):
        depth, end = 1, match.end()
        while depth and end < len(code):
            depth += {"{": 1, "}": -1}.get(code[end], 0)
            end += 1
        yield match.end(), end - 1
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
    text = " ".join(re.sub(r"\[\[nodiscard\]\]", "", text).split())
    return text.replace("( ", "(").replace(" )", ")")


def declarations(path):
    """(qualified name, signature, description) of each exported function and class."""
    text = path.read_text("utf-8")
    code = blank(text)
    for begin, finish in regions(code):
        depth, start, owner, public = 0, begin, None, True
        for i in range(begin, finish):
            char = code[i]
            if char not in "{};":
                continue
            head = code[start:i]
            first = start + len(head) - len(head.lstrip())
            if depth == 0 and char != "}":
                kind = re.search(r"\b(class|struct)\s+(?:alignas\([^)]*\)\s*)?(\w+)[^()=]*$", head)
                owner = kind[2] if char == "{" and kind and "enum" not in head else None
                public = bool(kind) and kind[1] == "struct"
                if owner:
                    yield owner, tidy(head), comment_above(text, first)
                function = re.search(r"\bauto\s+(\w+)\s*\(", head)
                if function and not owner and "using" not in head[: function.start()]:
                    yield function[1], tidy(text[first:i]), comment_above(text, first)
            elif depth == 1 and owner:
                labels = list(re.finditer(r"\b(public|private|protected)\s*:(?!:)", head))
                if labels:
                    public = labels[-1][1] == "public"
                    rest = head[labels[-1].end() :]
                    first = i - len(rest.lstrip())
                member = re.search(r"\bauto\s+(\w+)\s*\(", code[first:i])
                if public and member and "friend" not in head and "delete" not in head:
                    yield f"{owner}::{member[1]}", tidy(text[first:i]), comment_above(text, first)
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
        seen = dict.fromkeys(record(*entry) for entry in declarations(path))
        out[name] = [record(name, page, summary), *seen]
    return out


def render():
    parts = [
        "// Generated by scripts/catalog.py from the module interfaces. Do not edit.",
        "// @author Olumuyiwa Oluwasanmi",
        "",
        "module nimblecas.catalog;",
        "",
        "import std;",
        "",
        "namespace nimblecas {",
        "",
        "// A module per element: its name, page and summary, then a line for each declaration.",
        "auto catalog_records() -> std::span<const std::string_view> {",
        "    static constexpr auto records = std::to_array<std::string_view>({",
    ]
    for lines in modules().values():
        parts.append('R"text(' + "\n".join(lines) + ')text",')
    return "\n".join([*parts, "    });", "    return records;", "}", "", "}  // namespace nimblecas", ""])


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


def main(arguments):
    if arguments == ["write"]:
        DATA.write_text(render(), "utf-8", newline="\n")
        return 0
    if arguments == ["check"]:
        current = DATA.read_text("utf-8") if DATA.exists() else ""
        if current != render():
            print("src/catalog/data.cpp is out of date: run python scripts/catalog.py write")
            return 1
        print("\n".join(repeated := duplicates()), end="")
        return 1 if repeated else 0
    if len(arguments) > 1 and arguments[0] == "find":
        words = [word.lower() for word in arguments[1:]]
        for name, lines in modules().items():
            for line in lines[1:]:
                if all(word in line.lower() for word in words):
                    print(f"{name}: " + "\n    ".join(line.split("\t")))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")  # a Windows console may use a code page
    sys.exit(main(sys.argv[1:]))
