#!/usr/bin/env python3
"""Turn the C++ examples of the reference pages and guides into a test program.

@author Olumuyiwa Oluwasanmi

    python scripts/page_examples.py write <folder>   # one source for each page, and main.cpp; done by CMake
    python scripts/page_examples.py pages            # the names of these sources
    python scripts/page_examples.py check            # the gate: every example is run, or its page is in the list of those to do

A block that begins with ```cpp is an example: it is compiled and run. It stands for the body of a function, in which the later blocks
of a page see the names of the earlier ones. Definitions of functions and classes in it are taken out before it, and `int main()` or
`auto main() -> int` is called, and so is a function of a test, that is one with a TestContext& alone. `t` is the TestContext
of nimblecas.testing, so lines of a test can stand as they are. The module of the page and the modules that a block imports are imported, and
the namespace of the module is used.

The value in a comment after a statement is compared with the value of the statement:

    binomial(5, 2);                  // 10
    const auto m = mean(values);     // 5/2: the text of to_string(), without quotes
    roots(p);                        // {-1, 1/2}: elements in braces or brackets
    std::exp(1.0);                   // 2.71828: to the digits that are given

Only what a comment begins with is looked at, and only if it is a number, true, false, a text in quotes or a list, alone or before one
of , ; : ( and the like. A comment such as `// 3 solutions` says something else and is not compared.

Two kinds of block are not run: ```cpp declaration shows what an interface has, and ```cpp elsewhere needs what the test machines do not
have, such as a GPU, a server or a file. config/page_examples_to_do.txt lists the pages whose examples do not run yet. It may only get shorter.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fuzz_tests import ROOT, interfaces  # noqa: E402

TO_DO = ROOT / "config" / "page_examples_to_do.txt"
FENCE = re.compile(r"^```(\w*)([^\n]*)\n(.*?)^```", re.M | re.S)
MARKS = {"declaration", "elsewhere"}
NUMBER = r"-?\d+(?:\.\d+)?(?:e[+-]?\d+)?(?:/\d+)?"
VALUE = re.compile(rf'\s*({NUMBER}|"(?:\\.|[^"\\])*"|true\b|false\b|\{{[^{{}}]*(?:\{{[^{{}}]*\}}[^{{}}]*)*\}}|\[[^\[\]]*(?:\[[^\[\]]*\][^\[\]]*)*\])\s*($|[,;:.(])(?!\d)')
CONTROL = re.compile(r"(if|for|while|switch|do|else|try|catch)\b|\{")
DEFINITION = re.compile(r"(?:\[\[[^\]]*\]\]\s*)*(?:(?:static|constexpr|inline|consteval)\s+)*(?:template\s*<|(?:auto|void|int|bool|double|std::[\w:<>, ]+)\s+\w+\s*\()")
CONSTANT = re.compile(r"(?:static\s+|inline\s+)?constexpr\s|using\s+\w+\s*=")
CLASS = re.compile(r"(?:struct|class|enum|concept|namespace)\b")


def pages():
    """{name of the source: path of the page} for every page."""
    out = {}
    for folder in ("reference", "guides"):
        for path in sorted((ROOT / "docs" / folder).glob("*.md")):
            out[re.sub(r"\W", "_", f"{folder}_{path.stem}")] = path
    return out


def blocks(text):
    """[(line of the first line of the block, marks, code)] of the C++ blocks."""
    return [(text.count("\n", 0, m.start()) + 2, set(m[2].split()), m[3]) for m in FENCE.finditer(text) if m[1] == "cpp"]


def examples(text):
    return [(line, code) for line, marks, code in blocks(text) if not marks & MARKS]


def blank(code):
    """The code with comments and the contents of literals as spaces, of the same length."""
    pattern = r'//[^\n]*|/\*.*?\*/|R"(?P<mark>\w*)\((?:.|\n)*?\)(?P=mark)"|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])\''
    return re.sub(pattern, lambda m: re.sub(r"[^\n]", " ", m[0]) if m[0][0] == "/" else '"' + re.sub(r"[^\n]", "_", m[0][1:-1]) + '"', code, flags=re.S)


def statements(code):
    """(start, stop) of each statement at the top level: with its semicolon, or with the brace that ends a block."""
    plain = blank(code)
    depth, start = 0, 0
    for i, char in enumerate(plain):
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
        if depth != 0 or char not in ";}":
            continue
        head = plain[start:i + 1].strip()
        after = plain[i + 1:].lstrip()
        if char == "}" and not (CONTROL.match(head) or (is_function(head) and after[:1] != ";")):
            continue
        if head:
            yield start, i + 1
        start = i + 1
    if plain[start:].strip():
        yield start, len(code)


def is_function(head):
    """Whether a statement defines a function."""
    match = DEFINITION.match(head)
    if not match or "{" not in head:
        return False
    before = head[: head.index("{")]
    return "=" not in re.sub(r"\([^()]*\)|<[^<>]*>|[=!<>]=", "", before)


def named(code):
    """The modules that the text imports."""
    return re.findall(r"^\s*import (nimblecas[\w.]*);", code, re.M)


def comment_after(code, stop):
    """The comment on the line on which a statement ends, if nothing else follows there."""
    match = re.match(r"[ \t]*//([^\n]*)", code[stop:])
    return match[1] if match else ""


def translated(code, line, page, known):
    """(definitions before the function, the lines of its body). A definition that an earlier block has is not repeated; `known` keeps them."""
    before, body = [], []
    code = re.sub(r"^\s*import [\w.]+;[^\n]*$", lambda m: re.sub(r"[^\n]", " ", m[0]), code, flags=re.M)
    plain = blank(code)
    shared = used_by_functions(code)
    for start, stop in statements(code):
        lead = len(plain[start:stop]) - len(plain[start:stop].lstrip())
        text, head = code[start + lead:stop], plain[start + lead:stop]
        at = line + code.count("\n", 0, start + lead)
        mark = f'#line {at} "{page}"'
        if re.match(r"(?:auto|int)\s+main\s*\(", head):
            before += [mark, re.sub(r"\bmain\b", "example_main", text, count=1)]
            body.append("static_cast<void>(example_main());")
        elif is_function(head) or CLASS.match(head) or head.startswith("template") or CONSTANT.match(head) or start in shared:
            if text not in known:
                before += [mark, text]
                known.add(text)
            # A function of a test is called, as the test program does it.
            if test := re.match(r"auto\s+(\w+)\s*\((?:nimblecas::)?(?:testing::)?TestContext\s*&\s*\w+\)", head):
                body.append(f"{test[1]}(t);")
        elif re.match(r"using\s+namespace|using\s+[\w:]+\s*;", head):
            before += [mark, text]
            body += [mark, text]
        else:
            value = VALUE.match(comment_after(code, stop)) if head.endswith(";") else None
            declared = re.match(r"(?:const\s+)?[\w:]+(?:<[^=;]*>)?(?:\s+const)?\s*&?\s+(\w+)\s*(?:=[^=]|\{)", head)
            said = f'"{page}:{at + text.count(chr(10))}", {quoted(value[1])}' if value else ""
            simple = not CONTROL.match(head) and not re.match(r"(return|throw|break|continue|static_assert|auto\s*\[|const\s+auto\s*&?\s*\[)", head) and not assigned(head)
            if declared or not simple:
                body += [mark, text]
                if declared and value:
                    body.append(f"nimblecas::page_examples::compare(page_test, {said}, {declared[1]});")
            elif value:
                body += [mark, f"nimblecas::page_examples::compare(page_test, {said}, {text[:-1]});"]
            else:
                body += [mark, f"static_cast<void>({text[:-1]});" if head.endswith(";") and not re.match(r"[\w:]+(<.*>)?\s+\w+\s*[;({]", head) else text]
    return before, body


def used_by_functions(code):
    """The starts of the declarations of values that a function of the block uses: they stand before the function with it."""
    plain, inside, out = blank(code), "", set()
    for start, stop in reversed(list(statements(code))):
        head = plain[start:stop].strip()
        value = re.match(r"(?:const|auto)\s[^=({]*?(\w+)\s*[={(]", head)
        if is_function(head):
            inside += head
        elif value and value[1] in re.findall(r"\w+", inside):
            out.add(start)
            inside += head
    return out


def assigned(head):
    """Whether the statement is an assignment or a declaration with a value."""
    flat = head
    while (less := re.sub(r"\([^()]*\)|\[[^\[\]]*\]|\{[^{}]*\}", "", flat)) != flat:
        flat = less
    return re.search(r"(?<![=!<>])=(?!=)", flat) is not None


def quoted(text):
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def space_of(path):
    match = re.search(r"\bexport\s+namespace\s+([\w:]+)", path.read_text("utf-8"))
    return match[1] if match else "nimblecas"


def source(name, path):
    """The source of a page."""
    text, known = path.read_text("utf-8"), interfaces()
    page = path.relative_to(ROOT).as_posix()
    parts = examples(text)
    modules = [m.removeprefix("nimblecas.") for _, code in parts for m in named(code)]
    own = path.stem if path.stem in known else path.stem.replace("_", ".") if path.stem.replace("_", ".") in known else None
    used = dict.fromkeys([*(m for m in modules if m in known), *([own] if own else []), "core", "testing"])
    spaces = dict.fromkeys(["nimblecas", *(space_of(known[own]).split(";") if own else [])])
    out = [f"// Generated by scripts/page_examples.py from {page}.", "// @author Olumuyiwa Oluwasanmi", "", "import std;", "import nimblecas.page_examples;"]
    out += [f"import nimblecas.{m};" for m in used] + ['#pragma clang diagnostic ignored "-Weverything"', f"namespace page_{name} {{", *(f"using namespace {s};" for s in spaces), "using nimblecas::testing::TestContext;"]
    calls, seen = [], set()
    for number, (line, code) in enumerate(parts, 1):
        before, body = translated(code, line, page, seen)
        out += [f"inline namespace part_{number} {{", *before, "}"] if before else []
        calls += ["{", *body]
    out += ["static auto run([[maybe_unused]] nimblecas::testing::TestContext& t) -> void {", "auto& page_test = t;", *calls, "}" * len(parts), "}", "}  // namespace",
            f"auto {name}(nimblecas::testing::TestContext& t) -> void {{ page_{name}::run(t); }}", ""]
    return "\n".join(out)


def running():
    """{name: path} of the pages whose examples are run."""
    later = to_do()
    return {name: path for name, path in pages().items() if examples(path.read_text("utf-8")) and path.relative_to(ROOT).as_posix() not in later}


def to_do():
    lines = TO_DO.read_text("utf-8").splitlines() if TO_DO.exists() else []
    return {line.split()[0] for line in lines if line.strip() and not line.startswith("#")}


def write(folder, some=()):
    folder.mkdir(parents=True, exist_ok=True)
    every = {name: path for name, path in pages().items() if examples(path.read_text("utf-8"))}
    chosen = {name: every[name] for name in some} if some else running()
    files = {f"{name}.cpp": source(name, path) for name, path in chosen.items()}
    files["main.cpp"] = "\n".join([
        "// Generated by scripts/page_examples.py.", "// @author Olumuyiwa Oluwasanmi", "", "import std;", "import nimblecas.testing;", "",
        *(f"auto {name}(nimblecas::testing::TestContext& t) -> void;" for name in chosen), "", "auto main() -> int {",
        '    nimblecas::testing::TestSuite suite("the examples of the pages");',
        *(f'    suite.test("{path.relative_to(ROOT).as_posix()}", {name});' for name, path in chosen.items()), "    return suite.run();", "}", ""])
    for file, text in files.items():
        target = folder / file
        if not target.exists() or target.read_text("utf-8") != text:
            target.write_text(text, "utf-8", newline="\n")


def check():
    problems, count = [], 0
    later = to_do()
    for path in pages().values():
        text, page = path.read_text("utf-8"), path.relative_to(ROOT).as_posix()
        for line, marks, _ in blocks(text):
            if marks - MARKS or len(marks) > 1:
                problems.append(f"{page}:{line}: a C++ block is an example, or marked `declaration` or `elsewhere`")
        some = len(examples(text))
        count += some if page not in later else 0
        if page in later and not some:
            problems.append(f"{page} has no example: take it out of {TO_DO.name}")
        later.discard(page)
    problems += [f"{page} in {TO_DO.name} does not exist" for page in sorted(later)]
    print("\n".join([*problems, f"{count} examples are run, {len(to_do())} pages are to do"]))
    return 1 if problems else 0


def main(arguments):
    if arguments[:1] == ["write"] and len(arguments) >= 2:
        write(Path(arguments[1]), arguments[2:])
        return 0
    if arguments == ["pages"]:
        print("\n".join(running()))
        return 0
    if arguments == ["check"]:
        return check()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
