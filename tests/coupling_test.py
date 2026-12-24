#!/usr/bin/env python3
"""scripts/coupling.py on a small tree whose answers are known.

@author Olumuyiwa Oluwasanmi

    a <- b <- c, and 12 programs that import c; a program that imports a and c
"""

import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "coupling.py"


def run(root, *arguments):
    done = subprocess.run([sys.executable, SCRIPT, "--root", root, *arguments], capture_output=True, text=True, check=False)
    return done.returncode, done.stdout


def module(name, imports, body):
    return f"export module nimblecas.{name};\n" + "".join(f"import nimblecas.{i};\n" for i in imports) + body


def main():
    failed = []

    def expect(holds, what):
        if not holds:
            failed.append(what)

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        for name in ("src", "tests", "config"):
            (root / name).mkdir()

        def put(path, text):
            (root / path).write_text(text, "utf-8")

        put("src/a.cppm", module("a", [], "export struct Apple { int n; };\n"))
        put("src/a.cpp", "module nimblecas.a;\n")
        put("src/b.cppm", module("b", ["a"], "export struct Box { Apple inside; };\n"))
        put("src/c.cppm", module("c", ["b"], "export struct Crate { Box inside; };\n"))
        for i in range(12):
            put(f"tests/t{i}.cpp", "import nimblecas.c;\n")
        put("tests/both.cpp", "import nimblecas.a;\nimport nimblecas.c;\n")

        # a: its unit, b, c, 12 tests, both. Of these b, c and the 12 tests are compiled only because of b.
        code, text = run(root, "report")
        expect("    16 compiled again by nimblecas.a, 3 import it" in text, "everything above a is counted once")
        expect("    14 only because nimblecas.b imports nimblecas.a" not in text
               and "    13 only because nimblecas.b imports nimblecas.a" in text, "without b itself and without the test that imports a")
        expect("tests/t0.cpp through nimblecas.b" in run(root, "users", "nimblecas.a")[1], "the way to a test")
        code, text = run(root)
        expect(code == 1 and "nimblecas.b imports nimblecas.a: 13 more sources" in text, "an expensive link fails")
        expect("nimblecas.c imports nimblecas.b: 13 more sources" in text, "and the next one")

        listing = "# head\nnimblecas.b nimblecas.a the type is a member\nnimblecas.c nimblecas.b the type is a member\n"
        put("config/coupling_links.txt", listing)
        expect(run(root)[0] == 0, "listed links pass")

        # An import that nothing in the text uses, also when a comment or a text names it.
        put("src/d.cppm", module("d", ["a"], '// Apple\nexport struct Date { const char* s = "Apple"; };\n'))
        code, text = run(root)
        expect(code == 1 and "nimblecas.d imports nimblecas.a and uses nothing of it" in text, "an unused import fails")
        # e only adds a case for Apple; f names Apple and nothing else that e declares.
        put("src/e.cppm", module("e", ["a"], "export template <>\ninline constexpr bool kKnown<Apple> = true;\n"))
        put("src/f.cppm", module("f", ["a", "e"], "export auto g(Known<Apple> x) -> int;\n"))
        text = run(root)[1]
        expect("nimblecas.f imports nimblecas.e and uses nothing" not in text, "a specialization is used by its argument")
        for name in ("e", "f"):
            (root / "src" / f"{name}.cppm").unlink()
        put("src/d.cppm", module("d", ["a"], "export auto eat(const Apple& x) -> int;\n"))
        expect(run(root)[0] == 0, "a used one passes")

        # The link is gone: the list must get shorter.
        put("src/c.cppm", module("c", [], "export struct Crate { int n; };\n"))
        code, text = run(root)
        expect(code == 1 and "nimblecas.c nimblecas.b: the link is gone or cheap now" in text, "a listed link that is gone fails")
        run(root, "write")
        expect((root / "config/coupling_links.txt").read_text("utf-8") == "# head\n", "write takes out both, and keeps the head")
        expect(run(root)[0] == 0, "then it passes")

    print("\n".join(failed) or "coupling: all as expected")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
