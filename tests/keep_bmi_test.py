#!/usr/bin/env python3
"""Test of cmake/keep_bmi.py: which edits of an interface leave its BMI alone, and what comes from the store.

@author Olumuyiwa Oluwasanmi

    python tests/keep_bmi_test.py <compiler> [flags]
"""

import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

LAUNCHER = Path(__file__).resolve().parent.parent / "cmake" / "keep_bmi.py"
BASE = """// A comment.
export module base;
export class Q {
public:
    auto value() const noexcept -> long;  // the value
    constexpr auto twice() const noexcept -> long { return 2 * v_; }
private:
    long v_{1};
};
"""
USER = "export module user;\nimport base;\nexport auto f(const Q& q) -> long;\nauto f(const Q& q) -> long { return q.twice(); }\n"


def main(compiler, flags):
    failed = []

    def compile_(name, imports=()):
        lines = ["-x c++-module", f'-fmodule-output="{name}.pcm"', *(f'-fmodule-file="{i}={i}.pcm"' for i in imports)]
        Path(f"{name}.modmap").write_text("\n".join(lines))
        call = [sys.executable, str(LAUNCHER), compiler, "-std=c++23", *flags, f"@{name}.modmap", "-o", f"{name}.o", "-c", f"{name}.cppm"]
        return subprocess.run(call, stderr=subprocess.DEVNULL, check=False).returncode

    def expect(what, condition):
        print(("[PASS] " if condition else "[FAIL] ") + what)
        if not condition:
            failed.append(what)

    def edit(what, text, kept, code=0):
        """Compile base with this text; its BMI has to keep its time, or not."""
        before = os.stat("base.pcm").st_mtime_ns
        time.sleep(0.02)
        Path("base.cppm").write_text(text)
        done = compile_("base")
        expect(what, (done == 0) == (code == 0) and (os.stat("base.pcm").st_mtime_ns == before) == kept)
        if done == 0:
            expect("  the object file is newer than the source", os.stat("base.o").st_mtime_ns >= os.stat("base.cppm").st_mtime_ns)

    Path("base.cppm").write_text(BASE)
    Path("user.cppm").write_text(USER)
    expect("a first build", compile_("base") == 0 and compile_("user", ["base"]) == 0)
    edit("no change", BASE, True)
    edit("a longer comment and a line more", "// One more.\n" + BASE.replace("A comment.", "A comment that is longer."), True)
    expect("an importer accepts the BMI that was kept", compile_("user", ["base"]) == 0)
    edit("another indentation", BASE.replace("    ", "  "), True)
    edit("an error", BASE.replace("long v_", "lung v_"), True, code=1)
    edit("the error corrected", BASE, True)
    edit("another body of a constexpr function", BASE.replace("2 *", "3 *"), False)
    edit("a new member", BASE.replace("private:", "    auto more() const -> long;\nprivate:"), False)
    before = os.stat("user.pcm").st_mtime_ns
    time.sleep(0.02)
    expect("an importer is renewed with what it imports", compile_("user", ["base"]) == 0 and os.stat("user.pcm").st_mtime_ns != before)
    edit("a line number that is used", BASE + "\n\nexport constexpr int line = __LINE__;\n", False)
    edit("the same on another line", BASE + "\n\n\nexport constexpr int line = __LINE__;\n", False)
    store_test(compiler, flags, expect)
    return 1 if failed else 0


PART = """module;
#include "part.h"
module base;
auto Q::value() const noexcept -> long { return v_ + PART; }
"""


def store_test(compiler, flags, expect):
    """Two folders with one store: the second takes the objects of the first, and only as long as nothing differs."""
    store, log = Path("store").absolute(), Path("calls").absolute()
    # A compiler that writes down what it really compiles.
    real = Path("real.py").absolute()
    real.write_text("import subprocess, sys\n"
                    f"if '-c' in sys.argv: open({str(log)!r}, 'a').write(sys.argv[-1] + '\\n')\n"
                    f"sys.exit(subprocess.run([{compiler!r}, *sys.argv[1:]]).returncode)\n")
    if os.name == "nt":
        driver = Path("driver.cmd").absolute()
        driver.write_text(f'@"{sys.executable}" "{real}" %*\n')
    else:
        driver = Path("driver").absolute()
        driver.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{real}" "$@"\n')
        driver.chmod(0o755)

    def build(folder, what, compiled, warns=False):
        """Builds base, its unit part and user in a tree of its own; compiled: the sources that the compiler really saw."""
        log.write_text("")
        build_folder = folder / "b"
        build_folder.mkdir(exist_ok=True)
        messages, good = b"", True
        for name, source, imports, output in (("base", "base.cppm", (), True), ("part", "part.cpp", ("base",), False), ("user", "user.cppm", ("base",), True)):
            lines = ["-x c++-module", f'-fmodule-output="{name}.pcm"'] if output else []
            (build_folder / f"{name}.modmap").write_text("\n".join([*lines, *(f'-fmodule-file="{i}={i}.pcm"' for i in imports)]))
            call = [sys.executable, str(folder / "cmake" / "keep_bmi.py"), str(driver), "-std=c++23", *flags, "-Wall", f"@{name}.modmap",
                    "-MD", "-MT", f"{name}.o", "-MF", f"{name}.o.d", "-o", f"{name}.o", "-c", str(folder / source)]
            done = subprocess.run(call, cwd=build_folder, env={**os.environ, "NIMBLECAS_BUILD_STORE": str(store)}, stderr=subprocess.PIPE, check=False)
            good, messages = good and done.returncode == 0, messages + done.stderr
        seen = sorted(Path(line).name for line in log.read_text().splitlines())
        expect(f"{what}: compiles {', '.join(compiled) or 'nothing'}", good and seen == sorted(compiled))
        if warns:
            expect("  the warning is shown", b"unused" in messages)
        return build_folder

    def tree(name):
        folder = Path(name).absolute()
        (folder / "cmake").mkdir(parents=True)
        (folder / "cmake" / "keep_bmi.py").write_bytes(LAUNCHER.read_bytes())
        (folder / "base.cppm").write_text(BASE)
        (folder / "user.cppm").write_text(USER)
        (folder / "part.h").write_text("#define PART 1\n")
        (folder / "part.cpp").write_text(PART)
        return folder

    one, two = tree("one"), tree("two")
    first = build(one, "a first folder", ["base.cppm", "part.cpp", "user.cppm"])
    build(one, "the same again", [])
    second = build(two, "another folder with the same content", ["base.cppm", "user.cppm"])  # a BMI does not travel
    expect("  the object is that of the first", (first / "part.o").read_bytes() == (second / "part.o").read_bytes())
    text = (second / "part.o.d").read_text().replace("\\", "/")
    expect("  its dependencies are the files of here", text.startswith("part.o: ") and "two/part.h" in text and "one/" not in text)
    (two / "part.h").write_text("#define PART 2\n")
    build(two, "another header", ["part.cpp"])
    (two / "part.h").write_text("#define PART 1\n")
    build(two, "the old header again", [])
    (two / "base.cppm").write_text("// One more line.\n" + BASE)
    build(two, "a comment in the interface", ["base.cppm"])
    (two / "base.cppm").write_text(BASE.replace("2 *", "3 *"))
    build(two, "another body of a constexpr function", ["base.cppm", "part.cpp", "user.cppm"])
    (two / "base.cppm").write_text(BASE)
    build(two, "the old interface again: only BMIs", ["base.cppm", "user.cppm"])
    (two / "part.cpp").write_text(PART + "static int nobody;\n")
    build(two, "a source with a warning", ["part.cpp"], warns=True)
    build(two, "the same from the store", [], warns=True)
    (two / "part.cpp").write_text(PART + "wrong\n")
    done = subprocess.run([sys.executable, str(two / "cmake" / "keep_bmi.py"), str(driver), "-std=c++23", *flags, "@part.modmap", "-MD", "-MT", "part.o",
                           "-MF", "part.o.d", "-o", "part.o", "-c", str(two / "part.cpp")], cwd=second,
                          env={**os.environ, "NIMBLECAS_BUILD_STORE": str(store)}, stderr=subprocess.DEVNULL, check=False)
    expect("an error stays an error", done.returncode != 0)
    # A source that changes while it is compiled: this compiler puts another text into it first.
    early, late = PART + "int number();\n", PART + "int number() { return 1; }\n"
    (two / "part.cpp").write_text(early)
    plain_compiler = real.read_text()
    real.write_text(f"import sys\nif '-c' in sys.argv: open({str(two / 'part.cpp')!r}, 'w').write({late!r})\n" + plain_compiler)
    build(two, "a source that changes while it is compiled", ["part.cpp"])
    real.write_text(plain_compiler)
    (two / "part.cpp").write_text(early)
    build(two, "its first text again: not from the store", ["part.cpp"])
    environment = {**os.environ, "NIMBLECAS_BUILD_STORE": str(store)}
    subprocess.run([sys.executable, str(LAUNCHER), "--prune", "0"], env=environment, stdout=subprocess.DEVNULL, check=False)
    expect("--prune 0 empties the store", not list(store.rglob("*.o")))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        home = os.getcwd()
        os.chdir(folder)
        try:
            result = main(sys.argv[1], sys.argv[2:])
        finally:
            os.chdir(home)
    sys.exit(result)
