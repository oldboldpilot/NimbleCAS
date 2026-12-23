#!/usr/bin/env python3
"""Test of cmake/keep_bmi.py: which edits of an interface leave its BMI alone, and which renew it.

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
    return 1 if failed else 0


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        home = os.getcwd()
        os.chdir(folder)
        try:
            result = main(sys.argv[1], sys.argv[2:])
        finally:
            os.chdir(home)
    sys.exit(result)
