#!/usr/bin/env python3
"""How much of NimbleCAS works as WebAssembly: compile every module with em++, then build the test
program of each and run it under node.

@author Olumuyiwa Oluwasanmi

    source emsdk/emsdk_env.sh; export EM_CACHE=<a folder of your own>; embuilder build sysroot libc++
    python3 scripts/wasm_survey.py <repository> <output directory> <jobs> [module ...]

Needs Emscripten 7.0.0 or later, whose libc++ has std::views::enumerate. Prints what does not work,
and writes tests.json (module -> how its tests went); a test that is there is not run again, except
that with modules named their tests are, and what they print goes to <module>.out. WASM_FLAGS adds
flags to every step (-fwasm-exceptions -pthread, in a directory of its own), WASM_NODE adds flags for
node (--stack-size=60000). docs/architecture/wasm-build.md has the result.
"""

import json
import os
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from wasm_modules import Compiler, Tree, closure, imports

LINK = ["-sEXIT_RUNTIME=1", "-sSTACK_SIZE=8388608", "-sINITIAL_MEMORY=67108864", "-sALLOW_MEMORY_GROWTH=1", "-sNODERAWFS=1"]


def symptoms(lines):
    """The lines that say what went wrong."""
    signs = ("[FAIL]", "Aborted", "RuntimeError")
    found = [line.strip() for line in lines if any(s in line for s in signs) or line.startswith("         - ")]
    return " | ".join(found[:4])[:400] or " ".join(lines[-2:])[:300]


def test(compiler, module, keep):
    tree, out = compiler.tree, compiler.out
    source = tree.root / "tests" / f"{module}_tests.cpp"
    if not source.exists():
        return "no test program", ""
    modules = closure(imports(source) | {module}, tree.linked)
    if missing := compiler.blocked(modules):
        return "blocked", missing
    made = [out / f"{module}.test.{end}" for end in ("o", "js", "wasm")]
    try:
        done, why = compiler.run([*compiler.flags, *compiler.interfaces(modules), "-c", str(source), "-o", made[0].name])
        if not done:
            return "test does not compile", why
        done, why = compiler.run([*compiler.flags, made[0].name, *tree.objects(modules), "-o", made[1].name, *LINK])
        if not done:
            return "does not link", why
        node = ["node", *os.environ.get("WASM_NODE", "").split(), made[1].name]
        ran = subprocess.run(node, cwd=out, capture_output=True, text=True, errors="replace", timeout=300)
    except subprocess.TimeoutExpired:
        return "over 300 s", ""
    finally:
        for path in made:
            path.unlink(missing_ok=True)
    lines = [line for line in (ran.stdout + ran.stderr).splitlines() if not line.startswith("var Module")]
    if keep:
        (out / f"{module}.out").write_text("\n".join(lines), "utf-8")
    return ("pass", "") if ran.returncode == 0 else ("fails", symptoms(lines))


def main(repository, out, jobs, *named):
    tree = Tree(repository)
    compiler = Compiler(tree, out)
    compiled = compiler.compile(set(tree.face), int(jobs))
    compiler.state = compiled
    whole = [m for m in sorted(compiled) if ":" not in m and m != "fastjson" and m not in tree.helpers]
    print(len(whole), "modules", dict(Counter(compiled[m][0] for m in whole)), flush=True)
    for module, (what, why) in sorted(compiled.items()):
        if what != "ok":
            print(module, what, why, flush=True)
    record = compiler.out / "tests.json"
    done = json.loads(record.read_text("utf-8")) if record.exists() else {}
    todo = [m for m in whole if compiled[m][0] == "ok" and (m in named if named else m not in done)]
    with ThreadPoolExecutor(int(jobs)) as pool:
        for module, result in zip(todo, pool.map(lambda m: test(compiler, m, bool(named)), todo)):
            done[module] = result
            record.write_text(json.dumps(done), "utf-8")
    print("tests", dict(Counter(what for what, _ in done.values())))
    for module, (what, why) in sorted(done.items()):
        if what != "pass":
            print(module, "|", what, "|", why)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
