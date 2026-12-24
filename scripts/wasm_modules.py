#!/usr/bin/env python3
"""Compile C++ modules of NimbleCAS with em++, in dependency order, several at a time.

@author Olumuyiwa Oluwasanmi

    python3 scripts/wasm_modules.py <repository> <output directory> <jobs> <entry.cpp>

compiles the entry unit and every module that it reaches, and prints the objects to link, one on a
line. What is newer than its sources, and than the interfaces it reads, is not compiled again. The
flags come from WASM_FLAGS. scripts/build-wasm-slice.sh and scripts/wasm_survey.py use this file.

CMake's module scanning does not work under Emscripten; docs/architecture/wasm-build.md has the
recipe that is followed here.
"""

import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BASE = ["em++", "-std=c++23", "-fexperimental-library", "-Wno-reserved-module-identifier"]
FASTJSON = "external/fastestjsoninthewest/modules/fastjson.cppm"


def imports(path, module=""):
    """The modules that a file names, a partition as module:partition."""
    text = path.read_text("utf-8")
    found = set(re.findall(r"^(?:export\s+)?import\s+nimblecas\.([\w.]+)\s*;", text, re.M))
    own = module.split(":")[0]
    found |= {f"{own}:{part}" for part in re.findall(r"^(?:export\s+)?import\s+:(\w+)\s*;", text, re.M)}
    if re.search(r"^import fastjson;", text, re.M):
        found.add("fastjson")
    return found - {module}


def closure(start, edges):
    seen, todo = set(), list(start)
    while todo:
        module = todo.pop()
        if module not in seen:
            seen.add(module)
            todo += edges.get(module, ())
    return seen


def file_name(module):
    return module.replace(":", "-")


class Tree:
    """The modules of a repository: `face` has the interface of each, `body` the other units."""

    def __init__(self, repository):
        self.root = Path(repository).resolve()
        self.face, self.body, self.helpers = {}, {}, set()
        tests = self.root / "tests"
        files = [*(self.root / "src").rglob("*.cpp*"), *tests.glob("*.cppm"), *(tests / "support").glob("*.cpp*")]
        for path in sorted(files):
            declared = re.search(r"^(export )?module nimblecas\.([\w.]+(?::\w+)?);", path.read_text("utf-8"), re.M)
            if not declared:
                continue
            exported, module = declared.groups()
            if exported or ":" in module:
                self.face[module] = path
                if tests in path.parents:
                    self.helpers.add(module)
            else:
                self.body.setdefault(module, []).append(path)
        self.face["fastjson"] = self.root / FASTJSON
        self.needs = {m: imports(p, m) for m, p in self.face.items()}
        # What the linker needs, and what the other units read.
        self.linked = {m: self.needs[m].union(*[imports(u, m) for u in self.body.get(m, ())]) for m in self.face}

    def objects(self, modules):
        out = ["std.o"]
        for module in sorted(modules):
            units = range(len(self.body.get(module, ())))
            out += [f"{file_name(module)}.o", *[f"{file_name(module)}.{i}.o" for i in units]]
        return out


class Compiler:
    def __init__(self, tree, out, flags=("-O2",)):
        self.tree, self.out = tree, Path(out).resolve()
        self.flags = [*BASE, *flags, *os.environ.get("WASM_FLAGS", "").split()]
        self.state = {}  # module -> ("ok", "") or (what failed, the first error)
        self.out.mkdir(parents=True, exist_ok=True)

    def run(self, arguments):
        done = subprocess.run(arguments, cwd=self.out, capture_output=True, text=True, errors="replace")
        lines = (done.stderr + done.stdout).splitlines()
        first = next((line for line in lines if "error" in line), lines[-1] if lines else "")
        return done.returncode == 0, first.replace(f"{self.tree.root}/", "")[:240]

    def interfaces(self, modules):
        """The flags that let a compilation read these modules."""
        name = {m: m if m == "fastjson" else f"nimblecas.{m}" for m in modules}
        return ["-fmodule-file=std=std.pcm", *[f"-fmodule-file={name[m]}={file_name(m)}.pcm" for m in sorted(modules)]]

    def current(self, target, sources, modules):
        path = self.out / target
        if not path.exists():
            return False
        read = [*sources, self.out / "std.pcm", *[self.out / f"{file_name(m)}.pcm" for m in modules]]
        return all(p.exists() and p.stat().st_mtime <= path.stat().st_mtime for p in read)

    def standard_library(self):
        if (self.out / "std.o").exists():
            return True, ""
        cache = os.environ.get("EM_CACHE")
        if not cache:
            root = Path(subprocess.run(["which", "em++"], capture_output=True, text=True).stdout.strip()).resolve()
            cache = root.parent / "cache"
        source = f"{cache}/sysroot/share/libc++/v1/std.cppm"
        done, why = self.run([*self.flags, "--precompile", "-x", "c++-module", source, "-o", "std.pcm"])
        if done:
            done, why = self.run([*self.flags, *self.interfaces(()), "-c", "std.pcm", "-o", "std.o"])
        return done, why

    def blocked(self, modules):
        return ",".join(sorted(m for m in modules if self.state.get(m, ("",))[0] != "ok")[:4])

    def interface(self, module):
        read = closure(self.tree.needs[module], self.tree.needs)
        if missing := self.blocked(read):
            return "blocked", missing
        target = f"{file_name(module)}.pcm"
        if self.current(target, [self.tree.face[module]], read):
            return "ok", ""
        source = ["-x", "c++-module", str(self.tree.face[module])]
        done, why = self.run([*self.flags, *self.interfaces(read), "--precompile", *source, "-o", target])
        return ("ok", "") if done else ("interface", why)

    def units(self, module):
        if self.state[module][0] != "ok":
            return self.state[module]
        read = closure(self.tree.linked[module], self.tree.needs) | {module}
        if missing := self.blocked(read):
            return "blocked", missing
        flags = [*self.flags, *self.interfaces(read)]
        jobs = [(f"{file_name(module)}.o", self.out / f"{file_name(module)}.pcm")]
        jobs += [(f"{file_name(module)}.{i}.o", u) for i, u in enumerate(self.tree.body.get(module, ()))]
        for target, source in jobs:
            if not self.current(target, [source], read):
                done, why = self.run([*flags, "-c", str(source), "-o", target])
                if not done:
                    return "unit", f"{source.name}: {why}"
        return "ok", ""

    def compile(self, modules, jobs):
        """Compiles the modules, which must include all that they need; returns their states."""
        done, why = self.standard_library()
        if not done:
            return {m: ("std", why) for m in modules}
        with ThreadPoolExecutor(jobs) as pool:
            left = set(modules)
            while left:
                ready = sorted(m for m in left if not closure(self.tree.needs[m], self.tree.needs) & left)
                self.state |= dict(zip(ready, pool.map(self.interface, ready)))
                left -= set(ready)
            ordered = sorted(modules)
            return dict(zip(ordered, pool.map(self.units, ordered)))


def main(repository, out, jobs, entry):
    tree = Tree(repository)
    entry = Path(entry).resolve()
    modules = closure(imports(entry), tree.linked)
    print(f"[wasm] {len(modules)} modules for {entry.name}", file=sys.stderr)
    compiler = Compiler(tree, out, flags=())
    failed = {m: why for m, why in compiler.compile(modules, int(jobs)).items() if why[0] != "ok"}
    for module, (what, why) in sorted(failed.items()):
        print(f"[wasm] {module}: {what}: {why}", file=sys.stderr)
    if failed:
        return 1
    target = f"{entry.stem}.o"
    if not compiler.current(target, [entry], modules):
        done, why = compiler.run([*compiler.flags, *compiler.interfaces(modules), "-c", str(entry), "-o", target])
        if not done:
            print(f"[wasm] {entry.name}: {why}", file=sys.stderr)
            return 1
    print("\n".join([*tree.objects(modules), target]))
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
