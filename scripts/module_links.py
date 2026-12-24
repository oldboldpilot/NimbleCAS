#!/usr/bin/env python3
"""Check that every library and every program links the modules its sources import.

@author Olumuyiwa Oluwasanmi

    python scripts/module_links.py    # the gate, run by ctest

A source may import a module only when its target links the library of that module, directly or
through PUBLIC links. A missing link can go unnoticed on one platform, because the compiler finds
the module file by chance, and fails on another. The reading of CMakeLists.txt is textual.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def reachable(library, public, seen):
    for other in public.get(library, ()):
        if other not in seen:
            seen.add(other)
            reachable(other, public, seen)
    return seen


def open_commands(text):
    """Commands that begin while the one before has not ended: a merge has put a block into the middle of another."""
    depth, found = 0, []
    for number, line in enumerate(text.splitlines(), 1):
        if depth > 0 and re.match(r"(?:add_|target_|nimblecas_)\w+\(", line):
            found.append(f"CMakeLists.txt:{number}: {line.strip()} stands inside the command before it")
        depth += line.count("(") - line.count(")")
    return found


def main():
    text = re.sub(r"(?m)#.*$", "", (ROOT / "CMakeLists.txt").read_text("latin-1"))
    if inside := open_commands(text):
        print("\n".join(inside))
        return 1
    # nimblecas_add_fuzz(module links...) stands for a program and its links.
    text = re.sub(r"nimblecas_add_fuzz\((\w+)([^)]*)\)",
                  r"add_executable(\1_fuzz tests/fuzz/\1_fuzz.cpp)\n"
                  r"target_link_libraries(\1_fuzz PRIVATE nimblecas_\1 nimblecas_fuzz nimblecas_core \2)", text)
    # nimblecas_use_service(target port plugin) stands for links to the port and to the registry.
    text = re.sub(r"nimblecas_use_service\((\w+)\s+(\w+)\s+\w+\)", r"target_link_libraries(\1 PRIVATE \2 nimblecas_plugin)", text)
    sources, public, links = {}, {}, {}
    for name, body in re.findall(r"(?:target_sources|add_library|add_executable)\((\w+)([^)]*)\)", text):
        sources.setdefault(name, []).extend(re.findall(r"[\w/.]+\.cppm?\b", body))
    for name, body in re.findall(r"target_link_libraries\((\w+)([^)]*)\)", text):
        mode = "PUBLIC"
        for word in body.split():
            if word in ("PUBLIC", "PRIVATE", "INTERFACE"):
                mode = word
            elif word.startswith("nimblecas_"):
                links.setdefault(name, set()).add(word)
                if mode != "PRIVATE":
                    public.setdefault(name, set()).add(word)
    owner, contents = {}, {}
    for name, files in sources.items():
        for file in files:
            path = ROOT / file
            if path.is_file():
                contents[file] = path.read_text("utf-8")
                for module in re.findall(r"^export module ([\w.]+);", contents[file], re.M):
                    owner[module] = name
    missing = {}
    for name, files in sources.items():
        seen = {name} | links.get(name, set())
        for other in links.get(name, ()):
            reachable(other, public, seen)
        for file in files:
            for module in re.findall(r"^(?:export )?import ([\w.]+);", contents.get(file, ""), re.M):
                if module in owner and owner[module] not in seen:
                    missing.setdefault((name, owner[module]), file)
    for (name, other), file in sorted(missing.items()):
        print(f"{name} must link {other}: {file} imports it")
    print(f"{len(owner)} modules, {len(missing)} missing links")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
