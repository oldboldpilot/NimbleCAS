#!/usr/bin/env python3
"""What a change of a module makes the build compile again (Code Policy Rule 72).

@author Olumuyiwa Oluwasanmi

    python scripts/rebuild_cost.py [--log FILE] [--top N] [module...]

A change of an interface unit compiles every file again that imports the module, directly or through
other modules; a change of an implementation unit compiles that file alone. The files come from the
import declarations. With --log, the .ninja_log of a complete build, the seconds that these files took
there are added up. Without names the modules with the most users are shown.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
IMPORT = re.compile(r"^\s*(?:export\s+)?import\s+nimblecas\.([\w.]+)\s*;", re.M)
UNIT = re.compile(r"^\s*(export\s+)?module\s+nimblecas\.([\w.]+)\s*;", re.M)


def units():
    """Path -> (kind, the module it belongs to or None, the modules it names)."""
    found = {}
    for folder in ("src", "tests", "tools"):
        for path in sorted((ROOT / folder).rglob("*.cpp*")):
            text = path.read_text("utf-8")
            unit = UNIT.search(text)
            kind = "test" if folder == "tests" else "interface" if unit and unit[1] else "implementation"
            names = set(IMPORT.findall(text))
            if unit and not unit[1]:
                names.add(unit[2])
            found[path.relative_to(ROOT).as_posix()] = (kind, unit[2] if unit else None, names)
    return found


def users_of(module, found):
    """The files that are compiled again after a change of the interface of the module."""
    direct = defaultdict(set)
    for path, (_, _, names) in found.items():
        for name in names:
            direct[name].add(path)
    hit, todo = set(), [module]
    while todo:
        for path in direct[todo.pop()] - hit:
            hit.add(path)
            if found[path][0] == "interface":
                todo.append(found[path][1])
    return hit


def seconds_of(log):
    """Source file -> seconds of its compilation."""
    out = {}
    for line in Path(log).read_text("utf-8", errors="replace").splitlines():
        part = line.split("\t")
        if len(part) >= 4 and (m := re.search(r"\.dir/((?:src|tests|tools)/.*)\.o(?:bj)?$", part[3].replace("\\", "/"))):
            out[m[1]] = (int(part[1]) - int(part[0])) / 1000
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--log", help=".ninja_log of a complete build")
    parser.add_argument("--top", type=int, default=20)
    parser.add_argument("modules", nargs="*")
    args = parser.parse_args()
    found = units()
    interfaces = {module: path for path, (kind, module, _) in found.items() if kind == "interface"}
    if unknown := [m for m in args.modules if m not in interfaces]:
        print("no such module:", ", ".join(unknown))
        return 2
    hits = {m: users_of(m, found) | {interfaces[m]} for m in (args.modules or interfaces)}
    shown = args.modules or sorted(hits, key=lambda m: -len(hits[m]))[: args.top]
    seconds = seconds_of(args.log) if args.log else {}
    print(f"{'a change of the interface of':30} {'interfaces':>10} {'implementations':>15} {'tests':>6}" + (f" {'seconds':>8}" if seconds else ""))
    for m in shown:
        count = [sum(found[p][0] == kind for p in hits[m]) for kind in ("interface", "implementation", "test")]
        time = f" {sum(seconds.get(p, 0.0) for p in hits[m]):8.0f}" if seconds else ""
        print(f"{m:30} {count[0]:10} {count[1]:15} {count[2]:6}{time}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
