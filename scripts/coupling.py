#!/usr/bin/env python3
"""Find what the change of one module interface compiles again, and refuse new coupling.

@author Olumuyiwa Oluwasanmi

    python scripts/coupling.py                 # the check, run before every build
    python scripts/coupling.py report [n]      # the n interfaces with the most dependents and the n most expensive links
    python scripts/coupling.py users <module>  # what a change of this interface compiles, and through which interface
    python scripts/coupling.py write           # takes links out of config/coupling_links.txt that are gone or cheap now

A source that imports a module is compiled again when the interface of that module changes, and so is all that imports
an interface which imports it. Shared libraries save the links of programs, not these compilations. A depth-first
search over the imports finds them. The cost of a link "interface u imports q" is the number of sources that a change of
q compiles only because of this link. The check fails for

  - an import that the text of the interface does not use: it belongs into the implementation unit;
  - a link that costs more than LIMIT and is not in config/coupling_links.txt. Move the function that needs both types
    into a small bridge module, use a port, or, when neither works, add the link with a reason. The list may only get
    shorter.
"""

import re
import sys
from pathlib import Path

LIMIT = 10
FOLDERS = ("src", "tests", "examples", "tools", "bindings")
IMPORT = re.compile(r"^[ \t]*(export )?import (nimblecas[\w.]*);", re.M)
UNIT = re.compile(r"^(export )?module (nimblecas[\w.]*);", re.M)
NOISE = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"', re.S)
DECLARED = (
    re.compile(r"\b(?:class|struct|concept|using|enum class|enum|namespace)\s+(\w+)"),
    re.compile(r"\b(\w+)\s*\([^;{]*\)\s*(?:const)?\s*(?:noexcept)?\s*(?:->|\{)"),
    re.compile(r"\bconstexpr\s+[\w:<>, ]+?\s(\w+)\s*[={]"),
    # What a specialization is for: an interface that names A<T> needs the module with `struct A<T>` or `k<T> = ..`.
    re.compile(r"\btemplate\s*<>\s*[^;{=]*<\s*(?:\w+::)*(\w+)\s*>\s*(?:=|\{)"),
)


class Graph:
    """The sources below a folder and their imports."""

    def __init__(self, root):
        self.text, self.imports, self.exported, self.interface = {}, {}, {}, {}
        for path in sorted(p for folder in FOLDERS for p in (root / folder).rglob("*.cpp*")):
            text = path.read_text("utf-8", errors="replace") if path.suffix in (".cpp", ".cppm") else ""
            if "nimblecas" not in text:
                continue
            name = path.relative_to(root).as_posix()
            self.text[name] = text
            unit, found = UNIT.search(text), IMPORT.findall(text)
            self.imports[name] = {module for _, module in found}
            self.exported[name] = {module for export, module in found if export}
            if unit and unit[1]:
                self.interface[unit[2]] = name
            elif unit:
                self.imports[name].add(unit[2])
        self.module = {name: module for module, name in self.interface.items()}
        self.number = {name: 1 << i for i, name in enumerate(self.text)}
        self.users = {name: [] for name in self.module}
        for name, modules in self.imports.items():
            for module in modules & self.interface.keys():
                self.users[self.interface[module]].append(name)
        self.reached = {}

    def reach(self, name):
        """What a change of this interface compiles, as a set of bits: depth first, every interface once."""
        if name not in self.reached:
            self.reached[name] = 0  # a circle of imports does not end here, the compiler refuses it
            self.reached[name] = self.union(self.users[name])
        return self.reached[name]

    def union(self, users):
        bits = 0
        for user in users:
            bits |= self.number[user] | (self.reach(user) if user in self.module else 0)
        return bits

    def links(self):
        """{(user, used): cost} for the interfaces that import one another."""
        cost = {}
        for used, users in self.users.items():
            for user in users:
                if user in self.module:
                    others = self.union(u for u in users if u != user) | self.number[user]
                    cost[self.module[user], self.module[used]] = (self.reach(user) & ~others).bit_count()
        return cost

    def names(self, module):
        """What an interface declares, with what it exports again."""
        name = self.interface.get(module)
        if name is None:
            return set()
        text = NOISE.sub(" ", self.text[name])
        found = {word for rule in DECLARED for word in rule.findall(text)} - {"nimblecas", "detail", "auto"}
        found |= {"operator"} if "operator" in text else set()
        return found.union(*(self.names(further) for further in self.exported[name]))

    def unused(self):
        """The imports of interfaces that name nothing of what they import."""
        names, found = {}, []
        for user, module in sorted(self.module.items()):
            text = UNIT.sub("", IMPORT.sub("", NOISE.sub(" ", self.text[user])))
            words = set(re.findall(r"\w+", text))
            for used in sorted((self.imports[user] - self.exported[user]) & self.interface.keys()):
                if used not in names:
                    names[used] = self.names(used)
                if not names[used] & words:
                    found.append((module, used))
        return found


def allowed(path):
    lines = path.read_text("utf-8").splitlines() if path.exists() else []
    return {tuple(line.split()[:2]): line for line in lines if line and not line.startswith("#")}


def faults_of(graph, cost, listed):
    for user, used in graph.unused():
        if (user, used) not in listed:
            yield f"{user} imports {used} and uses nothing of it: move the import into the implementation unit"
    for (user, used), files in sorted(cost.items()):
        if files > LIMIT and (user, used) not in listed:
            yield (f"{user} imports {used}: {files} more sources compile after a change of {used} (at most {LIMIT}); "
                   "use a bridge module or a port")
    for link in sorted(listed.keys() - {link for link, files in cost.items() if files > LIMIT}):
        yield f"{link[0]} {link[1]}: the link is gone or cheap now; run python scripts/coupling.py write"


def report(graph, cost, top):
    count = {module: graph.reach(name).bit_count() for module, name in graph.interface.items()}
    for module in sorted(count, key=lambda m: -count[m])[:top]:
        print(f"{count[module]:6} compiled again by {module}, {len(graph.users[graph.interface[module]])} import it")
    for user, used in sorted(cost, key=lambda link: -cost[link])[:top]:
        print(f"{cost[user, used]:6} only because {user} imports {used}")


def show_users(graph, module):
    name = graph.interface[module]
    direct = set(graph.users[name])
    for source, bit in graph.number.items():
        if graph.reach(name) & bit:
            through = sorted(graph.module[u] for u in direct if u in graph.module and graph.reach(u) & bit)
            print(source, "" if source in direct else "through " + ", ".join(through))


def write(listing, cost, listed):
    old = listing.read_text("utf-8").splitlines() if listing.exists() else []
    keep = [line for link, line in sorted(listed.items()) if cost.get(link, 0) > LIMIT]
    listing.write_text("\n".join([line for line in old if line.startswith("#")] + keep) + "\n", "utf-8", newline="\n")
    print(f"{len(keep)} links listed, {len(listed) - len(keep)} taken out")


def main(arguments):
    root = Path(__file__).resolve().parent.parent
    if arguments[:1] == ["--root"]:
        root, arguments = Path(arguments[1]), arguments[2:]
    graph, listing = Graph(root), root / "config" / "coupling_links.txt"
    cost, listed = graph.links(), allowed(listing)
    command = arguments[0] if arguments else "check"
    if command == "report":
        report(graph, cost, int(arguments[1]) if len(arguments) > 1 else 25)
    elif command == "users":
        show_users(graph, arguments[1])
    elif command == "write":
        write(listing, cost, listed)
    else:
        faults = list(faults_of(graph, cost, listed))
        total = sum(graph.reach(name).bit_count() for name in graph.module)
        print("\n".join(faults + [f"{len(graph.module)} interfaces, {total} compilations over all of them, "
                                  f"{len(listed)} listed links, {len(faults)} faults"]))
        return 1 if faults else 0
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
