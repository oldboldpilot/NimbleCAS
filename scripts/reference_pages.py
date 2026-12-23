#!/usr/bin/env python3
"""Check that the reference page of every module names all it exports and shows an example.

@author Olumuyiwa Oluwasanmi

    python scripts/reference_pages.py    # the gate, run by ctest

The names come from the module interfaces, the page from the module's row in docs/Index.md. The
check finds a name that is missing, not a description that is wrong.
"""

import re
import sys

from catalog import ROOT, modules


def main():
    faults = []
    for name, (head, *entries) in modules().items():
        page = head.split("\t")[1]
        path = ROOT / page
        if not page or not path.is_file():
            faults.append(f"nimblecas.{name} has no reference page")
            continue
        text = path.read_text("utf-8")
        words = set(re.findall(r"\w+", text))
        names = (entry.split("\t")[0].split("::")[-1] for entry in entries)
        if missing := sorted({n for n in names if re.fullmatch(r"[A-Za-z_]\w*", n) and n != "operator"} - words):
            faults.append(f"{page} does not name {', '.join(missing)}")
        if "```" not in text:
            faults.append(f"{page} has no example")
    print("\n".join([*faults, f"{len(faults)} faults in the reference pages"]))
    return 1 if faults else 0


if __name__ == "__main__":
    sys.exit(main())
