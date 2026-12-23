#!/usr/bin/env python3
"""Compiler launcher: an interface unit that means the same keeps its BMI, so nothing that imports it is compiled again.

@author Olumuyiwa Oluwasanmi

    python keep_bmi.py <compiler> <arguments>

clang writes positions in the source into the BMI (.pcm), so a comment that moves a line changes the file, and it
writes the file anew in any case. CMake marks the BMI with `restat = 1`: Ninja leaves the importers alone when its
time has not changed. For a compilation that writes a BMI this launcher forms a key from

  - the preprocessed source without comments, line numbers and indentation,
  - the arguments, the module map and the compiler,
  - size and time of every BMI that is imported.

When the key is that of the last compilation, the BMI from then comes back with its time. A failed
compilation leaves the BMI as it was. The object file is always new: while Ninja makes the dynamic
dependencies (.dd) again it knows neither the BMI nor the mark, only the object file, and one that is older
than its source would be compiled again beside the compilations that read the BMI.
Positions in diagnostics that point into an unchanged interface can then be off by the lines that a comment moved.

Every other compilation is passed on.
"""

import hashlib
import os
import re
import shutil
import subprocess
import sys

# These carry a file name in the next argument, and do not belong to the meaning of the source.
WITH_VALUE = {"-o", "-MT", "-MF", "-MQ"}


def read(path):
    try:
        with open(path, "rb") as file:
            return file.read()
    except OSError:
        return None


def stamp(path):
    try:
        state = os.stat(path)
    except OSError:
        return "absent"
    return f"{state.st_size} {state.st_mtime_ns}"


def preprocessed(command):
    """The source as the compiler reads it, or None when it cannot be preprocessed."""
    plain, skip = [], False
    for argument in command[1:]:
        if skip:
            skip = False
        elif argument in WITH_VALUE:
            skip = True
        elif argument not in ("-c", "-MD", "-MMD") and not argument.startswith("@"):
            plain.append(argument)
    call = [command[0], "-w", "-Wno-unused-command-line-argument", "-E", "-P", "-x", "c++-module", *plain]
    result = subprocess.run(call, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=False)
    return result.stdout if result.returncode == 0 else None


def key_of(command, module_map):
    source = preprocessed(command)
    if source is None:
        return None
    if b"source_location" in source or b"__builtin_LINE" in source:
        return None  # here a line number is part of the meaning
    if b'R"' not in source:  # in a raw string the spaces count
        source = b"\n".join(line.strip() for line in source.splitlines() if line.strip())
    digest = hashlib.sha256(source)
    for part in (*command, module_map, stamp(command[0])):
        digest.update(b"\0" + part.encode())
    for name in re.findall(r'-fmodule-file="?[^=\n]+=([^"\n]+)', module_map):
        digest.update(f"\0{name} {stamp(name)}".encode())
    return digest.hexdigest().encode()


def compile_interface(command, bmi, key):
    key_file, old = bmi + ".key", bmi + ".old"
    same = key is not None and read(key_file) == key and os.path.exists(bmi)
    # A copy: the BMI stays in its place in case another compilation reads it now.
    kept = os.path.exists(bmi) and shutil.copy2(bmi, old)
    code = subprocess.run(command, check=False).returncode
    if kept and (same or code != 0):
        os.replace(old, bmi)  # with its old time
    elif kept:
        os.remove(old)
    if code == 0 and not same:
        if key is not None:
            with open(key_file, "wb") as file:
                file.write(key)
        elif os.path.exists(key_file):
            os.remove(key_file)
    return code


def main(command):
    module_map = "".join((read(a[1:]) or b"").decode("utf-8", "replace") for a in command if a.startswith("@") and a.endswith(".modmap"))
    output = re.search(r'-fmodule-output="?([^"\n]+)', module_map)
    if output:
        return compile_interface(command, output[1], key_of(command, module_map))
    if os.name == "posix":
        os.execvp(command[0], command)
    return subprocess.run(command, check=False).returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
