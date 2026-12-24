#!/usr/bin/env python3
"""Compiler launcher: what was compiled once is not compiled again, and an interface that means the same keeps its BMI.

@author Olumuyiwa Oluwasanmi

    python keep_bmi.py <compiler> <arguments>
    python keep_bmi.py --prune <gigabytes>     # what the store holds beyond that goes, the longest unused first

clang writes positions in the source into the BMI (.pcm), so a comment that moves a line changes the file, and it
writes the file anew in any case. CMake marks the BMI with `restat = 1`: Ninja leaves the importers alone when its
time has not changed. For a compilation that writes a BMI this launcher forms a key from

  - the preprocessed source without comments, line numbers and indentation,
  - the arguments, the module map and the compiler,
  - the key of every BMI that is imported, or its size and time when it has none.

When the key is that of the last compilation, the BMI from then comes back with its time. A failed
compilation leaves the BMI as it was. The object file is always new: while Ninja makes the dynamic
dependencies (.dd) again it knows neither the BMI nor the mark, only the object file, and one that is older
than its source would be compiled again beside the compilations that read the BMI.
Positions in diagnostics that point into an unchanged interface can then be off by the lines that a comment moved.

The store. Ninja goes by the time of a file, and a change of the branch or a new folder renews it without another content.
With NIMBLECAS_BUILD_STORE=<folder> an object file comes from there when the same was compiled before, in this folder or
in another. Its key holds the preprocessed source with the line numbers, the arguments, the compiler and the keys of the
imported BMIs; the names of the source and the build folder are replaced in all of it. The messages of the compiler are
kept and shown again. A BMI holds the names of its folder and does not travel: a new folder compiles the interfaces,
which are short, and takes the rest from the store.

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
STORE = os.environ.get("NIMBLECAS_BUILD_STORE")
# The build folder first, since it may lie in the source folder.
FOLDERS = ((os.getcwd().replace("\\", "/"), "<build>"),
           (os.path.dirname(os.path.dirname(os.path.abspath(__file__))).replace("\\", "/"), "<source>"))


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


def neutral(data):
    """These bytes without the names of the source and the build folder."""
    for folder, name in FOLDERS:
        for spelling in {folder, folder.replace("/", "\\"), folder.replace("/", "\\\\")}:
            data = data.replace(spelling.encode(), name.encode())
    return data


def local(data):
    """The bytes of neutral with the folders of here."""
    for folder, name in FOLDERS:
        data = data.replace(name.encode(), folder.encode())
    return data


def split(command):
    """(the arguments that belong to the meaning, {-o, -MT, -MF: their values})."""
    plain, values, last = [], {}, None
    for argument in command[1:]:
        if last:
            values[last], last = argument, None
        elif argument in WITH_VALUE:
            last = argument
        elif argument not in ("-c", "-MD", "-MMD") and not argument.startswith("@"):
            plain.append(argument)
    return plain, values


def preprocessed(command, plain, *options):
    """The source as the compiler reads it, or None when it cannot be preprocessed."""
    call = [command[0], "-w", "-Wno-unused-command-line-argument", "-E", *options, *plain]
    result = subprocess.run(call, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=False)
    return result.stdout if result.returncode == 0 else None


def imported(module_map):
    """The module map without the places of the BMIs: every module with the key of its BMI."""
    lines = []
    for line in module_map.splitlines():
        found = re.match(r'-fmodule-file="?([^=\n]+)=([^"\n]+)', line)
        if found:
            key = read(found[2] + ".key")
            line = f"{found[1]} {key.decode() if key else found[2] + ' ' + stamp(found[2])}"
        if not line.startswith("-fmodule-output"):
            lines.append(line)
    return "\n".join(sorted(lines))


def digest_of(source, command, plain, module_map):
    digest = hashlib.sha256(neutral(source))
    for part in (*plain, imported(module_map), stamp(command[0])):
        digest.update(b"\0" + neutral(part.encode()))
    return digest.hexdigest()


def interface_key(command, plain, module_map):
    source = preprocessed(command, plain, "-P", "-x", "c++-module")
    if source is None or b"source_location" in source or b"__builtin_LINE" in source:
        return None  # here a line number is part of the meaning
    if b'R"' not in source:  # in a raw string the spaces count
        source = b"\n".join(line.strip() for line in source.splitlines() if line.strip())
    return digest_of(source, command, plain, module_map)


def object_key(command, plain, module_map, *options):
    source = preprocessed(command, plain, *options)
    return None if source is None else digest_of(source, command, plain, module_map)


def place(key, ending):
    return os.path.join(STORE, key[:2], key + ending)


def put(key, ending, data):
    """A file of the store appears complete or not at all."""
    path = place(key, ending)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    part = f"{path}.{os.getpid()}"
    with open(part, "wb") as file:
        file.write(data)
    os.replace(part, path)


def fetch(key, values):
    """Puts the object, its dependencies and the messages of this key into their places; False when they are not there."""
    data, dependencies = read(place(key, ".o")), read(place(key, ".d"))
    if data is None or dependencies is None:
        return False
    with open(values["-o"], "wb") as file:
        file.write(data)
    if "-MF" in values:
        with open(values["-MF"], "wb") as file:
            file.write(values.get("-MT", values["-o"]).encode() + local(dependencies))
    show(local(read(place(key, ".txt")) or b""))
    os.utime(place(key, ".o"))  # used now: --prune takes the oldest
    return True


def show(messages):
    sys.stderr.buffer.write(messages)
    sys.stderr.flush()


def compiled(command, values, key, key_now=None):
    """Compiles, and puts the result into the store when there is a key and when key_now() is still the same: a source that
    changed while it was compiled (a change of the branch) gives an object that does not belong to the key."""
    if key is None:
        return subprocess.run(command, check=False).returncode
    result = subprocess.run(command, stderr=subprocess.PIPE, check=False)
    show(result.stderr)
    if result.returncode == 0 and key_now() == key:
        dependencies = read(values["-MF"]) if "-MF" in values else None
        try:
            put(key, ".txt", neutral(result.stderr))
            put(key, ".d", neutral(dependencies[dependencies.index(b": "):]) if dependencies else b": ")
            put(key, ".o", read(values["-o"]))  # the last one: with it the entry counts
        except (OSError, ValueError):
            pass  # a store that is full or not there stops no build
    return result.returncode


def compile_interface(command, values, bmi, key, stored, stored_now):
    key_file, old = bmi + ".key", bmi + ".old"
    same = key is not None and read(key_file) == key.encode() and os.path.exists(bmi)
    if same and stored and fetch(stored, values):
        return 0
    # A copy: the BMI stays in its place in case another compilation reads it now.
    kept = os.path.exists(bmi) and shutil.copy2(bmi, old)
    code = compiled(command, values, stored, stored_now)
    if kept and (same or code != 0):
        os.replace(old, bmi)  # with its old time
    elif kept:
        os.remove(old)
    if code == 0 and not same:
        if key is not None:
            with open(key_file, "wb") as file:
                file.write(key.encode())
        elif os.path.exists(key_file):
            os.remove(key_file)
    return code


def prune(limit):
    """Takes entries out of the store, the longest unused first, until it holds at most this number of bytes."""
    entries = {}
    for folder, _, names in os.walk(STORE):
        for path in (os.path.join(folder, name) for name in names):
            state = os.stat(path)
            size, used, files = entries.get(os.path.basename(path).split(".")[0], (0, 0, []))
            entries[os.path.basename(path).split(".")[0]] = (size + state.st_size, max(used, state.st_mtime), [*files, path])
    before = total = sum(size for size, _, _ in entries.values())
    for size, _, files in sorted(entries.values(), key=lambda e: e[1]):
        if total <= limit:
            break
        for path in files:
            os.remove(path)
        total -= size
    print(f"{len(entries)} entries, {before >> 20} MB before, {total >> 20} MB now")
    return 0


def main(command):
    if command[0] == "--prune":
        return prune(float(command[1]) * 2**30)
    module_map = "".join((read(a[1:]) or b"").decode("utf-8", "replace") for a in command if a.startswith("@") and a.endswith(".modmap"))
    output = re.search(r'-fmodule-output="?([^"\n]+)', module_map)
    plain, values = split(command)
    storing = STORE and "-c" in command and "-o" in values
    language = ("-x", "c++-module") if output else ()

    def key_now():
        return object_key(command, plain, module_map, *language)

    key = key_now() if storing else None
    if output:
        return compile_interface(command, values, output[1], interface_key(command, plain, module_map), key, key_now)
    if key and fetch(key, values):
        return 0
    if key is None and os.name == "posix":
        os.execvp(command[0], command)
    return compiled(command, values, key, key_now)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
