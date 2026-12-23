#!/usr/bin/env bash
# Build the CAS that runs in the browser: src/wasm/wasm_entry.cpp and the modules that it imports,
# compiled with Emscripten to nimblecas.js and nimblecas.wasm (copy both to web/).
#
#   scripts/build-wasm-slice.sh [repository] [output directory]
#
# The two-phase module recipe is in docs/architecture/wasm-build.md; CMake's module scanning does
# not work under emscripten yet. On wasm nimblecas.parallel selects its serial backend and
# nimblecas.simd its scalar one.
#
# @author Olumuyiwa Oluwasanmi
set -euo pipefail

REPO="${1:-/scratch/NimbleCAS}"
OUT="${2:-/scratch/wasm-cas}"

# Locate emsdk rather than assuming one machine's copy. $EMSDK first (set by a sourced
# emsdk_env.sh), then an em++ already on PATH, then the usual install locations. Sourcing a
# missing emsdk_env.sh used to be silent -- output redirected away, and `source` on an absent
# file does not abort even under `set -e` -- so a host without /scratch/emsdk got no
# emscripten and a bare "em++: command not found" a dozen lines later.
if ! command -v em++ >/dev/null 2>&1; then
  for d in "${EMSDK:-}" "${HOME}/emsdk" /scratch/emsdk /opt/emsdk /usr/local/emsdk; do
    if [[ -n "${d}" && -f "${d}/emsdk_env.sh" ]]; then
      # shellcheck disable=SC1091
      source "${d}/emsdk_env.sh" >/dev/null 2>&1 || true
      break
    fi
  done
fi
if ! command -v em++ >/dev/null 2>&1; then
  echo "em++ not found. Install emsdk and either source its emsdk_env.sh or set EMSDK." >&2
  exit 1
fi
SYSROOT="$(em++ --sysroot-path 2>/dev/null || echo "${EMSDK:-/scratch/emsdk}/upstream/emscripten/cache/sysroot")"

mkdir -p "$OUT"
cd "$OUT"
F=(-std=c++23 -fexperimental-library -O2 -Wno-reserved-module-identifier)

# 1. Precompile the std module (cached across runs).
if [[ ! -f std.pcm ]]; then
  echo "[wasm] precompiling std.pcm (slow, ~once)"
  em++ "${F[@]}" --precompile -x c++-module "$SYSROOT/share/libc++/v1/std.cppm" -o std.pcm
fi
em++ "${F[@]}" -fmodule-file=std=std.pcm -c std.pcm -o std.o

# 2. The modules that the entry unit reaches, in dependency order, one line each:
#    name:every module it needs:its implementation units.
# On Windows `python3` is the name of the Store's Python installer, which opens a download.
PYTHON=python3
case "$(uname -s)" in MINGW* | MSYS* | CYGWIN*) PYTHON=python ;; esac
PLAN="$("$PYTHON" - "$REPO/src" <<'PY'
import pathlib, re, sys
src = pathlib.Path(sys.argv[1])
def imports(path):
    text = path.read_text(encoding="utf-8")
    return re.findall(r"^(?:export\s+)?import\s+nimblecas\.(\w+)\s*;", text, re.M)
needs = {}
def visit(module):
    if module in needs:
        return
    units = sorted((src / module).glob("*.cpp"))
    direct = [d for f in [src / module / f"{module}.cppm", *units] for d in imports(f)]
    needs[module] = None  # a cycle would be a compiler error in any case
    closure = []
    for d in direct:
        visit(d)
        closure += [*(needs[d] or []), d]
    needs[module] = list(dict.fromkeys(closure))
    print(module, ",".join(needs[module]), ",".join(u.name for u in units), sep=":")
for module in imports(src / "wasm" / "wasm_entry.cpp"):
    visit(module)
PY
)"
readarray -t MOD_LINES <<< "$PLAN"
echo "[wasm] compiling ${#MOD_LINES[@]} CAS modules"
MF_ALL=(-fmodule-file=std=std.pcm)
OBJS=(std.o)
for line in "${MOD_LINES[@]}"; do
  IFS=':' read -r m deps_csv units_csv <<< "$line"
  IFS=',' read -ra DEPS <<< "$deps_csv"
  IFS=',' read -ra UNITS <<< "$units_csv"
  MF=(-fmodule-file=std=std.pcm)
  for d in "${DEPS[@]}"; do
    MF+=(-fmodule-file="nimblecas.$d=$d.pcm")
  done
  echo "[wasm] module $m"
  em++ "${F[@]}" "${MF[@]}" --precompile -x c++-module "$REPO/src/$m/$m.cppm" -o "$m.pcm"
  MF+=(-fmodule-file="nimblecas.$m=$m.pcm")
  em++ "${F[@]}" "${MF[@]}" -c "$m.pcm" -o "$m.o"
  OBJS+=("$m.o")
  for u in "${UNITS[@]}"; do
    em++ "${F[@]}" "${MF[@]}" -c "$REPO/src/$m/$u" -o "$m.${u%.cpp}.impl.o"
    OBJS+=("$m.${u%.cpp}.impl.o")
  done
  MF_ALL+=(-fmodule-file="nimblecas.$m=$m.pcm")
done

# 3. The entry TU (imports the modules, registers its functions).
echo "[wasm] entry wasm_entry.cpp"
em++ "${F[@]}" "${MF_ALL[@]}" -c "$REPO/src/wasm/wasm_entry.cpp" -o wasm_entry.o
OBJS+=(wasm_entry.o)

# 4. Link to an ES6 module nimblecas.js + nimblecas.wasm with the functions that embind registers.
#    EXPORT_ES6 makes it a real browser-importable module (`import NimbleCAS from
#    './nimblecas.js'`), which the ES-module web front-end (web/app.js) needs; it also
#    locates the .wasm via import.meta.url when served.
echo "[wasm] link nimblecas.js / nimblecas.wasm"
# A FIXED heap (no ALLOW_MEMORY_GROWTH) is deliberate: with growth the WebAssembly.Memory
# buffer is reallocated mid-call, detaching the JS-side view from which the strings are
# read ("TextDecoder ... ArrayBuffer detached"). A generous fixed 256 MB never reallocates;
# it is plenty for REPL-scale symbolic expressions.
em++ "${F[@]}" "${OBJS[@]}" -o nimblecas.js \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=NimbleCAS \
  -sINITIAL_MEMORY=268435456 -sALLOW_MEMORY_GROWTH=0 \
  -lembind

echo "[wasm] built: $OUT/nimblecas.js  $OUT/nimblecas.wasm"
