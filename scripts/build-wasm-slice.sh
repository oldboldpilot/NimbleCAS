#!/usr/bin/env bash
# Build the NimbleCAS "full-CAS to WASM" slice: the exact symbolic core (core, symbolic,
# cache, simplify, diff, latex, reader) PLUS the numeric / linear-algebra chain (simd,
# polynomial, ratpoly, matrix, roots, numeric, matdecomp, bandsolve, eigen) and the numeric
# evaluator (evalnum), compiled with Emscripten and exposed to the browser via the tiny C ABI
# in src/wasm/wasm_entry.cpp: text -> parse -> simplify -> LaTeX; a matrix-determinant endpoint
# exercising the linear-algebra chain; and a function-sampling endpoint
# (nimblecas_sample_function_json: y = f(x) over [x0,x1] -> JSON plot points via evalnum).
#
# Uses the proven two-phase C++23-module recipe from docs/architecture/wasm-build.md rather
# than CMake's module scanning under emscripten (which is not yet reliable). Excludes gpu
# (CUDA) and the Python bindings; nimblecas.parallel auto-selects its serial backend on wasm
# (no TBB headers), and nimblecas.simd auto-selects its scalar-only backend on wasm (no x86
# intrinsics -- see the portability note at the top of src/simd/simd.cppm). Run on the build
# server (mgpu), or any host with emsdk installed -- the script finds it.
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

# 2. Compute exact topological order and per-module transitive dependencies of all
#    WASM-compatible CAS modules (excluding only OS/hardware/external-runtime modules).
readarray -t MOD_LINES < <(python3 - "$REPO/src" <<'PY'
import pathlib, re, sys
src = pathlib.Path(sys.argv[1])
mods = {}
for p in sorted(src.glob("*/*.cppm")):
    if p.parent.name != p.stem:
        continue
    txt = p.read_text(encoding="utf-8", errors="ignore")
    deps = re.findall(r"^import\s+nimblecas\.([a-zA-Z0-9_]+)\s*;", txt, re.M)
    mods[p.parent.name] = [d for d in deps if d != p.parent.name]
exclude = {"gpu", "bindings", "plugin", "plugins", "ports", "wasm", "memo_postgres", "taskdag_sgee", "testing", "webkernel", "marketdata"}
changed = True
while changed:
    changed = False
    for m, ds in list(mods.items()):
        if m not in exclude and any(d in exclude for d in ds):
            exclude.add(m)
            changed = True
order, visited = [], set()
def visit(m):
    if m in visited or m in exclude or m not in mods:
        return
    visited.add(m)
    for d in mods[m]:
        visit(d)
    order.append(m)
for m in sorted(mods):
    visit(m)
tdeps = {}
def get_tdeps(m):
    if m in tdeps:
        return tdeps[m]
    s = []
    seen = set()
    for d in mods[m]:
        for td in get_tdeps(d) + [d]:
            if td not in seen:
                seen.add(td)
                s.append(td)
    tdeps[m] = s
    return s
for m in order:
    print(f"{m}:{','.join(get_tdeps(m))}")
PY
)
echo "[wasm] compiling ${#MOD_LINES[@]} CAS modules"
MF_ALL=(-fmodule-file=std=std.pcm)
OBJS=(std.o)
for line in "${MOD_LINES[@]}"; do
  m="${line%%:*}"
  deps_csv="${line#*:}"
  if [[ ! -f "$m.pcm" || ! -f "$m.o" || "$REPO/src/$m/$m.cppm" -nt "$m.pcm" ]]; then
    echo "[wasm] module $m"
    MF=(-fmodule-file=std=std.pcm)
    if [[ -n "$deps_csv" ]]; then
      IFS=',' read -ra DEPS <<< "$deps_csv"
      for d in "${DEPS[@]}"; do
        MF+=(-fmodule-file="nimblecas.$d=$d.pcm")
      done
    fi
    em++ "${F[@]}" "${MF[@]}" --precompile -x c++-module "$REPO/src/$m/$m.cppm" -o "$m.pcm"
    em++ "${F[@]}" "${MF[@]}" -fmodule-file="nimblecas.$m=$m.pcm" -c "$m.pcm" -o "$m.o"
  fi
  MF_ALL+=(-fmodule-file="nimblecas.$m=$m.pcm")
  OBJS+=("$m.o")
done

# 3. The entry TU (imports the modules, exposes the C ABI).
echo "[wasm] entry wasm_entry.cpp"
em++ "${F[@]}" "${MF_ALL[@]}" -c "$REPO/src/wasm/wasm_entry.cpp" -o wasm_entry.o
OBJS+=(wasm_entry.o)

# 4. Link to an ES6 module nimblecas.js + nimblecas.wasm with the eval ABI exported.
#    EXPORT_ES6 makes it a real browser-importable module (`import NimbleCAS from
#    './nimblecas.js'`), which the ES-module web front-end (web/app.js) needs; it also
#    locates the .wasm via import.meta.url when served.
echo "[wasm] link nimblecas.js / nimblecas.wasm"
# A FIXED heap (no ALLOW_MEMORY_GROWTH) is deliberate: with growth the WebAssembly.Memory
# buffer is reallocated mid-call, detaching the JS-side view that ccall's string marshaling
# reads ("TextDecoder ... ArrayBuffer detached"). A generous fixed 256 MB never reallocates,
# so the string ABI is robust; it is plenty for REPL-scale symbolic expressions.
em++ "${F[@]}" "${OBJS[@]}" -o nimblecas.js \
  -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=NimbleCAS \
  -sINITIAL_MEMORY=268435456 -sALLOW_MEMORY_GROWTH=0 \
  -sEXPORTED_FUNCTIONS=_nimblecas_eval_latex,_nimblecas_matrix_det_latex,_nimblecas_sample_function_json,_malloc,_free \
  -sEXPORTED_RUNTIME_METHODS=ccall,cwrap,UTF8ToString,stringToUTF8,lengthBytesUTF8

echo "[wasm] built: $OUT/nimblecas.js  $OUT/nimblecas.wasm"
