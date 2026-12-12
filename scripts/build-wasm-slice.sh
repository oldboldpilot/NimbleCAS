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

# 2. Each CAS module in dependency order: source -> BMI (.pcm) -> object (.o), passing every
#    already-built module-file (over-providing is harmless; the importer uses what it needs).
MODS=(core parallel simd bigint bigrational polynomial ratpoly pfd matrix roots numeric matdecomp bandsolve eigen
      special complex combinatorics orthopoly stats filter mvpoly fft wavelets kalman dsp
      symbolic cache simplify expand diff series limits vectorcalc latex reader evalnum ztransform jit)
MF=(-fmodule-file=std=std.pcm)
OBJS=(std.o)
for m in "${MODS[@]}"; do
  echo "[wasm] module $m"
  em++ "${F[@]}" "${MF[@]}" --precompile -x c++-module "$REPO/src/$m/$m.cppm" -o "$m.pcm"
  em++ "${F[@]}" "${MF[@]}" -fmodule-file="nimblecas.$m=$m.pcm" -c "$m.pcm" -o "$m.o"
  MF+=(-fmodule-file="nimblecas.$m=$m.pcm")
  OBJS+=("$m.o")
done

# 3. The entry TU (imports the modules, exposes the C ABI).
echo "[wasm] entry wasm_entry.cpp"
em++ "${F[@]}" "${MF[@]}" -c "$REPO/src/wasm/wasm_entry.cpp" -o wasm_entry.o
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
