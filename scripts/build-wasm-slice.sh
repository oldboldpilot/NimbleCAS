#!/usr/bin/env bash
# Build the CAS that runs in the browser, compiled with Emscripten.
#
#   scripts/build-wasm-slice.sh [repository] [output directory] [slice|library]
#
#   slice     src/wasm/wasm_entry.cpp: symbols, matrices and evaluation, half a megabyte, as
#             nimblecas.js and nimblecas.wasm. The copies in web/ are committed.
#   library   src/wasm/library_entry.cpp: everything that nimblecas.standard_library offers, as
#             nimblecas_library.js and nimblecas_library.wasm. Needs Emscripten 7.0.0 or later. Put
#             them next to web/library.html; they are too large for the repository.
#
# The modules are compiled by scripts/wasm_modules.py, JOBS at a time (4 unless set). On wasm
# nimblecas.parallel selects its serial backend and nimblecas.simd its scalar one.
#
# @author Olumuyiwa Oluwasanmi
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${1:-${HERE}/..}" && pwd)"
OUT="${2:-/scratch/wasm-cas}"
WHAT="${3:-slice}"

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

# EXPORT_ES6 makes an ES6 module that a page or a worker imports; it finds the .wasm next to itself.
LINK=(-lembind -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=NimbleCAS)
case "${WHAT}" in
  slice)
    ENTRY=wasm_entry
    NAME=nimblecas
    export WASM_FLAGS="-O2 ${WASM_FLAGS:-}"
    # A FIXED heap: with growth the WebAssembly.Memory buffer is reallocated mid-call, detaching the
    # JS-side view from which Emscripten 6 reads the strings ("TextDecoder ... ArrayBuffer
    # detached"). 256 MB is plenty for REPL-scale symbolic expressions.
    LINK+=(-sINITIAL_MEMORY=268435456 -sALLOW_MEMORY_GROWTH=0)
    ;;
  library)
    ENTRY=library_entry
    NAME=nimblecas_library
    # For size: the page has to load it.
    export WASM_FLAGS="-Oz ${WASM_FLAGS:-}"
    LINK+=(-sINITIAL_MEMORY=67108864 -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=2147483648
           -sSTACK_SIZE=8388608 -sENVIRONMENT=web,worker,node)
    ;;
  *)
    echo "build-wasm-slice.sh: '${WHAT}' is neither slice nor library" >&2
    exit 2
    ;;
esac

# Objects of the two have different flags.
mkdir -p "${OUT}/${WHAT}"
# On Windows `python3` is the name of the Store's Python installer, which opens a download.
PYTHON=python3
case "$(uname -s)" in MINGW* | MSYS* | CYGWIN*) PYTHON=python ;; esac
"${PYTHON}" "${HERE}/wasm_modules.py" "${REPO}" "${OUT}/${WHAT}" "${JOBS:-4}" "${REPO}/src/wasm/${ENTRY}.cpp" \
  > "${OUT}/${WHAT}/objects.txt"
echo "[wasm] link ${NAME}.js / ${NAME}.wasm"
cd "${OUT}/${WHAT}"
# shellcheck disable=SC2086
em++ -std=c++23 -fexperimental-library ${WASM_FLAGS} @objects.txt -o "${OUT}/${NAME}.js" "${LINK[@]}"

echo "[wasm] built: ${OUT}/${NAME}.js  ${OUT}/${NAME}.wasm ($(wc -c < "${OUT}/${NAME}.wasm") bytes)"
