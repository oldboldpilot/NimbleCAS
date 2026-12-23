# Sanitizer & Memory-Safety Testing

Per Code Policy Rule 36, NimbleCAS is exercised under the full sanitizer set plus
valgrind, on the Linux/clang/libc++ build (the reference toolchain).

## Running

```bash
NIMBLECAS_SANITIZE=ON        scripts/build.sh   # AddressSanitizer + UBSan + LeakSanitizer
NIMBLECAS_SANITIZER=thread   scripts/build.sh   # ThreadSanitizer (TBB false positives suppressed)
NIMBLECAS_SANITIZER=undefined scripts/build.sh  # UndefinedBehaviorSanitizer only
```

Each sanitizer uses its own build dir (`build-san-<name>`). Python bindings are skipped
under sanitizers. valgrind runs against the ordinary release `build/`.

## Status

**Each row records the toolchain the result was actually measured under.** The repository moved
to clang-23 on 2026-08-29; rows still marked clang-22 have **not** been re-measured since, and
saying so is cheaper than implying a run that did not happen.

| Tool | Result | Measured under |
| :--- | :--- | :--- |
| AddressSanitizer (ASan) | clean — 163/163 | **clang-23** (re-run 2026-08-29) |
| LeakSanitizer (LSan) | clean | **clang-23** (runs with ASan) |
| ThreadSanitizer (TSan) | **0 races in NimbleCAS code** — 163/163 (see TBB note) | **clang-23** (re-run 2026-08-29) |
| UndefinedBehaviorSanitizer (UBSan) | clean — 163/163 | **clang-23** (re-run 2026-09-01) |
| valgrind memcheck (`--leak-check=full`) | no leaks, no errors | clang-22 — not re-run |
| MemorySanitizer (MSan) | **not used** — removed 2026-12-22 (see below) | — |

## ThreadSanitizer + oneTBB

The prebuilt system `libtbb.so` is **not** TSan-instrumented, so TSan cannot see TBB's
internal synchronization and reports its work-stealing (blocked_range / partitioner
splits) as data races. These are false positives — NimbleCAS frames appear only as the
*callers* into TBB. They are suppressed via `config/tsan.supp`
(`called_from_lib:libtbb.so`), applied automatically by `scripts/build.sh`. With that
suppression, TSan reports **zero** races across the concurrent suites (parallel,
simplify, diff, symbolic), confirming the parallel tree engine is race-free.

A fully-instrumented TSan run would require rebuilding oneTBB from source with
`-fsanitize=thread`; suppressing the prebuilt library is the standard alternative.

## MemorySanitizer — not used

MemorySanitizer was removed on 2026-12-22, following Code Policy Rule 59 (`config/cpp_details.txt`,
shared with sensen): MSan needs **every** library in the process — libc++, oneTBB, libpq, the
CUDA runtime — built with `-fsanitize=memory`, and against a prebuilt one it reports false
"use-of-uninitialized-value" inside ordinary `std::string`/`std::vector` operations. The
configure step refuses `NIMBLECAS_SANITIZER=memory` and a hand-passed `-fsanitize=memory` by
name, and `scripts/build_msan.sh` is gone. The uninitialized-read class it covered is left to
UBSan, valgrind memcheck and the `-Wuninitialized` family.

Kept as history: the last MSan run, under clang-22 against an MSan-instrumented libc++, passed
`core_tests`, `simd_tests` and `symbolic_tests` with no reports.
