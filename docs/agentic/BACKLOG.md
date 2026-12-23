# NimbleCAS owner backlog

Code Policy Rule 71 (`config/cpp_details.txt`): this is the single list of everything the owner
asked for that is not verifiably on `main`. A row is closed only with evidence — the commit on
`github/main` that does it. "Done on a branch" or "done in a clone" is IN PROGRESS. A row is never
deleted or silently dropped; deferring one needs the owner's say-so, recorded in the row.

Status: `open` · `in progress` · `done (<commit>)` · `deferred (owner, <date>)`.

| ID | Owner request (words, date) | Status | Next step |
| :--- | :--- | :--- | :--- |
| BL-001 | "copy the code policy from sensen/config/cpp_details.txt to NimbleCAS/config/cpp_details.txt this should now be our code policy follow it" (2026-12-22) | done (b155132) | Copied from sensen github/gitea `master` 6ff75be. Only delta was Rule 59 (no MemorySanitizer), applied to the build: configure refuses MSan, `build_msan.sh` removed. |
| BL-002 | "Make sure all the special functions are implemented and complete following our code policy" (2026-12-22) | in progress | Numeric completions of the A&S / DLMF catalogue (ROADMAP §7.1) in `nimblecas.special` implementation units; complex-argument versions; SVD-based matrix norms; a symbolic catalogue so every special function evaluates numerically, renders in LaTeX, differentiates where a closed form exists and reduces at exact special values. Rows BL-002a..e. |
| BL-002a | (BL-002) real-argument completions: Legendre Q, Whittaker M/W, parabolic cylinder V and D_ν, modified spherical Bessel i_n/k_n, spherical Hankel, Bessel integrals, Anger/Weber, Lerch Φ, general pFq, Fermi–Dirac, Bose–Einstein, Einstein, Abramowitz, Sievert, the nine remaining Jacobi elliptic ratios, inverse incomplete gamma/beta, χ²/t/F quantiles | done | Implemented and swept against independent references; on `main` at e540524. |
| BL-002b | (BL-002) eigen/series-defined families: Coulomb wave functions F_L, G_L; Weierstrass ℘, ℘′, ζ, σ; Mathieu characteristic values, ce/se, radial Mc⁽¹⁾/Ms⁽¹⁾; prolate/oblate spheroidal characteristic values, angular and radial functions | done | Implemented and swept against independent references; on `main` at e540524. |
| BL-002c | (BL-002) complex-argument versions: Γ, log Γ, ψ, ζ, Li_n, erf/erfc, Bessel J/Y/I/K and Hankel at complex argument, Airy, 1F1/2F1, principal branches of acot/asec/acsc/acoth/asech/acsch | done | Implemented and swept against independent references; on `main` at e540524. |
| BL-002d | (BL-002) matrix norms needing singular values: induced 2-norm, nuclear, Schatten-p (in `svd`, not a second SVD) | done | Implemented and tested; on `main` at e540524. |
| BL-002e | (BL-002) symbolic special-function catalogue (`nimblecas.specialfn`): one table of names/arity/LaTeX; numeric evaluation from `evalnum`; LaTeX from `latex`; derivative rules in `diff`; exact special values (ζ(2n), ζ(−n), Γ(n), Γ(n+½), Li_s(1), …) | in progress | — |
| BL-003 | "continue, complete the NimbleCAS implementation" / "complete the NimbleCAS backlog" (2026-12-22) | in progress | Drain the rows below. |
| BL-003a | (BL-003) `jit` GPU emitters from 04477ef: CUDA uses a fixed `double sp[64]` with no depth check; Triton emits `tl.math.pow/tan/sinh/cosh/tanh`, which Triton 3.x does not have; kernels silently produce NaN where CPU `eval` returns `domain_error`; kernel name not validated; `eval_batch_partitioned` spawns one OS thread per requested worker, unbounded. Compile and RUN the emitted kernels. | open | Fix, then compile+run both emitters on the local RTX PRO 4500 (WSL, nvcc 13.4, Triton 3.5.1). |
| BL-003b | (BL-003) verify the "165-module WASM build" claim of 04477ef by building it | open | Run `scripts/build-wasm-slice.sh` with emsdk in WSL. |
| BL-003c | (BL-003) ROADMAP §7.19 "Planned Extensions": Leibniz rule / differentiation under the integral sign (Feynman technique) and integral reduction formulae (sinⁿ, secⁿ, xⁿeˣ, xⁿ(ln x)ᵐ) | open | — |
| BL-003d | (BL-003) ROADMAP §7.18 probabilistic method: alteration/deletion, Janson/Suen, entropy and martingale concentration | open | — |
| BL-004 | (BL-001 consequence) bring the existing tree into conformance with the adopted policy, 2026-12-22 | open | Rows BL-004a..c, sized from the tree on 2026-12-22. |
| BL-004a | Rule 73: no build defines `_LIBCPP_HARDENING_MODE` (FAST in Release, DEBUG in Debug/sanitized) | open | Add to `cmake/CanonicalFlags.cmake` for every TU and the std BMI. |
| BL-004b | Rule 62: `malloc`/`free` in host code of 4 `.cu` files (32 calls: asian, barrier, …) | open | Replace with `std::vector` / RAII owners. |
| BL-004c | Rule 74: the C++↔CUDA boundary is `extern "C"` with raw pointers (`src/gpu/gpu_bridge.h` + 13 kernel units) | open | Replace with typed C++ interfaces (`std::span`, RAII device buffers, `std::expected`), behaviour-identical, verified on the local RTX PRO 4500. |
| BL-003e | (BL-003) stale status text: ROADMAP §7.2 says "Full SVD/polar … remain future work" but `nimblecas.svd` has both; `docs/reference/pde.md` says PDE-HAM does not exist but `nimblecas.pdeham` does; ROADMAP §7.1 "Defined today" list predates `special` | open | Correct the documents against the code (Rule 67). |
| BL-005 | "use the latest list of special functions by NIST which is a continuation of Abramowitz and stegun" (2026-12-22) | in progress | DLMF 1.2.9 (2026-12-15) is the authority; audited function by function in `docs/reference/dlmf-coverage.md`. Rows BL-005a..f are what BL-002a..c does not already cover, each a new narrow module (Rules 64, 72). |
| BL-005a | q-functions: DLMF 17, 5.18, 18.27-18.28 | open | Start after BL-002a..c land. |
| BL-005b | remaining functions of DLMF 6-15 (Scorer, Lommel, Struve K/M, W(a,x), general P/Q of degree nu and order mu, conical, incomplete gamma variants, ...) | open | As above. |
| BL-005c | multivariate hypergeometric: DLMF 16 (Appell, Meijer G), 35, 36 | open | As above. |
| BL-005d | exact families over Q: DLMF 18 (Hahn, Wilson classes), 24, 25.15, 26, 27, 34 | open | As above. |
| BL-005e | elliptic, theta and modular: DLMF 19-23 | open | As above. |
| BL-005f | ODE-defined: DLMF 28 (rest), 29, 30 (rest), 31, 32, 33 (rest) | open | As above. |
| BL-006 | (found under BL-002d) `svd()` returned a wrong spectrum with NO error when squared column norms left the double range (entries near 1e100 or 1e-170) | done | Fixed on `main` (e540524) by exact power-of-two scaling; regression at scales 1e-300..1e300. |
| BL-007 | (found reviewing BL-002) the pre-existing real special functions returned wrong values as successes; the old tests used few, hand-picked points | done | Every function was swept against mpmath at generic, integer, half-integer, near-integer and boundary parameters, and the defects repaired on `main` (e540524): Struve H/L, Kelvin, incomplete F/E/Pi, zeta, eta, beta, Hurwitz zeta, polylog, Debye, Lambert W, Jacobi dn, theta, Bessel J/Y/I/K, digamma, polygamma, 1F1, 2F1, U, U(a,x), P_nu, Student t. |
| BL-008 | (found under BL-002b) `oblate_angular` refuses the ground state m = n = 0 from c near 10: the normalization S(0) is exponentially small and cancels | open | Needs another normalization route, for example matching at eta = 1. |
| BL-009 | "use a fuzz tester to also test each function add that as part of our code policy, implement a general fuzz tester that will be used to generate fuzz tests for our functions" (2026-12-22) | in progress | `nimblecas.fuzz`, `scripts/fuzz_tests.py`, Rule 76 and the fuzz tests of `nimblecas.special`, with the defects they found repaired: on branch `feat/fuzz`. |
| BL-010 | "every implementation should be fuzz tested" (2026-12-22) | open | The modules listed in `tests/fuzz/PENDING.txt` (176 on 2026-12-22). |
| BL-011 | "try testing on the olusmacmini machine to make sure you have full macos support" (2026-12-22) | in progress | Build and run the full ctest suite on macOS, natively. |
