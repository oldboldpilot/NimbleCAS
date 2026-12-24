# NimbleCAS Documentation

**Author:** Olumuyiwa Oluwasanmi

Welcome to the documentation hub for **NimbleCAS** — a high-performance,
modern Computer Algebra System in **C++23**. It combines exact symbolic algebra
(Joel S. Cohen's algorithms) with a high-performance numeric path (multi-register
SIMD, dense polynomial arithmetic) on a foundation of immutable copy-on-write
expression trees, railway-oriented error handling (`std::expected`), and
deterministic TBB/PPL parallelism. This page links to every documentation topic
in the repository.

## Overview & product

| Document | What it covers |
| :--- | :--- |
| [Product Requirement Document](PRD.md) | Product scope, vision, and mathematical/algorithmic goals. |
| [Roadmap](ROADMAP.md) | Technical architecture, module structures, and the implementation plan. |
| [README](../README.md) | Project summary, current status, and build entry points. |
| [Agent guide](../AGENTS.md) | Conventions, policy pointers, and workflow for AI coding agents contributing to this repo. |

## Getting started

| Document | What it covers |
| :--- | :--- |
| [Quickstart](QUICKSTART.md) | Prerequisites, build & test on Linux/macOS and Windows, the uv Python environment. |

## Task guides

Each guide names the module for a kind of problem, gives a table of problem, module and function,
and lists the limits of each module. The examples are copied from the tests.

| Guide | Problems |
| :--- | :--- |
| [Solve an equation](guides/solve-an-equation.md) | Polynomial roots, exact and numerical; systems of equations. |
| [Integrate and differentiate](guides/integrate-and-differentiate.md) | Symbolic and numerical integrals, derivatives, Taylor polynomials, limits. |
| [Linear algebra](guides/linear-algebra.md) | Determinants, solves, eigenvalues, decompositions, iterative solvers. |
| [Differential equations](guides/differential-equations.md) | ODEs, DAEs, PDEs, delay and stochastic equations. |
| [Number theory](guides/number-theory.md) | Primes, factoring, modular arithmetic, Diophantine equations, p-adic numbers. |
| [Statistics and simulation](guides/statistics-and-simulation.md) | Descriptive statistics, regression, tests, random numbers, Monte Carlo methods. |
| [Graphs and optimization](guides/graphs-and-optimization.md) | Graph algorithms, search, SAT and MaxSAT, constraints, linear programs. |
| [Geometry and topology](guides/geometry-and-topology.md) | Gröbner bases, algebraic curves, tensors, homology, persistence, knots, surfaces, homotopy. |
| [Physics](guides/physics.md) | Angular momentum, mechanics, quantum operators, orbits, nuclear, wave and statistical mechanics. |

## Architecture

| Document | What it covers |
| :--- | :--- |
| [Architecture overview](architecture/overview.md) | The module graph, COW data model, error model, `import std` strategy, and parallel strategy. |
| [Parallel tree computation](architecture/parallel-tree-computation.md) | Why tree manipulation parallelizes by construction; fork–join, grain control, determinism, hash-consing. |

## Module reference

The symbolic chain (`core → symbolic → {simplify, cache} → diff → vectorcalc`):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.core` | [core.md](reference/core.md) | `MathError`/`Result`, `make_error`, `CowPtr<T>`, `cache_line_size`, variant and environment helpers. |
| `nimblecas.railway` | [railway.md](reference/railway.md) | Steps over ranges and results that stop at the first error: `try_transform`, `try_fold`, `try_for_each`, `try_find_first`, `try_while`, `try_repeat`, `zip_results`, `unpacked`, `assign_to`, arithmetic operators on `Result<T>`. |
| `nimblecas.filter` | [filter.md](reference/filter.md) | Membership filters: binary fuse and xor filters for fixed sets, a cuckoo filter for sets that change. |
| `nimblecas.mvpoly` | [mvpoly.md](reference/mvpoly.md) | Sparse multivariate polynomials over $\mathbb{Q}[x_1,\dots,x_n]$ (`MvPoly`), exact division, and recursive Primitive PRS `mvgcd`. |
| `nimblecas.mvresultant` | [mvresultant.md](reference/mvresultant.md) | Multivariate polynomials in one chosen variable: coefficient lists, pseudo-division, contents, Ducos subresultants, resultants and discriminants over $\mathbb{Q}$. |
| `nimblecas.plugin` | [plugin.md](reference/plugin.md) | Thread-safe Dependency Injection (`PluginRegistry`, `IPlugin`) and RAII dynamic shared-library loader (`DynamicPlugin`) for decoupled, dynamically linked module plugins. |
| `nimblecas.port.special` | [plugin.md](reference/plugin.md) | Thin DI port interface (`ISpecialEvalPlugin`) decoupling consumers from `nimblecas.special`. |
| `nimblecas.port.sde` | [plugin.md](reference/plugin.md) | Thin DI port interface (`ISdePlugin`) decoupling consumers from `nimblecas.sde`. |
| `nimblecas.port.distributed` | [plugin.md](reference/plugin.md) | Thin DI port interface (`IDistributedExecutorPlugin`) decoupling consumers from distributed execution backends. |
| `nimblecas.port.dsp` | [plugin.md](reference/plugin.md) | Thin DI port interface (`IDspPlugin`) decoupling consumers from `nimblecas.dsp`. |
| `nimblecas.port.kalman` | [plugin.md](reference/plugin.md) | Thin DI port interface (`IKalmanPlugin`) decoupling consumers from `nimblecas.kalman`. |
| `nimblecas.port.mvpoly` | [plugin.md](reference/plugin.md) | Thin DI port interface (`IMvPolyPlugin`) decoupling consumers from `nimblecas.mvpoly`. |
| `nimblecas.port.sched` | [plugin.md](reference/plugin.md) | Thin DI port interface (`ISchedulerPlugin`) decoupling consumers from `nimblecas.taskdag_sched`. |
| `nimblecas.port.linear_solver` | [plugin.md](reference/plugin.md) | Thin DI port interface (`ILinearSolver`) for dense linear systems, decoupling consumers from `nimblecas.dense_solvers`. |
| `nimblecas.jit` | [jit.md](reference/jit.md) | Flat Polish Notation bytecode compiler & evaluator (`FlatPolishProgram`, ROADMAP §5). |
| `nimblecas.symbolic` | [symbolic.md](reference/symbolic.md) | Immutable `Expr` trees, node kinds, structural equality/hashing, `free_of`, `substitute`. |
| `nimblecas.expr_operators` | [expr_operators.md](reference/expr_operators.md) | Arithmetic operators for expressions and common questions about them. |
| `nimblecas.rewrite` | [rewrite.md](reference/rewrite.md) | Rewriting of expressions: rational normal form (`together`, `cancel`, `apart`), collection and coefficient lists, selected expansion (powers, logs, trig, complex parts), factoring, completing the square, simplification under assumptions, and comparison of simplified size. |
| `nimblecas.simplify` | [simplify.md](reference/simplify.md) | Cohen automatic simplification (ASAE): folding, identities, canonical order, like-term combination. |
| `nimblecas.expand` | [expand.md](reference/expand.md) | Algebraic expansion (§7.20): distribute products over sums and expand integer powers of sums via the multinomial theorem (capped), then simplify — the distributing companion `simplify` deliberately omits. |
| `nimblecas.cache` | [cache.md](reference/cache.md) | `ExprMemo` sharded concurrent hash-consing / memoization. |
| `nimblecas.diff` | [diff.md](reference/diff.md) | Symbolic differentiation with an elementary + special-function derivative table. |
| `nimblecas.series` | [series.md](reference/series.md) | Taylor series over `diff` + `simplify`: `taylor_coefficients` (`c_k = f^(k)(point)/k!`) and the truncated `taylor_polynomial`, overflow-checked `k!`. |
| `nimblecas.laplace` | [laplace.md](reference/laplace.md) | Table-driven symbolic Laplace transform `L{f(t)} = F(s)` by linearity over the elementary forms, simplified; `not_implemented` off-table. |
| `nimblecas.vectorcalc` | [vectorcalc.md](reference/vectorcalc.md) | Vector calculus over `diff`: gradient, divergence, curl, Laplacian, Jacobian, Hessian, directional / total derivatives. |
| `nimblecas.limits` | [limits.md](reference/limits.md) | Symbolic limits over `diff` + `simplify`: continuity substitution, iterated L'Hôpital for `0/0`, rational functions at `±∞`; a narrow decidable class — anything undecidable returns an honest `MathError`. |
| `nimblecas.tensor` | [tensor.md](reference/tensor.md) | Tensor calculus / differential geometry over `Q`: Christoffel symbols, covariant derivative, Riemann/Ricci/Einstein tensors, scalar curvature, geodesics, Laplace–Beltrami — exact symbolic via `diff`+`simplify`. |
| `nimblecas.forms` | [forms.md](reference/forms.md) | Exterior calculus over `Q`: p-forms, wedge `∧`, exterior derivative `d` (with `d²=0`), Hodge star `⋆` (Euclidean; `not_implemented` off it), interior product, closed/exact. |
| `nimblecas.reader` | [reader.md](reference/reader.md) | Text → `Expr` parser (the eval surface): precedence-climbing, exact-only (rationals never reals), round-trips `to_string`; malformed input → honest `MathError::syntax_error`. |
| `nimblecas.latex` | [latex.md](reference/latex.md) | Precedence-aware LaTeX math export: `to_latex(Expr)` rendering `\frac`/`\sqrt`, Greek letters, and function control words. |
| `nimblecas.evalnum` | [evalnum.md](reference/evalnum.md) | **Numerical** (IEEE-754 double) sampling companion to the exact `symbolic` engine: `eval_double(Expr, ...)` over a whitelisted elementary-function set; unbound symbol / unrecognised function / non-finite intermediate → honest `domain_error`, never a silent `0` or a propagated `NaN`. |
| `nimblecas.portable_math` | [portable_math.md](reference/portable_math.md) | Elementary functions in double precision that give the same bits on every platform, for reproducible randomized searches. |
| `nimblecas.special` | [special.md](reference/special.md) | **Numerical** A&S / NIST DLMF special functions and norms: all-branch `lambert_w(k, z)` + `wright_omega`, exponential/trigonometric integrals (A&S 5), `digamma`/`polygamma`/incomplete gamma & beta/`barnes_g` (A&S 6), `erfi`/`erfcx`/`dawson`/Fresnel/`faddeeva_w`/`voigt_profile` (A&S 7), Legendre & spherical harmonics (A&S 8), Bessel/Hankel/Airy/Kelvin/Struve (A&S 9–12), confluent & Gauss hypergeometric (A&S 13, 15), AGM/Carlson/incomplete elliptic/Jacobi/theta (A&S 16–18), parabolic cylinder (A&S 19), orthogonal polynomials (A&S 22), zeta/eta/beta/polylog/Clausen (A&S 23), probability CDFs/quantiles (A&S 26), Debye (A&S 27), and vector/matrix norms. |
| `nimblecas.theta_functions` | [theta_functions.md](reference/theta_functions.md) | Jacobi's theta functions and their derivatives for complex argument and lattice parameter, and Neville's theta functions (DLMF 20). |
| `nimblecas.riemann_theta` | [riemann_theta.md](reference/riemann_theta.md) | Theta functions of several variables (DLMF 21). |
| `nimblecas.elliptic_functions` | [elliptic_functions.md](reference/elliptic_functions.md) | Jacobi and Weierstrass elliptic functions of a complex argument (DLMF 22, 23). |
| `nimblecas.elliptic_integrals` | [elliptic_integrals.md](reference/elliptic_integrals.md) | Elliptic integrals of complex arguments, Carlson and Bulirsch forms (DLMF 19). |
| `nimblecas.bessel_complex_order` | [bessel_complex_order.md](reference/bessel_complex_order.md) | Bessel functions of complex order and argument, i_n^(2), Kelvin's functions of order nu (DLMF 10). |
| `nimblecas.struve_lommel` | [struve_lommel.md](reference/struve_lommel.md) | Struve, Lommel and associated Anger-Weber functions of complex order and argument (DLMF 11). |
| `nimblecas.scorer` | [scorer.md](reference/scorer.md) | The Scorer functions Gi and Hi and their derivatives for a complex argument (DLMF 9.12). |
| `nimblecas.parabolic_cylinder_w` | [parabolic_cylinder_w.md](reference/parabolic_cylinder_w.md) | The real parabolic cylinder functions W(a, x) and U-bar(a, x) (DLMF 12). |
| `nimblecas.legendre_general` | [legendre_general.md](reference/legendre_general.md) | Ferrers and associated Legendre functions of general degree and order, conical functions (DLMF 14). |
| `nimblecas.coulomb_functions` | [coulomb_functions.md](reference/coulomb_functions.md) | Coulomb functions H, f, h, s and c, repulsive and attractive (DLMF 33). |
| `nimblecas.mathieu_functions` | [mathieu_functions.md](reference/mathieu_functions.md) | Mathieu functions of real order and complex argument, second solutions, modified functions (DLMF 28). |
| `nimblecas.lame_functions` | [lame_functions.md](reference/lame_functions.md) | Lame functions (DLMF 29). |
| `nimblecas.spheroidal_functions` | [spheroidal_functions.md](reference/spheroidal_functions.md) | Spheroidal wave functions (DLMF 30). |
| `nimblecas.heun_functions` | [heun_functions.md](reference/heun_functions.md) | Heun functions (DLMF 31). |
| `nimblecas.confluent_heun` | [confluent_heun.md](reference/confluent_heun.md) | The four confluent forms of Heun's equation: solutions with given initial values and the one analytic at 0. |
| `nimblecas.painleve` | [painleve.md](reference/painleve.md) | Painleve transcendents (DLMF 32). |
| `nimblecas.painleve_transformations` | [painleve_transformations.md](reference/painleve_transformations.md) | Symmetries and Baecklund transformations of the Painleve equations II to VI. |
| `nimblecas.painleve_rational` | [painleve_rational.md](reference/painleve_rational.md) | Exact rational solutions of Painleve II and IV and their polynomials. |
| `nimblecas.wide_linear_ode` | [wide_linear_ode.md](reference/wide_linear_ode.md) | Continuation of solutions of second-order linear equations with polynomial coefficients, in 512 bits. |
| `nimblecas.wide_tridiagonal` | [wide_tridiagonal.md](reference/wide_tridiagonal.md) | Eigenvalues and eigenvectors of real tridiagonal matrices, in 512 bits. |
| `nimblecas.wide_dense` | [wide_dense.md](reference/wide_dense.md) | Small dense matrices of 512 bits: products, solutions, the Cholesky factor, rounding to doubles. |
| `nimblecas.wide_pencil` | [wide_pencil.md](reference/wide_pencil.md) | Eigenvalues of D + p M followed from p = 0 to a complex p, for the functions of DLMF 28 to 30 with complex parameters. |
| `nimblecas.modular_functions` | [modular_functions.md](reference/modular_functions.md) | The elliptic modular function, Klein's invariant and Dedekind's eta function (DLMF 23.15). |
| `nimblecas.eta_quotients` | [eta_quotients.md](reference/eta_quotients.md) | Eta quotients: weight, level, character, orders at the cusps, expansions. |
| `nimblecas.hypergeometric_functions` | [hypergeometric_functions.md](reference/hypergeometric_functions.md) | Kummer, Tricomi and Gauss hypergeometric functions and convergent pFq with complex parameters, in 512 bits with error bounds (DLMF 13, 15, 16). |
| `nimblecas.appell_functions` | [appell_functions.md](reference/appell_functions.md) | Appell's hypergeometric functions F1 to F4 of two variables, with complex parameters. |
| `nimblecas.meijer_g` | [meijer_g.md](reference/meijer_g.md) | Meijer's G-function for complex parameters and argument. |
| `nimblecas.matrix_argument_functions` | [matrix_argument_functions.md](reference/matrix_argument_functions.md) | Functions of a real symmetric matrix: multivariate gamma and beta, zonal polynomials, hypergeometric functions. |
| `nimblecas.diffraction_integrals` | [diffraction_integrals.md](reference/diffraction_integrals.md) | Integrals with coalescing saddles: the canonical integrals of the cuspoid catastrophes and their relatives. |
| `nimblecas.incomplete_gamma` | [incomplete_gamma.md](reference/incomplete_gamma.md) | Incomplete gamma and beta functions, generalized exponential, sine and cosine integrals with complex parameters (DLMF 6, 8). |
| `nimblecas.error_integrals` | [error_integrals.md](reference/error_integrals.md) | Repeated integrals of erfc, Fresnel and Voigt functions, the Goodwin-Staton integral (DLMF 7). |
| `nimblecas.q_functions` | [q_functions.md](reference/q_functions.md) | q-functions of complex arguments: q-gamma, q-exponential, basic hypergeometric series (DLMF 5.18, 17). |
| `nimblecas.q_polynomials` | [q_polynomials.md](reference/q_polynomials.md) | Exact q-analysis over Q and the orthogonal polynomials of the q-Hahn and Askey-Wilson classes (DLMF 17, 18.27, 18.28). |
| `nimblecas.q_products` | [q_products.md](reference/q_products.md) | Products in q-series as exact power series: Jacobi, quintuple and Rogers-Ramanujan identities. |
| `nimblecas.askey_scheme` | [askey_scheme.md](reference/askey_scheme.md) | Exact orthogonal polynomials over the rationals: the Askey scheme and the classical and shifted families. |
| `nimblecas.bernoulli_polynomials` | [bernoulli_polynomials.md](reference/bernoulli_polynomials.md) | Exact polynomials and numbers of Bernoulli and Euler, the generalized ones included. |
| `nimblecas.partition_functions` | [partition_functions.md](reference/partition_functions.md) | Exact counts of combinatorial analysis: restricted partitions, plane partitions and more. |
| `nimblecas.arithmetic_functions` | [arithmetic_functions.md](reference/arithmetic_functions.md) | Functions of number theory of DLMF 27 beyond those of `nimblecas.integers`. |
| `nimblecas.zeta_functions` | [zeta_functions.md](reference/zeta_functions.md) | The Hurwitz zeta function and its relatives for complex arguments. |
| `nimblecas.multiple_gamma` | [multiple_gamma.md](reference/multiple_gamma.md) | The Barnes G function and its relatives: hyperfactorial, double sine, double zeta, the constant of Glaisher and Kinkelin. |
| — | [dlmf-coverage.md](reference/dlmf-coverage.md) | Function-by-function coverage of the NIST DLMF (Version 1.2.9, 2026-12-15), the authority for the special-function catalogue: covered, in progress, missing. |
| — | [mathematica-coverage.md](reference/mathematica-coverage.md) | The 2456 functions of the Wolfram Language by area, and the GAMS classes: covered, partly, missing, outside the scope. |
| — | [discrete-coverage.md](reference/discrete-coverage.md) | Coverage of discrete mathematics by topic. |
| — | [taocp-coverage.md](reference/taocp-coverage.md) | Coverage of the algorithms of The Art of Computer Programming, volumes 1 to 4B. |

The runtime and numeric chain (`core → simd → polynomial → {polyexpr, ratpoly → {pfd → ratint, resultant → rothstein} → integrate}}`; `parallel`):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.parallel` | [parallel.md](reference/parallel.md) | Deterministic fork–join over TBB/PPL/serial; order-preserving tree combinators. |
| `nimblecas.byte_stream` | [byte_stream.md](reference/byte_stream.md) | Numbers and lists as bytes and back, with every length and index of the input checked. |
| `nimblecas.taskdag` | [taskdag.md](reference/taskdag.md) | Deterministic single-node task-DAG scheduler over `parallel`: an acyclic-by-construction `TaskGraph`, wavefront `serial_executor`/`local_parallel_executor` (bit-identical outputs), `TaskRegistry` and `add_named_task` for named ops, and deterministic error poisoning — a documented backend seam. |
| `nimblecas.task_batches` | [task_batches.md](reference/task_batches.md) | A problem cut into tasks for an executor, with every payload checked. |
| `nimblecas.taskdag_sched` | [taskdag_sched.md](reference/taskdag_sched.md) | Cost-aware, deterministic wavefront task scheduling over `taskdag`: three-tier cost resolution (`CostHint` → frozen `CostTable` → unknown), sanitized LPT ordering with variance risk margin (tie-break on ascending `TaskId`), and `cost_ordered_local_executor` (outputs bit-identical to `serial_executor`). |
| `nimblecas.taskdag_sgee` | [taskdag_sgee.md](reference/taskdag_sgee.md) | SGEE-backed distributed `Executor` backend (`SgeeDistributedExecutor`): coordinator-side level scheduling over SGEE's task broker queue, out-of-band result channel, binary codec ("NCDT"/"NCRT"), worker pump, and deterministic `FakeBrokerPort` (bit-identical outputs to `serial_executor`). Cross-process over gRPC, and against a 3-node Raft quorum with opt-in mTLS and leader failover. Payload-filtered leases plus a routing trailer close **affinity** routing end to end, without moving the memo key. |
| `nimblecas.simd` | [simd.md](reference/simd.md) | Runtime-dispatched elementwise SIMD kernels (AVX-512 → AVX2 → scalar): `float32` add/mul/axpy/Horner plus deterministic, bit-identical-across-ISAs **double** `exp_into` / `log_into` (≈1 ulp) backing the Monte-Carlo transcendentals. |
| `nimblecas.gpu` | [gpu.md](reference/gpu.md) | Optional CUDA GPU acceleration (opt-in `-DNIMBLECAS_CUDA=ON`): batch polynomial evaluation, batched matmul/FFT/Black-Scholes, and **`cg_csr`** (a conjugate-gradient solver over CSR sparse matrices — the GPU mirror of the CPU `krylov::cg`), plus portable Triton kernels. |
| Triton CSR SpMV | [triton-csr-spmv.md](reference/triton-csr-spmv.md) | GPU/Triton mirror of `krylov::csr_matvec` (`python/triton/csr_spmv.py`), an **ncu-tuned** rows-per-program kernel: matches `torch.sparse` to machine precision on the RTX 5090 and, after an `ncu`-guided occupancy fix (50→100 % occupancy, 35→85 % DRAM), runs at **~1162 GB/s fp64 (~68 % of peak, 2.7× the naïve kernel)**. Also records the reasoned decision **not** to ship a CPU SIMD `csr_matvec` (its fused-fma reduction can't be bit-identically vectorized by the elementwise-only `nimblecas.simd`). |
| `nimblecas.polynomial` | [polynomial.md](reference/polynomial.md) | Dense univariate `int64` polynomials: ring ops, gcd, square-free factorization, SIMD batch eval. |
| `nimblecas.modgcd` | [modgcd.md](reference/modgcd.md) | Brown's modular GCD for univariate Z[x]: Landau–Mignotte bound, Z_p[x] Euclidean GCD kernel, symmetric CRT merge, and trial-division verification. |
| `nimblecas.memo_dist` | [memo_dist.md](reference/memo_dist.md) | Content-addressed memoization for distributed execution ("distributed hash-consing"): a process-stable 128-bit `ContentKey` over canonical task bytes (deliberately NOT `std::hash`), the `DistributedMemo` interface, a sharded bounded `InProcessMemo`, and a durable append-only `FileMemo` that survives the process. Every hit is confirmed by a full-key byte comparison, so a fingerprint collision costs a lost entry and never a wrong answer. |
| `nimblecas.memo_postgres` | [memo_postgres.md](reference/memo_postgres.md) | A `DistributedMemo` backed by a PostgreSQL table, so a memo is shared by executors with no filesystem in common. OPT-IN behind `NIMBLECAS_POSTGRES` -- the only module with a third-party runtime dependency (libpq). Every transport failure is `distributed_error` and NEVER a miss; a fingerprint collision returns a miss, never the colliding value. |
| `nimblecas.modgcd_dist` | [modgcd_dist.md](reference/modgcd_dist.md) | Distributed driver for Brown's modular GCD over `Executor`: per-prime image tasks with bound literals, coordinator-local CRT merge, trial-division verification. |
| `nimblecas.ratpoly` | [ratpoly.md](reference/ratpoly.md) | Exact `Rational` and dense polynomials over `Q[x]`: division-with-remainder, monic Euclidean gcd. |
| `nimblecas.polyexpr` | [polyexpr.md](reference/polyexpr.md) | Bridge between `Expr` and `Polynomial`; polynomial gcd / square-free factor at the `Expr` level. |
| `nimblecas.pfd` | [pfd.md](reference/pfd.md) | Square-free partial-fraction decomposition over `Q[x]`: Yun factorization, Bezout split, base-`b` power expansion. |
| `nimblecas.ratint` | [ratint.md](reference/ratint.md) | Hermite reduction of `int A/B dx` over `Q`: exact rational part plus a square-free-denominator logarithmic integrand. |
| `nimblecas.resultant` | [resultant.md](reference/resultant.md) | Resultant and discriminant over `Q[x]` via the Euclidean remainder sequence: common-factor / repeated-root detection. |
| `nimblecas.rothstein` | [rothstein.md](reference/rothstein.md) | Rothstein–Trager logarithmic integration over `Q(x)`: the residue resultant `R(t) = res_x(D, A − t·D')`; `log_part` gives rational-residue logarithms of a square-free-denominator integrand, and `log_part_extended` (over `algnum`/`algpoly`) additionally expresses irrational/complex residues exactly as conjugate-sum `AlgebraicLogTerm` blocks over the extension field each irreducible resultant factor generates, with a mandatory completeness check. |
| `nimblecas.integrate` | [integrate.md](reference/integrate.md) | Rational-function integration capstone over `Q(x)`: Hermite reduction then Rothstein–Trager, assembling `int A/B dx = rational part + sum of residue-weighted logarithms` (`integrate_rational`, rational residues only) or the same with algebraic residues included exactly (`integrate_rational_extended`, mirroring `log_part_extended`). |
| `nimblecas.symint` | [symint.md](reference/symint.md) | Expr-level symbolic integration (§7.19): linearity, power rule, an elementary table (exp/sin/cos/atan/asin/…) with linear substitution, and a bridge to the exact rational integrator; every antiderivative differentiates back to the integrand, else `not_implemented`. |
| `nimblecas.risch` | [risch.md](reference/risch.md) | Risch integration: the transcendental exponential case through the polynomial Risch differential equation `solve_rde`, the error function for a quadratic exponent, and the named special-function antiderivatives (`Ei`, `li`, `Si`, `Ci`, `Shi`, `Chi`, `dilog`); every result is checked by differentiation, and `integral_class` reports elementary, special-function or non-elementary. |
| `nimblecas.matrix` | [matrix.md](reference/matrix.md) | Dense matrices over exact `Rational`: add/multiply/transpose/trace, exact determinant, `A x = b` solve, inverse, and rank via Gaussian / Gauss-Jordan elimination over `Q`. |
| `nimblecas.rational_tools` | [rational_tools.md](reference/rational_tools.md) | Small exact computations with rational numbers that several modules need. |
| `nimblecas.expression_ratio` | [expression_ratio.md](reference/expression_ratio.md) | Expressions read as rational numbers, linear forms and ratios of polynomials over Q, and rational numbers written as expressions. |
| `nimblecas.kronprod` | [kronprod.md](reference/kronprod.md) | Structured matrix products over exact `Rational` (§7.2): Kronecker product / sum, direct sum, Hadamard product, and column-major `vec`/`unvec` — all exact, with the mixed-product and `vec(AXB)=(Bᵀ⊗A)vec(X)` identities. |
| `nimblecas.qrschur` | [qrschur.md](reference/qrschur.md) | QR decomposition and real Schur form (§7.2): exact Gram–Schmidt orthogonal factorization over `Q` (QᵀQ diagonal, unit-diagonal R), plus numeric Householder QR and Francis real-Schur (orthes+hqr2) tagged numeric; residual-checkable, non-convergence → honest error. |
| `nimblecas.cheigen` | [cheigen.md](reference/cheigen.md) | Eigenvalues of complex matrices (§7.2) via the real 2n embedding: Hermitian → exact-real spectrum, skew-Hermitian → exact purely-imaginary via the `iM`-Hermitian reduction, general non-conjugate-closed → numeric; a conjugate-closed spectrum (unrecoverable from the embedding) → honest `not_implemented`. |
| `nimblecas.combinatorics` | [combinatorics.md](reference/combinatorics.md) | Overflow-checked `int64` counting — factorial, binomial, permutations, Catalan, Fibonacci, Stirling numbers — plus exact-`Rational` Bernoulli numbers (Akiyama–Tanigawa, `B_1 = -1/2`). |
| `nimblecas.orthopoly` | [orthopoly.md](reference/orthopoly.md) | Classical orthogonal polynomials over `Q[x]` (Chebyshev T/U, Legendre, Laguerre, physicists'/probabilists' Hermite) via their three-term recurrences. |
| `nimblecas.roots` | [roots.md](reference/roots.md) | Rational roots of a polynomial over `Q[x]` with multiplicity, via the rational root theorem plus deflation (the exact/closed-form layer beneath `solve`). |
| `nimblecas.scalar_root` | [scalar_root.md](reference/scalar_root.md) | A zero of a continuous function between two points where its signs differ. |
| `nimblecas.numerical_limits` | [numerical_limits.md](reference/numerical_limits.md) | Infinite sums and products, limits and derivatives of functions given as code. |
| `nimblecas.oscillatory` | [oscillatory.md](reference/oscillatory.md) | Integrals of oscillating functions, whose cost does not grow with the frequency. |
| `nimblecas.interval_arithmetic` | [interval_arithmetic.md](reference/interval_arithmetic.md) | Intervals of real numbers with outward rounding, and derivatives over them. |
| `nimblecas.interval_wavelets` | [interval_wavelets.md](reference/interval_wavelets.md) | Orthogonal wavelets on an interval with the edge filters of Cohen, Daubechies and Vial: no periodization, n numbers to n coefficients, no details for polynomials up to the ends. |
| `nimblecas.dual_tree` | [dual_tree.md](reference/dual_tree.md) | The dual-tree complex wavelet transform of signals and images, nearly unchanged by shifts, with six directions; the pairs of wavelet filters of Selesnick for any moments and flatness up to 12. |
| `nimblecas.dense_matrix` | [dense_matrix.md](reference/dense_matrix.md) | The dense matrix of doubles or complex doubles that the numerical modules share: entries, rows, products, transposes. |
| `nimblecas.dense_solvers` | [dense_solvers.md](reference/dense_solvers.md) | LU and Bunch-Kaufman with refinement, least squares of any rank, with constraints and bounds. |
| `nimblecas.qr_updates` | [qr_updates.md](reference/qr_updates.md) | A QR factorization that follows changes of its matrix: rows and columns that come and go, and changes of rank 1. |
| `nimblecas.grid_interpolation` | [grid_interpolation.md](reference/grid_interpolation.md) | Interpolation on grids in one to six variables: linear, spline and monotone. |
| `nimblecas.scattered_interpolation` | [scattered_interpolation.md](reference/scattered_interpolation.md) | Interpolation of scattered data in several variables, with an error from cross-validation. |
| `nimblecas.region_quadrature` | [region_quadrature.md](reference/region_quadrature.md) | Integrals over simplices, balls, spheres and boxes without a bound. |
| `nimblecas.parametric_bvp` | [parametric_bvp.md](reference/parametric_bvp.md) | Boundary value problems with unknown parameters, eigenvalues and conditions at inner points. |
| `nimblecas.sparse_newton` | [sparse_newton.md](reference/sparse_newton.md) | Sparse Jacobians by grouped differences, and Newton's method with them. |
| `nimblecas.sparse_stiff` | [sparse_stiff.md](reference/sparse_stiff.md) | Large stiff systems with sparse Jacobians, order 4, L-stable. |
| `nimblecas.certified_roots` | [certified_roots.md](reference/certified_roots.md) | All zeros of functions and systems in a box with proofs, and discs that hold the complex zeros of a polynomial. |
| `nimblecas.factor` | [factor.md](reference/factor.md) | Exact factorization of a polynomial over `Q` into irreducibles (§7.17): Yun square-free factorization then Kronecker's algorithm; feeds `solve` so reducible high-degree polynomials split into radical-solvable pieces. |
| `nimblecas.solve` | [solve.md](reference/solve.md) | Analytical equation solving (§7.21): exact closed-form roots by radicals for degree ≤ 4 (linear/quadratic/Cardano/Ferrari) after rational-root peeling and `factor` factorization over `Q`; only genuinely irreducible degree ≥ 5 factors resolve to companion-matrix eigenvalues via `numeigen`, each root tagged exact vs numeric. |
| `nimblecas.recurrence` | [recurrence.md](reference/recurrence.md) | Linear homogeneous constant-coefficient recurrences: characteristic polynomial over `Q[x]` and its rational roots via `roots` (rational-root case; irrational e.g. Fibonacci deferred). |
| `nimblecas.rsolve` | [rsolve.md](reference/rsolve.md) | Recurrences beyond rational roots: algebraic characteristic roots, inhomogeneous, systems, variable coefficients, matrix powering, Gosper summation, the master theorem. |
| `nimblecas.implicit` | [implicit.md](reference/implicit.md) | Implicit functions: derivatives and exact power series of y(x) with F(x, y) = 0, systems of two equations, Lagrange inversion. |
| `nimblecas.operator_method` | [operator_method.md](reference/operator_method.md) | Linear equations P(D) y = f with constant coefficients by the inverse operator, annihilators, exponential shift, Cauchy-Euler equations. |
| `nimblecas.complex` | [complex.md](reference/complex.md) | Exact complex numbers over `Q` — the Gaussian rationals `Q + Qi`: overflow-checked add/subtract/multiply/divide/conjugate/reciprocal and the exact squared modulus (modulus and argument omitted as irrational). |
| `nimblecas.algnum` | [algnum.md](reference/algnum.md) | Exact arithmetic in a simple algebraic extension field `Q(α) = Q[x]/(m)` for monic irreducible `m` (§7.1): represents irrational/complex algebraic numbers (√2, i, ∛2) exactly; extended-Euclid inverse, `norm`/`trace` via the multiplication map, irreducibility enforced at construction. The substrate for Jordan form over an extension field. |
| `nimblecas.algpoly` | [algpoly.md](reference/algpoly.md) | Dense univariate polynomials over a single algebraic extension field `L = Q(α)` (`AlgebraicPoly`, built on `algnum` + `ratpoly`): exact ring ops, Euclidean division, monic gcd, evaluation — the `L[x]` substrate for Rothstein–Trager over `Q(α)` (`rothstein`) and Jordan form over a splitting field (`jordan`). Field-mismatch is `domain_error`, never a silent coercion. |
| `nimblecas.stats` | [stats.md](reference/stats.md) | Exact descriptive statistics over the rationals: mean, sample/population variance and covariance, and the symmetric covariance matrix `Σ` (returned as a `nimblecas.matrix` `Matrix`, its diagonal each variable's variance). |
| `nimblecas.statbase` | [statbase.md](reference/statbase.md) | Real matrices, least squares, symmetric eigenvalues and tail probabilities for the statistics modules. |
| `nimblecas.regression` | [regression.md](reference/regression.md) | Generalized linear models, analysis of variance, multiple comparisons, robust, quantile and penalized regression. |
| `nimblecas.nonparametric` | [nonparametric.md](reference/nonparametric.md) | Rank tests, goodness of fit, exact tests, resampling, kernel density. |
| `nimblecas.robust_statistics` | [robust_statistics.md](reference/robust_statistics.md) | Samples with outliers: trimmed means, Hodges-Lehmann, Huber's proposal 2, MAD, S_n, Q_n, medcouple, Yuen's test, minimum covariance determinant. |
| `nimblecas.multivariate` | [multivariate.md](reference/multivariate.md) | Principal components, factor, canonical and discriminant analysis, MANOVA, clustering, mixtures, scaling. |
| `nimblecas.random_matrices` | [random_matrices.md](reference/random_matrices.md) | Random matrices: Gaussian, Wishart and Haar samples, eigenvalues for any beta, Tracy-Widom laws, level spacings, semicircle, Marchenko-Pastur, test of the largest eigenvalue. |
| `nimblecas.timeseries` | [timeseries.md](reference/timeseries.md) | ARIMA by exact likelihood, GARCH, smoothing, unit root tests, vector autoregression, decomposition, structural models. |
| `nimblecas.survival` | [survival.md](reference/survival.md) | Kaplan-Meier, log-rank, Cox, exponential and Weibull fits. |
| `nimblecas.bayes` | [bayes.md](reference/bayes.md) | Conjugate posteriors, predictive distributions, marginal likelihoods, credible intervals. |
| `nimblecas.experiment` | [experiment.md](reference/experiment.md) | Factorial and block designs, response surfaces, D-optimal exchange, power. |
| `nimblecas.lp` | [lp.md](reference/lp.md) | Exact-rational linear programming via single-phase Simplex: `maximize(A, b, c)` for `max c·x s.t. A x <= b, x >= 0` (`b >= 0`), Bland's rule anti-cycling, exact optimum / unbounded detection. |
| `nimblecas.ipm` | [ipm.md](reference/ipm.md) | Interior-point LP (§7.22): Mehrotra predictor–corrector primal–dual path-following for `min c·x s.t. A x = b, x >= 0` — the numerical (double-precision) companion to the exact Simplex, gap-certified to tolerance. |
| `nimblecas.conic_programming` | [conic_programming.md](reference/conic_programming.md) | Linear, second-order cone and semidefinite programs, with certificates. |
| `nimblecas.probdist` | [probdist.md](reference/probdist.md) | Probability distribution catalog (§7.7): exact symbolic MGF/PGF, mean, variance, moments and cumulants (via symbolic differentiation) for the standard families, plus Markov/Chebyshev/Cantelli/Chernoff tail inequalities. |
| `nimblecas.distributions` | [distributions.md](reference/distributions.md) | Numerical probability distributions: densities, both tails, quantiles, moments, variates and fits of 42 families. |
| `nimblecas.random_variables` | [random_variables.md](reference/random_variables.md) | Expected values, conditioning, joint laws, functions and combinations of random variables, characteristic functions, large deviations. |
| `nimblecas.processes` | [processes.md](reference/processes.md) | Stochastic processes: exact laws, derived quantities, simulated paths. |
| `nimblecas.statinfer` | [statinfer.md](reference/statinfer.md) | Inferential statistics & regression (§7.7.5): exact-rational OLS / ridge / weighted least squares via the normal equations, R², coefficient covariance, and a linear-fractional method of moments. |
| `nimblecas.hyptest` | [hyptest.md](reference/hyptest.md) | Hypothesis tests & MLE (§7.7): exact-rational χ²/F/ANOVA statistics and t²/z² exact squares (no fabricated p-values — critical-value comparison only), plus symbolic maximum-likelihood models (log-likelihood, score, Fisher information) and exact rational point estimates. |
| `nimblecas.probmethod` | [probmethod.md](reference/probmethod.md) | The Probabilistic Method (§7.18, Alon–Spencer): non-constructive existence proofs — first-moment / union-bound / second-moment arguments, the Lovász Local Lemma (symmetric via a rigorous rational enclosure `e_lo < e < e_hi` for a sound 3-way verdict; asymmetric exact), and BigInt Ramsey lower bounds. Sound certificates only; honest `not_certified`/`indeterminate`. |
| `nimblecas.probabilistic_bounds` | [probabilistic_bounds.md](reference/probabilistic_bounds.md) | The probabilistic method: alteration, Janson and Suen inequalities, entropy bounds, Talagrand, Freedman and Doob bounds. |
| `nimblecas.numeric` | [numeric.md](reference/numeric.md) | Floating-point polynomial root-finders (Newton, bisection, secant) with Horner `eval` / `eval_derivative`; standalone numeric solver depending only on `core`. |

The wide-arithmetic tower — lifting the `int64` overflow ceiling (`int64 Rational → int128 → bigint → bigrational`; `bigfloat`/`doubledouble`; big-backed consumers, including the algebraic bignum cluster `bigratpoly → {bigresultant, bigalgnum → bigalgpoly, bigfactor, bigmatrix → {bigeigen, bigfrobenius}} → bigsplitfield`):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.int128` | [int128.md](reference/int128.md) | Native `__int128` `Int128` + `Rational128` (~1.7·10³⁸), overflow-checked via `__builtin_*_overflow` — the tier between `int64` `Rational` and `BigInt`. |
| `nimblecas.bigint` | [bigint.md](reference/bigint.md) | Arbitrary-precision `BigInt` (sign-magnitude base-2³² limbs, Knuth Algorithm-D division) with `gcd`/`pow`/`modpow` for cryptography. |
| `nimblecas.bigrational` | [bigrational.md](reference/bigrational.md) | Exact unbounded rational `num`/`den` over `BigInt`, gcd-reduced with `den > 0`; infallible add/sub/mul, guarded divide/reciprocal/pow. |
| `nimblecas.bigdecimal` | [bigdecimal.md](reference/bigdecimal.md) | Exact base-10 scaled decimal (`BigInt` unscaled + `int32` scale) — the money type & boundary quantizer: semantic scale (`2.50` ≠ `2.5` by representation, `==` by value), seven explicit `Rounding` modes, no ambient context, `divide_exact` → `inexact` on non-terminating quotients. |
| `nimblecas.bigfloat` | [bigfloat.md](reference/bigfloat.md) | Arbitrary-precision software binary float on a `BigInt` mantissa; correctly-rounded add/mul/div/sqrt with guard/round/sticky ties-to-even. |
| `nimblecas.exact_green` | [exact_green.md](reference/exact_green.md) | Green functions of linear ordinary differential equations and systems, exactly and proved: initial, two-point, multipoint, periodic conditions, generalized ones, solutions. |
| `nimblecas.numerical_green` | [numerical_green.md](reference/numerical_green.md) | The same with variable coefficients in double precision, by multiple shooting; expansion in eigenfunctions. |
| `nimblecas.singular_green` | [singular_green.md](reference/singular_green.md) | Kernels with infinite or singular ends by special functions: Airy, oscillator, Legendre, radial parts in any dimension. |
| `nimblecas.free_green` | [free_green.md](reference/free_green.md) | Kernels in all of space in 1 to 100 dimensions: Laplace, Helmholtz, biharmonic, Riesz, heat, Schroedinger, waves, Klein and Gordon, telegraph, streams, crystals. |
| `nimblecas.tensor_green` | [tensor_green.md](reference/tensor_green.md) | Green tensors: Kelvin, elastic waves, Stokes, Brinkman, Oseen, a wall, a loaded surface. |
| `nimblecas.product_green` | [product_green.md](reference/product_green.md) | Half spaces, slabs, wave guides, rectangles, boxes, tori with values, slopes or films: heat kernels, Green functions for any wave number, plates, waves, solutions for data. |
| `nimblecas.round_green` | [round_green.md](reference/round_green.md) | Discs, balls, shells, their outsides, wedges and screens, cylinders, the sphere, clamped plates. |
| `nimblecas.planar_green` | [planar_green.md](reference/planar_green.md) | The plane by conformal maps: strips, sectors, ellipses, slits, polygons; harmonic functions and measure. |
| `nimblecas.layer_potentials` | [layer_potentials.md](reference/layer_potentials.md) | Single and double layers, fields from boundary data, boundary integral equations on smooth curves. |
| `nimblecas.particle_kernels` | [particle_kernels.md](reference/particle_kernels.md) | One quantum particle: the kernel of Mehler for any complex time in 1 to 100 dimensions, the Green function of Coulomb and its partial waves. |
| `nimblecas.field_propagators` | [field_propagators.md](reference/field_propagators.md) | Propagators of a free real scalar field: retarded, advanced, Feynman, Dyson, Wightman and Keldysh, in the vacuum and at a temperature. |
| `nimblecas.matsubara_sums` | [matsubara_sums.md](reference/matsubara_sums.md) | Exact symbolic sums over the frequencies of Matsubara, by residues. |
| `nimblecas.spectral_green` | [spectral_green.md](reference/spectral_green.md) | Green functions of many particles in equilibrium: spectral functions, densities of states, sums over frequencies, the components of Keldysh. |
| `nimblecas.point_interactions` | [point_interactions.md](reference/point_interactions.md) | Delta potentials on the line and centers of range zero in the plane and in space: Green functions, T-matrix, levels, scattering, the kernel of time. |
| `nimblecas.lattice_green` | [lattice_green.md](reference/lattice_green.md) | Tight-binding lattices in 1 to 3 dimensions with any hopping, graphene and diamond, closed forms by elliptic integrals, densities of states, the recursion of Haydock. |
| `nimblecas.lippmann_schwinger` | [lippmann_schwinger.md](reference/lippmann_schwinger.md) | Scattering by partial waves in momentum space, for nonlocal potentials and off the energy shell; amplitudes; the series of Born in space and on the line. |
| `nimblecas.dyson_series` | [dyson_series.md](reference/dyson_series.md) | Equations of Dyson and of Lippmann and Schwinger for matrices, the T-matrix, their series with the radius of convergence, and the series ordered in time. |
| `nimblecas.qr_updates` | [qr_updates.md](reference/qr_updates.md) | A QR factorization of doubles that follows changes of its matrix: rows and columns added or taken out, a change of rank one, without computing it anew. |
| `nimblecas.big_ball` | [big_ball.md](reference/big_ball.md) | Real numbers of any precision with a bound of their error, and the elementary functions of them. |
| `nimblecas.big_complex` | [big_complex.md](reference/big_complex.md) | Complex numbers of any precision with a proved bound of their error: arithmetic, exponential, logarithm, roots, powers, sine and cosine of multiples of pi, roots of unity. |
| `nimblecas.big_zeta` | [big_zeta.md](reference/big_zeta.md) | Gamma, log gamma, polygamma, and the zeta functions of Hurwitz (with derivatives), Riemann and Dirichlet, eta, beta, L-functions and the constants of Stieltjes, for complex arguments with any number of digits and a proved bound. |
| `nimblecas.euler_constants` | [euler_constants.md](reference/euler_constants.md) | Products over all primes of rational functions of 1/p with any number of digits and a proved bound: the constants of Artin, the twin primes, Stephens, Feller-Tornier, Landau, Murata, Mertens, Landau-Ramanujan and others, the prime zeta function, the constants of Glaisher-Kinkelin and Bendersky. |
| `nimblecas.hadamard_products` | [hadamard_products.md](reference/hadamard_products.md) | The Hadamard and Weierstrass factorization of an entire function given by a formula, exactly: constant, zeros at 0 and finitely many others, the polynomial Q, the genus and the families of zeros; its value with any number of digits; constant expressions as numbers with a bound. |
| `nimblecas.exact_complex` | [exact_complex.md](reference/exact_complex.md) | The numbers a + b i with rational parts of any size, polynomials with such coefficients and their quotients, exactly: division, common divisors, zeros by multiplicity, reversed polynomials, Taylor series. |
| `nimblecas.schur_interpolation` | [schur_interpolation.md](reference/schur_interpolation.md) | Nevanlinna-Pick interpolation by the algorithm of Schur, exactly: all functions of the unit disc into itself with given values and derivatives, Schur parameters, functions from parameters, finite Blaschke products, Frostman shifts. |
| `nimblecas.polynomial_zeros` | [polynomial_zeros.md](reference/polynomial_zeros.md) | All complex zeros of a polynomial with rational complex coefficients, with any number of digits, multiplicity and a proof for each; the zeros inside, on and outside the unit circle, decided exactly; the factor of the zeros inside. |
| `nimblecas.inner_outer` | [inner_outer.md](reference/inner_outer.md) | Inner-outer factorization of functions of the unit disc: exactly for rational functions, with values to any number of digits, and from values on the circle by the integral of Schwarz. |
| `nimblecas.barnes_functions` | [barnes_functions.md](reference/barnes_functions.md) | The zeta and gamma functions of Barnes of any order with any periods and the multiple sine functions, for complex arguments with any number of digits and a proved bound. |
| `nimblecas.big_elementary` | [big_elementary.md](reference/big_elementary.md) | The elementary functions of a complex number, powers, products and quotients to any number of bits, each part correctly rounded. |
| `nimblecas.elementary` | [elementary.md](reference/elementary.md) | Elementary functions of real and complex doubles, correctly rounded and with the same bits on every platform. |
| `nimblecas.fixed_integer` | [fixed_integer.md](reference/fixed_integer.md) | Unsigned integers of a fixed number of 64-bit words, without heap memory. |
| `nimblecas.widefloat` | [widefloat.md](reference/widefloat.md) | Real and complex numbers of 512 bits with elementary functions and Gamma. |
| `nimblecas.doubledouble` | [doubledouble.md](reference/doubledouble.md) | ~106-bit extended-precision float via error-free transforms; SIMD-batched `dd_sum`/`dd_dot`/`dd_poly` with bit-identical scalar == SIMD. |
| `nimblecas.bigcombinatorics` | [bigcombinatorics.md](reference/bigcombinatorics.md) | `BigInt`-backed factorial/binomial/multinomial/Catalan/Fibonacci/Stirling/Bell — the overflow-free counterpart to `combinatorics`. |
| `nimblecas.bigpowerseries` | [bigpowerseries.md](reference/bigpowerseries.md) | `Q[[x]]/(xᴺ)` truncated power series over `BigRational` — the exact/unbounded mirror of `powerseries`. |
| `nimblecas.bigmatrix` | [bigmatrix.md](reference/bigmatrix.md) | Dense matrix over `BigRational` with exact fraction-free **Bareiss** determinant + `from_matrix` promotion of an `int64` `Matrix`. |
| `nimblecas.bigeigen` | [bigeigen.md](reference/bigeigen.md) | Exact characteristic polynomial (Faddeev–LeVerrier) + rational eigenvalues over `BigRational` on `bigmatrix`; irrational/complex eigenvalues honestly omitted. |
| `nimblecas.bigresultant` | [bigresultant.md](reference/bigresultant.md) | Resultant & discriminant over `BigRational` via the Euclidean PRS — the overflow-free field-norm substrate for the bignum Trager path. |
| `nimblecas.bigalgnum` | [bigalgnum.md](reference/bigalgnum.md) | `BigNumberField`/`BigAlgebraicNumber` — number-field arithmetic over `BigRational` (residues mod a minimal polynomial); the unbounded mirror of `algnum`. |
| `nimblecas.bigalgpoly` | [bigalgpoly.md](reference/bigalgpoly.md) | `BigAlgebraicPoly` — dense polynomials over a `BigNumberField` (embed/divide/gcd/monic/evaluate); the unbounded mirror of `algpoly`. |
| `nimblecas.bigfrobenius` | [bigfrobenius.md](reference/bigfrobenius.md) | Minimal polynomial / invariant factors over `BigRational` via the Smith normal form of `x·I − A` — the unbounded mirror of `frobenius`. |
| `nimblecas.bigfactor` | [bigfactor.md](reference/bigfactor.md) | `factor_over_Q` over `BigRationalPoly` (Yun → Kronecker) — the overflow-free mirror of `factor`, `not_implemented` past its search budget. |
| `nimblecas.bigratpoly` | [bigratpoly.md](reference/bigratpoly.md) | Univariate polynomials with unbounded rational coefficients: arithmetic, division, gcd, evaluation, exact over Q. |
| `nimblecas.splitfield` | [splitfield.md](reference/splitfield.md) | Splitting-field construction over Q on `int64` rationals; `bigsplitfield` is its unbounded mirror. |
| `nimblecas.field_tower` | [field_tower.md](reference/field_tower.md) | Trager's factorization and the adjunction of roots, for 64-bit and exact number fields. |
| `nimblecas.bigsplitfield` | [bigsplitfield.md](reference/bigsplitfield.md) | Trager splitting-field construction over Q on `BigRational` — builds e.g. the degree-6 splitting field of `x^3−2` that the int64 `splitfield` overflows on. |

Reasoning & algorithmics (search / logic / constraints on the `parallel` runtime; regular workloads GPU-offloadable, irregular ones CPU/distributed):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.graph` | [graph.md](reference/graph.md) | Exact algorithms on explicit graphs: components, cuts, shortest paths, flows, matchings, colouring and clique with stated bounds, spanning tree counts, chromatic polynomial, isomorphism; answers carry certificates where they have one. |
| `nimblecas.graph_algorithms` | [graph_algorithms.md](reference/graph_algorithms.md) | Further graph algorithms: ranked and longest routes, schedules, cycles, cuts, dominators, closure, arborescences, Steiner trees. |
| `nimblecas.planar_graphs` | [planar_graphs.md](reference/planar_graphs.md) | Planar graphs: faces, duals, straight-line and convex drawings, triangulation, surfaces of higher genus. |
| `nimblecas.graph_operations` | [graph_operations.md](reference/graph_operations.md) | Operations on graphs: parts, unions, products, contractions, powers and matrices. |
| `nimblecas.graph_symmetry` | [graph_symmetry.md](reference/graph_symmetry.md) | Canonical forms, isomorphisms and automorphism groups of graphs, transitivity, Cayley graphs. |
| `nimblecas.subgraphs` | [subgraphs.md](reference/subgraphs.md) | Subgraphs that match a pattern, all embeddings, homomorphisms, cores and minors. |
| `nimblecas.named_graphs` | [named_graphs.md](reference/named_graphs.md) | Families of graphs and seventy graphs with a name. |
| `nimblecas.graph_polynomials` | [graph_polynomials.md](reference/graph_polynomials.md) | Tutte, chromatic, flow, reliability, matching and independence polynomials of graphs. |
| `nimblecas.graph_spectra` | [graph_spectra.md](reference/graph_spectra.md) | Spectra and characteristic polynomials of graphs, resistances, strong and distance regularity. |
| `nimblecas.graph_widths` | [graph_widths.md](reference/graph_widths.md) | Treewidth and pathwidth of graphs with proved bounds and decompositions. |
| `nimblecas.graph_connectivity` | [graph_connectivity.md](reference/graph_connectivity.md) | Disjoint routes, separators, blocks, edge-connected components, ears and strong orientations of graphs. |
| `nimblecas.graph_covers` | [graph_covers.md](reference/graph_covers.md) | Covers of graphs by edges, routes and cliques, feedback edges, greatest cuts. |
| `nimblecas.graph_measures` | [graph_measures.md](reference/graph_measures.md) | Measures of networks: distances, centralities, mixing, similarity of vertices, communities and cohesive groups. |
| `nimblecas.graph_enumeration` | [graph_enumeration.md](reference/graph_enumeration.md) | Lists of the routes, cycles and spanning trees of a graph; numbers of Euler circuits and arborescences. |
| `nimblecas.hypergraphs` | [hypergraphs.md](reference/hypergraphs.md) | Hypergraphs: duals, traces, transversals, packings, acyclicity, colourings, canonical forms. |
| `nimblecas.graph_classes` | [graph_classes.md](reference/graph_classes.md) | Recognition of classes of graphs, each with a certificate, and problems that are easy in them. |
| `nimblecas.search` | [search.md](reference/search.md) | Graph/tree search (BFS, DFS, IDDFS, Dijkstra, A*, IDA*, weighted A*, greedy, beam, bidirectional, tabu) + dynamic programming (edit-distance/LCS/knapsack) in recursive, iterative, and parallel forms. |
| `nimblecas.backtracking` | [backtracking.md](reference/backtracking.md) | Exhaustive search with pruning and budgets, branch and bound, exact cover, and the classical problems they solve. |
| `nimblecas.metaheuristics` | [metaheuristics.md](reference/metaheuristics.md) | Randomized and local search: annealing, evolution, swarms, CMA-ES, tours by 2-opt, Or-opt and ants. |
| `nimblecas.game_search` | [game_search.md](reference/game_search.md) | Game trees: minimax to proof-number search, Monte Carlo tree search, bandits, Gittins index, Sprague-Grundy values. |
| `nimblecas.sorting` | [sorting.md](reference/sorting.md) | Internal and external sorting, selection, merging, sorting networks, inversions. |
| `nimblecas.arithmetic_algorithms` | [arithmetic_algorithms.md](reference/arithmetic_algorithms.md) | Fast multiplication and division, radix conversion, unusual number systems, residues, Montgomery arithmetic, addition chains. |
| `nimblecas.classic_algorithms` | [classic_algorithms.md](reference/classic_algorithms.md) | Trees and forests on indices, Huffman codes, storage allocation models, Josephus, perfect shuffles, cycle finding, magic and Latin squares. |
| `nimblecas.string_search` | [string_search.md](reference/string_search.md) | Exact and approximate string matching, suffix structures, palindromes. |
| `nimblecas.search_structures` | [search_structures.md](reference/search_structures.md) | Searching: balanced trees, tries, hash tables, Bloom filters, disjoint sets, priority queues. |
| `nimblecas.spatial_index` | [spatial_index.md](reference/spatial_index.md) | Searching for points, intervals and records by several keys at once. |
| `nimblecas.tableaux` | [tableaux.md](reference/tableaux.md) | Hook lengths, Kostka numbers, the Robinson-Schensted-Knuth correspondence, jeu de taquin. |
| `nimblecas.combinatorial_generation` | [combinatorial_generation.md](reference/combinatorial_generation.md) | Lazy generation of tuples, permutations, combinations, partitions, trees and words, with ranks. |
| `nimblecas.random_tests` | [random_tests.md](reference/random_tests.md) | Classical random number generators, their theory with the spectral test, and statistical tests of random sequences. |
| `nimblecas.random_sampling` | [random_sampling.md](reference/random_sampling.md) | Samples, shuffles and draws from a list of weights. |
| `nimblecas.boolean_functions` | [boolean_functions.md](reference/boolean_functions.md) | Truth tables, covers, chains, binary decision diagrams, bit tricks. |
| `nimblecas.search_dist` | [search_dist.md](reference/search_dist.md) | Distributed graph algorithmics over `taskdag`: round-based frontier relaxation over `WireGraph` data under `min_plus` (shortest paths) and `max_min` (widest bottleneck) semirings; exact costs, SSSP/A*/BFS/Floyd-Warshall/MST/K-core/triangle counting, and quadratic SCC. |
| `nimblecas.planning` | [planning.md](reference/planning.md) | Classical SAS+ planning: delete-relaxation heuristics (`h_max` admissible, `h_add` sum, `h_ff` relaxed plan with preferred operators), optimal A* search, and satisficing greedy search with mandatory plan validation. |
| `nimblecas.planning_dist` | [planning_dist.md](reference/planning_dist.md) | Distributed SAS+ planning over `taskdag`: the coordinator owns the open and closed lists, workers expand and evaluate and own nothing. A* expands a whole f-layer per round, which is a legal A* order and so keeps OPTIMALITY -- the plan costs exactly what `astar_plan`'s does, though where several optima exist it may be a different one. Satisficing greedy search with a configurable beam; every plan replayed before it is returned. |
| `nimblecas.quaternion` | [quaternion.md](reference/quaternion.md) | Quaternions (exact and double), rotations, Euler angles, spherical interpolation; exact octonions. |
| `nimblecas.hypercomplex` | [hypercomplex.md](reference/hypercomplex.md) | Dual, split-complex and multicomplex numbers, multicomplex-step derivatives, Clifford algebras Cl(p,q,r). |
| `nimblecas.cayley_dickson` | [cayley_dickson.md](reference/cayley_dickson.md) | Algebras of dimension 2^n by doubling, sedenions and beyond, with any gamma, over Q, double and symbols. |
| `nimblecas.hypercomplex_products` | [hypercomplex_products.md](reference/hypercomplex_products.md) | The one product of octonions and doubled algebras, and the one of blades, over whole numbers. |
| `nimblecas.cayley_dickson_laws` | [cayley_dickson_laws.md](reference/cayley_dickson_laws.md) | Which laws a Cayley-Dickson algebra obeys, with counterexamples; zero divisors, annihilators, centre, nucleus, derivations. |
| `nimblecas.octonion_symmetry` | [octonion_symmetry.md](reference/octonion_symmetry.md) | The 30 Fano planes, the 480 octonion tables and their conversions, automorphisms of the octonions (G2), all zero divisors of the sedenions. |
| `nimblecas.hypercomplex_integers` | [hypercomplex_integers.md](reference/hypercomplex_integers.md) | Gaussian, Lipschitz, Hurwitz, Gravesian and octavian integers: division, common divisors, factors; formulas for products of sums of squares. |
| `nimblecas.clifford_algebra` | [clifford_algebra.md](reference/clifford_algebra.md) | Clifford algebras of any quadratic form with exact, double and symbolic coefficients: products, duals, inverses, outermorphisms, exponential. |
| `nimblecas.clifford_structure` | [clifford_structure.md](reference/clifford_structure.md) | Clifford algebras as matrix algebras over R, C and H, idempotents and spinor modules, the even subalgebra, Bott periodicity. |
| `nimblecas.gamma_matrices` | [gamma_matrices.md](reference/gamma_matrices.md) | Gamma matrices of any dimension up to 12 and signature, charge conjugation, Weyl and Majorana spinors, traces, Fierz identities. |
| `nimblecas.clifford_blades` | [clifford_blades.md](reference/clifford_blades.md) | Blades as subspaces, exact: factors, join, meet, projection, rejection, reflection. |
| `nimblecas.clifford_versors` | [clifford_versors.md](reference/clifford_versors.md) | The groups Pin and Spin, reflections, rotors, quaternions, logarithms of rotors and interpolation of motions. |
| `nimblecas.projective_algebra` | [projective_algebra.md](reference/projective_algebra.md) | Projective geometric algebra of space: planes, lines, points, distances, screws, motors, dual quaternions. |
| `nimblecas.conformal_algebra` | [conformal_algebra.md](reference/conformal_algebra.md) | Conformal geometric algebra of space: spheres, circles, point pairs, intersections, dilations, inversions. |
| `nimblecas.clifford_calculus` | [clifford_calculus.md](reference/clifford_calculus.md) | The vector derivative, monogenic functions, forms with a constant metric, Berezin integrals. |
| `nimblecas.weyl_algebra` | [weyl_algebra.md](reference/weyl_algebra.md) | Differential operators with polynomial coefficients in normal form: products, powers, adjoint, Fourier automorphism. |
| `nimblecas.mcp` | [mcp.md](reference/mcp.md) | Model Context Protocol server: agents search the functions, read their conditions and compute. Program `nimblecas_mcp`. |
| `nimblecas.stochastic_calculus` | [stochastic_calculus.md](reference/stochastic_calculus.md) | Symbolic stochastic calculus: Ito, Stratonovich and other integrals, generator, Fokker-Planck, Feynman-Kac, Girsanov, Lamperti, closed forms. |
| `nimblecas.moment_equations` | [moment_equations.md](reference/moment_equations.md) | Equations of the moments of a stochastic differential equation, exact or with a stated closure. |
| `nimblecas.sde_reduction` | [sde_reduction.md](reference/sde_reduction.md) | Nonlinear stochastic equations in one dimension that a change of variable makes linear. |
| `nimblecas.jump_calculus` | [jump_calculus.md](reference/jump_calculus.md) | Stochastic calculus with jumps: Levy triplets and exponents, equations with a compensated Poisson measure. |
| `nimblecas.malliavin` | [malliavin.md](reference/malliavin.md) | Malliavin calculus and Wiener chaos for polynomials in Brownian increments, exact over Q. |
| `nimblecas.rough_paths` | [rough_paths.md](reference/rough_paths.md) | Signatures and log-signatures of piecewise linear paths, exact over Q, and rough differential equations. |
| `nimblecas.fractional_brownian` | [fractional_brownian.md](reference/fractional_brownian.md) | Fractional Brownian motion: covariance, exact simulation, the integrals of Young and Wick-Ito. |
| `nimblecas.backward_sde` | [backward_sde.md](reference/backward_sde.md) | Backward stochastic differential equations in one dimension: closed forms, a grid scheme, least-squares Monte Carlo. |
| `nimblecas.manifold_sde` | [manifold_sde.md](reference/manifold_sde.md) | Stochastic differential equations on spheres, matrix groups and level sets. |
| `nimblecas.free_probability` | [free_probability.md](reference/free_probability.md) | Free probability: noncrossing partitions, free cumulants, R- and S-transforms, exact over Q. |
| `nimblecas.quantum_stochastic` | [quantum_stochastic.md](reference/quantum_stochastic.md) | Quantum stochastic calculus of Hudson and Parthasarathy, exact over Q(i). |
| `nimblecas.g_expectation` | [g_expectation.md](reference/g_expectation.md) | The G-expectation of Peng for a variance known only between two bounds. |
| `nimblecas.odesolve` | [odesolve.md](reference/odesolve.md) | Numerical initial and boundary value problems: explicit, stiff, DAE and symplectic solvers with dense output, events and sensitivities. |
| `nimblecas.linear_systems` | [linear_systems.md](reference/linear_systems.md) | Linear time-invariant systems: state-space, transfer and zero-pole-gain models, interconnection, poles and zeros, frequency and time responses, margins, norms, discretization and model reduction. |
| `nimblecas.control_design` | [control_design.md](reference/control_design.md) | Controller design: Riccati equations, pole placement, LQG, H2 and H-infinity synthesis, PID, predictive, nonlinear and adaptive control, identification. |
| `nimblecas.robust_control` | [robust_control.md](reference/robust_control.md) | H2 and H-infinity synthesis for any direct terms, continuous and discrete; the structured singular value for real, repeated and full blocks, at one matrix and over a range of frequencies. |
| `nimblecas.blocks` | [blocks.md](reference/blocks.md) | Block diagram parts: lookup tables, fixed point, state machines, enabled and triggered subsystems, models from text, sweeps and optimisation. |
| `nimblecas.fields` | [fields.md](reference/fields.md) | One-dimensional spatial components (heat rod, electrothermal, thermoelastic, cantilever, reaction-diffusion, spectral rod, liquid line) coupled to lumped pins. |
| `nimblecas.plate_fields` | [plate_fields.md](reference/plate_fields.md) | Two-dimensional conducting plates by linear triangles, coupled through pins: transient heat conduction, and steady port conductance matrices with an error estimate, as network parts. |
| `nimblecas.multiphysics` | [multiphysics.md](reference/multiphysics.md) | Coupled-physics components: magnetics, electrothermal, thermoelectric, piezo and fluid couplings, isothermal gas, kinetics, planar and spatial bodies, unit check. |
| `nimblecas.electronic_parts` | [electronic_parts.md](reference/electronic_parts.md) | Electronic components: zener diode, bipolar and field-effect transistors, controlled switch, thyristor, pulse width, half bridge, fuse, coupled coils, battery. |
| `nimblecas.mechanical_parts` | [mechanical_parts.md](reference/mechanical_parts.md) | Mechanical components: rack and pinion, gears with loss, planetary and differential gears, belts, play, friction, clutch, stops, sensors. |
| `nimblecas.tape` | [tape.md](reference/tape.md) | Expressions compiled into one program with shared subexpressions, forward-mode derivatives on it, emission of C++. |
| `nimblecas.simulation` | [simulation.md](reference/simulation.md) | Component and block models: flattening to differential-algebraic equations, index reduction, block ordering, simulation with events and sampled parts, linearization. |
| `nimblecas.cosimulation` | [cosimulation.md](reference/cosimulation.md) | Units that each solve their own equations and exchange signals at communication points, with orders 1 to 4, chosen steps and loops without delay. |
| `nimblecas.hybrid_automata` | [hybrid_automata.md](reference/hybrid_automata.md) | Modes with their own differential equations, guards and resets, composition by labels, runs, and automata as parts of a model. |
| `nimblecas.simulation` benchmarks | [simulation_benchmarks.md](reference/simulation_benchmarks.md) | Five published test problems (HIRES, OREGO, VDPOL, ROBER, transistor amplifier) run through `simulate`: correct digits and wall clock time at three tolerances; one run each, no comparison with other tools. |
| `nimblecas.simulation` coverage | [simulation-coverage.md](reference/simulation-coverage.md) | The block library (sources, sinks, continuous, discrete, discontinuities, logic, math, routing, subsystems, attributes, lookup tables, user functions, state machines) and the physical-domain elements, each marked provided, written, by hand, approximate or missing. |
| `nimblecas.multibody` | [multibody.md](reference/multibody.md) | Rigid bodies joined into mechanisms: Newton-Euler equations with spherical, revolute, universal, cylindrical, prismatic and fixed joints as constraints, unit-quaternion orientations, user-supplied loads; no contacts, friction or joint limits. |
| `nimblecas.thermofluid` | [thermofluid.md](reference/thermofluid.md) | Thermofluid properties (ideal gases and mixtures, saturated water and steam, moist air, heat exchanger effectiveness) and lumped gas, water, tank and exchanger components on `nimblecas.simulation`; saturation only for water, no choking or condensation. |
| `nimblecas.modelica` | [modelica.md](reference/modelica.md) | Import of a small stated subset of Modelica (connectors, models with parameters, variables, equations and `connect`) into `nimblecas.simulation` models; everything else is refused with its line. |
| `nimblecas.tensor_algebra` | [tensor_algebra.md](reference/tensor_algebra.md) | Tensor fields of any rank: algebra, curvature, covariant and Lie derivatives, changes of coordinates, three-valued zero test. |
| `nimblecas.zero_test` | [zero_test.md](reference/zero_test.md) | Is an expression identically 0, on the line or on an interval? Zero and nonzero are proofs, by the field of the expression and by balls of up to 4096 bits; undecided says to how many digits, at how many points. |
| `nimblecas.elementary_tower` | [elementary_tower.md](reference/elementary_tower.md) | Expressions as elements of a field in which all relations of exponentials, logarithms, circular functions, arctangents and roots are known, by the structure theorem of Risch. |
| `nimblecas.ball_evaluation` | [ball_evaluation.md](reference/ball_evaluation.md) | The value of an expression at rational points or over an interval, with a proved bound of its error and any number of bits; the sign of a value close to 0. |
| `nimblecas.diffgeom` | [diffgeom.md](reference/diffgeom.md) | Differential geometry of parametrized curves and surfaces. |
| `nimblecas.angular_momentum` | [angular_momentum.md](reference/angular_momentum.md) | Exact Clebsch-Gordan, 3j, 6j and 9j coefficients, Gaunt integrals, rotation matrices, Lande factors. |
| `nimblecas.quantum_states` | [quantum_states.md](reference/quantum_states.md) | Quantum states of finite dimension: density matrices, entropies, channels, entanglement measures, Lindblad evolution, fermions and bosons on modes, Dirac matrices and relativistic hydrogen. |
| `nimblecas.wave_mechanics` | [wave_mechanics.md](reference/wave_mechanics.md) | The Schroedinger equation: bound states, hydrogen, scattering and phase shifts, bands, WKB, perturbation series, time evolution. |
| `nimblecas.nuclear` | [nuclear.md](reference/nuclear.md) | Nuclear masses, decay networks, shell model, reaction kinematics and cross sections. |
| `nimblecas.statistical_mechanics` | [statistical_mechanics.md](reference/statistical_mechanics.md) | Ensembles, thermodynamics from a partition function, quantum gases, heat capacities, virial coefficients, Ising models. |
| `nimblecas.thermodynamics` | [thermodynamics.md](reference/thermodynamics.md) | Thermodynamics of a pure substance: relations between state variables, equations of state, phase equilibrium. |
| `nimblecas.thermal_cycles` | [thermal_cycles.md](reference/thermal_cycles.md) | Heat engines and refrigerators with their states, heats, work and efficiency. |
| `nimblecas.mixtures` | [mixtures.md](reference/mixtures.md) | Activity coefficients, vapour-liquid equilibrium, fugacities, chemical equilibrium of gases. |
| `nimblecas.heat_conduction` | [heat_conduction.md](reference/heat_conduction.md) | Heat conduction in solids: resistances, sources, fins, transients. |
| `nimblecas.heat_convection` | [heat_convection.md](reference/heat_convection.md) | Nusselt correlations with their ranges, tube friction, heat exchangers. |
| `nimblecas.heat_radiation` | [heat_radiation.md](reference/heat_radiation.md) | Blackbodies, view factors, exchange between diffuse gray surfaces. |
| `nimblecas.physical_units` | [physical_units.md](reference/physical_units.md) | Exact conversion of units, dimensions of expressions, the theorem of Buckingham. |
| `nimblecas.units` | [units.md](reference/units.md) | 401 units with exact sizes, prefixes, units of the user, reading and printing, mixed units, Buckingham's theorem. |
| `nimblecas.quantities` | [quantities.md](reference/quantities.md) | Exact numbers with units: arithmetic, functions of quantities, systems of units, simplification, dimensionless groups. |
| `nimblecas.level_units` | [level_units.md](reference/level_units.md) | Decibels with their references, neper, pH, magnitudes, musical intervals, sums of sources. |
| `nimblecas.homology` | [homology.md](reference/homology.md) | Exact Smith normal form; chain, simplicial and cubical complexes; homology and cohomology over Z, Q and Z/p; cup product. |
| `nimblecas.persistence` | [persistence.md](reference/persistence.md) | Filtrations, persistent homology and barcodes, diagram distances, discrete Morse theory, simplicial maps and degrees. |
| `nimblecas.knots` | [knots.md](reference/knots.md) | Planar diagrams and braids; Jones, Alexander and HOMFLY-PT polynomials, signature, Seifert matrix, knot group. |
| `nimblecas.surfaces` | [surfaces.md](reference/surfaces.md) | Classification of surfaces, group presentations with a budgeted triviality test, surgery homology, 4-manifold forms. |
| `nimblecas.homotopy` | [homotopy.md](reference/homotopy.md) | Simplicial sets, Steenrod squares, Hopf invariant, Hurewicz, Sullivan minimal models, table of homotopy groups of spheres. |
| `nimblecas.standard_library` | [standard_library.md](reference/standard_library.md) | Every function of NimbleCAS that text can call, bound automatically from the interfaces. |
| `nimblecas.function_arguments` | [argument_readers.md](reference/argument_readers.md) | Functions of one, two or three variables, complex functions and conditions read from text. |
| `nimblecas.space_arguments` | [argument_readers.md](reference/argument_readers.md) | Functions, fields, curves and surfaces of a point in space read from text. |
| `nimblecas.color_arguments` | [argument_readers.md](reference/argument_readers.md) | Colours read from and written as text. |
| `nimblecas.chart_arguments` | [argument_readers.md](reference/argument_readers.md) | Intervals of histograms read from and written as text. |
| `nimblecas.graph_arguments` | [argument_readers.md](reference/argument_readers.md) | Graphs read from and written as text: records of edges, matrices of weights. |
| `nimblecas.unit_arguments` | [argument_readers.md](reference/argument_readers.md) | Quantities and units read from and written as text. |
| `nimblecas.system_arguments` | [argument_readers.md](reference/argument_readers.md) | Transfer functions of linear systems read from and written as text. |
| `nimblecas.date_arguments` | [argument_readers.md](reference/argument_readers.md) | Dates read from and written as text. |
| `nimblecas.tensor_arguments` | [argument_readers.md](reference/argument_readers.md) | Tensors read from and written as text. |
| `nimblecas.root_arguments` | [argument_readers.md](reference/argument_readers.md) | Sums of square roots read from and written as text. |
| `nimblecas.solid_arguments` | [argument_readers.md](reference/argument_readers.md) | Polyhedra read from and written as text. |
| `nimblecas.link_arguments` | [argument_readers.md](reference/argument_readers.md) | Knots and links read from and written as text. |
| `nimblecas.library` | [library.md](reference/library.md) | Functions called by name with run-time values: text to values, checked arguments, evaluation of calls within expressions. |
| `nimblecas.catalog` | [catalog.md](reference/catalog.md) | Every exported function, searchable by meaning; the registry of areas and features; declarations that do the same. |
| `nimblecas.umbral` | [umbral.md](reference/umbral.md) | Umbral calculus over Q: delta operators, Sheffer, Appell and basic sequences, umbral composition, connection constants, Riordan arrays. |
| `nimblecas.stationary` | [stationary.md](reference/stationary.md) | Jacobi, Gauss-Seidel, SOR and SSOR iterations for sparse linear systems. |
| `nimblecas.fractional` | [fractional.md](reference/fractional.md) | Mittag-Leffler function, exact fractional power rule, discretised Riemann-Liouville, Caputo and Grunwald-Letnikov operators, fractional initial value problems. |
| `nimblecas.quadrature` | [quadrature.md](reference/quadrature.md) | Numerical integration with error estimates: adaptive Gauss-Kronrod on finite and infinite ranges, tanh-sinh for end singularities, principal values, boxes in 2 to 15 dimensions, and Gauss rules. |
| `nimblecas.eigensolve` | [eigensolve.md](reference/eigensolve.md) | Eigenvalues in double precision: Krylov-Schur, Lanczos, Jacobi-Davidson, LOBPCG, divide and conquer, spectrum slicing with inertia counts, polynomial and nonlinear problems, singular values and pseudospectra. |
| `nimblecas.collocation` | [collocation.md](reference/collocation.md) | Spectral methods in double precision: Gauss, Radau and Lobatto nodes, differentiation matrices, boundary value and eigenvalue problems (collocation, tau, Galerkin, ultraspherical), stiff periodic time stepping, sphere and disk bases, spectral elements, filters. |
| `nimblecas.sat` | [sat.md](reference/sat.md) | Boolean SAT: DPLL, CDCL (1-UIP learning), WalkSAT, GSAT, `solve_portfolio`, and distributed `solve_shard`. Complete solvers are worst-case exponential. |
| `nimblecas.maxsat` | [maxsat.md](reference/maxsat.md) | Weighted partial MaxSAT: three complete solvers (core-guided OLL, linear search with an adder circuit, branch and bound), local search, and the DIMACS WCNF format. A spent budget gives bounds, never a claimed optimum. |
| `nimblecas.sat_compile` | [sat_compile.md](reference/sat_compile.md) | CNF-to-source compiler: lowers formulas to C++23, CUDA C++, or Triton Python source text; complete bit-parallel exhaustive enumeration ($2^n$, $\le 63$ vars) vs incomplete WalkSAT stochastic local search (SKC, probSAT, Novelty+, AdaptNovelty+). |
| `nimblecas.sat_dist` | [sat_dist.md](reference/sat_dist.md) | Distributed SAT solving over `taskdag`: portfolio search and exact cube-and-conquer space partitioning; complete cluster-wide UNSAT proofs, verified over SGEE with models checked against original formulas. |
| `nimblecas.csp` | [csp.md](reference/csp.md) | Finite-domain constraint satisfaction: AC-3 arc consistency, backtracking, forward checking, parallel search, plus the declarative `WireCsp` form (eight constraint kinds) that can be serialised and compiled; `as_csp` converts back so the same problem runs through every solver. Linear constraints whose weighted sum could overflow are refused at validation rather than evaluated. |
| `nimblecas.csp_compile` | [csp_compile.md](reference/csp_compile.md) | CSP-to-source compiler: lowers a `WireCsp` to C++23, CUDA or Triton source text. Complete exhaustive enumeration of the mixed-radix assignment space (capped by `max_search_space`) vs incomplete `min_conflicts` local search, which reports UNKNOWN and never unsatisfiability. Backtracking is deliberately not emitted: pruning is a sequential dependency chain. Triton gets a batch conflict SCORER, not the walk. |
| `nimblecas.csp_dist` | [csp_dist.md](reference/csp_dist.md) | Distributed CSP over `taskdag`: fixing the first k variables partitions the assignment space EXACTLY, giving both a complete cluster-wide UNSAT proof and distributed model counting (the per-prefix counts sum to the total). Deterministic -- lowest-index prefix wins, so the answer equals `backtracking_search`'s for any executor; assignments verified against the original problem. |
| `nimblecas.logic` | [logic.md](reference/logic.md) | Logic programming: unification + SLD resolution + OR-parallel search under a depth/step budget (semi-decidable), plus negation as failure (`\+`) that reports floundering and budget-truncated negation as errors rather than answering unsoundly. |
| `nimblecas.logic_parser` | [logic_parser.md](reference/logic_parser.md) | ISO Prolog reader/writer: tokenizer (comments, quoted atoms, integer bases), extensible operator table (`op/3`), Pratt operator-precedence parser, and writer with an exact AST round-trip guarantee (`to_source`); float literals refused honestly as `not_implemented`. |
| `nimblecas.logic_index` | [logic_index.md](reference/logic_index.md) | First-argument clause indexing kernel for SLD resolution: batched FNV-1a functor probe across goals producing candidate bitmasks (key 0 wildcard); runtime CPU SIMD dispatch (AVX-512 → AVX2 → scalar) and CUDA GPU mirror, verified bit-identical. |
| `nimblecas.logic_compile` | [logic_compile.md](reference/logic_compile.md) | Prolog-to-source compiler: lowers deterministic, moded integer clauses to C++23, CUDA C++, or Triton Python source text with overflow-checked arithmetic, tail-call optimisation, and SIMD batching; refuses non-compilable subsets and unrepresentable widths. |
| `nimblecas.logic_dist` | [logic_dist.md](reference/logic_dist.md) | Distributed SLD resolution over `taskdag`: decomposes OR-branches into a task graph with a one-level fan-out limit, serialised as Prolog text with explicit `v(Name, Gen)` variable encodings; cuts/updates honestly delegated to serial solver, answers identical across executors. |
| `nimblecas.bitset` | [bitset.md](reference/bitset.md) | Word-parallel branchless fixed-capacity bitset — the CPU substrate for branchless/GPU-style regular workloads. |
| `nimblecas.bitcsp` | [bitcsp.md](reference/bitcsp.md) | Branchless bitset-domain AC-3 + three-bitmask N-queens (parallel result == serial). |

Differential equations (exact power-series over `Q`, except `sde` which is numerical):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.ode` | [ode.md](reference/ode.md) | Exact power-series solution of first-order ODE **systems** + higher-order via companion-system reduction. |
| `nimblecas.dde` | [dde.md](reference/dde.md) | Delay differential equations via the exact method of steps (piecewise polynomial per delay interval). |
| `nimblecas.sde` | [sde.md](reference/sde.md) | Stochastic DEs (Euler–Maruyama, Milstein, Heun, SRK, weak order-2 Platen (`weak_platen_rk2`), tamed Euler) on the counter-based RNG — **numerical**, per-path seeded for determinism; plus Merton jump-diffusion (`jump_euler_maruyama`, `merton_jumps`), a drift-implicit theta scheme (`theta_euler`/`jump_theta_euler` via `nlsolve`, `not_converged` on Newton failure), and an `EnsembleEstimate` reduction whose multi-path ensemble fans out over `parallel` bit-identically to serial. |
| `nimblecas.dae` | [dae.md](reference/dae.md) | Linear DAEs: index-1 semi-explicit + arbitrary-index via shuffle-algorithm index reduction, reduced onto `ode`. Exact over `Q`. |
| `nimblecas.daenl` | [daenl.md](reference/daenl.md) | **Nonlinear / higher-index** DAEs, three honesty tiers: `solve_semiexplicit_nonlinear_series` (exact power series over `Q` when `dg/dy` is a constant matrix and `f`/`g` use `+ * ^ exp ln`), `analyze_structure` (Pantelides-style structural index via `diff` + bipartite matching), and numerical index-1 implicit-Euler/BDF-2 stepping (`solve_nonlinear_dae`/`consistent_initial_values` via `nlsolve`). Out-of-grammar / higher-index / non-convergent cases are honest `not_implemented`/`not_converged`. |
| `nimblecas.pde` | [pde.md](reference/pde.md) | Linear (Cauchy–Kovalevskaya) + nonlinear (Adomian time-series) evolution PDEs + an exact 1-D Poisson/Dirichlet BVP. |
| `nimblecas.pde_analysis` | [pde_analysis.md](reference/pde_analysis.md) | Partial differential equations symbolically: classification, characteristics, reductions, fundamental solutions, Green's functions. |
| `nimblecas.rational_null_space` | [rational_null_space.md](reference/rational_null_space.md) | The null space of a rational matrix, exactly. |
| `nimblecas.pde_separation` | [pde_separation.md](reference/pde_separation.md) | Separation of variables, Sturm-Liouville problems, eigenfunction series on boxes, disks and balls. |
| `nimblecas.pde_symmetry` | [pde_symmetry.md](reference/pde_symmetry.md) | Lie point symmetries, conservation laws and Noether's theorem for one partial differential equation. |
| `nimblecas.sparse_solvers` | [sparse_solvers.md](reference/sparse_solvers.md) | Sparse linear systems of discretized differential equations: direct factorization, preconditioned Krylov methods, multigrid. |
| `nimblecas.finite_differences` | [finite_differences.md](reference/finite_differences.md) | Exact stencils, exact analysis of one-step schemes, solvers on rectangles for Poisson, heat, wave and reaction-diffusion equations. |
| `nimblecas.finite_elements` | [finite_elements.md](reference/finite_elements.md) | Finite elements on triangles and tetrahedra: meshes, elliptic, parabolic and wave equations, Stokes flow, elasticity, adaptive refinement. |
| `nimblecas.thermo_elasticity` | [thermo_elasticity.md](reference/thermo_elasticity.md) | Elasticity and heat conduction coupled both ways, in two and three dimensions, with an energy account. |
| `nimblecas.fluid_structure` | [fluid_structure.md](reference/fluid_structure.md) | A viscous fluid and an elastic body that touch, solved as one, with an energy account. |
| `nimblecas.finite_volumes` | [finite_volumes.md](reference/finite_volumes.md) | Finite volumes for hyperbolic systems in one and two dimensions: Riemann solvers, limited and WENO reconstructions. |
| `nimblecas.operator_theory` | [operator_theory.md](reference/operator_theory.md) | Operator theory: generation of semigroups, spectra of standard operators, product formulae, fractional powers, Fredholm index. |
| `nimblecas.perturbation` | [perturbation.md](reference/perturbation.md) | ADM / HPM / HAM perturbation methods, exact in `Q[[x]]/(xᴺ)` on the `powerseries` substrate. |
| `nimblecas.decomposition_methods` | [decomposition_methods.md](reference/decomposition_methods.md) | Adomian decomposition, homotopy perturbation and homotopy analysis for systems of any order with initial or boundary conditions, exact. |
| `nimblecas.pdeham` | [pdeham.md](reference/pdeham.md) | Homotopy Analysis Method with the ℏ convergence-control parameter for semilinear evolution PDEs `u_t = ν u_xx + c·u u_x + Σ a_p u^p` (§7): exact truncated `(Q[x])[[t]]` series; ℏ=−1 reduces to the ADM/HPM forward series, general ℏ selects a distinct exact deformation member. |
| `nimblecas.singpert` | [singpert.md](reference/singpert.md) | Singular perturbation (§7.4): leading-order matched asymptotic expansion (outer/inner/uniform composite) for the constant-coefficient boundary-layer problem `ε y'' + a y' + b y = 0`, `a > 0`. |

Additional linear algebra, numerics & simulation:

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.cmatrix` | [cmatrix.md](reference/cmatrix.md) | Dense matrices over the exact Gaussian rationals (`Complex` entries). |
| `nimblecas.matdecomp` | [matdecomp.md](reference/matdecomp.md) | LU decomposition + matrix structure predicates. |
| `nimblecas.bandsolve` | [bandsolve.md](reference/bandsolve.md) | Thomas + banded-LU direct solvers for tridiagonal/banded systems + parallel multi-RHS batch. |
| `nimblecas.matexp` | [matexp.md](reference/matexp.md) | Matrix exponential via Taylor / Padé / scaling-and-squaring. |
| `nimblecas.matrix_functions` | [matrix_functions.md](reference/matrix_functions.md) | Exact exp(tA) and f(A) over Q in closed form; numerical exponential, logarithm, roots, sign, trigonometric and phi functions, Frechet derivative, Magnus and Baker-Campbell-Hausdorff series. |
| `nimblecas.normal_forms` | [normal_forms.md](reference/normal_forms.md) | Canonical forms with transforming matrices: Smith and Hermite forms over Q[x], Smith-McMillan, Kronecker and Weyr forms, congruence. |
| `nimblecas.numeric_forms` | [numeric_forms.md](reference/numeric_forms.md) | Canonical forms in double precision: generalized Schur, CS and generalized singular value decompositions, Takagi, Williamson, structured reductions. |
| `nimblecas.eigen` | [eigen.md](reference/eigen.md) | Characteristic polynomial + rational eigenvalues/eigenvectors over `Q` (the `int64` tier `bigeigen` big-backs). |
| `nimblecas.svd` | [svd.md](reference/svd.md) | Singular value decomposition + polar decomposition over `matrix`/`eigen`/`qrschur`: **numeric** thin SVD via one-sided Jacobi and polar decomposition, plus an **exact-over-`Q`** slice — `gram_matrix` (`AᵀA`) and `exact_singular_value_squares` (rational `σ²` with multiplicity; irrational `σ²` honestly absent; no exact irrational `σ` is ever returned). |
| `nimblecas.frobenius` | [frobenius.md](reference/frobenius.md) | Rational (Frobenius) canonical form over `Q` (§7.2): invariant factors and minimal polynomial via the Smith normal form of `xI − A` over `Q[x]`, and the block-companion RCF — EXACT (needs no eigenvalues, unlike Jordan form); the transforming `P` is deliberately not returned. |
| `nimblecas.jordan` | [jordan.md](reference/jordan.md) | Jordan canonical form `A = P J P⁻¹` WITH the transforming `P` (§7.2): exact over `Q` when the characteristic polynomial splits (generalized-eigenvector chains), and over a quadratic extension `Q(α)` (via `algnum`) for a conjugate pair — e.g. `[[0,-1],[1,0]] → diag(i,-i)` over `Q(i)`; every `(J,P)` is verified `A·P == P·J` before return, degree-≥3/multi-quadratic factors build the general splitting field (`int64`, `not_implemented`/`overflow` past its envelope) or — via `jordan_form_bignum` on `bigsplitfield` — the same field **unbounded**, e.g. the degree-6 splitting field of `x³−2`. `jordan_structure` additionally recovers the exact-over-`Q` Jordan block-size structure (Segre characteristic) for **any** square rational matrix — irrational/complex eigenvalues included — with no extension field ever built, via a Rule-32 divisibility/partition-sum guard. |
| `nimblecas.numeigen` | [numeigen.md](reference/numeigen.md) | Numeric all-eigenvalue solver for real matrices: structure-aware dispatch (diagonal/triangular direct, Jacobi for symmetric, Francis double-shift real-Schur QR for general); `companion_eigenvalues` is the numeric polynomial root path under `solve`. |
| `nimblecas.dynamics` | [dynamics.md](reference/dynamics.md) | Equilibria, exact Routh–Hurwitz asymptotic stability, and rational equilibrium classification. |
| `nimblecas.floquet` | [floquet.md](reference/floquet.md) | Floquet theory: monodromy matrix, multipliers and exponents, the Floquet-Lyapunov factor, Hill and Mathieu equations, multipliers of periodic orbits. |
| `nimblecas.planar_systems` | [planar_systems.md](reference/planar_systems.md) | Planar systems: equilibria and their indices, the criteria of Bendixson, Dulac, Poincare-Bendixson and Lienard with proofs in exact arithmetic, behaviour at infinity, first integrals. |
| `nimblecas.bifurcation` | [bifurcation.md](reference/bifurcation.md) | Continuation of equilibria and periodic orbits, detection and location of bifurcations, normal form coefficients, branch switching, cusp and Bogdanov-Takens points. |
| `nimblecas.connecting_orbits` | [connecting_orbits.md](reference/connecting_orbits.md) | Homoclinic and heteroclinic orbits of a flow and the parameter values at which they exist, by multiple shooting. |
| `nimblecas.centre_manifold` | [centre_manifold.md](reference/centre_manifold.md) | Centre manifold reduction and Poincare-Birkhoff normal forms of polynomial fields and maps, exact and numeric. |
| `nimblecas.discrete_maps` | [discrete_maps.md](reference/discrete_maps.md) | Classical maps, periodic points, rotation numbers, the order of Sharkovskii, subshifts of finite type, kneading theory. |
| `nimblecas.chaos` | [chaos.md](reference/chaos.md) | Lyapunov spectra, Kaplan-Yorke, correlation and box counting dimensions, delay embedding, the 0-1 test. |
| `nimblecas.conley_morse` | [conley_morse.md](reference/conley_morse.md) | Morse decomposition of a map on a box grid with rigorous outer bounds. |
| `nimblecas.hamiltonian_systems` | [hamiltonian_systems.md](reference/hamiltonian_systems.md) | Symplectic integrators and Melnikov's function. |
| `nimblecas.fractals` | [fractals.md](reference/fractals.md) | Similarity dimension and attractors of iterated function systems; Mandelbrot and Julia membership that answers only when proved. |
| `nimblecas.powerseries` | [powerseries.md](reference/powerseries.md) | `Q[[x]]/(xᴺ)` truncated power series over `int64` `Rational`. |
| `nimblecas.laurent` | [laurent.md](reference/laurent.md) | Truncated Laurent series over `Q` (§7): a finite principal part plus a truncated Taylor tail with order-tracked arithmetic; exact `valuation`/`residue`, series inversion, and rational-function expansion about a pole. |
| `nimblecas.complex_expressions` | [complex_expressions.md](reference/complex_expressions.md) | Expressions of a complex variable: real and imaginary parts, the Cauchy-Riemann test, harmonic conjugates. |
| `nimblecas.singularities` | [singularities.md](reference/singularities.md) | Poles, essential singularities, residues and Laurent coefficients of expressions. |
| `nimblecas.contour_integrals` | [contour_integrals.md](reference/contour_integrals.md) | Integrals along paths, winding numbers, the argument principle, Rouche, real integrals by residues. |
| `nimblecas.conformal_maps` | [conformal_maps.md](reference/conformal_maps.md) | Moebius maps and the Riemann sphere, exact; the maps of Joukowski and of Schwarz and Christoffel. |
| `nimblecas.analytic_continuation` | [analytic_continuation.md](reference/analytic_continuation.md) | Continuation along paths, branch cuts, monodromy of algebraic functions. |
| `nimblecas.infinite_products` | [infinite_products.md](reference/infinite_products.md) | Infinite products: closed forms, values, the products of Euler, Weierstrass and Blaschke. |
| `nimblecas.entire_growth` | [entire_growth.md](reference/entire_growth.md) | Order, type, genus and exponent of convergence of entire functions, decided exactly from an expression, its coefficients or its zeros. |
| `nimblecas.euler_products` | [euler_products.md](reference/euler_products.md) | Euler products over the primes: the prime zeta function, constants of Mertens, twin primes, Artin, Landau-Ramanujan. |
| `nimblecas.mittag_leffler` | [mittag_leffler.md](reference/mittag_leffler.md) | Partial-fraction expansions of meromorphic functions with given principal parts. |
| `nimblecas.blaschke_maps` | [blaschke_maps.md](reference/blaschke_maps.md) | Finite Blaschke products as maps of the disc, the Pick matrix, the theorem of Nevanlinna and Pick. |
| `nimblecas.gauge_scales` | [gauge_scales.md](reference/gauge_scales.md) | Gauge functions of a small parameter: exact order, expansions in them, order comparison, dominant balance. |
| `nimblecas.reduction_formulae` | [reduction_formulae.md](reference/reduction_formulae.md) | Reduction formulae for powers of circular and hyperbolic functions and their products with powers, exponentials and logarithms, also with symbolic n; Wallis integrals. |
| `nimblecas.parameter_integrals` | [parameter_integrals.md](reference/parameter_integrals.md) | Integrals with a parameter: Leibniz's rule with moving limits, closed forms, Feynman's technique. |
| `nimblecas.delay_systems` | [delay_systems.md](reference/delay_systems.md) | Systems of delay equations with several, variable and state-dependent delays, neutral ones too, with an error estimate. |
| `nimblecas.delay_stability` | [delay_stability.md](reference/delay_stability.md) | Characteristic roots with multiplicity and stability of linear delay equations. |
| `nimblecas.convex_gauge` | [convex_gauge.md](reference/convex_gauge.md) | The Minkowski gauge, support function and polar set of convex sets, exact; corners and facets. |
| `nimblecas.pade` | [pade.md](reference/pade.md) | Padé `[m/n]` rational approximant of a power series (exact-rational Toeplitz solve). |
| `nimblecas.contfrac` | [contfrac.md](reference/contfrac.md) | Continued fractions (§7): simple CF of a rational (Euclidean) with convergents, the eventually-periodic CF of √D, and the Viskovatov C-fraction of a power series — exact over `Q`/`ℤ`, honest `not_implemented` on a zero pivot. |
| `nimblecas.constants` | [constants.md](reference/constants.md) | Arbitrary-precision π/e/γ/ln2/ln10/√2/golden/Catalan as `BigFloat`. |
| `nimblecas.symconst` | [symconst.md](reference/symconst.md) | Named mathematical-constant `Expr` **leaves** (π, e, γ, φ) + a numeric-evaluation bridge to `constants`. |
| `nimblecas.numbertheory` | [numbertheory.md](reference/numbertheory.md) | Extended GCD, `mod_inverse`, Miller–Rabin, `next_prime`, CRT, Jacobi — crypto number-theory over `BigInt`. |
| `nimblecas.finite_field` | [finite_field.md](reference/finite_field.md) | Finite fields GF(p^n): arithmetic, orders, logarithms, irreducible polynomials, factoring of polynomials over them. |
| `nimblecas.table_field` | [table_field.md](reference/table_field.md) | Small finite fields with tables, whose elements are plain numbers. |
| `nimblecas.coding_theory` | [coding_theory.md](reference/coding_theory.md) | Error-correcting codes: linear, cyclic and convolutional codes and their decoders. |
| `nimblecas.designs` | [designs.md](reference/designs.md) | Block designs, finite geometries, difference sets and Hadamard matrices. |
| `nimblecas.matroids` | [matroids.md](reference/matroids.md) | Matroids: independence in vectors, graphs and elsewhere, and the greedy algorithm. |
| `nimblecas.posets` | [posets.md](reference/posets.md) | Finite partially ordered sets and lattices. |
| `nimblecas.automata` | [automata.md](reference/automata.md) | Finite automata, regular expressions, context-free grammars and Turing machines. |
| `nimblecas.integer_programming` | [integer_programming.md](reference/integer_programming.md) | Integer programming: branch and cut in exact arithmetic, knapsacks, bins, coins. |
| `nimblecas.extremal_combinatorics` | [extremal_combinatorics.md](reference/extremal_combinatorics.md) | Extremal combinatorics: Turan and Ramsey numbers, Kruskal-Katona, sunflowers. |
| `nimblecas.graph_realization` | [graph_realization.md](reference/graph_realization.md) | Graphs with given degrees, codes of labelled trees, edge colouring. |
| `nimblecas.computational_geometry` | [computational_geometry.md](reference/computational_geometry.md) | Plane geometry with integer points: hulls, closest pairs, triangulations, Voronoi diagrams. |
| `nimblecas.root_sums` | [root_sums.md](reference/root_sums.md) | Exact sums of square roots with rational coefficients: an ordered field. |
| `nimblecas.square_roots` | [square_roots.md](reference/square_roots.md) | Expressions of square roots, nested ones included, in one form for each value. |
| `nimblecas.plane_geometry` | [plane_geometry.md](reference/plane_geometry.md) | Exact points, lines, segments, circles and angles with coordinates in Q and roots. |
| `nimblecas.triangle_geometry` | [triangle_geometry.md](reference/triangle_geometry.md) | Exact triangles: from sides and angles, measures, 17 centres, circles, barycentric coordinates, conjugates. |
| `nimblecas.polygon_geometry` | [polygon_geometry.md](reference/polygon_geometry.md) | Exact areas, moments, winding numbers and enclosing circles of polygons. |
| `nimblecas.plane_regions` | [plane_regions.md](reference/plane_regions.md) | Exact regions of the plane with straight sides: union, intersection, difference, holes, parts and measures. |
| `nimblecas.conics` | [conics.md](reference/conics.md) | Exact conics: kinds, axes, foci, tangents, poles and polar lines, intersections. |
| `nimblecas.plane_maps` | [plane_maps.md](reference/plane_maps.md) | Exact maps of the plane: motions, similarities, affine and projective maps. |
| `nimblecas.space_maps` | [space_maps.md](reference/space_maps.md) | Exact affine maps of space: motions with axis, mirror and angle, similarities, images of solids. |
| `nimblecas.quadrics` | [quadrics.md](reference/quadrics.md) | Exact quadrics of space: kinds, centres, axes, sections, polar planes, lines on them. |
| `nimblecas.space_geometry` | [space_geometry.md](reference/space_geometry.md) | Exact geometry of space: planes, lines, spheres, tetrahedra, angles. |
| `nimblecas.polyhedra` | [polyhedra.md](reference/polyhedra.md) | Exact polyhedra: hulls, uniform solids, duals, volumes and moments. |
| `nimblecas.combinatorial_classes` | [combinatorial_classes.md](reference/combinatorial_classes.md) | How many objects of each size there are, from the way they are built. |
| `nimblecas.sequence_alignment` | [sequence_alignment.md](reference/sequence_alignment.md) | Alignments with scores: global, local, affine gaps, several sequences. |
| `nimblecas.association_rules` | [association_rules.md](reference/association_rules.md) | Frequent, closed and maximal item sets, and rules with confidence and lift. |
| `nimblecas.evolutionary_trees` | [evolutionary_trees.md](reference/evolutionary_trees.md) | Neighbour joining, tree metrics, fewest changes, splits and their distance. |
| `nimblecas.cryptographic_protocols` | [cryptographic_protocols.md](reference/cryptographic_protocols.md) | Key exchange, commitments, proofs of knowledge, shared secrets. |
| `nimblecas.permutation_group` | [permutation_group.md](reference/permutation_group.md) | Permutation groups: Schreier-Sims, order and membership, classes, Sylow subgroups, series, character tables, cycle index and Polya counting. |
| `nimblecas.abelian_group` | [abelian_group.md](reference/abelian_group.md) | Finitely generated abelian groups and their homomorphisms, modules over Q[x]. |
| `nimblecas.galois` | [galois.md](reference/galois.md) | Galois groups of irreducible polynomials over Q up to degree 5, solvability by radicals. |
| `nimblecas.numberfield` | [numberfield.md](reference/numberfield.md) | Rings of integers of number fields, ideals, factorization of primes, class groups and units of quadratic fields. |
| `nimblecas.integers` | [integers.md](reference/integers.md) | Primality with certificates, factoring, arithmetic functions, roots and logarithms modulo m. |
| `nimblecas.diophantine` | [diophantine.md](reference/diophantine.md) | Hermite form, linear systems, Pell and binary quadratic equations, sums of squares, coins, Dirichlet characters and Gauss sums, LLL. |
| `nimblecas.padic` | [padic.md](reference/padic.md) | p-adic numbers with precision tracking, Hensel lifting, roots, exp and log, Hilbert symbols, Hasse-Minkowski. |
| `nimblecas.groebner` | [groebner.md](reference/groebner.md) | Groebner bases over Q: membership with certificates, elimination, operations on ideals, dimension, zero-dimensional systems, implicitization. |
| `nimblecas.algebraic_geometry` | [algebraic_geometry.md](reference/algebraic_geometry.md) | Plane curves (singularities, intersection multiplicity, genus, conics) and elliptic curves over Q and F_p. |
| `nimblecas.rng` | [rng.md](reference/rng.md) | Counter-based parallel RNG (Threefry) + splitmix64 seeding — partition-independent / thread-count-independent draws. |
| `nimblecas.mcmc` | [mcmc.md](reference/mcmc.md) | Metropolis–Hastings MCMC on the parallel RNG; per-chain seed `splitmix64(seed ^ chain)`. |
| `nimblecas.montecarlo` | [montecarlo.md](reference/montecarlo.md) | Monte Carlo integration / estimation + sample statistics — numerical. |
| `nimblecas.graphics` | [graphics.md](reference/graphics.md) | Scenes of primitives (paths, text, images, groups, clips) written as SVG, PNG, PDF and TikZ without a library; the same bytes on every platform. |
| `nimblecas.plot` | [plot.md](reference/plot.md) | Charts and function plots: scales and ticks, statistical charts, contour, field, complex, polar; poles and jumps are breaks. |
| `nimblecas.space_plot` | [space_plot.md](reference/space_plot.md) | Plots and charts in space with hidden surfaces: surfaces, curves, level sets, fields, solids, bars. |
| `nimblecas.charts` | [charts.md](reference/charts.md) | Charts of data: bars, waterfall, bubbles, rings, radar, ternary, fits, quantiles, densities, dendrograms, tables, calendars, prices, word clouds. |
| `nimblecas.field_plots` | [field_plots.md](reference/field_plots.md) | Plots of vector fields and complex functions: stream lines, line integral convolution, moved nets, conformal nets, Mandelbrot and Julia sets. |
| `nimblecas.control_plots` | [control_plots.md](reference/control_plots.md) | The figures of control theory: Bode plots with margins and asymptotes, Nyquist and Nichols plots, singular values, root loci with asymptotes and damping lines, poles and zeros; in continuous and discrete time. |
| `nimblecas.animation` | [animation.md](reference/animation.md) | Figures that move: frames from a parameter, written as animated SVG or animated PNG, or as a sheet on one page. |
| `nimblecas.diagram` | [diagram.md](reference/diagram.md) | Graph drawing under six layouts, one without crossings, expression trees, state machines, commutative, block, Feynman and circuit diagrams, Venn, Gantt, tree map and Sankey; DOT and Mermaid export. |
| `nimblecas.knot_diagrams` | [knot_diagrams.md](reference/knot_diagrams.md) | Knots and links drawn from their planar diagrams, with exactly their crossings. |
| `nimblecas.phase_diagrams` | [phase_diagrams.md](reference/phase_diagrams.md) | Phase diagrams of a pure substance and of a mixture of two: melting lenses, eutectic and peritectic points, gaps of miscibility, azeotropes. |
| `nimblecas.model_diagrams` | [model_diagrams.md](reference/model_diagrams.md) | Simulation models as block diagrams and networks. |
| `nimblecas.draw` | [draw.md](reference/draw.md) | Plots and diagrams with plain arguments, such as plot(sin(x), x, 0, 10), callable from text, documents and the MCP server. |
| `nimblecas.svgplot` | [svgplot.md](reference/svgplot.md) | In-core standalone SVG-string plotter (line/scatter/function; exact data → pixel mapping). |
| `nimblecas.quantum` | [quantum.md](reference/quantum.md) | Exact non-commutative operator algebra (ROADMAP §7.15): operators, commutators/Jacobi, Dirac bra/ket, dagger adjoint, `normal_form` canonicalizer. |

Applied linear algebra & operators (exact over `Q` unless noted):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.matstruct` | [matstruct.md](reference/matstruct.md) | Structured matrices + exact `LDL^T`/Cholesky/rational-Hessenberg factorizations; block builders & predicates. |
| `nimblecas.lie` | [lie.md](reference/lie.md) | Matrix Lie algebras: bracket, structure constants, Killing form, exponential map, truncated Lie transforms/series. |
| `nimblecas.krylov` | [krylov.md](reference/krylov.md) | Krylov methods: exact-over-`Q` conjugate gradient (SPD) + rational Arnoldi/Lanczos; numerical GMRES/MINRES/BiCGSTAB/CG (matrix-free via `MatVec`, including a sparse `csr_matvec` factory) — the true residual is always recomputed at exit, `converged == false` is an honest result, and an indefinite input is never reported as converged. |
| `nimblecas.semigroup` | [semigroup.md](reference/semigroup.md) | Functional analysis + C₀-semigroups (finite-dim): resolvent, spectrum, `e^{tA}`, Cauchy problem, Hille–Yosida, Sylvester/Lyapunov. |

Variational & analytical mechanics (exact symbolic):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.calcvar` | [calcvar.md](reference/calcvar.md) | Calculus of variations: Euler–Lagrange, Beltrami, holonomic/non-holonomic constraints, Lagrange multipliers. |
| `nimblecas.mechanics` | [mechanics.md](reference/mechanics.md) | Hamiltonian mechanics: Legendre transform, canonical equations, Poisson brackets (also modulo adjoined radicals), phase space, action-angle; the Kepler problem with L, the Laplace–Runge–Lenz vector and its so(4)/so(3,1) closure. |
| `nimblecas.astrodynamics` | [astrodynamics.md](reference/astrodynamics.md) | Numerical two-body astrodynamics: Kepler's equation for every eccentricity, element sets, universal-variable propagation with its transition matrix, Lambert's problem with multiple revolutions, impulsive transfers, porkchop grids, flybys, relative motion, shadow, visibility, orbit design and Walker constellations. |
| `nimblecas.astro_time` | [astro_time.md](reference/astro_time.md) | Time scales (UTC with leap seconds, TAI, TT, TDB, UT1) and Julian dates, IAU 2006/2000B Earth orientation, sidereal time, geodetic, topocentric, ecliptic and galactic coordinates, low-precision ephemerides of the Sun, Moon and planets. |
| `nimblecas.orbit_perturbations` | [orbit_perturbations.md](reference/orbit_perturbations.md) | Spherical-harmonic gravity, third bodies, drag, radiation pressure and relativity; Cowell, Encke and Gauss propagation, Lagrange's equations, mean elements, orbital lifetime and SGP4 checked against its published verification set. |
| `nimblecas.orbit_determination` | [orbit_determination.md](reference/orbit_determination.md) | Gibbs, Herrick-Gibbs, Gauss, Laplace and double-r orbit determination, batch least squares with covariance, and extended and unscented filtering of an orbit. |
| `nimblecas.attitude` | [attitude.md](reference/attitude.md) | The attitude of a spacecraft from directions, at one time and filtered with gyroscopes. |
| `nimblecas.attitude_control` | [attitude_control.md](reference/attitude_control.md) | The rotation of a spacecraft with wheels, torques from outside, pointing, and turns from rest to rest. |
| `nimblecas.three_body` | [three_body.md](reference/three_body.md) | The restricted three-body problem: libration points, zero-velocity curves, Lyapunov and halo orbits, stability indices and manifolds; symplectic N bodies, Hill's problem and Edelbaum's estimate. |
| `nimblecas.regularisation` | [regularisation.md](reference/regularisation.md) | Kustaanheimo-Stiefel and Levi-Civita variables, the Sundman change of time, and perturbed propagation through close approaches and collisions. |
| `nimblecas.orbit_families` | [orbit_families.md](reference/orbit_families.md) | Multiple shooting, continuation of periodic families with bifurcations, invariant tori and manifold connections in the restricted three-body problem |
| `nimblecas.low_thrust` | [low_thrust.md](reference/low_thrust.md) | Low-thrust transfers: Q-law feedback and minimum-energy control by collocation |
| `nimblecas.bounded_thrust` | [bounded_thrust.md](reference/bounded_thrust.md) | Transfers with an engine of bounded thrust: the least fuel in a given time and the least time, from the necessary conditions of Pontryagin. |
| `nimblecas.celestial` | [celestial.md](reference/celestial.md) | Celestial mechanics / astrodynamics, composed from the engine: Kepler e-series (Bessel), equation of the centre, f and g, Stumpff, elements↔state, CR3BP (Jacobi, exact L4/L5, algebraic L1–L3, Routh), J2 averaging + Lagrange/Delaunay, Clohessy–Wiltshire STM, Δv crossovers as algebraic numbers, rigid-body spin stability, C++/LaTeX export. |

Numerical methods & solvers:

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.interpolation` | [interpolation.md](reference/interpolation.md) | Exact polynomial interpolation over `Q`: Lagrange, Newton divided differences, barycentric, Neville, Hermite. |
| `nimblecas.splines` | [splines.md](reference/splines.md) | Exact piecewise-polynomial geometry over `Q`: natural/clamped/periodic cubic splines, Hermite/PCHIP, Bézier (de Casteljau/Bernstein), B-splines (Cox–de Boor), rational-weight NURBS. |
| `nimblecas.optimize` | [optimize.md](reference/optimize.md) | Numerical unconstrained optimization: gradient descent, Newton, BFGS/L-BFGS, CG, Nelder–Mead, Kelley implicit filtering. |
| `nimblecas.nlsolve` | [nlsolve.md](reference/nlsolve.md) | Kelley iterative solvers for `F(x)=0`: Newton/Broyden/Newton–Krylov(JFNK)/Anderson/Levenberg–Marquardt (numerical). |
| `nimblecas.extrapolation` | [extrapolation.md](reference/extrapolation.md) | Sequence acceleration: Richardson, Romberg, Aitken Δ², Wynn ε — exact over `Q` for rational data, else numerical. |
| `nimblecas.pdenum` | [pdenum.md](reference/pdenum.md) | Numerical PDEs: FDM/FEM/FVM exact-over-`Q` discretizations + solves; method-of-lines; Crank–Nicolson (numerical). |
| `nimblecas.spectral` | [spectral.md](reference/spectral.md) | Spectral methods: exact Legendre/Chebyshev Galerkin + coefficient differentiation; numerical collocation/Fourier; DG/SEM. |
| `nimblecas.fft` | [fft.md](reference/fft.md) | Numeric O(n log n) FFT (§7.3): radix-2 Cooley–Tukey + Bluestein chirp-z for arbitrary lengths, inverse FFT, and FFT-based convolution — the numeric transform companion to the exact `spectral` tooling. |
| `nimblecas.dsp` | [dsp.md](reference/dsp.md) | DSP filter design & filtering (numerical): windowed FIR, bilinear Butterworth/Chebyshev-I IIR biquads, Direct Form II filtering, `freqz`. |
| `nimblecas.transforms` | [transforms.md](reference/transforms.md) | Any-length and n-dimensional DFT, DCT/DST I-IV, Hartley, chirp-z, Goertzel, sliding and non-uniform DFT, analytic signal, fractional Fourier, NTT and exact convolution, Walsh-Hadamard, correlation (numerical except NTT). |
| `nimblecas.filters` | [filters.md](reference/filters.md) | Windows, IIR (Butterworth, Chebyshev I/II, elliptic, Bessel) and FIR (window, least squares, certified Parks-McClellan) design, conversions, Jury stability, stateful and zero-phase filtering, resampling, filter banks. |
| `nimblecas.spectra` | [spectra.md](reference/spectra.md) | Periodogram, Welch, multitaper, Lomb-Scargle, coherence, AR models, MUSIC/ESPRIT/Capon, STFT with exact inversion, Wigner-Ville, reassignment, cepstrum, mel, line spectral pairs. |
| `nimblecas.adaptive` | [adaptive.md](reference/adaptive.md) | LMS, NLMS, affine projection, inverse-QR RLS, Wiener, Kalman smoother, matched filter and detectors, AM/FM/PM, ASK/PSK/QAM/OFDM with exact bit error rates. |
| `nimblecas.wavelet_design` | [wavelet_design.md](reference/wavelet_design.md) | Exact spline biorthogonal pairs, moments, dyadic values, Sobolev regularity, lifting factorization, any-length and stationary transforms, thresholding, best basis. |
| `nimblecas.ztransform` | [ztransform.md](reference/ztransform.md) | Symbolic unilateral Z-transform (`z_transform`) and exact rational inverse (`inverse_ztransform`) over $\mathbb{Q}(z)$. |
| `nimblecas.kalman` | [kalman.md](reference/kalman.md) | State estimation (numerical): Linear Kalman Filter (Joseph form), Extended Kalman Filter (EKF), and Unscented Kalman Filter (UKF). |

Signal processing & uncertainty:

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.wavelets` | [wavelets.md](reference/wavelets.md) | Wavelet transforms: Haar exact over `Q`; Daubechies/Symlets/Coiflets/biorthogonal/CWT numerical; DWT/SWT/packets/lifting. |
| `nimblecas.qmc` | [qmc.md](reference/qmc.md) | Quasi-Monte Carlo: exact low-discrepancy points (Van der Corput/Halton/Sobol/lattice) + RQMC + adaptive integration. |
| `nimblecas.compsense` | [compsense.md](reference/compsense.md) | Compressed sensing: exact-over-`Q` basis pursuit (via the LP dual), mutual coherence; numerical OMP/CoSaMP/IHT. |

Analysis, control & stochastic processes:

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.analysis` | [analysis.md](reference/analysis.md) | Condition number (κ₁/κ_∞ exact), convergence tests, Lyapunov equation/stability (exact), Lyapunov exponent (numerical). |
| `nimblecas.control` | [control.md](reference/control.md) | Control systems: transfer-function/state-space, controllability/observability, Routh/Hurwitz/Kharitonov/Nyquist/Lyapunov stability, Bode. |
| `nimblecas.inteq` | [inteq.md](reference/inteq.md) | Integral equations: Fredholm/Volterra (linear + nonlinear), separable-kernel exact reduction, Neumann/Picard, ADM/HPM/HAM. |
| `nimblecas.stochastic` | [stochastic.md](reference/stochastic.md) | Stochastic processes: Markov-chain stationary distribution + hitting times (exact), WSS autocovariance, Yule–Walker, PSD. |
| `nimblecas.hmm` | [hmm.md](reference/hmm.md) | Discrete hidden Markov models exact over `Q`: Forward/Backward, posteriors (smoothing), Viterbi, Baum–Welch; `forward_scaled` numerical alternative; honest `overflow` at the int64 ceiling. |
| `nimblecas.smc` | [smc.md](reference/smc.md) | Sequential Monte Carlo (numerical): bootstrap particle filters, multinomial/systematic/stratified/residual resampling, ESS, variance reduction — deterministic via counter-based RNG, honest statistical estimates. |

Financial mathematics (exact-over-`Q` where closed-form, numerical/statistical where not):

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.finance` | [finance.md](reference/finance.md) | A comprehensive financial-function suite with a **two-tier honesty contract**: Tier A exact over `Q` (PV/FV/PMT/IPMT/PPMT/CUMIPMT/CUMPRINC/NPV/FVSCHEDULE/depreciation/EFFECT/annuities) returning `Result<BigRational>`; Tier B numerical (NPER/RATE/IRR/XIRR/MIRR, bonds, rate roots) via a bracketed Brent solver returning `not_converged` not a bogus root — exact over `Q`, never claimed bit-identical to a double-precision result; fluent `CashflowSchedule`/`TvmProblem` builders. |
| `nimblecas.currency` | [currency.md](reference/currency.md) | Exact FX: tagged `Money` (over `BigDecimal`), an exchange-rate **graph** with BFS cross-rate pathfinding, triangular-arbitrage detection (exact over `Q`), and covered-interest-parity forwards — a missing route → `not_implemented` (never a fabricated rate), cross-currency `Money` addition → `domain_error`. |
| `nimblecas.marketdata` | [marketdata.md](reference/marketdata.md) | Provider-agnostic market-data ingestion: one normalised model (`Quote`/`Bar`/`BarSeries`/`OptionQuote`/`OptionChain`/`RateQuote`) plus a thin adapter per provider (**Yahoo Finance / Alpha Vantage / Alpaca**) mapping each provider's JSON into it via the vendored **fastjson** (fastestjsoninthewest, Rule 37) — adding a provider is one enum value + one adapter. Exact proleptic-Gregorian epoch calendar, a fluent/composable/reusable `Feed` façade, and a strict honesty contract (malformed JSON → `syntax_error`, missing/wrong-typed field → `domain_error`, unwired path → `not_implemented`; never a fabricated quote). |
| `nimblecas.pricing` | [pricing.md](reference/pricing.md) | Derivatives pricing (numerical/statistical): Black-Scholes + full & extended Greeks (analytic oracle), Kamrad-Ritchken trinomial trees (European/American/Bermudan), reproducible partition-independent Monte Carlo (European + Asian with geometric control variate), Longstaff-Schwartz American MC, Black-76/digitals/barriers, composable `Portfolio`, and SVG plotting — MC returns estimate + standard error and is bit-reproducible under a fixed seed. |
| `nimblecas.analytics` | [analytics.md](reference/analytics.md) | Portfolio & risk analytics (numerical/statistical): returns, summary stats, Sharpe/Sortino/Treynor/information ratios, beta/alpha, drawdown, historical + Gaussian VaR/CVaR, and mean-variance optimization (min-variance/tangency/efficient frontier via Cholesky) — non-PD covariance → `domain_error`, division-by-zero-std refused, never `±inf`. |
| `nimblecas.portfolio` | [portfolio.md](reference/portfolio.md) | Integrated portfolio analytics over [`analytics`](reference/analytics.md): a one-call `analyze()` **risk report** (Sharpe/Sortino/Treynor/Jensen-α/β/max-drawdown/historical + parametric VaR/CVaR) and a **robust Markowitz optimizer** — global-minimum-variance / tangency / efficient frontier via **diagonal ridge regularization (Σ+λI)** and an **LU-with-partial-pivoting** solver that stays well-posed on ill-conditioned or singular sample covariance. |
| `nimblecas.fixedincome` | [fixedincome.md](reference/fixedincome.md) | Fixed-income sensitivities & odd-period pricing over [`finance`](reference/finance.md): DV01/PV01, duration-from-price, effective & key-rate durations; `cfdates`/`cfamounts` dated cashflows; COUPPCD/COUPNCD/COUPDAYBS/COUPDAYS/COUPDAYSNC (with `bs + nc == full`); ODDFPRICE/ODDFYIELD/ODDLPRICE/ODDLYIELD (matching `bond_price` bit-for-bit on 30/360); PRICEMAT/YIELDMAT/ACCRINTM; continuous Z-spread; simple↔compound / nominal converters; FRN valuation and level-payment amortization. |
| `nimblecas.yieldcurve` | [yieldcurve.md](reference/yieldcurve.md) | Term-structure toolkit reusing [`finance`](reference/finance.md) dates: pillar `Curve` (linear-on-zero / log-linear-on-DF interpolation, continuous/annual/semiannual/k-per-year compounding), `zero2disc`/`disc2zero`/`zero2fwd`/`fwd2zero`, par↔zero exact inverses, bootstrapping (`zbtprice`/`zbtyield`), Nelson-Siegel & Svensson fits, and a Hull-White trinomial short-rate lattice calibrated to the input curve by Arrow-Debreu induction — with callable-bond backward induction and an option-adjusted-spread (OAS) solver on that lattice. No-extrapolation → `domain_error`, non-convergent fit/OAS → `not_converged`. |
| `nimblecas.futures` | [futures.md](reference/futures.md) | Futures & forwards (numerical): the cost-of-carry model `F = S·e^{bT}` (carry `b = r − q + u − y`), discrete-income forwards, basis + contango/backwardation, implied cost-of-carry / convenience yield, off-market forward value, MtM P&L, notional/tick arithmetic; plus a **composable, fluent strategy layer** — signed `FuturesLeg` + reusable `FuturesStrategy` with named builders (outright, calendar spread, inter-commodity/crack-crush spread, long/short hedge, cash-and-carry) — futures==forward only under deterministic rates, outright P&L reported as truthfully unbounded. |
| `nimblecas.optstrat` | [optstrat.md](reference/optstrat.md) | Composable option trading strategies over [`pricing`](reference/pricing.md): signed `StrategyLeg`s (call/put/underlying) + `OptionStrategy` with an **exact piecewise-linear expiry-P&L analytics engine** (net premium debit/credit, max profit, max loss, all breakevens; unbounded directions reported truthfully). Named builders for the full zoo — covered call, protective put, collar, bull/bear call & put spreads, straddle, strangle, strip/strap, call & iron butterfly, call & iron condor, box, risk reversal, ratio — plus aggregate Black-Scholes Greeks via a pricing bridge. |
| `nimblecas.exotics` | [exotics.md](reference/exotics.md) | Exotic-option pricing over [`pricing`](reference/pricing.md): Cox-Ross-Rubinstein binomial (European/American + escrowed discrete dividends), Reiner-Rubinstein analytic single barriers (8 types + rebate), Goldman-Sosin-Gatto lookback, a Crank-Nicolson/Rannacher finite-difference PDE (Thomas/PSOR), and Margrabe/Kirk/Geske/chooser/basket via a Drezner bivariate-normal CDF — reusing the counter-based RNG and Black-Scholes core, never NaN/inf. |
| `nimblecas.riskextra` | [riskextra.md](reference/riskextra.md) | Extended risk & annuity toolkit over [`rng`](reference/rng.md): `corr2cov`/`cov2corr`, lower partial moments, exponentially-weighted moments, Cholesky-correlated simulation, a box-constrained mean-variance frontier (active-set QP), Rockafellar-Uryasev CVaR-optimal weights over a self-contained two-phase simplex, AMORLINC/AMORDEGRC depreciation, and continuous-compounding EFFECT/NOMINAL + `amortize`/`pay_per`/`pay_odd`/`pay_uni`. |
| `nimblecas.fxstrat` | [fxstrat.md](reference/fxstrat.md) | Currency strategies (numerical): Garman-Kohlhagen FX options (reusing [`pricing`](reference/pricing.md)), covered-interest-parity forwards & forward points, the covered-interest-arbitrage mispricing, and a fluent `CarryTrade` whose breakeven exit spot is exactly the CIP forward (uncovered interest parity). |
| `nimblecas.bondstrat` | [bondstrat.md](reference/bondstrat.md) | Bond portfolio construction & relative value (exact weighting algebra over [`finance`](reference/finance.md) durations): weighted portfolio duration/convexity/yield, barbell weights to a target duration, duration- & cash-neutral butterfly, duration-neutral hedge ratio, carry/roll return, and the duration-convexity P&L identity. |
| `nimblecas.mmstrat` | [mmstrat.md](reference/mmstrat.md) | Money-market strategies (exact day-count identities): repo interest/repayment (actual/360), discount price ↔ bank-discount-rate, bank-discount → bond-equivalent yield, holding-period return, and the compounded effective rate of a forward-deposit strip. |

**Guide:** a hands-on tour with worked examples, engine-rendered charts, and architecture
diagrams lives at [guides/financial-mathematics.md](guides/financial-mathematics.md).

Tooling, front-end & integration:

| Module | Reference | Summary |
| :--- | :--- | :--- |
| `nimblecas.fuzz` | [fuzz.md](reference/fuzz.md) | Internal fuzz tester: argument domains, contract checks from a signature, laws, shrinking. |
| `nimblecas.testing` | [testing.md](reference/testing.md) | Internal, dependency-free test framework (`TestSuite`/`TestContext`) wired to ctest. |
| `nimblecas.webexport` | [webexport.md](reference/webexport.md) | JSON export bridge — serializes plot data + documents to the contract the `web/` front-end renders (the JSON analogue of `svgplot`). |
| `nimblecas.execdoc` | [execdoc.md](reference/execdoc.md) | Executable document engine (§7.13): runs ` ```nimblecas ` cells over `reader`+`simplify`+`diff`, incremental cache, HTML/MathJax render — a data bridge, honest exact results with captured cell errors. |
| `src/webkernel/kernel.cpp` (not a module) | [webkernel.md](reference/webkernel.md) | Freestanding `wasm32` compute kernel (clang, no Emscripten) the browser front-end loads for live in-page sampling. See also [WASM build](architecture/wasm-build.md). |
| `nimblecas_ext` (Python) | [python-bindings.md](reference/python-bindings.md) | nanobind bindings: the `Expr` API, module functions, and `MathError`→exception translation — including the research-grade surface `svd`/`polar`, `daenl` (numerical DAE), `splitfield`, and `evalnum`. |

## Worked examples

Standalone executable documents (Markdown + ` ```nimblecas ` cells) that double as
integration tests — each is run and its rendered LaTeX asserted verbatim by a test file:

| Document | What it covers | Verified by |
| :--- | :--- | :--- |
| [PDE cross-method](examples/pde-multimethod.md) | `u_t = u_xx + u²`: exact closed form, FEM/FDM spatial cross-check, ADM == HPM. | `tests/execdoc_multimethod_tests.cpp`, `tests/pde_crossmethod_tests.cpp` |
| [Integral-equation cross-method](examples/inteq-multimethod.md) | Linear Volterra (Neumann == ADM == HPM == HAM) and a nonlinear Volterra ADM/HPM/HAM convergence check. | `tests/execdoc_multimethod_tests.cpp`, `tests/inteq_crossmethod_tests.cpp` |

## Testing

| Document | What it covers |
| :--- | :--- |
| [Sanitizers & memory-safety](testing/sanitizers.md) | ASan/UBSan/LSan/TSan + valgrind status and how to run each (MemorySanitizer is not used). |
| [Times of the tree walks](technical/tree-walk-times.md) | Simplify, differentiate and substitute on deep and wide expressions, serial and forked, with machine and build type. |
| [Fuzz testing](testing/fuzzing.md) | `nimblecas.fuzz`: writing, generating and running fuzz tests; the coverage gate (Rule 76). |
| [Internal test framework](reference/testing.md) | The `nimblecas.testing` runner and ctest integration. |

## Module-dependency diagram

```
                nimblecas.core
                      │
      ┌───────────────┼───────────────────────────┐
      │               │                            │
nimblecas.simd  nimblecas.parallel          nimblecas.symbolic
      │               │        │                   │
      ▼               └────────┼──────────┐        │
nimblecas.polynomial           ▼          ▼        ▼
      │      │          nimblecas.cache  nimblecas.simplify
      ▼      ▼                 │                   │
nimblecas.  nimblecas.ratpoly  └────────┬──────────┤
 polyexpr                │              ▼          ▼
                         │       nimblecas.diff ◄──┘
                         │                 │
              ┌──────────┴──────────┐      ▼
              ▼                     ▼      nimblecas.vectorcalc
        nimblecas.pfd       nimblecas.resultant
              │                     │
              ▼                     ▼
        nimblecas.ratint    nimblecas.rothstein
              │                     │
              └──────────┬──────────┘
                         ▼
               nimblecas.integrate

nimblecas.matrix  nimblecas.combinatorics  nimblecas.orthopoly  nimblecas.roots
nimblecas.complex  nimblecas.lp   (ratpoly consumers; each depends on core + ratpoly)
nimblecas.stats     (matrix consumer; depends on core + ratpoly + matrix)
nimblecas.numeric   (standalone numeric root-finder; depends only on core)
nimblecas.testing   (stands alone)
nimblecas_ext       (nanobind: imports symbolic, simplify, diff, polyexpr)
nimblecas.gpu       (optional CUDA; depends on core — opt-in via -DNIMBLECAS_CUDA=ON)
```

The diagram above shows the original symbolic + numeric core. The later
subsystems layer on top of it along these roots:

- **Wide-arithmetic tower** — `int128 → bigint → bigrational → {bigfloat,
  bigcombinatorics, bigpowerseries, bigmatrix → bigeigen}`, each tier lifting the
  `int64` overflow ceiling of its `core`/`ratpoly`-based counterpart; `doubledouble`
  and `constants` sit alongside on `core`/`bigfloat`. `bigratpoly` additionally roots
  an **algebraic bignum cluster**: `bigresultant`, `bigalgnum → bigalgpoly`, and
  `bigfactor` each depend only on `bigratpoly` (no `bigmatrix`); `bigfrobenius`
  additionally needs `bigmatrix` (its invariant factors come from the Smith normal
  form computed there); `bigsplitfield` sits on top of **all six** — it is the
  unbounded mirror of the `resultant/algnum/algpoly/factor/frobenius/splitfield`
  chain that `jordan`'s Tier 3 (`jordan_form_bignum`) consumes to build splitting
  fields no `int64` arithmetic can reach, e.g. the degree-6 splitting field of
  `x^3 − 2`.
- **Differential equations** — `ode` builds on `powerseries`; `dde`/`dae`/`pde`/
  `perturbation` build on `ode`/`powerseries`/`ratpoly`; `sde`/`mcmc`/`montecarlo`
  build on the counter-based `rng`.
- **Reasoning & algorithmics** — `search`/`sat`/`csp`/`logic`/`planning` and the branchless
  `bitset`/`bitcsp` build on `core` + the `parallel` fork–join runtime; `search_dist`,
  `logic_dist`, `sat_dist`, and `csp_dist` decompose searches into `taskdag` task graphs for
  cluster execution over SGEE; `logic_parser`, `logic_index`, `logic_compile`, `sat_compile`, and
  `csp_compile` provide the reader/writer, batched SIMD clause indexing, and ahead-of-time code
  generation for the logic, SAT and constraint engines. The two constraint modules rest on `csp`'s
  declarative `WireCsp`: a CSP carrying `std::function` constraints can be solved in process but
  can be neither shipped to a worker nor read by a code generator, so the data-only form is what
  makes distribution and emission possible at all.
- **Symbolic constants** — `symconst` bridges the `symbolic` `Expr` layer to the
  numeric `constants`.
- **Financial mathematics** — `bigdecimal` builds on `bigrational` as the exact
  money/quantizer type; `finance` and `currency` build on it (Tier-A exact over
  `Q`, quantizing to `BigDecimal` at the boundary; Tier-B numerical root-finding
  on `double`); `pricing` builds on the counter-based `rng` + `svgplot`
  (numerical/statistical), and `analytics` stands on `core` alone.
- **Algebraic-extension polynomial substrate** — `algpoly` builds on `algnum` +
  `ratpoly` (dense `L[x]` polynomials over `L = Q(α)`); `rothstein`'s
  `log_part_extended` and `jordan`'s Tier 2 (`jordan_form`) both consume it for
  their respective extension-field constructions.
- **Numeric decomposition layer** — `svd` builds on `matrix` + `eigen` +
  `qrschur` (one-sided-Jacobi thin SVD / polar decomposition numerically, plus
  an exact-over-`Q` `AᵀA` spectral slice).
- **Task scheduling** — `taskdag` builds on `parallel` alone (a deterministic,
  single-node wavefront scheduler; explicitly not a distributed layer).
- **Numeric expression sampling** — `evalnum` builds on `symbolic` alone (the
  IEEE-754 double-precision counterpart to the exact `Expr` tree).

See the [architecture overview](architecture/overview.md) for the exact `import`
edges and the rationale.

## Build & test quickstart

```bash
# Linux/macOS — clang++-23 + libc++ + CMake >= 3.30 + Ninja
scripts/build.sh                         # configure, build, run tests (ctest)
NIMBLECAS_SANITIZE=ON scripts/build.sh   # ASan + UBSan + LSan build

# Windows — newest installed clang + MSVC STL (run in Git Bash)
scripts/build_win.sh

# Python bindings (Linux) — uv-managed dependencies
scripts/setup_python.sh                  # uv sync -> .venv + nanobind
```

Full details are in the [Quickstart](QUICKSTART.md). All code adheres to
`config/cpp_details.txt` (the authoritative code policy); every major change is
adversarially code-reviewed before it lands.
