# NimbleCAS

A computer algebra system in **C++23**. It does exact symbolic and rational arithmetic, and
numerical methods that are labelled as numerical. It runs on a parallel runtime (oneTBB, or the standard library on Windows),
uses runtime-dispatched SIMD, and has an optional CUDA path.

**Start here: [docs/Index.md](docs/Index.md)**, the documentation hub. It lists every module with
its reference page and a one-line summary. [docs/guides/](docs/guides/) has a page for each task
area: which module solves which problem. See [docs/PRD.md](docs/PRD.md) for the product scope and
[docs/ROADMAP.md](docs/ROADMAP.md) for the implementation plan.

## Status

Every module has a reference page with its limits. A result is either exact, or it is labelled
numerical or statistical. A function that cannot give a correct answer returns a `MathError`; it
does not return a plausible value. The error cases are listed in [core](docs/reference/core.md).

The list below is grouped by subject and is not complete. [docs/Index.md](docs/Index.md) is the
complete list.

### Algebra and calculus

- Symbolic expressions and simplification: [symbolic](docs/reference/symbolic.md),
  [simplify](docs/reference/simplify.md), [expand](docs/reference/expand.md),
  [reader](docs/reference/reader.md) (text to expression), [latex](docs/reference/latex.md).
- Differentiation, series and limits: [diff](docs/reference/diff.md),
  [series](docs/reference/series.md), [limits](docs/reference/limits.md),
  [symint](docs/reference/symint.md) (symbolic integration),
  [laplace](docs/reference/laplace.md), [ztransform](docs/reference/ztransform.md),
  [umbral](docs/reference/umbral.md) (umbral calculus over Q).
- Polynomials and rational functions over Q: [ratpoly](docs/reference/ratpoly.md),
  [pfd](docs/reference/pfd.md), [integrate](docs/reference/integrate.md),
  [factor](docs/reference/factor.md), [roots](docs/reference/roots.md),
  [solve](docs/reference/solve.md) (equations by radicals up to degree 4),
  [groebner](docs/reference/groebner.md) (Groebner bases, elimination, implicitization).
- Constants and special functions: [constants](docs/reference/constants.md),
  [special](docs/reference/special.md), [symconst](docs/reference/symconst.md).

### Exact numbers and number theory

- Big integers, rationals and decimals: [bigint](docs/reference/bigint.md),
  [bigrational](docs/reference/bigrational.md), [bigdecimal](docs/reference/bigdecimal.md),
  [bigfloat](docs/reference/bigfloat.md).
- Number theory: [numbertheory](docs/reference/numbertheory.md),
  [integers](docs/reference/integers.md) (primality with certificates, factoring),
  [diophantine](docs/reference/diophantine.md) (Pell, sums of squares, LLL),
  [padic](docs/reference/padic.md) (p-adic numbers, Hensel lifting),
  [contfrac](docs/reference/contfrac.md), [recurrence](docs/reference/recurrence.md).
- Algebraic numbers and number fields: [algnum](docs/reference/algnum.md),
  [algpoly](docs/reference/algpoly.md), and their unbounded versions
  [bigalgnum](docs/reference/bigalgnum.md) and [bigalgpoly](docs/reference/bigalgpoly.md).
- Complex and hypercomplex numbers: [complex](docs/reference/complex.md),
  [quaternion](docs/reference/quaternion.md), [hypercomplex](docs/reference/hypercomplex.md)
  (dual, split-complex, multicomplex, Clifford algebras).

### Linear algebra

- Dense matrices over Q: [matrix](docs/reference/matrix.md),
  [bigmatrix](docs/reference/bigmatrix.md), [matdecomp](docs/reference/matdecomp.md),
  [matstruct](docs/reference/matstruct.md), [kronprod](docs/reference/kronprod.md).
- Eigenvalues and canonical forms: [eigen](docs/reference/eigen.md),
  [jordan](docs/reference/jordan.md), [frobenius](docs/reference/frobenius.md),
  [qrschur](docs/reference/qrschur.md), [svd](docs/reference/svd.md),
  [numeigen](docs/reference/numeigen.md), [cheigen](docs/reference/cheigen.md).
- Iterative and structured solvers: [krylov](docs/reference/krylov.md),
  [stationary](docs/reference/stationary.md), [bandsolve](docs/reference/bandsolve.md),
  [matexp](docs/reference/matexp.md).
- Linear programming: [lp](docs/reference/lp.md) (exact simplex),
  [ipm](docs/reference/ipm.md) (interior point, numerical).

### Numerical analysis

- Roots, optimization and interpolation: [numeric](docs/reference/numeric.md),
  [nlsolve](docs/reference/nlsolve.md), [optimize](docs/reference/optimize.md),
  [interpolation](docs/reference/interpolation.md), [splines](docs/reference/splines.md),
  [extrapolation](docs/reference/extrapolation.md).
- Integration: [quadrature](docs/reference/quadrature.md) (adaptive Gauss-Kronrod and tanh-sinh,
  with error estimates), [qmc](docs/reference/qmc.md), [montecarlo](docs/reference/montecarlo.md).
- Transforms and signals: [fft](docs/reference/fft.md), [dsp](docs/reference/dsp.md),
  [wavelets](docs/reference/wavelets.md), [spectral](docs/reference/spectral.md).
- Sparse recovery and rational approximation: [compsense](docs/reference/compsense.md),
  [pade](docs/reference/pade.md).

### Differential and integral equations

- Ordinary: [ode](docs/reference/ode.md) (exact power series),
  [odesolve](docs/reference/odesolve.md) (numerical IVPs and BVPs with events),
  [dde](docs/reference/dde.md), [dae](docs/reference/dae.md), [daenl](docs/reference/daenl.md).
- Partial: [pde](docs/reference/pde.md), [pdenum](docs/reference/pdenum.md),
  [pdeham](docs/reference/pdeham.md), [singpert](docs/reference/singpert.md).
- Perturbation, integral and fractional: [perturbation](docs/reference/perturbation.md),
  [inteq](docs/reference/inteq.md), [fractional](docs/reference/fractional.md) (Mittag-Leffler,
  Riemann-Liouville, Caputo).

### Geometry and topology

- Differential geometry: [tensor](docs/reference/tensor.md),
  [tensor_algebra](docs/reference/tensor_algebra.md), [forms](docs/reference/forms.md),
  [diffgeom](docs/reference/diffgeom.md) (curves and surfaces).
- Algebraic geometry: [algebraic_geometry](docs/reference/algebraic_geometry.md) (plane and
  elliptic curves).
- Topology: [homology](docs/reference/homology.md), [persistence](docs/reference/persistence.md),
  [knots](docs/reference/knots.md), [surfaces](docs/reference/surfaces.md),
  [homotopy](docs/reference/homotopy.md).

### Physics

- Mechanics: [mechanics](docs/reference/mechanics.md), [calcvar](docs/reference/calcvar.md),
  [celestial](docs/reference/celestial.md), [dynamics](docs/reference/dynamics.md).
- Quantum and atomic: [quantum](docs/reference/quantum.md),
  [wave_mechanics](docs/reference/wave_mechanics.md),
  [angular_momentum](docs/reference/angular_momentum.md).
- Nuclear and statistical: [nuclear](docs/reference/nuclear.md),
  [statistical_mechanics](docs/reference/statistical_mechanics.md).

### Probability, statistics and simulation

- Distributions and inference: [probdist](docs/reference/probdist.md),
  [stats](docs/reference/stats.md), [statinfer](docs/reference/statinfer.md),
  [hyptest](docs/reference/hyptest.md), [probmethod](docs/reference/probmethod.md).
- Random numbers and sampling: [rng](docs/reference/rng.md), [mcmc](docs/reference/mcmc.md),
  [smc](docs/reference/smc.md), [stochastic](docs/reference/stochastic.md),
  [sde](docs/reference/sde.md), [stochastic_calculus](docs/reference/stochastic_calculus.md)
  (symbolic: Ito, Stratonovich, Fokker-Planck).
- Filtering: [kalman](docs/reference/kalman.md), [hmm](docs/reference/hmm.md).

### Finance

- Pricing and risk: [pricing](docs/reference/pricing.md), [exotics](docs/reference/exotics.md),
  [analytics](docs/reference/analytics.md), [portfolio](docs/reference/portfolio.md).
- Rates and bonds: [finance](docs/reference/finance.md), [fixedincome](docs/reference/fixedincome.md),
  [yieldcurve](docs/reference/yieldcurve.md), [mmstrat](docs/reference/mmstrat.md).
- Strategies and markets: [optstrat](docs/reference/optstrat.md),
  [futures](docs/reference/futures.md), [currency](docs/reference/currency.md),
  [marketdata](docs/reference/marketdata.md) (Yahoo Finance, Alpha Vantage, Alpaca).

### Search, logic and constraints

- Graphs and search: [graph](docs/reference/graph.md) (exact algorithms on explicit graphs),
  [search](docs/reference/search.md), [planning](docs/reference/planning.md).
- SAT and MaxSAT: [sat](docs/reference/sat.md), [maxsat](docs/reference/maxsat.md),
  [sat_compile](docs/reference/sat_compile.md).
- Constraints and logic programming: [csp](docs/reference/csp.md),
  [logic](docs/reference/logic.md), [logic_compile](docs/reference/logic_compile.md).

### Distributed execution

- [parallel](docs/reference/parallel.md) (deterministic fork-join),
  [taskdag](docs/reference/taskdag.md) (task graphs),
  [taskdag_sgee](docs/reference/taskdag_sgee.md) (distributed backend over SGEE),
  [search_dist](docs/reference/search_dist.md), [sat_dist](docs/reference/sat_dist.md),
  [csp_dist](docs/reference/csp_dist.md), [logic_dist](docs/reference/logic_dist.md),
  [planning_dist](docs/reference/planning_dist.md).

### Tools and interfaces

- Testing: [fuzz](docs/reference/fuzz.md) (the fuzz tester), [testing](docs/reference/testing.md)
  (the internal test framework).
- Discovery and agents: [catalog](docs/reference/catalog.md) (every function, searchable),
  [standard_library](docs/reference/standard_library.md) and [library](docs/reference/library.md)
  (functions called by name), [mcp](docs/reference/mcp.md) (a Model Context Protocol server,
  program `nimblecas_mcp`).
- Documents and output: [execdoc](docs/reference/execdoc.md) (executable documents),
  [svgplot](docs/reference/svgplot.md), [webexport](docs/reference/webexport.md),
  [webkernel](docs/reference/webkernel.md) (freestanding wasm32 kernel for the browser front end).
- Python: `nimblecas_ext`, built with nanobind; see
  [python-bindings](docs/reference/python-bindings.md).

## Architecture

Expressions are **immutable trees** shared through a copy-on-write pointer
(`CowPtr<T>`, backed by `shared_ptr`), so copies are O(1) refcount bumps and are safe
to read concurrently, the foundation for later parallel evaluation. Nodes are a
type-safe `std::variant` (no inheritance) to stay small and cache-friendly.

The engine is one C++23 **module per concern**, with explicit dependency edges. The
symbolic and numeric chains both start from `core`. The `import` edges of the whole engine
are in [docs/architecture/overview.md](docs/architecture/overview.md). The diagram below
shows the first layers only:

```
                core
                  │
   ┌──────────────┼────────────────────────┐
   │              │                         │
  simd        parallel                  symbolic
   │              │      │                  │
   ▼              └──────┼────────┐         │
polynomial              cache   simplify    │
   │    │                 │        │        │
   ▼    ▼                 └────┬───┴────► diff ──► vectorcalc
polyexpr ratpoly               │
      ┌─────┴─────┐            │
      ▼           ▼            ▼
     pfd      resultant  bindings (nanobind: symbolic, simplify, diff, polyexpr)
      │           │
      ▼           ▼
    ratint    rothstein
      │           │
      └─────┬─────┘
            ▼
        integrate

matrix  combinatorics  orthopoly   (ratpoly consumers)
testing  (stands alone)
```

Errors use **railway-oriented programming**: fallible operations return
`Result<T> = std::expected<T, MathError>` rather than throwing (e.g. a zero
denominator, `0^0`, or integer overflow surfaces as a `MathError`). The Python layer
translates a `MathError` into an exception at the boundary.

`import std` is provided by compiling the standard library's std module source as an
ordinary module-library target (`cmake/StdModule.cmake`): libc++'s `std.cppm` on
Linux, the MSVC toolset's `std.ixx` on Windows. This keeps module dependencies
explicit and reproducible without CMake's version-locked experimental `import std`.

## Building

NimbleCAS is cross-platform C++23 and builds under clang with two standard libraries:

```bash
# Linux/macOS: clang++-23 + libc++ + CMake >= 3.30 + Ninja
scripts/build.sh                         # configure, build, run tests
NIMBLECAS_SANITIZE=ON scripts/build.sh   # ASan + UBSan + LSan build

# Windows: newest installed clang + MSVC STL (run in Git Bash)
scripts/build_win.sh
```

See [docs/QUICKSTART.md](docs/QUICKSTART.md) for details.

## Engineering policy

All code adheres to [config/cpp_details.txt](config/cpp_details.txt) (the authoritative
code policy) and [config/update_policy.txt](config/update_policy.txt) (commit / update
policy). Every major change is adversarially code-reviewed before it lands.

AI coding agents contributing to this repo should read **[AGENTS.md](AGENTS.md)** first.
