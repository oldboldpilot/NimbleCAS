# NimbleCAS Technical Implementation Plan & Roadmap

This document defines the C++23 technical architecture, class interfaces, module structures, and implementation methodologies for **NimbleCAS**, as well as the path to scaling it across local CPUs, multiple GPUs, and distributed clusters.

---

## 0. Implemented status

This section tracks what is **built, tested, and adversarially reviewed** against the plan below. Every module named here has a page under [Module reference](Index.md#module-reference); the boundaries stated there (exact-over-`Q` vs numerical, decidability, overflow) are authoritative. The plan (sections 1–13) is retained as the design record and forward-looking scope.

**Done (built on the clang + libc++ server, `ctest` green, ASan/UBSan clean, per-module review):**

- **Symbolic core & calculus** — `core`, `symbolic`, `simplify`, `cache`, `diff`, `series`, `laplace`, `vectorcalc`, `limits` (continuity/L'Hôpital/rational-at-∞, honest `MathError` off the decidable class), `tensor` (Christoffel/Riemann/Ricci/Einstein/geodesics/Laplace–Beltrami — differential geometry over `Q`), `forms` (exterior calculus: wedge/`d`/Hodge), `reader` (text→`Expr` eval surface), `latex`; plus **`symconst`** (π/e/γ/φ as symbolic `Expr` leaves + numeric bridge to `constants`).
- **Polynomial / rational-function chain** — `polynomial`, `ratpoly`, `polyexpr`, `pfd`, `ratint`, `resultant`, `rothstein`, `integrate`, `roots`, `recurrence`, `pade`.
- **Linear algebra** — `matrix`, `cmatrix`, `matdecomp`, `bandsolve` (tridiagonal/banded direct solvers), `matexp`, `eigen`; big-backed `bigmatrix` (Bareiss det) and `bigeigen` (Faddeev–LeVerrier char-poly + rational eigenvalues).
- **Wide-arithmetic tower** — `int128`, `bigint`, `bigrational`, `bigfloat`, `doubledouble`, `bigcombinatorics`, `bigpowerseries`; `constants`; `numbertheory` (crypto primitives).
- **Differential equations** — `ode`, `dde`, `dae` (index-1 + arbitrary-index reduction), `pde` (linear + nonlinear Adomian + Poisson BVP), `sde` (Euler–Maruyama/Milstein/Heun/SRK/tamed/theta-implicit/jump/weak-order-2 Platen RK2); `perturbation` (ADM/HPM/HAM). §7.4/§7.5/§7.8 substantially realised over the exact power-series substrate.
- **Reasoning & algorithmics** — a complete layer, not a sampler. `search` (BFS/DFS/IDDFS/Dijkstra/A*/IDA*/weighted-A*/greedy/beam/bidirectional/tabu plus edit-distance/LCS/knapsack DP), `sat`, `csp`, and the branchless `bitset`/`bitcsp`, on the `parallel` fork–join runtime. **Prolog**: `logic` is a complete solver (cut with barrier semantics, the control constructs, arithmetic, all-solutions predicates, an assertable database), with `logic_parser` reading real Prolog text and `logic_index` giving the database first-argument indexing rather than a linear scan. **Ahead-of-time emission**: `logic_compile` compiles a program to C++23, CUDA and Triton at three integer widths using continuation-passing, so nondeterministic predicates compile and not merely the deterministic subset; `sat_compile` emits a satisfiability solver as source — complete bit-parallel enumeration (honest only to about thirty variables, since it is 2^n) and the WalkSAT family (`skc`, `probsat`, `novelty_plus`, `adaptive_novelty_plus`) for scale, with CDCL deliberately NOT emitted because clause learning is a sequential dependency chain. **Distribution over `taskdag`**: `logic_dist` (SLD resolution), `search_dist` (round-based frontier relaxation under `min_plus` and `max_min` semirings — SSSP/A*/BFS/Floyd–Warshall/MST/k-core/triangles/SCC), and `sat_dist` (portfolio, plus cube-and-conquer partitioning the assignment space exactly, so a cluster-wide UNSAT proof is possible at all). **Constraints**: `csp` gains a declarative `WireCsp` form -- eight constraint kinds as pure data -- because a CSP whose constraints are `std::function` closures can be solved in process but can be neither shipped to a worker nor read by a code generator; `as_csp` converts back, so the same problem runs through every existing solver and the distributed and emitted answers are checkable against a known-good one. On that rest `csp_compile`, which emits C++23, CUDA and Triton (complete exhaustive enumeration, and `min_conflicts` local search that reports UNKNOWN and never unsatisfiability; backtracking is deliberately NOT emitted, pruning being a sequential dependency chain), and `csp_dist`, whose prefix decomposition partitions the assignment space exactly -- so a cluster-wide UNSAT proof is possible, and the per-prefix counts sum to the total, which is distributed model counting rather than merely distributed search. **Planning**: `planning_dist` distributes it over `taskdag` -- the coordinator owns the open and closed lists and decides what to expand, workers expand and evaluate and own nothing, and A* takes a whole f-layer per round, which is a legal A* expansion order and so keeps optimality. The contract is stated exactly rather than conveniently: the same COST as `astar_plan` always, not necessarily the same plan, since `astar_plan` breaks ties toward the state discovered earlier and a parallel layer has no such order. **Planning**: `planning` is SAS+ rather than STRIPS, so mutual exclusion is structural, with `h_max` admissible, `h_add`/`h_ff` not, and every returned plan replayed from the initial state before it is returned. The distributed modules are verified over `SgeeDistributedExecutor` itself — real payload encoding, a broker queue, the worker's own registry lookup — though the transport in those tests is an in-process broker, so what is established is the executor, wire format and registry contract, not a real cluster under partition.
- **Simulation & numerics** — `rng` (counter-based, partition-independent), `mcmc`, `montecarlo`, `numeric`, `special` (full DLMF/A&S special-function catalogue: all-branch Lambert W, Wright omega, exponential/trig integrals, digamma/polygamma/incomplete gamma & beta/Barnes G, erfi/erfcx/Dawson/Fresnel/Faddeeva/Voigt, Legendre & spherical harmonics, Bessel/Hankel/Airy/Kelvin/Struve, confluent & Gauss hypergeometric, AGM/Carlson/incomplete elliptic/Jacobi/theta, parabolic cylinder, Jacobi/Gegenbauer/Laguerre/Chebyshev V&W, zeta/eta/beta/polylog/Clausen, probability CDFs/quantiles, Debye, and vector/matrix norms), `stats`, `lp`, `combinatorics`, `orthopoly`, `complex`, `dynamics` (Routh–Hurwitz stability).
- **Financial mathematics** — `bigdecimal` (exact base-10 money type), `finance` (a comprehensive suite: TVM, cashflows, depreciation, bonds, swaps, with a two-tier exact-over-`Q`/numerical honesty contract), `currency` (exact FX rate-graph with BFS cross-rates + triangular-arbitrage detection), `pricing` (Black-Scholes + full & extended Greeks, Kamrad–Ritchken trinomial trees, reproducible Monte Carlo, Longstaff–Schwartz American, Black-76/digitals/barriers, SVG plotting), and `analytics` + `portfolio` (Sharpe/Sortino/Treynor/Jensen-α/β, historical + parametric VaR/CVaR, ridge-regularized mean-variance optimization). Extended by `exotics` (CRR + discrete divs, Reiner-Rubinstein barriers, lookback, Crank-Nicolson PDE, Margrabe/Kirk/Geske/chooser/basket), `yieldcurve` (pillar `Curve`, conversions, bootstrapping, Nelson-Siegel/Svensson, a Hull-White short-rate lattice with callable-bond pricing + option-adjusted spread), `fixedincome` (DV01/PV01, key-rate durations, cfamounts, odd-period pricing, z-spread, FRN/amortization), and `riskextra` (constrained-frontier active-set QP, LPM, EW moments, Rockafellar-Uryasev CVaR, French depreciation). The counter-based RNG feeding the Monte Carlo engines has an AVX-512 batched core (~8× on the RNG hot path). All untrusted numeric/string entry points are DoS-bounded (see [finance capability roadmap](technical/finance-parity-roadmap.md)); worked examples in the [financial-mathematics guide](guides/financial-mathematics.md).
- **Runtime / tooling** — `parallel`, `simd`, `gpu` (opt-in CUDA), `testing`, `svgplot`, and the nanobind Python bindings.
- **Applied linear algebra & operators** — `matstruct` (LDL^T/Cholesky/Hessenberg), `lie` (Lie algebras + transforms), `krylov` (exact CG + numerical GMRES/etc.), `semigroup` (functional analysis + C₀-semigroups); `quantum` (§7.15 non-commutative operator algebra).
- **Variational & analytical mechanics** — `calcvar` (Euler–Lagrange, constraints, Lagrange multipliers), `mechanics` (Hamiltonian/Legendre/Poisson/action-angle, Kepler LRL + so(4)), `celestial` (symbolic celestial mechanics and astrodynamics composed from `mechanics`, `dynamics`, `powerseries`, `expand`, `roots`, `algnum`, `matexp`, `tensor`, `latex`).
- **Numerical methods & solvers** — `interpolation`, `splines` (exact cubic/Hermite/PCHIP/Bézier/B-spline/NURBS over Q), `optimize` (+ Kelley implicit filtering), `nlsolve` (Kelley Newton/Broyden/JFNK/Anderson/LM), `extrapolation` (Richardson/Romberg/Aitken/Wynn), `pdenum` (FDM/FEM/FVM), `spectral` (Galerkin/collocation/Fourier/DG).
- **Signals & uncertainty** — `wavelets` (Haar exact + modern families), `qmc` (low-discrepancy + RQMC), `compsense` (exact basis pursuit via LP dual + OMP).
- **Analysis, control & stochastics** — `analysis` (conditioning/convergence/Lyapunov), `control` (TF/SS + Routh/Hurwitz/Kharitonov/Nyquist/Lyapunov stability + Bode), `inteq` (Fredholm/Volterra + ADM/HPM/HAM), `stochastic` (Markov chains, WSS, Yule–Walker, PSD), `hmm` (Forward/Backward/Viterbi/Baum–Welch, exact over Q), `smc` (numerical sequential Monte Carlo: bootstrap particle filters, resampling, variance reduction).

Every module above is honest about its exact-over-`Q` vs numerical boundary, built on the mgpu gate (tests + ASan + adversarial review) and documented under [Module reference](Index.md#module-reference).

**Completed extensions (closing the former open items):**

- **GPU / parallel / distributed acceleration** — opt-in CUDA (`NIMBLECAS_CUDA=ON`), ROCm/HIP (`NIMBLECAS_ROCM=ON`), and Apple Metal (`NIMBLECAS_METAL=ON`) kernel families in `src/gpu/` plus Triton kernels in `python/triton/` (`special_eval.py`, `sde_step.py`, `csr_spmv.py`, `black_scholes.py`, `mc_option.py`, `poly_eval.py`) cover `special`, `sde`, `qmc`, `control`, `wavelets`, the Krylov solvers, batched Levenberg–Marquardt curve fitting, and `pricing`; CPU `montecarlo` has `integrate_parallel`/`estimate_pi_parallel`, bit-identical to serial at any thread count. The exact-rational/symbolic cores do not GPU-accelerate.
- **Full-CAS WASM compile** — `scripts/build-wasm-slice.sh` now compiles and links all **165 WASM-compatible C++23 CAS modules** (excluding only OS/hardware/external-runtime modules: `gpu`, `memo_postgres`, `plugin`, `taskdag_sgee`, `testing`, `marketdata`) via Emscripten into `nimblecas.js` / `nimblecas.wasm` for `web/`.
- **DAE / PDE breadth** — `dae` now includes `solve_variable_coeff_index1_dae`, `solve_nonlinear_index1_dae`, and `solve_nonlinear_index2_dae` (exact Hensel/Taylor lifting over `Q`), and `pde` now includes `solve_poisson_robin_1d` (general Robin/Neumann/Dirichlet 1-D Poisson BVP), `fisher_kpp`, and `klein_gordon_cubic`.
- **JIT / multi-GPU (§5) scaling path** — `nimblecas.jit` provides `FlatPolishProgram::eval_batch_partitioned` plus `to_cuda_source` and `to_triton_source` AOT kernel emission, and `nimblecas.gpu` provides `multi_gpu_available` and `partition_across_devices` for device-sharded dispatch.
- **§6.1 scheduling** — Cost-aware (LPT) scheduling is implemented in `nimblecas.taskdag_sched` and wired into the SGEE coordinator, and ships **off by default** after [taskdag-sched-bench.md](technical/taskdag-sched-bench.md) measured negative/neutral impact on realistic skewed levels. `schedule_heterogeneous` and `select_hetero_device` (CPU/GPU/Remote device selection synthesized and proved via `sen reason synthesise`) are built and active.
- **§6.2 item 1 is built; the rest of §6 is not.** `taskdag` + `taskdag_sgee` carry a task DAG in-process, across processes over gRPC, and across a **3-node Raft quorum with mTLS and leader failover** — outputs bit-identical to `serial_executor()`, every transport failure an honest `distributed_error`. On top of that, **`modgcd` + `modgcd_dist` distribute a real computation**: Brown's modular GCD for univariate Z[x], one image task per prime, CRT-merged and verified by exact trial division, byte-identical whether it runs serially or across the quorum. **§6.2 item 2 is now built too**: `memo_dist` supplies a process-stable 128-bit `ContentKey` over the canonical encoded task — deliberately not `Expr::structural_hash()`, whose `std::hash` values differ across standard libraries and so cannot address content across a cluster — and the coordinator consults it before dispatch and publishes to it after collection, so a task whose bytes are already known is never sent. Every hit is confirmed by a full-key byte comparison, making a fingerprint collision a lost cache entry rather than a wrong answer. Still open: **§6.1's stochastic scheduling** was measured and came out NEGATIVE (it ships off by default), and **§6.2 item 3, data-locality scheduling**, has its coordinator half built (M8) and is now **half unblocked**. Of the two C ABI additions specified in [sgee-locality-abi.md](technical/sgee-locality-abi.md), the first has landed: SGEE `main` @ `6ec13bfc` adds `sgee_broker_lease_filtered`, `sgee_replicated_broker_lease_filtered` and `sgee_grpc_lease_filtered`, so a worker can at last decline work it cannot serve instead of taking whatever sits at the head. That buys **affinity** routing, not data locality — the second addition is still missing and still undesigned: nothing reports which worker produced a result, so the coordinator has nothing from which to derive a child's routing tag. **NimbleCAS consumes the filtered lease**: `BrokerPort::lease_filtered` is the pure virtual and `lease` a non-virtual forward with an empty span, both real ports route a non-empty filter to the new weak-linked symbols (refusing with `not_implemented` against an older `.so` rather than silently leasing the wrong task), `FakeBrokerPort` implements the identical predicate so the test double cannot drift from the broker, and `WorkerPumpConfig::payload_filter` carries a pump's tag — 7 tests / 48 checks, mutation-checked (ignoring the filter kills 6; re-implementing the skip as lease-then-hand-back kills 5). **Affinity routing is now closed end to end**: the routing tag reaches the payload as a length-suffixed, magic-delimited **trailer** (`... v1 bytes || magic || tag || tag_len`, version stamped 2), so the chain *affinity table → routing tag → payload → leader-side filter → pump* works — `cfg.with_routing_tag(affinity_routing_tag(table))` on the dispatcher, `routing_filter(placement_tag(SgeePlacement::gpu))` on the pump, one function producing both the bytes written and the bytes searched for. The framing worry recorded here turned out to cost **nothing**: the tag is deliberately *not* a member of `TaskEnvelope` — identity is the registry fingerprint, op id and arguments, and where a computation runs is not part of what it computes — so `encode_task` is untouched, an untagged task still encodes byte-for-byte as before (pinned by a hand-derived 39-byte vector), **no cache entry is retired**, and the executor keys the memo and dedup index on the untagged bytes while dispatching the tagged ones, so one computation routed two ways stays one memo entry. 11 tests, six mutants all killed; the two that nearly escaped are recorded in [sgee-locality-abi.md](technical/sgee-locality-abi.md). **Node-level data locality is now closed end to end too**: SGEE (`33386116`) preserves `Task::completed_by` across terminal completion and gRPC, and `NimbleCAS` exposes `BrokerPort::completed_by`, `node_locality_tag`, and `node_locality_filter`. Multivariate polynomials and multivariate GCD are now implemented in `nimblecas.mvpoly` (`MvPoly`, `exact_divide`, and recursive Primitive PRS `mvgcd`), Binary Fuse filters (§9) in `nimblecas.filter` (`BinaryFuse8`, `BinaryFuse16`, `predefined_function_filter`), symbolic unilateral Z-transforms in `nimblecas.ztransform`, Kalman/EKF/UKF estimation in `nimblecas.kalman`, and windowed FIR / bilinear IIR DSP primitives in `nimblecas.dsp`. The result store is **no longer only in-memory**: Raft still replicates the queue rather than results, but a file-backed `DistributedMemo` ([`memo_dist`](reference/memo_dist.md)) makes results outlive the coordinator, so a run repeated after a restart dispatches nothing and returns bit-identical outputs. Durability is bounded and documented: records survive the **process** dying, but not power loss — `std::fstream` exposes no descriptor to `fsync`, so that is honestly recorded as not implemented rather than offered behind a flag that could not deliver it. A damaged tail is detected, cut at open, and treated as a miss, never as data. Beyond the file, **[`memo_postgres`](reference/memo_postgres.md) puts the memo in a PostgreSQL table**, which is what a cluster actually needs: `InProcessMemo` is one process and `FileMemo` is one filesystem, and executors on different machines share neither. It is OPT-IN behind `NIMBLECAS_POSTGRES` and is the only module in the repository with a third-party runtime dependency (libpq), the build being dependency-free by policy everywhere else. Its honesty boundary runs opposite to the convenient direction: every transport failure is `distributed_error` and NEVER a miss, because reporting an unreachable database as a cache miss would let a run silently recompute everything while looking healthy. A fingerprint collision returns a miss and never the colliding value, verified against a live server rather than only compiled.

**Modules on `main` at 8b1a88a, and what remains on each (from [BACKLOG.md](agentic/BACKLOG.md)):**

- **Complete as listed in the backlog:** `fuzz` (BL-009; the fuzz tests of the other modules are BL-010, listed in `tests/fuzz/PENDING.txt`), `stationary` (BL-012h), `umbral` (BL-023), `maxsat` (BL-016), `integers`, `diophantine`, `padic` (BL-022a), `quaternion` and `hypercomplex` (BL-014b). `hypercomplex` has one known limit (BL-014c): `multicomplex_derivative` can return 0 for a tiny derivative when the step power underflows; the interface states the bound.
- **Built, with work left:**
  - `quadrature` (BL-013a): slowly decaying oscillatory integrands.
  - `odesolve` (BL-027a): the audit document of BL-027; banded and sparse Jacobians; boundary value problems with unknown parameters.
  - `fractional` (BL-012a): the Fourier-symbol form, the fractional Laplacian, and lower terminals other than 0.
  - `graph` (BL-031, open): it uses its own 128-bit type.
  - `groebner`, `algebraic_geometry` (BL-020a): genus of singular curves; irrational solutions as numbers.
  - `tensor_algebra` (BL-020b): `tensor` takes up to a minute for the curvature of a metric that is not diagonal, so one fuzz law compares only diagonal metrics; the zero test does not know angle sums.
  - `diffgeom` (BL-020c): `simplify` takes seconds on third derivatives of variable exponents.
  - `homology`, `persistence`, `knots`, `surfaces`, `homotopy` (BL-021): simplicial approximation of maps into complexes that are not spheres; see the limits in their reference pages.
  - `stochastic_calculus` (BL-024a): reducible equations that are not linear; moment equations in several dimensions. BL-024b and BL-024c are open.
  - `statistical_mechanics` (BL-025b): the grand canonical ensemble as such; transfer matrices of general models; virial coefficients beyond the second; fluctuation theorems out of equilibrium.
  - `angular_momentum`, `nuclear`, `wave_mechanics` (BL-025d): variational and degenerate perturbation methods, density matrices, open systems, second quantization, the Dirac equation.
  - `catalog`, `library`, `standard_library`, `mcp` (BL-030a done; BL-030b in progress): plots and objects as arguments (graphs, contracts, tensors). BL-034 (open): one function is listed as `unbounded` in `tests/fuzz/standard_library_fuzz.cpp`. BL-030c (in progress): the task guides in `docs/guides/`.

---

## 1. System Architecture & C++23 Modules

NimbleCAS is designed from the ground up using **C++23 Modules** to enforce clean boundaries, maximize compilation speed, and prevent macro leakage.

```mermaid
graph TD
    A[nimblecas.core] --> B[nimblecas.simd]
    A --> C[nimblecas.parallel]
    A --> D[nimblecas.symbolic]
    D --> E[nimblecas.numeric]
    E --> F[nimblecas.gpu]
    D --> G[nimblecas.json]
    H[nimblecas.test] --> A
    C --> I[StochasticGraphExecutionEngine]
```

### Module Declarations
- **`nimblecas.core`**: Exports basic types, constants, alignment helpers, and utility classes.
- **`nimblecas.simd`**: Dynamic SIMD vectorization engine (AVX-512, AVX2, SSE2, Scalar fallbacks).
- **`nimblecas.parallel`**: Concurrency layer wrapping Microsoft PPL on Windows and the distributed engine.
- **`nimblecas.symbolic`**: The core symbolic algebra engine based on Joel Cohen's models.
- **`nimblecas.numeric`**: Numerical solvers, matrices, and BF16/FP32 calculation routines.
- **`nimblecas.gpu`**: CUDA and accelerator offloading kernels.
- **`nimblecas.json`**: Integration with `fastestjsoninthewest` for serialization.

---

## 2. Symbolic Engine & Expression Trees (Joel S. Cohen Guide)

Expressions are represented as trees of node structures wrapped in a **Copy-on-Write (COW)** pointer to ensure thread safety and low copying cost.

### 2.1. Copy-on-Write Pointer Class (`CowPtr`)
To prevent memory leaks and minimize copy overhead, a template class `CowPtr` is defined:

```cpp
export module nimblecas.core;
import std;

export namespace nimblecas {
    template <typename T>
    class CowPtr {
    private:
        std::shared_ptr<const T> m_ptr;

    public:
        using element_type = T;

        auto write() -> T& {
            if (m_ptr.use_count() > 1) {
                m_ptr = std::make_shared<const T>(*m_ptr);
            }
            return const_cast<T&>(*m_ptr);
        }

        auto read() const -> const T& {
            return *m_ptr;
        }

        template <typename... Args>
        static auto make(Args&&... args) -> CowPtr<T> {
            CowPtr<T> ptr;
            ptr.m_ptr = std::make_shared<const T>(std::forward<Args>(args)...);
            return ptr;
        }

        auto operator->() const -> const T* { return m_ptr.get(); }
        auto operator*() const -> const T& { return *m_ptr; }
    };
}
```

### 2.2. Expression Hierarchy using `std::variant`
No inheritance hierarchy is used. Instead, a node is a type-safe union (`std::variant`) to keep structures small and cache-friendly.

```cpp
export module nimblecas.symbolic;
import std;
import nimblecas.core;

export namespace nimblecas {

    struct SymbolNode {
        std::string name;
    };

    struct ConstantNode {
        std::variant<std::int64_t, double, std::pair<std::int64_t, std::int64_t>> val; // Integer, Float, or Rational
    };

    struct AddNode;
    struct MulNode;
    struct PowerNode;
    struct FunctionNode;

    using ExprNode = std::variant<
        SymbolNode,
        ConstantNode,
        std::unique_ptr<AddNode>,
        std::unique_ptr<MulNode>,
        std::unique_ptr<PowerNode>,
        std::unique_ptr<FunctionNode>,
        std::unique_ptr<FusedOperatorNode>
    >;

    class Expr {
    private:
        CowPtr<ExprNode> m_node;

    public:
        explicit Expr(ExprNode node) : m_node(CowPtr<ExprNode>::make(std::move(node))) {}

        auto node() const -> const ExprNode& { return m_node.read(); }
        auto write_node() -> ExprNode& { return m_node.write(); }

        // Fluent API / Trailing Return Type style
        auto add(const Expr& other) const -> Expr;
        auto mul(const Expr& other) const -> Expr;
        auto pow(const Expr& other) const -> Expr;
        auto simplify() const -> Expr;
    };

    struct AddNode {
        std::vector<Expr> terms;
    };

    struct MulNode {
        std::vector<Expr> factors;
    };

    struct PowerNode {
        Expr base;
        Expr exponent;
    };

    struct FunctionNode {
        std::string name;
        std::vector<Expr> args;
    };

    struct FusedOperatorNode {
        enum class OpType { FMA }; // Fused Multiply-Add
        OpType type;
        std::vector<Expr> operands;
    };
}
```

### 2.3. Cohen Algorithmic Implementations

#### `FreeOf(u, t)`
Determines if expression $u$ does not contain sub-expression $t$.
```cpp
auto free_of(const Expr& u, const Expr& t) -> bool {
    if (u.is_equivalent_to(t)) return false;
    return std::visit([&t](const auto& node) -> bool {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
            return true;
        } else if constexpr (std::is_same_v<T, std::unique_ptr<AddNode>>) {
            return std::ranges::all_of(node->terms, [&t](const auto& term) { return free_of(term, t); });
        } else if constexpr (std::is_same_v<T, std::unique_ptr<MulNode>>) {
            return std::ranges::all_of(node->factors, [&t](const auto& factor) { return free_of(factor, t); });
        } else if constexpr (std::is_same_v<T, std::unique_ptr<PowerNode>>) {
            return free_of(node->base, t) && free_of(node->exponent, t);
        } else if constexpr (std::is_same_v<T, std::unique_ptr<FunctionNode>>) {
            return std::ranges::all_of(node->args, [&t](const auto& arg) { return free_of(arg, t); });
        }
    }, u.node());
}
```

#### `Substitute(u, t, r)`
Replaces all instances of sub-expression $t$ with $r$ in $u$.
```cpp
auto substitute(const Expr& u, const Expr& t, const Expr& r) -> Expr {
    if (u.is_equivalent_to(t)) return r;
    return std::visit([&t, &r](const auto& node) -> Expr {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, SymbolNode> || std::is_same_v<T, ConstantNode>) {
            return Expr(node);
        } else if constexpr (std::is_same_v<T, std::unique_ptr<AddNode>>) {
            std::vector<Expr> new_terms;
            for (const auto& term : node->terms) {
                new_terms.push_back(substitute(term, t, r));
            }
            return Expr(std::make_unique<AddNode>(std::move(new_terms)));
        } // Similarly for MulNode, PowerNode, and FunctionNode
    }, u.node());
}
```

#### Automatic Simplification (`simplify`)
Automatic simplification applies mathematical invariants recursively:
1. Addition identity: $u + 0 \to u$.
2. Multiplication identities: $u \cdot 1 \to u$, $u \cdot 0 \to 0$.
3. Exponentiation rules: $u^1 \to u$, $u^0 \to 1$.
4. Polynomial ordering: Sort variables lexically (e.g., $y + x \to x + y$) to achieve a canonical form.

---

## 3. Cross-Platform CPU Concurrency (PPL / TBB)

NimbleCAS implements a unified parallel abstraction layer. Concurrency maps to **Intel oneTBB** as the default parallel library on all non-Windows systems, while Windows targets leverage the Microsoft Concurrency Runtime's **Parallel Patterns Library (PPL)**.

```cpp
export module nimblecas.parallel;
import std;

#ifdef _WIN32
import <ppl.h>; // PPL for Windows
#else
import <tbb/parallel_invoke.h>; // Intel oneTBB as default
import <tbb/parallel_for.h>;
#endif

export namespace nimblecas {
    // Parallel evaluation helper
    template <typename Func>
    auto run_in_parallel(Func&& func1, Func&& func2) -> void {
        #ifdef _WIN32
        concurrency::parallel_invoke(
            std::forward<Func>(func1),
            std::forward<Func>(func2)
        );
        #else
        tbb::parallel_invoke(
            std::forward<Func>(func1),
            std::forward<Func>(func2)
        );
        #endif
    }

    // Parallel transformation mapping with support for C++20/C++23 lazy views
    template <typename R, typename MapFunc>
    requires std::ranges::random_access_range<R> && std::ranges::sized_range<R>
    auto parallel_transform(R&& range, MapFunc&& mapper) -> void {
        const size_t size = std::ranges::size(range);
        #ifdef _WIN32
        concurrency::parallel_for(size_t{0}, size, [&range, &mapper](size_t i) {
            range[i] = mapper(range[i]);
        });
        #else
        tbb::parallel_for(size_t{0}, size, [&range, &mapper](size_t i) {
            range[i] = mapper(range[i]);
        });
        #endif
    }
}
```

---

## 4. Multiregister SIMD Engine with Dynamic Dispatch

Numerical operations (such as polynomial coefficient multiplication and matrix algebra) are vectorized. At runtime, the best register paths are selected via pointer-based or conditional dynamic dispatch.

```cpp
export module nimblecas.simd;
import std;

export namespace nimblecas {
    enum class SIMDArchitecture {
        AVX512,
        AVX2,
        SSE2,
        Scalar
    };

    // Global selector determined once at process startup
    auto detect_simd_support() -> SIMDArchitecture {
        // Query CPUID
        return SIMDArchitecture::AVX2;
    }

    // Interface definition
    struct SIMDOperations {
        auto (*add_arrays)(const float* a, const float* b, float* c, std::size_t size) -> void;
    };

    // SSE2 Path
    auto add_arrays_sse2(const float* a, const float* b, float* c, std::size_t size) -> void {
        // SSE2 implementations
    }

    // AVX2 Path
    auto add_arrays_avx2(const float* a, const float* b, float* c, std::size_t size) -> void {
        // AVX2 implementations
    }

    // AVX512 Path (requires compiler attributes as per Code Policy Rule 50)
    [[gnu::target("avx512f,avx512dq,fma")]]
    auto add_arrays_avx512(const float* a, const float* b, float* c, std::size_t size) -> void {
        // AVX-512 implementation
    }

    // Scalar fallback
    auto add_arrays_scalar(const float* a, const float* b, float* c, std::size_t size) -> void {
        for (std::size_t i = 0; i < size; ++i) {
            c[i] = a[i] + b[i];
        }
    }

    // Dynamic Dispatcher class
    class SIMDDispatcher {
    public:
        SIMDOperations ops;

        explicit SIMDDispatcher() {
            auto arch = detect_simd_support();
            if (arch == SIMDArchitecture::AVX512) {
                ops.add_arrays = &add_arrays_avx512;
            } else if (arch == SIMDArchitecture::AVX2) {
                ops.add_arrays = &add_arrays_avx2;
            } else if (arch == SIMDArchitecture::SSE2) {
                ops.add_arrays = &add_arrays_sse2;
            } else {
                ops.add_arrays = &add_arrays_scalar;
            }
        }
    };
}
```

---

## 5. Parallel & GPU-Accelerated Symbolic Engine (JIT & Flat Polish Notation)

NimbleCAS implements advanced hardware acceleration to shift bottlenecks in symbolic algebra from the CPU to local GPU resources.

### 5.1. Runtime Code Generation (JIT Compilation via NVRTC)
Dynamic pointer-heavy expression trees are inefficient for the GPU due to memory access divergence. To solve this:
- **Kernel Compilation**: The CPU simplifies the symbolic tree and compiles the expression at runtime into CUDA source code using **NVIDIA Runtime Compilation (NVRTC)**.
- **Grid Evaluation**: The compiled kernel is loaded dynamically and executed on the GPU, evaluating the expression concurrently over millions of elements.

### 5.2. Flattened Polish Stacks for Symbolic Parallelism
For pure symbolic evaluations (e.g. pattern matching or subterm search) on the GPU:
- **Linearization**: Pointer-based trees are flattened into contiguous arrays using Polish prefix/postfix notation (e.g., $x^2 + 5$ becomes `[Add, Pow, Sym(x), Const(2), Const(5)]`).
- **Parallel Scanning**: Multiple GPU threads scan these contiguous stack buffers concurrently using GPU-coalesced memory accesses, eliminating tree traversal branch divergence.

### 5.3. Modular Polynomial Arithmetic on the GPU
Multivariate polynomial GCD and resultant calculations are parallelized via modular reduction:
1. **Modular Splitting**: The polynomial is split into independent images modulo several primes $p_i$.
2. **GPU Arithmetic**: GPU threads compute the GCD of the modular images in parallel. To avoid the high cost of integer division on the GPU, modular reductions utilize **Montgomery multiplication** or **Barrett reduction**.
3. **Reconstruction**: The GPU performs a parallelized **Chinese Remainder Theorem (CRT)** or **Mixed-Radix Conversion (MRC)** to reconstruct the final integer coefficients of the polynomial GCD.

### 5.4. Triton-Based Math Kernels & Multi-GPU Scale
For heavy parallelized numeric evaluations (such as simulating $10^6$ Euler-Maruyama SDE paths, calculating dense Lyapunov exponents, or executing Daubechies DWT filters):
- **Triton Python API**: Custom math kernels are written in **OpenAI's Triton** syntax. The Triton compiler automatically generates optimized LLVM IR and PTX code.
- **Triton Advantages**: Automatically handles memory coalescing, block-level execution scheduling, and shared memory management, producing kernels that rival hand-tuned CUDA.
- **Multi-GPU Parallelism**: The `nimblecas.gpu` layer launches independent Triton execution streams across multiple local GPUs concurrently, using PyTorch/CUDA multi-stream orchestration.

### 5.5. GPU Technology Stack (`nimblecas.gpu`)
The `nimblecas.gpu` module is a thin, capability-detecting layer with a **CPU fallback**: if no CUDA device is present (or the toolkit is absent), every entry point transparently runs the existing SIMD/TBB CPU path, so the engine is always usable. When a device is available it dispatches to the appropriate GPU technology:

- **CUDA (nvcc / driver API)**: hand-written kernels for the parallelizable numeric cores — modular polynomial arithmetic (Montgomery/Barrett), parallel CRT/MRC reconstruction (§5.3), flattened-Polish symbolic scans (§5.2), and Euler-Maruyama / Milstein SDE path batches (§7.8).
- **NVRTC**: runtime JIT of automatically-simplified expression trees into CUDA kernels for grid evaluation over millions of points (§5.1), avoiding pointer-chasing on the device.
- **CUDA Graphs**: capture-and-replay of repeated launch sequences — SDE time-stepping loops, Krylov/JFNK iterations, parameter sweeps — to eliminate per-launch overhead on long iterative runs.
- **cuTile**: tile-based kernels (CUDA tile programming model) for structured dense/blocked numeric work (matrix tiles, convolution/coefficient tiles) that maps cleanly to Blackwell tensor/tile hardware.
- **cuBLAS / cuBLASLt**: dense linear algebra — GEMM and the factorization building blocks behind the numeric matrix layer (Cholesky, QR, SVD, iterative solvers, §7.2).
- **Triton (Python)**: high-level custom math kernels (§5.4) — batched SDE simulation, dense Lyapunov exponents, Daubechies DWT filters — compiled to PTX, orchestrated across multiple GPUs.

**Reproducibility & precision**: GPU numeric paths follow the same BF16/FP32 policy as the CPU (NFR-1); results are validated against the CPU reference within documented tolerances, and determinism-sensitive reductions use fixed ordering.

**Toolchain**: CUDA 13.2 (nvcc + NVRTC + cuBLAS) is the reference; the CMake build adds an optional CUDA language target guarded by device/toolkit detection (like the nanobind/Python option), and Triton is provisioned into the uv environment (`torch` + `triton`).

---

## 6. Distributed Symbolic Scaling via StochasticGraphExecutionEngine

To scale computations beyond a single node, NimbleCAS distributes computation tasks using the **`StochasticGraphExecutionEngine`** (`https://github.com/oldboldpilot/StochasticGraphExecutionEngine`).

### 6.1. Computation Graph Modeling
We represent complex symbolic-numeric systems (such as high-order Homotopy Analysis Method expansions or massive ODE/SDE parameter sweeps) as a Directed Acyclic Graph (DAG) using the stochastic task graph structures:
- **Tasks**: Nodes represent tasks (e.g. computing Adomian Polynomials, solving modular polynomial images, or running SDE paths).
- **Stochastic Scheduling**: Task nodes carry execution time estimates and variance models. The scheduler dynamically balances loads across local PPL CPU threads, local GPUs, and remote cluster workers.
- **Hardware Affinities**: Nodes declare affinities: `CPU_ONLY`, `GPU_ONLY`, or `HYBRID`.

### 6.2. Distributed Modular Computations and Memoization
The distributed scheduler optimizes symbolic execution using algebraic properties:
1. **Distributed Modular GCD**: The coordinator broadcasts modular polynomial GCD images (modulo different primes $p_i$) across the cluster. Remote nodes compute modular images independently, and the coordinator merges results.
2. **Distributed Hash-Consing**: The cluster implements a distributed memoization key-value table. Simplified sub-expressions are hashed and cached across the network, preventing redundant symbolic simplifications.
   - **Status: BUILT** — [`nimblecas.memo_dist`](reference/memo_dist.md), wired into `SgeeDistributedExecutor` behind two switches that both default off (`dedup_identical_tasks`, `memo`). Keyed on the canonical encoded task, so the registry fingerprint inside it retires stale entries automatically when the code changes. Measured POSITIVE across a 21-cell sweep ([memo-dist-bench.md](technical/memo-dist-bench.md)): the realised fraction of the theoretical saving is governed by task cost alone (~35% at 0.05 ms/task rising to ~99% at 50 ms) and is indifferent to duplicate ratio, over a measured coordinator floor of 17.1 µs per task.
3. **Data Locality Optimization**: Tasks are scheduled on nodes that already hold parent datasets (e.g. a downstream matrix calculation is scheduled on the specific GPU holding the parent matrix) to minimize inter-node TCP/IP or PCIe transfers.
   - **Status (2026-10-24): affinity routing CLOSED end to end; data locality still OPEN.** The filtered lease landed in SGEE and NimbleCAS consumes it (main@2cf106e — see the §0 summary): a worker now declines work it cannot serve, so routing by *category* works. Routing by *node* still needs the second addition below — learning which worker produced a result (SGEE zeroes `task_queue::Task::lease_owner` on terminal transitions). Per the owner, SGEE must expose no C interfaces (they violate its `config/cpp_details.txt`), so that addition is to be made as a C++ change and consumed through SGEE's exported C++ modules (`find_package(SGEE)`), not through `bindings/capi`. The history below is kept as written. **Earlier status: coordinator side BUILT (M8); routing BLOCKED at the C ABI, not in NimbleCAS.** `taskdag_sgee::affinity_placement` now builds the `placement` function from an `AffinityTable`, so every task is labelled and the label travels coordinator → broker → worker through the ABI's one `int placement` per task. `Affinity`/`to_placement` are no longer dead code. **Turning it on changes nothing today, and it says so**: `sgee_broker_lease` hands out the earliest pending task and accepts no locality key or filter, so no worker acts on the label. Two ABI additions are needed — a filtered lease (already in SGEE's core, proto, server and client since `28537cc5`; only the C shim is missing, an estimated 130-160 additive lines) and a way to learn which worker produced a result (`worker_id` is currently only ever an *input* to lease, so the coordinator cannot know where a parent's data lives). Both are specified in [sgee-locality-abi.md](technical/sgee-locality-abi.md).

---

## 7. Advanced Math & Analytical Solvers (including Esoterica)

NimbleCAS extends Joel Cohen's core symbolic algebra engine to support advanced mathematical branches and analytical approximation methods for non-linear systems.

### 7.1. Special Functions and Complex Numbers
- **Lambert W Function (`lambertW(z)`)**:
  - **Representation**: A `LambertWNode` holding a sub-expression $z$ and a branch integer $k \in \{0, -1\}$.
  - **Evaluation**: Evaluated analytically using Taylor series around $z=0$ for $|z| < \frac{1}{e}$. For complex or large values, Halley's numerical iteration method is executed in the complex plane:
    $$w_{n+1} = w_n - \frac{w_n e^{w_n} - z}{e^{w_n}(w_n + 1) - \frac{(w_n + 2)(w_n e^{w_n} - z)}{2w_n + 2}}$$
- **Complex Numbers**:
  - **Representation**: A `ComplexNode` holding the Cartesian pair $z = a + b i$, with $a, b$ kept as exact `Rational` (via `nimblecas.ratpoly`) whenever the parts are exact and as arbitrary symbolic sub-trees otherwise, so $\mathbb{Q}(i)$ arithmetic stays exact and Gaussian-rational results never drift to floating point.
  - **Field arithmetic**: Automatic simplification implements the complex field operations — addition/subtraction componentwise, multiplication $(a+bi)(c+di) = (ac-bd) + (ad+bc)i$, and division by rationalizing with the conjugate $\frac{z}{w} = \frac{z\bar w}{|w|^2}$ — canonicalizing to the $a + bi$ normal form.
  - **Conjugate, modulus, argument**: the complex conjugate $\bar z = a - b i$, modulus $|z| = \sqrt{a^2 + b^2}$ (exact surd where possible), and argument $\arg z = \operatorname{atan2}(b, a)$ taken on the principal branch $(-\pi, \pi]$.
  - **Polar / exponential form**: conversion to $z = r e^{i\theta} = r(\cos\theta + i\sin\theta)$ via **Euler's formula** $e^{i\theta} = \cos\theta + i\sin\theta$, with De Moivre's theorem $z^n = r^n(\cos n\theta + i\sin n\theta)$ used for integer powers.
  - **Roots & roots of unity**: the $n$ distinct $n$-th roots $z^{1/n} = r^{1/n}\exp\!\big(i\frac{\theta + 2\pi k}{n}\big)$ for $k = 0,\dots,n-1$, and the primitive **roots of unity** $\omega_k = e^{2\pi i k/n}$ (feeding the FFT twiddle factors of §7.3).
  - **Complex elementary functions**: $\exp$, $\log$ with explicit **branch-cut** bookkeeping (principal branch $\operatorname{Log} z = \ln|z| + i\arg z$ with a cut along the negative real axis), complex trigonometric/hyperbolic functions (related through $\cos z, \sin z$ and $\cosh z, \sinh z$), and complex powers $z^w = e^{w \operatorname{Log} z}$ (multivalued, principal-branch by default).
  - **Identities**: automatic simplification handles branch cuts, conjugation $\overline{z_1 z_2} = \bar z_1 \bar z_2$, Euler's-formula conversion ($e^{i\theta} \to \cos\theta + i\sin\theta$), and residue tagging feeding the Laurent-series/residue machinery of §7.3.

#### Trigonometric Identities
An identity-driven layer that extends automatic simplification (§2.2) with symbolic recognition and application of the standard trigonometric identities — used both to **normalize/simplify** trig expressions into canonical form and to **enable trig integrals** (feeding the table-driven integration layer of §7.19). Each identity is stored for fast speculative recall behind the shared identity/pattern filter (§9).
- **Pythagorean**: $\sin^2 x + \cos^2 x = 1$ and its derived forms $1 + \tan^2 x = \sec^2 x$, $1 + \cot^2 x = \csc^2 x$.
- **Angle-sum / difference**: $\sin(x\pm y) = \sin x\cos y \pm \cos x\sin y$, $\cos(x\pm y) = \cos x\cos y \mp \sin x\sin y$, $\tan(x\pm y) = \frac{\tan x \pm \tan y}{1 \mp \tan x\tan y}$.
- **Double-, half-, and multiple-angle**: $\sin 2x = 2\sin x\cos x$, $\cos 2x = \cos^2 x - \sin^2 x = 1 - 2\sin^2 x$, the half-angle forms $\sin^2\frac{x}{2} = \frac{1-\cos x}{2}$, and multiple-angle expansions via De Moivre / Chebyshev ($\cos nx = T_n(\cos x)$, §7.16).
- **Power-reduction**: $\sin^2 x = \frac{1-\cos 2x}{2}$, $\cos^2 x = \frac{1+\cos 2x}{2}$, and higher powers reduced to first-degree harmonics (the key rewrite for integrating powers of sine/cosine).
- **Product-to-sum & sum-to-product**: $2\sin x\cos y = \sin(x+y) + \sin(x-y)$, $\sin x + \sin y = 2\sin\frac{x+y}{2}\cos\frac{x-y}{2}$, and companions — used to linearize products and collapse sums.
- **Tangent half-angle (Weierstrass) substitution**: $t = \tan\frac{x}{2}$ giving $\sin x = \frac{2t}{1+t^2}$, $\cos x = \frac{1-t^2}{1+t^2}$, $dx = \frac{2}{1+t^2}\,dt$ — the canonical rationalizing substitution that turns any rational trig integrand into a rational function for the Hermite/Rothstein–Trager engine (§7.19).

#### Complex Analysis
Building on the `ComplexNode` field above, the engine treats holomorphic-function theory as a first-class analytical branch that reuses symbolic differentiation (§7.19), Laurent-series expansion and residue extraction (§7.3), and the contour/integration substrate of §7.19.
- **Cauchy's integral theorem & formula**: for $f$ holomorphic on and inside a closed contour $\gamma$, $\oint_\gamma f(z)\,dz = 0$, and the Cauchy integral formula $f^{(n)}(a) = \frac{n!}{2\pi i}\oint_\gamma \frac{f(z)}{(z-a)^{n+1}}\,dz$ recovers derivatives and Taylor coefficients from a contour.
- **Contour integration**: parameterized path integrals $\int_\gamma f\,dz$ over line segments, circular arcs, and keyhole/semicircular contours, with the **ML (estimation) inequality** bounding tail contributions as radii grow.
- **Laurent series & residue calculus**: Laurent expansion $f(z) = \sum_{k=-\infty}^{\infty} c_k (z-a)^k$ about an isolated singularity (§7.3), with the **residue** $\operatorname{Res}(f, a) = c_{-1}$ read off directly or via the pole-order formula $\operatorname{Res}(f,a) = \frac{1}{(m-1)!}\lim_{z\to a}\frac{d^{m-1}}{dz^{m-1}}\big[(z-a)^m f(z)\big]$.
- **Residue theorem applications**: $\oint_\gamma f\,dz = 2\pi i \sum_k \operatorname{Res}(f, a_k)$ used as an automated engine for evaluating **real definite integrals** (e.g. $\int_{-\infty}^{\infty}$ rational and rational$\times$trig integrands, $\int_0^{2\pi}$ trigonometric integrals via the $z = e^{i\theta}$ substitution) and **infinite sums** (through the $\pi\cot(\pi z)$ / $\pi\csc(\pi z)$ summation kernels, connecting to §7.3).

#### Blaschke Products
Bounded analytic self-maps of the unit disk, used as the **inner functions** in factorizations of bounded holomorphic functions and as building blocks for the residue/contour machinery above.
- **Finite Blaschke products**: for zeros $a_k$ in the open unit disk $|a_k| < 1$,
  $$B(z) = \prod_k \frac{|a_k|}{a_k}\,\frac{a_k - z}{1 - \overline{a_k}\,z},$$
  a rational holomorphic map with $|B(z)| = 1$ on the boundary $|z| = 1$ (the unimodular prefactor $|a_k|/a_k$ normalizes $B(0) > 0$); each factor is a disk automorphism (Möbius transformation of the disk).
- **Infinite Blaschke products**: the infinite product $B(z) = \prod_k \frac{|a_k|}{a_k}\,\frac{a_k - z}{1 - \overline{a_k}\,z}$ converges to a bounded analytic function on the disk **iff** the zeros satisfy the **Blaschke condition** $\sum_k (1 - |a_k|) < \infty$ (verified through the $\log$-to-series infinite-product convergence test of §7.3).
- **Role**: represented as a dedicated inner-function object carrying its zero multiset, Blaschke products are the canonical **inner factors** ($|B| = 1$ a.e. on the boundary) in the inner–outer factorization of bounded analytic ($H^\infty$) functions on the disk, and supply exact unimodular test functions for the contour-integration engine.

#### Riemann Zeta Function
A dedicated `ZetaNode` special function reusing the infinite-series/convergence engine (§7.3), the Bernoulli-number machinery (§7.18), and the complex-analytic continuation apparatus above.
- **Series & Euler product**: the Dirichlet series $\zeta(s) = \sum_{n\ge 1} n^{-s}$ for $\Re(s) > 1$, equal to the **Euler product** over primes $\zeta(s) = \prod_{p}\big(1 - p^{-s}\big)^{-1}$, which encodes the fundamental theorem of arithmetic and anchors analytic number theory.
- **Analytic continuation & functional equation**: continuation to $\mathbb{C}\setminus\{1\}$ (a simple pole at $s=1$ with residue $1$) via the **functional equation**
  $$\zeta(s) = 2^s \pi^{s-1} \sin\!\Big(\frac{\pi s}{2}\Big)\,\Gamma(1-s)\,\zeta(1-s),$$
  relating values at $s$ and $1-s$ across the critical strip.
- **Closed forms at integers**: even positive integers via Bernoulli numbers (cross-reference §7.18),
  $$\zeta(2n) = \frac{(-1)^{n+1} B_{2n} (2\pi)^{2n}}{2\,(2n)!} \quad(\text{e.g. } \zeta(2) = \tfrac{\pi^2}{6},\ \zeta(4) = \tfrac{\pi^4}{90}),$$
  and negative integers $\zeta(-n) = -\frac{B_{n+1}}{n+1}$, yielding the **trivial zeros** $\zeta(-2n) = 0$ at the negative even integers.
- **Critical line & Riemann Hypothesis**: the non-trivial zeros lie in the critical strip $0 < \Re(s) < 1$; the **Riemann Hypothesis** conjectures they all lie on the critical line $\Re(s) = \tfrac12$ — carried as documented context/metadata for numerical zero-location experiments rather than assumed.
- **Related $L$-functions**: the **Dirichlet eta** (alternating zeta) $\eta(s) = \sum_{n\ge1}(-1)^{n-1} n^{-s} = (1 - 2^{1-s})\zeta(s)$, which converges for $\Re(s) > 0$ and provides a continuation vehicle, and the general **Dirichlet $L$-function** $L(s,\chi) = \sum_{n\ge1}\chi(n) n^{-s}$ with its own Euler product over primes — the natural generalization of $\zeta$.

#### Abramowitz & Stegun / NIST DLMF Special-Function Catalogue
Owner 2026-12-22: "use the latest list of special functions by NIST which is a continuation of Abramowitz and stegun". The authority is now the **NIST DLMF, Version 1.2.9 (2026-12-15)**; status is tracked function by function in [dlmf-coverage.md](reference/dlmf-coverage.md), which supersedes the lists below where they differ.

Owner 2026-12-11: "make sure we have all the necessary norms and complex and non-complex functions defined from Abramowitz and Stegun including lambertw and others"; "if nimblecas does not define them add it to nimblecas backlog and also implement in sensen".
Defined today (symbolic call names): the elementary functions (`exp`, `ln`/`log`/`log10`/`log2`, `sin`, `cos`, `tan`, `cot`, `sec`, `csc`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`, `sqrt`, `abs`, `sign`), `gamma`, `digamma`, `erf`, `erfc`, `lambertW`, `dirac`, `heaviside`. Numeric evaluation of the special functions is in [`special`](reference/special.md). Planned above: the Lambert W node, complex numbers, the Riemann zeta node.
Each function below becomes a symbolic node with: the defining series/integral/ODE, derivative and antiderivative rules, special values, recurrences and functional equations, series and asymptotic expansions, branch cuts for complex arguments, simplification rules, LaTeX, and arbitrary-precision numeric evaluation cross-checked against sensen's numeric implementations (`src/special/`).
- **Elementary completions (A&S 4)**: `coth`, `sech`, `csch`, `acot`, `asec`, `acsc`, `acoth`, `asech`, `acsch`; complex principal branches and branch-cut bookkeeping for every inverse.
- **Lambert W (DLMF 4.13)**: all branches `lambertW(k, z)` (k in Z), not only k in {0, -1}; the Wright omega function.
- **Exponential and trigonometric integrals (A&S 5)**: `Ei`, `E1`, `En`, `li` (logarithmic integral), `Si`, `Ci`, `Shi`, `Chi`.
- **Gamma family (A&S 6)**: `polygamma(n, z)`, `beta`, `lgamma`, incomplete gamma `gammainc`/`gammaincc` (P, Q), incomplete beta `betainc` (I_x), Pochhammer, Barnes G (stretch).
- **Error-function family (A&S 7)**: `erfi`, `erfcx`, Faddeeva `w(z)`, Dawson, Fresnel `C`, `S`, Voigt profile.
- **Legendre functions (A&S 8)**: associated `P(nu, mu, z)`, `Q(nu, mu, z)`, non-integer degree; spherical harmonics.
- **Bessel family (A&S 9-11)**: `besselJ`, `besselY`, `besselI`, `besselK` (real/complex order and argument), Hankel `H1`, `H2`, spherical `j`, `y`, `i`, `k`, Airy `Ai`, `Bi` and derivatives, Kelvin `ber`, `bei`, `ker`, `kei`, Bessel integrals.
- **Struve family (A&S 12)**: Struve `H`, `L`; Anger, Weber.
- **Confluent hypergeometric (A&S 13)**: Kummer `M` (1F1), `U`, Whittaker `M`, `W`.
- **Coulomb wave functions (A&S 14)**: `F_L`, `G_L`.
- **Hypergeometric (A&S 15, DLMF 16)**: `hyp2f1` with Gauss contiguous relations, Euler/Pfaff/Kummer transformations and analytic continuation; general `pFq`; Meijer G and Fox H (stretch).
- **Elliptic (A&S 16-18)**: complete/incomplete elliptic integrals `ellipticK`, `ellipticE`, `ellipticF`, `ellipticPi`, Carlson `RF`, `RD`, `RJ`, `RC`; Jacobi `sn`, `cn`, `dn` (and the other nine); theta functions `theta1..4`; Weierstrass `wp`, `zeta_w`, `sigma_w`; the AGM.
- **Parabolic cylinder (A&S 19)**: `U(a, x)`, `V(a, x)`, `D_nu(z)`.
- **Mathieu and spheroidal (A&S 20-21)**: Mathieu `ce`, `se` and characteristic values; prolate/oblate spheroidal wave functions.
- **Orthogonal polynomials (A&S 22)**: Jacobi, Gegenbauer, Chebyshev T/U/V/W, Legendre, Laguerre (generalized), Hermite H/He as symbolic families with recurrences, Rodrigues formulas and Gauss quadrature nodes (coordinate with sensen.hol orthopoly).
- **Number-theoretic special functions (A&S 23)**: Bernoulli and Euler numbers and polynomials, Hurwitz zeta, Dirichlet eta and beta, polylogarithm `Li(s, z)`, dilogarithm, Clausen, Lerch Phi (Riemann zeta node is planned above).
- **Probability functions (A&S 26)**: normal CDF/quantile, chi-square, Student t, F, gamma and beta distributions via the incomplete gamma/beta nodes (coordinate with §7.7.3).
- **Miscellaneous (A&S 27)**: Debye functions, Planck / Bose-Einstein and Fermi-Dirac integrals, Einstein functions.
- **Norms**: symbolic vector p-norms (1 <= p <= inf), matrix induced 1/2/inf norms, Frobenius, nuclear/Schatten norms, and the complex modulus of vectors/matrices, with the norm-equivalence and sub-multiplicativity rules used by the simplifier.


### 7.2. Linear Algebra, Decompositions, and Iterative Solvers
- **Symbolic Matrices**: A `MatrixNode` containing a 2D vector of sub-expressions.
- **Cholesky Decomposition**: Computes the Cholesky factor $L$ of a symmetric positive-definite matrix $A$ ($A = L L^T$) using:
  $$L_{j,j} = \sqrt{A_{j,j} - \sum_{k=1}^{j-1} L_{j,k}^2}, \quad L_{i,j} = \frac{1}{L_{j,j}} \left( A_{i,j} - \sum_{k=1}^{j-1} L_{i,k} L_{j,k} \right) \text{ for } i > j$$
  parallelized over CPU registers (AVX-512) and GPU warps.
- **Eigenvalue Solvers**:
  - **Dense QR Algorithm**: Computes all eigenvalues via iterative QR decompositions ($A_k = Q_k R_k$, $A_{k+1} = R_k Q_k$) using Householder reflections.
  - **Lanczos Iteration**: Tridiagonalizes large symmetric matrices $A$ to extract extreme eigenvalues (Ritz values) with low memory footprint.
  - **Arnoldi Iteration**: Builds an orthonormal basis of the Krylov subspace for general non-symmetric matrices, computing upper Hessenberg matrices to solve generalized eigenvalue problems.
- **Iterative Linear Solvers**: Solves large sparse systems $A x = b$:
  - **Stationary Methods**: Jacobi, Gauss-Seidel, and Successive Over-Relaxation (SOR) with dynamic relaxation parameters $\omega$.
  - **Krylov Subspace Solvers**: Conjugate Gradient (CG) for positive-definite systems, GMRES with Gram-Schmidt orthogonalization, and BiCGSTAB for general sparse systems, utilizing block Jacobi preconditioners.

#### Special Matrix Structures
Every `MatrixNode` (backed by the already-implemented `nimblecas.matrix` module of exact-`Rational` dense matrices) carries a **structure tag** detected at construction (or asserted by the caller) so that downstream operations select a structure-aware fast path and compact storage rather than treating the matrix as dense-general.
- **Symmetry classes** (over $\mathbb{R}$ or, via the complex field of §7.1, over $\mathbb{C}$): **symmetric / Hermitian** $A = A^\dagger$, **skew-symmetric / skew-Hermitian** $A = -A^\dagger$, **orthogonal / unitary** $A^\dagger A = I$, **normal** $A A^\dagger = A^\dagger A$, and **positive-(semi)definite** (verified by the Cholesky / $LDL^\dagger$ test below).
- **Bandedness / triangularity**: **diagonal**, **bidiagonal**, **tridiagonal**, general **banded** with lower/upper bandwidth $(p, q)$, **upper/lower triangular**, and **upper/lower Hessenberg** (one sub-/super-diagonal off triangular).
- **Displacement / combinatorial structure**: **Toeplitz** (constant diagonals), **Hankel** (constant anti-diagonals), **circulant** (cyclic Toeplitz), **Vandermonde**, **permutation**, **block / block-diagonal**, and **sparse** (compressed storage feeding the iterative solvers above).
- **Storage & dispatch**: the tag selects packed storage (only the band, the generating vector of a Toeplitz/circulant, the diagonal, …) and routes to the structure-aware algorithms of the fast-algorithm subsection below; Hermitian/unitary tags additionally carry the complex-conjugate bookkeeping of §7.1.

#### Matrix Decompositions
A unified factorization layer, structure-tag aware (a symmetric positive-definite input dispatches to Cholesky, a Hermitian input to a real-spectrum eigensolver, and so on):
- **LU**: Gaussian elimination with **partial** (row) or **full** (row+column) pivoting, $PA = LU$ (or $PAQ = LU$), driving general solves, determinants, and inverses.
- **Cholesky & $LDL^\dagger$**: for Hermitian/symmetric positive-definite $A = LL^\dagger$ (the Cholesky bullet above) and the pivoted, square-root-free $A = LDL^\dagger$ for indefinite Hermitian systems.
- **QR**: **Householder** reflections (backward-stable default), **Givens** rotations (structure-preserving for Hessenberg/banded matrices and updating), and **modified Gram–Schmidt**, $A = QR$.
- **Hessenberg / tridiagonal reduction**: orthogonal/unitary reduction of a general matrix to **upper Hessenberg** (and a Hermitian matrix to **tridiagonal**) form as the condensation step before the QR eigenvalue iteration.
- **Eigen-decomposition**: real-spectrum solvers for Hermitian/symmetric matrices (**Jacobi rotations** or the **symmetric / tridiagonal QR** algorithm) and, for general matrices, the **Francis double-shift QR** iteration on Hessenberg form, extending the dense-QR / Lanczos / Arnoldi solvers already listed.
- **Schur, Jordan & spectral**: the **Schur decomposition** $A = QTQ^\dagger$ (unitary $Q$, upper-triangular $T$), the **Jordan canonical form** $A = PJP^{-1}$ for the exact defective/symbolic case, and the **spectral decomposition** $A = \sum_i \lambda_i P_i$ for normal matrices.
- **SVD & polar**: the **singular value decomposition** $A = U\Sigma V^\dagger$ and the **polar decomposition** $A = UP$ (unitary factor $\times$ Hermitian positive-semidefinite factor), related through the SVD.

> **Realized** across the canonical-form / decomposition modules: [`qrschur`](reference/qrschur.md) (exact Gram–Schmidt orthogonal QR over `Q` + numeric Householder QR and Francis real-**Schur** form), [`frobenius`](reference/frobenius.md) (**rational canonical form** exactly over `Q` via the Smith normal form of `xI − A`), [`jordan`](reference/jordan.md) (**Jordan form** `A = PJP⁻¹` with the transforming `P`, exact over `Q` and over a quadratic extension `Q(α)` built on [`algnum`](reference/algnum.md)), [`cheigen`](reference/cheigen.md) (eigenvalues of complex/Hermitian matrices), and [`kronprod`](reference/kronprod.md) (**Kronecker/direct/Hadamard** products with the `vec` identities). [`svd`](reference/svd.md) has the numeric singular value and polar decompositions. The general splitting-field Jordan form (degree ≥ 3) remains future work.

#### Matrix Functions, Invariants & Transforms
- **Matrix functions**: the **matrix exponential** $e^{A}$ by **scaling-and-squaring with a Padé approximant** (§7.5) or by an **eigen- / Schur–Parlett** evaluation, the **logarithm** $\log A$, **square root** $A^{1/2}$, and general **$f(A)$** via the Schur–Parlett recurrence; integer and real **powers** $A^k$, the **inverse** $A^{-1}$, and the **Moore–Penrose pseudoinverse** $A^+$ (from the SVD).
- **Scalar invariants**: **determinant**, **trace**, **rank**, and **condition number** $\kappa(A) = \|A\|\,\|A^{-1}\|$.
- **Norms**: the induced $1$-, $2$- (spectral, $= \sigma_{\max}$), and $\infty$-norms, the **Frobenius** norm $\|A\|_F = \sqrt{\sum_{ij}|a_{ij}|^2}$, and the **nuclear** norm $\|A\|_* = \sum_i \sigma_i$.
- **Products & sums of spaces**: the **Kronecker / tensor product** $A \otimes B$ and the **direct sum** $A \oplus B$, with the identities $(A\otimes B)(C\otimes D) = AC \otimes BD$ and $\operatorname{vec}(AXB) = (B^\top \otimes A)\operatorname{vec}(X)$ used to linearize matrix (Sylvester/Lyapunov) equations.
- **Characteristic apparatus**: the **characteristic polynomial** $p_A(\lambda) = \det(\lambda I - A)$ and the **minimal polynomial**, the **Cayley–Hamilton theorem** $p_A(A) = 0$ (used to reduce high powers and express $A^{-1}$ / $f(A)$ as a polynomial in $A$), and the **adjugate** $\operatorname{adj}(A)$ with $A\,\operatorname{adj}(A) = \det(A)\,I$.
- **Similarity & congruence**: **similarity** transforms $A \mapsto P^{-1}AP$ (preserving the spectrum, underlying the eigen / Jordan / Schur forms) and **congruence** transforms $A \mapsto P^\dagger A P$ (preserving inertia, Sylvester's law).

#### Structure-Aware Fast Algorithms
Recognized structure (above) is exploited for asymptotically faster, more stable kernels:
- **Triangular solves**: forward / back substitution in $O(n^2)$ for the triangular factors of LU / QR / Cholesky.
- **Banded factorizations**: banded LU / Cholesky in $O(n\,pq)$ / $O(n p^2)$, and the **Thomas algorithm** (§7.14) for the tridiagonal case.
- **Toeplitz solvers**: the **Levinson–Durbin** recursion in $O(n^2)$ (and a superfast $O(n\log^2 n)$ variant), used directly for the **Yule–Walker** equations of AR time-series estimation (§7.8.4).
- **Circulant via FFT**: circulant matrices are diagonalized by the DFT, $C = F^{-1}\operatorname{diag}(\hat c)\,F$, so mat-vec products and linear solves run in $O(n\log n)$ through the FFT layer (§7.3) — the same primitive underlying fast Toeplitz mat-vecs by circulant embedding.
- **Hessenberg QR iteration**: eigenvalue iteration on the condensed Hessenberg / tridiagonal form costs $O(n^2)$ per sweep instead of the $O(n^3)$ of a dense sweep.
- **Hermitian / unitary exploitation**: Hermitian structure guarantees a **real spectrum** and orthogonal eigenvectors, enabling the stable symmetric eigensolvers above; unitary structure gives $A^{-1} = A^\dagger$ for free.

#### Tensor Analysis
Tensors generalize the rank-2 **matrices** of §7.2 and rank-1 **vectors** to arbitrary rank/order; the algebraic layer lives here alongside the matrix engine, while the differential-geometric operators extend the vector-calculus module of §7.19.
- **Tensors & tensor algebra**: a `TensorNode` holding multilinear components with tracked **covariant (lower)** and **contravariant (upper)** index slots of arbitrary rank, contracted under the **Einstein summation convention** (a repeated upper/lower index pair is summed implicitly). The **metric tensor** $g_{ij}$ and its inverse $g^{ij}$ ($g^{ik}g_{kj} = \delta^i_j$) **raise and lower** indices ($v^i = g^{ij}v_j$), with the **Kronecker delta** $\delta^i_j$ and the **Levi-Civita symbol** $\varepsilon_{ijk\ldots}$ as built-in invariant tensors. Core operations: the **outer (tensor) product** $\otimes$ (rank-additive), **contraction** over an upper/lower pair (rank-reducing by two; the **trace** $T^i{}_i$ is the rank-2 case), and the **symmetrization** $T_{(ij)}$ / **antisymmetrization** $T_{[ij]}$ projectors.
- **Tensor calculus (differential geometry)**: extends the vector-calculus operators (§7.19) to curved/curvilinear coordinates. The **covariant derivative** $\nabla_i$ corrects the partial derivative with **Christoffel symbols** $\Gamma^k_{ij} = \tfrac12 g^{kl}\big(\partial_i g_{jl} + \partial_j g_{il} - \partial_l g_{ij}\big)$ derived symbolically from the metric (so $\nabla_i v^k = \partial_i v^k + \Gamma^k_{ij}v^j$), driving **parallel transport** and the **geodesic** equation $\ddot{x}^k + \Gamma^k_{ij}\dot{x}^i\dot{x}^j = 0$. Curvature is assembled as the **Riemann tensor** $R^\rho{}_{\sigma\mu\nu} = \partial_\mu\Gamma^\rho_{\nu\sigma} - \partial_\nu\Gamma^\rho_{\mu\sigma} + \Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma} - \Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma}$, contracting to the **Ricci tensor** $R_{\mu\nu} = R^\rho{}_{\mu\rho\nu}$, the **scalar curvature** $R = g^{\mu\nu}R_{\mu\nu}$, and the **Einstein tensor** $G_{\mu\nu} = R_{\mu\nu} - \tfrac12 R\,g_{\mu\nu}$. The curvilinear operators generalize §7.19: gradient $\nabla_i f$, divergence $\nabla_i v^i = \tfrac{1}{\sqrt{g}}\partial_i(\sqrt{g}\,v^i)$, curl (via $\varepsilon$), and the **Laplace–Beltrami** operator $\Delta f = \tfrac{1}{\sqrt{g}}\partial_i\big(\sqrt{g}\,g^{ij}\partial_j f\big)$.
- **Differential forms & exterior calculus**: antisymmetric covariant tensors as **$p$-forms**, combined by the **wedge product** $\wedge$ (graded-anticommutative, $\alpha\wedge\beta = (-1)^{pq}\beta\wedge\alpha$), differentiated by the **exterior derivative** $d$ (raising a $p$-form to a $(p{+}1)$-form, with the nilpotency $d^2 = 0$), and dualized by the metric-dependent **Hodge star** $\star$. The **generalized Stokes theorem** $\int_M d\omega = \int_{\partial M}\omega$ unifies the Green / Stokes / divergence theorems already recorded under §7.19's multiple integrals (each is a low-dimensional instance), and $d^2 = 0$ together with $\star$ recovers the curl-of-gradient and divergence-of-curl identities.

### 7.3. Series, Transforms, Wavelets, and Spectral Methods
- **Taylor, Laurent, and Puiseux Series**:
  - **Taylor's Series**: Computes univariate expansions around point $z = a$ up to order $n$:
    $$f(z) \approx \sum_{k=0}^n \frac{f^{(k)}(a)}{k!} (z-a)^k$$
    acting on both the **real** ($\mathbb{R}$) and **complex** ($\mathbb{C}$) domains. Leverages high-order symbolic differentiation or composite lookup compositions.
  - **Laurent & Puiseux Series**: Supports negative power terms (for pole singularities) and fractional power terms (for branch points). Evaluates residues at poles using $\operatorname{Res}(f, a) = a_{-1}$.
  - **Convergence Radius**: Calculates the radius of convergence $R$ using the Cauchy-Hadamard formula:
    $$R = \frac{1}{\limsup_{k\to\infty} \sqrt[k]{|a_k|}}$$
- **Series & Sequence Manipulation**:
  - **Gosper's Hypergeometric Summation**: Determines if a sum $S_n = \sum_{k=0}^{n-1} t_k$ of a hypergeometric term $t_k$ (where $t_{k+1}/t_k$ is a rational function of $k$) can be written in closed-form $S_n = z_n - z_0$ by solving the key equation for a polynomial $y(k)$:
    $$\frac{t_{k+1}}{t_k} = \frac{p(k+1)}{p(k)} \frac{q(k)}{r(k+1)}$$
  - **Series Reversion & Cauchy Products**: Composes series coefficients via Lagrange Inversion (reversing $w = f(z)$ to find $z = f^{-1}(w)$) and evaluates products $A(z)B(z) = \sum_n (\sum_{k=0}^n a_k b_{n-k}) z^n$ optimized using parallel zero-copy views.
- **Products of Series**: the **Cauchy product** of two series $\left(\sum_n a_n\right)\left(\sum_n b_n\right) = \sum_n c_n$ has coefficients $c_n = \sum_{k=0}^{n} a_k b_{n-k}$ (a discrete convolution, dispatched to the SIMD/GPU coefficient-multiply path of §5.3 for high degree, Karatsuba above a tuned crossover). Convergence of the product series is certified by **Mertens' theorem** — if $\sum a_n$ and $\sum b_n$ both converge and **at least one converges absolutely**, then $\sum c_n$ converges to the product of the two sums — with Abel's theorem covering the boundary case when only Cesàro/Abel summability is available. This is the multiplicative core of **power-series multiplication and composition**: composing $f(g(z))$ propagates coefficients through the same convolution, and for algebraic/differential relations the product's coefficients are captured as a **recurrence** $c_n = \dots$ (a difference equation, §7.9) so the whole product series is generated term-by-term without re-convolving.
- **Infinite Series & Convergence Tests**: Given an infinite series $\sum_{n} a_n$, the engine decides convergence/divergence with a full battery of symbolic tests, applied in a heuristic waterfall (cheapest/most decisive first) and each returning a verdict with the witnessing quantity (limit, ratio, comparison series, …):
  - **$n$-th-term (divergence) test**: if $\lim_{n\to\infty} a_n \ne 0$ the series diverges (a necessary-condition screen run first).
  - **Geometric & $p$-series**: closed verdicts for $\sum r^n$ (converges iff $|r| < 1$, to $\frac{a}{1-r}$) and $\sum n^{-p}$ (converges iff $p > 1$), used as the canonical comparison yardsticks.
  - **Comparison & limit-comparison**: bound $a_n$ against a known series, or test $\lim_{n\to\infty} a_n/b_n \in (0,\infty)$ for like-behaved $b_n$.
  - **Ratio (d'Alembert)** $L = \lim_{n\to\infty}\left|\frac{a_{n+1}}{a_n}\right|$ and **root (Cauchy)** $L = \limsup_{n\to\infty}\sqrt[n]{|a_n|}$: converge for $L < 1$, diverge for $L > 1$, inconclusive at $L = 1$.
  - **Integral test**: for eventually positive-decreasing $a_n = f(n)$, tie $\sum a_n$ to $\int^\infty f(x)\,dx$ via the symbolic integration engine (§7.19).
  - **Alternating (Leibniz)**: $\sum (-1)^n b_n$ with $b_n \downarrow 0$ converges, with the tail bound $|R_N| \le b_{N+1}$; plus **Dirichlet** and **Abel** tests for $\sum a_n b_n$ with bounded partial sums / monotone factors.
  - **Raabe** $\lim_{n\to\infty} n\big(\frac{a_n}{a_{n+1}} - 1\big)$ and **Cauchy condensation** $\sum a_n \leftrightarrow \sum 2^n a_{2^n}$: sharper tests for the $L=1$ boundary cases (e.g. $\sum \frac1{n(\ln n)^p}$).
  - **Absolute vs conditional convergence**: classify $\sum |a_n|$ separately; conditionally convergent series carry a **Riemann rearrangement** caveat (terms can be reordered to any sum), so reordering rewrites are blocked unless absolute convergence is established.
  - **Radius / interval of convergence**: for power series $\sum a_n (z-z_0)^n$, the radius $R = 1/\limsup_n \sqrt[n]{|a_n|}$ (Cauchy–Hadamard, consistent with the Laurent/Taylor radius above) with explicit endpoint testing to fix the open/closed **interval of convergence** on $\mathbb{R}$.
- **Infinite Products**: convergence of $\prod_n (1 + a_n)$ is decided by the **$\log$-to-series transform** $\log\prod_n(1+a_n) = \sum_n \log(1+a_n)$, reducing to the series tests above; the product converges (to a non-zero limit) iff $\sum_n |a_n| < \infty$ (absolute convergence of the associated series). Blaschke-product convergence (§7.1) reuses exactly this criterion.
- **Infinite-Product Identities**: a catalog of canonical closed-form product identities the engine **recognizes and rewrites** (in either direction), each verified against the convergence criterion above:
  - **Euler product for sine**: $\sin(\pi z) = \pi z \prod_{n\ge1}\big(1 - \frac{z^2}{n^2}\big)$ — the factorization over the integer zeros of $\sin$, underlying the $\zeta(2n)$ closed forms (§7.1).
  - **Wallis product**: $\frac{\pi}{2} = \prod_{n\ge1}\frac{4n^2}{4n^2 - 1} = \prod_{n\ge1}\frac{2n}{2n-1}\cdot\frac{2n}{2n+1}$.
  - **Viète's formula**: $\frac{2}{\pi} = \prod_{n\ge1}\cos\!\big(\frac{\pi}{2^{n+1}}\big) = \frac{\sqrt2}{2}\cdot\frac{\sqrt{2+\sqrt2}}{2}\cdots$ (nested-radical form).
  - **Gamma reflection & Weierstrass product**: the reflection formula $\Gamma(z)\Gamma(1-z) = \frac{\pi}{\sin(\pi z)}$ (a direct consequence of the sine product), and the Weierstrass product for the reciprocal Gamma $\frac{1}{\Gamma(z)} = z\,e^{\gamma z}\prod_{n\ge1}\big(1 + \frac{z}{n}\big)e^{-z/n}$ (with the Euler–Mascheroni constant $\gamma$).
  - **Euler product for $\zeta$**: $\zeta(s) = \prod_{p}\big(1 - p^{-s}\big)^{-1}$ over primes (cross-reference the Riemann-zeta subsection, §7.1).
- **Wavelets**: Modules for Continuous Wavelet Transform (CWT) and Discrete Wavelet Transform (DWT), containing precompiled filters (Haar, Daubechies 4/8, Morlet) optimized via SIMD vector registers.
- **Spectral and Pseudo-Spectral Methods**: Solves differential equations numerically by representing the solution $u(x)$ as a sum of global basis functions:
  - **Fourier Collocation & Pseudo-Spectral Derivatives**: Evaluates derivatives in frequency space using the FFT ($\widehat{u'} = i k \widehat{u}$), while evaluating non-linear products directly on the physical grid to bypass convolution calculations.
  - **Orszag 2/3-rule Dealiasing**: To eliminate quadratic aliasing errors from grid-domain products, the engine zeros out the upper third of the computed Fourier spectrum ($|k| \ge \frac{2}{3} \frac{N}{2}$) at each time step.
  - **Chebyshev Collocation**: Used for non-periodic boundaries, mapping grid points to Chebyshev-Gauss-Lobatto nodes $x_j = \cos(\pi j / N)$ and computing spatial derivatives via Chebyshev differentiation matrices.
- **Multi-dimensional Fourier transforms**: the $n$-dimensional continuous Fourier transform and its inverse,
  $$\hat{f}(\mathbf{k}) = \int_{\mathbb{R}^n} f(\mathbf{x})\,e^{-i\mathbf{k}\cdot\mathbf{x}}\,d\mathbf{x}, \qquad f(\mathbf{x}) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} \hat{f}(\mathbf{k})\,e^{\,i\mathbf{k}\cdot\mathbf{x}}\,d\mathbf{k},$$
  computed by **separable (tensor-product)** application of the 1-D transform along each axis, since the kernel $e^{-i\mathbf{k}\cdot\mathbf{x}} = \prod_j e^{-i k_j x_j}$ factorizes. The discrete case is the multi-dimensional **DFT/FFT**, evaluated dimension-by-dimension (row–column / axis-by-axis decomposition) by reusing the existing 1-D FFT layer along each index in turn. This drives multi-dimensional PDE solves (Poisson, heat, wave) through the same spectral/pseudo-spectral machinery above — e.g. the Poisson equation $\nabla^2 u = f$ transforms to $-|\mathbf{k}|^2 \hat{u} = \hat{f}$, solved algebraically per Fourier mode and inverted back with the multi-dimensional FFT.
- **Fourier Convolution Theorem**: the transform of a convolution is the pointwise product of transforms, $\widehat{f * g} = \hat f\,\hat g$, with the **dual** (multiplication $\leftrightarrow$ convolution) relation $\widehat{f\cdot g} = \frac{1}{2\pi}\,\hat f * \hat g$. This yields **fast convolution** in $O(N\log N)$ — both linear and circular convolution — by transforming, multiplying, and inverting through the FFT layer, reusing the multi-dimensional (separable) FFT above for image/field convolutions and the pseudo-spectral non-linear products of the spectral solvers. The discrete **Cauchy product** of two coefficient sequences ($c_n = \sum_k a_k b_{n-k}$, above) is exactly this convolution in the polynomial/series setting, unifying series multiplication with the transform convolutions here (and dispatched to the same FFT-based fast path for high degree).
- **Power Spectral Density (PSD)**: for a stationary process the PSD is the Fourier transform of the autocovariance (the **Wiener–Khinchin theorem**) $S(\omega) = \mathcal{F}\{\gamma(h)\} = \sum_h \gamma(h)\,e^{-i\omega h}$ (cross-reference the time-series autocovariance/ACF of §7.7.2 and §7.8.4), with the **Parseval/Plancherel** energy identity $\int |f|^2\,dx = \frac{1}{2\pi}\int |\hat f|^2\,d\omega$ (equivalently $\gamma(0) = \frac{1}{2\pi}\int S(\omega)\,d\omega$) tying total variance to integrated spectrum, and **periodogram** estimation $\hat S(\omega) = \frac{1}{N}\big|\sum_t x_t e^{-i\omega t}\big|^2$ (with windowing/averaging) computing the spectrum directly from data through the FFT.

### 7.4. Singular Perturbation of ODEs
- **Matched Asymptotic Expansions**: Solves boundary layer problems of the form $\epsilon y'' + p(x)y' + q(x)y = 0$.
- **Implementation**:
  1. Identifies singular perturbation terms by searching for parameter symbol $\epsilon$ multiplying high-order derivatives.
  2. Solves the **Outer Expansion** by setting $\epsilon = 0$.
  3. Solves the **Inner Expansion** in the boundary layer by introducing the stretched coordinate $\tilde{x} = \frac{x-a}{\epsilon^\alpha}$.
  4. Automatically matches coefficients using Prandtl's matching condition.

### 7.5. Homotopy Methods (HAM, ADM, HPM, HAP)
For highly non-linear differential equations where classical perturbation methods fail, NimbleCAS implements symbolic solvers using homotopy expansions.

#### 1. Homotopy Analysis Method (HAM)
- Constructs a continuous mapping from an initial guess $u_0(t)$ to the exact solution $u(t)$.
- **Deformation Equation**:
  $$(1-p)\mathcal{L}[\phi(t;p) - u_0(t)] = p h \mathcal{H}(t) \mathcal{N}[\phi(t;p)]$$
  where $p \in [0, 1]$ is the embedding parameter, $h$ is the auxiliary parameter (used to plot the $h$-curves to determine convergence), $\mathcal{L}$ is the auxiliary linear operator, and $\mathcal{N}$ is the non-linear operator.
- **Solver**: Symbolically differentiates the deformation equation $m$ times with respect to $p$, divides by $m!$, sets $p=0$, and solves the resulting linear equations recursively.

#### 2. Adomian Decomposition Method (ADM)
- Decomposes the solution as $u = \sum_{n=0}^{\infty} u_n$ and the non-linear term $N(u) = \sum_{n=0}^{\infty} A_n$ where $A_n$ are the **Adomian Polynomials**.
- **Polynomial Generation**:
  $$A_n = \frac{1}{n!} \left[ \frac{d^n}{dp^n} N\left( \sum_{i=0}^{\infty} p^i u_i \right) \right]_{p=0}$$
- **Solver**: NimbleCAS recursively computes $A_n$ symbolically using higher-order symbolic differentiation and solves:
  $$u_{n+1} = L^{-1}(A_n)$$
  where $L^{-1}$ is the integral operator.

#### 3. Homotopy Perturbation Method (HPM) and Homotopy Analysis Protocol (HAP)
- Combines perturbation theory with homotopy, constructing:
  $$H(u, p) = (1-p)[L(u) - L(u_0)] + p[A(u) - f(r)] = 0$$
- Solves the sequence of linear problems for each coefficient of $p^k$, executing the **Homotopy Analysis Protocol (HAP)** to verify the boundaries of convergence.

#### 4. Padé Approximations
- Computes rational approximations $[M/N](x)$ of a symbolic function around $x=0$ by extracting its Taylor expansion $f(x) = \sum_{k=0}^{M+N} c_k x^k$.
- Solves the Hankel matrix system of linear equations for denominator coefficients $q_i$ and computes numerator coefficients $p_j$ using:
  $$\sum_{j=0}^{k} c_{k-j} q_j = p_k \quad (\text{with } q_0=1, q_i=0 \text{ for } i > N, p_j=0 \text{ for } j > M)$$
  utilizing dynamic SIMD execution for numeric coefficients.

#### 5. Continued Fractions
- Implementation of **Viskovatov's algorithm** to convert power series directly into continued fraction representations:
  $$f(x) \approx b_0 + \frac{a_1 x}{b_1 + \frac{a_2 x}{b_2 + \frac{a_3 x}{\dots}}}$$
- Evaluates the $n$-th convergent $A_n/B_n$ using the forward recurrence relation:
  $$A_n = b_n A_{n-1} + a_n x A_{n-2}, \quad B_n = b_n B_{n-1} + a_n x B_{n-2}$$
  to enable highly stable and fast numerical evaluation of special transcendental functions on the CPU and GPU.

### 7.6. Laplace Methods and Integral Transforms
- **Laplace Transforms**: Table-driven and rule-based forward and inverse Laplace transform algorithms, handling convolution theorem, delta functions, and step functions.
- **Laplace Convolution Theorem**: the transform of a convolution is the product of transforms,
  $$\mathcal{L}\{(f * g)(t)\} = F(s)\,G(s), \qquad (f * g)(t) = \int_0^t f(\tau)\,g(t-\tau)\,d\tau,$$
  applied in both directions — factoring a product $F(s)G(s)$ so its inverse is a time-domain convolution (rather than partial-fractioning), and collapsing a convolution integral into an algebraic product. This is the engine behind solving **Volterra integral equations** and the **renewal equation** $m = F + m * dF$ in transform space (cross-reference the renewal-theory / stochastic Laplace subsection §7.8.5, where $\tilde m(s) = \tilde f(s)/(1 - \tilde f(s))$).
- **Laplace's Approximation Method**: Integrals of the form $I(M) = \int_a^b e^{M f(x)} g(x) dx$ are approximated asymptotically for large $M$ using:
  $$I(M) \approx \sqrt{\frac{2\pi}{M |f''(x_0)|}} e^{M f(x_0)} g(x_0)$$
  where $x_0 \in (a, b)$ is the unique point where $f(x)$ attains its maximum.
- **Multi-dimensional / multivariate Laplace transforms**: the 2-D and $n$-D Laplace transform
  $$F(s_1,\dots,s_n) = \int_0^\infty\!\!\cdots\int_0^\infty f(t_1,\dots,t_n)\,e^{-(s_1 t_1 + \cdots + s_n t_n)}\,dt_1\cdots dt_n,$$
  computed as **iterated 1-D transforms** (one $t_i$ at a time, since $e^{-\sum_i s_i t_i} = \prod_i e^{-s_i t_i}$ separates) over the table- and rule-driven engine above, together with the corresponding multidimensional inversion. Used for multi-variable and PDE initial-boundary-value problems and for the **joint distributions** of several non-negative random variables — the multivariate Laplace–Stieltjes transform $\mathbb{E}\!\big[e^{-\sum_i s_i X_i}\big]$ (cross-referencing §7.7.4) — reusing the multiple-integral machinery of §7.19 for the iterated integration.

### 7.7. Statistics, Probability, Moments & Generating Functions
NimbleCAS treats statistics and probability as a first-class analytical branch that reuses the exact-arithmetic (`nimblecas.ratpoly` `Rational`), symbolic integration/differentiation (§7.19), combinatorics/Bernoulli-number (§7.18) and parallel/GPU (§4, §5, §6) substrates already specified, so estimators are computed *symbolically and exactly* wherever possible and vectorized when only numeric values are required.
- **Generating Functions**: Algebraic solvers to convert linear recurrence equations to generating functions $G(x) = \sum a_n x^n$. Computes Taylor series coefficients of rational/transcendental generating functions to find closed-form recurrence sequences.
- **Probability distributions**: Symbolic representation of continuous/discrete PDFs. Computes expected values and variances using symbolic integration:
  $$\mathbb{E}[X] = \int_{-\infty}^{\infty} x \cdot f(x) dx$$
- **Inclusion–exclusion & Bonferroni bounds**: the combinatorial **inclusion–exclusion principle** $\left|\bigcup_i A_i\right| = \sum_i |A_i| - \sum_{i<j} |A_i \cap A_j| + \cdots + (-1)^{n+1}\left|\bigcap_i A_i\right|$ (the counting form reused by §7.18) and its probability form $P\!\left(\bigcup_i E_i\right) = \sum_{k\ge1} (-1)^{k+1}\!\!\sum_{|S|=k} P\!\left(\bigcap_{i\in S} E_i\right)$. Truncating the alternating sum after $k$ terms gives the **Bonferroni inequalities** — the successive partial sums bound $P(\bigcup_i E_i)$ alternately from above (odd $k$) and below (even $k$) — whose first-order case is the **union bound** $P\!\left(\bigcup_i E_i\right) \le \sum_i P(E_i)$ used pervasively in the tail-bound (§7.7.6) and probabilistic-method (§7.18) analyses.

#### 7.7.1. Descriptive Statistics
Summary statistics over a data vector (or a symbolic sample) are grouped into location, dispersion, and shape, and are computed by **numerically stable, parallel** algorithms mapped onto the `nimblecas.parallel` fork-join engine. On integer/rational data every quantity is carried as an exact `Rational` (via `nimblecas.ratpoly`), so e.g. a variance over integer samples is a reduced fraction rather than a rounded float.
- **Location**: arithmetic mean $\bar{x} = \frac{1}{n}\sum_i x_i$, weighted mean $\frac{\sum_i w_i x_i}{\sum_i w_i}$, geometric mean $\left(\prod_i x_i\right)^{1/n}$ (evaluated as $\exp\!\big(\tfrac1n\sum_i \ln x_i\big)$ for stability), harmonic mean $n / \sum_i x_i^{-1}$, **median** and general **quantiles / percentiles** (order-statistic selection with configurable interpolation), and the **mode**.
- **Dispersion**: population variance $\sigma^2 = \frac{1}{n}\sum_i (x_i-\mu)^2$ versus sample variance with **Bessel's correction** $s^2 = \frac{1}{n-1}\sum_i (x_i-\bar{x})^2$, the **standard deviation** $\sigma = \sqrt{\operatorname{Var}}$, mean absolute deviation $\frac{1}{n}\sum_i |x_i-\bar{x}|$, coefficient of variation $c_v = \sigma/\mu$, range, and interquartile range $\text{IQR}=Q_3-Q_1$.
- **Shape**: raw moments $m_k = \frac{1}{n}\sum_i x_i^k$ and central moments $\mu_k = \mathbb{E}[(X-\mu)^k]$, standardized moments $\tilde{\mu}_k = \mu_k/\sigma^k$, **skewness** $\gamma_1 = \mu_3/\sigma^3$, and **excess kurtosis** $\gamma_2 = \mu_4/\sigma^4 - 3$.
- **Stable + parallel algorithms**: single-pass statistics use **Welford's online update** for the running mean and $M_2$ (and its higher-order extensions to $M_3, M_4$ for skew/kurtosis), avoiding the catastrophic cancellation of the naive $\sum x^2 - (\sum x)^2/n$ form. Partial (co)moments computed on disjoint chunks are merged with the **Chan/pairwise parallel combination** formulas — e.g. for two chunks $A, B$ with counts $n_A, n_B$ and mean gap $\delta = \bar{x}_B - \bar{x}_A$, $M_{2} = M_{2,A} + M_{2,B} + \delta^2 \frac{n_A n_B}{n_A+n_B}$ — which map directly onto the fork-join reduction tree of `nimblecas.parallel` and, for very large arrays, onto the GPU reduction kernels (§5).

#### 7.7.2. Correlation & Covariance
- **Covariance**: sample covariance $\operatorname{Cov}(X,Y) = \frac{1}{n-1}\sum_i (x_i-\bar{x})(y_i-\bar{y})$ (population form divides by $n$), assembled for $d$ variables into the symmetric **covariance matrix** $\Sigma$ with $\Sigma_{jk} = \operatorname{Cov}(X_j, X_k)$, represented as a `MatrixNode` (§7.2).
- **Correlation**: the **Pearson correlation** $r = \dfrac{\operatorname{Cov}(X,Y)}{\sigma_X \sigma_Y}$ and the associated **correlation matrix** $R$ with $R_{jk} = \Sigma_{jk}/\sqrt{\Sigma_{jj}\Sigma_{kk}}$; **rank correlations** — Spearman's $\rho$ (Pearson correlation of the rank-transformed data) and Kendall's $\tau = \frac{(\#\text{concordant}) - (\#\text{discordant})}{\binom{n}{2}}$ — for monotone/non-linear association.
- **Time-series correlation**: the **autocovariance** $\gamma(h) = \operatorname{Cov}(X_t, X_{t+h})$ and **autocorrelation function** (ACF) $\rho(h) = \gamma(h)/\gamma(0)$, the **partial autocorrelation** (PACF) $\phi_{hh}$ obtained by solving the Durbin–Levinson / Yule–Walker recursions (§7.8.4), and the **cross-correlation** between two series.
- **Stable parallel co-moments**: covariance co-moments $C_2 = \sum_i (x_i-\bar{x})(y_i-\bar{y})$ use the same Welford/Chan online-and-merge scheme as §7.7.1 (extended to the bivariate update $C_2 \mathrel{+}= C_{2,A} + C_{2,B} + \delta_x \delta_y \frac{n_A n_B}{n_A+n_B}$), so full covariance/correlation matrices are formed in one parallel pass over the fork-join tree.

#### 7.7.3. Statistical Distribution Catalog
A catalog of named distributions is provided, each as a symbolic object carrying its parameters. For every distribution the engine exposes the symbolic **PMF/PDF**, **CDF**, **quantile (inverse CDF)**, **MGF and characteristic function**, and **closed-form mean / variance / skewness / kurtosis / entropy**, together with the **limiting relationships** that connect the family.
- **Discrete**: Bernoulli, Binomial, Poisson, Geometric, Negative Binomial, Hypergeometric, Discrete Uniform, Multinomial.
- **Continuous**: Uniform, Normal/Gaussian, Exponential, Gamma, Beta, Chi-squared, Student's $t$, F, Cauchy, Log-normal, Weibull, Pareto, Multivariate Normal.
- **Limiting relationships**: recognized rewrites such as Binomial $\to$ Poisson (rare-event limit $np\to\lambda$) $\to$ Normal (de Moivre–Laplace / CLT), Gamma $\to$ Chi-squared (shape/scale specialization), and Student's $t \to$ Normal as $\nu\to\infty$, used both for simplification and for asymptotic approximation.
- **Symbolic moments computed two ways**: (i) directly by integration, $\mathbb{E}[X^n] = \int x^n f(x)\,dx$, dispatched to the rational/symbolic **integration engine** (§7.19); and (ii) by differentiating the MGF/characteristic function at the origin, $\mathbb{E}[X^n] = M_X^{(n)}(0) = i^{-n}\varphi_X^{(n)}(0)$, via the symbolic **differentiation engine** (§7.19). The two paths cross-check each other, and results are canonicalized by automatic simplification.
- **Sampling**: each distribution supplies an inverse-CDF sampler (and, where sharper, a specialized sampler — Box–Muller/Ziggurat for the Normal, Marsaglia–Tsang for the Gamma) that feeds the Monte Carlo layer (§7.8.6).

#### 7.7.4. Moments, Cumulants & Generating Functions
- **Transforms**: the **moment-generating function** $M_X(t) = \mathbb{E}[e^{tX}]$, the **characteristic function** $\varphi_X(t) = \mathbb{E}[e^{itX}]$, the **probability-generating function** $G_X(z) = \mathbb{E}[z^X]$ (discrete), and the **cumulant-generating function** $K_X(t) = \log M_X(t)$.
- **Laplace transform of a distribution**: for a non-negative random variable the **Laplace–Stieltjes transform** $\tilde{f}_X(s) = \mathbb{E}[e^{-sX}] = \int_0^\infty e^{-sx} f(x)\,dx$ is computed with the existing symbolic Laplace-transform machinery (§7.6). It equals the MGF evaluated at $-s$ (and the characteristic function at $is$), **uniquely determines** the distribution, and yields moments via $\mathbb{E}[X^n] = (-1)^n \tilde{f}_X^{(n)}(0)$ through the symbolic differentiation engine (§7.19); closed forms exist for the Exponential ($\tilde{f}_X(s) = \lambda/(\lambda+s)$), Gamma ($(\lambda/(\lambda+s))^k$), and related families, and inversion (§7.6) recovers densities of sums/convolutions of independent variables since $\tilde{f}_{X+Y} = \tilde{f}_X \tilde{f}_Y$.
- **Moments & cumulants**: raw moments $m_k$, central moments $\mu_k$, factorial moments $\mathbb{E}[X^{\underline{k}}]$ (from $G_X$), and cumulants $\kappa_k = K_X^{(k)}(0)$. The **moment $\leftrightarrow$ cumulant** relations are generated with the **Bell polynomials** $\mu_n' = B_n(\kappa_1,\dots,\kappa_n)$ (and its inverse), reusing the combinatorics / Bernoulli-number machinery of §7.18, so conversions stay exact for symbolic parameters.
- **Series expansions**: the **Edgeworth** and **Gram–Charlier A** expansions approximate a density by a Normal reference weighted by Hermite polynomials (§7.16), with coefficients driven by the standardized cumulants $\kappa_3, \kappa_4, \dots$ — used to correct Gaussian approximations of sums toward the true skew/kurtosis.

#### 7.7.5. Inferential Statistics & Regression
- **Estimation**: the **method of moments** (equate sample moments §7.7.1 to distribution moments §7.7.3 and solve, via §7.21), and **maximum likelihood** with the symbolic **score** $U(\theta) = \nabla_\theta \log L(\theta)$ and **Fisher information** $\mathcal{I}(\theta) = -\mathbb{E}[\nabla^2_\theta \log L]$ formed by symbolic differentiation (§7.19); the MLE solves $U(\theta)=0$ through the numeric/Newton machinery of §7.14.
- **Confidence intervals & hypothesis tests**: symbolic and numeric $z$-, $t$-, $\chi^2$-, and $F$-tests with the corresponding CDFs (§7.7.3) supplying **p-values** and interval endpoints (e.g. $\bar{x} \pm t_{1-\alpha/2,\,n-1}\, s/\sqrt{n}$).
- **Regression**: ordinary, weighted, and ridge **least-squares** solved through the symbolic **normal equations** $X^\top X\,\beta = X^\top y$ (ridge: $(X^\top X + \lambda I)\beta = X^\top y$), reusing the matrix/linear-algebra factorizations of §7.2 (Cholesky/QR) and the covariance machinery of §7.7.2, with **goodness-of-fit** $R^2 = 1 - \frac{\sum_i (y_i-\hat{y}_i)^2}{\sum_i (y_i-\bar{y})^2}$.
- **Bayesian inference**: **conjugate posteriors** (Beta–Binomial, Gamma–Poisson, Normal–Normal, Normal-inverse-Gamma) evaluated in closed form by symbolic manipulation of the prior $\times$ likelihood, plus **MAP** point estimates $\hat{\theta}_{\text{MAP}} = \arg\max_\theta p(\theta \mid x)$ via §7.14.

#### 7.7.6. Concentration & Tail Inequalities
Analysis tools that bound the probability a random variable deviates from its mean — the backbone of randomized-algorithm (§7.8.6) and probabilistic-method (§7.18) analysis. Each is provided as a symbolic inequality carrying the hypotheses it requires, and the exponential bounds reuse the moment-generating-function machinery of §7.7.4.
- **Markov's inequality**: for $X \ge 0$ and $a>0$, $P(X \ge a) \le \mathbb{E}[X]/a$ — the base first-moment tail bound from which the others are derived.
- **Chebyshev's inequality**: $P(|X-\mu| \ge k\sigma) \le 1/k^2$ (Markov applied to $(X-\mu)^2$), a distribution-free second-moment bound.
- **Chernoff bounds**: the **MGF / exponential-moment method** $P(X \ge a) \le \inf_{t>0} e^{-ta} M_X(t)$, optimized over $t$ and reusing the MGF layer (§7.7.4); specialized in closed form for sums of independent Bernoulli/Poisson variables to give exponentially small tails.
- **Hoeffding's inequality**: for a sum $S=\sum_i X_i$ of independent bounded variables $X_i \in [a_i,b_i]$, $P(|S-\mathbb{E}S| \ge t) \le 2\exp\!\big(-2t^2/\sum_i (b_i-a_i)^2\big)$.
- **Azuma–Hoeffding inequality**: for a martingale (§7.8.2) $\{Y_k\}$ with bounded differences $|Y_k-Y_{k-1}| \le c_k$, $P(|Y_n-Y_0| \ge t) \le 2\exp\!\big(-t^2/(2\sum_k c_k^2)\big)$ — the martingale generalization of Hoeffding.
- **McDiarmid's bounded-differences inequality**: for $f(X_1,\dots,X_n)$ of independent inputs whose value changes by at most $c_i$ when coordinate $i$ alone is altered, $P(|f-\mathbb{E}f| \ge t) \le 2\exp\!\big(-2t^2/\sum_i c_i^2\big)$ (via the Doob martingale and Azuma).
- **Bernstein's inequality**: a variance-aware refinement $P(|S-\mathbb{E}S| \ge t) \le 2\exp\!\big(-\tfrac{t^2/2}{\sum_i \sigma_i^2 + Mt/3}\big)$ for bounded ($|X_i|\le M$) independent summands, sharper than Hoeffding when the total variance $\sum_i \sigma_i^2$ is small.
- **Role**: these give the exponential tail bounds invoked throughout randomized analysis — sample-complexity / estimation-error guarantees for the Monte Carlo estimators and success-probability amplification for randomized algorithms (§7.8.6), and the concentration step of the probabilistic method (§7.18).

### 7.8. Stochastic Processes, SDEs & Monte Carlo
This section covers the full stochastic stack — from continuous SDEs/SPDEs through discrete- and continuous-time processes and time series to the Monte Carlo estimators that drive them — building on the probability/distribution machinery of §7.7 and executing on the parallel/GPU (§4, §5) and distributed (§6) infrastructure.

#### 7.8.1. Stochastic Differential Equations (SDEs and SPDEs)
- **Itô Calculus**: Multidimensional Itô lemma implementation:
  $$d f(t, X_t) = \left( \frac{\partial f}{\partial t} + \mu_t \frac{\partial f}{\partial x} + \frac{1}{2} \sigma_t^2 \frac{\partial^2 f}{\partial x^2} \right) dt + \sigma_t \frac{\partial f}{\partial x} d W_t$$
- **Euler-Maruyama & Milstein Simulation**: Numeric loops parallelized via PPL and compiled to GPU kernels for high-speed paths simulation of multi-asset SDEs.
- **Fokker–Planck / Kolmogorov forward equation**: the evolution of the transition density $p(x,t)$ of $dX_t = \mu(X_t,t)\,dt + \sigma(X_t,t)\,dW_t$,
  $$\frac{\partial p}{\partial t} = -\frac{\partial}{\partial x}\big[\mu\, p\big] + \frac{1}{2}\frac{\partial^2}{\partial x^2}\big[\sigma^2\, p\big],$$
  solved via the spectral/pseudo-spectral and finite-difference machinery of §7.3, with stationary densities obtained symbolically.

#### 7.8.2. Discrete-Time Processes
- **Markov chains**: a `TransitionMatrix` $P$ with $P_{ij} = \Pr(X_{t+1}=j \mid X_t=i)$; $n$-step transitions from the **Chapman–Kolmogorov** relation $P^{(n)} = P^n$. The **stationary distribution** $\pi$ (with $\pi P = \pi$) is solved *symbolically* as the left eigenvector for eigenvalue $1$, i.e. the null space of $(P^\top - I)$ under $\sum_i \pi_i = 1$ (§7.2). **Absorption probabilities** and **expected hitting times** are obtained from the fundamental matrix $N = (I-Q)^{-1}$ of the absorbing-chain canonical form.
- **Random walks**: simple/biased walks on $\mathbb{Z}$ and $\mathbb{Z}^d$, with gambler's-ruin absorption probabilities and expected durations in closed form.
- **Galton–Watson branching processes**: extinction probability as the smallest fixed point $q = G(q)$ of the offspring **probability-generating function** (§7.7.4), with the mean-offspring criterion $m \lessgtr 1$ classifying sub/critical/supercritical regimes.
- **Martingales**: recognition of the martingale/sub-/super-martingale property $\mathbb{E}[X_{t+1}\mid \mathcal{F}_t] = X_t$, with optional-stopping and Doob-decomposition rewrites used in derivations.

#### 7.8.3. Continuous-Time Processes
- **Poisson & compound-Poisson processes**: counting process $N_t \sim \text{Poisson}(\lambda t)$ and jump process $Y_t = \sum_{k=1}^{N_t} J_k$, with mean/variance and MGF assembled from §7.7.
- **Birth–death / continuous-time Markov chains**: a generator (rate) matrix $Q$ with $\dot{p}(t) = p(t) Q$, transition semigroup $P(t) = e^{Qt}$ (via the matrix exponential of §7.2), and stationary distribution from $\pi Q = 0$.
- **Brownian motion / Wiener process & Gaussian processes**: standard and drifting Brownian motion, and general Gaussian processes specified by a mean function and a **covariance kernel** $k(s,t)$ (RBF/Matérn/Brownian kernels), with sampling by Cholesky factorization (§7.2) of the covariance matrix.
- **Ornstein–Uhlenbeck**: the mean-reverting SDE $dX_t = \theta(\mu - X_t)\,dt + \sigma\,dW_t$, with closed-form transition density, stationary $\mathcal{N}\!\big(\mu, \sigma^2/(2\theta)\big)$, and autocovariance $\gamma(h) = \frac{\sigma^2}{2\theta} e^{-\theta|h|}$.

#### 7.8.4. Time Series
- **AR / MA / ARMA / ARIMA models**: autoregressive $\phi(B)X_t = \varepsilon_t$, moving-average $X_t = \theta(B)\varepsilon_t$, their ARMA combination, and the differenced ARIMA$(p,d,q)$ form (with the backshift operator $B$).
- **Stationarity**: characterized via the roots of the characteristic polynomial (unit-root/stability check reusing §7.20/§7.21), with the ACF/PACF (§7.7.2) used for order identification.
- **Yule–Walker equations**: the AR coefficients solved from $\gamma(k) = \sum_{j=1}^{p}\phi_j \gamma(k-j)$ (a symmetric Toeplitz system, §7.2), driving the PACF via Durbin–Levinson.
- **Spectral density**: the power spectral density $S(\omega) = \sum_h \gamma(h) e^{-i\omega h}$ evaluated through the FFT/spectral layer of §7.3.

#### 7.8.5. Laplace-Transform Methods for Stochastic Processes
The symbolic Laplace/integral-transform engine (§7.6) is the natural tool for the *time* variable of many stochastic problems; NimbleCAS reuses it directly here.
- **First-passage / hitting times**: the Laplace transform $\mathbb{E}[e^{-s\tau}]$ of a first-passage time $\tau$ is obtained in closed form for Brownian motion, random walks, and birth–death chains; inversion (§7.6) or moment extraction $\mathbb{E}[\tau^n] = (-1)^n \frac{d^n}{ds^n}\mathbb{E}[e^{-s\tau}]\big|_{s=0}$ recovers the hitting-time distribution and its moments.
- **Renewal theory**: the **renewal equation** $m(t) = F(t) + \int_0^t m(t-x)\,dF(x)$ is solved algebraically in transform space, where the renewal function's transform is $\tilde{m}(s) = \tilde{f}(s)/\big(1-\tilde{f}(s)\big)$ from the inter-arrival Laplace–Stieltjes transform $\tilde{f}$ (§7.7.4).
- **Queueing theory**: the **M/G/1** waiting-time distribution via the **Pollaczek–Khinchine transform** $\tilde{W}(s) = \dfrac{(1-\rho)\,s}{s - \lambda(1 - \tilde{B}(s))}$, with $\tilde{B}$ the service-time transform and $\rho = \lambda \mathbb{E}[B]$.
- **Fokker–Planck / linear SDEs in transform space**: Laplace-transforming §7.8.1's Kolmogorov equations in $t$ turns them into ODEs/boundary-value problems in $x$ (solved by §7.14/§7.19), then inverted back to the time domain.
- **Markov resolvent**: the **resolvent** $(sI - Q)^{-1}$ — the Laplace transform of the transition semigroup $P(t) = e^{Qt}$ of §7.8.3 — gives transform-domain transition densities and expected-occupation quantities for continuous-time chains.
- **Lévy / compound-Poisson processes**: the **Laplace exponent** $\psi(s)$ with $\mathbb{E}[e^{-sX_t}] = e^{-t\psi(s)}$, and the **Lévy–Khintchine** representation of $\psi$ (drift + Gaussian + jump-measure terms), specialized in closed form for compound-Poisson jumps.

#### 7.8.6. Monte Carlo
- **Sampling**: draws from the distribution catalog (§7.7.3) via inverse-CDF and specialized samplers, seeding SDE-path, expectation, and integral estimators.
- **Rejection sampling**: the general-purpose sampler for a target density $f$ with no tractable inverse CDF — draw a proposal $x\sim g$ from an easy envelope with $f(x)\le M\,g(x)$ and accept it with probability $\frac{f(x)}{M\,g(x)}$, so accepted draws are exactly distributed as $f$; the acceptance rate $1/M$ drives the choice of envelope. Includes **adaptive rejection sampling** for log-concave densities, and the accept/reject step reused inside the MCMC samplers below (Metropolis–Hastings acceptance and Gibbs conditional draws).
- **Variance reduction**: **antithetic variates** (pair $U$ with $1-U$), **control variates** (subtract a correlated known-mean statistic), and **importance sampling** (reweight by a likelihood ratio), each estimating the achieved variance-reduction factor.
- **MCMC (the Metropolis–Hastings family)**: the general **Metropolis–Hastings** sampler with acceptance probability $\min\!\big(1,\ \frac{\pi(x')\,q(x\mid x')}{\pi(x)\,q(x'\mid x)}\big)$, and its family of proposals/variants — **random-walk Metropolis**, the **independence sampler**, **Gibbs sampling** (component-wise full-conditional updates, the special case with acceptance $1$), **slice sampling**, the gradient-informed **Metropolis-adjusted Langevin algorithm (MALA)** and **Hamiltonian / Hybrid Monte Carlo (HMC)** with the **No-U-Turn Sampler (NUTS)**, **parallel tempering / replica exchange** for multimodal targets, **reversible-jump MCMC** for trans-dimensional models, and **adaptive Metropolis** proposals — targeting posteriors (§7.7.5) and Boltzmann-type distributions, with convergence diagnostics (Gelman–Rubin $\hat R$, effective sample size, and the autocorrelation of §7.7.2). The accept/reject step reuses the rejection sampler above.
- **Quasi-Monte Carlo**: low-discrepancy sequences (Sobol/Halton) for faster $O((\log N)^d/N)$ convergence on smooth integrands.
- **Las Vegas vs. Monte Carlo algorithms**: the two randomized-algorithm classes, analyzed with the concentration bounds of §7.7.6. **Las Vegas** algorithms are *always correct* but have randomized running time (analyzed by its expectation) — e.g. randomized quicksort/quickselect with $O(n\log n)$ / $O(n)$ expected time; **Monte Carlo** algorithms have deterministic running time but a *bounded error probability*, formalized by the complexity classes **RP / co-RP** (one-sided error), **BPP** (two-sided error bounded below $\tfrac12$), and **ZPP** $= \text{RP} \cap \text{co-RP}$ (the Las Vegas / expected-polynomial-time class). **Probability amplification** by $k$ independent repetitions drives the error to $\le \delta^k$ (majority vote for two-sided error, bounded via Chernoff §7.7.6), trading run time for confidence; the expected-runtime and success-probability analyses reuse the tail inequalities of §7.7.6.
- **Status (2026-10-24):** `montecarlo::integrate_parallel` and `estimate_pi_parallel` run the estimators on `nimblecas.parallel` over a fixed 65536-sample block decomposition that the serial entry points now share, so serial and parallel agree bit-for-bit at any thread count ([reference](reference/montecarlo.md)). Measured 16–18× on an i9-13900K (24 cores; TBB and PPL), one run each.
- **Execution**: all estimators run as batched kernels on `nimblecas.parallel` / GPU (§5.4 Triton path for $10^6$-scale path batches) and are distributed across nodes through the `StochasticGraphExecutionEngine` (§6), which models each independent replicate/chain as a task node with execution-time variance for stochastic load balancing.

### 7.9. Difference Equations and Recurrence Relations
- **Difference Equation Solvers**: Solver classes for $a_n y_{n+k} + \dots + a_0 y_n = f(n)$ using characteristic polynomials and Z-transforms.

### 7.10. Dynamical Systems, Chaos, and Stability
- **Fixed Points and Stability**: Evaluates steady states of non-linear vector fields $\dot{x} = f(x)$, constructs the symbolic Jacobian matrix $J$, computes eigenvalues at fixed points to determine local stability (sink, source, saddle, spiral), and solves bifurcation equations.
- **Chaos Numerics**: Optimized double-precision ODE integration solvers running parallelized on CPU and GPU to compute Lyapunov exponents and Poincaré sections.

### 7.11. Plotting and Visualization
- **Adaptive Grid Generation**: Implements adaptive mesh refinement (AMR) algorithms to automatically detect high-curvature regions and increase sample density (preventing jagged edges in steep slope functions).
- **DirectX/Vulkan Native Renderer**: High-performance native Windows rendering using vertex buffers generated directly on the GPU (e.g. from Triton SDE paths or matrix coordinate arrays), bypassing CPU read-back.
- **Interactive JSON Data Serialization**: For web environments (Jupyter/Python bindings), the plotting module formats data into highly optimized JSON structures parsed by frontend visualization libraries (e.g., WebGPU/WebGL-based Three.js or custom shaders).
- **Parameter Sweep Bindings**: Interacts with the `nimblecas.parallel` PPL task scheduler to recalculate surface mesh points on-the-fly as user-adjusted slider parameters vary.

### 7.12. LaTeX Math Exporter
- **AST to LaTeX Formatting**: Walks the symbolic AST recursively and translates math operations into valid LaTeX tags.
  - Division node `Div(A, B)` formats to `\frac{A}{B}`.
  - Integration node `Integral(f, x, a, b)` formats to `\int_{a}^{b} f(x) \, dx`.
  - Special functions like `lambertW(z)` translate to `\text{W}(z)`.
  - Matrix containers map to `\begin{pmatrix} ... \end{pmatrix}` with rows separated by `\\`.
- **Monadic and Fluent Integration**: Exposes `.to_latex()` on the Expression class to enable fluent format conversions.

### 7.13. Executable Document Engine
- **Markdown Parsing & AST Construction**: A custom parser extracts text and code block elements into a unified Document AST. Code fence languages trigger dedicated execution dispatchers.
- **Incremental Cell Execution**: Each code cell is hashed based on its text and any previous variables/expressions it references. The executor manages an in-memory session state, skipping execution of unchanged cells by pulling cached values/renders.
- **HTML, WebGL & WebGPU Generation**: Compiles executable markdown into interactive HTML pages. Math blocks are rendered using MathJax/KaTeX. If a GPU is available on the client device, 3D surface plots use embedded WebGPU or WebGL components (e.g., via Orillusion or Three.js WebGL/WebGPURenderer) for hardware-accelerated 60 FPS graphics, automatically falling back to 2D SVG/PNG layouts if no GPU is detected.

### 7.14. Numerical Solvers and Optimization Engine
- **Newton-Raphson & Multi-dimensional Systems**: Resolves $F(x) = 0$ for vector fields using symbolic Jacobian matrices generated at runtime:
  $$x_{n+1} = x_n - J(x_n)^{-1} F(x_n)$$
  using multi-threaded LU decompositions from Section 2.7.
- **Inexact Newton & JFNK (C.T. Kelley)**: Solves the linear Newton step $J(x_k) s_k = -F(x_k)$ inexactly using iterative Krylov solvers (GMRES / BiCGSTAB) to satisfy:
  $$\| F(x_k) + J(x_k) s_k \| \le \eta_k \| F(x_k) \|$$
  where $\eta_k$ is the forcing term computed using Kelley's choice: $\eta_k = \gamma (\|F(x_k)\|/\|F(x_{k-1})\|)^\alpha$ to prevent oversolving.
  - **Jacobian-Free Newton-Krylov (JFNK)**: Evaluates Jacobian-vector products $J(x)v$ without forming or storing the Jacobian matrix, using finite difference approximations:
    $$J(x) v \approx \frac{F(x + \epsilon v) - F(x)}{\epsilon}$$
    leveraging the parallelized GMRES solver.
- **Armijo Line Search**: Ensures global convergence of Newton steps by performing backtracking line search to find step size $\lambda$ satisfying the Armijo condition:
  $$\| F(x_k + \lambda s_k) \| < (1 - \alpha \lambda) \| F(x_k) \|$$
- **Anderson Acceleration**: Accelerates fixed-point iterations $x_{k+1} = g(x_k)$ by forming the new estimate as a linear combination of the past $m$ iterations:
  $$x_{k+1} = \sum_{i=0}^m \alpha_i g(x_{k-m+i})$$
  solving a small optimization problem for $\alpha_i$ to minimize the residual norm.
- **Broyden's Quasi-Newton Method**: Updates the Jacobian approximation $B_n$ using the rank-one update formula:
  $$B_{n+1} = B_n + \frac{\Delta F_n - B_n \Delta x_n}{\|\Delta x_n\|^2} \Delta x_n^T$$
  to avoid costly symbolic evaluations of $J(x_n)$ at every iteration.
- **L-BFGS Optimization**: Implements the limited-memory Broyden-Fletcher-Goldfarb-Shanno algorithm for high-dimensional non-linear minimizations, utilizing past iteration history vectors ($s_k, y_k$) to approximate the inverse Hessian.
- **Levenberg-Marquardt Solver**: Solves non-linear least squares curve fitting $\min \sum [r_i(\beta)]^2$ by interpolating between Gauss-Newton and gradient descent:
  $$(J^T J + \lambda \operatorname{diag}(J^T J)) \delta = J^T r$$
  implemented as parallelized loops on the GPU using Triton.
- **Cubic Splines and B-Splines Solver**: Constructs piecewise-polynomial curves passing through a set of knots $x_0, x_1, \dots, x_k$.
  - For cubic splines: Solves a tridiagonal system of continuity equations for second-derivatives $S''_i(x)$ at each knot using the iterative thomas-algorithm, enforcing boundary conditions (natural, clamped, or periodic).
  - For B-splines and NURBS: Evaluates basis functions $N_{i,p}(u)$ recursively via the **Cox-de Boor recursion formula**:
    $$N_{i,0}(u) = \begin{cases} 1 & \text{if } u_i \le u < u_{i+1} \\ 0 & \text{otherwise} \end{cases}$$
    $$N_{i,p}(u) = \frac{u - u_i}{u_{i+p} - u_i} N_{i,p-1}(u) + \frac{u_{i+p+1} - u}{u_{i+p+1} - u_{i+1}} N_{i+1,p-1}(u)$$
    mapping rational curves with weight variables $w_i$.

### 7.15. Quantum Mechanics and Functional Analysis Engine
- **Non-Commutative Algebraic Simplifiers**: The simplification engine parses operator variables as non-commutative symbols. Lie brackets $[A, B]$ are represented using a `LieBracketNode` with algebraic reduction rules:
  - Linearity: $[\alpha A + \beta B, C] = \alpha [A, C] + \beta [B, C]$
  - Jacobi Identity expansions.
- **Dirac Notation Objects**:
  - `KetNode` and `BraNode` containing state identification tags (e.g. $|\psi\rangle$, $\langle\phi|$).
  - Conjugation and Dagger operations maps $A^\dagger$ and conjugates state vectors.
  - Operator application evaluates $\hat{O} |\psi\rangle$ by checking defined projection mappings, matrix representations, or eigenvalue coefficients.
- **Abstract Function Spaces, Norms & Metrics**:
  - `HilbertSpace` structures specifying domain boundaries, inner-product rules (e.g., $L^2$ integration formulas $\langle f, g \rangle = \int_a^b f(x) \overline{g(x)} dx$), inducing the norm $\|f\| = \sqrt{\langle f, f \rangle}$ and inducing the metric $d(f, g) = \|f - g\|$, along with projection mappings.
  - `NormNode` and `MetricNode` tracking abstract normed operations $\|x\|_p$ for Banach spaces and distance metrics $d(x, y)$ for metric spaces, applying algebraic reductions and inequalities (e.g., positive definiteness, triangle inequalities $\|x + y\| \le \|x\| + \|y\|$ and $d(x, z) \le d(x, y) + d(y, z)$).

### 7.16. Classical Orthogonal Polynomials
- **Orthogonal Polynomial Nodes**: Dedicated classes `ChebyshevTNode`, `ChebyshevUNode`, `LegendrePNode`, `LaguerreLNode`, `HermiteHNode`, and `JacobiPNode` that store degree $n$ and symbol $x$.
- **Symbolic Expansion Engines**: Evaluates polynomials symbolically to ordinary polynomial forms using three-term recurrences, preventing factorial calculation overflow:
  - Chebyshev: $T_{n+1}(x) = 2x T_n(x) - T_{n-1}(x)$ with $T_0(x) = 1, T_1(x) = x$.
  - Legendre: $(n+1) P_{n+1}(x) = (2n+1) x P_n(x) - n P_{n-1}(x)$ with $P_0(x) = 1, P_1(x) = x$.
  - Laguerre: $(n+1) L_{n+1}(x) = (2n+1-x) L_n(x) - n L_{n-1}(x)$ with $L_0(x) = 1, L_1(x) = 1-x$.
  - Hermite (Physicist): $H_{n+1}(x) = 2x H_n(x) - 2n H_{n-1}(x)$ with $H_0(x) = 1, H_1(x) = 2x$.
  - Jacobi: Recurrence coefficients derived dynamically using $\alpha, \beta$ parameter expressions.
- **Rodrigues' Formula Integrator**: Computes analytical derivatives to verify polynomials:
  $$P_n(x) = \frac{1}{2^n n!} \frac{d^n}{dx^n} (x^2 - 1)^n$$
  leveraging the recursive differentiation engine from Cohen's guide.

### 7.17. Polynomial and Rational Arithmetic (including Partial Fraction Decomposition)
- **Multivariate Polynomial GCD**: Computes greatest common divisors in $\mathbb{Z}[x_1, \dots, x_k]$ using subresultant Polynomial Remainder Sequences (PRS) to control coefficient growth.
- **Yun's Square-Free Factorization**: Decomposes polynomials into square-free components:
  $$u(x) = \prod_{i=1}^m a_i(x)^i$$
  where each $a_i(x)$ is square-free and $\gcd(a_i, a_j) = 1$ for $i \ne j$.
- **Partial Fraction Decomposition (PFD)**: Evaluates the PFD of a rational function $A(x)/B(x)$.
  1. Computes the square-free factorization of the denominator $B(x) = \prod_{i=1}^m b_i(x)^i$.
  2. Applies **Hermite reduction** or undetermined coefficients to decompose $A(x)/B(x)$ into simpler rational terms:
     $$\frac{A(x)}{B(x)} = P(x) + \sum_{i} \sum_{j=1}^{d_i} \frac{C_{i,j}(x)}{b_i(x)^j}$$
     with $\deg(C_{i,j}) < \deg(b_i)$.

### 7.18. Combinatorics and Integer Sequences
Combinatorial functions grow super-exponentially, so evaluation avoids the naive factorial route entirely and relies on recurrences, table generation, and arbitrary-precision integers. All sequences are exposed both as *symbolic AST nodes* (kept unevaluated inside larger expressions, e.g. $\binom{n}{k} x^k$) and as *closed evaluators* returning exact `BigInt` values.

#### AST Representation
Combinatorial terms extend the `FunctionNode` family with a dedicated tagged node so that automatic simplification can apply identities before any numeric expansion is forced.
```cpp
export module nimblecas.symbolic;
import std;

export namespace nimblecas {

    // Arbitrary-precision signed integer (limb vector) — combinatorial values
    // routinely exceed 64 bits (e.g. 50! ≈ 3.0e64), so std::int64_t is unsafe.
    class BigInt;

    struct CombinatoricNode {
        enum class Kind : std::uint8_t {
            Binomial,        // C(n, k)
            Factorial,       // n!
            Subfactorial,    // !n  (derangements)
            Multinomial,     // multinomial(n; k1, k2, ...)
            StirlingFirst,   // [n, k]  (unsigned, cycle count)
            StirlingSecond,  // {n, k}  (set partitions)
            Bell,            // B_n
            Catalan,         // C_n
            Bernoulli,       // B_n  (rational)
            Euler,           // E_n
            Eulerian,        // <n, k>
            Partition,       // p(n)
            Fibonacci,       // F_n
            Lucas,           // L_n
            Harmonic,        // H_n or H_{n,r}
            FallingFactorial,// x^{\underline{n}}
            RisingFactorial, // x^{\overline{n}}  (Pochhammer)
            Pochhammer       // (x)_n
        };
        Kind kind;
        std::vector<Expr> params;   // e.g. {n, k}; args carry symbolic sub-trees
    };
}
```
The variant `ExprNode` gains `std::unique_ptr<CombinatoricNode>`, and `free_of`/`substitute`/`differentiate` are extended with `constexpr if` arms that recurse into `params` exactly like `FunctionNode`.

#### Recurrence-Based Evaluation (no factorial overflow)
Following the guidance of *Concrete Mathematics* (Graham, Knuth, Patashnik), each closed evaluator uses the numerically stable recurrence rather than ratios of factorials:
- **Binomial**: multiplicative form $\binom{n}{k} = \prod_{i=1}^{k} \frac{n-i+1}{i}$, taking $k \leftarrow \min(k, n-k)$ first; every partial product is an exact integer, so no rational reduction is needed.
- **Stirling (first / second kind)**: computed by dynamic-programming triangles built row-by-row into an aligned `std::vector<BigInt>`:
  $$\left[ {n \atop k} \right] = \left[ {n-1 \atop k-1} \right] + (n-1)\left[ {n-1 \atop k} \right], \qquad \left\{ {n \atop k} \right\} = \left\{ {n-1 \atop k-1} \right\} + k\left\{ {n-1 \atop k} \right\}$$
- **Bell numbers**: generated via the **Bell triangle** (Aitken's array), where each row's first entry is the previous row's last, and $B_n$ is the leading entry of row $n$; equivalently $B_{n+1} = \sum_{k=0}^{n} \binom{n}{k} B_k$.
- **Catalan**: the integer recurrence $C_{n+1} = \frac{2(2n+1)}{n+2} C_n$ with $C_0 = 1$, which stays exact because the ratio is always integral.
- **Bernoulli numbers** (rational): computed with the Akiyama–Tanigawa algorithm over exact `Rational` values, avoiding the cancellation of the zeta-based formula; $B_n$ feeds Euler–Maclaurin summation and Faulhaber's formula for $\sum k^m$.
- **Euler numbers / Eulerian numbers**: the boustrophedon (zig-zag) transform for $E_n$, and $\left\langle {n \atop k} \right\rangle = (k+1)\left\langle {n-1 \atop k} \right\rangle + (n-k)\left\langle {n-1 \atop k-1} \right\rangle$ for Eulerian numbers.
- **Integer partitions** $p(n)$: Euler's **pentagonal number theorem** recurrence
  $$p(n) = \sum_{k \ge 1} (-1)^{k-1}\left[ p\!\left(n - \tfrac{k(3k-1)}{2}\right) + p\!\left(n - \tfrac{k(3k+1)}{2}\right) \right]$$
  filled bottom-up into a memo table — $O(n^{3/2})$ terms rather than the exponential enumeration.
- **Fibonacci / Lucas**: the **fast-doubling** identities give $O(\log n)$ evaluation without a lookup table:
  $$F_{2k} = F_k\,(2F_{k+1} - F_k), \qquad F_{2k+1} = F_{k+1}^2 + F_k^2, \qquad L_n = 2F_{n+1} - F_n.$$
- **Falling / rising factorials & Pochhammer**: expanded symbolically as products $x^{\underline{n}} = \prod_{k=0}^{n-1}(x-k)$ and $(x)_n = \prod_{k=0}^{n-1}(x+k)$, with conversions to/from ordinary powers using the Stirling-number transforms $x^{\underline{n}} = \sum_k s(n,k)\, x^k$ and $x^n = \sum_k \left\{ {n \atop k} \right\} x^{\underline{k}}$.
- **Harmonic numbers**: generalized $H_{n,r} = \sum_{i=1}^{n} i^{-r}$ accumulated as an exact `Rational` (common-denominator reduction via `BigInt` GCD), with an FP32/BF16 fast path for large $n$ where only a numeric value is required.

#### Automatic Simplification Identities
Before forcing evaluation, the simplifier rewrites combinatorial expressions using closed identities, which both shrinks the tree and preserves exactness for symbolic $n$:
- Pascal's rule $\binom{n}{k} = \binom{n-1}{k-1} + \binom{n-1}{k}$ and symmetry $\binom{n}{k} \to \binom{n}{n-k}$ (canonicalize to the smaller $k$).
- Absorption $k\binom{n}{k} = n\binom{n-1}{k-1}$ and the hockey-stick identity for sums of binomials.
- Boundary reductions: $\binom{n}{0} \to 1$, $\binom{n}{n} \to 1$, $n! \to n\cdot(n-1)!$ only when it enables further cancellation (guarded to avoid runaway expansion), $!0 \to 1$, $C_0 \to 1$.
- Vandermonde's convolution $\sum_k \binom{m}{k}\binom{n}{p-k} \to \binom{m+n}{p}$ recognized during sum simplification.

#### Performance & Parallelism
- **Aligned `BigInt` limbs**: limb vectors use the project's aligned allocator (Code Policy Rule 5/42); multi-limb add/multiply hot loops are dispatched through the `nimblecas.simd` waterfall (AVX-512 → AVX2 → SSE2 → scalar) for schoolbook and Karatsuba multiplication.
- **Membership fast path**: the parser's Binary Fuse Filter (§9) recognizes reserved combinatorial function names (`binomial`, `stirling1`, `catalan`, …) before any map lookup.
- **Parallel table fills**: Stirling/Eulerian triangles and partition tables are filled with `nimblecas.parallel` (`parallel_for` over independent anti-diagonals), and large batched evaluations (e.g. an entire row of $\binom{n}{k}$ for GPU polynomial coefficient generation) are offloaded through the modular-arithmetic GPU path (§5.3), reconstructing exact coefficients via CRT.

#### Fluent API
```cpp
auto probability = Combinatorics::binomial(52, 5)      // C(52,5) = 2,598,960
                       .as_rational()
                       .reciprocal()
                       .to_double();

auto expansion = Expr::symbol("x")
                     .falling_factorial(4)              // x·(x-1)·(x-2)·(x-3)
                     .expand()                          // to ordinary powers via Stirling s(4,k)
                     .to_latex();

auto bell = Combinatorics::bell(20).to_string();        // exact BigInt
```

#### The Probabilistic Method (Existence Proofs)
Following Alon & Spencer's *The Probabilistic Method*, NimbleCAS carries a toolkit of **non-constructive existence proofs** — showing a combinatorial object with a desired property exists by proving a random construction has it with positive probability — used for combinatorial existence and threshold results, and drawing on the concentration/tail inequalities of §7.7.6.

> **Realized** in [`nimblecas.probmethod`](reference/probmethod.md): the **first-moment/expectation** argument (with the always-true averaging dual), the **union bound**, the **second-moment** method (Chebyshev existence bound), the **Lovász Local Lemma** in both the symmetric form — decided *soundly* over `Q` via a rigorous rational enclosure `e_lo < e < e_hi` of the transcendental constant, giving a three-way `exists`/`condition_fails`/`indeterminate` verdict so a positive certificate is never fabricated — and the asymmetric weighted form, plus concrete **Ramsey lower bounds** `R(k,k) > n` via BigInt first-moment comparison. Every certificate is exact and sound (Rule 32); "not certified" never means "does not exist". The **alteration/deletion**, **Janson/Suen**, and **entropy/martingale-concentration** techniques below remain future work.
- **First-moment / expectation argument**: if $\mathbb{E}[X] < 1$ for a non-negative integer counting variable then $P(X=0)>0$, so a configuration avoiding all "bad" events exists; dually, some outcome attains at least the mean, $\exists\,\omega: X(\omega) \ge \mathbb{E}[X]$. Combined with the union bound (§7.7) this yields Ramsey lower bounds and tournament/colouring results.
- **Second-moment method**: from $\operatorname{Var}(X)$ and Chebyshev (§7.7.6), $P(X=0) \le \operatorname{Var}(X)/\mathbb{E}[X]^2 \to 0$, proving $X>0$ **almost always** — the standard route to sharp **thresholds** for random-graph / random-structure properties.
- **Lovász Local Lemma (LLL)**: existence despite many rare "bad" events with limited dependency — the **symmetric** form (each event has probability $\le p$, depends on $\le d$ others, and $e\,p\,(d+1) \le 1 \Rightarrow$ all avoidable simultaneously) and the **general / asymmetric** form with per-event weights $x_i \in (0,1)$ satisfying $P(A_i) \le x_i \prod_{j \sim i}(1-x_j)$.
- **Alteration / deletion method**: build a random object, then delete the few offending elements and bound the survivors' count by expectation — improving first-moment bounds (independent sets, high-girth high-chromatic-number constructions).
- **Janson inequalities**: exponential bounds on $P(X=0)$ for a sum $X=\sum_i \mathbf{1}_{A_i}$ of monotone (increasing) events, controlled by the dependency sum $\Delta = \sum_{i \sim j} P(A_i \cap A_j)$ — the Janson and generalized (Suen) bounds reaching into the dependent regime beyond the second-moment method.
- **Concentration techniques**: the **entropy** (Shearer / subadditivity) method for counting bounds, and **martingale concentration via Azuma** (§7.7.6, §7.8.2) applied to vertex/edge-exposure Doob martingales for sharp concentration results (e.g. chromatic-number concentration).

### 7.19. Symbolic Differentiation and Integration
The recursive differentiation engine underpins nearly every other analytical module (Taylor/Laurent series §7.3, HAM/ADM §7.5, Jacobians §7.10/§7.14, Rodrigues' formulas §7.16). It is specified here as a first-class, cache-backed operator rather than being re-derived ad hoc per feature.

#### Differentiation Operator (`Derivative`)
Differentiation is a pure structural recursion over `ExprNode`, dispatched with `std::visit` and `constexpr if` in the same style as `free_of`/`substitute`. Results feed straight back into automatic simplification so derivatives return in canonical form.
```cpp
auto differentiate(const Expr& u, std::string_view x) -> Expr {
    return std::visit([&](const auto& node) -> Expr {
        using T = std::decay_t<decltype(node)>;
        if constexpr (std::is_same_v<T, ConstantNode>) {
            return Expr::integer(0);                                  // d/dx c = 0
        } else if constexpr (std::is_same_v<T, SymbolNode>) {
            return Expr::integer(node.name == x ? 1 : 0);             // d/dx x = 1, else 0
        } else if constexpr (std::is_same_v<T, std::unique_ptr<AddNode>>) {
            // Sum rule: differentiate termwise (parallelizable over terms)
            auto terms = node->terms
                       | std::views::transform([&](const Expr& t) { return differentiate(t, x); });
            return Expr::sum(std::ranges::to<std::vector>(terms));
        } else if constexpr (std::is_same_v<T, std::unique_ptr<MulNode>>) {
            return differentiate_product(*node, x);                  // Leibniz product rule
        } else if constexpr (std::is_same_v<T, std::unique_ptr<PowerNode>>) {
            return differentiate_power(*node, x);                    // general power/exponent rule
        } else if constexpr (std::is_same_v<T, std::unique_ptr<FunctionNode>>) {
            return differentiate_function(*node, x);                 // chain rule via derivative table
        }
    }, u.node());
}
```
Rules implemented:
- **Sum**: $\frac{d}{dx}\sum u_i = \sum \frac{d}{dx} u_i$ (termwise, dispatched through `parallel_transform` for wide sums).
- **Product (Leibniz)**: $\frac{d}{dx}\prod u_i = \sum_i \left(\frac{d u_i}{dx}\prod_{j\ne i} u_j\right)$.
- **Quotient**: derived from product + power rules ($u/v = u\,v^{-1}$), so no special-casing is needed.
- **General power**: for $u = f^g$, $\frac{d}{dx} f^g = f^g\left(g'\ln f + \dfrac{g f'}{f}\right)$, collapsing to $g f^{g-1} f'$ when $g$ is `FreeOf` $x$ and to $f^g (\ln f) g'$ when $f$ is constant.
- **Chain rule**: `FunctionNode` derivatives look up the outer derivative in a Binary-Fuse-guarded (§9) **derivative table** ($\sin\to\cos$, $\cos\to-\sin$, $\ln\to 1/u$, $e^u\to e^u$, $\text{erf}\to\frac{2}{\sqrt\pi}e^{-u^2}$, $\text{lambertW}\to\frac{W(u)}{u(1+W(u))}$, …) and multiply by $u'$.
- **Higher-order & partials**: `.differentiate(x, n)` iterates $n$ times with simplification between passes; multivariate gradients/Hessians differentiate against each symbol, reusing memoized sub-derivatives.

#### Unevaluated Derivatives & Hash-Consing
A `DerivativeNode { Expr operand; std::string var; std::uint32_t order; }` keeps derivatives of unknown/opaque functions symbolic (e.g. $\frac{d}{dx}f(x)$ where $f$ is user-defined). Every computed derivative is keyed in the global hash-consing table (§6.2) so repeated $\partial^2/\partial x\,\partial y$ requests in Jacobian/Hessian assembly are served from cache rather than recomputed — critical for the JFNK and HAM solvers that differentiate the same operand many times.

#### Symbolic Integration ($\int u\,dx$)
Integration follows the standard decomposition into rational and transcendental parts:
1. **Rational functions** $\int \frac{A(x)}{B(x)}\,dx$:
   - **Hermite reduction** computes the *rational part* of the integral without factoring $B$, using the square-free factorization $B = \prod b_i^i$ (§7.17) and solving the Bézout identity $s b_i + t b_i' = 1$ to reduce each multiple pole by one order:
     $$\int \frac{A}{B}\,dx = \frac{C}{D} + \int \frac{A^\ast}{B^\ast}\,dx, \qquad B^\ast \text{ square-free}.$$
   - **Rothstein–Trager** then computes the *logarithmic part* of the remaining square-free integral via the resultant
     $$R(t) = \operatorname{res}_x\!\big(A^\ast - t\,{B^\ast}'\,,\; B^\ast\big),$$
     whose distinct roots $t_k$ give $\int \frac{A^\ast}{B^\ast}\,dx = \sum_k t_k \ln\!\big(\gcd(A^\ast - t_k {B^\ast}', B^\ast)\big)$ — resultant and GCD reuse the subresultant PRS machinery from §7.17.
2. **Transcendental integrands**: a **table-driven + heuristic** layer applies, in order:
   - Pattern-matched table lookup (guarded by the Binary Fuse filter) for standard forms ($\int \sin, \int e^{ax}, \int \frac{1}{a^2+x^2}$, …).
   - **Linear substitution** detection ($u = ax+b$) and derivative-in-integrand recognition ($\int f'(g)g'\,dx$).
   - **Integration by parts** with the LIATE heuristic, bounded by a recursion/`order` budget and returned as an `std::expected<Expr, MathError>` so non-elementary integrands fail gracefully (`MathError::UndefinedValue`) rather than looping — a lightweight step toward the full Risch algorithm, which is deferred but whose square-free/resultant substrate is already in place.
3. **Definite integrals**: $\int_a^b u\,dx$ evaluates the antiderivative at the bounds via `substitute` (with limit handling for improper bounds), falling back to the numeric quadrature path (adaptive Gauss–Kronrod, SIMD-vectorized) when no closed form exists.

#### Fluent API
```cpp
auto dydx = Expr::parse("sin(x^2) + x*ln(x)")
                .differentiate("x")          // 2x·cos(x^2) + ln(x) + 1
                .simplify();

auto F = Expr::parse("(2*x + 1)/(x^2 + x)")
             .integrate("x")                 // Hermite + Rothstein–Trager → ln(x^2 + x)
             .to_latex();

auto area = Expr::parse("x^2")
                .integrate("x", 0, 1)        // definite: 1/3
                .to_double();
```

#### Limits & L'Hôpital's Rule
Symbolic limit evaluation is specified here because it is driven by the same recursive differentiation engine (and feeds the definite-integral bound handling above, the convergence tests of §7.3, and the asymptotics of §7.9). `limit(f, x, c)` evaluates $\lim_{x\to c} f(x)$ for finite $c$, the infinities $\pm\infty$, and **one-sided** limits $\lim_{x\to c^{\pm}}$ (with a `Direction` parameter), returning a `Result<Expr>` that reports non-existence rather than guessing.
- **Direct evaluation & continuity**: substitution (§2.2) is attempted first for points where $f$ is continuous; algebraic pre-simplification (factor/cancel, rationalize a conjugate, common denominator) resolves removable cases before any derivative machinery is invoked.
- **Indeterminate forms**: the engine classifies the seven indeterminate forms $\tfrac{0}{0}$, $\tfrac{\infty}{\infty}$, $0\cdot\infty$, $\infty-\infty$, $1^{\infty}$, $0^{0}$, and $\infty^{0}$, and applies the standard **reductions** to the quotient forms — $0\cdot\infty \to \tfrac{0}{0}$ or $\tfrac{\infty}{\infty}$ by moving a factor into the denominator, $\infty-\infty$ by combining over a common denominator, and the power forms $1^\infty, 0^0, \infty^0$ by taking logarithms $\lim \ln f = \lim g\ln h$ (so $\lim f = e^{\lim g \ln h}$).
- **L'Hôpital's rule**: for the $\tfrac{0}{0}$ and $\tfrac{\infty}{\infty}$ forms, $\lim \frac{f}{g} = \lim \frac{f'}{g'}$ by repeated differentiation of numerator and denominator (reusing §7.19), applied iteratively with a recursion/`order` budget and cycle detection so oscillatory or non-terminating cases fail gracefully rather than looping.
- **Series-expansion limits**: as an alternative (and cross-check) to L'Hôpital, Taylor/Laurent/asymptotic expansion (§7.3) of numerator and denominator to matching leading order resolves the limit from the lowest-order surviving terms — often more robust than repeated differentiation for nested or essential-singularity cases.
- **Squeeze theorem**: bounded$\times$vanishing patterns (e.g. $x\sin\tfrac1x \to 0$) are recognized by bracketing $g(x) \le f(x) \le h(x)$ with $\lim g = \lim h$, closing cases where neither substitution nor L'Hôpital applies.

#### Planned Extensions: Differentiation Under the Integral Sign & Integral Recurrences
Beyond the pointwise differentiation/integration above, the engine will support:
- **Leibniz integral rule (differentiation under the integral sign)**: for
  $I(t) = \int_{a(t)}^{b(t)} f(x, t)\,dx$,
  $$\frac{d}{dt} I(t) = f\!\big(b(t), t\big)\,b'(t) - f\!\big(a(t), t\big)\,a'(t) + \int_{a(t)}^{b(t)} \frac{\partial f}{\partial t}(x, t)\,dx,$$
  including the parameter-differentiation ("Feynman") technique for evaluating otherwise-intractable definite integrals by introducing an auxiliary parameter, differentiating under the sign, solving the simpler integral/ODE, and integrating back in the parameter.
- **Integral recurrences (reduction formulae)**: derive and apply recurrence relations that reduce an integral's order/degree to a base case — e.g. $I_n = \int \sin^n x\,dx = -\frac{\sin^{n-1}x\cos x}{n} + \frac{n-1}{n} I_{n-2}$, and analogous reductions for $\int x^n e^{x}\,dx$, $\int \sec^n x\,dx$, and $\int x^n (\ln x)^m\,dx$ — represented symbolically (with the recurrence carried as a difference equation, §7.9) and unrolled to the base case for concrete $n$.

#### Multivariable Differentiation: Partial Derivatives, Vector Calculus & Total Derivatives
The scalar `differentiate(u, x)` operator above already holds every symbol other than $x$ fixed, so partial differentiation is **first-class**: $\partial f/\partial x_i$ is differentiation against symbol $x_i$, and the vector-calculus operators are thin compositions over it that all share the memoized `DerivativeNode` / hash-consing cache (§6.2), so a sub-expression differentiated many times across a gradient or Hessian is computed once.
- **Partial derivatives**: $\dfrac{\partial f}{\partial x_i}$ treats the remaining variables as constants; higher and **mixed** partials $\dfrac{\partial^2 f}{\partial x\,\partial y}$ iterate the operator with simplification between passes. The engine recognizes **Clairaut/Schwarz symmetry** — for $f$ with continuous second partials, $\partial_x\partial_y f = \partial_y\partial_x f$ — canonicalizing the differentiation-variable order so equal mixed partials hash-cons to a single cached `DerivativeNode` rather than being recomputed.
- **Vector calculus operators** (built on the partials above, over a variable list $\mathbf{x}=(x_1,\dots,x_n)$):
  - **Gradient**: $\nabla f = \left(\partial_{x_1} f,\dots,\partial_{x_n} f\right)$.
  - **Divergence**: $\nabla\cdot\mathbf{F} = \sum_i \partial_{x_i} F_i$.
  - **Curl** (3D): $\nabla\times\mathbf{F} = \left(\partial_y F_z - \partial_z F_y,\; \partial_z F_x - \partial_x F_z,\; \partial_x F_y - \partial_y F_x\right)$.
  - **Laplacian**: $\nabla^2 f = \sum_i \partial^2_{x_i} f$, with the **vector Laplacian** $\nabla^2\mathbf{F}$ applied componentwise.
  - **Directional derivative**: $\nabla_{\mathbf{u}} f = \nabla f\cdot\mathbf{u}$ along a unit vector $\mathbf{u}$.
  - **Jacobian** and **Hessian** as `MatrixNode`s (§7.2): the Jacobian $J_{ij} = \partial F_i/\partial x_j$ of a vector field $\mathbf{F}$, and the symmetric Hessian $H_{ij} = \partial^2 f/\partial x_i\,\partial x_j$ of a scalar $f$ (so $H = J(\nabla f)$), reused directly by the Newton/JFNK optimizer (§7.14) and the dynamical-stability Jacobian (§7.10).
  - **Verifiable identities**: automatic simplification checks $\nabla\times(\nabla f)=\mathbf{0}$ (curl of a gradient) and $\nabla\cdot(\nabla\times\mathbf{F})=0$ (divergence of a curl), both of which fall out symbolically from Clairaut symmetry.
- **Total derivative & multivariable chain rule**: for $f\big(t, x_1(t),\dots,x_n(t)\big)$,
  $$\frac{df}{dt} = \frac{\partial f}{\partial t} + \sum_i \frac{\partial f}{\partial x_i}\frac{dx_i}{dt},$$
  with the **material/convective derivative** $\dfrac{D}{Dt} = \partial_t + \mathbf{u}\cdot\nabla$ as the special case where the coordinates are advected by a velocity field $\mathbf{u}$. The **total differential** is $df = \sum_i \partial_{x_i} f\,dx_i$, and **implicit differentiation** of $F(x,y)=0$ gives $\dfrac{dy}{dx} = -\dfrac{\partial_x F}{\partial_y F}$ (generalizing to $\partial x_j/\partial x_k = -(\partial_{x_k} F)/(\partial_{x_j} F)$ for implicitly defined surfaces).

#### Multiple Integrals
Iterated multivariable integration reuses the single-variable antiderivative engine above, integrating one variable at a time and substituting the (possibly variable) limits at each stage.
- **Iterated & $n$-fold integrals**: double $\iint_R f\,dA$, triple $\iiint_V f\,dV$, and general $n$-fold integrals are evaluated as nested single-variable integrals. **Fubini's theorem** justifies (and the engine exploits) reordering the integration sequence — choosing the order that yields a closed form first — whenever the integrand and region make the iterated integrals agree.
- **Change of variables**: with the Jacobian determinant of the map $\mathbf{x}(\mathbf{u})$,
  $$\int_R f(\mathbf{x})\,d\mathbf{x} = \int_{R'} f\big(\mathbf{x}(\mathbf{u})\big)\,\left|\det J\right|\,d\mathbf{u}, \qquad J_{ij} = \frac{\partial x_i}{\partial u_j},$$
  where $|\det J|$ is assembled from the partials above and the common **polar** ($dA = r\,dr\,d\theta$), **cylindrical** ($dV = r\,dr\,d\theta\,dz$), and **spherical** ($dV = \rho^2\sin\phi\,d\rho\,d\phi\,d\theta$) substitutions are built in.
- **General (non-rectangular) regions**: integration over regions with **variable limits** — e.g. $\int_a^b\!\int_{g_1(x)}^{g_2(x)} f(x,y)\,dy\,dx$ — where the inner antiderivative is evaluated at symbolic bounds before the outer integration proceeds.
- **Line, surface & volume integrals**: scalar and vector line integrals $\int_C \mathbf{F}\cdot d\mathbf{r}$, surface/flux integrals $\iint_S \mathbf{F}\cdot d\mathbf{S}$, and volume integrals, tied to the vector-calculus operators above by the classical theorems as **symbolic rewrites**: **Green's** $\oint_{\partial R}(P\,dx+Q\,dy)=\iint_R(\partial_x Q-\partial_y P)\,dA$, **Stokes'** $\oint_{\partial S}\mathbf{F}\cdot d\mathbf{r}=\iint_S(\nabla\times\mathbf{F})\cdot d\mathbf{S}$, and the **divergence/Gauss** theorem $\iint_{\partial V}\mathbf{F}\cdot d\mathbf{S}=\iiint_V(\nabla\cdot\mathbf{F})\,dV$.

#### Pseudo-Differential & Fractional Operators
A pseudo-differential operator $P = p(x, D)$ is defined by a **symbol** $p(x,\xi)$ acting through the Fourier transform (§7.3), generalizing constant-coefficient differential operators (whose symbol is a polynomial in $\xi$) to non-polynomial and non-integer-order symbols. **Fractional differentiation is exactly the non-integer-order case** — it is the pseudo-differential operator whose symbol is a fractional power of $i\xi$ — so the Fourier-symbol picture and the Gamma-based real-space formulas below are two views of one operator family, built on the Gamma function (§7.1) so the order may be any real (or symbolic) value and collapsing to the ordinary derivative/integral at integer order.
- **Definition**:
  $$(Pu)(x) = \frac{1}{(2\pi)^n}\int_{\mathbb{R}^n} p(x,\xi)\,\hat u(\xi)\,e^{\,i x\cdot\xi}\,d\xi,$$
  reusing the multi-dimensional (separable) Fourier transform of §7.3; a differential operator $\sum_\alpha a_\alpha(x)\,\partial^\alpha$ has symbol $\sum_\alpha a_\alpha(x)\,(i\xi)^\alpha$.
- **Symbol calculus**: composition and adjoint are carried at the symbol level — the composite $PQ$ has symbol $p \# q \sim \sum_\alpha \frac{1}{\alpha!}\,\partial_\xi^\alpha p\; D_x^\alpha q$ and the formal adjoint $P^\ast$ has symbol $\sim \sum_\alpha \frac{1}{\alpha!}\,\partial_\xi^\alpha D_x^\alpha \overline{p}$ (asymptotic expansions), with symbol **order** tracked for ellipticity/parametrix bookkeeping.
- **Weyl quantization**: the symmetric ordering $p^{W}(x,D)$, whose symbol is evaluated at the midpoint $\frac{x+y}{2}$, yielding formally self-adjoint operators for real symbols (the quantization backing the §7.15 quantum operators).
- **Fractional differentiation (symbol $(i\xi)^\alpha$)**: the fractional derivative $D^\alpha$ is the pseudo-differential operator with symbol $(i\xi)^\alpha$, i.e. $\widehat{D^\alpha f}(\xi) = (i\xi)^\alpha\,\hat f(\xi)$ for any real/symbolic order $\alpha$, collapsing to the ordinary $n$-th derivative at $\alpha=n$. The **fractional Laplacian** $(-\Delta)^s$ is the canonical multi-dimensional case, with symbol $|\xi|^{2s}$: $\widehat{(-\Delta)^s u}(\xi) = |\xi|^{2s}\,\hat u(\xi)$ — a non-local operator with an equivalent hypersingular real-space integral on the numerical path.
- **Real-space (Gamma-based) forms** — the equivalent Riemann–Liouville / Caputo definitions, each convolution dispatched to the integration engine above: the **Riemann–Liouville fractional integral** ($\alpha>0$, lower limit $a$) $I_a^\alpha f(x) = \frac{1}{\Gamma(\alpha)}\int_a^x (x-t)^{\alpha-1} f(t)\,dt$ against the power kernel $\frac{(x-t)^{\alpha-1}}{\Gamma(\alpha)}$ (with the **semigroup law** $I_a^\alpha I_a^\beta = I_a^{\alpha+\beta}$ enforced as a simplification identity); the **Riemann–Liouville derivative** $D_a^\alpha f = \frac{d^n}{dx^n}\, I_a^{\,n-\alpha} f$, $n=\lceil\alpha\rceil$; the **Caputo derivative** ${}^{C}\!D_a^\alpha f = I_a^{\,n-\alpha}\,\frac{d^n}{dx^n} f$, which annihilates constants and takes ordinary initial conditions (the form for fractional ODE/IVPs); and the **Grünwald–Letnikov** limit $D^\alpha f(x) = \lim_{h\to 0} h^{-\alpha}\sum_{k\ge 0} (-1)^k \binom{\alpha}{k} f(x-kh)$ with the generalized binomial $\binom{\alpha}{k} = \frac{\Gamma(\alpha+1)}{\Gamma(k+1)\,\Gamma(\alpha-k+1)}$ (§7.1, §7.18) for the numerical path.
- **Closed forms**: the power rule $D^\alpha x^p = \dfrac{\Gamma(p+1)}{\Gamma(p-\alpha+1)}\,x^{p-\alpha}$ (integral companion $I^\alpha x^p = \dfrac{\Gamma(p+1)}{\Gamma(p+\alpha+1)}\,x^{p+\alpha}$), the exponential $D^\alpha e^{\lambda x} = \lambda^\alpha e^{\lambda x}$, and the **Mittag-Leffler** solutions $E_\alpha(\lambda x^\alpha)$ of the linear fractional ODE ${}^{C}\!D^\alpha y = \lambda y$, all recognized symbolically.

#### Operational & Umbral Calculus
The algebra of operators treated as first-class symbolic objects — differentiation, shift, and difference operators manipulated by the same automatic simplification that handles ordinary expressions.
- **Operator algebra**: the differentiation operator $D = \frac{d}{dx}$ and the **shift operator** $E$ ($E f(x) = f(x+1)$, generally $E^h f(x) = f(x+h)$); in the constant-coefficient case they commute as polynomials/power series, so a linear constant-coefficient ODE factors as $\prod_i (D - r_i)\,y = 0$ over the operator ring.
- **Heaviside operational calculus**: solving linear ODEs by treating $D$ **algebraically** — e.g. $(D-a)^{-1} g = e^{ax}\!\int e^{-ax} g\,dx$ and partial-fractioning $1/P(D)$ — rigorously justified by the **Laplace transform** (§7.6), under which $D \leftrightarrow s$ turns the operator algebra into ordinary algebra in $s$.
- **Exponential shift**: the operator identity $e^{aD} f(x) = f(x+a)$ (Taylor's theorem read as $E^a = e^{aD}$), and the shift rule $P(D)\big(e^{ax} g\big) = e^{ax} P(D+a) g$ used to strip exponential factors from ODE right-hand sides.
- **Finite-difference operators**: forward $\Delta = E - I$, backward $\nabla = I - E^{-1}$, and central differences, with the umbral identities $\Delta = e^{D} - I$ (so $D = \ln(I+\Delta)$) and the summation-by-parts operators linking them to the sequence/difference calculus of §7.9.
- **Umbral calculus**: **Sheffer** and **Appell** polynomial sequences defined by a generating function $\sum_n s_n(x)\frac{t^n}{n!} = A(t)\,e^{x B(t)}$, with the lowering/raising operator pair and the umbral substitution $x^n \mapsto a_n$ that recasts identities among the Bernoulli/Euler/Hermite families (§7.16, §7.18) as operator statements.

### 7.20. Polynomial Expansion and Division
Expansion and division are the algebraic substrate the higher polynomial features assume already exists: the GCD / square-free / PFD routines (§7.17) and the Hermite reduction in the integration engine (§7.19) all call polynomial division and degree/coefficient extraction. This section specifies them explicitly.

#### Structural vs. Dense Representations
Two views of a polynomial coexist and convert lazily:
- **Structural form**: the ordinary `ExprNode` tree (sums of `MulNode`/`PowerNode` monomials), which is what the user manipulates and what `simplify` canonicalizes.
- **Dense/recursive form** (`Polynomial`): a `std::vector<Coefficient>` of coefficients indexed by degree in a chosen *main variable*, with each coefficient itself either a `BigInt`/`Rational` (univariate) or a nested `Polynomial` in the remaining variables (multivariate, recursive representation). Coefficient vectors use the aligned allocator so the coefficient-wise add/scale hot loops run through the `nimblecas.simd` waterfall (§4).

Conversion (`Expr::as_polynomial(main_var)`) is a memoized, hash-consed projection so repeated division/GCD calls on the same operand don't re-parse the tree.

#### Expansion (`Expand(u)`)
`expand()` recursively applies the distributive law to eliminate products-of-sums and powers-of-sums, producing a canonical flattened sum of monomials:
- **Products**: $\left(\sum_i a_i\right)\left(\sum_j b_j\right) \to \sum_{i,j} a_i b_j$, evaluated as a Cauchy-style convolution when both operands are dense (dispatched to the SIMD/GPU coefficient-multiply path for high degree, Karatsuba above a tuned crossover).
- **Powers of sums** use the **multinomial theorem**, drawing coefficients directly from the combinatorics engine (§7.18):
  $$\left(\sum_{i=1}^{m} x_i\right)^{n} = \sum_{k_1+\dots+k_m=n} \binom{n}{k_1, k_2, \dots, k_m}\prod_{i=1}^{m} x_i^{k_i}.$$
- **Nested expansion** recurses into sub-expressions first (`expand` is idempotent and bottom-up), and the result is re-canonicalized by automatic simplification so like monomials merge and terms sort into the standard monomial order.

#### Division With Remainder
For $A, B \in \mathbb{F}[x]$ over a field ($\mathbb{Q}$, or $\mathbb{Z}_p$ for the modular GPU path §5.3), recursive polynomial long division produces the unique quotient and remainder with $A = B\,Q + R$ and $\deg R < \deg B$:
```cpp
auto divide(const Polynomial& a, const Polynomial& b, std::string_view x)
    -> Result<std::pair<Polynomial, Polynomial>>            // {quotient, remainder}
{
    if (b.is_zero()) { return std::unexpected(MathError::DivisionByZero); }
    auto q = Polynomial::zero();
    auto r = a;                                             // remainder starts as dividend
    const auto lc_b = b.leading_coefficient();
    while (!r.is_zero() && r.degree(x) >= b.degree(x)) {
        // leading term of the partial quotient
        auto t = r.leading_coefficient().divide(lc_b)
                  .shift(r.degree(x) - b.degree(x), x);     // (lc_r / lc_b) · x^(deg r - deg b)
        q = q.add(t);
        r = r.subtract(b.multiply(t));                      // cancel the leading term
    }
    return std::pair{ std::move(q), std::move(r) };
}
```
`quotient()`, `remainder()`, and `divides()` are thin fluent wrappers over this.

#### Pseudo-Division over ℤ[x]
To stay inside $\mathbb{Z}[x]$ and avoid rational coefficient blow-up (essential for the subresultant PRS that §7.17's multivariate GCD relies on), the engine also provides **pseudo-division**, scaling the dividend by a power of $B$'s leading coefficient so no fractions appear:
$$\operatorname{lc}(B)^{\,\deg A - \deg B + 1}\, A = B\,Q + R, \qquad \deg R < \deg B,$$
returning the pseudo-quotient $Q$ and pseudo-remainder $R$ (`prem`, `pquo`). Coefficient growth is contained by extracting the content (GCD of coefficients) via the combinatorics/`BigInt` GCD and reducing to the primitive part between steps.

#### Coefficient & Degree Queries
Supporting operators reused across the CAS: `degree(x)`, `leading_coefficient(x)`, `coeff(x, n)` (extract the coefficient of $x^n$, implementing the PRD `Coeff(u,x,n)` primitive), `content()`, `primitive_part()`, and `is_zero()`. Multivariate queries operate on the recursive representation by selecting the requested main variable, so e.g. `coeff("x", 2)` on a bivariate polynomial returns a `Polynomial` in $y$.

#### Fluent API
```cpp
auto expanded = Expr::parse("(x + y)^3")
                    .expand()                       // x^3 + 3x^2 y + 3x y^2 + y^3  (multinomial)
                    .to_latex();

auto [q, r] = Expr::parse("x^3 - 2x^2 + 1")
                  .as_polynomial("x")
                  .divide(Expr::parse("x - 1").as_polynomial("x"))
                  .value();                         // q = x^2 - x - 1, r = 0

auto c = Expr::parse("3x^2 y + 5x^2 - 7")
             .as_polynomial("x")
             .coeff("x", 2);                        // 3y + 5
```

### 7.21. Analytical Equation Solving (Exact Roots)
Building directly on the polynomial machinery of §7.20, the analytical solver returns *closed-form exact* roots (radicals, symbolic coefficients, complex values) for polynomial equations up to quartic, and degrades gracefully to numerics beyond the solvable-by-radicals boundary.

#### Solve Pipeline
`solve(equation, x)` normalizes $\text{lhs} = \text{rhs}$ to $P(x) = 0$, projects to a `Polynomial` in $x$ (§7.20), and drives a degree-directed dispatch. Each stage returns `Result<std::vector<Expr>>` so the railway style (§8) propagates the reason a closed form could not be produced.
1. **Pre-factoring** — before applying any radical formula the solver reduces work and recovers exact roots of high-degree polynomials that happen to factor:
   - **Content / primitive-part** split and **square-free factorization** (§7.17): $P = \prod a_i^i$, so each distinct root is solved once and its *multiplicity* $i$ is recorded (multiplicity is exactly the power in the square-free decomposition, equivalently $\deg\gcd(P, P')$ using the §7.19 derivative).
   - **Rational Root Theorem**: candidate roots $\pm p/q$ with $p \mid a_0$, $q \mid a_n$ are tested by exact evaluation, deflating the polynomial by synthetic division (§7.20) on each hit — this can collapse a quintic to a solvable quadratic.
2. **Degree-directed closed forms** on each remaining square-free factor:
   - **Linear** $ax + b = 0 \to x = -b/a$.
   - **Quadratic** $ax^2 + bx + c = 0$: $x = \dfrac{-b \pm \sqrt{b^2 - 4ac}}{2a}$, with the discriminant $\Delta = b^2 - 4ac$ kept symbolic; $\Delta < 0$ yields conjugate `ComplexNode` roots (§7.1).
   - **Cubic (Cardano)**: depress via $x = t - \frac{b}{3a}$ to $t^3 + pt + q = 0$, then
     $$t = \sqrt[3]{-\tfrac{q}{2} + \sqrt{\tfrac{q^2}{4} + \tfrac{p^3}{27}}} + \sqrt[3]{-\tfrac{q}{2} - \sqrt{\tfrac{q^2}{4} + \tfrac{p^3}{27}}},$$
     selecting cube-root branches by the constraint $uv = -p/3$. In the **casus irreducibilis** (three real roots, negative cube-root discriminant) the solver switches to the trigonometric form $t_k = 2\sqrt{-p/3}\,\cos\!\big(\tfrac13\arccos(\tfrac{3q}{2p}\sqrt{-3/p}) - \tfrac{2\pi k}{3}\big)$ to keep roots real instead of nested complex radicals.
   - **Quartic (Ferrari)**: depress to $t^4 + pt^2 + qt + r = 0$, solve the **resolvent cubic** $y^3 - p y^2 - 4r y + (4pr - q^2) = 0$ with the cubic solver above, then factor into two quadratics and solve each.
3. **Quintic and higher** — by **Abel–Ruffini** there is no general radical solution. The solver returns the roots it *can* extract exactly (rational + factored quadratics/cubics from step 1) and represents the irreducible remainder either as an unevaluated `RootOfNode { Polynomial p; std::uint32_t index; }` (a symbolic placeholder usable in later manipulation) or, when a numeric answer is requested, hands the factor to the vectorized numeric root finder (Durand–Kerner / Aberth for all complex roots simultaneously, or the Newton path of §7.14), flagging `MathError::NoClosedForm`.

#### Symbolic Coefficients & Complex Roots
Coefficients may themselves be symbolic (`solve` of $ax^2+bx+c$ returns roots in terms of $a,b,c$); all radical results run back through automatic simplification and `ComplexNode` normalization so e.g. perfect-square discriminants collapse and complex conjugate pairs are recognized. Every returned root is verified by back-substitution (`substitute`, §2.2) at construction, and exact roots carry their multiplicity.

#### Fluent API
```cpp
auto roots = Expr::parse("x^2 - 5*x + 6 = 0")
                 .solve("x");                      // {2, 3}

auto cubic = Expr::parse("x^3 - 6*x^2 + 11*x - 6 = 0")
                 .solve("x");                      // {1, 2, 3} via rational-root deflation

auto quad = Expr::parse("a*x^2 + b*x + c = 0")
                .solve("x")                        // {(-b + sqrt(b^2-4ac))/(2a), ...}
                .transform([](auto rs){ return rs.front().to_latex(); });
```

### 7.22. Linear Programming (Simplex and Interior-Point)
The optimization engine of §7.14 covers unconstrained and non-linear least-squares problems; this section specifies the **constrained linear** solvers required by PRD §2.18. Both methods solve the standard form
$$\min_{x}\; c^\top x \quad \text{s.t.}\quad A x = b,\; x \ge 0,$$
with automatic conversion of inequality constraints (via slack/surplus variables) and free variables (via difference splitting) from the user's natural formulation.

#### Problem Assembly
An `LinearProgram` fluent builder collects the objective and constraints, canonicalizes to standard form, and exposes both a dense (`Matrix`, §7.2) and CSR-sparse representation of $A$. Coefficient arithmetic runs through the SIMD waterfall (§4); large constraint matrices dispatch matrix-vector products to the parallel/GPU paths. The builder returns `Result<Solution>` so infeasible/unbounded outcomes surface as `MathError` values (`Infeasible`, `Unbounded`) rather than exceptions (§8).

#### Simplex Method (Revised, Bland-safe)
- **Revised simplex** maintains the basis inverse $B^{-1}$ (updated by product-form / eta-file updates rather than full re-inversion) and prices non-basic columns $\bar{c}_j = c_j - c_B^\top B^{-1} A_j$ to choose an entering variable, then a ratio test for the leaving variable.
- **Two-phase / Big-M** start: Phase I drives artificial variables to zero to find an initial feasible basis; Phase II optimizes the true objective.
- **Anti-cycling**: **Bland's rule** (smallest-index selection) is used as the tie-break fallback to guarantee termination on degenerate vertices; the default pivot is Dantzig / steepest-edge for speed.
- **Exact vs numeric modes**: over `Rational` coefficients the tableau stays exact (no round-off, useful for small symbolic LPs); the FP32/BF16 numeric mode is the high-throughput path for large systems.

#### Interior-Point Method (Primal–Dual)
For large, sparse problems the **primal–dual path-following** interior-point solver is preferred (polynomial complexity, far fewer iterations than simplex on big models):
- Applies **Newton's method** (reusing the §7.14 linear-algebra stack) to the perturbed KKT system enforcing $x_i s_i = \mu$ along the central path, with $\mu \to 0$:
  $$\begin{aligned} A x &= b, & A^\top y + s &= c, & x_i s_i &= \mu, & x,s &\ge 0.\end{aligned}$$
- Uses **Mehrotra's predictor–corrector** for the step direction and adaptive $\mu$ reduction, solving the normal equations $A D A^\top \Delta y = r$ (with $D = \operatorname{diag}(x/s)$) via **Cholesky** (§7.2) on the SPD system, or CG/preconditioned Krylov (§7.2) for very large sparse instances.
- **Step control** keeps iterates strictly interior ($x, s > 0$) via a fraction-to-the-boundary rule.

#### Solver Selection & Output
`.solve()` auto-selects: exact-rational simplex for small/exact problems, revised simplex for medium dense, interior-point for large sparse — overridable via `.with_method(Method::InteriorPoint)`. The `Solution` exposes the optimal $x^\ast$, objective value, and dual/shadow prices $y^\ast$ for sensitivity analysis.

#### Fluent API
```cpp
auto sol = LinearProgram::minimize({ {"x", 2.0}, {"y", 3.0} })   // min 2x + 3y
               .subject_to("x + y >= 10")
               .subject_to("x - y <= 4")
               .with_bounds("x", 0.0, Inf)
               .with_bounds("y", 0.0, Inf)
               .solve();                                          // auto method selection

auto value  = sol.transform([](const auto& s){ return s.objective(); });
auto shadow = sol.transform([](const auto& s){ return s.dual_prices(); });
```

---

## 8. Railway-Oriented Error Handling

To satisfy Code Policy Rule 32, we reject C++ exceptions and use `std::expected` for monad-style error handling.

```cpp
export module nimblecas.core;
import std;

export namespace nimblecas {
    enum class MathError {
        DivisionByZero,
        UndefinedValue,
        Overflow,
        SyntaxError
    };

    template <typename T>
    using Result = std::expected<T, MathError>;

    // Railway implementation example
    auto divide(double numerator, double denominator) -> Result<double> {
        if (denominator == 0.0) {
            return std::unexpected(MathError::DivisionByZero);
        }
        return numerator / denominator;
    }

    auto compute_sqrt(double value) -> Result<double> {
        if (value < 0.0) {
            return std::unexpected(MathError::UndefinedValue);
        }
        return std::sqrt(value);
    }

    // Chaining operations (railway oriented programming)
    auto evaluate_pipeline(double a, double b) -> Result<double> {
        return divide(a, b)
            .and_then(compute_sqrt)
            .transform([](double val) { return val * 2.0; });
    }

    // Example of Fluent, Composable API chaining across NimbleCAS objects
    auto run_fluent_demo() -> void {
        Expression x{"x"};
        Expression y{"y"};

        // Chain symbolic alterations
        auto expr = x.add(y)
                     .mul(Expression{5.0})
                     .simplify()
                     .differentiate("x");

        // Chain Matrix creations and linear algebra
        Matrix A = Matrix::identity(3, 3)
                        .scale(2.0)
                        .transpose()
                        .inverse();

        // Chain solvers
        HomotopySolver solver;
        auto result = solver.with_equation(expr)
                            .with_initial_guess(0.1)
                            .with_order(4)
                            .solve();
    }
}
```

---

## 9. XOR & Binary Fuse Filters

In order to check membership of functions or variables quickly without accessing hash maps (Code Policy Rule 44):
- **Implementation**: We construct a compact Binary Fuse Filter containing the hash signatures of predefined functions (`sin`, `cos`, `tan`, `log`, etc.).
- **Usage**: When parsing variables and matching function signatures, we perform a binary fuse lookup first. If the filter returns false, we instantly know it is a custom user-defined variable without scanning maps.
- **Identity / Pattern Filter (fast identity recall)**: the same XOR / Binary Fuse mechanism is generalized into a reusable *identity/pattern filter* backing the engine's identity catalogs — the **trigonometric identities** (§7.1), the **infinite-product identities** and **series identities** (§7.3), and the integration table (§7.19, which already uses this filter). Each catalogued identity's left-hand-side pattern is reduced to a canonical **structural fingerprint** (reusing the engine's structural hashing / hash-consing, §2 and §6.2) and inserted into the filter. At recall time a candidate sub-expression's fingerprint is queried against the filter first — a near-$O(1)$ test with tiny memory that rejects the overwhelming majority of non-matching expressions with **no false negatives** (only rare false positives), so the exact identity hash-table is probed only on a filter hit. This lets the simplification (§2.2) and integration (§7.19) layers apply identity matching **speculatively and cheaply** during a single AST traversal, instead of scanning the full identity tables at every node.

---

## 10. Python Bindings via nanobind

To enable high-performance, seamless integration with Python-based science and machine learning ecosystems (NumPy, PyTorch, SymPy), NimbleCAS exposes all of its features using **nanobind**.

### 10.1. nanobind Module Definition
We define the Python binding module `nimblecas_python` in C++:

```cpp
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/shared_ptr.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/ndarray.h>

namespace nb = nanobind;
using namespace nb::literals;

NB_MODULE(nimblecas, m) {
    m.doc() = "NimbleCAS C++23 High-Performance Computer Algebra System Python Bindings";

    // Bind core Expression Node and Symbols
    nb::class_<nimblecas::Expression>(m, "Expression")
        .def(nb::init<std::string>())
        .def("simplify", &nimblecas::Expression::simplify)
        .def("substitute", &nimblecas::Expression::substitute, "symbol"_a, "value"_a)
        .def("to_latex", &nimblecas::Expression::to_latex)
        .def("__add__", [](const nimblecas::Expression& a, const nimblecas::Expression& b) { return a + b; })
        .def("__mul__", [](const nimblecas::Expression& a, const nimblecas::Expression& b) { return a * b; })
        .def("__repr__", &nimblecas::Expression::to_string);

    // Bind matrix and support zero-copy NumPy/PyTorch conversions via nb::ndarray
    nb::class_<nimblecas::Matrix>(m, "Matrix")
        .def(nb::init<size_t, size_t>())
        .def("to_numpy", [](nimblecas::Matrix& mat) {
            float* data = mat.data();
            size_t shape[2] = { mat.rows(), mat.cols() };
            return nb::ndarray<float, nb::numpy, nb::c_contig>(
                data, 2, shape, nb::handle() // zero-copy tensor wrapper
            );
        });

    // Bind special methods: Lambert W, Perturbations, SDE solvers, Plotting AMR grids
    m.def("lambertW", &nimblecas::lambertW, "z"_a);
    m.def("solve_ham", &nimblecas::solve_ham, "eqn"_a, "order"_a);
    m.def("simulate_sde", &nimblecas::simulate_sde, "mu"_a, "sigma"_a, "x0"_a, "t"_a, "paths"_a);
}
```

### 10.2. CMake Integration
The build system dynamically links nanobind via CMake:
```cmake
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(nimblecas_python
    src/bindings.cpp
)
target_link_libraries(nimblecas_python PRIVATE nimblecas_core)
```

---

## 11. Build System and Canonical Multiplatform Flags

To ensure day-one multiplatform support for Windows, Linux, and macOS, NimbleCAS uses CMake and Ninja to manage build targets, standardizing compiler flags and abstractions.

### 11.1. Relocatable Local Toolchain & Zero External Dependencies
To allow building the project immediately after moving the repository folder to any location, all build tools (Clang 22, CMake, Ninja, clang-tidy, and clang-format) are referenced relatively using paths within the project directory (under a vendored `tools/` path).

- **Local Toolchain Mapping (`config/toolchain.cmake`)**:
  A relative toolchain file is defined to override compiler and analyzer paths at configuration time:
  ```cmake
  # config/toolchain.cmake
  set(CMAKE_SYSTEM_NAME ${CMAKE_HOST_SYSTEM_NAME})

  # Compute relative path to the tools folder
  set(TOOLS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/tools")

  # Detect platform executable extension
  if(WIN32)
      set(EXE_EXT ".exe")
  else()
      set(EXE_EXT "")
  endif()

  # Set compiler paths relatively
  set(CMAKE_CXX_COMPILER "${TOOLS_DIR}/llvm/bin/clang++${EXE_EXT}")
  set(CMAKE_C_COMPILER "${TOOLS_DIR}/llvm/bin/clang${EXE_EXT}")

  # Set static analysis tools relatively
  set(CMAKE_CXX_CLANG_TIDY "${TOOLS_DIR}/llvm/bin/clang-tidy${EXE_EXT};-checks=*")
  set(CLANG_FORMAT_BIN "${TOOLS_DIR}/llvm/bin/clang-format${EXE_EXT}")
  ```

- **CMake Configuration**:
  ```cmake
  # CMakeLists.txt snippet
  cmake_minimum_required(VERSION 3.28)
  project(NimbleCAS LANGUAGES CXX)

  set(CMAKE_CXX_STANDARD 23)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)

  # Cross-platform compiler flags setup
  if(MSVC)
      # Windows native MSVC/Clang-cl options
      set(CANONICAL_FLAGS
          "/std:c++latest"
          "/O2"
          "/Oi"
          "/Ot"
          "/arch:AVX2"
          "/permissive-"
          "/EHsc"
      )
  else()
      # Clang and GCC flags for Linux, macOS, and Clang on Windows
      set(CANONICAL_FLAGS
          "-std=c++23"
          "-fPIC"
          "-O3"
          "-march=x86-64-v3"
          "-mtune=generic"
          "-pthread"
          "-fstack-protector-strong"
          "-DNDEBUG"
      )
      if(APPLE)
          # macOS specific adjustments
          list(APPEND CANONICAL_FLAGS "-stdlib=libc++")
      elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
          # Linux specific adjustments
          list(APPEND CANONICAL_FLAGS "-stdlib=libstdc++")
      endif()
  endif()

  add_compile_options(${CANONICAL_FLAGS})
  ```

## 12. C++26 Transition Plan & Reflection Preparation

As soon as a stable compiler toolchain with C++26 reflection is available, NimbleCAS will upgrade its target standard to C++26 (`-std=c++26`). To prepare for this transition:

- **Reflecting AST Structs**: Abstract Syntax Tree nodes (such as operator classes, symbol representations, and function signatures) will transition from manual template visitor registration to standard compile-time reflection (`std::meta` library and the `^` operator).
- **Automated Serialization**: Hand-written serialization code for `fastestjsoninthewest` will be replaced by a compile-time reflection traversal:
  ```cpp
  template <typename T>
  auto serialize_struct(const T& obj) -> std::string {
      // Loop over struct members using C++26 reflection
      // and output JSON tokens automatically.
  }
  ```
- **Pattern Matching Generators**: The CAS simplification engine will use reflection to automatically compile symbolic expression matching patterns into nested switch statements, avoiding redundant run-time type lookups.

---

## 13. Implementation Phases & Roadmap Timeline

| Phase | Title | Description | Est. Time |
| :--- | :--- | :--- | :--- |
| **Phase 1** | **Core Framework** | Setup CMake, vendored libc++, custom internal test framework. | 1 Week |
| **Phase 2** | **Symbolic Basics** | Implement `CowPtr`, `ExprNode` variant, `FreeOf`, `Substitute` (Cohen guide). | 2 Weeks |
| **Phase 3** | **Special Functions & Simplification** | Automatic simplification, Lambert W, complex numbers, combinatorics, probability PDFs, descriptive/inferential statistics & stochastic processes. | 3 Weeks |
| **Phase 4** | **PPL, SIMD & Linear Algebra** | Microsoft PPL, dynamic SIMD dispatcher, symbolic/numeric matrices. | 2 Weeks |
| **Phase 5** | **Differential, Series & Laplace** | ODE/PDE/SDE/SPDE solvers, Laplace transforms, Z-transforms, difference equations. | 4 Weeks |
| **Phase 6** | **Dynamical Systems & Homotopy** | Singular perturbation, HAM, ADM, HPM, HAP, stability, bifurcation and chaos. | 3 Weeks |
| **Phase 7** | **Multi-GPU Engine** | Asynchronous execution streams, Peer-to-Peer multi-GPU copy pipelines. | 2 Weeks |
| **Phase 8** | **Distributed Engine** | Integrate `StochasticGraphExecutionEngine` for distributed DAG scheduling. | 2 Weeks |
| **Phase 9** | **JSON & Bindings** | `fastestjsoninthewest` serialization and nanobind interface. | 1 Week |
| **Phase 10** | **Hardening** | Valgrind, Sanitizers (ASan/UBSan), performance profiling using Nsight/perf. | 1 Week |
