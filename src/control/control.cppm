// NimbleCAS linear control systems (ROADMAP 7 — control-theory layer).
// @author Olumuyiwa Oluwasanmi
//
// Classical linear control built on the exact rational substrate. The algebra of
// transfer functions and state-space models, the conversions between them, the
// Kalman controllability/observability tests, Routh-Hurwitz stability and the
// bilinear (Tustin) transform are ALL EXACT over Q — no floating point ever enters
// them. Only two things are honestly numerical, and they are the two that are
// irreducibly transcendental:
//
//   * poles()/zeros() extract only the RATIONAL roots (via nimblecas.roots); any
//     irrational or complex roots are reported as a count of NOT-fully-extracted
//     poles/zeros rather than silently dropped or approximated.
//   * bode()/nyquist() evaluate H(iω) in double-precision std::complex and take
//     20·log10|H| and atan2 — those are NUMERICAL. The exact counterpart
//     evaluate_exact(), which evaluates H at a Gaussian-rational point and stays in
//     Q + Qi, is provided alongside so callers who need exactness are not forced
//     through the floating path.
//
// Honesty boundary (documented and true):
//   EXACT over Q: TransferFunction/StateSpace algebra, tf_to_ss / ss_to_tf,
//                 controllability_matrix / observability_matrix and their Kalman-rank
//                 predicates, is_stable_continuous (Routh-Hurwitz, reusing
//                 nimblecas.dynamics via a companion matrix), is_stable_discrete
//                 (Schur/Jury decided exactly by mapping the unit disc to the open
//                 left half-plane with an exact Möbius transform and reusing the same
//                 Routh machinery), and bilinear_c2d / bilinear_d2c.
//   EXACT only for the rational part: poles(), zeros() (see above).
//   NUMERICAL: bode(), nyquist() (double-precision H(iω), log/atan2).
//
// Following the rest of the engine, every exact step is threaded on the Result
// railway (Rule 32): an int64 numerator/denominator that would overflow surfaces as
// MathError::overflow, a zero denominator as division_by_zero, and a dimension /
// well-formedness violation as domain_error — never an exception, never a silent wrap.

export module nimblecas.control;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.complex;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// RootReport — the exact-rational roots of a polynomial together with an honest
// count of the roots that could NOT be extracted over Q (irrational/complex).
// ---------------------------------------------------------------------------
struct RootReport {
    // Distinct rational roots, each with its multiplicity (>= 1).
    std::vector<std::pair<Rational, std::int64_t>> rational;
    // Number of roots (counted with multiplicity) that are irrational or complex and
    // therefore NOT represented here: degree(p) - sum(multiplicities in `rational`).
    // Zero means the spectrum is fully rational and this report is complete.
    std::int64_t unextracted{0};

    [[nodiscard]] auto fully_extracted() const noexcept -> bool { return unextracted == 0; }
};

// A single Bode-plot sample: angular frequency ω (rad/s), magnitude in decibels
// (20·log10|H(iω)|) and phase in degrees (arg H(iω)). NUMERICAL (double precision).
struct BodePoint {
    double omega{0.0};
    double magnitude_db{0.0};
    double phase_deg{0.0};
};

// A single Nyquist-trace sample: the frequency ω and the point H(iω) = re + im·i in
// the complex plane. NUMERICAL (double precision).
struct NyquistPoint {
    double omega{0.0};
    double re{0.0};
    double im{0.0};
};

// ---------------------------------------------------------------------------
// TransferFunction — a SISO rational transfer function num(s)/den(s) over Q.
// ---------------------------------------------------------------------------
// Both numerator and denominator are exact RationalPoly, so every interconnection
// (series/parallel/feedback) is exact rational polynomial arithmetic. The variable
// is `s` (continuous) or `z` (discrete) depending on how the object is used; the
// algebra is identical, so the class carries no domain tag.
class TransferFunction {
public:
    // Build num/den. The denominator must be a nonzero polynomial, else domain_error.
    [[nodiscard]] static auto make(RationalPoly num, RationalPoly den)
        -> Result<TransferFunction>;

    [[nodiscard]] auto numerator() const noexcept -> const RationalPoly& { return num_; }
    [[nodiscard]] auto denominator() const noexcept -> const RationalPoly& { return den_; }

    // deg(num) <= deg(den): realisable without pure differentiators.
    [[nodiscard]] auto is_proper() const noexcept -> bool {
        return num_.degree() <= den_.degree();
    }
    // deg(num) < deg(den): no direct feedthrough term.
    [[nodiscard]] auto is_strictly_proper() const noexcept -> bool {
        return num_.degree() < den_.degree();
    }
    // deg(den) - deg(num). Positive for a strictly proper plant.
    [[nodiscard]] auto relative_degree() const noexcept -> std::int64_t {
        return den_.degree() - num_.degree();
    }

    // Series (cascade) connection G1·G2 = (n1 n2)/(d1 d2).
    [[nodiscard]] auto series(const TransferFunction& o) const -> Result<TransferFunction>;
    // Parallel connection G1 + G2 = (n1 d2 + n2 d1)/(d1 d2).
    [[nodiscard]] auto parallel(const TransferFunction& o) const -> Result<TransferFunction>;
    // Feedback interconnection of forward plant *this (= G) with feedback element `h`
    // (= H): the closed loop G/(1 ± G H). With negative_feedback (the default) the
    // denominator is d1 d2 + n1 n2; with positive feedback it is d1 d2 - n1 n2. Fails
    // with domain_error if the resulting denominator is the zero polynomial.
    [[nodiscard]] auto feedback(const TransferFunction& h, bool negative_feedback = true) const
        -> Result<TransferFunction>;
    // Unity-feedback special case (H = 1): G/(1 ± G).
    [[nodiscard]] auto unity_feedback(bool negative_feedback = true) const
        -> Result<TransferFunction>;

    // Poles: the roots of the denominator. EXACT for rational roots; irrational/complex
    // poles are counted in RootReport::unextracted. A constant denominator has no poles.
    [[nodiscard]] auto poles() const -> Result<RootReport>;
    // Zeros: the roots of the numerator, same exact/rational semantics as poles(). The
    // zero transfer function (num == 0) has no well-defined finite zeros: domain_error.
    [[nodiscard]] auto zeros() const -> Result<RootReport>;

    // DC gain H(0) = num(0)/den(0), EXACT. Fails with division_by_zero when the plant has
    // a pole at the origin (den(0) == 0).
    [[nodiscard]] auto dc_gain() const -> Result<Rational>;

    // Are *this and `o` the SAME rational function? Compared exactly by cross-
    // multiplication (n1 d2 == n2 d1), so scaled representations compare equal.
    [[nodiscard]] auto equivalent(const TransferFunction& o) const -> Result<bool>;

    [[nodiscard]] auto to_string(std::string_view var = "s") const -> std::string;

private:
    TransferFunction(RationalPoly num, RationalPoly den)
        : num_(std::move(num)), den_(std::move(den)) {}
    RationalPoly num_;
    RationalPoly den_;
};

// ---------------------------------------------------------------------------
// StateSpace — an exact-rational linear system  x' = A x + B u,  y = C x + D u.
// ---------------------------------------------------------------------------
// A is n x n, B is n x m, C is p x n, D is p x m, all over Q. Every observer below is
// exact; the controllability/observability ranks use Matrix::rank (exact over Q).
class StateSpace {
public:
    // Assemble (A, B, C, D) with consistent dimensions (A square; B rows == n;
    // C cols == n; D rows == C rows and D cols == B cols), else domain_error.
    [[nodiscard]] static auto make(Matrix a, Matrix b, Matrix c, Matrix d)
        -> Result<StateSpace>;

    [[nodiscard]] auto a() const noexcept -> const Matrix& { return a_; }
    [[nodiscard]] auto b() const noexcept -> const Matrix& { return b_; }
    [[nodiscard]] auto c() const noexcept -> const Matrix& { return c_; }
    [[nodiscard]] auto d() const noexcept -> const Matrix& { return d_; }
    [[nodiscard]] auto n_states() const noexcept -> std::size_t { return a_.rows(); }
    [[nodiscard]] auto n_inputs() const noexcept -> std::size_t { return b_.cols(); }
    [[nodiscard]] auto n_outputs() const noexcept -> std::size_t { return c_.rows(); }

    // The Kalman controllability matrix [B  AB  A^2 B  ...  A^{n-1} B] (n x n·m), EXACT.
    [[nodiscard]] auto controllability_matrix() const -> Result<Matrix>;
    // The Kalman observability matrix [C; CA; CA^2; ...; CA^{n-1}] (n·p x n), EXACT.
    [[nodiscard]] auto observability_matrix() const -> Result<Matrix>;

    // Controllable iff the controllability matrix has full rank n (exact rational rank).
    [[nodiscard]] auto is_controllable() const -> Result<bool>;
    // Observable iff the observability matrix has full rank n (exact rational rank).
    [[nodiscard]] auto is_observable() const -> Result<bool>;

    // Continuous-time asymptotic stability of x' = A x: every eigenvalue of A in the open
    // left half-plane, decided EXACTLY via Routh-Hurwitz (nimblecas.dynamics). A system
    // with zero states is vacuously stable.
    [[nodiscard]] auto is_asymptotically_stable() const -> Result<bool>;

    // Convert to a SISO transfer function C(sI - A)^{-1} B + D (exact). Requires a single
    // input and a single output, else domain_error.
    [[nodiscard]] auto to_transfer_function() const -> Result<TransferFunction>;

private:
    StateSpace(Matrix a, Matrix b, Matrix c, Matrix d)
        : a_(std::move(a)), b_(std::move(b)), c_(std::move(c)), d_(std::move(d)) {}
    Matrix a_;
    Matrix b_;
    Matrix c_;
    Matrix d_;
};

// --- TF <-> SS conversions (both EXACT over Q) ------------------------------

// Realise a proper SISO transfer function in controllable canonical form. The
// denominator is made monic and the numerator scaled to match; the feedthrough term D
// captures any direct part (deg num == deg den). Fails with domain_error when the plant
// is improper (deg num > deg den) or the denominator is zero.
[[nodiscard]] auto tf_to_ss(const TransferFunction& tf) -> Result<StateSpace>;

// Recover the SISO transfer function of a state-space model via the Faddeev-LeVerrier
// resolvent: C·adj(sI - A)·B / det(sI - A) + D, all exact over Q. Requires a single
// input and single output, else domain_error.
[[nodiscard]] auto ss_to_tf(const StateSpace& ss) -> Result<TransferFunction>;

// --- stability (EXACT over Q) -----------------------------------------------

// Continuous-time stability of the plant: every pole in the open left half-plane.
// Decided EXACTLY by Routh-Hurwitz on the denominator — built as a companion matrix and
// handed to nimblecas.dynamics::is_asymptotically_stable, so irrational/complex poles are
// settled without ever finding a root. A constant denominator (no poles) is stable.
[[nodiscard]] auto is_stable_continuous(const TransferFunction& tf) -> Result<bool>;

// Discrete-time (Schur/Jury) stability of the plant: every pole strictly inside the unit
// circle. Decided EXACTLY by mapping the open unit disc onto the open left half-plane with
// the Möbius transform z = (1 + w)/(1 - w) and testing the transformed denominator for the
// Hurwitz property — the same exact Routh machinery. A boundary pole at z = -1 (which the
// transform sends to infinity, dropping the degree) is correctly reported as not stable.
[[nodiscard]] auto is_stable_discrete(const TransferFunction& tf) -> Result<bool>;

// --- discrete transforms (EXACT over Q) -------------------------------------

// Continuous -> discrete via the bilinear (Tustin) transform s = (2/T)·(z - 1)/(z + 1),
// with sample time T > 0 (a Rational). Exact rational substitution into numerator and
// denominator. The z-transform relationship: an s-domain pole p maps to the z-domain pole
// (1 + pT/2)/(1 - pT/2), so the open left half-plane maps to the open unit disc — Tustin
// preserves stability. Fails with division_by_zero when T == 0.
[[nodiscard]] auto bilinear_c2d(const TransferFunction& tf, const Rational& sample_time)
    -> Result<TransferFunction>;

// Discrete -> continuous, the inverse Tustin map z = (1 + (T/2) s)/(1 - (T/2) s). Exact.
// Fails with division_by_zero when T == 0.
[[nodiscard]] auto bilinear_d2c(const TransferFunction& tf, const Rational& sample_time)
    -> Result<TransferFunction>;

// --- frequency response ------------------------------------------------------

// EXACT evaluation of H at a Gaussian-rational point s (e.g. s = iω with ω rational),
// staying entirely inside Q + Qi. Fails with division_by_zero when den(s) == 0.
[[nodiscard]] auto evaluate_exact(const TransferFunction& tf, const Complex& s)
    -> Result<Complex>;

// NUMERICAL Bode data: one BodePoint per supplied angular frequency ω (rad/s), with
// magnitude_db = 20·log10|H(iω)| and phase_deg = arg H(iω) in degrees. Uses double-
// precision std::complex arithmetic (this is the honestly numerical part of the module).
[[nodiscard]] auto bode(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<BodePoint>;

// NUMERICAL Nyquist trace: H(iω) = re + im·i sampled at each supplied ω.
[[nodiscard]] auto nyquist(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<NyquistPoint>;

// --- PARALLEL & DISTRIBUTED frequency-response sweeps ------------------------
//
// The frequency response H(iω) at each ω is an INDEPENDENT numerical evaluation
// (double-precision complex Horner + log/atan2). These entry points accelerate the
// sweep in WALL-CLOCK time only: every point is produced by the exact same
// double-precision arithmetic as bode()/nyquist(), and the returned vector is
// ORDER-PRESERVING with respect to the input omegas. The result is therefore
// DETERMINISTIC and BIT-IDENTICAL to the serial bode()/nyquist() regardless of thread
// count or backend — the parallelism is an order-preserving index map (each ω writes
// its own disjoint output slot) via nimblecas.parallel::transform_index. Reusing the
// immutable TransferFunction concurrently is safe: fn only reads the (const) coefficient
// spans and produces a fresh point, so distinct indices never race.

// Parallel Bode sweep. Element-for-element identical to bode(tf, omegas).
[[nodiscard]] auto parallel_bode(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<BodePoint>;

// Parallel Nyquist sweep. Element-for-element identical to nyquist(tf, omegas).
[[nodiscard]] auto parallel_nyquist(const TransferFunction& tf, std::span<const double> omegas)
    -> std::vector<NyquistPoint>;

// DISTRIBUTED shard entry point — a stateless, pure function (no shared mutable state; the
// result depends only on the arguments). Returns the BodePoints for the CONTIGUOUS block of
// frequencies assigned to shard `shard_index` of `num_shards`, namely the half-open index
// range [ (shard_index·n)/num_shards, ((shard_index+1)·n)/num_shards ) with n = omegas.size().
// These blocks are disjoint and tile [0, n) exactly and in order, so a driver that concatenates
// the shard results IN SHARD ORDER (shard 0, then 1, ..., then num_shards-1) reconstructs the
// full serial bode(tf, omegas) sweep in the original omega order, EXACTLY — no re-indexing is
// needed (contiguous, not strided, partitioning is chosen precisely for this property). Each
// point is the same numerical evaluation as bode(); the sweep is embarrassingly parallel over
// frequency. Returns an empty vector when num_shards == 0 or shard_index >= num_shards (a shard
// with no assigned work).
[[nodiscard]] auto bode_shard(const TransferFunction& tf, std::span<const double> omegas,
                              std::size_t shard_index, std::size_t num_shards)
    -> std::vector<BodePoint>;

// Convenience: `count` logarithmically spaced frequencies in [w_start, w_end] (both must
// be > 0). Returns a single point when count <= 1 and an empty vector when count == 0.
[[nodiscard]] auto logspace(double w_start, double w_end, std::size_t count)
    -> std::vector<double>;

// ===========================================================================
// Additional stability criteria.
// ===========================================================================

// --- Hurwitz determinant test (EXACT over Q) --------------------------------

// The n x n Hurwitz matrix of a polynomial p of degree n >= 1. The polynomial is first
// made monic (leading coefficient normalised to 1 > 0, which does not move its roots), so
// with a_0 = 1 > 0 the Routh-Hurwitz criterion reduces to the positivity of the leading
// principal minors of this matrix. Entry (i, j) (0-based) is a_{2j - i + 1} with
// a_k = coefficient of s^{n-k} and a_k = 0 outside 0..n. Fails with domain_error on the
// zero polynomial; a degree-0 polynomial yields the empty 0 x 0 matrix.
[[nodiscard]] auto hurwitz_matrix(const RationalPoly& char_poly) -> Result<Matrix>;

// The sequence of leading principal minors Δ_1, ..., Δ_n of the Hurwitz matrix, computed
// EXACTLY over Q. The polynomial is Hurwitz-stable iff every Δ_k > 0. A degree-0
// polynomial (no roots) yields an empty sequence.
[[nodiscard]] auto hurwitz_minors(const RationalPoly& char_poly) -> Result<std::vector<Rational>>;

// Hurwitz stability decided by the DETERMINANT test: true iff all leading principal minors
// of the Hurwitz matrix are strictly positive. EXACT over Q and, by the Routh-Hurwitz
// theorem, agrees with is_stable_continuous on the same denominator (the tests cross-check
// this). A constant (degree-0, root-free) polynomial is vacuously stable.
[[nodiscard]] auto is_hurwitz_stable(const RationalPoly& char_poly) -> Result<bool>;

// --- Kharitonov robust (interval) stability (EXACT over Q) ------------------

// The four Kharitonov polynomials of an interval polynomial whose coefficient of s^i lies
// in [lower[i], upper[i]] (ascending order; both vectors the same length). By the sign
// pattern (-,-,+,+),(+,+,-,-),(+,-,-,+),(-,+,+,-) repeating on i mod 4 (- = lower bound,
// + = upper bound). Fails with domain_error if the two vectors differ in length or are
// empty, or if some lower[i] > upper[i].
[[nodiscard]] auto kharitonov_polynomials(std::span<const Rational> lower,
                                          std::span<const Rational> upper)
    -> Result<std::array<RationalPoly, 4>>;

// Kharitonov's theorem: the whole interval family is robustly Hurwitz-stable iff all four
// Kharitonov polynomials are Hurwitz-stable. Decided EXACTLY over Q (is_hurwitz_stable on
// each rational-endpoint polynomial). Same well-formedness requirements as above.
[[nodiscard]] auto is_robustly_stable(std::span<const Rational> lower,
                                      std::span<const Rational> upper) -> Result<bool>;

// --- Lyapunov stability, state-space side (EXACT over Q) --------------------

// Whether a symmetric matrix P is positive definite, exact for entries of any size; the 0 x 0
// matrix is. domain_error for a matrix that is not symmetric. This is is_positive_definite of
// nimblecas.analysis.
[[nodiscard]] auto is_spd(const Matrix& p) -> Result<bool>;

// The unique solution P of the continuous Lyapunov equation Aᵀ P + P A = -I, obtained
// EXACTLY over Q by assembling the Kronecker-sum system (I ⊗ Aᵀ + Aᵀ ⊗ I) vec(P) = -vec(I)
// and solving it with exact rational elimination. Requires a square A; fails with
// domain_error when the Kronecker-sum operator is singular (some eigenvalue pair
// λ_i + λ_j = 0, e.g. a purely imaginary spectrum — which already means A is not
// asymptotically stable). This is lyapunov_solve(A, I) of nimblecas.analysis, with its limit:
// not_implemented above kMaxLyapunovSize rows.
[[nodiscard]] auto lyapunov_solve(const Matrix& a) -> Result<Matrix>;

// Lyapunov's theorem: A is asymptotically stable iff Aᵀ P + P A = -I has a positive-
// definite solution P. EXACT over Q; agrees with is_asymptotically_stable /
// is_stable_continuous (the tests cross-check this). A singular Kronecker-sum operator
// (no unique P) means A is not asymptotically stable, reported as false. This is
// is_stable_lyapunov of nimblecas.analysis, except that a 0 x 0 matrix is stable.
[[nodiscard]] auto is_lyapunov_stable(const Matrix& a) -> Result<bool>;

// --- Nyquist stability criterion (P exact; N and the trace NUMERICAL) -------

// The outcome of the Nyquist test applied to an open-loop transfer function L(s) = G·H.
struct NyquistResult {
    // N: clockwise encirclements of the -1 point by the Nyquist plot of L. NUMERICAL —
    // a winding number computed from the double-precision Nyquist trace.
    std::int64_t encirclements{0};
    // P: number of open-loop poles of L in the open right half-plane, counted from the
    // RATIONAL poles (see p_exact). This term is exact when the pole set is fully rational.
    std::int64_t open_loop_rhp_poles{0};
    // Z = N + P: the implied number of closed-loop poles in the right half-plane.
    std::int64_t closed_loop_rhp_poles{0};
    // The closed loop is stable iff Z == 0.
    bool closed_loop_stable{false};
    // Whether P (and hence Z) is exact: true when L has no irrational/complex poles that
    // poles() could not extract. When false, treat the P/Z counts as a rational-only lower
    // read and prefer an explicit RHP-pole count.
    bool p_exact{false};
};

// Apply the Nyquist criterion to the open-loop L over the supplied POSITIVE frequency grid
// (ascending; strictly positive). The encirclement count N is a NUMERICAL winding number of
// the full mirror-completed contour about -1; P is counted from L.poles() (exact for
// rational poles). Fails with domain_error on an empty grid or when L's poles cannot be
// obtained, and with undefined_value when a grid point is a pole of L or L is -1 there. NOTE: an open-loop integrator (pole at the origin) is not represented by a
// finite grid and is outside this numerical routine's scope.
[[nodiscard]] auto nyquist_criterion(const TransferFunction& open_loop,
                                     std::span<const double> omegas) -> Result<NyquistResult>;

// --- gain & phase margins (NUMERICAL) ---------------------------------------

// Classical stability margins read off the open-loop frequency response.
struct StabilityMargins {
    // Gain margin (linear) = 1/|L(iω_pc)| at the phase-crossover frequency, and in dB.
    double gain_margin{0.0};
    double gain_margin_db{0.0};
    // Phase-crossover frequency ω_pc (rad/s), where arg L = -180°.
    double phase_crossover{0.0};
    // Phase margin (degrees) = 180° + arg L(iω_gc) at the gain-crossover frequency.
    double phase_margin{0.0};
    // Gain-crossover frequency ω_gc (rad/s), where |L| = 1.
    double gain_crossover{0.0};
    // Whether a phase crossover / gain crossover was actually found on the supplied grid.
    bool has_gain_margin{false};
    bool has_phase_margin{false};
};

// Gain and phase margins of the open-loop L, found NUMERICALLY by locating the crossover
// frequencies on the (double-precision) Bode data over the supplied positive grid and
// linearly interpolating. The phase is unwrapped before locating the -180° crossing.
[[nodiscard]] auto stability_margins(const TransferFunction& open_loop,
                                     std::span<const double> omegas) -> StabilityMargins;

}  // namespace nimblecas
