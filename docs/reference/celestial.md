# `nimblecas.celestial` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/celestial/celestial.cppm` · Tests: `tests/celestial_tests.cpp`

Symbolic celestial mechanics and astrodynamics. The module **composes** the engine
rather than reimplementing it:

| Needs | Comes from |
| :--- | :--- |
| truncated exact series (Bessel, β, Stumpff) | [`powerseries`](powerseries.md) |
| identities with square roots, `sin² + cos² = 1` | [`expand::is_zero_modulo`](expand.md#expansion-modulo-quadratic-relations) |
| Kepler `H`, `L`, LRL vector, Poisson brackets, Hamilton's equations | [`mechanics`](mechanics.md#brackets-modulo-radicals-and-the-kepler-problem) |
| gradients, Hessians, Jacobians, total derivatives | [`vectorcalc`](vectorcalc.md) |
| symbolic determinants | [`tensor::expr_determinant`](tensor.md) |
| Taylor coefficients | [`series`](series.md) |
| exact real roots | [`roots`](roots.md#real-root-isolation-sturm) (Sturm over `BigRational`) |
| irreducibility proofs | [`algnum::NumberField::create`](algnum.md) (via `factor_over_Q_int64`) |
| stability verdicts | [`dynamics::classify_even_spectrum`](dynamics.md#spectral-stability-of-conservative-linearisations) |
| `exp(A t)` cross-check | [`matexp::matrix_exp_taylor`](matexp.md) |
| C++ / LaTeX output | [`latex::to_cpp`, `latex::to_latex`](latex.md) |

Everything is in `namespace nimblecas::celestial`.

## Honesty boundary

Every result is one of three kinds, and each entry below says which:

- **Exact closed form** — an `Expr` equal to the quantity.
- **Exact per term, truncated overall** — every retained coefficient is an exact
  rational; the omitted tail is stated.
- **Exact algebraic number** — a polynomial over Q (proven irreducible by `algnum`
  when `irreducible == true`) plus an isolating interval with rational endpoints. Never
  a decimal.

A `bool` verification result (`verify_*`, `*_conserved`) is a **symbolic proof** when
`true`: the identity was reduced to zero in the ring
`Q[symbols][s_i]/(s_i² − R_i)` after clearing denominators (each assumed nonzero),
with every `sin θ`, `cos θ` adjoined as `s² = 1 − c²` and every square root as `r² = R`.
Floating point appears only in functions that say **NUMERIC**.

## 1. Kepler problem (in `mechanics`)

`kepler_system`, `kepler_algebra` and `kepler_symmetry` live in
[`mechanics`](mechanics.md#brackets-modulo-radicals-and-the-kepler-problem): `{L_i,H} =
{A_i,H} = 0`, `{L_i,L_j} = ε L_k`, `{L_i,A_j} = ε A_k`, `{A_i,A_j} = −2H ε L_k`, `L·A = 0`,
each proven; so(4) for E < 0, so(3,1) for E > 0, e(3) at E = 0.
*Pairs with:* hol-celestial-mechanics items 1 and 9.

## 2. Kepler-equation series — exact per term, truncated

```cpp declaration
enum class Harmonic : std::uint8_t { sine, cosine };
struct FourierTerm { std::size_t power, harmonic; Rational coefficient; };
class EccentricitySeries { kind(), order(), terms(), coefficient(p, k), to_expr(e, M), evaluate(e, M) };

auto bessel_j_series(std::int64_t n, std::int64_t s, std::size_t order) -> Result<PowerSeries>;
auto eccentric_anomaly_series(std::size_t order) -> Result<EccentricitySeries>;   // E − M
auto equation_of_centre_series(std::size_t order) -> Result<EccentricitySeries>;  // ν − M
auto radius_series(std::size_t order) -> Result<EccentricitySeries>;              // r/a
auto inverse_radius_series(std::size_t order) -> Result<EccentricitySeries>;      // a/r
auto eccentric_anomaly_remainder_bound(std::size_t order, double e) -> Result<double>;
```

| Series | Formula |
| :--- | :--- |
| `E − M` | `Σ_s (2/s) J_s(s e) sin sM` (Lagrange inversion) |
| `ν − M` | `2 Σ_s (1/s)[J_s(se) + Σ_p β^p (J_{s−p}(se) + J_{s+p}(se))] sin sM`, `β = (1 − √(1−e²))/e` as an exact `PowerSeries` |
| `r/a` | `1 + e²/2 − 2 Σ_s (1/s²) e d/de[J_s(se)] cos sM` |
| `a/r` | `1 + 2 Σ_s J_s(se) cos sM` |

`J_n(x) = Σ_m (−1)^m (x/2)^{n+2m}/(m!(n+m)!)` (and `J_{−n} = (−1)^n J_n`) is expanded
exactly in `e`. Every coefficient through `e^order` is an exact rational
(`E − M = e sin M + e²/2 sin 2M + e³/8 (3 sin 3M − sin M) + …`,
`ν − M = 2e sin M + 5/4 e² sin 2M + e³(13/12 sin 3M − 1/4 sin M) + …`); the dropped tail is
`O(e^{order+1})`. The e-power series converge uniformly in M exactly for e below the
**Laplace limit 0.6627434193…** (root of `x exp(√(1+x²)) = 1 + √(1+x²)`). Series above order 1000 return `not_implemented`; the coefficients reach `int64` limits before that.

`eccentric_anomaly_remainder_bound` is **NUMERIC**: it evaluates in `double` the exact bound
`Σ_{s≤N} (2/s) T_s + (2/(N+1)) q^{N+1}/(1−q)`, `q = e exp(√(1−e²))/(1+√(1−e²))`, where
`T_s` is the first omitted term of `J_s(se)` (an alternating tail — its decreasing-terms
premise is checked, `not_implemented` if it fails) and `|J_s(se)| ≤ q^s` (Kapteyn) bounds
the omitted harmonics. Valid for `0 ≤ e < 1` (`domain_error` otherwise); past the Laplace
limit it stays true but grows with N. Int64 rational coefficients surface
`MathError::overflow` at high orders rather than wrap. `not_implemented` for order above 1000000.

## 3. f and g series; Stumpff functions

```cpp declaration
struct FGSeries { std::size_t order; std::vector<Expr> F, G; auto f(t), g(t) -> Result<Expr>; };
auto fg_series(std::size_t order) -> Result<FGSeries>;
auto stumpff_series(std::size_t k, std::size_t order) -> Result<PowerSeries>;   // c_k(z)
enum class StumpffBranch : std::uint8_t { elliptic, hyperbolic };
auto stumpff_c(const Expr& z, StumpffBranch) -> Expr;
auto stumpff_s(const Expr& z, StumpffBranch) -> Expr;
```

`F_n, G_n` are **exact** polynomials in `u = μ/r0³`, `p = (r0·v0)/r0²`,
`q = v0²/r0² − u`, from `F_{n+1} = D F_n − u G_n`, `G_{n+1} = F_n + D G_n` with the
derivation `Du = −3up`, `Dp = q − 2p²`, `Dq = −p(u + 2q)` (via
`vectorcalc::directional_derivative`). `f = Σ F_n tⁿ/n!` is **truncated** after `t^order`
(`f = 1 − u t²/2 + u p t³/2 + u(u − 15p² + 3q) t⁴/24 + …`, `g = t − u t³/6 + u p t⁴/4 + …`). `fg_series` returns `not_implemented` for order above 1000.
`c_k(z) = Σ_j (−z)^j/(2j+k)!` is exact per term; `C = c₂`, `S = c₃`. The closed forms
(`C = (1 − cos√z)/z`, `S = (√z − sin√z)/z^{3/2}`; hyperbolic with `cosh`, `sinh` of
`√(−z)`) are **exact**; the tests check `c_k = 1/k! − z c_{k+2}` exactly and the closed
forms against the series numerically. `stumpff_series` returns `not_implemented` for order above 1000 and `overflow` for `k > 20`.

## 4. Elements ↔ state — exact

```cpp declaration
struct OrbitalElements { Expr p, e, i, raan, argp, nu; };
struct StateVector { ExprVector r, v; };
auto perifocal_to_inertial(raan, i, argp) -> ExprMatrix;   // R3(−Ω) R1(−i) R3(−ω)
auto elements_to_state(const OrbitalElements&, const Expr& mu) -> Result<StateVector>;
struct ElementsRoundTrip { bool rotation_orthogonal, radius, angular_momentum,
                           eccentricity_vector, energy; };
auto verify_elements_round_trip() -> Result<ElementsRoundTrip>;
```

`r = R (p/(1 + e cos ν))(cos ν, sin ν, 0)`, `v = R √(μ/p)(−sin ν, e + cos ν, 0)`.
`verify_elements_round_trip` **proves** `RᵀR = I`, `r·r = (p/(1+e cos ν))²`,
`r × v = √(μp) R e_z`, `(v × h)/μ − r/|r| = e R e_x` and
`v²/2 − μ/|r| = −μ(1−e²)/(2p)`: exactly the invariants from which the inverse map reads
the elements back (`p = |h|²/μ`, `e = |e_vec|`, `cos i = h_z/|h|`). **Not done
symbolically:** the final angle extraction (Ω, ω, ν via `atan2`), which is
branch-dependent.

## 5. Circular restricted three-body problem

```cpp declaration
auto cr3bp_potential(mu) -> Expr;      auto cr3bp_jacobi(mu) -> Expr;
auto cr3bp_vector_field(mu) -> Result<ExprVector>;
auto cr3bp_jacobi_conserved(mu) -> Result<bool>;
auto cr3bp_triangular_points(mu) -> TriangularPoints;      // (1/2 − μ, ±√3/2, 0)
auto cr3bp_verify_triangular(mu) -> Result<bool>;
auto cr3bp_collinear_polynomial(const Rational& mu, CollinearPoint) -> Result<RationalPoly>;
auto cr3bp_collinear_point(const Rational& mu, CollinearPoint, const BigRational& width) -> Result<RealAlgebraic>;
auto cr3bp_l4_linearisation(mu) -> Result<ExprMatrix>;
auto cr3bp_l4_characteristic_polynomial(mu, lambda) -> Result<Expr>;
auto cr3bp_routh_discriminant(mu) -> Result<Expr>;
auto routh_critical_mass_ratio(const BigRational& width) -> Result<RealAlgebraic>;
auto cr3bp_l4_stability(const Rational& mu) -> Result<EvenSpectrum>;
```

Rotating frame, unit separation, primaries `1 − μ` at `(−μ, 0, 0)` and `μ` at `(1 − μ, 0, 0)`.

- `Ω = (x²+y²)/2 + (1−μ)/r₁ + μ/r₂`, `C = 2Ω − |v|²`: **exact**; `dC/dt = 0` is **proven**
  with `r₁`, `r₂` adjoined.
- L4/L5 are **exact** for symbolic μ; `∇Ω = 0` there is **proven** (`√3` adjoined,
  `r₁ = r₂ = 1` reduced).
- L1–L3: for **rational** `0 < μ ≤ 1/2` the collinear quintic
  `x(x+μ)²(x−1+μ)² − σ₁(1−μ)(x−1+μ)² − σ₂μ(x+μ)²` (signs fixed by the region) is exact; the
  point is an **exact algebraic number** (factor through `factor_over_Q_int64`, irreducibility by
  `algnum`, Sturm isolation in the region, refined to the requested width). Not provided:
  the Hill series in `μ^{1/3}` for symbolic μ.
- The L4 characteristic polynomial is **derived** (`det(λI − A)` by `tensor`, reduced with
  `√3² = 3`): `λ⁴ + λ² + 27μ(1−μ)/4`. Its `q(s)` discriminant is `1 − 27μ(1−μ)` — **Routh's
  condition** `27μ(1−μ) < 1` exactly — and the critical `μ_R = (1 − √(23/27))/2 =
  0.0385208965…` is the algebraic root of `27μ² − 27μ + 1` in `(0, 1/2]`.
  `cr3bp_l4_stability` gives the exact spectral verdict for a rational μ through
  [`dynamics`](dynamics.md#spectral-stability-of-conservative-linearisations).

## 6. Perturbations

```cpp declaration
auto mean_over_angle(const Expr& u, const Expr& theta) -> Result<Expr>;
auto j2_averaged_disturbing_function() -> Result<Expr>;
struct ElementRates { Expr a, e, i, raan, argp, M; };
auto lagrange_planetary_equations(const Expr& R) -> Result<ElementRates>;
struct DelaunayActions { Expr L, G, H; };
auto delaunay_actions() -> DelaunayActions;
auto delaunay_j2_hamiltonian() -> Expr;  auto delaunay_coordinates() -> Coordinates;
```

- `mean_over_angle` is the **exact** mean over a period of a polynomial in `cos θ`, `sin θ`
  (`⟨cos^k⟩ = C(k,k/2)/2^k`); θ anywhere else is `not_implemented`.
- `<R_J2> = μ J2 Re² (1/2 − 3/4 sin² i) / (a³ (1−e²)^{3/2})` is **derived** by averaging
  `R = (μ J2 Re²/r³)(1/2 − 3/2 sin² i sin²(ω+ν))` over M with `dM = (r/a)²(1−e²)^{−1/2} dν`
  (first order in J2; the averaging is exact).
- `lagrange_planetary_equations` is **exact** symbolic differentiation with
  `n = μ^{1/2} a^{−3/2}`. Applied to `<R_J2>` the tests **prove**
  `Ω̇ = −3/2 n J2 (Re/p)² cos i`, `ω̇ = 3/4 n J2 (Re/p)² (5cos² i − 1)`,
  `Ṁ = n + 3/4 n J2 (Re/p)² √(1−e²)(3cos² i − 1)`, `ȧ = ė = i̇ = 0`.
- Delaunay: `L = √(μa)`, `G = L√(1−e²)`, `H = G cos i`, and the averaged Hamiltonian
  `K = −μ²/(2L²) − μ⁴ J2 Re² (3H²/G² − 1)/(4L³G³)`. **Honesty:** these actions are stated
  as definitions — `mechanics::action_integral` returns the radial integrand but not its
  contour integral — and are checked instead: Hamilton's equations
  (`mechanics::hamilton_equations`) give `ḣ = −3/2 μ⁴J2Re² H/(L³G⁵)`, which the tests prove
  equal to the Lagrange `Ω̇`, and `l̇ = μ²/L³ = n`.

## 7. Clohessy–Wiltshire relative motion — exact

```cpp declaration
auto clohessy_wiltshire_matrix(const Expr& n) -> ExprMatrix;          // 6×6
auto clohessy_wiltshire_stm(const Expr& n, const Expr& t) -> ExprMatrix;
struct CWVerification { bool satisfies_ode, identity_at_zero, matches_matexp; };
auto verify_clohessy_wiltshire(const Rational& n, const Rational& tau, std::int64_t terms) -> Result<CWVerification>;
auto cw_along_track_drift(const Expr& n) -> Result<Expr>;
```

State `(x radial, y along-track, z cross-track, ẋ, ẏ, ż)`;
`ẍ = 3n²x + 2nẏ`, `ÿ = −2nẋ`, `z̈ = −n²z`. The closed-form `Φ(t)` is **proven** to satisfy
`Φ' = AΦ` and `Φ(0) = I`; for rational `n`, `τ` the exact Taylor polynomial of `Φ` at `τ`
equals `matexp::matrix_exp_taylor(Aτ, terms)` entry for entry (exact rationals). The
secular along-track rate is `−6n x₀ − 3ẏ₀` (extracted exactly, after checking the periodic
part has t-free coefficients): **no drift iff `ẏ₀ = −2n x₀`**.

## 8. Manoeuvres

```cpp declaration
auto hohmann_delta_v(R), bielliptic_delta_v(R, Rb), biparabolic_delta_v(R) -> Expr;   // / sqrt(mu/r1)
auto plane_change_delta_v(v, di) -> Expr;            // 2 v sin(di/2)
auto tsiolkovsky_delta_v(ve, m0, mf) -> Expr;        // ve ln(m0/mf)
struct Crossover { RealAlgebraic value; RationalPoly norm; bool divides_norm; };
auto hohmann_biparabolic_crossover(const BigRational& width) -> Result<Crossover>;
auto hohmann_bielliptic_crossover(const BigRational& width) -> Result<Crossover>;
```

The Δv formulas are **exact** closed forms. The crossover ratios are **exact algebraic
numbers**, with the defining polynomial **derived**: the condition (`Δv_H = Δv_biparabolic`,
resp. `dΔv_H/dR = 0`) is rewritten with `√R`, `√(1+R)`, `√2` adjoined, its denominators
cleared, and multiplied by its 8 sign conjugates — a radical-free polynomial (`norm`) in R.
The textbook polynomial is checked to **divide** it exactly and proven irreducible:

| Ratio | Minimal polynomial | Interval |
| :--- | :--- | :--- |
| 11.9387654726… | `R⁶ − 14R⁵ + 23R⁴ + 20R³ − 9R² − 6R + 1` = `(R³ − 7R² + 3R − 1)² − 32(R² − R)²`, the norm of `R³ − (7+4√2)R² + (3+4√2)R − 1` | `(11, 12]` |
| 15.5817187387… | `R³ − 15R² − 9R − 1` | `(15, 16]` |

**Which root is the crossover** is fixed by Sturm (the norm has exactly one root in the
interval) together with the condition's sign change at the interval's integer endpoints —
that sign test is **NUMERIC** (double, with a margin many orders above rounding).

## 9. Attitude — torque-free rigid body

```cpp declaration
auto euler_rates(I1, I2, I3) -> ExprVector;
auto rigid_body_energy(I1, I2, I3) -> Expr;  auto rigid_body_momentum_squared(I1, I2, I3) -> Expr;
auto rigid_body_integrals_conserved() -> Result<bool>;
auto spin_linearisation(std::size_t axis) -> Result<ExprMatrix>;
auto spin_characteristic_polynomial(std::size_t axis, lambda) -> Result<Expr>;
auto spin_stability(axis, I1, I2, I3, omega) -> Result<EvenSpectrum>;
```

`T` and `|L|²` are **proven** conserved along Euler's equations. About steady spin Ω on
axis k the transverse linearisation (`vectorcalc::jacobian`) has characteristic polynomial
`λ² + (I_k − I_j)(I_k − I_l)Ω²/(I_j I_l)` (**exact**): stable about the largest and smallest
moments, unstable about the intermediate one — the exact verdict for rational moments
comes from `dynamics::classify_hamiltonian_linearisation`.

## 10. Export

```cpp declaration
struct NamedFormula { std::string name; std::vector<std::string> params; Expr value; std::string note; };
auto reference_formulas() -> Result<std::vector<NamedFormula>>;
auto export_cpp(std::span<const NamedFormula>) -> Result<std::string>;
auto export_latex(std::span<const NamedFormula>) -> std::string;
```

`reference_formulas` collects 13 closed forms (Δv formulas, Stumpff C/S, the Jacobi integral,
the three J2 secular rates, `E − M` and `ν − M` through `e⁴`), each with its honesty note.
`export_cpp` emits `inline auto name(double …) -> double { return …; }` per formula via
[`latex::to_cpp`](latex.md#c-export--to_cpp) (the generated code evaluates in `double`);
`export_latex` emits `name(params) = …` via `to_latex`.

## Error model

| Condition | Error |
| :--- | :--- |
| `e ≥ 1` or `e < 0` for the remainder bound; `μ` outside `(0, 1/2]`; axis > 2; `n = 0` | `domain_error` |
| `bessel_j_series`, `eccentric_anomaly_series`, `equation_of_centre_series`, `radius_series`, `inverse_radius_series`, `fg_series`, `stumpff_series` with order > 1000; `eccentric_anomaly_remainder_bound` with order > 1000000 | `not_implemented` |
| `stumpff_series` with `k > 20` | `overflow` |
| an identity or average the normal form cannot decide; a failed alternating-tail premise | `not_implemented` |
| int64 rational coefficient growth (high series orders) | `overflow` |
| a crossover whose root is not unique in its interval | `domain_error` |

## Cross-repository contract

sensen has no live call path into NimbleCAS today: its only NimbleCAS code is
`src/logic.cppm`, a documented vendored copy of `nimblecas.logic` (renamed `sensen.logic`).
Nothing from this module is vendored into sensen; the hand-off for numeric reference values
is the C++ text produced by `export_cpp` (and the LaTeX from `export_latex`), which a
numerics lane generates and cites.

## See also

[`mechanics`](mechanics.md) · [`dynamics`](dynamics.md) · [`expand`](expand.md) ·
[`roots`](roots.md) · [`powerseries`](powerseries.md) · [`latex`](latex.md) ·
[`matexp`](matexp.md) · [`tensor`](tensor.md)
