// NimbleCAS tensor calculus / differential geometry (ROADMAP 7, extends the
// vector-calculus of 7.19).
// @author Olumuyiwa Oluwasanmi
//
// This module lifts the flat, Cartesian vector operators of nimblecas.vectorcalc onto a
// Riemannian (or pseudo-Riemannian) manifold described by a symbolic metric tensor. The
// metric components are EXACT symbolic expressions (Expr) — e.g. the round 2-sphere metric
// is diag(a^2, a^2*sin(theta)^2) — so we deliberately do NOT reuse nimblecas.matrix (which is
// Rational-only). Everything is computed by composing the exact symbolic differentiation
// engine (nimblecas.diff) with automatic simplification (nimblecas.simplify); there is no
// floating point and no tolerance anywhere. Failure is reported only on the railway
// (Result<T> = std::expected<T, MathError>, Rule 32).
//
// What is computed (all indices are 0-based over the coordinate list):
//   * metric_determinant / inverse_metric  — a small SYMBOLIC determinant and inverse over
//     Expr by cofactor (Laplace) expansion, simplifying each entry. Bounded to dimension
//     n <= 5 (beyond that -> not_implemented); a metric whose determinant simplifies to the
//     exact constant 0 is singular and has no inverse (-> domain_error).
//   * christoffel                Gamma^k_{ij} = (1/2) g^{kl}(d_i g_{jl} + d_j g_{il} - d_l g_{ij}),
//                                a rank-3 array indexed [k][i][j].
//   * covariant_derivative_vector nabla_i v^k = d_i v^k + Gamma^k_{ij} v^j (contravariant field).
//   * riemann_tensor             R^rho_{sigma mu nu} = d_mu Gamma^rho_{nu sigma} - d_nu Gamma^rho_{mu sigma}
//                                + Gamma^rho_{mu lam}Gamma^lam_{nu sigma} - Gamma^rho_{nu lam}Gamma^lam_{mu sigma},
//                                indexed [rho][sigma][mu][nu].
//   * ricci_tensor  R_{mu nu} = R^rho_{mu rho nu};  scalar_curvature R = g^{mu nu} R_{mu nu};
//     einstein_tensor  G_{mu nu} = R_{mu nu} - (1/2) R g_{mu nu}.
//   * geodesic_coefficients      the Gamma^k_{ij} packaged for x''^k + Gamma^k_{ij} x'^i x'^j = 0.
//   * metric_gradient (raise the index of d_i f), covariant_divergence, and laplace_beltrami
//     (1/sqrt(g)) d_i(sqrt(g) g^{ij} d_j f) — the curvilinear generalisations of 7.19.
//
// HONESTY BOUNDARY. Index raising and sqrt(g) introduce roots and reciprocals; these are
// represented EXACTLY as Expr (power(g, 1/2), power(x, -1)) — never as decimals. Because the
// simplifier performs no trig identities and combines same-base powers only after their
// exponents become integral, a single simplify() pass can leave residual, un-fused factors
// such as r^2 * r^(-2) or (r^2)^(1/2) * (r^2)^(-1/2). We therefore drive simplify() to a
// bounded fixed point (simp_to_fixed_point) and, for the divergence-form operators, distribute
// the outer 1/sqrt(g) across the differentiated sum so the sqrt factors cancel structurally.
// This is still exact: every step is an identity. If a result cannot be reduced to a pretty
// closed form it is STILL returned as the exact (merely un-simplified) Expr — never fudged.

export module nimblecas.tensor;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

export namespace nimblecas {

using ExprVector = std::vector<Expr>;
using ExprMatrix = std::vector<std::vector<Expr>>;
using ExprRank3 = std::vector<ExprMatrix>;              // [i][j][k]
using ExprRank4 = std::vector<ExprRank3>;               // [i][j][k][l]

// A rank-2 covariant metric tensor g_{ij} over a named coordinate chart. The components are
// exact symbolic expressions; the tensor is assumed symmetric (g_{ij} = g_{ji}).
struct Metric {
    std::vector<std::string> coords;  // coordinate names x^0, x^1, ...
    ExprMatrix g;                     // g_{ij}, coords.size() x coords.size()

    [[nodiscard]] auto dim() const noexcept -> std::size_t { return coords.size(); }
};

// Validate squareness/size and build a Metric. Fails with domain_error on an empty chart or
// a non-square component matrix.
[[nodiscard]] auto make_metric(std::vector<std::string> coords, ExprMatrix g) -> Result<Metric>;

// det(g_{ij}) via exact symbolic cofactor expansion (n <= 5, else not_implemented).
[[nodiscard]] auto metric_determinant(const Metric& m) -> Result<Expr>;

// Exact symbolic determinant of ANY square ExprMatrix (not only a metric) by the same
// cofactor expansion; non-square is domain_error, n > max_cofactor_dim not_implemented.
[[nodiscard]] auto expr_determinant(const ExprMatrix& m) -> Result<Expr>;

// The inverse metric g^{ij} (n <= 5, else not_implemented; singular metric -> domain_error).
[[nodiscard]] auto inverse_metric(const Metric& m) -> Result<ExprMatrix>;

// Curvature of a metric whose determinant D is a sum of terms is computed over one common
// denominator: christoffel returns A / (2 D), riemann_tensor and ricci_tensor N / (4 D^2),
// scalar_curvature S / (4 D^3) and einstein_tensor E / (8 D^3), with A, N, S and E expanded and
// a zero numerator returned as 0. Such a determinant of more than kMaxDeterminantTerms terms is
// not_implemented.
inline constexpr std::size_t kMaxDeterminantTerms = 32;

// Christoffel symbols of the second kind, Gamma^k_{ij}, indexed [k][i][j].
[[nodiscard]] auto christoffel(const Metric& m) -> Result<ExprRank3>;

// Covariant derivative of a contravariant vector field v^k: result[i][k] = nabla_i v^k.
// Requires v.size() == dim().
[[nodiscard]] auto covariant_derivative_vector(const Metric& m, const ExprVector& v)
    -> Result<ExprMatrix>;

// Riemann curvature tensor R^rho_{sigma mu nu}, indexed [rho][sigma][mu][nu].
[[nodiscard]] auto riemann_tensor(const Metric& m) -> Result<ExprRank4>;

// Ricci tensor R_{mu nu} = R^rho_{mu rho nu}, indexed [mu][nu].
[[nodiscard]] auto ricci_tensor(const Metric& m) -> Result<ExprMatrix>;

// Ricci scalar R = g^{mu nu} R_{mu nu}.
[[nodiscard]] auto scalar_curvature(const Metric& m) -> Result<Expr>;

// Einstein tensor G_{mu nu} = R_{mu nu} - (1/2) R g_{mu nu}, indexed [mu][nu].
[[nodiscard]] auto einstein_tensor(const Metric& m) -> Result<ExprMatrix>;

// Geodesic coefficients: the Gamma^k_{ij} for x''^k + Gamma^k_{ij} x'^i x'^j = 0
// (identical data to christoffel(), named for the geodesic-equation use site).
[[nodiscard]] auto geodesic_coefficients(const Metric& m) -> Result<ExprRank3>;

// Raised-index gradient grad^i f = g^{ij} d_j f.
[[nodiscard]] auto metric_gradient(const Metric& m, const Expr& f) -> Result<ExprVector>;

// Covariant divergence of a contravariant field: div v = (1/sqrt(g)) d_i(sqrt(g) v^i).
// Requires field.size() == dim().
[[nodiscard]] auto covariant_divergence(const Metric& m, const ExprVector& field) -> Result<Expr>;

// Laplace-Beltrami operator: (1/sqrt(g)) d_i(sqrt(g) g^{ij} d_j f).
[[nodiscard]] auto laplace_beltrami(const Metric& m, const Expr& f) -> Result<Expr>;

}  // namespace nimblecas
