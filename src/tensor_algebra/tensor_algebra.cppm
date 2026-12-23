// NimbleCAS tensor analysis: tensor fields of any rank over symbolic components, and the
// zero test that its predicates rest on.
// @author Olumuyiwa Oluwasanmi
//
// Components are Expr in named coordinates; each index is upper or lower. The metric, the
// Christoffel symbols and the Riemann tensor are those of nimblecas.tensor. Indices are
// 0-based, components are flat with the LAST index varying fastest.
//
// Zero testing is undecidable in general, so every predicate answers Proof: `yes` is a proof,
// `no` is a certified nonzero value at a sample point, and `undecided` is neither.

export module nimblecas.tensor_algebra;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor;

export namespace nimblecas {

// --- Zero testing -----------------------------------------------------------

enum class Proof : std::uint8_t { yes, no, undecided };

[[nodiscard]] auto to_string_view(Proof p) -> std::string_view;

// A value with a bound on its error: the true value lies within value +- radius.
struct Enclosure {
    double value;
    double radius;
};

using Bindings = std::unordered_map<std::string, double>;

// e at a point, with a bound on the rounding error (assumes libm is within 1e-15 relative).
// domain_error outside the domain, or where the bound cannot separate the point from a pole or
// a branch point; not_implemented for a function without a bound (only + * ^ sin cos tan cot
// sec csc sinh cosh tanh sech exp log ln sqrt abs are covered).
[[nodiscard]] auto enclose(const Expr& e, const Bindings& bindings) -> Result<Enclosure>;

// An equal expression in a rational normal form over its symbols and function applications,
// reduced by sin^2 + cos^2 = 1, cosh^2 - sinh^2 = 1, sqrt(q)^2 = q and abs(q)^2 = q^2.
// Exponentials multiply, but are not related to the hyperbolic functions. Returns the input unchanged when the normal form is out
// of reach or not smaller, so it never loses a value. Common denominators are assumed nonzero.
[[nodiscard]] auto tidy(const Expr& e) -> Result<Expr>;

// Is e identically zero? yes: the normal form is 0, which proves e = 0 wherever e is defined,
// on every branch of its roots. no: e is certainly nonzero at one of a fixed set of sample
// points (free symbols, parameters included, take those values). Otherwise undecided.
// division_by_zero when a denominator of e is identically zero.
[[nodiscard]] auto prove_zero(const Expr& e) -> Result<Proof>;

// The same for all of them: no as soon as one is nonzero, yes only if each is proved zero.
[[nodiscard]] auto prove_all_zero(std::span<const Expr> es) -> Result<Proof>;

// Replaces symbols by expressions, all at once: {x -> y, y -> x} swaps them.
[[nodiscard]] auto substitute_symbols(const Expr& e,
                                      std::span<const std::pair<std::string, Expr>> values)
    -> Expr;

// --- Tensors ----------------------------------------------------------------

enum class Position : std::uint8_t { up, down };

inline constexpr std::size_t kMaxTensorRank = 6;
inline constexpr std::size_t kMaxTensorDimension = 8;
inline constexpr std::size_t kMaxTensorComponents = 4096;

class Tensor {
public:
    // domain_error: no coordinates, an empty or repeated name, or components.size() other than
    // dimension^rank. not_implemented: more than kMaxTensorRank indices,
    // kMaxTensorDimension coordinates or kMaxTensorComponents components.
    [[nodiscard]] static auto make(std::vector<std::string> coords, std::vector<Position> positions,
                                   std::vector<Expr> components) -> Result<Tensor>;
    [[nodiscard]] static auto zero(std::vector<std::string> coords, std::vector<Position> positions)
        -> Result<Tensor>;

    [[nodiscard]] auto rank() const noexcept -> std::size_t { return positions_.size(); }
    [[nodiscard]] auto dimension() const noexcept -> std::size_t { return coords_.size(); }
    [[nodiscard]] auto coords() const noexcept -> const std::vector<std::string>& {
        return coords_;
    }
    [[nodiscard]] auto positions() const noexcept -> const std::vector<Position>& {
        return positions_;
    }
    [[nodiscard]] auto components() const noexcept -> const std::vector<Expr>& {
        return components_;
    }
    // domain_error for the wrong number of indices or one out of range.
    [[nodiscard]] auto at(std::span<const std::size_t> indices) const -> Result<Expr>;

private:
    Tensor(std::vector<std::string> coords, std::vector<Position> positions,
           std::vector<Expr> components)
        : coords_(std::move(coords)),
          positions_(std::move(positions)),
          components_(std::move(components)) {}

    std::vector<std::string> coords_;
    std::vector<Position> positions_;
    std::vector<Expr> components_;
};

// --- Algebra. Operands must share coordinates and, for sums, index positions (domain_error).
// Results are passed through tidy(). ------------------------------------------

[[nodiscard]] auto add(const Tensor& a, const Tensor& b) -> Result<Tensor>;
[[nodiscard]] auto subtract(const Tensor& a, const Tensor& b) -> Result<Tensor>;
[[nodiscard]] auto scale(const Tensor& t, const Expr& factor) -> Result<Tensor>;
// Indices of a, then those of b.
[[nodiscard]] auto outer(const Tensor& a, const Tensor& b) -> Result<Tensor>;
// Sums over indices i and j, which must be distinct, one upper and one lower (domain_error).
[[nodiscard]] auto contract(const Tensor& t, std::size_t i, std::size_t j) -> Result<Tensor>;
// Raises the lower index i, or lowers the upper one, in place. domain_error for an index in the
// wrong position, other coordinates, or a metric that is singular or not symmetric as written.
[[nodiscard]] auto raise_index(const Tensor& t, const Metric& m, std::size_t i) -> Result<Tensor>;
[[nodiscard]] auto lower_index(const Tensor& t, const Metric& m, std::size_t i) -> Result<Tensor>;
// The average over all permutations of the chosen indices, signed for antisymmetrize. The
// indices must be distinct and in the same position (domain_error).
[[nodiscard]] auto symmetrize(const Tensor& t, std::span<const std::size_t> indices)
    -> Result<Tensor>;
[[nodiscard]] auto antisymmetrize(const Tensor& t, std::span<const std::size_t> indices)
    -> Result<Tensor>;

// --- Particular tensors ------------------------------------------------------

[[nodiscard]] auto metric_tensor(const Metric& m) -> Result<Tensor>;          // g_ab
[[nodiscard]] auto inverse_metric_tensor(const Metric& m) -> Result<Tensor>;  // g^ab
[[nodiscard]] auto kronecker_delta(std::vector<std::string> coords) -> Result<Tensor>;  // d^a_b
// The permutation symbol (+1, -1, 0) with all indices in `position`; not a tensor.
[[nodiscard]] auto levi_civita_symbol(std::vector<std::string> coords, Position position)
    -> Result<Tensor>;

enum class DeterminantSign : std::uint8_t { positive, negative };

// The volume form: sqrt(|det g|) symbol with lower indices, sign(det g) / sqrt(|det g|) symbol
// with upper ones. The caller states the sign of det g (negative for one time direction).
[[nodiscard]] auto levi_civita_tensor(const Metric& m, Position position, DeterminantSign sign)
    -> Result<Tensor>;

// --- Curvature. Riemann, Ricci and the scalar follow nimblecas.tensor. --------

// Gamma^a_bc as an array of positions (up, down, down). It is not a tensor.
[[nodiscard]] auto christoffel_symbols(const Metric& m) -> Result<Tensor>;
[[nodiscard]] auto riemann_curvature(const Metric& m) -> Result<Tensor>;  // R_abcd
[[nodiscard]] auto ricci_curvature(const Metric& m) -> Result<Tensor>;    // R_ab
// C_abcd. domain_error below dimension 3.
[[nodiscard]] auto weyl_tensor(const Metric& m) -> Result<Tensor>;
[[nodiscard]] auto kretschmann_scalar(const Metric& m) -> Result<Expr>;  // R_abcd R^abcd

// --- Derivatives -------------------------------------------------------------

// nabla_c T: the new lower index comes first.
[[nodiscard]] auto covariant_derivative(const Tensor& t, const Metric& m) -> Result<Tensor>;
// L_X T for a contravariant field X with one component for each coordinate.
[[nodiscard]] auto lie_derivative(const Tensor& t, std::span<const Expr> field) -> Result<Tensor>;
// (L_X g)_ab = nabla_a X_b + nabla_b X_a.
[[nodiscard]] auto killing_residual(const Metric& m, std::span<const Expr> field) -> Result<Tensor>;
[[nodiscard]] auto is_killing_field(const Metric& m, std::span<const Expr> field) -> Result<Proof>;

// A curve x(t) with a vector V(t) along it; V may hold unknown functions such as V0(t).
struct TransportPath {
    std::string parameter;
    std::vector<Expr> point;   // x^a(t)
    std::vector<Expr> vector;  // V^a(t)
};

// dV^a/dt + Gamma^a_bc(x(t)) dx^b/dt V^c, which vanish for parallel transport. domain_error
// also when the parameter is already a constant of the metric.
[[nodiscard]] auto parallel_transport(const Metric& m, const TransportPath& path)
    -> Result<std::vector<Expr>>;

// --- Change of coordinates ---------------------------------------------------

struct CoordinateMap {
    std::vector<std::string> coords;  // the new coordinates y
    std::vector<Expr> old_in_new;     // x^i as functions of y
};

// The components in the new coordinates, by the Jacobian dx/dy and its inverse. domain_error
// when the sizes differ, a new name is repeated or is already a constant of the tensor, or the
// Jacobian determinant is proved zero.
[[nodiscard]] auto change_coordinates(const Tensor& t, const CoordinateMap& map) -> Result<Tensor>;
[[nodiscard]] auto change_coordinates(const Metric& m, const CoordinateMap& map) -> Result<Metric>;

}  // namespace nimblecas
