// NimbleCAS exact polynomial interpolation over the rationals (ROADMAP 7).
// @author Olumuyiwa Oluwasanmi
//
// Given distinct nodes x_0,...,x_{n-1} in Q and values y_0,...,y_{n-1} in Q, there is
// a UNIQUE polynomial of degree <= n-1 through the points (x_i, y_i). This module
// builds that polynomial (and evaluates it) EXACTLY over Q — no floating point — via
// four classical, mathematically-equivalent constructions:
//
//   * Lagrange   — the basis L_i(x) = Π_{j!=i} (x - x_j)/(x_i - x_j), and the sum
//                  Σ y_i L_i(x). Direct, O(n^2) basis products.
//   * Newton     — divided differences and the nested Newton form, with cheap
//                  incremental addition of a new point.
//   * Barycentric— the barycentric weights w_i and the stable evaluation form
//                  (here computed exactly rather than for numerical stability).
//   * Neville    — evaluate the interpolant at a point without forming the polynomial.
//
// Because the same unique polynomial underlies all four, they agree exactly:
// lagrange_polynomial == newton_polynomial, and barycentric/Neville evaluations match
// the polynomial's value at every point.
//
// Hermite interpolation additionally matches first derivatives: given (x_i, y_i, y'_i)
// it returns the unique degree <= 2n-1 polynomial with p(x_i)=y_i and p'(x_i)=y'_i,
// via confluent (repeated-node) divided differences.
//
// Every operation is overflow-checked: an int64 boundary inside any Rational step
// propagates as MathError::overflow rather than wrapping (Rule 32). A size mismatch,
// an empty input, or a duplicated node is rejected with MathError::domain_error.
//
// HONESTY BOUNDARY. For rational data this interpolant is the EXACT unique polynomial —
// there is no approximation error to report. The Runge phenomenon and ill-conditioning
// are properties of the CHOICE OF NODES (equispaced high-degree nodes make the true
// interpolant oscillate wildly between them), NOT numerical errors introduced here: the
// coefficients returned are the mathematically exact ones. No floats are used anywhere
// on this path.

export module nimblecas.interpolation;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Lagrange interpolation.
// ---------------------------------------------------------------------------
// The i-th Lagrange basis polynomial L_i(x) = Π_{j!=i} (x - x_j)/(x_i - x_j): the
// unique degree <= n-1 polynomial with L_i(x_i) = 1 and L_i(x_j) = 0 for j != i.
// Fails with domain_error on an empty node set, an out-of-range index, or duplicate
// nodes (which would divide by zero).
[[nodiscard]] auto lagrange_basis(std::span<const Rational> nodes, std::size_t i)
    -> Result<RationalPoly>;

// All n Lagrange basis polynomials L_0,...,L_{n-1} for the given nodes.
[[nodiscard]] auto lagrange_basis_polynomials(std::span<const Rational> nodes)
    -> Result<std::vector<RationalPoly>>;

// The Lagrange interpolant Σ_i y_i L_i(x): the unique degree <= n-1 polynomial through
// the points. Fails with domain_error on a size mismatch, empty input, or duplicate
// nodes.
[[nodiscard]] auto lagrange_polynomial(std::span<const Rational> nodes,
                                       std::span<const Rational> values)
    -> Result<RationalPoly>;

// ---------------------------------------------------------------------------
// Newton divided differences.
// ---------------------------------------------------------------------------
// The Newton coefficients c_k = f[x_0,...,x_k] (the top diagonal of the divided-
// difference table), so the interpolant is c_0 + c_1(x-x_0) + c_2(x-x_0)(x-x_1) + ...
[[nodiscard]] auto divided_differences(std::span<const Rational> nodes,
                                       std::span<const Rational> values)
    -> Result<std::vector<Rational>>;

// The interpolant in Newton form (identical polynomial to lagrange_polynomial).
[[nodiscard]] auto newton_polynomial(std::span<const Rational> nodes,
                                     std::span<const Rational> values)
    -> Result<RationalPoly>;

// A Newton interpolant that supports cheap incremental point addition: adding one node
// costs O(current size) rather than rebuilding the whole table. Immutable/fluent —
// with_point returns a new interpolant rather than mutating in place (railway style).
class NewtonInterpolant {
public:
    NewtonInterpolant() = default;  // the empty interpolant (zero polynomial)

    // Build directly from a full point set (domain_error on mismatch / empty / dup).
    [[nodiscard]] static auto from_points(std::span<const Rational> nodes,
                                          std::span<const Rational> values)
        -> Result<NewtonInterpolant>;

    // Return a copy extended by one more point. The new Newton coefficient is computed
    // from the existing coefficients in O(size) exact rational steps. Fails with
    // domain_error if x duplicates an existing node, or overflow on an int64 boundary.
    [[nodiscard]] auto with_point(const Rational& x, const Rational& y) const
        -> Result<NewtonInterpolant>;

    [[nodiscard]] auto is_empty() const noexcept -> bool { return nodes_.empty(); }
    [[nodiscard]] auto size() const noexcept -> std::size_t { return nodes_.size(); }
    [[nodiscard]] auto nodes() const noexcept -> std::span<const Rational> { return nodes_; }
    // Newton divided-difference coefficients c_k = f[x_0,...,x_k].
    [[nodiscard]] auto coefficients() const noexcept -> std::span<const Rational> {
        return coeffs_;
    }

    // The interpolant as an explicit polynomial in Q[x].
    [[nodiscard]] auto polynomial() const -> Result<RationalPoly>;
    // Exact evaluation at a rational point via nested Newton (Horner) form.
    [[nodiscard]] auto evaluate(const Rational& x) const -> Result<Rational>;

private:
    std::vector<Rational> nodes_;   // x_0,...,x_{k-1}, all distinct
    std::vector<Rational> coeffs_;  // c_i = f[x_0,...,x_i]
};

// ---------------------------------------------------------------------------
// Barycentric form.
// ---------------------------------------------------------------------------
// The barycentric weights w_i = 1 / Π_{j!=i} (x_i - x_j).
[[nodiscard]] auto barycentric_weights(std::span<const Rational> nodes)
    -> Result<std::vector<Rational>>;

// Exact barycentric interpolant: precomputes the weights, then evaluates
// p(x) = [Σ_i w_i/(x-x_i) · y_i] / [Σ_i w_i/(x-x_i)] exactly, with the value returned
// directly when x coincides with a node.
class BarycentricInterpolant {
public:
    [[nodiscard]] static auto make(std::span<const Rational> nodes,
                                   std::span<const Rational> values)
        -> Result<BarycentricInterpolant>;

    [[nodiscard]] auto nodes() const noexcept -> std::span<const Rational> { return nodes_; }
    [[nodiscard]] auto values() const noexcept -> std::span<const Rational> { return values_; }
    [[nodiscard]] auto weights() const noexcept -> std::span<const Rational> { return weights_; }

    [[nodiscard]] auto evaluate(const Rational& x) const -> Result<Rational>;

private:
    BarycentricInterpolant() = default;
    std::vector<Rational> nodes_;
    std::vector<Rational> values_;
    std::vector<Rational> weights_;
};

// ---------------------------------------------------------------------------
// Neville's algorithm.
// ---------------------------------------------------------------------------
// Evaluate the interpolant at x by recombining the tableau of lower-order interpolants
// — the polynomial is never formed. Exact over Q; agrees with every other method.
[[nodiscard]] auto neville_evaluate(std::span<const Rational> nodes,
                                    std::span<const Rational> values, const Rational& x)
    -> Result<Rational>;

// ---------------------------------------------------------------------------
// Hermite interpolation (value + first derivative).
// ---------------------------------------------------------------------------
// The unique degree <= 2n-1 polynomial with p(x_i) = values[i] and p'(x_i) =
// derivatives[i] for every node, built from confluent divided differences (each node
// doubled). Fails with domain_error on a size mismatch, empty input, or duplicate node.
[[nodiscard]] auto hermite_polynomial(std::span<const Rational> nodes,
                                      std::span<const Rational> values,
                                      std::span<const Rational> derivatives)
    -> Result<RationalPoly>;

}  // namespace nimblecas
