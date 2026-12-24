// The implementation of nimblecas.rational_tools.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rational_tools;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;

namespace nimblecas {
namespace {

[[nodiscard]] auto exact_square_root(std::int64_t n) -> std::optional<std::int64_t> {
    // The double is at most one away from the root, and the squares fit in 64 bits without a sign.
    const auto near = static_cast<std::int64_t>(std::llround(std::sqrt(static_cast<double>(n))));
    const auto candidates = std::views::iota(std::max(near - 1, std::int64_t{0}), near + 2);
    const auto root = std::ranges::find_if(candidates, [n](std::int64_t c) { return static_cast<std::uint64_t>(c) * static_cast<std::uint64_t>(c) == static_cast<std::uint64_t>(n); });
    return root == candidates.end() ? std::nullopt : std::optional{*root};
}

}  // namespace

auto evaluate_at(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, Rational{}, [&](const Rational& sum, const Rational& c) { return sum.multiply(x) + c; });
}

auto rational_power(const Rational& base, std::size_t e) -> Result<Rational> { return exact_power(base, Rational::from_int(1), e); }

auto exact_square_root(const Rational& r) -> std::optional<Rational> {
    if (r.numerator() < 0) {
        return std::nullopt;
    }
    const auto above = exact_square_root(r.numerator());
    const auto below = exact_square_root(r.denominator());
    return above && below ? Rational::make(*above, *below).transform([](const Rational& root) { return std::optional{root}; }).value_or(std::nullopt) : std::nullopt;
}

auto simple_poles(const RationalPoly& numerator, const RationalPoly& quadratic) -> Result<std::array<RationalPole, 2>> {
    using Poles = std::array<RationalPole, 2>;
    if (numerator.degree() > 1 || quadratic.degree() != 2) {
        return make_error<Poles>(MathError::domain_error);
    }
    // a ((x + half)^2 - square)
    const Rational a = quadratic.coefficient(2);
    const auto half = quadratic.coefficient(1).divide(a) / Rational::from_int(2);
    const auto square = half * half - quadratic.coefficient(0).divide(a);
    return zip_results(half, square).and_then(unpacked([&](const Rational& shift, const Rational& distance) {
        const auto root = exact_square_root(distance);
        if (!root || root->is_zero()) {
            return make_error<Poles>(MathError::not_implemented);
        }
        // `side` is the root or its negative, half of the way from the other pole to this one.
        const auto pole = [&](const Rational& side) {
            return side.subtract(shift).and_then([&](const Rational& at) {
                return (evaluate_at(numerator, at) / (side.add(side) * a)).transform([&](const Rational& residue) { return RationalPole{.at = at, .residue = residue}; });
            });
        };
        return zip_results(pole(*root), root->negate().and_then(pole)).transform(unpacked([](const RationalPole& first, const RationalPole& second) { return Poles{first, second}; }));
    }));
}

auto row_of(const Matrix& m, std::size_t i) -> std::vector<Rational> {
    return std::views::iota(0UZ, i < m.rows() ? m.cols() : 0) | std::views::transform([&](std::size_t j) { return m.at(i, j); }) | std::ranges::to<std::vector>();
}
auto column_of(const Matrix& m, std::size_t j) -> std::vector<Rational> {
    return std::views::iota(0UZ, j < m.cols() ? m.rows() : 0) | std::views::transform([&](std::size_t i) { return m.at(i, j); }) | std::ranges::to<std::vector>();
}

auto solve_vector(const Matrix& a, std::span<const Rational> b) -> Result<std::vector<Rational>> {
    return matrix_of(b.size(), 1, [&](std::size_t i, std::size_t) { return b[i]; })
        .and_then([&](const Matrix& column) { return a.solve(column); })
        .transform([](const Matrix& x) { return x.cols() == 0 ? std::vector<Rational>{} : column_of(x, 0); });
}

}  // namespace nimblecas
