// The implementation of nimblecas.rational_tools.
// @author Olumuyiwa Oluwasanmi

module nimblecas.rational_tools;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;

namespace nimblecas {

auto evaluate_at(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, Rational{}, [&](const Rational& sum, const Rational& c) { return sum.multiply(x) + c; });
}

auto rational_power(const Rational& base, std::size_t e) -> Result<Rational> { return exact_power(base, Rational::from_int(1), e); }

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
