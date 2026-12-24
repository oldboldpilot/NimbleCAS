// Small exact computations with rational numbers, their polynomials and matrices that many modules need.
// Every result is exact, or the error is overflow.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.rational_tools;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;

export namespace nimblecas {

// p(x)
[[nodiscard]] auto evaluate_at(const RationalPoly& p, const Rational& x) -> Result<Rational>;

// The sum of a range of Rational.
template <std::ranges::input_range R>
[[nodiscard]] auto rational_sum(R&& values) -> Result<Rational> {
    return try_fold(std::forward<R>(values), Rational{}, [](const Rational& sum, const Rational& v) { return sum.add(v); });
}

// The sum of the products of two ranges of Rational, as far as the shorter one goes.
template <std::ranges::input_range A, std::ranges::input_range B>
[[nodiscard]] auto rational_dot(A&& a, B&& b) -> Result<Rational> {
    return try_fold(std::views::zip(a, b), Rational{}, [](const Rational& sum, const auto& pair) { return sum + std::get<0>(pair).multiply(std::get<1>(pair)); });
}

// The sum of the squares of the differences of two ranges of Rational, as far as the shorter one goes. With
// std::views::repeat(c) as the second one it is the sum of the squares about c.
template <std::ranges::input_range A, std::ranges::input_range B>
[[nodiscard]] auto squared_distance(A&& a, B&& b) -> Result<Rational> {
    return try_fold(std::views::zip(a, b), Rational{}, [](const Rational& sum, const auto& pair) {
        return sum + std::get<0>(pair).subtract(std::get<1>(pair)).and_then([](const Rational& d) { return d.multiply(d); });
    });
}

// base^e by repeated squaring, for a T with a member multiply that returns a Result<T>; unit is base^0.
template <typename T>
[[nodiscard]] auto exact_power(const T& base, const T& unit, std::size_t e) -> Result<T> {
    struct State {
        T result;
        T square;
        std::size_t e;
    };
    const auto multiplied = [](bool wanted, T& by, const T& with) { return wanted ? by.multiply(with).transform(assign_to(by)) : Result<void>{}; };
    return try_while(State{unit, base, e}, [](const State& s) { return s.e > 0; }, [&](State s) {
        const bool odd = s.e % 2 != 0;
        s.e /= 2;
        return multiplied(odd, s.result, s.square).and_then([&] { return multiplied(s.e > 0, s.square, s.square); }).transform([&] { return std::move(s); });
    }).transform([](State s) { return std::move(s.result); });
}
[[nodiscard]] auto rational_power(const Rational& base, std::size_t e) -> Result<Rational>;

// The matrix with the entries f(i, j), which is a Rational or a Result<Rational>.
template <typename F>
[[nodiscard]] auto matrix_of(std::size_t rows, std::size_t cols, F f) -> Result<Matrix> {
    return try_transform(std::views::iota(0UZ, rows), [&](std::size_t i) {
        return try_transform(std::views::iota(0UZ, cols), [&](std::size_t j) -> Result<Rational> { return f(i, j); });
    }).and_then([](std::vector<std::vector<Rational>> grid) { return Matrix::from_rows(std::move(grid)); });
}

// Row i and column j of m. An index outside the matrix gives the empty vector (Rule 73: no out-of-range access).
[[nodiscard]] auto row_of(const Matrix& m, std::size_t i) -> std::vector<Rational>;
[[nodiscard]] auto column_of(const Matrix& m, std::size_t j) -> std::vector<Rational>;

// x with a x = b; domain_error when a is singular or b has another length.
[[nodiscard]] auto solve_vector(const Matrix& a, std::span<const Rational> b) -> Result<std::vector<Rational>>;

}  // namespace nimblecas
