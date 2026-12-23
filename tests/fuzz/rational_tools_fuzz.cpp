// Fuzz tests for nimblecas.rational_tools (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws compare with the definition written as a loop, and a solution is substituted back.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.matrix;
import nimblecas.ratpoly;
import nimblecas.rational_tools;

using namespace nimblecas;

namespace {

using Values = std::vector<Rational>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto sums(const Values& a, const Values& b) -> fuzz::Verdict {
    Result<Rational> sum = Rational{};
    Result<Rational> dot = Rational{};
    for (const Rational& x : a) {
        sum = sum + x;
    }
    for (std::size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        dot = dot + a.at(i).multiply(b.at(i));
    }
    const auto square_of_sum = rational_dot(a, a) + rational_dot(b, b) - (dot + dot);  // |a - b|^2 for the same length
    const auto distance = squared_distance(a, b);
    const bool same = a.size() != b.size() || !distance || !square_of_sum || *distance == *square_of_sum;
    return holds(same && rational_sum(a) == sum && rational_dot(a, b) == dot, "a sum differs from the loop");
}
auto evaluate_at_powers(const Values& c, const Rational& x) -> fuzz::Verdict {
    Result<Rational> want = Rational{};
    Rational power = Rational::from_int(1);
    for (std::size_t k = 0; k < c.size(); ++k) {
        const auto one = rational_power(x, k);
        if (!one || *one != power) {
            return one ? "a wrong power" : fuzz::skip();
        }
        want = want + c.at(k).multiply(power);
        power = power.multiply(x).value_or(Rational{});
    }
    const auto got = evaluate_at(RationalPoly::from_coeffs(c), x);
    return got && want ? holds(*got == *want, "p(x) differs from the sum of its terms") : fuzz::skip();
}
auto solve_vector_back(const Values& entries, const Values& b) -> fuzz::Verdict {
    const std::size_t n = b.size();
    return matrix_of(n, n, [&](std::size_t i, std::size_t j) { return entries.at(i * n + j); }).transform([&](const Matrix& a) {
        const auto x = solve_vector(a, b);
        if (!x) {
            return holds(x != std::unexpected(MathError::domain_error) || a.rank() < static_cast<std::int64_t>(n), "a regular matrix was refused");
        }
        for (std::size_t i = 0; i < n; ++i) {
            const auto row = row_of(a, i);
            const auto left = rational_dot(row, *x);
            if (row.at(0) != column_of(a, 0).at(i) || (left && *left != b.at(i))) {
                return fuzz::Verdict{"the solution does not solve the system"};
            }
        }
        return fuzz::pass();
    }).value_or(fuzz::Verdict{"no matrix"});
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::small_rationals(9);
    return fuzz::Suite("fuzz: nimblecas.rational_tools")
        .law("sums", sums, fuzz::vectors_of(fuzz::mixed(small, fuzz::rationals(), 0.1), 0, 9), fuzz::vectors_of(small, 0, 9))
        .law("evaluate_at_powers", evaluate_at_powers, fuzz::vectors_of(small, 0, 8), small)
        .law("solve_vector_back", solve_vector_back, fuzz::vectors_of(fuzz::small_rationals(3), 9, 9), fuzz::vectors_of(small, 1, 3))
        .excluded("rational_sum", "law sums")
        .excluded("rational_dot", "law sums")
        .excluded("squared_distance", "law sums")
        .excluded("rational_power", "law evaluate_at_powers")
        .excluded("exact_power", "through rational_power")
        .excluded("matrix_of", "law solve_vector_back")
        .excluded("row_of", "law solve_vector_back")
        .excluded("column_of", "law solve_vector_back")
        .run();
}
