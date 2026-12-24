// Fuzz tests for nimblecas.rational_tools (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws compare with the definition written as a loop, and a solution is substituted back.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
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
auto square_roots(const Rational& x) -> fuzz::Verdict {
    const auto root = exact_square_root(x);
    const auto of_square = x.multiply(x).transform([](const Rational& square) { return exact_square_root(square); });
    const bool squares = !root || root->multiply(*root) == x;
    return holds(squares && (!of_square || (*of_square && (*of_square == x || x.negate() == **of_square))), "not the root");
}
auto poles_back(const Values& c, const Rational& first, const Rational& second, const Rational& x) -> fuzz::Verdict {
    // c2 (x - first) (x - second)
    const auto factor = [&](const Rational& root) { return root.negate().transform([&](const Rational& back) { return RationalPoly::from_coeffs({back, Rational::from_int(1)}); }); };
    const auto quadratic = zip_results(factor(first), factor(second)).and_then(unpacked([&](const RationalPoly& p, const RationalPoly& q) { return p.multiply(q); }))
                               .and_then([&](const RationalPoly& p) { return p.multiply(RationalPoly::constant(c.at(2))); });
    const auto numerator = RationalPoly::from_coeffs({c.at(0), c.at(1)});
    const auto poles = quadratic.and_then([&](const RationalPoly& q) { return simple_poles(numerator, q); });
    if (!poles) {
        return holds(poles == std::unexpected(MathError::overflow) || first == second || c.at(2).is_zero(), "two rational poles were refused");
    }
    const auto term = [&](const RationalPole& pole) { return x.subtract(pole.at).and_then([&](const Rational& distance) { return pole.residue.divide(distance); }); };
    const auto sum = term(poles->front()) + term(poles->back());
    const auto want = evaluate_at(numerator, x) / quadratic.and_then([&](const RationalPoly& q) { return evaluate_at(q, x); });
    return sum && want ? holds(*sum == *want, "the terms do not add up") : fuzz::skip();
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
            const auto column = column_of(a, i);
            for (std::size_t j = 0; j < n; ++j) {
                if (row.at(j) != a.at(i, j) || column.at(j) != a.at(j, i)) {
                    return fuzz::Verdict{"a wrong entry"};
                }
            }
            const auto left = rational_dot(row, *x);
            if (left && *left != b.at(i)) {
                return fuzz::Verdict{"the solution does not solve the system"};
            }
        }
        if (!row_of(a, n).empty() || !column_of(a, n).empty()) {
            return fuzz::Verdict{"a row or a column outside"};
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
        .law("square_roots", square_roots, fuzz::mixed(fuzz::small_rationals(100), fuzz::rationals(), 0.3))
        .law("poles_back", poles_back, fuzz::vectors_of(small, 3, 3), small, small, small)
        .law("solve_vector_back", solve_vector_back, fuzz::vectors_of(fuzz::small_rationals(3), 9, 9), fuzz::vectors_of(small, 1, 3))
        .excluded("rational_sum", "law sums")
        .excluded("rational_dot", "law sums")
        .excluded("squared_distance", "law sums")
        .excluded("rational_power", "law evaluate_at_powers")
        .excluded("exact_square_root", "law square_roots")
        .excluded("simple_poles", "law poles_back")
        .excluded("exact_power", "through rational_power")
        .excluded("matrix_of", "law solve_vector_back")
        .excluded("sum_over_pairs", "law sums")
        .excluded("row_of", "law solve_vector_back")
        .excluded("column_of", "law solve_vector_back")
        .run();
}
