// Fuzz tests for nimblecas.wide_dense.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.wide_dense;
import nimblecas.widefloat;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using RV = std::vector<double>;

auto drawn(fuzz::Source& s, std::size_t rows, std::size_t cols) -> WideRows {
    WideRows out = wide_zeros(rows, cols);
    std::ranges::for_each(out | std::views::join, [&s](WideReal& x) { x = static_cast<double>(s.below(41)) - 20.0; });
    return out;
}
auto close(const WideRows& a, const WideRows& b, std::int64_t bits) -> bool {
    return std::ranges::equal(a, b, [bits](const WideRow& x, const WideRow& y) {
        return std::ranges::equal(x, y, [bits](const WideReal& u, const WideReal& v) { return (u - v).defined() && (u - v).exponent() < bits; });
    });
}

// Whole numbers: the laws of the ring hold exactly.
auto ring(std::uint64_t seed, std::size_t n, std::size_t m) -> Verdict {
    fuzz::Source s(seed);
    const WideRows a = drawn(s, n, n);
    const WideRows b = drawn(s, n, m);
    const WideRows c = drawn(s, m, n);
    if (wide_product(wide_product(a, b), c) != wide_product(a, wide_product(b, c)) || wide_product(wide_identity(n), b) != b) {
        return "the product is not associative, or changed by the identity";
    }
    const WideRows square = wide_product(a, wide_transpose(a));
    const bool same = wide_transpose(wide_product(a, b)) == wide_product(wide_transpose(b), wide_transpose(a)) && wide_dot(a.front(), a.back()) == square.front().back();
    return same ? fuzz::pass() : Verdict{"the transpose of a product"};
}
// A (A^-1 B) = B, and A^T A + 1 is the square of its factor.
auto solutions(std::uint64_t seed, std::size_t n, std::size_t m) -> Verdict {
    fuzz::Source s(seed);
    const WideRows a = drawn(s, n, n);
    const WideRows b = drawn(s, n, m);
    WideRows definite = wide_product(wide_transpose(a), a);
    const WideRows one = wide_identity(n);
    for (std::size_t i = 0; i < n; ++i) {
        wide_accumulate(definite[i], 1.0, one[i]);
    }
    const auto l = wide_cholesky(definite);
    if (!l || !close(wide_product(*l, wide_transpose(*l)), definite, -440)) {
        return "no factor";
    }
    const auto solved = wide_solve(definite, b);
    if (!solved || !close(wide_product(definite, *solved), b, -440)) {
        return "no solution";
    }
    // The determinant of whole numbers is 0 or at least 1, so the entries of the inverse are below 49^5.
    const auto x = wide_solve(a, b);
    return !x || close(wide_product(a, *x), b, -400) ? fuzz::pass() : Verdict{"not a solution"};
}
auto any_rows(const std::vector<RV>& a, const std::vector<RV>& b) -> Verdict {
    const auto wide = [](const std::vector<RV>& rows) {
        return std::ranges::to<WideRows>(rows | std::views::transform([](const RV& row) { return WideRow(row.begin(), row.end()); }));
    };
    const WideRows x = wide(a);
    const WideRows y = wide(b);
    std::ignore = wide_solve(x, y);
    std::ignore = wide_cholesky(x);
    std::ignore = wide_transpose(x);
    const WideRows product = wide_product(x, y);
    const bool good = wide_rounded(x) == RealMatrix::from_rows(a) && (product.empty() || product.size() == x.size());
    return good ? fuzz::pass() : Verdict{"rounding changes doubles"};
}

}  // namespace

auto main() -> int {
    const auto side = fuzz::mapped(fuzz::integers(1, 6), [](std::int64_t n) { return static_cast<std::size_t>(n); });
    const auto number = fuzz::mixed(fuzz::reals(-3.0, 3.0), fuzz::any_real(), 0.05);
    const auto same = fuzz::vectors_of(fuzz::vectors_of(number, 2, 2), 2, 2);
    const auto rows = fuzz::mixed(same, fuzz::vectors_of(fuzz::vectors_of(number, 0, 4), 0, 4), 0.5);
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.wide_dense", 200)
        .law("wide_product", ring, seed, side, side)
        .law("wide_solve", solutions, seed, side, side)
        .law("wide_rounded", any_rows, rows, rows)
        .excluded("wide_zeros", "in every law")
        .excluded("wide_identity", "in the laws of wide_product and wide_solve")
        .excluded("wide_transpose", "in the laws of wide_product and wide_solve")
        .excluded("wide_dot", "in the law of wide_product")
        .excluded("wide_accumulate", "in the law of wide_solve")
        .excluded("wide_cholesky", "in the law of wide_solve")
        .run();
}
