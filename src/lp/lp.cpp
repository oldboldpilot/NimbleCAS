// Implementation of nimblecas.lp: single-phase Simplex with Bland's rule over big rationals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lp;

import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.ratpoly;

namespace nimblecas {
namespace {

// A row of the tableau, its right-hand side last.
using Row = std::vector<BigRational>;

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(v)).transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

// From the decimal length, so at least the true count.
[[nodiscard]] auto too_long(const BigRational& v) -> bool {
    const std::size_t digits =
        v.numerator().to_string().size() + v.denominator().to_string().size();
    return digits * 10 / 3 > kMaxLpBits;
}

// row -= factor * pivot_row
auto reduce(Row& row, const Row& pivot_row, const BigRational& factor) -> void {
    auto from = pivot_row.begin();
    for (BigRational& entry : row) {
        entry = entry.subtract(factor.multiply(*from++));
    }
}

}  // namespace

auto maximize(const std::vector<std::vector<Rational>>& A, const std::vector<Rational>& b,
              const std::vector<Rational>& c) -> Result<LpSolution> {
    const std::size_t m = A.size();
    const std::size_t n = c.size();
    if (b.size() != m ||
        std::ranges::any_of(A, [n](const auto& row) { return row.size() != n; }) ||
        std::ranges::any_of(b, [](const Rational& v) { return v.numerator() < 0; })) {
        return make_error<LpSolution>(MathError::domain_error);
    }

    // Columns 0..n-1 are the variables and n..n+m-1 the slacks, which start as the basis.
    std::vector<Row> rows;
    std::vector<std::size_t> basis;
    auto bound = b.begin();
    for (const std::vector<Rational>& constraint : A) {
        Row row;
        for (const Rational& v : constraint) {
            row.push_back(widen(v));
        }
        for (std::size_t slack = 0; slack < m; ++slack) {
            row.push_back(BigRational::from_int(slack == rows.size() ? 1 : 0));
        }
        row.push_back(widen(*bound++));
        basis.push_back(rows.size() + n);  // this row's slack
        rows.push_back(std::move(row));
    }
    // The reduced costs, and minus the objective value last.
    Row reduced;
    for (const Rational& v : c) {
        reduced.push_back(widen(v));
    }
    reduced.resize(n + m + 1);

    // Entering column: the first with a positive reduced cost.
    const auto last = std::prev(reduced.end());
    const auto entering_column = [&] { return std::find_if(reduced.begin(), last, [](const BigRational& v) { return v.sign() > 0; }); };
    auto enter = entering_column();
    std::size_t pivots = 0;
    bool unbounded = false;
    const auto pivot_step = [&]() -> Result<void> {
        const auto entering = static_cast<std::size_t>(enter - reduced.begin());

        // Leaving row: the least ratio, then the least basic variable.
        std::size_t leaving = m;
        BigRational best;
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
            const BigRational& entry = rows.at(i).at(entering);
            if (entry.sign() <= 0) {
                return {};
            }
            return rows.at(i).back().divide(entry).transform([&](BigRational ratio) {
                const int order = leaving == m ? -1 : ratio.subtract(best).sign();
                if (order < 0 || (order == 0 && basis.at(i) < basis.at(leaving))) {
                    leaving = i;
                    best = std::move(ratio);
                }
            });
        }).and_then([&]() -> Result<void> {
            unbounded = leaving == m;
            if (unbounded) {
                return {};
            }
            Row pivot_row = rows.at(leaving);
            const BigRational pivot = pivot_row.at(entering);
            if (pivots++ >= kMaxLpPivots || too_long(pivot) || too_long(best)) {
                return make_error<void>(MathError::not_implemented);
            }
            return try_for_each(pivot_row, [&](BigRational& entry) { return entry.divide(pivot).transform(assign_to(entry)); }).transform([&] {
                for (Row& row : rows) {
                    const BigRational factor = row.at(entering);
                    if (!factor.is_zero()) {
                        reduce(row, pivot_row, factor);
                    }
                }
                reduce(reduced, pivot_row, BigRational{reduced.at(entering)});
                rows.at(leaving) = std::move(pivot_row);
                basis.at(leaving) = entering;
                enter = entering_column();
            });
        });
    };

    // A basic variable has its row's right-hand side; the others are zero.
    std::vector<Rational> solution(n);
    return try_repeat([&] { return !unbounded && enter != last; }, pivot_step).and_then([&]() -> Result<LpSolution> {
        if (unbounded) {
            return LpSolution{.status = LpStatus::unbounded, .value = {}, .solution = {}};
        }
        return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
            return basis.at(i) < n ? narrow(rows.at(i).back()).transform([&](const auto& value) { solution.at(basis.at(i)) = value; }) : Result<void>{};
        }).and_then([&] { return narrow(reduced.back().negate()); }).transform([&](const Rational& value) {
            return LpSolution{.status = LpStatus::optimal, .value = value,
                              .solution = std::move(solution)};
        });
    });
}

}  // namespace nimblecas
