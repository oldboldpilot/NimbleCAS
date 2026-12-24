// Pade approximants -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pade;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.powerseries;

namespace nimblecas {
namespace {

using Row = std::vector<BigRational>;

[[nodiscard]] auto big_rational(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

// Gauss-Jordan on an n x (n + 1) augmented system; the last column becomes the solution.
[[nodiscard]] auto solve(std::vector<Row> rows) -> Result<Row> {
    return try_for_each(std::views::iota(0UZ, rows.size()), [&](std::size_t column) -> Result<void> {
        const auto here = rows.begin() + static_cast<std::ptrdiff_t>(column);
        const auto pivot = std::find_if(here, rows.end(), [column](const Row& row) {
            return !row.at(column).is_zero();
        });
        if (pivot == rows.end()) {
            return make_error<void>(MathError::domain_error);  // singular
        }
        std::iter_swap(here, pivot);
        return here->at(column).reciprocal().and_then([&](const auto& inverse) -> Result<void> {
            for (BigRational& v : *here) {
                v = v.multiply(inverse);
            }
            for (auto row = rows.begin(); row != rows.end(); ++row) {
                const BigRational factor = row->at(column);
                if (row == here || factor.is_zero()) {
                    continue;
                }
                std::ranges::transform(*row, *here, row->begin(),
                                       [&](const BigRational& v, const BigRational& p) {
                                           return v.subtract(factor.multiply(p));
                                       });
            }
            return {};
        });
    }).and_then([&]() -> Result<Row> {
        Row out;
        for (const Row& row : rows) {
            out.push_back(row.back());
        }
        return std::move(out);
    });
}

[[nodiscard]] auto narrow(Row coeffs) -> Result<RationalPoly> {
    return to_ratpoly(BigRationalPoly::from_coeffs(std::move(coeffs)));
}

}  // namespace

auto pade(const PowerSeries& s, std::size_t m, std::size_t n)
    -> Result<std::pair<RationalPoly, RationalPoly>> {
    using Pair = std::pair<RationalPoly, RationalPoly>;

    // Need c_0..c_{m+n}; written so that no sum of the orders can wrap.
    const std::size_t max_index = s.order() - 1;
    if (m > max_index || n > max_index - m) {
        return make_error<Pair>(MathError::domain_error);
    }
    if (n > kMaxPadeDenominator || m > kMaxPadeNumerator) {
        return make_error<Pair>(MathError::not_implemented);
    }

    Row c;
    for (std::size_t i = 0; i <= m + n; ++i) {
        c.push_back(big_rational(s.coefficient(i)));
    }

    // For k = m+1..m+n: sum_{j=0..n} q_j c_{k-j} = 0 with q_0 = 1 and c_i = 0 for i < 0.
    std::vector<Row> rows;
    for (std::size_t k = m + 1; k <= m + n; ++k) {
        Row row;
        for (std::size_t j = 1; j <= n; ++j) {
            row.push_back(j <= k ? c.at(k - j) : BigRational{});
        }
        row.push_back(c.at(k).negate());
        rows.push_back(std::move(row));
    }
    return solve(std::move(rows)).and_then([&](const auto& tail) -> Result<Pair> {
        Row q{BigRational::from_int(1)};
        q.append_range(tail);

        // P is the part of Q s up to degree m.
        Row p(m + 1);
        auto shift = p.begin();
        for (const BigRational& qj : q | std::views::take(m + 1)) {
            std::ranges::transform(std::ranges::subrange(shift, p.end()), c, shift,
                                   [&](const BigRational& acc, const BigRational& v) {
                                       return acc.add(qj.multiply(v));
                                   });
            ++shift;
        }

        auto numerator = narrow(std::move(p));
        auto denominator = narrow(std::move(q));
        if (!numerator || !denominator) {
            return make_error<Pair>(MathError::overflow);
        }
        return Pair{*std::move(numerator), *std::move(denominator)};
    });
}

}  // namespace nimblecas
