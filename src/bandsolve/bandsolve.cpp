// Implementation of the big-rational run of nimblecas.bandsolve: elimination without row
// exchanges inside the band, on rows held as maps from column to value.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bandsolve;

import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas::detail {
namespace {

using Row = std::map<std::size_t, BigRational>;
using Values = std::vector<Rational>;

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return BigRationalPoly::from_ratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return BigRationalPoly::constant(v).to_ratpoly().transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

// From the decimal length, so at least the true count.
[[nodiscard]] auto too_long(const BigRational& v) -> bool {
    const std::size_t digits =
        v.numerator().to_string().size() + v.denominator().to_string().size();
    return digits * 10 / 3 > kMaxBandBits;
}

// Solves the rows against rhs. domain_error at a zero pivot.
[[nodiscard]] auto eliminate(std::vector<Row> rows, std::vector<BigRational> rhs,
                             std::size_t lower_bw) -> Result<Values> {
    const std::size_t n = rows.size();
    for (std::size_t k = 0; k < n; ++k) {
        const Row& top = rows.at(k);
        const auto pivot = top.find(k);
        if (pivot == top.end() || pivot->second.is_zero()) {
            return make_error<Values>(MathError::domain_error);
        }
        if (too_long(pivot->second) || too_long(rhs.at(k))) {
            return make_error<Values>(MathError::not_implemented);
        }
        std::size_t done = 0;
        for (std::size_t i = k; ++i < n && done < lower_bw; ++done) {
            Row& row = rows.at(i);
            const auto lead = row.find(k);
            if (lead == row.end()) {
                continue;
            }
            const auto factor = lead->second.divide(pivot->second);
            if (!factor) {
                return make_error<Values>(factor.error());
            }
            row.erase(lead);
            for (auto entry = std::next(pivot); entry != top.end(); ++entry) {
                BigRational& target = row[entry->first];
                target = target.subtract(factor->multiply(entry->second));
            }
            rhs.at(i) = rhs.at(i).subtract(factor->multiply(rhs.at(k)));
        }
    }
    std::vector<BigRational> x(n);
    for (std::size_t i = n; i-- > 0;) {
        const Row& row = rows.at(i);
        BigRational sum = rhs.at(i);
        BigRational pivot;
        for (const auto& [j, value] : row) {
            if (j == i) {
                pivot = value;
            } else if (j > i) {
                sum = sum.subtract(value.multiply(x.at(j)));
            }
        }
        auto quotient = sum.divide(pivot);
        if (!quotient) {
            return make_error<Values>(quotient.error());
        }
        if (too_long(*quotient)) {
            return make_error<Values>(MathError::not_implemented);
        }
        x.at(i) = *std::move(quotient);
    }
    Values out;
    for (const BigRational& value : x) {
        auto entry = narrow(value);
        if (!entry) {
            return make_error<Values>(entry.error());
        }
        out.push_back(*entry);
    }
    return out;
}

[[nodiscard]] auto as_column(const std::vector<Values>& columns, std::size_t n)
    -> Result<Matrix> {
    std::vector<Values> rows(n);
    for (const Values& column : columns) {
        auto value = column.begin();
        for (Values& row : rows) {
            row.push_back(*value++);
        }
    }
    return Matrix::from_rows(std::move(rows));
}

}  // namespace

auto big_tridiagonal(std::span<const Rational> sub, std::span<const Rational> diag,
                     std::span<const Rational> super, std::span<const Rational> rhs)
    -> Result<Values> {
    std::vector<Row> rows(diag.size());
    std::vector<BigRational> values;
    std::size_t i = 0;
    for (const Rational& d : diag) {
        rows.at(i).emplace(i, widen(d));
        ++i;
    }
    i = 0;
    for (const Rational& s : super) {
        const std::size_t row = i++;
        rows.at(row).emplace(i, widen(s));
    }
    i = 0;
    for (const Rational& s : sub) {
        const std::size_t column = i++;
        rows.at(i).emplace(column, widen(s));
    }
    for (const Rational& r : rhs) {
        values.push_back(widen(r));
    }
    return eliminate(std::move(rows), std::move(values), 1);
}

auto big_banded(const Matrix& a, std::size_t lower_bw, std::size_t upper_bw, const Matrix& b)
    -> Result<Matrix> {
    const std::size_t n = a.rows();
    lower_bw = std::min(lower_bw, n);
    upper_bw = std::min(upper_bw, n);
    std::vector<Row> rows(n);
    std::vector<BigRational> values;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i <= j ? j - i <= upper_bw : i - j <= lower_bw) {
                rows.at(i).emplace(j, widen(a.at(i, j)));
            }
        }
        values.push_back(widen(b.at(i, 0)));
    }
    return eliminate(std::move(rows), std::move(values), lower_bw)
        .and_then([n](Values x) { return as_column({std::move(x)}, n); });
}

auto big_batch(std::span<const Rational> sub, std::span<const Rational> diag,
               std::span<const Rational> super, const Matrix& rhs_columns) -> Result<Matrix> {
    std::vector<Values> columns;
    for (std::size_t j = 0; j < rhs_columns.cols(); ++j) {
        Values rhs;
        for (std::size_t i = 0; i < rhs_columns.rows(); ++i) {
            rhs.push_back(rhs_columns.at(i, j));
        }
        auto x = big_tridiagonal(sub, diag, super, rhs);
        if (!x) {
            return make_error<Matrix>(x.error());
        }
        columns.push_back(*std::move(x));
    }
    return as_column(columns, diag.size());
}

}  // namespace nimblecas::detail
