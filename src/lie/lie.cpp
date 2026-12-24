// Implementation of nimblecas.lie. Everything is computed over the big rationals, so that only
// a result that does not fit 64 bits is an overflow.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lie;

import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigrational;
import nimblecas.matexp;
import nimblecas.ratpoly;

namespace nimblecas {
namespace {

[[nodiscard]] auto square_same_order(const Matrix& a, const Matrix& b) -> bool {
    return a.is_square() && b.is_square() && a.rows() == b.rows();
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(v)).transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

[[nodiscard]] auto narrow(const BigMatrix& m) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows(m.rows());
    std::size_t i = 0;
    return try_for_each(rows, [&](std::vector<Rational>& row) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, m.cols()), [&](std::size_t j) -> Result<void> {
            return narrow(m.at(i, j)).transform([&](const auto& entry) { row.push_back(entry); });
        }).transform([&] { ++i; });
    }).and_then([&]() -> Result<Matrix> {
        if (rows.empty()) {
            return Matrix::zero(0, 0);
        }
        return Matrix::from_rows(std::move(rows));
    });
}

[[nodiscard]] auto widen(const Matrix& m) -> Result<BigMatrix> {
    if (m.rows() == 0) {
        return BigMatrix::zero(0, m.cols());
    }
    return to_bigmatrix(m);
}

[[nodiscard]] auto bracket_of(const BigMatrix& a, const BigMatrix& b) -> Result<BigMatrix> {
    return a.multiply(b).and_then([&](const auto& ab) -> Result<BigMatrix> {
        return b.multiply(a).and_then([&](const auto& ba) -> Result<BigMatrix> {
            return ab.subtract(ba);  // AB - BA
        });
    });
}

// A basis with each matrix written as one column of d^2 entries, and the normal equations
// (M^T M) a = M^T t through which the coordinates of t are found. M^T M is invertible exactly
// when the basis is independent.
struct Span {
    std::size_t order{0};
    std::size_t size{0};
    std::vector<BigMatrix> elements;
    BigMatrix columns;
    BigMatrix transposed;
    BigMatrix gram;
};

[[nodiscard]] auto column_of(const BigMatrix& m) -> Result<BigMatrix> {
    std::vector<std::vector<BigRational>> rows;
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            rows.push_back({m.at(i, j)});
        }
    }
    return BigMatrix::from_rows(std::move(rows));
}

[[nodiscard]] auto span_of(const std::vector<Matrix>& basis, std::size_t order) -> Result<Span> {
    Span span;
    span.order = order;
    span.size = basis.size();
    for (const Matrix& x : basis) {
        if (!x.is_square() || x.rows() != order) {
            return make_error<Span>(MathError::domain_error);
        }
    }
    // More than d^2 matrices of order d are always dependent.
    if (basis.size() > order * order) {
        return make_error<Span>(MathError::domain_error);
    }
    if (basis.size() > kMaxLieBasis) {
        return make_error<Span>(MathError::not_implemented);
    }
    return try_for_each(basis, [&](const Matrix& x) -> Result<void> {
        return widen(x).transform([&](auto wide) { span.elements.push_back(std::move(wide)); });
    }).and_then([&]() -> Result<Span> {
        if (basis.empty()) {
            return std::move(span);
        }
        std::vector<std::vector<BigRational>> rows;
        for (std::size_t i = 0; i < order; ++i) {
            for (std::size_t j = 0; j < order; ++j) {
                std::vector<BigRational> row;
                for (const BigMatrix& x : span.elements) {
                    row.push_back(x.at(i, j));
                }
                rows.push_back(std::move(row));
            }
        }
        return BigMatrix::from_rows(std::move(rows)).and_then([&](auto columns) -> Result<Span> {
            return columns.transpose().and_then([&](auto transposed) -> Result<Span> {
                return transposed.multiply(columns).and_then([&](auto gram) -> Result<Span> {
                    span.columns = std::move(columns);
                    span.transposed = std::move(transposed);
                    span.gram = std::move(gram);
                    return std::move(span);
                });
            });
        });
    });
}

// The coordinates of `target` in the basis, or domain_error when it is not in the span or the
// basis is dependent.
[[nodiscard]] auto coordinates(const Span& span, const BigMatrix& target)
    -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (span.size == 0) {
        if (target == BigMatrix::zero(target.rows(), target.cols())) {
            return Out{};
        }
        return make_error<Out>(MathError::domain_error);
    }
    return column_of(target).and_then([&](const auto& wanted) -> Result<Out> {
        return span.transposed.multiply(wanted).and_then([&](const auto& rhs) { return span.gram.solve(rhs); }).and_then([&](const auto& solution) -> Result<Out> {
            return span.columns.multiply(solution).and_then([&](const auto& rebuilt) -> Result<Out> {
                if (!(rebuilt == wanted)) {
                    return make_error<Out>(MathError::domain_error);  // not in the span
                }
                Out out;
                for (std::size_t k = 0; k < span.size; ++k) {
                    out.push_back(solution.at(k, 0));
                }
                return std::move(out);
            });
        });
    });
}

// ad_x in the basis of the span.
[[nodiscard]] auto adjoint_of(const BigMatrix& x, const Span& span) -> Result<BigMatrix> {
    std::vector<std::vector<BigRational>> columns;
    return try_for_each(span.elements, [&](const BigMatrix& element) -> Result<void> {
        return bracket_of(x, element).and_then([&](const auto& bracket) { return coordinates(span, bracket); }).transform([&](auto c) { columns.push_back(std::move(c)); });
    }).and_then([&]() -> Result<BigMatrix> {
        if (columns.empty()) {
            return BigMatrix::zero(0, 0);
        }
        return BigMatrix::from_rows(std::move(columns)).and_then([&](const auto& transposed) -> Result<BigMatrix> { return transposed.transpose(); });
    });
}

}  // namespace

auto lie_bracket(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    if (!square_same_order(a, b)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return zip_results(widen(a), widen(b)).and_then(unpacked([&](const auto& wa, const auto& wb) -> Result<Matrix> { return bracket_of(wa, wb).and_then([&](const auto& bracket) -> Result<Matrix> { return narrow(bracket); }); }));
}

auto structure_constants(const std::vector<Matrix>& basis) -> Result<StructureConstants> {
    using Out = StructureConstants;
    const std::size_t n = basis.size();
    return span_of(basis, basis.empty() ? 0 : basis.front().rows()).and_then([&](const auto& span) -> Result<Out> {
        std::vector<Rational> data;  // [i][j][k], in that order
        return try_for_each(span.elements, [&](const BigMatrix& x) -> Result<void> {
            return try_for_each(span.elements, [&](const BigMatrix& y) -> Result<void> {
                return bracket_of(x, y).and_then([&](const auto& bracket) {
                    // domain_error if not closed
                    return coordinates(span, bracket);
                }).and_then([&](const auto& c) -> Result<void> {
                    return try_for_each(c, [&](const BigRational& value) -> Result<void> {
                        return narrow(value).transform([&](const auto& entry) { data.push_back(entry); });
                    });
                });
            });
        }).and_then([&]() -> Result<Out> { return StructureConstants{n, std::move(data)}; });
    });
}

auto adjoint_matrix(const Matrix& x, const std::vector<Matrix>& basis) -> Result<Matrix> {
    if (basis.empty()) {
        return Matrix::zero(0, 0);
    }
    if (!square_same_order(x, basis.front())) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return span_of(basis, x.rows()).and_then([&](const auto& span) -> Result<Matrix> {
        return widen(x).and_then([&](const auto& wide) { return adjoint_of(wide, span); }).and_then([&](const auto& ad) -> Result<Matrix> { return narrow(ad); });
    });
}

auto killing_form(const Matrix& x, const Matrix& y, const std::vector<Matrix>& basis)
    -> Result<Rational> {
    if (basis.empty()) {
        return Rational{};
    }
    if (!square_same_order(x, basis.front()) || !square_same_order(y, basis.front())) {
        return make_error<Rational>(MathError::domain_error);
    }
    return span_of(basis, x.rows()).and_then([&](const auto& span) -> Result<Rational> {
        return zip_results(widen(x), widen(y)).and_then(unpacked([&](const auto& wx, const auto& wy) -> Result<Rational> {
            return zip_results(adjoint_of(wx, span), adjoint_of(wy, span)).and_then(unpacked([&](const auto& ad_x, const auto& ad_y) -> Result<Rational> {
                return ad_x.multiply(ad_y).and_then([&](const auto& product) -> Result<Rational> {
                    BigRational trace;
                    for (std::size_t i = 0; i < product.rows(); ++i) {
                        trace = trace.add(product.at(i, i));
                    }
                    return narrow(trace);
                });
            }));
        }));
    });
}

auto exponential_map(const Matrix& a, std::int64_t terms) -> Result<Matrix> {
    // Exact for e^A iff A is nilpotent and terms >= its nilpotency index; otherwise a
    // truncated rational approximation.
    return matrix_exp_taylor(a, terms);
}

auto lie_series(const Matrix& l, const Matrix& f, const Rational& t, std::int64_t order)
    -> Result<Matrix> {
    if (!square_same_order(l, f) || order < 0) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return zip_results(widen(l), widen(f)).and_then(unpacked([&](const auto& wl, const auto& wf) -> Result<Matrix> {
        const BigRational step = to_bigratpoly(RationalPoly::constant(t))
                                     .coefficient(0);
        const BigMatrix zero = BigMatrix::zero(wf.rows(), wf.cols());
        // bracket_k = [L, bracket_{k-1}] and coefficient_k = coefficient_{k-1} t / k. Once either
        // vanishes every later term does, whatever the order asked for.
        BigMatrix result = wf;
        BigMatrix bracket = wf;
        BigRational coefficient = BigRational::from_int(1);
        // From 0, since order + 1 may not fit.
        return try_find_first(std::views::iota(std::int64_t{0}, order), [&](std::int64_t before) -> Result<std::optional<bool>> {
            const std::int64_t k = before + 1;
            return bracket_of(wl, bracket).and_then([&](auto next) -> Result<std::optional<bool>> {
                bracket = std::move(next);
                return coefficient.multiply(step).divide(BigRational::from_int(k)).and_then([&](auto ratio) -> Result<std::optional<bool>> {
                    coefficient = std::move(ratio);
                    if (bracket == zero || coefficient.is_zero()) {
                        return true;
                    }
                    if (k > kMaxLieTerms) {
                        return make_error<std::optional<bool>>(MathError::not_implemented);
                    }
                    return bracket.scale(coefficient).and_then([&](const auto& term) { return result.add(term); }).and_then([&](auto sum) -> Result<std::optional<bool>> {
                        result = std::move(sum);
                        return {};
                    });
                });
            });
        }).and_then([&](const auto&) -> Result<Matrix> { return narrow(result); });
    }));
}

auto adjoint_action_series(const Matrix& l, const Matrix& f, std::int64_t order)
    -> Result<Matrix> {
    return lie_series(l, f, Rational::from_int(1), order);
}

}  // namespace nimblecas
