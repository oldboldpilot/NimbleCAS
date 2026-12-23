// Implementation of nimblecas.lie. Everything is computed over the big rationals, so that only
// a result that does not fit 64 bits is an overflow.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lie;

import nimblecas.bigmatrix;
import nimblecas.bigratpoly;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

[[nodiscard]] auto square_same_order(const Matrix& a, const Matrix& b) -> bool {
    return a.is_square() && b.is_square() && a.rows() == b.rows();
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return BigRationalPoly::constant(v).to_ratpoly().transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

[[nodiscard]] auto narrow(const BigMatrix& m) -> Result<Matrix> {
    std::vector<std::vector<Rational>> rows(m.rows());
    std::size_t i = 0;
    for (std::vector<Rational>& row : rows) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            auto entry = narrow(m.at(i, j));
            if (!entry) {
                return make_error<Matrix>(entry.error());
            }
            row.push_back(*entry);
        }
        ++i;
    }
    if (rows.empty()) {
        return Matrix::zero(0, 0);
    }
    return Matrix::from_rows(std::move(rows));
}

[[nodiscard]] auto widen(const Matrix& m) -> Result<BigMatrix> {
    if (m.rows() == 0) {
        return BigMatrix::zero(0, m.cols());
    }
    return BigMatrix::from_matrix(m);
}

[[nodiscard]] auto bracket_of(const BigMatrix& a, const BigMatrix& b) -> Result<BigMatrix> {
    auto ab = a.multiply(b);
    if (!ab) {
        return ab;
    }
    auto ba = b.multiply(a);
    if (!ba) {
        return ba;
    }
    return ab->subtract(*ba);  // AB - BA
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
    for (const Matrix& x : basis) {
        auto wide = widen(x);
        if (!wide) {
            return make_error<Span>(wide.error());
        }
        span.elements.push_back(*std::move(wide));
    }
    if (basis.empty()) {
        return span;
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
    auto columns = BigMatrix::from_rows(std::move(rows));
    if (!columns) {
        return make_error<Span>(columns.error());
    }
    auto transposed = columns->transpose();
    if (!transposed) {
        return make_error<Span>(transposed.error());
    }
    auto gram = transposed->multiply(*columns);
    if (!gram) {
        return make_error<Span>(gram.error());
    }
    span.columns = *std::move(columns);
    span.transposed = *std::move(transposed);
    span.gram = *std::move(gram);
    return span;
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
    auto wanted = column_of(target);
    if (!wanted) {
        return make_error<Out>(wanted.error());
    }
    auto rhs = span.transposed.multiply(*wanted);
    if (!rhs) {
        return make_error<Out>(rhs.error());
    }
    auto solution = span.gram.solve(*rhs);
    if (!solution) {
        return make_error<Out>(solution.error());
    }
    auto rebuilt = span.columns.multiply(*solution);
    if (!rebuilt) {
        return make_error<Out>(rebuilt.error());
    }
    if (!(*rebuilt == *wanted)) {
        return make_error<Out>(MathError::domain_error);  // not in the span
    }
    Out out;
    for (std::size_t k = 0; k < span.size; ++k) {
        out.push_back(solution->at(k, 0));
    }
    return out;
}

// ad_x in the basis of the span.
[[nodiscard]] auto adjoint_of(const BigMatrix& x, const Span& span) -> Result<BigMatrix> {
    std::vector<std::vector<BigRational>> columns;
    for (const BigMatrix& element : span.elements) {
        auto bracket = bracket_of(x, element);
        if (!bracket) {
            return bracket;
        }
        auto c = coordinates(span, *bracket);
        if (!c) {
            return make_error<BigMatrix>(c.error());
        }
        columns.push_back(*std::move(c));
    }
    if (columns.empty()) {
        return BigMatrix::zero(0, 0);
    }
    auto transposed = BigMatrix::from_rows(std::move(columns));
    if (!transposed) {
        return transposed;
    }
    return transposed->transpose();
}

}  // namespace

auto lie_bracket(const Matrix& a, const Matrix& b) -> Result<Matrix> {
    if (!square_same_order(a, b)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    auto wa = widen(a);
    auto wb = widen(b);
    if (!wa || !wb) {
        return make_error<Matrix>(!wa ? wa.error() : wb.error());
    }
    auto bracket = bracket_of(*wa, *wb);
    if (!bracket) {
        return make_error<Matrix>(bracket.error());
    }
    return narrow(*bracket);
}

auto structure_constants(const std::vector<Matrix>& basis) -> Result<StructureConstants> {
    using Out = StructureConstants;
    const std::size_t n = basis.size();
    auto span = span_of(basis, basis.empty() ? 0 : basis.front().rows());
    if (!span) {
        return make_error<Out>(span.error());
    }
    std::vector<Rational> data;  // [i][j][k], in that order
    for (const BigMatrix& x : span->elements) {
        for (const BigMatrix& y : span->elements) {
            auto bracket = bracket_of(x, y);
            if (!bracket) {
                return make_error<Out>(bracket.error());
            }
            auto c = coordinates(*span, *bracket);  // domain_error if not closed
            if (!c) {
                return make_error<Out>(c.error());
            }
            for (const BigRational& value : *c) {
                auto entry = narrow(value);
                if (!entry) {
                    return make_error<Out>(entry.error());
                }
                data.push_back(*entry);
            }
        }
    }
    return StructureConstants{n, std::move(data)};
}

auto adjoint_matrix(const Matrix& x, const std::vector<Matrix>& basis) -> Result<Matrix> {
    if (basis.empty()) {
        return Matrix::zero(0, 0);
    }
    if (!square_same_order(x, basis.front())) {
        return make_error<Matrix>(MathError::domain_error);
    }
    auto span = span_of(basis, x.rows());
    if (!span) {
        return make_error<Matrix>(span.error());
    }
    auto wide = widen(x);
    if (!wide) {
        return make_error<Matrix>(wide.error());
    }
    auto ad = adjoint_of(*wide, *span);
    if (!ad) {
        return make_error<Matrix>(ad.error());
    }
    return narrow(*ad);
}

auto killing_form(const Matrix& x, const Matrix& y, const std::vector<Matrix>& basis)
    -> Result<Rational> {
    if (basis.empty()) {
        return Rational{};
    }
    if (!square_same_order(x, basis.front()) || !square_same_order(y, basis.front())) {
        return make_error<Rational>(MathError::domain_error);
    }
    auto span = span_of(basis, x.rows());
    if (!span) {
        return make_error<Rational>(span.error());
    }
    auto wx = widen(x);
    auto wy = widen(y);
    if (!wx || !wy) {
        return make_error<Rational>(!wx ? wx.error() : wy.error());
    }
    auto ad_x = adjoint_of(*wx, *span);
    auto ad_y = adjoint_of(*wy, *span);
    if (!ad_x || !ad_y) {
        return make_error<Rational>(!ad_x ? ad_x.error() : ad_y.error());
    }
    auto product = ad_x->multiply(*ad_y);
    if (!product) {
        return make_error<Rational>(product.error());
    }
    BigRational trace;
    for (std::size_t i = 0; i < product->rows(); ++i) {
        trace = trace.add(product->at(i, i));
    }
    return narrow(trace);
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
    auto wl = widen(l);
    auto wf = widen(f);
    if (!wl || !wf) {
        return make_error<Matrix>(!wl ? wl.error() : wf.error());
    }
    const BigRational step = BigRationalPoly::from_ratpoly(RationalPoly::constant(t))
                                 .coefficient(0);
    const BigMatrix zero = BigMatrix::zero(wf->rows(), wf->cols());
    // bracket_k = [L, bracket_{k-1}] and coefficient_k = coefficient_{k-1} t / k. Once either
    // vanishes every later term does, whatever the order asked for.
    BigMatrix result = *wf;
    BigMatrix bracket = *wf;
    BigRational coefficient = BigRational::from_int(1);
    for (std::int64_t k = 1; k <= order; ++k) {
        auto next = bracket_of(*wl, bracket);
        if (!next) {
            return make_error<Matrix>(next.error());
        }
        bracket = *std::move(next);
        auto ratio = coefficient.multiply(step).divide(BigRational::from_int(k));
        if (!ratio) {
            return make_error<Matrix>(ratio.error());
        }
        coefficient = *std::move(ratio);
        if (bracket == zero || coefficient.is_zero()) {
            break;
        }
        if (k > kMaxLieTerms) {
            return make_error<Matrix>(MathError::not_implemented);
        }
        auto term = bracket.scale(coefficient);
        if (!term) {
            return make_error<Matrix>(term.error());
        }
        auto sum = result.add(*term);
        if (!sum) {
            return make_error<Matrix>(sum.error());
        }
        result = *std::move(sum);
    }
    return narrow(result);
}

auto adjoint_action_series(const Matrix& l, const Matrix& f, std::int64_t order)
    -> Result<Matrix> {
    return lie_series(l, f, Rational::from_int(1), order);
}

}  // namespace nimblecas
