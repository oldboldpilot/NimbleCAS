// Fuzz tests for nimblecas.frobenius (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is construction: companion blocks of a chosen chain f1 | f2 | ..., hidden by
// a change of basis, must give that chain back. For any matrix the factors must divide one
// another, multiply to det(x I - A) (Faddeev-LeVerrier here), and the last must annihilate A.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.frobenius;
import nimblecas.matrix;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

using Grid = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto multiply(const Grid& a, const Grid& b) -> Grid {
    Grid out;
    for (const auto& row : a) {
        std::vector<BigRational> next(b.front().size());
        auto other = b.begin();
        for (const BigRational& x : row) {
            for (auto&& [sum, y] : std::views::zip(next, *other++)) {
                sum = sum.add(x.multiply(y));
            }
        }
        out.push_back(std::move(next));
    }
    return out;
}

auto identity(std::size_t n) -> Grid {
    Grid out(n, std::vector<BigRational>(n));
    std::size_t i = 0;
    for (auto& row : out) {
        row.at(i++) = integer(1);
    }
    return out;
}

// det(x I - A), by Faddeev-LeVerrier.
auto characteristic(const Grid& a) -> BigRationalPoly {
    const std::size_t n = a.size();
    std::vector<BigRational> c(n + 1);
    c.at(n) = integer(1);
    Grid m = identity(n);
    for (std::size_t k = 1; k <= n; ++k) {
        Grid am = multiply(a, m);
        BigRational trace;
        std::size_t i = 0;
        for (const auto& row : am) {
            trace = trace.add(row.at(i++));
        }
        const BigRational next = trace.divide(integer(static_cast<std::int64_t>(k)))->negate();
        c.at(n - k) = next;
        i = 0;
        for (auto& row : am) {
            row.at(i) = row.at(i).add(next);
            ++i;
        }
        m = std::move(am);
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

// p(A) == 0, by Horner.
auto annihilates(const BigRationalPoly& p, const Grid& a) -> bool {
    Grid sum(a.size(), std::vector<BigRational>(a.size()));
    for (const BigRational& c : p.coefficients() | std::views::reverse) {
        sum = multiply(sum, a);
        std::size_t i = 0;
        for (auto& row : sum) {
            row.at(i) = row.at(i).add(c);
            ++i;
        }
    }
    return std::ranges::all_of(sum, [](const auto& row) {
        return std::ranges::all_of(row, [](const BigRational& v) { return v.is_zero(); });
    });
}

auto entry(const BigRational& v) -> Rational {
    return BigRationalPoly::constant(v).to_ratpoly()->coefficient(0);
}
auto narrow(const Grid& a) -> Matrix {
    if (a.empty()) {
        return Matrix::zero(0, 0);
    }
    std::vector<std::vector<Rational>> rows;
    for (const auto& row : a) {
        rows.emplace_back(std::from_range, row | std::views::transform(entry));
    }
    return *Matrix::from_rows(std::move(rows));
}
auto factors_of(const Grid& a) -> Result<std::vector<BigRationalPoly>> {
    return invariant_factors_int64(narrow(a)).transform([](const std::vector<RationalPoly>& list) {
        std::vector<BigRationalPoly> out;
        for (const auto& f : list) {
            out.push_back(BigRationalPoly::from_ratpoly(f));
        }
        return out;
    });
}
auto minimal_of(const Grid& a) -> Result<BigRationalPoly> {
    return minimal_polynomial_int64(narrow(a)).transform(
        [](const RationalPoly& p) { return BigRationalPoly::from_ratpoly(p); });
}
auto widen(const Matrix& m) -> Grid {
    Grid a(m.rows(), std::vector<BigRational>(m.cols()));
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            a.at(i).at(j) =
                BigRationalPoly::from_ratpoly(RationalPoly::constant(m.at(i, j))).coefficient(0);
        }
    }
    return a;
}

auto check_factors(const Grid& a, const std::vector<BigRationalPoly>& factors) -> fuzz::Verdict {
    BigRationalPoly product = BigRationalPoly::constant(integer(1));
    BigRationalPoly previous = product;
    for (const auto& f : factors) {
        const auto step = f.divide(previous);
        if (f.degree() < 1 || f.leading_coefficient() != integer(1) || !step ||
            !step->remainder.is_zero()) {
            return "not a chain of monic factors";
        }
        product = product.multiply(f);
        previous = f;
    }
    if (!product.is_equal(characteristic(a))) {
        return "the factors do not multiply to the characteristic polynomial";
    }
    return holds(annihilates(previous, a), "the minimal polynomial does not annihilate");
}

// x - r for r in `roots`, multiplied up: factor k is the product of the first k+1 steps.
auto chain(const std::vector<std::vector<std::int64_t>>& steps) -> std::vector<BigRationalPoly> {
    std::vector<BigRationalPoly> out;
    BigRationalPoly f = BigRationalPoly::constant(integer(1));
    std::size_t size = 0;
    for (const auto& step : steps) {
        for (const std::int64_t r : step) {
            f = f.multiply(BigRationalPoly::from_coeffs({integer(-r), integer(1)}));
        }
        const auto degree = static_cast<std::size_t>(f.degree());
        if (degree == 0) {
            continue;
        }
        if (size + degree > 7) {
            break;
        }
        size += degree;
        out.push_back(f);
    }
    return out;
}

// Elementary changes of basis: row j += c row i, column i -= c column j.
auto hide(Grid a, const std::vector<std::int64_t>& moves) -> Grid {
    const auto n = static_cast<std::int64_t>(a.size());
    for (const std::int64_t move : moves) {
        const auto i = static_cast<std::size_t>(move % n);
        const auto j = static_cast<std::size_t>((move / n) % n);
        if (i == j) {
            continue;
        }
        const BigRational c = integer((move / (n * n)) % 2 == 0 ? 1 : -1);
        for (auto&& [to, from] : std::views::zip(a.at(j), a.at(i))) {
            to = to.add(c.multiply(from));
        }
        for (auto& row : a) {
            row.at(i) = row.at(i).subtract(c.multiply(row.at(j)));
        }
    }
    return a;
}

auto planted(const std::vector<std::vector<std::int64_t>>& steps,
             const std::vector<std::int64_t>& moves) -> fuzz::Verdict {
    const auto want = chain(steps);
    std::size_t n = 0;
    for (const auto& f : want) {
        n += static_cast<std::size_t>(f.degree());
    }
    Grid a(n, std::vector<BigRational>(n));
    std::size_t off = 0;
    for (const auto& f : want) {
        const auto size = static_cast<std::size_t>(f.degree());
        for (std::size_t i = 0; i < size; ++i) {
            if (i > 0) {
                a.at(off + i).at(off + i - 1) = integer(1);
            }
            a.at(off + i).at(off + size - 1) = f.coefficient(i).negate();
        }
        off += size;
    }
    if (n > 0) {
        a = hide(std::move(a), moves);
    }
    const auto got = factors_of(a);
    const auto last = minimal_of(a);
    if (!got || !last) {
        return "refused a small matrix";
    }
    if (got->size() != want.size() ||
        !std::ranges::equal(*got, want, [](const auto& x, const auto& y) { return x.is_equal(y); })) {
        return "not the planted invariant factors";
    }
    return holds(last->is_equal(want.empty() ? BigRationalPoly::constant(integer(1)) : want.back()),
                 "not the planted minimal polynomial");
}

auto any_matrix(const Matrix& m) -> fuzz::Verdict {
    const auto got = invariant_factors_int64(m);
    const auto form = rational_canonical_form_int64(m);
    if (!m.is_square()) {
        return holds(!got && !form && got == std::unexpected(MathError::domain_error), "not square");
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow) || got == std::unexpected(MathError::not_implemented),
                     "unexpected error");
    }
    std::vector<BigRationalPoly> factors;
    for (const auto& f : *got) {
        factors.push_back(BigRationalPoly::from_ratpoly(f));
    }
    const auto verdict = check_factors(widen(m), factors);
    if (verdict) {
        return verdict;
    }
    // The canonical form has the same invariant factors.
    if (!form) {
        return std::format("no canonical form: {}", to_string_view(form.error()));
    }
    const auto again = invariant_factors_int64(*form);
    return holds(!again || std::ranges::equal(*again, *got,
                                              [](const RationalPoly& x, const RationalPoly& y) {
                                                  return x.is_equal(y);
                                              }),
                 "the canonical form is not similar");
}

auto diagonal(const std::vector<std::int64_t>& d) -> Matrix {
    std::vector<std::vector<Rational>> rows(d.size(),
                                            std::vector<Rational>(d.size(), Rational::from_int(0)));
    std::size_t i = 0;
    for (auto& row : rows) {
        row.at(i) = Rational::from_int(d.at(i));
        ++i;
    }
    return *Matrix::from_rows(std::move(rows));
}

auto text(const Result<std::vector<RationalPoly>>& r) -> Result<std::vector<std::string>> {
    return r.transform([](const std::vector<RationalPoly>& list) {
        std::vector<std::string> out;
        for (const auto& f : list) {
            out.push_back(f.to_string());
        }
        return out;
    });
}

auto factors_text(const Matrix& m) -> Result<std::vector<std::string>> {
    return text(invariant_factors_int64(m));
}
auto minimal_text(const Matrix& m) -> Result<std::string> {
    return minimal_polynomial_int64(m).transform([](const RationalPoly& p) { return p.to_string(); });
}
auto companion_is_right(const RationalPoly& p) -> fuzz::Verdict {
    const auto c = companion_matrix(p);
    if (p.degree() < 1) {
        return holds(!c && c == std::unexpected(MathError::domain_error), "a companion of a constant");
    }
    if (!c) {
        return holds(c == std::unexpected(MathError::overflow), "unexpected error");
    }
    const auto monic = BigRationalPoly::from_ratpoly(p).divide(
        BigRationalPoly::constant(BigRationalPoly::from_ratpoly(p).leading_coefficient()));
    return holds(characteristic(widen(*c)).is_equal(monic->quotient), "not the characteristic");
}

}  // namespace

auto main() -> int {
    const auto square = fuzz::square_matrices(4, fuzz::small_rationals(5));
    const auto matrices = fuzz::mixed(square, fuzz::Arbitrary<Matrix>::make(), 0.3);
    return fuzz::Suite("fuzz: nimblecas.frobenius", 80)
        .function("invariant_factors_int64", factors_text, matrices)
        .function("minimal_polynomial_int64", minimal_text, matrices)
        .function("rational_canonical_form_int64",
                  [](const Matrix& m) {
                      return rational_canonical_form_int64(m).transform(
                          [](const Matrix& f) { return f.to_string(); });
                  },
                  matrices)
        .function("companion_matrix",
                  [](const RationalPoly& p) {
                      return companion_matrix(p).transform(
                          [](const Matrix& f) { return f.to_string(); });
                  },
                  fuzz::rational_polys(6, fuzz::small_rationals(9)))
        .law("companion", companion_is_right,
             fuzz::mixed(fuzz::rational_polys(5, fuzz::small_rationals(9)),
                         fuzz::Arbitrary<RationalPoly>::make(), 0.3))
        .law("planted", planted,
             fuzz::vectors_of(fuzz::vectors_of(fuzz::integers(-2, 2), 0, 2), 0, 3),
             fuzz::vectors_of(fuzz::integers(0, 97), 0, 8))
        .law("any_matrix", any_matrix, matrices)
        .law("diagonal", [](const std::vector<std::int64_t>& d) { return any_matrix(diagonal(d)); },
             fuzz::vectors_of(fuzz::integers(-3, 3), 1, 5))
        .run();
}
