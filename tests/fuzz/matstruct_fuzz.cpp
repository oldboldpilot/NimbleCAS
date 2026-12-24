// Fuzz tests for nimblecas.matstruct.
// @author Olumuyiwa Oluwasanmi
//
// Factorisations multiplied back, positive definiteness against the leading minors of a
// matrix built to have them, and the reduced form against the trace of its powers.

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;
import nimblecas.matstruct;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

[[nodiscard]] auto symmetric(const Matrix& a) -> Result<Matrix> {
    return a.transpose().and_then([&](const Matrix& t) { return a.add(t); });
}

[[nodiscard]] auto product(const Matrix& a, const Matrix& b, const Matrix& c) -> Result<Matrix> {
    return a.multiply(b).and_then([&](const Matrix& ab) { return ab.multiply(c); });
}

auto ldlt(const Matrix& a) -> fuzz::Verdict {
    const auto s = symmetric(a);
    if (!s) {
        return fuzz::skip();
    }
    const auto d = ldlt_decompose(*s);
    if (!d) {
        return fuzz::skip();
    }
    const auto back = d->l.transpose().and_then(
        [&](const Matrix& t) { return product(d->l, d->d, t); });
    if (back && !(*back == *s)) {
        return "L D L' is not A";
    }
    bool positive = true;
    for (std::size_t i = 0; i < d->d.rows(); ++i) {
        positive = positive && d->d.at(i, i).numerator() > 0;
    }
    return is_symmetric_positive_definite(*s) == positive
               ? fuzz::pass()
               : fuzz::Verdict{"disagrees with the pivots"};
}

// G G' with a positive diagonal in G is definite; its Cholesky factor is G.
auto cholesky(const Matrix& a) -> fuzz::Verdict {
    std::vector<std::vector<Rational>> rows(a.rows(), std::vector<Rational>(a.cols()));
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            rows.at(i).at(j) = a.at(i, j);
        }
        const Rational d = a.at(i, i);
        const auto square = d.multiply(d).and_then(
            [](const Rational& q) { return q.add(Rational::from_int(1)); });
        if (!square) {
            return fuzz::skip();
        }
        rows.at(i).at(i) = *square;
    }
    const auto g = Matrix::from_rows(rows);
    if (!g) {
        return fuzz::skip();
    }
    const auto spd = g->transpose().and_then([&](const Matrix& t) { return g->multiply(t); });
    if (!spd) {
        return fuzz::skip();
    }
    if (!is_symmetric_positive_definite(*spd)) {
        return "G G' is not reported definite";
    }
    const auto back = cholesky_exact(*spd);
    if (!back) {
        return back == std::unexpected(MathError::overflow) ? fuzz::skip()
                                                            : fuzz::Verdict{"no factor"};
    }
    return *back == *g ? fuzz::pass() : fuzz::Verdict{"another factor"};
}

auto hessenberg(const Matrix& a) -> fuzz::Verdict {
    const auto h = hessenberg_form(a);
    if (!h) {
        return fuzz::skip();
    }
    for (std::size_t i = 2; i < h->rows(); ++i) {
        for (std::size_t j = 0; j + 1 < i; ++j) {
            if (!h->at(i, j).is_zero()) {
                return "an entry below the subdiagonal";
            }
        }
    }
    const auto trace = [](const Matrix& m) {
        Rational sum;
        for (std::size_t i = 0; i < m.rows(); ++i) {
            const auto next = sum.add(m.at(i, i));
            if (!next) {
                return Result<Rational>{std::unexpected(next.error())};
            }
            sum = *next;
        }
        return Result<Rational>{sum};
    };
    Result<Matrix> pa = a;
    Result<Matrix> ph = *h;
    for (std::size_t k = 0; k < a.rows(); ++k) {
        if (!pa || !ph) {
            return fuzz::skip();
        }
        const auto x = trace(*pa);
        const auto y = trace(*ph);
        if (x && y && !(*x == *y)) {
            return "not similar: traces of a power differ";
        }
        pa = pa->multiply(a);
        ph = ph->multiply(*h);
    }
    return fuzz::pass();
}

// The blocks {{a, b}, {c}}: b has the rows of a and the columns of c, but for one case in four.
[[nodiscard]] auto upper_blocks(const fuzz::Domain<Rational>& entries) -> fuzz::Domain<std::vector<Matrix>> {
    return {.draw = [entries](fuzz::Source& s) {
        const auto matrix = [&](std::size_t rows, std::size_t cols) { return fuzz::matrices(rows, rows, cols, cols, entries).draw(s); };
        const std::array<std::size_t, 4> size{s.below(4), s.below(4), s.below(4), s.below(4)};
        const std::size_t off = s.chance(0.25) ? 1 : 0;
        return std::vector{matrix(size[0], size[1]), matrix(size[0] + off, size[2]), matrix(size[3], size[2])};
    }};
}

auto blocks(const Matrix& a, const Matrix& b, const Matrix& c) -> fuzz::Verdict {
    const std::vector<std::size_t> sizes{a.rows(), c.rows()};
    const auto diag = block_diagonal({a, c});
    if (!diag || !is_block_diagonal(*diag, sizes) || !is_block_upper_triangular(*diag, sizes)) {
        return "block diagonal";
    }
    const auto upper = block_upper_triangular({{a, b}, {c}});
    if (!upper || !is_block_upper_triangular(*upper, sizes)) {
        return "block upper triangular";
    }
    bool above = false;
    for (std::size_t i = 0; i < b.rows(); ++i) {
        for (std::size_t j = 0; j < b.cols(); ++j) {
            above = above || !b.at(i, j).is_zero();
        }
    }
    if (is_block_diagonal(*upper, sizes) == above) {
        return "block diagonal with something above";
    }
    const auto whole = upper->determinant();
    const auto parts = a.determinant().and_then([&](const Rational& x) {
        return c.determinant().and_then([&](const Rational& y) { return x.multiply(y); });
    });
    return !whole || !parts || *whole == *parts ? fuzz::pass()
                                                : fuzz::Verdict{"determinant of the blocks"};
}

}  // namespace

auto main() -> int {
    const auto entries = fuzz::small_rationals(6);
    const auto square = fuzz::square_matrices(3, entries);
    const auto small = fuzz::square_matrices(2, fuzz::rationals());
    const auto four = fuzz::square_matrices(4, fuzz::small_rationals(3));
    const auto two = fuzz::matrices(2, 2, 2, 2, entries);
    const auto any = fuzz::matrices(0, 3, 0, 3, entries);
    const auto lists = fuzz::vectors_of(fuzz::rationals(), 0, 4);
    const auto sizes = fuzz::one_of(std::vector<std::vector<std::size_t>>{
        {}, {1}, {2}, {1, 1}, {2, 1}, {3, 0}, {0, 3}, {std::numeric_limits<std::size_t>::max()},
        {2, std::numeric_limits<std::size_t>::max()}});

    return fuzz::Suite("fuzz: nimblecas.matstruct", 300)
        .function("diagonal", [](const std::vector<Rational>& v) { return diagonal(v); }, lists)
        .function("block_diagonal",
                  [](const Matrix& a, const Matrix& b) { return block_diagonal({a, b}); }, any,
                  any)
        .function("block_upper_triangular",
                  [](const std::vector<Matrix>& m) { return block_upper_triangular({{m.at(0), m.at(1)}, {m.at(2)}}); },
                  upper_blocks(entries))
        .function("is_block_diagonal",
                  [](const Matrix& a, const std::vector<std::size_t>& s) {
                      return is_block_diagonal(a, s);
                  },
                  square, sizes)
        .function("is_block_upper_triangular",
                  [](const Matrix& a, const std::vector<std::size_t>& s) {
                      return is_block_upper_triangular(a, s);
                  },
                  square, sizes)
        .function("is_symmetric_positive_definite",
                  [](const Matrix& a) { return is_symmetric_positive_definite(a); }, any)
        .function("ldlt_decompose",
                  [](const Matrix& a) {
                      return ldlt_decompose(a).transform(
                          [](const LdltDecomposition& d) { return std::pair{d.l, d.d}; });
                  },
                  small)
        .function("cholesky_exact", [](const Matrix& a) { return cholesky_exact(a); }, any)
        .function("hessenberg_form", [](const Matrix& a) { return hessenberg_form(a); }, any)
        .law("ldlt", ldlt, square)
        .law("ldlt_large", ldlt, small)
        .law("cholesky", cholesky, square)
        .law("hessenberg", hessenberg, four)
        .law("blocks", blocks, two, two, two)
        .run();
}
