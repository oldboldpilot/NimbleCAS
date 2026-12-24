// Fuzz tests for nimblecas.kronprod (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: the defining formula for each entry, the mixed product rule and the
// inverse operations.

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.kronprod;
import nimblecas.matrix;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

using Grid = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto wide(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

auto entries(const Matrix& m) -> Grid {
    Grid out(m.rows(), std::vector<BigRational>(m.cols()));
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            out.at(i).at(j) = wide(m.at(i, j));
        }
    }
    return out;
}

auto multiply(const Grid& a, const Grid& b) -> Grid {
    Grid out;
    for (const auto& row : a) {
        std::vector<BigRational> next(b.empty() ? 0 : b.front().size());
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

// What a refusal may be for exact work with a budget and int64 results.
auto allowed(MathError e) -> bool {
    return e == MathError::overflow || e == MathError::not_implemented;
}

auto text(const Result<Matrix>& r) -> Result<std::string> {
    return r.transform([](const Matrix& m) { return m.to_string(); });
}

auto product(const Matrix& a, const Matrix& b) -> fuzz::Verdict {
    const auto k = kronecker_product(a, b);
    if (!k) {
        return holds(allowed(k.error()), "unexpected error");
    }
    if (k->rows() != a.rows() * b.rows() || k->cols() != a.cols() * b.cols()) {
        return "wrong shape";
    }
    for (std::size_t i = 0; i < k->rows(); ++i) {
        for (std::size_t j = 0; j < k->cols(); ++j) {
            if (wide(k->at(i, j)) != wide(a.at(i / b.rows(), j / b.cols()))
                                         .multiply(wide(b.at(i % b.rows(), j % b.cols())))) {
                return "wrong entry";
            }
        }
    }
    return fuzz::pass();
}

auto sums(const Matrix& a, const Matrix& b) -> fuzz::Verdict {
    const auto k = kronecker_sum(a, b);
    const auto d = direct_sum(a, b);
    const auto h = hadamard_product(a, b);
    if (!d || d->rows() != a.rows() + b.rows() || d->cols() != a.cols() + b.cols()) {
        return "wrong direct sum";
    }
    for (std::size_t i = 0; i < d->rows(); ++i) {
        for (std::size_t j = 0; j < d->cols(); ++j) {
            const bool first = i < a.rows() && j < a.cols();
            const bool second = i >= a.rows() && j >= a.cols();
            const Rational want = first ? a.at(i, j)
                                  : second ? b.at(i - a.rows(), j - a.cols())
                                           : Rational::from_int(0);
            if (!(d->at(i, j) == want)) {
                return "wrong direct sum entry";
            }
        }
    }
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        if (h || h.error() != MathError::domain_error) {
            return "a Hadamard product of different shapes";
        }
    } else if (h) {
        for (std::size_t i = 0; i < a.rows(); ++i) {
            for (std::size_t j = 0; j < a.cols(); ++j) {
                if (wide(h->at(i, j)) != wide(a.at(i, j)).multiply(wide(b.at(i, j)))) {
                    return "wrong Hadamard entry";
                }
            }
        }
    } else if (!allowed(h.error())) {
        return "unexpected error";
    }
    if (!a.is_square() || !b.is_square()) {
        return holds(!k && k == std::unexpected(MathError::domain_error), "a Kronecker sum of a rectangle");
    }
    if (!k) {
        return holds(allowed(k.error()), "unexpected error");
    }
    const std::size_t n = b.rows();
    for (std::size_t i = 0; i < k->rows(); ++i) {
        for (std::size_t j = 0; j < k->cols(); ++j) {
            BigRational want;
            if (i % n == j % n) {
                want = want.add(wide(a.at(i / n, j / n)));
            }
            if (i / n == j / n) {
                want = want.add(wide(b.at(i % n, j % n)));
            }
            if (wide(k->at(i, j)) != want) {
                return "wrong Kronecker sum entry";
            }
        }
    }
    return fuzz::pass();
}

// vec(A X B) == (B^T kron A) vec(X), and unvec undoes vec.
auto stacking(const Matrix& a, const Matrix& x, std::size_t rows) -> fuzz::Verdict {
    const auto v = vec(x);
    if (!v || v->cols() != 1 || v->rows() != x.rows() * x.cols()) {
        return "wrong vec";
    }
    for (std::size_t i = 0; i < x.rows(); ++i) {
        for (std::size_t j = 0; j < x.cols(); ++j) {
            if (!(v->at(j * x.rows() + i, 0) == x.at(i, j))) {
                return "wrong vec entry";
            }
        }
    }
    const auto back = unvec(*v, x.rows());
    if (x.rows() * x.cols() > 0 && (!back || !(*back == x))) {
        return "unvec does not undo vec";
    }
    const auto other = unvec(a, rows);
    const bool fits = a.cols() == 1 && (a.rows() == 0 || (rows != 0 && a.rows() % rows == 0));
    if (fits != other.has_value()) {
        return "unvec accepts the wrong shapes";
    }
    return holds(!other || a.rows() == 0 || *vec(*other) == a, "vec does not undo unvec");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::matrices(1, 3, 1, 3, fuzz::small_rationals(5));
    const auto matrices = fuzz::mixed(small, fuzz::Arbitrary<Matrix>::make(), 0.3);
    const auto columns = fuzz::mixed(fuzz::matrices(1, 8, 1, 1, fuzz::small_rationals(5)),
                                     fuzz::Arbitrary<Matrix>::make(), 0.3);
    const auto rows = fuzz::mixed(
        fuzz::mapped(fuzz::integers(0, 9), [](std::int64_t v) { return static_cast<std::size_t>(v); }),
        fuzz::one_of(std::vector<std::size_t>{std::numeric_limits<std::size_t>::max()}), 0.1);
    return fuzz::Suite("fuzz: nimblecas.kronprod", 100)
        .function("kronecker_product",
                  [](const Matrix& a, const Matrix& b) { return text(kronecker_product(a, b)); },
                  matrices, matrices)
        .function("kronecker_sum",
                  [](const Matrix& a, const Matrix& b) { return text(kronecker_sum(a, b)); },
                  matrices, matrices)
        .function("direct_sum",
                  [](const Matrix& a, const Matrix& b) { return text(direct_sum(a, b)); },
                  matrices, matrices)
        .function("hadamard_product",
                  [](const Matrix& a, const Matrix& b) { return text(hadamard_product(a, b)); },
                  matrices, matrices)
        .function("vec", [](const Matrix& a) { return text(vec(a)); }, matrices)
        .function("unvec",
                  [](const Matrix& a, std::size_t r) { return text(unvec(a, r)); }, columns, rows)
        .law("product", product, matrices, matrices)
        .law("sums", sums, matrices, matrices)
        .law("stacking", stacking, columns, matrices, rows)
        .run();
}
