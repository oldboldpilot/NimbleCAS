// Fuzz tests for nimblecas.cmatrix (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the same matrix algebra on pairs of BigRational, which cannot overflow. The
// predicates are also given matrices built to satisfy them.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

using Pair = std::pair<BigRational, BigRational>;
using Grid = std::vector<std::vector<Pair>>;
using Rows = std::vector<std::vector<Complex>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

auto widen(const Complex& z) -> Pair { return {widen(z.real()), widen(z.imag())}; }

auto widen(const ComplexMatrix& m) -> Grid {
    Grid g(m.rows());
    std::size_t i = 0;
    for (auto& row : g) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            row.push_back(widen(m.at(i, j)));
        }
        ++i;
    }
    return g;
}

auto sum(const Pair& a, const Pair& b) -> Pair {
    return {a.first.add(b.first), a.second.add(b.second)};
}

auto times(const Pair& a, const Pair& b) -> Pair {
    return {a.first.multiply(b.first).subtract(a.second.multiply(b.second)),
            a.first.multiply(b.second).add(a.second.multiply(b.first))};
}

auto product(const Grid& a, const Grid& b, std::size_t cols) -> Grid {
    Grid out;
    for (const auto& row : a) {
        std::vector<Pair> next(cols);
        auto right = b.begin();
        for (const Pair& x : row) {
            std::ranges::transform(next, *right++, next.begin(),
                                   [&](const Pair& acc, const Pair& y) {
                                       return sum(acc, times(x, y));
                                   });
        }
        out.push_back(std::move(next));
    }
    return out;
}

// The transpose of a grid with `cols` columns, conjugated when asked.
auto turned(const Grid& g, std::size_t cols, bool conjugated) -> Grid {
    Grid out(cols);
    for (const auto& row : g) {
        auto target = out.begin();
        for (const Pair& x : row) {
            (target++)->emplace_back(x.first, conjugated ? x.second.negate() : x.second);
        }
    }
    return out;
}

auto is_small(const ComplexMatrix& m) -> bool {
    return std::ranges::all_of(widen(m), [](const auto& row) {
        return std::ranges::all_of(row, [](const Pair& p) {
            const auto limit = BigInt::from_i64(9);
            return p.first.numerator().abs() <= limit && p.first.denominator() <= limit &&
                   p.second.numerator().abs() <= limit && p.second.denominator() <= limit;
        });
    });
}

auto refusal(MathError error, bool small) -> fuzz::Verdict {
    return !small && error == MathError::overflow
               ? fuzz::skip()
               : fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto is(const Result<ComplexMatrix>& r, const Grid& expected, bool small) -> fuzz::Verdict {
    if (!r) {
        return refusal(r.error(), small);
    }
    return holds(widen(*r) == expected, std::format("wrong entries: {}", r->to_string()));
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v && *v != fuzz::Suite::kSkipped) {
            return v;
        }
    }
    return fuzz::pass();
}

auto entrywise(const ComplexMatrix& a, const ComplexMatrix& b, const Complex& s) -> fuzz::Verdict {
    const bool small = is_small(a) && is_small(b) && is_small(*ComplexMatrix::from_rows({{s}}));
    auto scaled = widen(a);
    for (auto& row : scaled) {
        for (Pair& x : row) {
            x = times(x, widen(s));
        }
    }
    auto conjugated = widen(a);
    for (auto& row : conjugated) {
        for (Pair& x : row) {
            x.second = x.second.negate();
        }
    }
    if (const auto v = first_of({is(a.scale(s), scaled, small), is(a.conjugate(), conjugated, small),
                                 is(a.transpose(), turned(widen(a), a.cols(), false), small),
                                 is(a.adjoint(), turned(widen(a), a.cols(), true), small)})) {
        return v;
    }
    const auto add = a.add(b);
    const auto subtract = a.subtract(b);
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        return holds(!add && !subtract && add == std::unexpected(MathError::domain_error),
                     "added different shapes");
    }
    auto plus = widen(a);
    auto minus = widen(a);
    const auto other = widen(b);
    auto p = plus.begin();
    auto m = minus.begin();
    for (const auto& row : other) {
        std::ranges::transform(*p, row, p->begin(), sum);
        std::ranges::transform(*m, row, m->begin(), [](const Pair& x, const Pair& y) {
            return Pair{x.first.subtract(y.first), x.second.subtract(y.second)};
        });
        ++p;
        ++m;
    }
    return first_of({is(add, plus, small), is(subtract, minus, small)});
}

auto multiplication(const ComplexMatrix& a, const ComplexMatrix& b) -> fuzz::Verdict {
    const auto r = a.multiply(b);
    if (a.cols() != b.rows()) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "multiplied mismatched shapes");
    }
    return is(r, product(widen(a), widen(b), b.cols()), is_small(a) && is_small(b));
}

auto predicates(const ComplexMatrix& a) -> fuzz::Verdict {
    const auto hermitian = a.is_hermitian();
    const auto skew = a.is_skew_hermitian();
    const auto unitary = a.is_unitary();
    const auto normal = a.is_normal();
    if (!a.is_square()) {
        return holds(!hermitian && !skew && !unitary && !normal &&
                         hermitian == std::unexpected(MathError::domain_error),
                     "a predicate on a non-square matrix");
    }
    const bool small = is_small(a);
    const auto g = widen(a);
    const auto h = turned(g, a.cols(), true);
    auto negated = g;
    Grid identity(a.rows(), std::vector<Pair>(a.cols()));
    std::size_t i = 0;
    for (auto& row : identity) {
        row.at(i++).first = BigRational::from_int(1);
    }
    for (auto& row : negated) {
        for (Pair& x : row) {
            x = {x.first.negate(), x.second.negate()};
        }
    }
    for (const auto& [found, expected, name] :
         {std::tuple{hermitian, h == g, "hermitian"}, {skew, h == negated, "skew"},
          {unitary, product(h, g, a.cols()) == identity, "unitary"},
          {normal, product(g, h, a.cols()) == product(h, g, a.cols()), "normal"}}) {
        if (!found) {
            const auto v = refusal(found.error(), small);
            if (v && *v != fuzz::Suite::kSkipped) {
                return v;
            }
        } else if (*found != expected) {
            return std::format("is_{} is wrong", name);
        }
    }
    return fuzz::pass();
}

// A + A^H is Hermitian and A - A^H skew; a signed permutation with 3/5 + 4/5 i entries is
// unitary.
auto built(const ComplexMatrix& a, std::int64_t shift) -> fuzz::Verdict {
    if (!a.is_square() || !is_small(a)) {
        return fuzz::skip();
    }
    const auto h = a.adjoint();
    const auto plus = a.add(*h);
    const auto minus = a.subtract(*h);
    const auto n = a.rows();
    const auto unit = Complex::make(*Rational::make(3, 5), *Rational::make(4, 5));
    Rows rows(n, std::vector<Complex>(n));
    std::size_t i = 0;
    for (auto& row : rows) {
        row.at((i + static_cast<std::size_t>(shift)) % n) = i % 2 == 0 ? unit : Complex::i();
        ++i;
    }
    const auto u = ComplexMatrix::from_rows(std::move(rows));
    return holds(plus->is_hermitian().value_or(false) && plus->is_normal().value_or(false) &&
                     minus->is_skew_hermitian().value_or(false) &&
                     minus->is_normal().value_or(false) && u->is_unitary().value_or(false) &&
                     u->is_normal().value_or(false),
                 "a constructed matrix is not recognised");
}

auto shape(const ComplexMatrix& a, std::int64_t rows, std::int64_t cols) -> fuzz::Verdict {
    const auto r = static_cast<std::size_t>(rows);
    const auto c = static_cast<std::size_t>(cols);
    const auto z = ComplexMatrix::zero(r, c);
    const auto id = ComplexMatrix::identity(r);
    if (z.rows() != r || z.cols() != c || id.rows() != r || id.cols() != r ||
        a.is_square() != (a.rows() == a.cols())) {
        return "shape";
    }
    for (std::size_t i = 0; i < r; ++i) {
        for (std::size_t j = 0; j < c; ++j) {
            if (!z.at(i, j).is_zero()) {
                return "zero";
            }
        }
        for (std::size_t j = 0; j < r; ++j) {
            if (!(id.at(i, j) == Complex::from_int(i == j ? 1 : 0))) {
                return "identity";
            }
        }
    }
    std::string text = "[";
    Rows copy(a.rows());
    std::size_t i = 0;
    for (auto& row : copy) {
        text += i == 0 ? "[" : ", [";
        for (std::size_t j = 0; j < a.cols(); ++j) {
            row.push_back(a.at(i, j));
            text += (j == 0 ? "" : ", ") + a.at(i, j).to_string();
        }
        text += "]";
        ++i;
    }
    const auto back = ComplexMatrix::from_rows(std::move(copy));
    return holds(a.to_string() == text + "]" && back && back->is_equal(a), "text or round trip");
}

auto ragged(const std::vector<std::int64_t>& widths) -> fuzz::Verdict {
    Rows rows;
    for (const std::int64_t w : widths) {
        rows.emplace_back(static_cast<std::size_t>(w), Complex::i());
    }
    const bool good = !widths.empty() && widths.front() > 0 &&
                      std::ranges::adjacent_find(widths, std::ranges::not_equal_to{}) ==
                          widths.end();
    const auto m = ComplexMatrix::from_rows(std::move(rows));
    return holds(good ? m && m->rows() == widths.size()
                      : !m && m == std::unexpected(MathError::domain_error),
                 "accepted a bad list, or refused a good one");
}

auto matrices(fuzz::Domain<Rational> part) -> fuzz::Domain<ComplexMatrix> {
    return {.draw = [part](fuzz::Source& s) {
        const std::size_t rows = 1 + s.below(3);
        const std::size_t cols = s.chance(0.7) ? rows : 1 + s.below(3);
        Rows g(rows);
        for (auto& row : g) {
            for (std::size_t j = 0; j < cols; ++j) {
                const auto re = s.chance(0.5) ? Rational{} : part.draw(s);
                const auto im = s.chance(0.5) ? Rational{} : part.draw(s);
                row.push_back(Complex::make(re, im));
            }
        }
        return *ComplexMatrix::from_rows(std::move(g));
    }};
}

}  // namespace

auto main() -> int {
    const auto m = fuzz::mixed(matrices(fuzz::small_rationals(5)), matrices(fuzz::rationals()), 0.2);
    // Entries 0 and 1 make Hermitian and unitary matrices by chance.
    const auto signs = matrices(fuzz::one_of(std::vector<Rational>{
        Rational{}, Rational::from_int(1), Rational::from_int(-1)}));
    const auto scalar = fuzz::mapped(fuzz::vectors_of(fuzz::small_rationals(5), 2, 2),
                                     [](const std::vector<Rational>& v) {
                                         return Complex::make(v.front(), v.back());
                                     });
    return fuzz::Suite("fuzz: nimblecas.cmatrix", 600)
        .law("entrywise", entrywise, m, m, scalar)
        .law("multiplication", multiplication, m, m)
        .law("predicates", predicates, fuzz::mixed(m, signs, 0.5))
        .law("built", built, m, fuzz::integers(0, 3))
        .law("shape", shape, m, fuzz::integers(0, 5), fuzz::integers(0, 5))
        .law("ragged", ragged, fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .run();
}
