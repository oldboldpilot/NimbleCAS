// Fuzz tests for nimblecas.matrix (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the definitions over BigRational, which cannot overflow: the Leibniz sum for
// the determinant, the largest non-vanishing minor for the rank, and A X = B for a solution.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

using Row = std::vector<BigRational>;
using Grid = std::vector<Row>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

auto widen(const Matrix& m) -> Grid {
    Grid g(m.rows());
    std::size_t i = 0;
    for (Row& row : g) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            row.push_back(widen(m.at(i, j)));
        }
        ++i;
    }
    return g;
}

// The Leibniz expansion along the first row, over the columns still free.
auto expansion(std::span<const Row> rows, const std::vector<std::size_t>& columns) -> BigRational {
    if (rows.empty()) {
        return BigRational::from_int(1);
    }
    BigRational sum;
    bool minus = false;
    for (const std::size_t c : columns) {
        auto rest = columns;
        std::erase(rest, c);
        auto term = rows.front().at(c).multiply(expansion(rows.subspan(1), rest));
        sum = sum.add(minus ? term.negate() : term);
        minus = !minus;
    }
    return sum;
}

auto picked(std::size_t size, std::uint32_t mask) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t i = 0; i < size; ++i) {
        if ((mask >> i) & 1U) {
            out.push_back(i);
        }
    }
    return out;
}

// The order of the largest non-zero minor.
auto minor_rank(const Grid& g, std::size_t cols) -> std::int64_t {
    std::int64_t best = 0;
    for (std::uint32_t r = 1; r < (1U << g.size()); ++r) {
        for (std::uint32_t c = 1; c < (1U << cols); ++c) {
            if (std::popcount(r) != std::popcount(c) || std::popcount(r) <= best) {
                continue;
            }
            Grid sub;
            for (const std::size_t i : picked(g.size(), r)) {
                sub.push_back(g.at(i));
            }
            if (!expansion(sub, picked(cols, c)).is_zero()) {
                best = std::popcount(r);
            }
        }
    }
    return best;
}

auto product(const Grid& a, const Grid& b, std::size_t cols) -> Grid {
    Grid out;
    for (const Row& row : a) {
        Row next(cols);
        auto right = b.begin();
        for (const BigRational& x : row) {
            std::ranges::transform(next, *right++, next.begin(),
                                   [&](const BigRational& acc, const BigRational& y) {
                                       return acc.add(x.multiply(y));
                                   });
        }
        out.push_back(std::move(next));
    }
    return out;
}

auto is_small(const Matrix& m) -> bool {
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            const auto& e = m.at(i, j);
            if (e.numerator() < -5 || e.numerator() > 5 || e.denominator() > 5) {
                return false;
            }
        }
    }
    return true;
}

auto refusal(MathError error, bool small) -> fuzz::Verdict {
    return !small && error == MathError::overflow
               ? fuzz::skip()
               : fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto is(const Result<Matrix>& r, const Grid& expected, bool small) -> fuzz::Verdict {
    if (!r) {
        return refusal(r.error(), small);
    }
    return holds(widen(*r) == expected, std::format("wrong entries: {}", r->to_string()));
}

auto zip(const Grid& a, const Grid& b, bool minus) -> Grid {
    Grid out = a;
    auto right = b.begin();
    for (Row& row : out) {
        std::ranges::transform(row, *right++, row.begin(),
                               [&](const BigRational& x, const BigRational& y) {
                                   return minus ? x.subtract(y) : x.add(y);
                               });
    }
    return out;
}

auto entrywise(const Matrix& a, const Matrix& b, const Rational& s) -> fuzz::Verdict {
    const bool small = is_small(a) && is_small(b) && s.denominator() < 100 &&
                       s.numerator() > -100 && s.numerator() < 100;
    Grid scaled = widen(a);
    for (Row& row : scaled) {
        for (BigRational& x : row) {
            x = x.multiply(widen(s));
        }
    }
    if (const auto v = is(a.scale(s), scaled, small); v && *v != fuzz::Suite::kSkipped) {
        return v;
    }
    const auto sum = a.add(b);
    const auto difference = a.subtract(b);
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        return holds(!sum && !difference && sum == std::unexpected(MathError::domain_error),
                     "added different shapes");
    }
    for (const auto& v : {is(sum, zip(widen(a), widen(b), false), small),
                          is(difference, zip(widen(a), widen(b), true), small)}) {
        if (v && *v != fuzz::Suite::kSkipped) {
            return v;
        }
    }
    return fuzz::pass();
}

auto multiplication(const Matrix& a, const Matrix& b) -> fuzz::Verdict {
    const auto r = a.multiply(b);
    if (a.cols() != b.rows()) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "multiplied mismatched shapes");
    }
    if (r && (r->rows() != a.rows() || r->cols() != b.cols())) {
        return "wrong shape";
    }
    return is(r, product(widen(a), widen(b), b.cols()), is_small(a) && is_small(b));
}

auto shape(const Matrix& a) -> fuzz::Verdict {
    const auto t = a.transpose();
    const auto back = Matrix::from_rows([&] {
        std::vector<std::vector<Rational>> rows(a.rows());
        std::size_t i = 0;
        for (auto& row : rows) {
            for (std::size_t j = 0; j < a.cols(); ++j) {
                row.push_back(a.at(i, j));
            }
            ++i;
        }
        return rows;
    }());
    std::vector<Rational> entries;
    for (std::size_t k = 0; k < a.rows() * a.cols(); ++k) {
        entries.push_back(a.at(k / a.cols(), k % a.cols()));
    }
    const auto again = Matrix::from_entries(a.rows(), a.cols(), entries);
    entries.push_back(Rational{});
    if (again != a || Matrix::from_entries(a.rows(), a.cols(), entries)) {
        return "from_entries";
    }
    if (!t || t->rows() != a.cols() || t->cols() != a.rows() || !back || !back->is_equal(a) ||
        a.is_square() != (a.rows() == a.cols())) {
        return "shape";
    }
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            if (!(t->at(j, i) == a.at(i, j))) {
                return "transpose";
            }
        }
    }
    std::string text = "[";
    for (const Row& row : widen(a)) {
        text += text.size() == 1 ? "[" : ", [";
        for (auto it = row.begin(); it != row.end(); ++it) {
            text += (it == row.begin() ? "" : ", ") + it->to_string();
        }
        text += "]";
    }
    return holds(a.to_string() == text + "]", "to_string");
}

auto constants(std::int64_t rows, std::int64_t cols) -> fuzz::Verdict {
    const auto r = static_cast<std::size_t>(rows);
    const auto c = static_cast<std::size_t>(cols);
    const auto z = Matrix::zero(r, c);
    const auto id = Matrix::identity(r);
    if (z.rows() != r || z.cols() != c || id.rows() != r || id.cols() != r) {
        return "shape";
    }
    for (std::size_t i = 0; i < r; ++i) {
        for (std::size_t j = 0; j < c; ++j) {
            if (!z.at(i, j).is_zero()) {
                return "zero";
            }
        }
        for (std::size_t j = 0; j < r; ++j) {
            if (!(id.at(i, j) == Rational::from_int(i == j ? 1 : 0))) {
                return "identity";
            }
        }
    }
    return fuzz::pass();
}

auto ragged(const std::vector<std::int64_t>& widths) -> fuzz::Verdict {
    std::vector<std::vector<Rational>> rows;
    for (const std::int64_t w : widths) {
        rows.emplace_back(static_cast<std::size_t>(w), Rational::from_int(1));
    }
    const bool even = std::ranges::adjacent_find(widths, std::ranges::not_equal_to{}) ==
                      widths.end();
    const auto m = Matrix::from_rows(std::move(rows));
    return holds(even ? m && m->rows() == widths.size()
                      : !m && m == std::unexpected(MathError::domain_error),
                 "accepted a ragged list, or refused an even one");
}

auto determinant_and_trace(const Matrix& a) -> fuzz::Verdict {
    const auto det = a.determinant();
    const auto trace = a.trace();
    if (!a.is_square()) {
        return holds(!det && !trace && det == std::unexpected(MathError::domain_error), "not square");
    }
    const auto g = widen(a);
    BigRational diagonal;
    for (std::size_t i = 0; i < a.rows(); ++i) {
        diagonal = diagonal.add(g.at(i).at(i));
    }
    if (trace ? !(widen(*trace) == diagonal) : trace.error() != MathError::overflow) {
        return "trace";
    }
    if (!det) {
        return refusal(det.error(), is_small(a));
    }
    const auto expected =
        expansion(g, picked(a.cols(), (1U << a.cols()) - 1U));
    return holds(widen(*det) == expected,
                 std::format("determinant {} instead of {}", det->to_string(),
                             expected.to_string()));
}

auto rank(const Matrix& a) -> fuzz::Verdict {
    const auto expected = minor_rank(widen(a), a.cols());
    const auto found = a.rank();
    return holds(found == expected, std::format("rank {} instead of {}", found, expected));
}

auto solution(const Matrix& a, const Matrix& b) -> fuzz::Verdict {
    const auto x = a.solve(b);
    if (!a.is_square() || a.rows() != b.rows()) {
        return holds(!x && x == std::unexpected(MathError::domain_error), "solved mismatched shapes");
    }
    const bool singular = minor_rank(widen(a), a.cols()) < static_cast<std::int64_t>(a.rows());
    if (!x) {
        if (x == std::unexpected(MathError::domain_error)) {
            return holds(singular, "called a regular system singular");
        }
        return refusal(x.error(), is_small(a) && is_small(b));
    }
    return holds(!singular && x->rows() == a.cols() && x->cols() == b.cols() &&
                     product(widen(a), widen(*x), b.cols()) == widen(b),
                 "A x != b");
}

auto inversion(const Matrix& a) -> fuzz::Verdict {
    const auto inv = a.inverse();
    if (!a.is_square()) {
        return holds(!inv && inv == std::unexpected(MathError::domain_error), "not square");
    }
    const bool singular = minor_rank(widen(a), a.cols()) < static_cast<std::int64_t>(a.rows());
    if (!inv) {
        if (inv == std::unexpected(MathError::domain_error)) {
            return holds(singular, "called a regular matrix singular");
        }
        return refusal(inv.error(), is_small(a));
    }
    const auto id = widen(Matrix::identity(a.rows()));
    return holds(!singular && product(widen(a), widen(*inv), a.cols()) == id &&
                     product(widen(*inv), widen(a), a.cols()) == id,
                 "not an inverse");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto any = Arbitrary<Matrix>::make();
    const auto small = fuzz::mixed(fuzz::square_matrices(4, fuzz::small_rationals(5)),
                                   fuzz::matrices(1, 4, 1, 4, fuzz::small_rationals(5)), 0.3);
    const auto mostly = fuzz::mixed(small, any, 0.4);
    return fuzz::Suite("fuzz: nimblecas.matrix", 1000)
        .law("entrywise", entrywise, mostly, mostly, fuzz::rationals())
        .law("multiplication", multiplication, mostly, mostly)
        .law("shape", shape, any)
        .law("constants", constants, fuzz::integers(0, 6), fuzz::integers(0, 6))
        .law("ragged", ragged, fuzz::vectors_of(fuzz::integers(0, 3), 1, 4))
        .law("determinant_and_trace", determinant_and_trace, mostly)
        .law("rank", rank, mostly)
        .law("solution", solution, small,
             fuzz::matrices(1, 4, 1, 3, fuzz::small_rationals(5)))
        .law("inversion", inversion, mostly)
        .run();
}
