// Fuzz tests for nimblecas.bigmatrix (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the definitions: the Leibniz sum for the determinant, the largest
// non-vanishing minor for the rank, and A X = B for a solution.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigmatrix.matrix;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.matrix;
import nimblecas.matrix;

using namespace nimblecas;

namespace {

using Row = std::vector<BigRational>;
using Grid = std::vector<Row>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto entries(const BigMatrix& m) -> Grid {
    Grid g(m.rows());
    std::size_t i = 0;
    for (Row& row : g) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            row.push_back(m.at(i, j));
        }
        ++i;
    }
    return g;
}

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

// Entries far outside int64, with repeated rows so that singular matrices occur.
auto big_matrices(std::size_t max_size) -> fuzz::Domain<BigMatrix> {
    const auto element = fuzz::big_rationals(25);
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t rows = 1 + s.below(max_size);
        const std::size_t cols = s.chance(0.7) ? rows : 1 + s.below(max_size);
        Grid g(rows);
        for (Row& row : g) {
            for (std::size_t j = 0; j < cols; ++j) {
                row.push_back(s.chance(0.3) ? BigRational{} : element.draw(s));
            }
        }
        if (rows > 1 && s.chance(0.3)) {
            g.back() = g.front();
        }
        return BigMatrix::from_rows(std::move(g)).value_or(BigMatrix::identity(1));
    }};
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

auto arithmetic(const BigMatrix& a, const BigMatrix& b, const BigRational& s) -> fuzz::Verdict {
    const auto scaled = a.scale(s);
    auto expected = entries(a);
    for (Row& row : expected) {
        for (BigRational& x : row) {
            x = x.multiply(s);
        }
    }
    if (!scaled || entries(*scaled) != expected) {
        return "scale";
    }
    const auto sum = a.add(b);
    const auto difference = a.subtract(b);
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        if (sum || difference || sum.error() != MathError::domain_error) {
            return "added different shapes";
        }
    } else if (!sum || !difference || entries(*sum) != zip(entries(a), entries(b), false) ||
               entries(*difference) != zip(entries(a), entries(b), true)) {
        return "add or subtract";
    }
    const auto r = a.multiply(b);
    if (a.cols() != b.rows()) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "multiplied mismatched shapes");
    }
    return holds(r && r->rows() == a.rows() && r->cols() == b.cols() &&
                     entries(*r) == product(entries(a), entries(b), b.cols()),
                 "multiply");
}

auto shape(const BigMatrix& a) -> fuzz::Verdict {
    const auto t = a.transpose();
    const auto back = BigMatrix::from_rows(entries(a));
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
    for (const Row& row : entries(a)) {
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
    const auto z = BigMatrix::zero(r, c);
    const auto id = BigMatrix::identity(r);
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
            if (!(id.at(i, j) == BigRational::from_int(i == j ? 1 : 0))) {
                return "identity";
            }
        }
    }
    return fuzz::pass();
}

auto promotion(const Matrix& a) -> fuzz::Verdict {
    const auto big = to_bigmatrix(a);
    if (!big || big->rows() != a.rows() || big->cols() != a.cols()) {
        return "refused";
    }
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            const auto& e = a.at(i, j);
            if (big->at(i, j).numerator() != BigInt::from_i64(e.numerator()) ||
                big->at(i, j).denominator() != BigInt::from_i64(e.denominator())) {
                return "changed an entry";
            }
        }
    }
    return fuzz::pass();
}

auto ragged(const std::vector<std::int64_t>& widths) -> fuzz::Verdict {
    Grid rows;
    for (const std::int64_t w : widths) {
        rows.emplace_back(static_cast<std::size_t>(w), BigRational::from_int(1));
    }
    const bool even = !widths.empty() &&
                      std::ranges::adjacent_find(widths, std::ranges::not_equal_to{}) ==
                          widths.end();
    const auto m = BigMatrix::from_rows(std::move(rows));
    return holds(even ? m && m->rows() == widths.size()
                      : !m && m == std::unexpected(MathError::domain_error),
                 "accepted a bad list, or refused a good one");
}

auto determinant_and_rank(const BigMatrix& a) -> fuzz::Verdict {
    const auto g = entries(a);
    const auto found = a.rank();
    if (found != minor_rank(g, a.cols())) {
        return std::format("rank {} instead of {}", found, minor_rank(g, a.cols()));
    }
    const auto det = a.determinant();
    if (!a.is_square()) {
        return holds(!det && det == std::unexpected(MathError::domain_error), "not square");
    }
    return holds(det && *det == expansion(g, picked(a.cols(), (1U << a.cols()) - 1U)),
                 "determinant");
}

auto solution(const BigMatrix& a, const BigMatrix& b) -> fuzz::Verdict {
    const auto x = a.solve(b);
    if (!a.is_square() || a.rows() != b.rows()) {
        return holds(!x && x == std::unexpected(MathError::domain_error), "solved mismatched shapes");
    }
    if (minor_rank(entries(a), a.cols()) < static_cast<std::int64_t>(a.rows())) {
        return holds(!x && x == std::unexpected(MathError::division_by_zero), "solved a singular system");
    }
    return holds(x && x->rows() == a.cols() && x->cols() == b.cols() &&
                     product(entries(a), entries(*x), b.cols()) == entries(b),
                 "A x != b");
}

}  // namespace

auto main() -> int {
    const auto a = big_matrices(4);
    return fuzz::Suite("fuzz: nimblecas.bigmatrix", 300)
        .law("arithmetic", arithmetic, a, a, fuzz::big_rationals(20))
        .law("shape", shape, a)
        .law("constants", constants, fuzz::integers(0, 6), fuzz::integers(0, 6))
        .law("to_bigmatrix", promotion, fuzz::Arbitrary<Matrix>::make())
        .law("ragged", ragged, fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .law("determinant_and_rank", determinant_and_rank, a)
        .law("solution", solution, a, a)
        .run();
}
