// The implementation of nimblecas.matrix.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.matrix;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;

namespace nimblecas {
namespace {

// A product rows cols that is the size of a vector must not wrap.
[[nodiscard]] auto fits_size(std::size_t rows, std::size_t cols) -> bool {
    return rows == 0 || cols <= std::numeric_limits<std::size_t>::max() / rows;
}

// Row i of a buffer with `cols` entries in each row, from column `from` on.
template <typename T>
[[nodiscard]] auto row_in(std::vector<T>& m, std::size_t cols, std::size_t i, std::size_t from = 0) -> std::span<T> {
    return std::span{m}.subspan(i * cols + from, cols - from);
}
template <typename T>
[[nodiscard]] auto row_in(const std::vector<T>& m, std::size_t cols, std::size_t i) -> std::span<const T> {
    return std::span{m}.subspan(i * cols, cols);
}

// { f(x, y) } for the entries of two matrices of one shape.
template <typename F>
[[nodiscard]] auto entrywise(const std::vector<Rational>& a, const std::vector<Rational>& b, F f) -> Result<std::vector<Rational>> {
    return try_transform(std::views::zip(a, b), [&](const auto& pair) { return f(std::get<0>(pair), std::get<1>(pair)); });
}

// row -= factor pivot
[[nodiscard]] auto subtract_multiple(std::span<Rational> row, std::span<const Rational> pivot, const Rational& factor) -> Result<void> {
    return try_for_each(std::views::zip(row, pivot), [&](const auto& pair) {
        auto& [x, y] = pair;
        return y.multiply(factor).and_then([&](const Rational& t) { return x.subtract(t); }).transform(assign_to(x));
    });
}

// The first row from `from` on with an entry that is not zero in column `col`, nullopt when there is none.
[[nodiscard]] auto pivot_row(const std::vector<Rational>& m, std::size_t cols, std::size_t rows, std::size_t from, std::size_t col) -> std::optional<std::size_t> {
    const auto below = std::views::iota(from, rows);
    const auto found = std::ranges::find_if(below, [&](std::size_t r) { return !row_in(m, cols, r)[col].is_zero(); });
    return found == below.end() ? std::nullopt : std::optional{*found};
}

auto swap_rows(std::vector<Rational>& m, std::size_t cols, std::size_t a, std::size_t b) -> void {
    if (a != b) {
        std::ranges::swap_ranges(row_in(m, cols, a), row_in(m, cols, b));
    }
}

// Reduces the first n columns of a matrix of n rows and `cols` >= n columns to the identity, so that the others become
// A^-1 times what they were. domain_error for a singular A.
[[nodiscard]] auto gauss_jordan(std::vector<Rational>& m, std::size_t n, std::size_t cols) -> Result<void> {
    const auto all = std::views::iota(0UZ, n);
    return try_for_each(all, [&](std::size_t col) {
        const auto found = pivot_row(m, cols, n, col, col);
        if (!found) {
            return make_error<void>(MathError::domain_error);
        }
        swap_rows(m, cols, col, *found);
        const std::span<Rational> pivots = row_in(m, cols, col, col);
        return try_for_each(pivots, [pivot = pivots.front()](Rational& x) { return x.divide(pivot).transform(assign_to(x)); }).and_then([&] {
            return try_for_each(all, [&](std::size_t r) {
                const std::span<Rational> row = row_in(m, cols, r, col);
                const Rational factor = row.front();
                return r == col || factor.is_zero() ? Result<void>{} : subtract_multiple(row, pivots, factor);
            });
        });
    });
}

// [a | b]
[[nodiscard]] auto beside(const std::vector<Rational>& a, std::size_t a_cols, const std::vector<Rational>& b, std::size_t b_cols, std::size_t rows) -> std::vector<Rational> {
    std::vector<Rational> joined;
    joined.reserve(a.size() + b.size());
    for (const std::size_t i : std::views::iota(0UZ, rows)) {
        joined.append_range(row_in(a, a_cols, i));
        joined.append_range(row_in(b, b_cols, i));
    }
    return joined;
}

template <class T>
using Rows = std::vector<std::vector<T>>;

// Eliminates below the pivots of `m` and returns their number, or nothing when `eliminate`,
// which clears one entry of `row` with the pivot row, reports an overflow.
template <class T, class IsZero, class Eliminate>
[[nodiscard]] auto reduce(Rows<T>& m, std::size_t cols, IsZero is_zero, Eliminate eliminate)
    -> std::optional<std::size_t> {
    std::size_t rank = 0;
    for (std::size_t col = 0; col < cols && rank < m.size(); ++col) {
        const auto first = m.begin() + static_cast<std::ptrdiff_t>(rank);
        const auto pivot = std::find_if(first, m.end(), [&](const std::vector<T>& row) {
            return !is_zero(row.at(col));
        });
        if (pivot == m.end()) {
            continue;
        }
        std::iter_swap(first, pivot);
        for (auto row = first + 1; row != m.end(); ++row) {
            if (!is_zero(row->at(col)) && !eliminate(*row, *first, col)) {
                return std::nullopt;
            }
        }
        ++rank;
    }
    return rank;
}

[[nodiscard]] auto rank_over_q(Rows<Rational> m, std::size_t cols) -> std::optional<std::size_t> {
    return reduce(
        m, cols, [](const Rational& r) { return r.is_zero(); },
        [](std::vector<Rational>& row, const std::vector<Rational>& pivot, std::size_t col) {
            const auto factor = row.at(col).divide(pivot.at(col));
            if (!factor) {
                return false;
            }
            for (auto [x, y] : std::views::zip(row, pivot)) {
                const auto term = y.multiply(*factor);
                const auto next = term ? x.subtract(*term) : term;
                if (!next) {
                    return false;
                }
                x = *next;
            }
            return true;
        });
}

[[nodiscard]] auto magnitude_bits(std::int64_t v) -> std::size_t {
    const auto u = static_cast<std::uint64_t>(v);
    return static_cast<std::size_t>(std::bit_width(v < 0 ? 0ULL - u : u));
}

[[nodiscard]] auto is_prime(std::uint64_t n) -> bool {  // n odd, above 2
    for (std::uint64_t d = 3; d * d <= n; d += 2) {
        if (n % d == 0) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] auto residue(std::int64_t v, std::uint64_t p) -> std::uint64_t {
    const std::int64_t r = v % static_cast<std::int64_t>(p);
    return static_cast<std::uint64_t>(r < 0 ? r + static_cast<std::int64_t>(p) : r);
}

[[nodiscard]] auto inverse_mod(std::uint64_t a, std::uint64_t p) -> std::uint64_t {
    std::uint64_t out = 1;
    for (std::uint64_t e = p - 2; e > 0; e >>= 1U, a = a * a % p) {
        if ((e & 1U) != 0) {
            out = out * a % p;
        }
    }
    return out;
}

// p is below 2^31, so no product here reaches 2^63.
[[nodiscard]] auto rank_mod(const Rows<Rational>& m, std::size_t cols, std::uint64_t p)
    -> std::size_t {
    Rows<std::uint64_t> reduced;
    for (const auto& row : m) {
        auto& out = reduced.emplace_back();
        for (const Rational& r : row) {
            out.push_back(residue(r.numerator(), p) *
                          inverse_mod(residue(r.denominator(), p), p) % p);
        }
    }
    const auto rank = reduce(
        reduced, cols, [](std::uint64_t v) { return v == 0; },
        [p](std::vector<std::uint64_t>& row, const std::vector<std::uint64_t>& pivot,
            std::size_t col) {
            const std::uint64_t factor = row.at(col) * inverse_mod(pivot.at(col), p) % p;
            for (auto [x, y] : std::views::zip(row, pivot)) {
                x = (x + (p - factor) * y) % p;
            }
            return true;
        });
    return rank.value_or(0);  // elimination modulo p cannot overflow
}

// Scaling each row by the product of its denominators gives an integer matrix of the same rank
// whose minors are below 2^bits (Hadamard). A non-zero minor of that size has at most bits / 30
// prime divisors above 2^30, so one more prime than that, none dividing a denominator, finds the
// rank: it is the largest rank modulo any of them.
[[nodiscard]] auto rank_over_primes(const Rows<Rational>& m, std::size_t cols) -> std::size_t {
    std::size_t bits = 0;
    for (const auto& row : m) {
        std::size_t widest = 0;
        for (const Rational& r : row) {
            widest = std::max(widest, magnitude_bits(r.numerator()));
            bits += magnitude_bits(r.denominator());
        }
        bits += widest + static_cast<std::size_t>(std::bit_width(cols));
    }
    const std::size_t full = std::min(m.size(), cols);
    std::size_t needed = bits / 30 + 1;
    std::size_t best = 0;
    for (std::uint64_t p = (std::uint64_t{1} << 31) - 1; needed > 0 && best < full; p -= 2) {
        const auto divides_a_denominator = [p](const Rational& r) {
            return residue(r.denominator(), p) == 0;
        };
        if (!is_prime(p) || std::ranges::any_of(m, [&](const auto& row) {
                return std::ranges::any_of(row, divides_a_denominator);
            })) {
            continue;
        }
        best = std::max(best, rank_mod(m, cols, p));
        --needed;
    }
    return best;
}

}  // namespace

auto Matrix::from_rows(std::vector<std::vector<Rational>> rows) -> Result<Matrix> {
    if (rows.empty()) {
        return Matrix{};
    }
    const std::size_t cols = rows.front().size();
    if (std::ranges::any_of(rows, [cols](const std::vector<Rational>& row) { return row.size() != cols; })) {
        return make_error<Matrix>(MathError::domain_error);
    }
    std::vector<Rational> data;
    data.reserve(rows.size() * cols);
    std::ranges::for_each(rows, [&](const std::vector<Rational>& row) { data.append_range(row); });
    return Matrix{rows.size(), cols, std::move(data)};
}

auto Matrix::from_entries(std::size_t rows, std::size_t cols, std::vector<Rational> entries) -> Result<Matrix> {
    if (!fits_size(rows, cols) || entries.size() != rows * cols) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return Matrix{rows, cols, std::move(entries)};
}

auto Matrix::identity(std::size_t n) -> Matrix {
    Matrix out = zero(n, n);
    for (const std::size_t i : std::views::iota(0UZ, n)) {
        row_in(out.data_, n, i)[i] = Rational::from_int(1);
    }
    return out;
}

auto Matrix::zero(std::size_t rows, std::size_t cols) -> Matrix {
    assert(fits_size(rows, cols) && "Matrix::zero dimension too large");
    return Matrix{rows, cols, std::vector<Rational>(rows * cols)};
}

auto Matrix::add(const Matrix& o) const -> Result<Matrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return entrywise(data_, o.data_, [](const Rational& x, const Rational& y) { return x.add(y); }).transform([this](std::vector<Rational> data) { return Matrix{rows_, cols_, std::move(data)}; });
}

auto Matrix::subtract(const Matrix& o) const -> Result<Matrix> {
    if (rows_ != o.rows_ || cols_ != o.cols_) {
        return make_error<Matrix>(MathError::domain_error);
    }
    return entrywise(data_, o.data_, [](const Rational& x, const Rational& y) { return x.subtract(y); }).transform([this](std::vector<Rational> data) { return Matrix{rows_, cols_, std::move(data)}; });
}

auto Matrix::scale(const Rational& s) const -> Result<Matrix> {
    return try_transform(data_, [&](const Rational& x) { return x.multiply(s); }).transform([this](std::vector<Rational> data) { return Matrix{rows_, cols_, std::move(data)}; });
}

auto Matrix::multiply(const Matrix& o) const -> Result<Matrix> {
    if (cols_ != o.rows_) {
        return make_error<Matrix>(MathError::domain_error);
    }
    // The transpose has each column of o in one piece.
    return o.transpose().and_then([&](const Matrix& columns) {
        const auto entry = [&](std::size_t i, std::size_t j) {
            return try_fold(std::views::zip(row_in(data_, cols_, i), row_in(columns.data_, columns.cols_, j)), Rational{}, [](const Rational& sum, const auto& pair) {
                return std::get<0>(pair).multiply(std::get<1>(pair)).and_then([&](const Rational& term) { return sum.add(term); });
            });
        };
        std::vector<Rational> data;
        data.reserve(rows_ * o.cols_);
        return try_for_each(std::views::iota(0UZ, rows_), [&](std::size_t i) {
            return try_for_each(std::views::iota(0UZ, o.cols_), [&](std::size_t j) { return entry(i, j).transform([&](const Rational& x) { data.push_back(x); }); });
        }).transform([&] { return Matrix{rows_, o.cols_, std::move(data)}; });
    });
}

auto Matrix::transpose() const -> Result<Matrix> {
    std::vector<Rational> data;
    data.reserve(data_.size());
    for (const std::size_t j : std::views::iota(0UZ, cols_)) {
        data.append_range(std::views::iota(0UZ, rows_) | std::views::transform([&](std::size_t i) { return at(i, j); }));
    }
    return Matrix{cols_, rows_, std::move(data)};
}

auto Matrix::trace() const -> Result<Rational> {
    if (!is_square()) {
        return make_error<Rational>(MathError::domain_error);
    }
    return try_fold(std::views::iota(0UZ, rows_), Rational{}, [&](const Rational& sum, std::size_t i) { return sum.add(at(i, i)); });
}

auto Matrix::determinant() const -> Result<Rational> {
    if (!is_square()) {
        return make_error<Rational>(MathError::domain_error);
    }
    const std::size_t n = rows_;
    std::vector<Rational> m = data_;
    // The product of the pivots, with a change of sign for each exchange of rows.
    return try_fold(std::views::iota(0UZ, n), Rational::from_int(1), [&](const Rational& product, std::size_t col) -> Result<Rational> {
        const auto found = product.is_zero() ? std::nullopt : pivot_row(m, n, n, col, col);
        if (!found) {
            return Rational{};
        }
        swap_rows(m, n, col, *found);
        const std::span<const Rational> pivots = row_in(m, n, col, col);
        const Rational& pivot = pivots.front();
        return (*found == col ? Result<Rational>{product} : product.negate()).and_then([&](const Rational& sign) { return sign.multiply(pivot); }).and_then([&](const Rational& next) {
            return try_for_each(std::views::iota(col + 1, n), [&](std::size_t r) {
                const std::span<Rational> row = row_in(m, n, r, col);
                return row.front().is_zero() ? Result<void>{} : row.front().divide(pivot).and_then([&](const Rational& factor) { return subtract_multiple(row, pivots, factor); });
            }).transform([&] { return next; });
        });
    });
}

auto Matrix::solve(const Matrix& b) const -> Result<Matrix> {
    if (!is_square() || b.rows_ != rows_) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t cols = cols_ + b.cols_;
    std::vector<Rational> m = beside(data_, cols_, b.data_, b.cols_, rows_);
    return gauss_jordan(m, rows_, cols).transform([&] {
        std::vector<Rational> data;
        data.reserve(b.data_.size());
        std::ranges::for_each(std::views::iota(0UZ, rows_), [&](std::size_t i) { data.append_range(row_in(m, cols, i, cols_)); });
        return Matrix{rows_, b.cols_, std::move(data)};
    });
}

auto Matrix::inverse() const -> Result<Matrix> {
    return is_square() ? solve(identity(rows_)) : make_error<Matrix>(MathError::domain_error);
}

auto Matrix::to_string() const -> std::string {
    std::string out = "[";
    for (const std::size_t i : std::views::iota(0UZ, rows_)) {
        out += i == 0 ? "[" : ", [";
        for (const std::size_t j : std::views::iota(0UZ, cols_)) {
            out += j == 0 ? "" : ", ";
            out += at(i, j).to_string();
        }
        out += ']';
    }
    return out + ']';
}

auto Matrix::rank() const -> std::int64_t {
    if (rows_ == 0 || cols_ == 0) {
        return 0;
    }
    Rows<Rational> m;
    for (std::span<const Rational> rest = data_; !rest.empty(); rest = rest.subspan(cols_)) {
        const auto row = rest.first(cols_);
        m.emplace_back(row.begin(), row.end());
    }
    const auto exact = rank_over_q(m, cols_);
    return static_cast<std::int64_t>(exact ? *exact : rank_over_primes(m, cols_));
}

}  // namespace nimblecas
