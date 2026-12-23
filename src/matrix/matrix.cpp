// NimbleCAS dense exact-rational matrices: rank -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

namespace nimblecas {
namespace {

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
