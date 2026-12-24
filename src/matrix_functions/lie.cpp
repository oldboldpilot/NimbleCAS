// Implementation of nimblecas.matrix_functions.lie.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matrix_functions.lie;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.ratpoly;
import nimblecas.matrix;

namespace nimblecas {

namespace {

// A series in the free associative algebra, holding for a word of length n its coefficient
// times n!, an integer. int64 suffices up to degree kMaxBchDegree.
using Series = std::map<std::string, std::int64_t>;

[[nodiscard]] auto choose(std::size_t n, std::size_t k) -> std::int64_t {
    std::int64_t out = 1;
    for (std::size_t i = 1; i <= k; ++i) {
        out = out * static_cast<std::int64_t>(n - k + i) / static_cast<std::int64_t>(i);
    }
    return out;
}

[[nodiscard]] auto series_product(const Series& a, const Series& b, std::size_t degree) -> Series {
    Series out;
    for (const auto& [u, x] : a) {
        for (const auto& [v, y] : b) {
            if (u.size() + v.size() <= degree) {
                const std::string word = u + v;
                out[word] += x * y * choose(word.size(), u.size());
            }
        }
    }
    return out;
}

[[nodiscard]] auto bracket(const Matrix& a, const Matrix& b) -> Result<Matrix> { return a.multiply(b) - b.multiply(a); }

}  // namespace

auto bch_series(std::size_t max_degree) -> Result<std::vector<std::vector<LieTerm>>> {
    using Out = std::vector<std::vector<LieTerm>>;
    if (max_degree == 0 || max_degree > kMaxBchDegree) {
        return make_error<Out>(MathError::domain_error);
    }
    // W = e^X e^Y - 1.
    Series w;
    for (std::size_t i = 0; i <= max_degree; ++i) {
        for (std::size_t j = 0; i + j <= max_degree; ++j) {
            if (i + j > 0) {
                w.emplace(std::string(i, 'X') + std::string(j, 'Y'), choose(i + j, i));
            }
        }
    }
    // Z = log(1 + W), times the least common multiple of 1 .. kMaxBchDegree.
    constexpr std::int64_t kScale = 2520;
    Series z;
    Series power = w;
    for (std::size_t k = 1; k <= max_degree; ++k) {
        const std::int64_t c = (k % 2 == 1 ? kScale : -kScale) / static_cast<std::int64_t>(k);
        for (const auto& [word, x] : power) {
            z[word] += x * c;
        }
        if (k < max_degree) {
            power = series_product(power, w, max_degree);
        }
    }
    // Dynkin: a Lie element of degree d is 1/d times the bracketing of its words.
    std::vector<std::map<std::string, std::int64_t>> lie(max_degree);
    for (const auto& [word, x] : z) {
        std::string key = word;
        std::int64_t c = x;
        if (key.size() >= 2) {
            auto last = key.back();
            auto before = key.at(key.size() - 2);
            if (last == before) {
                continue;
            }
            if (before == 'Y') {
                key.replace(key.size() - 2, 2, "XY");
                c = -c;
            }
        }
        lie.at(word.size() - 1)[key] += c;
    }
    std::int64_t factorial = 1;
    return try_transform(std::views::iota(std::int64_t{1}, std::ssize(lie) + std::int64_t{1}), [&](std::int64_t d) {
        factorial *= d;
        const auto below = BigInt::from_i64(kScale * factorial * d);
        const auto occurs = [](const auto& entry) { return entry.second != 0; };
        return try_transform(lie.at(static_cast<std::size_t>(d - 1)) | std::views::filter(occurs), [&](const auto& entry) {
            return BigRational::make(BigInt::from_i64(entry.second), below).transform([&](BigRational q) { return LieTerm{.word = entry.first, .coefficient = std::move(q)}; });
        });
    });
}

auto bch_matrices(const Matrix& x, const Matrix& y, std::size_t max_degree)
    -> Result<std::vector<Matrix>> {
    if (!x.is_square() || !y.is_square() || x.rows() != y.rows() || x.rows() == 0) {
        return make_error<std::vector<Matrix>>(MathError::domain_error);
    }
    // Words share suffixes, whose brackets are computed once.
    std::map<std::string, Matrix> memo{{"X", x}, {"Y", y}};
    const auto value = [&](const std::string& word) {
        return try_for_each(std::views::iota(2UZ, std::max(word.size(), 1UZ) + 1), [&](std::size_t length) {
            const std::string suffix = word.substr(word.size() - length);
            return memo.contains(suffix) ? Result<void>{} : bracket(suffix.front() == 'X' ? x : y, memo.at(suffix.substr(1))).transform([&](Matrix m) { memo.emplace(suffix, std::move(m)); });
        }).transform([&] { return memo.at(word); });
    };
    const auto coefficient = [](const LieTerm& term) { return to_ratpoly(BigRationalPoly::constant(term.coefficient)).transform([](const RationalPoly& c) { return c.coefficient(0); }); };
    return bch_series(max_degree).and_then([&](const std::vector<std::vector<LieTerm>>& series) {
        return try_transform(series, [&](const std::vector<LieTerm>& degree) {
            return try_fold(degree, Matrix::zero(x.rows(), x.rows()), [&](const Matrix& sum, const LieTerm& term) {
                return zip_results(coefficient(term), value(term.word)).and_then(unpacked([&](const Rational& c, const Matrix& m) { return sum + m.scale(c); }));
            });
        });
    });
}

}  // namespace nimblecas
