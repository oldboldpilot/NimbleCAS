// Fuzz tests for nimblecas.matexp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: the series and the approximant written out here over BigRational, and
// e^N for a nilpotent N, which is the finite series.

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.matexp;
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

auto add_scaled(Grid sum, const Grid& term, const BigRational& c) -> Grid {
    for (auto&& [row, other] : std::views::zip(sum, term)) {
        for (auto&& [v, t] : std::views::zip(row, other)) {
            v = v.add(t.multiply(c));
        }
    }
    return sum;
}

// sum over k < terms of c_k a^k, with c_0 = 1 and c_k = c_{k-1} * step(k).
auto series(const Grid& a, std::int64_t terms, const auto& step, std::int64_t sign) -> Grid {
    Grid sum(a.size(), std::vector<BigRational>(a.size()));
    Grid power = identity(a.size());
    BigRational c = integer(1);
    for (std::int64_t k = 0; k < terms; ++k) {
        if (k > 0) {
            power = multiply(power, a);
            c = c.multiply(step(k)).multiply(integer(sign));
        }
        sum = add_scaled(std::move(sum), power, c);
    }
    return sum;
}

auto factorial_step(std::int64_t k) -> BigRational { return *integer(1).divide(integer(k)); }

// D(a) X == N(a), the defining equation of the [q/q] approximant.
auto is_pade(const Grid& a, std::int64_t q, const Grid& x) -> bool {
    const auto step = [q](std::int64_t k) {
        return *integer(q - k + 1).divide(integer(k * (2 * q - k + 1)));
    };
    return multiply(series(a, q + 1, step, -1), x) == series(a, q + 1, step, 1);
}

auto any_matrix(const Matrix& a, std::int64_t terms, std::size_t q, std::size_t s)
    -> fuzz::Verdict {
    const auto taylor = matrix_exp_taylor(a, terms);
    const auto pade = matrix_exp_pade(a, q);
    const auto scaled = matrix_exp(a, q, s);
    const auto nil = is_nilpotent(a);
    if (!a.is_square()) {
        return holds(!taylor && !pade && !scaled && !nil, "not square");
    }
    const Grid g = entries(a);
    Grid power = identity(g.size());
    for (std::size_t k = 0; k < g.size(); ++k) {
        power = multiply(power, g);
    }
    const bool vanishes = std::ranges::all_of(power, [](const auto& row) {
        return std::ranges::all_of(row, [](const auto& v) { return v.is_zero(); });
    });
    if (!nil || *nil != vanishes) {
        return "wrong nilpotency";
    }
    if (terms < 1) {
        if (taylor || taylor.error() != MathError::domain_error) {
            return "a series of no terms";
        }
    } else if (taylor) {
        // A series of more than 60 terms is too slow to repeat here unless it ends early.
        if (terms <= 60 || vanishes) {
            const auto count = vanishes ? std::min<std::int64_t>(terms, std::ssize(g) + 1) : terms;
            if (entries(*taylor) != series(g, count, factorial_step, 1)) {
                return "wrong series";
            }
        }
    } else if (!allowed(taylor.error())) {
        return "unexpected error";
    }
    if (q == 0) {
        return holds(!pade && !scaled, "an approximant of degree 0");
    }
    const auto may = [](MathError e) { return allowed(e) || e == MathError::domain_error; };
    if (pade) {
        if (!is_pade(g, static_cast<std::int64_t>(q), entries(*pade))) {
            return "wrong approximant";
        }
    } else if (!may(pade.error())) {
        return "unexpected error";
    }
    if (!scaled) {
        return holds(may(scaled.error()), "unexpected error");
    }
    if (s == 0) {
        return holds(pade && *pade == *scaled, "differs from the approximant");
    }
    const auto once = matrix_exp(a, q, s - 1);
    if (s == 1 && !once) {
        return fuzz::pass();
    }
    // exp(a) with s squarings is the square of exp(a / 2) with s - 1.
    const auto half = a.scale(*Rational::make(1, 2));
    const auto inner = half ? matrix_exp(*half, q, s - 1) : half;
    return holds(!inner || multiply(entries(*inner), entries(*inner)) == entries(*scaled),
                 "squaring is wrong");
}

auto nilpotent(const std::vector<std::int64_t>& above, std::size_t n, std::size_t q) -> fuzz::Verdict {
    std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(n, Rational::from_int(0)));
    auto next = above.begin();
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            rows.at(i).at(j) = Rational::from_int(next == above.end() ? 1 : *next++);
        }
    }
    const Matrix a = *Matrix::from_rows(std::move(rows));
    const auto exact = matrix_exp_taylor(a, std::numeric_limits<std::int64_t>::max());
    const auto pade = matrix_exp_pade(a, q);
    const auto scaled = matrix_exp(a, q, 3);
    const auto nil = is_nilpotent(a);
    if (!exact || !pade || !scaled || !nil || !*nil) {
        return "refused a small nilpotent matrix";
    }
    const Grid want = series(entries(a), std::ssize(entries(a)), factorial_step, 1);
    if (entries(*exact) != want) {
        return "wrong exponential";
    }
    return holds(n > 2 * q + 1 || (entries(*pade) == want && entries(*scaled) == want),
                 "the approximant is not exact");
}

}  // namespace

auto main() -> int {
    const auto square = fuzz::square_matrices(3, fuzz::small_rationals(4));
    const auto matrices = fuzz::mixed(square, fuzz::Arbitrary<Matrix>::make(), 0.3);
    constexpr auto most = std::numeric_limits<std::size_t>::max();
    const auto terms = fuzz::mixed(
        fuzz::integers(-1, 14),
        fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(), 201, 1000,
                                               std::numeric_limits<std::int64_t>::max()}),
        0.15);
    const auto sizes = [](std::int64_t high) {
        return fuzz::mixed(
            fuzz::mapped(fuzz::integers(0, high),
                         [](std::int64_t v) { return static_cast<std::size_t>(v); }),
            fuzz::one_of(std::vector<std::size_t>{25, 63, 64, 1'000'000, most}), 0.1);
    };
    return fuzz::Suite("fuzz: nimblecas.matexp", 60)
        .function("is_nilpotent", [](const Matrix& a) { return is_nilpotent(a); }, matrices)
        .function("matrix_exp_taylor",
                  [](const Matrix& a, std::int64_t t) { return text(matrix_exp_taylor(a, t)); },
                  matrices, terms)
        .function("matrix_exp_pade",
                  [](const Matrix& a, std::size_t q) { return text(matrix_exp_pade(a, q)); },
                  matrices, sizes(8))
        .function("matrix_exp",
                  [](const Matrix& a, std::size_t q, std::size_t s) {
                      return text(matrix_exp(a, q, s));
                  },
                  matrices, sizes(5), sizes(5))
        .law("any_matrix", any_matrix, matrices, terms, sizes(5), sizes(4))
        .law("nilpotent", nilpotent, fuzz::vectors_of(fuzz::integers(-3, 3), 0, 6),
             fuzz::mapped(fuzz::integers(1, 4),
                          [](std::int64_t v) { return static_cast<std::size_t>(v); }),
             fuzz::mapped(fuzz::integers(1, 4),
                          [](std::int64_t v) { return static_cast<std::size_t>(v); }))
        .run();
}
