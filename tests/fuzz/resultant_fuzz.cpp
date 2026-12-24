// Fuzz tests for nimblecas.resultant (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the definition: the determinant of the Sylvester matrix over BigRational.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.resultant;
import nimblecas.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;

using namespace nimblecas;

namespace {

using Poly = RationalPoly;
using V = std::vector<BigRational>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

using Coeff = Rational;

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

// Coefficients from the leading one down.
auto descending(const Poly& p) -> V {
    V out;
    for (const auto& c : p.coefficients() | std::views::reverse) {
        out.push_back(widen(c));
    }
    return out;
}

auto determinant(std::vector<V> a) -> BigRational {
    BigRational out = BigRational::from_int(1);
    for (std::size_t k = 0; k < a.size(); ++k) {
        std::size_t pivot = k;
        while (pivot < a.size() && a.at(pivot).at(k).is_zero()) {
            ++pivot;
        }
        if (pivot == a.size()) {
            return BigRational{};
        }
        if (pivot != k) {
            std::swap(a.at(pivot), a.at(k));
            out = out.negate();
        }
        out = out.multiply(a.at(k).at(k));
        for (std::size_t r = k + 1; r < a.size(); ++r) {
            const auto f = *a.at(r).at(k).divide(a.at(k).at(k));
            for (std::size_t c = k; c < a.size(); ++c) {
                a.at(r).at(c) = a.at(r).at(c).subtract(f.multiply(a.at(k).at(c)));
            }
        }
    }
    return out;
}

auto sylvester(const V& a, const V& b) -> BigRational {
    if (a.empty() || b.empty()) {
        return BigRational{};
    }
    const auto m = a.size() - 1;
    const auto n = b.size() - 1;
    std::vector<V> rows;
    const auto add = [&](const V& p, std::size_t copies) {
        for (std::size_t shift = 0; shift < copies; ++shift) {
            V row(m + n);
            std::ranges::copy(p, row.begin() + static_cast<std::ptrdiff_t>(shift));
            rows.push_back(std::move(row));
        }
    };
    add(a, n);
    add(b, m);
    return determinant(std::move(rows));
}

auto is(const Result<Coeff>& r, const BigRational& truth, bool small) -> fuzz::Verdict {
    if (!r) {
        return !small && r == std::unexpected(MathError::overflow) ? fuzz::skip()
                         : fuzz::Verdict{std::format("refused: {}", to_string_view(r.error()))};
    }
    return holds(widen(*r) == truth,
                 std::format("{} instead of {}", widen(*r).to_string(), truth.to_string()));
}

auto is_small(const Poly& p) -> bool {
    return p.degree() <= 3 && std::ranges::all_of(p.coefficients(), [](const auto& c) {
               const auto w = widen(c);
               return w.numerator().abs() <= BigInt::from_i64(4) &&
                      w.denominator() <= BigInt::from_i64(2);
           });
}

auto resultants(const Poly& a, const Poly& b) -> fuzz::Verdict {
    return is(resultant_int64(a, b), sylvester(descending(a), descending(b)),
              is_small(a) && is_small(b));
}

// A shared factor makes the resultant 0.
auto shared(const Poly& a, const Poly& b, const Poly& c) -> fuzz::Verdict {
    if (c.degree() < 1) {
        return fuzz::skip();
    }
    const auto x = a.multiply(c);
    const auto y = b.multiply(c);
    if (!x || !y) {
        return fuzz::skip();
    }
    return is(resultant_int64(*x, *y), BigRational{}, is_small(a) && is_small(b) && is_small(c));
}

auto discriminants(const Poly& a) -> fuzz::Verdict {
    const auto r = discriminant_int64(a);
    const auto p = descending(a);
    if (a.degree() <= 1) {
        return is(r, BigRational::from_int(1), true);
    }
    V derivative;
    auto power = static_cast<std::int64_t>(p.size()) - 1;
    for (const BigRational& c : p) {
        if (power > 0) {
            derivative.push_back(c.multiply(BigRational::from_int(power)));
        }
        --power;
    }
    auto truth = *sylvester(p, derivative).divide(p.front());
    if (a.degree() % 4 >= 2) {
        truth = truth.negate();
    }
    return is(r, truth, is_small(a));
}

}  // namespace

auto main() -> int {
    const auto p = fuzz::mixed(fuzz::rational_polys(4, fuzz::small_rationals(4)),
                               fuzz::rational_polys(5, fuzz::rationals()), 0.25);
    return fuzz::Suite("fuzz: nimblecas.resultant", 1500)
        .function("resultant_int64",
                  [](const RationalPoly& x, const RationalPoly& y) { return resultant_int64(x, y); }, p, p)
        .function("discriminant_int64", [](const RationalPoly& x) { return discriminant_int64(x); }, p)
        .law("resultants", resultants, p, p)
        .law("shared", shared, p, p, p)
        .law("discriminants", discriminants, p)
        .run();
}
