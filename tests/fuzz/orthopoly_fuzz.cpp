// Fuzz tests for nimblecas.orthopoly (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is each family's differential equation with its leading coefficient: together
// they fix every other coefficient, without the three-term recurrence that the module uses.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.orthopoly;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto rat(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

enum class Family : std::uint8_t { first, second, legendre, laguerre, physicists, probabilists };

auto leading(Family family, std::int64_t n) -> BigRational {
    BigRational out = rat(1);
    for (std::int64_t k = 1; k <= n; ++k) {
        switch (family) {
            case Family::first: out = out.multiply(rat(k == 1 ? 1 : 2)); break;
            case Family::second:
            case Family::physicists: out = out.multiply(rat(2)); break;
            case Family::legendre: out = *out.multiply(rat(2 * k - 1)).divide(rat(k)); break;
            case Family::laguerre: out = *out.divide(rat(-k)); break;
            case Family::probabilists: break;
        }
    }
    return out;
}

// The coefficients of the solution of the family's equation of order n.
auto solution(Family family, std::int64_t n) -> BigRationalPoly {
    std::vector<BigRational> c(static_cast<std::size_t>(n) + 1);
    c.back() = leading(family, n);
    const auto at = [&](std::int64_t k) -> BigRational& { return c.at(static_cast<std::size_t>(k)); };
    for (std::int64_t k = n - 1; k >= 0; --k) {
        if (family == Family::laguerre) {  // x y'' + (1 - x) y' + n y = 0
            at(k) = *at(k + 1).multiply(rat(-(k + 1) * (k + 1))).divide(rat(n - k));
            continue;
        }
        if (k + 2 > n) {
            continue;  // the other parity vanishes
        }
        const BigRational above = at(k + 2).multiply(rat((k + 2) * (k + 1)));
        std::int64_t factor = 0;
        switch (family) {
            case Family::first: factor = n * n - k * k; break;          // (1-x^2)y'' - x y' + n^2 y
            case Family::second: factor = n * (n + 2) - k * (k + 2); break;
            case Family::legendre: factor = n * (n + 1) - k * (k + 1); break;
            case Family::physicists: factor = 2 * (n - k); break;       // y'' - 2x y' + 2n y
            default: factor = n - k; break;                             // y'' - x y' + n y
        }
        at(k) = *above.negate().divide(rat(factor));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

auto checked(Family family, const Result<RationalPoly>& got, std::int64_t n) -> fuzz::Verdict {
    if (n < 0) {
        return !got && got == std::unexpected(MathError::domain_error)
                   ? fuzz::pass()
                   : fuzz::Verdict{"a negative order was accepted"};
    }
    if (n > 200) {
        return !got && got == std::unexpected(MathError::overflow) ? fuzz::pass()
                                                          : fuzz::Verdict{"a huge order"};
    }
    const BigRationalPoly expected = solution(family, n);
    if (!got) {
        return got == std::unexpected(MathError::overflow) && !to_ratpoly(expected)
                   ? fuzz::pass()
                   : fuzz::Verdict{"refused a polynomial that fits"};
    }
    return to_bigratpoly(*got).is_equal(expected)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("wrong polynomial {}", got->to_string())};
}

}  // namespace

auto main() -> int {
    const auto order = fuzz::mixed(
        fuzz::integers(-3, 80),
        fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(), 1000,
                                               std::numeric_limits<std::int64_t>::max()}),
        0.05);
    const auto law = [](Family family, auto f) {
        return [family, f](std::int64_t n) { return checked(family, f(n), n); };
    };
    return fuzz::Suite("fuzz: nimblecas.orthopoly", 60)
        .function("chebyshev_t", law(Family::first, chebyshev_t), order)
        .function("chebyshev_u", law(Family::second, chebyshev_u), order)
        .function("legendre", law(Family::legendre, legendre), order)
        .function("laguerre", law(Family::laguerre, laguerre), order)
        .function("hermite_phys", law(Family::physicists, hermite_phys), order)
        .function("hermite_prob", law(Family::probabilists, hermite_prob), order)
        .run();
}
