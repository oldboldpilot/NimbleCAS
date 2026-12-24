// Fuzz tests for nimblecas.ratint (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is differentiation: g' + h must give the integrand back, over BigRational.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratint;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(const RationalPoly& p) -> BigRationalPoly { return to_bigratpoly(p); }

auto checked(const RationalPoly& a, const RationalPoly& b) -> fuzz::Verdict {
    const auto got = hermite_reduce(a, b);
    if (b.is_zero()) {
        return holds(!got && got == std::unexpected(MathError::division_by_zero), "zero denominator");
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow), "unexpected error");
    }
    const auto gn = big(got->rational_num);
    const auto gd = big(got->rational_den);
    const auto hn = big(got->integrand_num);
    const auto hd = big(got->integrand_den);
    if (gd.is_zero() || hd.is_zero() || hn.degree() >= hd.degree() ||
        hd.gcd(hd.derivative())->degree() > 0) {
        return "the remaining integrand is not proper and square-free";
    }
    // (gn' gd - gn gd') / gd^2 + hn / hd == a / b
    const auto slope = gn.derivative().multiply(gd).subtract(gn.multiply(gd.derivative()));
    const auto square = gd.multiply(gd);
    const auto left = slope.multiply(hd).add(hn.multiply(square)).multiply(big(b));
    return holds(left.is_equal(big(a).multiply(square).multiply(hd)),
                 std::format("the derivative of the result is not ({}) / ({})", a.to_string(),
                             b.to_string()));
}

// Denominators with repeated factors.
auto repeated(const RationalPoly& a, const std::vector<std::int64_t>& roots, std::int64_t squares)
    -> fuzz::Verdict {
    BigRationalPoly b = BigRationalPoly::constant(BigRational::from_int(2));
    for (const std::int64_t r : roots) {
        b = b.multiply(BigRationalPoly::from_coeffs(
            {BigRational::from_int(-r), BigRational::from_int(1)}));
    }
    for (std::int64_t i = 0; i < squares; ++i) {
        b = b.multiply(BigRationalPoly::from_coeffs(
            {BigRational::from_int(1), BigRational::from_int(0), BigRational::from_int(1)}));
    }
    const auto narrow = to_ratpoly(b);
    return narrow ? checked(a, *narrow) : fuzz::skip();
}

auto text(const RationalPoly& a, const RationalPoly& b) -> Result<std::vector<std::string>> {
    return hermite_reduce(a, b).transform([](const HermiteReduction& r) {
        return std::vector{r.rational_num.to_string(), r.rational_den.to_string(),
                           r.integrand_num.to_string(), r.integrand_den.to_string()};
    });
}

}  // namespace

auto main() -> int {
    const auto polys = fuzz::mixed(fuzz::rational_polys(6, fuzz::small_rationals(9)),
                                   fuzz::Arbitrary<RationalPoly>::make(), 0.3);
    return fuzz::Suite("fuzz: nimblecas.ratint", 150)
        .function("hermite_reduce", text, polys, polys)
        .law("derivative", checked, polys, polys)
        .law("repeated", repeated, polys, fuzz::vectors_of(fuzz::integers(-2, 2), 0, 7),
             fuzz::integers(0, 3))
        .run();
}
