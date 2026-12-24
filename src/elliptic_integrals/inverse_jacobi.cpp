// The inverses of the twelve functions of Jacobi (DLMF 22.15) by Carlson's R_F (19.25.32 to 19.25.34).
// @author Olumuyiwa Oluwasanmi

module nimblecas.elliptic_integrals;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

// The inverse is front R_F(a, b, c).
struct Carlson {
    WideComplex front;
    std::array<WideComplex, 3> of;
};

// What the function does when its argument changes sign.
enum class Reflection { odd, about_the_quarter_period, imaginary_period };

auto one() -> WideComplex { return WideComplex{1.0}; }

// 19.25.33 for sn, sc, sd: x R_F(1, 1 + first x^2, 1 + second x^2).
auto from_zero(const WideComplex& x, const WideComplex& first, const WideComplex& second) -> Carlson {
    const WideComplex square = x * x;
    return {x, {one(), one() + first * square, one() + second * square}};
}
// 19.25.32 for ns, cs, ds: R_F(x^2, x^2 + first, x^2 + second). For an imaginary x, where x^2 is on the cut of R_F, the
// inverse of the reciprocal.
auto from_pole(const WideComplex& x, const WideComplex& first, const WideComplex& second) -> Carlson {
    const WideComplex square = x * x;
    return x.re.is_zero() && !x.is_zero() ? from_zero(one() / x, first, second) : Carlson{one(), {square, square + first, square + second}};
}
// 19.25.34 for the others: sqrt(w) R_F(x^2, 1, 1 + second w) with w = (1 - x^2) / first.
auto from_one(const WideComplex& x, const WideComplex& first, const WideComplex& second) -> Result<Carlson> {
    if (first.is_zero()) {
        return make_error<Carlson>(MathError::domain_error);  // the function is 1 everywhere
    }
    const WideComplex square = x * x;
    const WideComplex w = (one() - square) / first;
    return Carlson{wide_sqrt(w), {square, one(), one() + second * w}};
}

auto carlson_form(JacobiInverse which, const WideComplex& x, const WideComplex& m) -> Result<Carlson> {
    const WideComplex other = one() - m;
    switch (which) {
        case JacobiInverse::sn: return from_zero(x, -one(), -m);
        case JacobiInverse::sc: return from_zero(x, one(), other);
        case JacobiInverse::sd: return from_zero(x, m, -other);
        case JacobiInverse::ns: return from_pole(x, -one(), -m);
        case JacobiInverse::cs: return from_pole(x, one(), other);
        case JacobiInverse::ds: return from_pole(x, m, -other);
        case JacobiInverse::cn: return from_one(x, one(), -m);
        case JacobiInverse::dn: return from_one(x, m, -one());
        case JacobiInverse::cd: return from_one(x, other, m);
        case JacobiInverse::nc: return from_one(x, -one(), other);
        case JacobiInverse::nd: return from_one(x, -m, -other);
        case JacobiInverse::dc: return from_one(x, -other, one());
    }
    return make_error<Carlson>(MathError::domain_error);
}

auto reflection(JacobiInverse which) -> Reflection {
    switch (which) {
        case JacobiInverse::cn:
        case JacobiInverse::cd:
        case JacobiInverse::nc:
        case JacobiInverse::dc:
        case JacobiInverse::cs: return Reflection::about_the_quarter_period;
        case JacobiInverse::dn:
        case JacobiInverse::nd: return Reflection::imaginary_period;
        default: return Reflection::odd;
    }
}

// R_F, or `cut` for an argument on its cut.
auto carlson_first(const std::array<WideComplex, 3>& of, MathError cut) -> Result<WideComplex> {
    if (std::ranges::any_of(of, [](const WideComplex& v) { return v.im.is_zero() && v.re.negative(); })) {
        return make_error<WideComplex>(cut);
    }
    if (std::ranges::count_if(of, [](const WideComplex& v) { return v.is_zero(); }) > 1) {
        return make_error<WideComplex>(MathError::domain_error);  // infinite
    }
    const auto& [a, b, c] = of;
    return wide_carlson_rf(a, b, c);
}

// For a real x and m only a real value counts when `real`.
auto inverse(JacobiInverse which, const WideComplex& x, const WideComplex& m, bool real) -> Result<WideComplex> {
    const MathError cut = real ? MathError::domain_error : MathError::not_implemented;
    const Reflection kind = reflection(which);
    const bool turned = x.re.negative();
    if (real && turned && kind == Reflection::imaginary_period) {
        return make_error<WideComplex>(MathError::domain_error);
    }
    const Result<WideComplex> value = carlson_form(which, turned ? -x : x, m).and_then([&](const Carlson& f) {
        return real && !f.front.im.is_zero() ? make_error<WideComplex>(MathError::domain_error)
                                             : carlson_first(f.of, cut).transform([&](const WideComplex& v) { return f.front * v; });
    });
    if (!turned) {
        return value;
    }
    if (kind == Reflection::odd) {
        return value.transform([](const WideComplex& v) { return -v; });
    }
    // 2 K - u, or u + 2 i K'.
    const bool quarter = kind == Reflection::about_the_quarter_period;
    return zip_results(value, carlson_first({WideComplex{}, quarter ? one() - m : m, one()}, cut)).transform([quarter](const auto& v) {
        const auto& [u, period] = v;
        return quarter ? period.scaled(1) - u : u + WideComplex{-period.im, period.re}.scaled(1);
    });
}

}  // namespace

auto inverse_jacobi(JacobiInverse which, double x, double m) -> Result<double> {
    if (!std::isfinite(x) || !std::isfinite(m)) {
        return make_error<double>(MathError::domain_error);
    }
    return inverse(which, WideComplex{x}, WideComplex{m}, true).and_then([](const WideComplex& v) { return v.re.rounded(); });
}

auto complex_inverse_jacobi(JacobiInverse which, std::complex<double> x, std::complex<double> m) -> Result<std::complex<double>> {
    if (!std::isfinite(x.real()) || !std::isfinite(x.imag()) || !std::isfinite(m.real()) || !std::isfinite(m.imag())) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    return inverse(which, WideComplex{x}, WideComplex{m}, false).and_then([](const WideComplex& v) { return v.rounded(); });
}

}  // namespace nimblecas
