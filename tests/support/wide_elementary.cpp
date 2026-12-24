// Implementation of nimblecas.wide_elementary.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wide_elementary;

import std;
import nimblecas.big_elementary;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using F = ElementaryFunction;

// iz and -iz
auto turned(const WideComplex& z) -> WideComplex { return {-z.im, z.re}; }
auto back(const WideComplex& z) -> WideComplex { return {z.im, -z.re}; }
auto reciprocal(const WideComplex& z) -> WideComplex { return WideComplex{1.0} / z; }
auto one_and(const WideComplex& z) -> WideComplex { return z + WideComplex{1.0}; }

auto area_sine(const WideComplex& z) -> WideComplex {
    // Of the two forms log(z + s) = -log(s - z) the one without a cancellation.
    const WideComplex s = wide_sqrt(one_and(z * z));
    const WideComplex sum = z + s;
    const WideComplex difference = s - z;
    return sum.norm() >= difference.norm() ? wide_log(sum) : -wide_log(difference);
}
auto area_cosine(const WideComplex& z) -> WideComplex { return wide_log(z + wide_sqrt(one_and(z)) * wide_sqrt(z - WideComplex{1.0})); }
auto area_tangent(const WideComplex& z) -> WideComplex { return (wide_log(one_and(z)) - wide_log(one_and(-z))).scaled(-1); }
auto arcsine(const WideComplex& z) -> WideComplex { return back(area_sine(turned(z))); }
auto arctangent(const WideComplex& z) -> WideComplex { return back(area_tangent(turned(z))); }
auto arccosine(const WideComplex& z) -> WideComplex { return WideComplex{wide_pi().scaled(-1)} - arcsine(z); }

}  // namespace

auto wide_elementary(ElementaryFunction f, const WideComplex& z) -> std::optional<WideComplex> {
    switch (f) {
        case F::exp: return wide_exp(z);
        case F::expm1: return wide_exp(z) - WideComplex{1.0};
        case F::log: return wide_log(z);
        case F::log1p: return wide_log(one_and(z));
        case F::sqrt: return wide_sqrt(z);
        case F::cbrt: return wide_pow(z, WideComplex{WideReal::ratio(1, 3)});
        case F::sin: return wide_sin(z);
        case F::cos: return wide_cos(z);
        case F::tan: return wide_sin(z) / wide_cos(z);
        case F::cot: return wide_cos(z) / wide_sin(z);
        case F::sec: return reciprocal(wide_cos(z));
        case F::csc: return reciprocal(wide_sin(z));
        case F::sinh: return back(wide_sin(turned(z)));
        case F::cosh: return wide_cos(turned(z));
        case F::tanh: return back(wide_sin(turned(z))) / wide_cos(turned(z));
        case F::coth: return wide_cos(turned(z)) / back(wide_sin(turned(z)));
        case F::sech: return reciprocal(wide_cos(turned(z)));
        case F::csch: return reciprocal(back(wide_sin(turned(z))));
        case F::asin: return arcsine(z);
        case F::acos: return arccosine(z);
        case F::atan: return arctangent(z);
        case F::acot: return arctangent(reciprocal(z));
        case F::asec: return arccosine(reciprocal(z));
        case F::acsc: return arcsine(reciprocal(z));
        case F::asinh: return area_sine(z);
        case F::acosh: return area_cosine(z);
        case F::atanh: return area_tangent(z);
        case F::acoth: return area_tangent(reciprocal(z));
        case F::asech: return area_cosine(reciprocal(z));
        case F::acsch: return area_sine(reciprocal(z));
        case F::sin_pi: return wide_sin_pi(z);
        case F::cos_pi: {
            const WideSinCos t = wide_sincos_pi(z.re);
            const WideReal y = wide_pi() * z.im;
            return WideComplex{t.cos * wide_cosh(y), -(t.sin * wide_sinh(y))};
        }
    }
    return std::nullopt;
}

auto is_rounded(std::complex<double> v, const WideComplex& w) -> bool {
    const auto part = [&](double got, const WideReal& want) { return got == want.to_double() || (got == 0.0 && want.exponent() < std::max<std::int64_t>(w.exponent(), 0) - 200); };
    return part(v.real(), w.re) && part(v.imag(), w.im);
}

}  // namespace nimblecas
