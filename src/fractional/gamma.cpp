// Double-double exponential, logarithm and reciprocal Gamma function.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fractional;

import std;
import nimblecas.core;
import nimblecas.doubledouble;
import :gamma;

namespace nimblecas::dd {
namespace {

constexpr DoubleDouble kLn2{0.6931471805599453, 2.3190468138462996e-17};
constexpr DoubleDouble kHalfLog2Pi{0.9189385332046728, -3.878294158067242e-17};

auto number(double v) -> DoubleDouble { return DoubleDouble::from_double(v); }

// a / b for b != 0.
auto over(DoubleDouble a, DoubleDouble b) -> DoubleDouble {
    return a.divide(b).value_or(DoubleDouble{});
}

// B_{2k} / (2k (2k - 1)), the coefficients of Stirling's series.
constexpr std::array<std::pair<double, double>, 12> kStirling{{{1.0, 12.0},
                                                               {-1.0, 360.0},
                                                               {1.0, 1260.0},
                                                               {-1.0, 1680.0},
                                                               {1.0, 1188.0},
                                                               {-691.0, 360360.0},
                                                               {1.0, 156.0},
                                                               {-3617.0, 122400.0},
                                                               {43867.0, 244188.0},
                                                               {-174611.0, 125400.0},
                                                               {77683.0, 5796.0},
                                                               {-236364091.0, 1506960.0}}};

// ln Gamma(z) for z >= 30, where the series is accurate to 1e-32.
auto stirling(DoubleDouble z) -> DoubleDouble {
    DoubleDouble result = z.subtract(number(0.5))
                              .multiply(log(z))
                              .subtract(z)
                              .add(kHalfLog2Pi);
    const DoubleDouble inverse = over(number(1.0), z);
    const DoubleDouble square = inverse.multiply(inverse);
    DoubleDouble power = inverse;
    for (const auto& [numerator, denominator] : kStirling) {
        const DoubleDouble term =
            power.multiply(over(number(numerator), number(denominator)));
        result = result.add(term);
        if (std::abs(term.hi) < 1e-33) {
            break;
        }
        power = power.multiply(square);
    }
    return result;
}

}  // namespace

auto exp(DoubleDouble a) -> DoubleDouble {
    if (a.hi > 709.78) {
        return number(std::numeric_limits<double>::infinity());
    }
    if (a.hi < -708.0) {
        return {};
    }
    const double k = std::nearbyint(a.hi / kLn2.hi);
    const DoubleDouble r = a.subtract(kLn2.multiply(number(k)));
    DoubleDouble term = number(1.0);
    DoubleDouble sum = number(1.0);
    for (int n = 1; n <= 30 && std::abs(term.hi) > 1e-34; ++n) {
        term = over(term.multiply(r), number(n));
        sum = sum.add(term);
    }
    const int shift = static_cast<int>(k);
    return {std::ldexp(sum.hi, shift), std::ldexp(sum.lo, shift)};
}

auto log(DoubleDouble a) -> DoubleDouble {
    // One Newton step on exp(y) = a doubles the digits of the double estimate.
    int shift = 0;
    const double mantissa = std::frexp(a.hi, &shift);
    const DoubleDouble m{mantissa, std::ldexp(a.lo, -shift)};
    const double y = std::log(mantissa);
    const DoubleDouble correction = m.multiply(exp(number(-y))).subtract(number(1.0));
    return number(y).add(correction).add(kLn2.multiply(number(shift)));
}

auto reciprocal_gamma(DoubleDouble z) -> Signed {
    // Gamma(z) = Gamma(z + n) / (z (z+1) ... (z+n-1)); the product is kept in range by moving
    // powers of two into `twos`.
    DoubleDouble product = number(1.0);
    int twos = 0;
    while (z.hi < 30.0) {
        if (z.is_zero()) {
            return {};
        }
        product = product.multiply(z);
        int shift = 0;
        static_cast<void>(std::frexp(product.hi, &shift));
        product = {std::ldexp(product.hi, -shift), std::ldexp(product.lo, -shift)};
        twos += shift;
        z = z.add(number(1.0));
    }
    const int sign = product.hi < 0.0 ? -1 : 1;
    if (sign < 0) {
        product = product.negate();
    }
    return {sign, log(product).add(kLn2.multiply(number(twos))).subtract(stirling(z))};
}

}  // namespace nimblecas::dd
