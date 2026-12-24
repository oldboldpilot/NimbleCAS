// The implementation of nimblecas.complex.
// @author Olumuyiwa Oluwasanmi

module nimblecas.complex;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

namespace nimblecas {

auto Complex::add(const Complex& o) const -> Result<Complex> {
    return re_.add(o.re_).and_then([&](const auto& re) -> Result<Complex> { return im_.add(o.im_).and_then([&](const auto& im) -> Result<Complex> { return make(re, im); }); });
}

auto Complex::subtract(const Complex& o) const -> Result<Complex> {
    return re_.subtract(o.re_).and_then([&](const auto& re) -> Result<Complex> { return im_.subtract(o.im_).and_then([&](const auto& im) -> Result<Complex> { return make(re, im); }); });
}

auto Complex::multiply(const Complex& o) const -> Result<Complex> {
    // (a + bi)(c + di) = (ac - bd) + (ad + bc)i.
    return re_.multiply(o.re_).and_then([&](const auto& ac) -> Result<Complex> {
        return im_.multiply(o.im_).and_then([&](const auto& bd) -> Result<Complex> {
            return re_.multiply(o.im_).and_then([&](const auto& ad) -> Result<Complex> {
                return im_.multiply(o.re_).and_then([&](const auto& bc) -> Result<Complex> {
                    return ac.subtract(bd).and_then([&](const auto& re) -> Result<Complex> { return ad.add(bc).and_then([&](const auto& im) -> Result<Complex> { return make(re, im); }); });
                });
            });
        });
    });
}

auto Complex::negate() const -> Result<Complex> {
    return re_.negate().and_then([&](const auto& re) -> Result<Complex> { return im_.negate().and_then([&](const auto& im) -> Result<Complex> { return make(re, im); }); });
}

auto Complex::conjugate() const -> Result<Complex> {
    return im_.negate().and_then([&](const auto& im) -> Result<Complex> { return make(re_, im); });
}

auto Complex::norm_squared() const -> Result<Rational> {
    return re_.multiply(re_).and_then([&](const auto& a2) -> Result<Rational> { return im_.multiply(im_).and_then([&](const auto& b2) -> Result<Rational> { return a2.add(b2); }); });
}

auto Complex::divide(const Complex& o) const -> Result<Complex> {
    if (o.is_zero()) {
        return make_error<Complex>(MathError::division_by_zero);
    }
    // Denominator c^2 + d^2 is a positive Rational (o != 0), so the two divides below
    // cannot themselves hit division_by_zero.
    return o.norm_squared().and_then([&](const auto& denom) -> Result<Complex> {
        return re_.multiply(o.re_).and_then([&](const auto& ac) -> Result<Complex> {
            return im_.multiply(o.im_).and_then([&](const auto& bd) -> Result<Complex> {
                return im_.multiply(o.re_).and_then([&](const auto& bc) -> Result<Complex> {
                    return re_.multiply(o.im_).and_then([&](const auto& ad) -> Result<Complex> {
                        // ac + bd
                        return ac.add(bd).and_then([&](const auto& re_num) -> Result<Complex> {
                            // bc - ad
                            return bc.subtract(ad).and_then([&](const auto& im_num) -> Result<Complex> {
                                return re_num.divide(denom).and_then([&](const auto& re) -> Result<Complex> { return im_num.divide(denom).and_then([&](const auto& im) -> Result<Complex> { return make(re, im); }); });
                            });
                        });
                    });
                });
            });
        });
    });
}

auto Complex::reciprocal() const -> Result<Complex> {
    return from_int(1).divide(*this);  // propagates division_by_zero when *this == 0
}

auto Complex::to_string() const -> std::string {
    if (im_.is_zero()) {
        return re_.to_string();  // purely real (covers 0)
    }
    const std::int64_t num = im_.numerator();
    const std::int64_t den = im_.denominator();  // > 0 (canonical Rational)
    if (re_.is_zero()) {
        // Purely imaginary: keep the sign inline, collapsing +/-1 to a bare unit.
        if (den == 1 && num == 1) {
            return "i";
        }
        if (den == 1 && num == -1) {
            return "-i";
        }
        return im_.to_string() + "i";
    }
    // Both parts present: split the imaginary sign out as " + " / " - ".
    const bool negative = num < 0;
    // Unsigned, because -INT64_MIN is not an int64 and a numerator can be INT64_MIN.
    const auto bits = static_cast<std::uint64_t>(num);
    const std::uint64_t mag = negative ? 0ULL - bits : bits;
    std::string term;
    if (den == 1 && mag == 1) {
        term = "i";
    } else if (den == 1) {
        term = std::format("{}i", mag);
    } else {
        term = std::format("{}/{}i", mag, den);
    }
    return std::format("{} {} {}", re_.to_string(), negative ? "-" : "+", term);
}

}  // namespace nimblecas
