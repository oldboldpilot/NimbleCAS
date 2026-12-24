// Implementation of nimblecas.bigresultant.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bigresultant;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

namespace nimblecas {
namespace {

// base^exp for exp >= 0, exact. Infallible: BigRational::multiply only combines magnitudes
// and cannot overflow, so no MathError channel is ever needed (mirrors rat_pow's loop, but
// over the unbounded tier there is nothing to check).
[[nodiscard]] auto big_pow(const BigRational& base, std::int64_t exp) -> BigRational {
    BigRational acc = BigRational::from_int(1);
    for (std::int64_t k = 0; k < exp; ++k) {
        acc = acc.multiply(base);
    }
    return acc;
}

// True when both degrees are odd, i.e. when (-1)^{deg a * deg b} == -1.
[[nodiscard]] auto sign_is_negative(std::int64_t deg_a, std::int64_t deg_b) -> bool {
    return deg_a % 2 != 0 && deg_b % 2 != 0;
}

}  // namespace

auto resultant(const BigRationalPoly& a_in, const BigRationalPoly& b_in) -> Result<BigRational> {
    if (a_in.is_zero() || b_in.is_zero()) {
        return BigRational{};  // 0
    }
    BigRationalPoly a = a_in;
    BigRationalPoly b = b_in;
    BigRational result = BigRational::from_int(1);

    // Arrange deg a >= deg b, paying the (-1)^{deg a * deg b} swap sign once.
    if (a.degree() < b.degree()) {
        if (sign_is_negative(a.degree(), b.degree())) {
            result = result.negate();  // infallible over BigRational
        }
        std::swap(a, b);
    }

    // Euclidean descent: fold each step's sign and lc(b)^{deg a - deg r} into `result`.
    while (b.degree() > 0) {
        auto dm = a.divide(b);  // only fails on a zero divisor, ruled out (deg b > 0)
        if (!dm) {
            return make_error<BigRational>(dm.error());
        }
        const BigRationalPoly r = std::move(dm->remainder);
        if (r.is_zero()) {
            return BigRational{};  // common factor => resultant 0
        }
        if (sign_is_negative(a.degree(), b.degree())) {
            result = result.negate();
        }
        const BigRational factor = big_pow(b.leading_coefficient(), a.degree() - r.degree());
        result = result.multiply(factor);
        a = std::move(b);
        b = r;
    }

    // Base case: b is now a non-zero constant c, and res(a, c) = c^{deg a}.
    const BigRational tail = big_pow(b.coefficient(0), a.degree());
    return result.multiply(tail);
}

auto discriminant(const BigRationalPoly& a) -> Result<BigRational> {
    const std::int64_t n = a.degree();
    if (n <= 1) {
        return BigRational::from_int(1);  // constant / linear: no repeated roots by convention
    }
    const BigRationalPoly deriv = a.derivative();  // infallible over BigRational
    auto res = resultant(a, deriv);
    if (!res) {
        return res;
    }
    // disc = (-1)^{n(n-1)/2} / lc(a) * res(a, a').
    auto quotient = res->divide(a.leading_coefficient());  // lc != 0 (deg a >= 2)
    if (!quotient) {
        return quotient;
    }
    // n(n-1)/2 is odd exactly when n === 2 or 3 (mod 4). Computing the parity directly
    // avoids forming n(n-1), so no overflow guard is needed.
    if (n % 4 >= 2) {
        return quotient->negate();  // infallible over BigRational
    }
    return *quotient;
}

}  // namespace nimblecas
