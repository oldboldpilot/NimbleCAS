// Implementation of nimblecas.integrate.
// @author Olumuyiwa Oluwasanmi

module nimblecas.integrate;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.ratint;
import nimblecas.rothstein;

namespace nimblecas {

auto integrate_rational(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<RationalIntegral> {
    // Rational part + square-free logarithmic integrand.
    auto hr = hermite_reduce(numerator, denominator);
    if (!hr) {
        return make_error<RationalIntegral>(hr.error());
    }
    RationalIntegral out;
    out.rational_num = std::move(hr->rational_num);
    out.rational_den = std::move(hr->rational_den);
    // Integrate the leftover square-free integrand into logarithms, if any remains.
    if (!hr->integrand_num.is_zero()) {
        auto lp = log_part(hr->integrand_num, hr->integrand_den);
        if (!lp) {
            return make_error<RationalIntegral>(lp.error());
        }
        out.log_terms = std::move(lp->terms);
    }
    return out;
}

auto integrate_rational_extended(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<RationalIntegralExtended> {
    // Rational part + square-free logarithmic integrand.
    auto hr = hermite_reduce(numerator, denominator);
    if (!hr) {
        return make_error<RationalIntegralExtended>(hr.error());
    }
    RationalIntegralExtended out;
    out.rational_num = std::move(hr->rational_num);
    out.rational_den = std::move(hr->rational_den);
    // Integrate the leftover square-free integrand into logarithms, if any remains.
    if (!hr->integrand_num.is_zero()) {
        auto lp = log_part_extended(hr->integrand_num, hr->integrand_den);
        if (!lp) {
            return make_error<RationalIntegralExtended>(lp.error());
        }
        out.log_terms = std::move(lp->rational_terms);
        out.algebraic_log_terms = std::move(lp->algebraic_terms);
    }
    return out;
}

}  // namespace nimblecas
