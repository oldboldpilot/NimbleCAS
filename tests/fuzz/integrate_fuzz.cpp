// Fuzz tests for nimblecas.integrate.
// @author Olumuyiwa Oluwasanmi
//
// An integral is right when its derivative is the integrand: checked exactly at points away
// from the poles.

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.integrate;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

using Ints = std::vector<std::int64_t>;

[[nodiscard]] auto poly(const Ints& c) -> RationalPoly {
    std::vector<Rational> out;
    for (const std::int64_t v : c) {
        out.push_back(Rational::from_int(v));
    }
    return RationalPoly::from_coeffs(std::move(out));
}

[[nodiscard]] auto at(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    Result<Rational> acc = Rational::from_int(0);
    for (std::int64_t i = p.degree(); i >= 0; --i) {
        acc = acc.and_then([&](const Rational& a) { return a.multiply(x); })
                  .and_then([&](const Rational& a) {
                      return a.add(p.coefficient(static_cast<std::size_t>(i)));
                  });
    }
    return acc;
}

// p'(x) as a value.
[[nodiscard]] auto slope(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return p.derivative().and_then([&](const RationalPoly& d) { return at(d, x); });
}

// (n/d)' + sum c a'/a == p/q at x.
auto derivative_of_integral(const Ints& top, const Ints& roots, std::int64_t where)
    -> fuzz::Verdict {
    const RationalPoly p = poly(top);
    // A denominator with integer roots, repeats allowed, has rational residues.
    RationalPoly q = poly({1});
    for (const std::int64_t r : roots) {
        const auto next = q.multiply(poly({-r, 1}));
        if (!next) {
            return fuzz::skip();
        }
        q = *next;
    }
    const auto got = integrate_rational(p, q);
    const auto extended = integrate_rational_extended(p, q);
    if (!got || !extended) {
        return fuzz::skip();
    }
    if (!extended->algebraic_log_terms.empty() ||
        extended->log_terms.size() != got->log_terms.size() ||
        !extended->rational_num.is_equal(got->rational_num) ||
        !extended->rational_den.is_equal(got->rational_den)) {
        return "the two integrators differ";
    }
    const Rational x = ratio(2 * where + 1, 2);
    const auto n = at(got->rational_num, x);
    const auto d = at(got->rational_den, x);
    const auto dn = slope(got->rational_num, x);
    const auto dd = slope(got->rational_den, x);
    const auto pv = at(p, x);
    const auto qv = at(q, x);
    if (!n || !d || !dn || !dd || !pv || !qv) {
        return fuzz::skip();
    }
    const auto first = dn->multiply(*d);
    const auto second = n->multiply(*dd);
    const auto square = d->multiply(*d);
    if (!first || !second || !square) {
        return fuzz::skip();
    }
    auto sum = first->subtract(*second).and_then(
        [&](const Rational& a) { return a.divide(*square); });
    for (const auto& term : got->log_terms) {
        const auto value = at(term.argument, x);
        const auto rise = slope(term.argument, x);
        if (!sum || !value || !rise) {
            return fuzz::skip();
        }
        sum = term.coefficient.multiply(*rise)
                  .and_then([&](const Rational& a) { return a.divide(*value); })
                  .and_then([&](const Rational& a) { return sum->add(a); });
    }
    const auto want = pv->divide(*qv);
    if (!sum || !want) {
        return fuzz::skip();
    }
    return *sum == *want ? fuzz::pass()
                         : fuzz::Verdict{std::format("derivative {} and integrand {}",
                                                     sum->to_string(), want->to_string())};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto wild = fuzz::one_of(Ints{least, -most, -3, -1, 0, 0, 1, 2, 1000000007, most});
    const auto polynomials = fuzz::mapped(fuzz::vectors_of(wild, 0, 6), poly);
    return fuzz::Suite("fuzz: nimblecas.integrate", 300)
        .function("integrate_rational",
                  [](const RationalPoly& p, const RationalPoly& q) {
                      return integrate_rational(p, q).transform(
                          [](const RationalIntegral& i) { return i.log_terms.size(); });
                  },
                  polynomials, polynomials)
        .function("integrate_rational_extended",
                  [](const RationalPoly& p, const RationalPoly& q) {
                      return integrate_rational_extended(p, q).transform(
                          [](const RationalIntegralExtended& i) {
                              return i.log_terms.size() + i.algebraic_log_terms.size();
                          });
                  },
                  polynomials, polynomials)
        .law("derivative_of_integral", derivative_of_integral,
             fuzz::vectors_of(fuzz::integers(-5, 5), 0, 6),
             fuzz::vectors_of(fuzz::integers(-3, 3), 1, 4), fuzz::integers(-6, 6))
        .run();
}
