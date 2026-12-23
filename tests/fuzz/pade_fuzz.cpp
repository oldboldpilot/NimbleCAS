// Fuzz tests for nimblecas.pade (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is the definition: Q(0) = 1, deg P <= m, deg Q <= n and Q s - P = O(x^(m+n+1)),
// checked over BigRational.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.pade;
import nimblecas.powerseries;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto approximant(const std::vector<Rational>& c, std::int64_t m, std::int64_t n)
    -> fuzz::Verdict {
    const auto s = PowerSeries::from_coeffs(c, c.size());
    if (!s) {
        return fuzz::skip();
    }
    const auto um = static_cast<std::size_t>(m);
    const auto un = static_cast<std::size_t>(n);
    const auto got = pade(*s, um, un);
    const bool enough = um + un < c.size();
    if (!got) {
        return holds(got.error() != MathError::domain_error || !enough || un > 0,
                     "refused a truncation");
    }
    const auto& [p, q] = *got;
    if (!enough || p.degree() > m || q.degree() > n || !(q.coefficient(0) == Rational::from_int(1))) {
        return "wrong shape";
    }
    const auto series = BigRationalPoly::from_ratpoly(RationalPoly::from_coeffs(c));
    const auto error = BigRationalPoly::from_ratpoly(q).multiply(series).subtract(
        BigRationalPoly::from_ratpoly(p));
    for (std::size_t k = 0; k <= um + un; ++k) {
        if (!error.coefficient(k).is_zero()) {
            return std::format("Q s - P has a term in x^{}", k);
        }
    }
    return fuzz::pass();
}

using Text = std::pair<std::string, std::string>;

auto approximant_text(const std::vector<Rational>& c, std::size_t m, std::size_t n)
    -> Result<Text> {
    return PowerSeries::from_coeffs(c, std::max<std::size_t>(c.size(), 1))
        .and_then([&](const PowerSeries& s) { return pade(s, m, n); })
        .transform([](const auto& r) { return Text{r.first.to_string(), r.second.to_string()}; });
}

}  // namespace

auto main() -> int {
    const auto series = fuzz::mixed(fuzz::vectors_of(fuzz::small_rationals(4), 1, 10),
                                    fuzz::vectors_of(fuzz::rationals(), 1, 8), 0.3);
    const auto longer = fuzz::vectors_of(fuzz::small_rationals(9), 20, 60);
    return fuzz::Suite("fuzz: nimblecas.pade")
        .function("pade", approximant_text, series, fuzz::Arbitrary<std::size_t>::make(),
                  fuzz::Arbitrary<std::size_t>::make())
        .law("approximant", approximant, series, fuzz::integers(0, 5), fuzz::integers(0, 5))
        .law("long_series", approximant, longer, fuzz::integers(0, 10), fuzz::integers(0, 10))
        .run();
}
