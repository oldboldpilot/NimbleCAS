// Fuzz tests for nimblecas.singpert.
// @author Olumuyiwa Oluwasanmi
//
// The composite expansion meets both boundary conditions as epsilon goes to 0, is the outer
// plus the inner solution less their common value, and the outer one solves the reduced
// equation a y' + b y = 0.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.singpert;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto matched(std::int64_t a, std::int64_t b, std::int64_t alpha, std::int64_t beta,
             std::int64_t at) -> fuzz::Verdict {
    const auto quarter = [](std::int64_t v) { return ratio(v, 4); };
    const auto y = matched_asymptotic(quarter(a), quarter(b), quarter(alpha), quarter(beta));
    if (!y) {
        return "refused";
    }
    const auto value = [](const Expr& e, double x, double epsilon) {
        return eval_double(e, {{"x", x}, {"epsilon", epsilon}});
    };
    const double q = static_cast<double>(b) / static_cast<double>(a);
    const double al = static_cast<double>(alpha) / 4.0;
    const double be = static_cast<double>(beta) / 4.0;
    const double epsilon = 1e-4;
    const double x = static_cast<double>(at) / 16.0;
    const auto left = value(y->composite, 0.0, epsilon);
    const auto right = value(y->composite, 1.0, epsilon);
    const auto composite = value(y->composite, x, epsilon);
    const auto outer = value(y->outer, x, epsilon);
    const auto inner = value(y->inner, x, epsilon);
    if (!left || !right || !composite || !outer || !inner) {
        return fuzz::skip();
    }
    const double scale = 1e-9 * (1.0 + std::abs(al) + std::abs(be) * std::exp(std::abs(q)));
    if (std::abs(*left - al) > scale || std::abs(*right - be) > scale) {
        return std::format("boundary values {} {}", *left, *right);
    }
    if (std::abs(*outer - be * std::exp(q * (1.0 - x))) > scale ||
        std::abs(*composite - (*outer + *inner - be * std::exp(q))) > scale) {
        return "composite is not outer plus inner less the common value";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    const auto rationals = fuzz::mapped(
        fuzz::one_of(std::vector<std::int64_t>{least, -most, -1, 0, 1, 2, most}),
        [](std::int64_t v) { return Rational::from_int(v); });
    // a is kept moderate so that the boundary layer is thin at the epsilon used.
    return fuzz::Suite("fuzz: nimblecas.singpert", 500)
        .function("matched_asymptotic",
                  [](const Rational& a, const Rational& b, const Rational& c, const Rational& d) {
                      return matched_asymptotic(a, b, c, d).transform(
                          [](const MatchedExpansion& m) { return m.composite.to_string(); });
                  },
                  rationals, rationals, rationals, rationals)
        .law("matched", matched, fuzz::integers(1, 16), fuzz::integers(-16, 16),
             fuzz::integers(-20, 20), fuzz::integers(-20, 20), fuzz::integers(0, 16))
        .run();
}
