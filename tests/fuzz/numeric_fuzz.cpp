// Fuzz tests for nimblecas.numeric.
// @author Olumuyiwa Oluwasanmi
//
// Polynomials are built from chosen integer roots, so every finder has a known target, and the
// evaluations are held to the sum of the powers in exact integers.

import std;
import nimblecas.core;
import nimblecas.numeric;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Doubles = std::vector<double>;
using Ints = std::vector<std::int64_t>;

// The coefficients of the product of (x - r), ascending.
[[nodiscard]] auto from_roots(const Ints& roots) -> Doubles {
    Doubles c{1.0};
    for (const std::int64_t r : roots) {
        Doubles next(c.size() + 1, 0.0);
        for (std::size_t i = 0; i < c.size(); ++i) {
            next.at(i) -= static_cast<double>(r) * c.at(i);
            next.at(i + 1) += c.at(i);
        }
        c = next;
    }
    return c;
}

auto values(const Ints& c, std::int64_t x) -> fuzz::Verdict {
    const Doubles d(c.begin(), c.end());
    std::int64_t value = 0;
    std::int64_t slope = 0;
    std::int64_t power = 1;
    std::int64_t lower = 0;
    for (std::size_t k = 0; k < c.size(); ++k) {
        value += c.at(k) * power;
        slope += static_cast<std::int64_t>(k) * c.at(k) * lower;
        lower = power;
        power *= x;
    }
    const auto at = static_cast<double>(x);
    return numeric::eval(d, at) == static_cast<double>(value) &&
                   numeric::eval_derivative(d, at) == static_cast<double>(slope)
               ? fuzz::pass()
               : fuzz::Verdict{"value or derivative"};
}

// Halfway between distinct integers lies no root, so the bracket holds exactly one.
auto found(const Ints& chosen, double tol) -> fuzz::Verdict {
    Ints roots = chosen;
    std::ranges::sort(roots);
    const auto repeated = std::ranges::unique(roots);
    roots.erase(repeated.begin(), repeated.end());
    if (roots.empty()) {
        return fuzz::skip();
    }
    const Doubles c = from_roots(roots);
    const auto target = static_cast<double>(roots.front());
    const auto near = [&](const Result<double>& got) {
        return got && std::abs(*got - target) <= 1e-6;
    };
    if (!near(numeric::bisection(c, target - 0.5, target + 0.5, tol))) {
        return "bisection";
    }
    const auto from_newton = numeric::newton(c, target - 0.01, tol, 200);
    const auto from_secant = numeric::secant(c, target - 0.02, target - 0.01, tol, 200);
    if ((from_newton && !near(from_newton)) || (from_secant && !near(from_secant))) {
        return "newton or secant left for another root";
    }
    const auto all = numeric::durand_kerner(c, 1e-12, 2000);
    if (!all) {
        return "durand_kerner gave up";
    }
    for (const std::int64_t r : roots) {
        const auto want = std::complex<double>(static_cast<double>(r), 0.0);
        if (std::ranges::none_of(*all, [&](std::complex<double> z) {
                return std::abs(z - want) < 1e-6;
            })) {
            return std::format("durand_kerner misses {}", r);
        }
    }
    return fuzz::pass();
}

// A sign change inside the bracket is what bisection promises to find.
auto bracketed(const Doubles& c, double a, double b) -> fuzz::Verdict {
    const auto got = numeric::bisection(c, a, b, 0.0);
    if (!got) {
        return fuzz::skip();
    }
    if (*got < std::min(a, b) || *got > std::max(a, b)) {
        return "outside the bracket";
    }
    const double below = numeric::eval(c, std::nextafter(*got, -1e300));
    const double here = numeric::eval(c, *got);
    const double above = numeric::eval(c, std::nextafter(*got, 1e300));
    return here == 0.0 || below * above <= 0.0 || here * above <= 0.0 || below * here <= 0.0
               ? fuzz::pass()
               : fuzz::Verdict{"no sign change at the answer"};
}

}  // namespace

auto main() -> int {
    const auto wild = fuzz::mixed(
        fuzz::reals(-10.0, 10.0),
        fuzz::one_of(Doubles{0.0, -0.0, 1e-200, -1e-200, 1e200, 1e308, -1e308,
                             std::numeric_limits<double>::infinity(),
                             -std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}),
        0.3);
    const auto coefficients = fuzz::vectors_of(wild, 0, 8);
    const auto iterations = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<int>::min(), 0, 1, 50, std::numeric_limits<int>::max()});
    const auto roots = fuzz::vectors_of(fuzz::integers(-5, 5), 1, 5);

    return fuzz::Suite("fuzz: nimblecas.numeric", 500)
        // Both are plain IEEE arithmetic, so a NaN in gives a NaN out; printed, not judged.
        .function("eval",
                  [](const Doubles& c, double x) { return std::format("{}", numeric::eval(c, x)); },
                  coefficients, wild)
        .function("eval_derivative",
                  [](const Doubles& c, double x) {
                      return std::format("{}", numeric::eval_derivative(c, x));
                  },
                  coefficients, wild)
        .function("newton",
                  [](const Doubles& c, double x, double tol, std::int64_t n) {
                      return numeric::newton(c, x, tol, static_cast<int>(n));
                  },
                  coefficients, wild, wild, iterations)
        .function("bisection",
                  [](const Doubles& c, double a, double b, double tol) {
                      return numeric::bisection(c, a, b, tol);
                  },
                  coefficients, wild, wild, wild)
        .function("secant",
                  [](const Doubles& c, double a, double b, double tol, std::int64_t n) {
                      return numeric::secant(c, a, b, tol, static_cast<int>(n));
                  },
                  coefficients, wild, wild, wild, iterations)
        .function("durand_kerner",
                  [](const Doubles& c, double tol, std::int64_t n) {
                      return numeric::durand_kerner(c, tol, static_cast<int>(n))
                          .transform([](const auto& r) { return r.size(); });
                  },
                  coefficients, wild, iterations)
        .law("values", values, fuzz::vectors_of(fuzz::integers(-9, 9), 0, 8),
             fuzz::integers(-9, 9))
        .law("found", found, roots, fuzz::one_of(Doubles{1e-12, 1e-15}))
        .law("bracketed", bracketed, fuzz::vectors_of(fuzz::reals(-10.0, 10.0), 1, 6),
             fuzz::reals(-10.0, 10.0), fuzz::reals(-10.0, 10.0))
        .run();
}
