// Fuzz tests for nimblecas.scorer (Code Policy Rule 76).
// The laws are the differential equations and the derivatives, by Cauchy's integral.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.scorer;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

// The derivative of an entire function by the trapezoidal rule on a circle around z.
struct Local {
    Complex derivative;
    double size;
};
template <class F>
auto around(F f, Complex z) -> Local {
    constexpr int kPoints = 16;
    const double radius = 0.5 / std::sqrt(1.0 + std::abs(z));
    Local out{};
    for (int k = 0; k < kPoints; ++k) {
        const Complex w = std::polar(1.0, 2.0 * kPi * k / kPoints);
        const Complex v = value(f(z + radius * w));
        out.derivative += v / w;
        out.size = std::max(out.size, std::abs(v));
    }
    out.derivative /= kPoints * radius;
    out.size /= radius;
    return out;
}
auto scorer(Complex z, bool second_kind) -> fuzz::Verdict {
    const auto law = [&](auto f, auto prime, double sign, std::string_view what) -> fuzz::Verdict {
        const Local first = around(f, z);
        const Local second = around(prime, z);
        const Complex v = value(f(z));
        if (!std::isfinite(first.size + second.size) || first.size > 1e280 || second.size > 1e280) {
            return fuzz::skip();
        }
        // f' is the derivative of f, and f'' = z f +- 1/pi.
        const bool holds = std::abs(first.derivative - value(prime(z))) < 1e-13 * first.size && std::abs(second.derivative - z * v - sign / kPi) < 1e-13 * (second.size + std::abs(z * v) + 1.0);
        return holds ? fuzz::pass() : fuzz::Verdict{std::string{what}};
    };
    return second_kind ? law(scorer_hi, scorer_hi_prime, 1.0, "Hi") : law(scorer_gi, scorer_gi_prime, -1.0, "Gi");
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto polar = [](double radius) {
        return fuzz::mapped(fuzz::complex_of(fuzz::reals(0.0, radius), fuzz::reals(-3.2, 3.2)), [](Complex v) { return std::polar(v.real(), v.imag()); });
    };
    const auto z = fuzz::mixed(polar(8.0), polar(70.0), 0.4);
    return fuzz::Suite("fuzz: nimblecas.scorer", 40)
        .function("scorer_gi", [](Complex w) { return scorer(w, false); }, z)
        .function("scorer_gi_prime", [](Complex w) { return scorer(w, false); }, z)
        .function("scorer_hi", [](Complex w) { return scorer(w, true); }, z)
        .function("scorer_hi_prime", [](Complex w) { return scorer(w, true); }, z)
        .function("scorer_gi", scorer_gi, fuzz::mixed(z, any, 0.5))
        .function("scorer_gi_prime", scorer_gi_prime, fuzz::mixed(z, any, 0.5))
        .function("scorer_hi", scorer_hi, fuzz::mixed(z, any, 0.5))
        .function("scorer_hi_prime", scorer_hi_prime, fuzz::mixed(z, any, 0.5))
        .run();
}
