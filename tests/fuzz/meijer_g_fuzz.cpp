// Fuzz tests for nimblecas.meijer_g (Code Policy Rule 76).
// The laws are the identities of DLMF 16.19: the reciprocal argument, the factor z^mu, and the relations
// between neighbouring parameters.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.meijer_g;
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

auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(std::abs(a)) || !std::isfinite(std::abs(b)) || !std::isfinite(tolerance)) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag())};
}
using List = std::vector<Complex>;
auto relations(const std::vector<Complex>& upper, const std::vector<Complex>& lower, std::int64_t first, std::int64_t second, Complex shift, Complex z) -> fuzz::Verdict {
    const int m = static_cast<int>(first % (std::ssize(lower) + 1));
    const int n = static_cast<int>(second % (std::ssize(upper) + 1));
    const auto g = [&](const List& a, const List& b) { return value(meijer_g(m, n, a, b, z)); };
    const auto moved = [](List v, bool front, Complex by) {
        (front ? v.front() : v.back()) += by;
        return v;
    };
    const Complex here = g(upper, lower);
    // The integrand has the factors Gamma(b_1 - s) and Gamma(1 - a_1 + s), and 1 / Gamma(a_p - s), 1 / Gamma(1 - b_q + s).
    fuzz::Verdict all = fuzz::skip();
    if (m > 0 && n > 0) {
        all = both(all, cancels({(1.0 - upper.front() + lower.front()) * here, -g(moved(upper, true, -1.0), lower), -g(upper, moved(lower, true, 1.0))}, 1e-13, "a_1 and b_1"));
    }
    if (m > 0 && std::cmp_less(m, lower.size())) {
        all = both(all, cancels({(lower.front() - lower.back()) * here, -g(upper, moved(lower, true, 1.0)), -g(upper, moved(lower, false, 1.0))}, 1e-13, "b_1 and b_q"));
    }
    if (n > 0 && std::cmp_less(n, upper.size())) {
        all = both(all, cancels({(upper.back() - upper.front()) * here, -g(moved(upper, true, -1.0), lower), -g(moved(upper, false, -1.0), lower)}, 1e-13, "a_1 and a_p"));
    }
    // 16.19.2, 16.19.3 and the symmetry in the first group.
    const auto shifted = [&](const List& v) { return v | std::views::transform([&](Complex c) { return c + shift; }) | std::ranges::to<std::vector>(); };
    const Complex factor = power(z, shift);
    all = both(all, cancels({factor * here, -g(shifted(upper), shifted(lower))}, 1e-13, "z^mu"));
    if (n > 0) {
        List longer = lower;
        longer.push_back(0.375);
        List front = upper;
        front.insert(front.begin(), Complex{0.375});
        const auto cancelled = value(meijer_g(m, n + 1, front, longer, z));
        // An equal pair of parameters changes the direction of the loop for p = q only.
        all = both(all, upper.size() == lower.size() ? fuzz::skip() : cancels({here, -cancelled}, 1e-13, "16.19.3"));
    }
    List other = lower;
    std::reverse(other.begin(), other.begin() + m);
    return both(all, cancels({here, -g(upper, other)}, 1e-15, "the symmetry"));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto parameter = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(150), zero), fuzz::complex_of(grid(150), grid(60)), 0.4), fuzz::mapped(whole, [](Complex c) { return 0.5 * c; }), 0.4);
    const auto z = fuzz::mixed(fuzz::complex_of(grid(200), grid(200)), fuzz::complex_of(grid(500), zero), 0.5);
    const auto wild = fuzz::mixed(parameter, any, 0.1);
    return fuzz::Suite("fuzz: nimblecas.meijer_g", 300)
        .function("meijer_g", relations, fuzz::vectors_of(parameter, 1, 2), fuzz::vectors_of(parameter, 1, 3), fuzz::integers(0, 60), fuzz::integers(0, 60), parameter, z)
        .function("meijer_g", [](std::int64_t m, std::int64_t n, const List& a, const List& b, Complex x) { return meijer_g(static_cast<int>(m % (std::ssize(b) + 2)) - 1, static_cast<int>(n % (std::ssize(a) + 2)) - 1, a, b, x); }, fuzz::integers(0, 60), fuzz::integers(0, 60), fuzz::vectors_of(wild, 0, 4),
                  fuzz::vectors_of(wild, 0, 4), fuzz::mixed(z, any, 0.1))
        .run();
}
