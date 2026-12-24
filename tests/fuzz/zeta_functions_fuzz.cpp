// Fuzz tests for nimblecas.zeta_functions (Code Policy Rule 76).
// The laws are the functional equations and sums of DLMF 25.11 to 25.15, the Bernoulli polynomials at the
// integers, and the functions of nimblecas.special.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bernoulli_polynomials;
import nimblecas.diophantine;
import nimblecas.special;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.zeta_functions;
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
auto sum_of(const std::vector<Complex>& v) -> Complex { return std::ranges::fold_left(v, Complex{}, std::plus{}); }
auto largest(const std::vector<Complex>& v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, Complex c) { return std::max(m, std::abs(c)); });
}
// 25.11.3 and 25.11.15.
auto hurwitz(Complex s, Complex a, std::int64_t parts) -> fuzz::Verdict {
    const Complex here = value(complex_hurwitz_zeta(s, a));
    const auto next = cancels({here, -value(complex_hurwitz_zeta(s, a + 1.0)), -power(a, -s)}, 1e-14, "a + 1");
    std::vector<Complex> terms;
    const auto m = static_cast<double>(parts);
    for (const std::int64_t k : std::views::iota(std::int64_t{0}, parts)) {
        terms.push_back(value(complex_hurwitz_zeta(s, (a + static_cast<double>(k)) / m)));
    }
    // The rounding of (a + k) / m changes a term by |s| times itself, and much more near a pole of its first power.
    const double loss = 1e-14 * (1.0 + std::abs(s)) * (a.real() > 0.0 ? 1.0 : std::numeric_limits<double>::infinity());
    const Complex scale = power(m, s);
    return both(next, near(sum_of(terms), scale * here, loss * (largest(terms) + std::abs(scale * here)), "the sum of parts"));
}
// 25.11.14 with the polynomials of nimblecas.bernoulli_polynomials, and nimblecas.special at a = 1.
auto known(std::int64_t n, std::int64_t numerator, Complex s) -> fuzz::Verdict {
    const auto a = BigRational::make(BigInt::from_i64(numerator), BigInt::from_i64(16)).value_or(BigRational{});
    const double want = bernoulli_polynomial(n + 1).and_then([&](const BigRationalPoly& p) { return p.evaluate(a); }).transform([](const BigRational& v) { return v.to_double(); }).value_or(std::nan("")) / -static_cast<double>(n + 1);
    const auto got = value(complex_hurwitz_zeta(-static_cast<double>(n), static_cast<double>(numerator) / 16.0));
    const Complex zeta = value(complex_zeta(s));
    return both(near(got, want, 1e-15 * std::abs(want), "Bernoulli"), near(value(complex_hurwitz_zeta(s, 1.0)), zeta, 1e-9 * (std::abs(zeta) + 1e-3), "zeta(s)"));
}
// Li_s(z) + Li_s(-z) = 2^(1 - s) Li_s(z^2) for |arg z| < pi / 2, and nimblecas.special for whole s.
auto squares(Complex s, Complex z) -> fuzz::Verdict {
    const Complex plus = value(polylog_of_order(s, z));
    const Complex minus = value(polylog_of_order(s, -z));
    const Complex square = value(polylog_of_order(s, z * z));
    // Near a cut the rounding of z^2 can move it to the other side, and near 1 it changes the value.
    const bool safe = std::abs(z.imag()) > 1e-3 && std::abs(z.real()) > 1e-3;
    const double size = std::abs(plus) + std::abs(minus) + std::abs(square);
    const double loss = 1e-14 * size * (1.0 + 1.0 / std::abs(1.0 - z * z));
    return safe ? near(plus + minus, power(2.0, 1.0 - s) * square, loss * (1.0 + std::abs(power(2.0, 1.0 - s))), "z^2") : fuzz::skip();
}
auto whole_order(std::int64_t s, Complex z) -> fuzz::Verdict {
    const Complex want = value(complex_polylog(static_cast<int>(s), z));
    return near(value(polylog_of_order(static_cast<double>(s), z)), want, 1e-9 * std::abs(want), "nimblecas.special");
}
// F(x + 1, s) = F(x, s) and F(x, 2 k) + F(-x, 2 k) = -(2 pi i)^(2 k) B_(2 k)(x) / (2 k)! .
auto periodic(std::int64_t numerator, Complex s, std::int64_t k) -> fuzz::Verdict {
    const double x = static_cast<double>(numerator) / 64.0;
    const Complex here = value(periodic_zeta(x, s));
    const bool moved = value(periodic_zeta(x + 3.0, s)) == here || std::isnan(here.real());
    const double real_order = 2.0 * static_cast<double>(k);
    const auto b = periodic_bernoulli(2 * k, BigRational::make(BigInt::from_i64(numerator), BigInt::from_i64(64)).value_or(BigRational{})).transform([](const BigRational& v) { return v.to_double(); }).value_or(std::nan(""));
    const Complex want = -std::pow(2.0 * kPi, real_order) / std::tgamma(real_order + 1.0) * (k % 2 == 0 ? b : -b);
    const Complex both_sides = value(periodic_zeta(x, real_order)) + value(periodic_zeta(-x, real_order));
    return both(moved ? fuzz::pass() : fuzz::Verdict{"the period"}, near(both_sides, want, 1e-14, "Fourier"));
}
// One law of three, as a value takes up to a tenth of a second: a step in a, the polylogarithm, and the even and odd terms.
auto lerch(std::int64_t law, Complex z, Complex s, Complex a) -> fuzz::Verdict {
    if (z == Complex{} || (a.imag() == 0.0 && a.real() <= 1.0 && 2.0 * a.real() == std::round(2.0 * a.real()))) {
        return fuzz::skip();
    }
    const auto phi = [&](Complex x, Complex shift) { return complex_lerch_phi(x, s, shift); };
    const auto first = std::exp(-s * std::log(a));
    const auto agrees = [](Complex got, Complex want, double size, std::string_view what) { return near(got, want, 1e-13 * size, what); };
    if (law == 0) {
        return zip_results(phi(z, a), phi(z, a + 1.0)).transform([&](const auto& v) {
            const Complex rest = z * std::get<1>(v);
            return agrees(std::get<0>(v), first + rest, (1.0 + std::abs(s)) * std::abs(first) + std::abs(rest), "25.14.4");
        }).value_or(fuzz::skip());
    }
    if (law == 1) {
        return zip_results(phi(z, 1.0), polylog_of_order(s, z)).transform([&](const auto& v) { return agrees(z * std::get<0>(v), std::get<1>(v), std::abs(std::get<1>(v)), "Li_s"); }).value_or(fuzz::skip());
    }
    // The square of z is on the same side of the cut for |ph z| < pi / 2.
    if (z.real() <= 0.0 || z.imag() == 0.0) {
        return fuzz::skip();
    }
    return zip_results(phi(z, a), phi(z * z, a / 2.0), phi(z * z, (a + 1.0) / 2.0)).transform([&](const auto& v) {
        const auto& [whole, even, odd] = v;
        const Complex scale = std::pow(Complex{2.0}, -s);
        return agrees(whole, scale * (even + z * odd), (1.0 + std::abs(s)) * std::abs(scale) * (std::abs(even) + std::abs(z * odd)), "the even and odd terms");
    }).value_or(fuzz::skip());
}
// The sum over all characters is phi(f) f^(-s) zeta(s, 1 / f).
auto all_characters(std::int64_t modulus, Complex s) -> fuzz::Verdict {
    const auto f = static_cast<std::uint64_t>(modulus);
    std::vector<Complex> terms;
    for (std::uint64_t k = 0; k < f; ++k) {
        const auto chi = diophantine::dirichlet_character(f, k);
        if (!chi) {
            break;
        }
        terms.push_back(value(dirichlet_l(s, *chi)));
    }
    const auto x = static_cast<double>(modulus);
    const Complex want = static_cast<double>(terms.size()) * power(x, -s) * value(complex_hurwitz_zeta(s, 1.0 / x));
    return near(sum_of(terms), want, 1e-14 * (1.0 + std::abs(s)) * (largest(terms) + std::abs(want)), "the sum over the characters");
}
// 25.15.5 for a primitive character: L(1 - s, chi) = f^(s-1) Gamma(s) (2 pi)^(-s) (e^(-pi i s / 2) + chi(-1) e^(pi i s / 2)) G(chi) L(s, conj chi).
auto functional(std::int64_t modulus, std::int64_t index, Complex s) -> fuzz::Verdict {
    const auto f = static_cast<std::uint64_t>(modulus);
    const auto chi = diophantine::dirichlet_character(f, static_cast<std::uint64_t>(index));
    if (!chi || diophantine::character_conductor(*chi) != Result<std::uint64_t>{f} || f == 1) {
        return fuzz::skip();
    }
    diophantine::DirichletCharacter other = *chi;
    std::ranges::for_each(other.exponents, [&](auto& e) { e = e ? std::optional{(chi->root_order - *e) % chi->root_order} : e; });
    const auto x = static_cast<double>(modulus);
    Complex gauss;
    for (const auto& [a, e] : chi->exponents | std::views::enumerate) {
        gauss += e ? std::polar(1.0, 2.0 * kPi * (static_cast<double>(*e) / static_cast<double>(chi->root_order) + static_cast<double>(a) / x)) : Complex{};
    }
    const double sign = chi->exponents.back().value_or(0) == 0 ? 1.0 : -1.0;
    const Complex turn = std::exp(kI * 0.5 * kPi * s);
    const Complex direct = value(dirichlet_l(s, other));
    const Complex factor = power(x, s - 1.0) / reciprocal_gamma(s) * power(2.0 * kPi, -s) * (1.0 / turn + sign * turn) * gauss;
    const double size = std::abs(factor * direct) * (1.0 + std::abs(s)) + std::abs(power(x, s - 1.0) / reciprocal_gamma(s) * direct) * (std::abs(turn) + 1.0 / std::abs(turn));
    return near(value(dirichlet_l(1.0 - s, *chi)), factor * direct, 1e-14 * size, "1 - s");
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto s = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(300), zero), fuzz::complex_of(grid(200), grid(1000)), 0.5), whole, 0.3);
    const auto a = fuzz::mixed(fuzz::complex_of(grid(200), fuzz::mixed(grid(200), zero, 0.5)), whole, 0.3);
    const auto near_order = fuzz::mixed(fuzz::complex_of(grid(300), fuzz::mixed(grid(200), zero, 0.5)), whole, 0.3);
    const auto z = fuzz::mixed(fuzz::complex_of(grid(200), grid(200)), fuzz::complex_of(grid(1000), grid(60)), 0.4);
    const auto wild = fuzz::mixed(near_order, any, 0.3);
    return fuzz::Suite("fuzz: nimblecas.zeta_functions", 40)
        .function("complex_hurwitz_zeta", hurwitz, s, a, fuzz::integers(1, 4))
        .function("complex_hurwitz_zeta", known, fuzz::integers(0, 20), fuzz::integers(1, 48), near_order)
        .function("polylog_of_order", squares, near_order, z)
        .function("polylog_of_order", whole_order, fuzz::integers(-6, 9), z)
        .function("periodic_zeta", periodic, fuzz::integers(-100, 100), near_order, fuzz::integers(1, 5))
        .function("dirichlet_l", all_characters, fuzz::integers(1, 10), near_order)
        .function("dirichlet_l", functional, fuzz::integers(3, 12), fuzz::integers(1, 9), near_order)
        .function("complex_hurwitz_zeta", complex_hurwitz_zeta, wild, wild)
        .function("complex_lerch_phi", lerch, fuzz::integers(0, 2), fuzz::complex_of(grid(200), grid(200)), fuzz::mixed(fuzz::complex_of(grid(400), grid(400)), whole, 0.3), a)
        .function("complex_lerch_phi", complex_lerch_phi, wild, wild, wild)
        .function("polylog_of_order", polylog_of_order, wild, wild)
        .function("periodic_zeta", periodic_zeta, fuzz::any_real(), wild)
        .function("dirichlet_l", [](Complex order, std::int64_t f, const std::vector<std::int64_t>& e) {
            diophantine::DirichletCharacter chi{static_cast<std::uint64_t>(f), 2, {}};
            std::ranges::for_each(e, [&](std::int64_t v) { chi.exponents.push_back(v < 0 ? std::nullopt : std::optional{static_cast<std::uint64_t>(v)}); });
            return dirichlet_l(order, chi);
        }, wild, fuzz::integers(0, 3), fuzz::vectors_of(fuzz::integers(-1, 1), 0, 3))
        .function("dirichlet_l", [](Complex order, std::int64_t f, std::int64_t index) {
            return diophantine::dirichlet_character(static_cast<std::uint64_t>(f), static_cast<std::uint64_t>(index)).and_then([&](const auto& chi) { return dirichlet_l(order, chi); });
        }, wild, fuzz::integers(0, 9), fuzz::integers(0, 5))
        .run();
}
