// Fuzz tests for nimblecas.incomplete_gamma (Code Policy Rule 76).
// The laws are recurrences and connection formulas of DLMF 6 and 8. The arguments are multiples of 1/64, so
// that a + 1 and 1 - x are exact, and each law is compared relative to its largest term.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.incomplete_gamma;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

constexpr Complex kI{0.0, 1.0};

struct Term {
    Complex value;
    double loss = 1.0;  // the factor on the rounding of elementary functions of the test itself
};
// The terms add up to 0. Without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Term> terms, std::string_view what) -> fuzz::Verdict {
    Complex sum;
    double scale = 0.0;
    for (const Term& t : terms) {
        if (!std::isfinite(std::abs(t.value)) || std::abs(t.value) > 1e290) {
            return fuzz::skip();
        }
        sum += t.value;
        scale += std::abs(t.value) * t.loss;
    }
    return scale < 1e-280 || std::abs(sum) <= 1e-14 * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }

// z^a exp(s z), rounded once, with powers from the cut taken from above.
auto power(Complex z, Complex a, Complex s) -> Term {
    const WideComplex exponent = WideComplex{s} * WideComplex{z};
    return {value((ball_pow(WideComplex{z}, WideComplex{a}) * ball_exp(exponent)).rounded())};
}
auto gamma_of(Complex a) -> Complex { return value(ball_gamma(WideComplex{a}).rounded()); }

auto gammas(Complex a, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    const Term edge = power(z, a, -1.0);
    const Complex low = value(lower_incomplete_gamma(a, z));
    const Complex high = value(upper_incomplete_gamma(a, z));
    // 8.8.1, 8.8.2, 8.2.3 and 8.2.6.
    return both(both(cancels({{value(lower_incomplete_gamma(a + 1.0, z))}, {-a * low}, edge}, "gamma(a + 1, z)"),
                     cancels({{value(upper_incomplete_gamma(a + 1.0, z))}, {-a * high}, {-edge.value}}, "Gamma(a + 1, z)")),
                both(cancels({{low}, {high}, {-gamma_of(a)}}, "the sum"), cancels({{low}, {-gamma_of(a) * power(z, a, 0.0).value * value(incomplete_gamma_star(a, z))}}, "gamma*")));
}
auto star(Complex a, Complex z) -> fuzz::Verdict {
    // 8.8.4.
    const Complex edge = value((ball_exp(-WideComplex{z}) * ball_reciprocal_gamma(WideComplex{a} + WideComplex{1.0})).rounded());
    return cancels({{z * value(incomplete_gamma_star(a + 1.0, z))}, {-value(incomplete_gamma_star(a, z))}, {edge}}, "gamma*(a + 1, z)");
}
auto betas(Complex a, Complex b, Complex x) -> fuzz::Verdict {
    const Complex v = value(incomplete_beta(a, b, x));
    const auto split = cancels({{v}, {-value(incomplete_beta(a + 1.0, b, x))}, {-value(incomplete_beta(a, b + 1.0, x))}}, "t + (1 - t)");
    if (x.imag() == 0.0 && !(x.real() > 0.0 && x.real() < 1.0)) {
        return split;
    }
    // 8.17.4.
    const Complex whole = value((ball_gamma(WideComplex{a}) * ball_gamma(WideComplex{b}) * ball_reciprocal_gamma(WideComplex{a + b})).rounded());
    return both(split, cancels({{v}, {value(incomplete_beta(b, a, 1.0 - x))}, {-whole}}, "1 - x"));
}
auto exponential(Complex p, Complex z) -> fuzz::Verdict {
    // 8.19.12.
    return cancels({{p * value(generalized_exponential_integral(p + 1.0, z))}, {z * value(generalized_exponential_integral(p, z))}, {-value(ball_exp(-WideComplex{z}).rounded())}}, "E_(p + 1)");
}
auto trigonometric(Complex a, Complex z) -> fuzz::Verdict {
    if (z == Complex{}) {
        return fuzz::skip();
    }
    const Complex up = power(z, a, kI).value;
    const Complex down = power(z, a, -kI).value;
    const Complex c = 0.5 * (up + down);
    const Complex s = -0.5 * kI * (up - down);
    const double loss = (std::abs(up) + std::abs(down)) / std::max(1e-300, std::min(std::abs(c), std::abs(s)));
    const Complex near_c = value(generalized_cosine_integral(a, z));
    const Complex near_s = value(generalized_sine_integral(a, z));
    const Complex far_c = value(cosine_integral_tail(a, z));
    const Complex far_s = value(sine_integral_tail(a, z));
    // Integration by parts, and the integrals over the half line (5.9.6, 5.9.7).
    const auto parts = both(both(cancels({{value(generalized_sine_integral(a + 1.0, z))}, {c, loss}, {-a * near_c}}, "Si(a + 1, z)"),
                                 cancels({{value(generalized_cosine_integral(a + 1.0, z))}, {-s, loss}, {a * near_s}}, "Ci(a + 1, z)")),
                            both(cancels({{value(sine_integral_tail(a + 1.0, z))}, {-c, loss}, {-a * far_c}}, "si(a + 1, z)"),
                                 cancels({{value(cosine_integral_tail(a + 1.0, z))}, {s, loss}, {a * far_s}}, "ci(a + 1, z)")));
    const auto whole = [&](double shift) {
        return value((ball_gamma(WideComplex{a}) * ball_sin_pi(WideComplex{0.5 * a + shift})).rounded());
    };
    return both(parts, both(cancels({{near_s}, {far_s}, {-whole(0.0)}}, "Si + si"), cancels({{near_c}, {far_c}, {-whole(0.5)}}, "Ci + ci")));
}
auto classical(Complex z) -> fuzz::Verdict {
    const Complex cin = value(entire_cosine_integral(z));
    const Complex si = value(shifted_sine_integral(z));
    // Ein(i z) = Cin(z) + i Si(z).
    const auto ein = cancels({{value(entire_exponential_integral(kI * z))}, {-cin}, {-kI * si}, {-kI * 0.5 * std::numbers::pi}}, "Ein(i z)");
    if (z == Complex{} || std::abs(z.imag()) > 200.0) {
        return ein;
    }
    // 6.2.19 and 6.2.20 with 6.2.13.
    const Complex ci = std::log(z) + std::numbers::egamma - cin;
    const double loss = (std::abs(std::log(z)) + 1.0 + std::abs(cin)) / std::abs(ci) + 1.0 + std::abs(z);
    const Complex upper_side = z.real() < 0.0 && z.imag() == 0.0 ? Complex{z.real(), 0.0} : z;
    const Complex s = std::sin(upper_side);
    const Complex c = std::cos(upper_side);
    const double trig = std::max(1.0, std::cosh(z.imag()) / std::min(std::abs(s), std::abs(c)));
    return both(ein, both(cancels({{value(sine_integral_f(z))}, {-ci * s, loss * trig}, {si * c, loss * trig}}, "f"),
                          cancels({{value(sine_integral_g(z))}, {ci * c, loss * trig}, {si * s, loss * trig}}, "g")));
}

}  // namespace

auto main() -> int {
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto axis = [&](std::int64_t n) { return fuzz::complex_of(grid(n), fuzz::reals(0.0, 0.0)); };
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), fuzz::reals(0.0, 0.0));
    const auto a = fuzz::mixed(fuzz::mixed(axis(600), fuzz::complex_of(grid(600), grid(400)), 0.5), whole, 0.3);
    const auto z = fuzz::mixed(fuzz::mixed(axis(500), fuzz::complex_of(grid(500), grid(500)), 0.6), fuzz::complex_of(grid(9000), grid(9000)), 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto loose = fuzz::mixed(z, any, 0.4);
    return fuzz::Suite("fuzz: nimblecas.incomplete_gamma", 60)
        .function("lower_incomplete_gamma", gammas, a, z)
        .function("upper_incomplete_gamma", gammas, a, z)
        .function("incomplete_gamma_star", star, a, z)
        .function("incomplete_beta", betas, a, a, fuzz::complex_of(grid(200), fuzz::mixed(grid(200), fuzz::reals(0.0, 0.0), 0.5)))
        .function("generalized_exponential_integral", exponential, a, z)
        .function("generalized_sine_integral", trigonometric, a, z)
        .function("generalized_cosine_integral", trigonometric, a, z)
        .function("sine_integral_tail", trigonometric, a, z)
        .function("cosine_integral_tail", trigonometric, a, z)
        .function("entire_exponential_integral", classical, z)
        .function("entire_cosine_integral", classical, z)
        .function("shifted_sine_integral", classical, z)
        .function("sine_integral_f", classical, z)
        .function("sine_integral_g", classical, z)
        .function("ball_upper_gamma", [](Complex p, Complex x) { return ball_upper_gamma(WideComplex{p}, WideComplex{x}).rounded() == upper_incomplete_gamma(p, x) ? fuzz::pass() : fuzz::Verdict{"another value"}; }, a, z)
        .function("lower_incomplete_gamma", lower_incomplete_gamma, loose, loose)
        .function("upper_incomplete_gamma", upper_incomplete_gamma, loose, loose)
        .function("incomplete_gamma_star", incomplete_gamma_star, loose, loose)
        .function("incomplete_beta", incomplete_beta, loose, loose, loose)
        .function("generalized_exponential_integral", generalized_exponential_integral, loose, loose)
        .function("generalized_sine_integral", generalized_sine_integral, loose, loose)
        .function("generalized_cosine_integral", generalized_cosine_integral, loose, loose)
        .function("sine_integral_tail", sine_integral_tail, loose, loose)
        .function("cosine_integral_tail", cosine_integral_tail, loose, loose)
        .function("entire_exponential_integral", entire_exponential_integral, loose)
        .function("entire_cosine_integral", entire_cosine_integral, loose)
        .function("shifted_sine_integral", shifted_sine_integral, loose)
        .function("sine_integral_f", sine_integral_f, loose)
        .function("sine_integral_g", sine_integral_g, loose)
        .run();
}
