// Fuzz tests for nimblecas.matrix_argument_functions (Code Policy Rule 76).
// The laws are the identities of DLMF 35: shifts of the gamma function, the sum of the zonal polynomials,
// Kummer's and Euler's transformations, and the relations between the families.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.matrix_argument_functions;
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
using Eigenvalues = std::vector<double>;
auto real(const Result<double>& v) -> double { return v.value_or(std::nan("")); }
auto trace(const Eigenvalues& t) -> double { return std::ranges::fold_left(t, 0.0, std::plus{}); }
auto pfq(const Eigenvalues& a, const Eigenvalues& b, const Eigenvalues& t) -> double { return real(matrix_hypergeometric(a, b, t)); }
auto turned(const Eigenvalues& t) -> Eigenvalues { return t | std::views::transform(std::negate{}) | std::ranges::to<std::vector>(); }
auto equal(double a, double b, double tolerance, std::string_view what) -> fuzz::Verdict { return cancels({a, -b}, tolerance, what); }

// The functions of m variables from those of m - 1.
auto gammas(std::int64_t order, Complex a, Complex b) -> fuzz::Verdict {
    const int m = static_cast<int>(order);
    const Complex here = value(multivariate_gamma(m, a));
    const Complex step = std::pow(kPi, 0.5 * (m - 1.0)) / reciprocal_gamma(a) * value(multivariate_gamma(m - 1, a - 0.5));
    const auto falls = cancels({here, -step}, 1e-14, "the step in m");
    const std::vector<Complex> same(static_cast<std::size_t>(m), a);
    const auto form = near(value(multivariate_gamma(same)), here, 0.0, "equal parameters");
    const Complex beta = value(multivariate_beta(m, a, b));
    const auto quotient = both(near(value(multivariate_beta(m, b, a)), beta, 5e-16 * std::abs(beta), "the symmetry of B"), cancels({beta * value(multivariate_gamma(m, a + b)), -here * value(multivariate_gamma(m, b))}, 1e-14, "35.3.7"));
    return both(both(falls, form), quotient);
}
// 35.4.6, with 35.4.1 and 35.4.3 at the identity.
auto zonal(std::int64_t degree, const Eigenvalues& t, double a) -> fuzz::Verdict {
    double sum = 0.0;
    double size = 0.0;
    double weighted = 0.0;
    std::vector<int> kappa;
    const auto visit = [&](this const auto& self, int rest, int most) -> void {
        if (rest == 0) {
            const double z = real(zonal_polynomial(kappa, t));
            const double top = value(partitional_shifted_factorial(a, kappa)).real();
            sum += z;
            size += std::abs(z);
            weighted += top * z;
            return;
        }
        for (int k = std::min(rest, most); k >= 1; --k) {
            kappa.push_back(k);
            self(rest - k, k);
            kappa.pop_back();
        }
    };
    const int k = static_cast<int>(degree);
    visit(k, k);
    const auto powers = near(sum, std::pow(trace(t), k), 1e-14 * (size + std::pow(std::abs(trace(t)), k)), "35.4.6");
    // sum over kappa of [a]_kappa Z_kappa(T) / k! s^k is |I - s T|^(-a): for one variable the coefficient is known.
    double product = 1.0;
    for (int i = 0; i < k; ++i) {
        product *= (a + i) * t.front();
    }
    return both(powers, t.size() == 1 ? near(weighted, product, 1e-13 * std::abs(product), "m = 1") : fuzz::skip());
}
// 35.6.7 and 35.8.2, 35.7.6 and Euler's transformation.
auto hypergeometric(const Eigenvalues& t, double a, double b, double c) -> fuzz::Verdict {
    const double lower = c + 0.5 * static_cast<double>(t.size());
    const auto kummer = equal(pfq({a}, {lower}, t), std::exp(trace(t)) * pfq({lower - a}, {lower}, turned(t)), 1e-13, "35.6.7");
    const auto one = equal(pfq({lower, b}, {lower, b}, t), std::exp(trace(t)), 1e-13, "0F0");
    const Eigenvalues small = t | std::views::transform([](double v) { return v / 4.0; }) | std::ranges::to<std::vector>();
    const double determinant = std::ranges::fold_left(small, 1.0, [](double p, double v) { return p * (1.0 - v); });
    const auto euler = equal(pfq({a, b}, {lower}, small), std::pow(determinant, lower - a - b) * pfq({lower - a, lower - b}, {lower}, small), 1e-13, "35.7.6");
    Eigenvalues other = t;
    std::ranges::reverse(other);
    const double here = pfq({a, b}, {lower, 1.75}, t);
    const auto order = near(pfq({b, a}, {1.75, lower}, other), here, 5e-16 * std::abs(here), "the symmetry");
    // The Laplace transform behind 35.8.4 for m = 1 is not needed: b -> inf is.
    return both(both(kummer, one), both(euler, order));
}
auto derived(const Eigenvalues& t, double nu, double gamma, double delta) -> fuzz::Verdict {
    const double half = 0.5 * (static_cast<double>(t.size()) + 1.0);
    const int m = static_cast<int>(t.size());
    const auto g = [&](double a) { return value(multivariate_gamma(m, a)).real(); };
    const double ratio = g(gamma + nu + half) / g(gamma + half);
    const auto bessel = equal(real(matrix_bessel_a(gamma, t)) * g(gamma + half), pfq({}, {gamma + half}, turned(t)), 1e-14, "35.5.2");
    const auto laguerre = equal(real(matrix_laguerre(nu, gamma, t)), ratio * pfq({-nu}, {gamma + half}, t), 1e-14, "35.6.3");
    const Eigenvalues small = t | std::views::transform([](double v) { return v / 4.0; }) | std::ranges::to<std::vector>();
    const auto jacobi = equal(real(matrix_jacobi(nu, gamma, delta, small)), ratio * pfq({-nu, gamma + delta + nu + half}, {gamma + half}, small), 1e-14, "35.7.2");
    return both(bessel, both(laguerre, jacobi));
}
// X -> T^(-1/2) X^(-1) T^(-1/2) in 35.5.3, and Kummer's transformation of Psi.
auto integrals(double x, double y, double nu, double b) -> fuzz::Verdict {
    const Eigenvalues t{x, y};
    const auto bessel = equal(real(matrix_bessel_b(nu, t)), std::pow(x * y, -nu) * real(matrix_bessel_b(-nu, t)), 3e-12, "B_(-nu)");
    const auto swapped = near(real(matrix_bessel_b(nu, Eigenvalues{y, x})), real(matrix_bessel_b(nu, t)), 1e-12 * std::abs(real(matrix_bessel_b(nu, t))), "the order");
    const double a = std::abs(nu) + 0.75;
    const double lower = b < a + 0.75 ? b : a + 0.75;
    const auto psi = equal(real(matrix_tricomi_psi(a, lower, t)), std::pow(x * y, 1.5 - lower) * real(matrix_tricomi_psi(a - lower + 1.5, 3.0 - lower, t)), 3e-12, "Psi");
    return both(bessel, both(swapped, psi));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto parameter = fuzz::complex_of(grid(400), fuzz::mixed(grid(200), zero, 0.5));
    const auto real_parameter = grid(200);
    const auto positive = fuzz::mapped(fuzz::integers(4, 256), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto two = fuzz::mapped(fuzz::vectors_of(grid(256), 1, 2), [](const Eigenvalues& v) { return v; });
    const auto more = fuzz::vectors_of(grid(40), 1, 4);
    const auto eigenvalues = fuzz::mixed(two, more, 0.3);
    const auto wild = fuzz::mixed(grid(200), fuzz::any_real(), 0.1);
    const auto lists = fuzz::vectors_of(wild, 0, 2);
    const auto wild_eigenvalues = fuzz::mixed(more, fuzz::vectors_of(wild, 0, 2), 0.4);
    const auto parts = fuzz::mapped(fuzz::vectors_of(fuzz::integers(-1, 8), 0, 4), [](const std::vector<std::int64_t>& v) {
        std::vector<int> out = v | std::views::transform([](std::int64_t k) { return static_cast<int>(k); }) | std::ranges::to<std::vector>();
        if (out.size() < 4) {
            std::ranges::sort(out, std::ranges::greater{});
        }
        return out;
    });
    return fuzz::Suite("fuzz: nimblecas.matrix_argument_functions", 20)
        .function("multivariate_gamma", gammas, fuzz::integers(2, 12), parameter, parameter)
        .function("multivariate_beta", gammas, fuzz::integers(2, 12), parameter, parameter)
        .function("zonal_polynomial", zonal, fuzz::integers(0, 7), fuzz::vectors_of(grid(200), 1, 5), real_parameter)
        .function("partitional_shifted_factorial", zonal, fuzz::integers(1, 9), fuzz::vectors_of(grid(200), 1, 1), real_parameter)
        .function("matrix_hypergeometric", hypergeometric, eigenvalues, real_parameter, real_parameter, positive)
        .function("matrix_laguerre", derived, eigenvalues, real_parameter, real_parameter, real_parameter)
        .function("matrix_bessel_b", integrals, positive, positive, real_parameter, real_parameter)
        .function("multivariate_gamma", [](std::int64_t m, Complex a) { return multivariate_gamma(static_cast<int>(m), a); }, fuzz::integers(-1, 40), any)
        .function("multivariate_beta", [](std::int64_t m, Complex a, Complex b) { return multivariate_beta(static_cast<int>(m), a, b); }, fuzz::integers(-1, 40), any, parameter)
        .function("partitional_shifted_factorial", [](Complex a, const std::vector<int>& k) { return partitional_shifted_factorial(a, k); }, any, parts)
        .function("zonal_polynomial", [](const std::vector<int>& k, const Eigenvalues& t) { return zonal_polynomial(k, t); }, parts, wild_eigenvalues)
        .function("matrix_hypergeometric", [](const Eigenvalues& a, const Eigenvalues& b, const Eigenvalues& t) { return matrix_hypergeometric(a, b, t); }, lists, lists, wild_eigenvalues)
        .function("matrix_bessel_a", [](double nu, const Eigenvalues& t) { return matrix_bessel_a(nu, t); }, wild, wild_eigenvalues)
        .function("matrix_bessel_b", [](double nu, const Eigenvalues& t) { return matrix_bessel_b(nu, t); }, wild, wild_eigenvalues)
        .function("matrix_tricomi_psi", [](double a, double b, const Eigenvalues& t) { return matrix_tricomi_psi(a, b, t); }, wild, wild, wild_eigenvalues)
        .function("matrix_laguerre", [](double nu, double g, const Eigenvalues& t) { return matrix_laguerre(nu, g, t); }, wild, wild, wild_eigenvalues)
        .function("matrix_jacobi", [](double nu, double g, double d, const Eigenvalues& t) { return matrix_jacobi(nu, g, d, t); }, wild, wild, wild, wild_eigenvalues)
        .run();
}
