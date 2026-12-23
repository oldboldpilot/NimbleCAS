// Tests for nimblecas.collocation. Known answers are closed forms, published tables as named, or
// mpmath 1.3 and scipy 1.16.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.eigensolve;
import nimblecas.collocation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, double got, double expected, double tolerance, std::string_view what) -> void {
    t.expect(std::abs(got - expected) <= tolerance, std::format("{}: got {}, expected {}", what, got, expected));
}

auto constant(ComplexDouble c) -> Coefficient {
    return [c](double) { return c; };
}
auto dirichlet(std::size_t end, ComplexDouble value = {}) -> LinearCondition {
    LinearCondition c{.left = {}, .right = {}, .value = value};
    (end == 0 ? c.left : c.right) = {1.0};
    return c;
}
auto derivative_condition(std::size_t end) -> LinearCondition {
    LinearCondition c{.left = {}, .right = {}};
    (end == 0 ? c.left : c.right) = {0.0, 1.0};
    return c;
}

auto rules(TestContext& t) -> void {
    // Legendre-Lobatto with 4 points and Radau with 3 (Abramowitz and Stegun 25.4).
    const auto lobatto = jacobi_rule(4, 0.0, 0.0, NodeType::lobatto);
    const auto radau = jacobi_rule(3, 0.0, 0.0, NodeType::radau_left);
    t.expect(lobatto && radau, "rules");
    if (!lobatto || !radau) {
        return;
    }
    near(t, lobatto->nodes[1], -1.0 / std::sqrt(5.0), 1e-15, "Lobatto node");
    near(t, lobatto->weights[0], 1.0 / 6.0, 1e-15, "Lobatto end weight");
    near(t, lobatto->weights[2], 5.0 / 6.0, 1e-14, "Lobatto inner weight");
    near(t, radau->nodes[1], (1.0 - std::sqrt(6.0)) / 5.0, 1e-15, "Radau node");
    near(t, radau->weights[0], 2.0 / 9.0, 1e-15, "Radau end weight");
    near(t, radau->weights[2], (16.0 - std::sqrt(6.0)) / 18.0, 1e-14, "Radau inner weight");
    // Chebyshev-Lobatto: weights pi / (n - 1), halved at the ends.
    const auto cheb = jacobi_rule(9, -0.5, -0.5, NodeType::lobatto);
    t.expect(cheb.has_value(), "Chebyshev");
    if (cheb) {
        near(t, cheb->weights[0], pi / 16.0, 1e-14, "Chebyshev end");
        near(t, cheb->weights[4], pi / 8.0, 1e-14, "Chebyshev middle");
    }
    // Laguerre-Radau with n points: the weight at 0 is 1/n.
    const auto lag = laguerre_rule(6, 0.0, NodeType::radau_left);
    t.expect(lag.has_value(), "Laguerre");
    if (lag) {
        near(t, lag->weights[0], 1.0 / 6.0, 1e-14, "Laguerre-Radau");
    }
    // Table values: H_5(0.5) = 41, L_3(2) = -1/3, C_3^2(0.5) = -2 (DLMF 18.5).
    const auto h = basis_values({Family::hermite}, 6, 0.5);
    const auto l = basis_values({Family::laguerre}, 4, 2.0);
    const auto g = basis_values({Family::gegenbauer, 2.0}, 4, 0.5);
    t.expect(h && l && g, "polynomials");
    if (h && l && g) {
        near(t, h->back(), 41.0, 1e-12, "H5");
        near(t, l->back(), -1.0 / 3.0, 1e-14, "L3");
        near(t, g->back(), -2.0, 1e-14, "C3");
    }
}

auto matrices(TestContext& t) -> void {
    // Trefethen, Spectral Methods in MATLAB, program 6: D of 3 Chebyshev points.
    const std::vector<double> nodes{-1.0, 0.0, 1.0};
    const auto d = differentiation_matrix(nodes);
    t.expect(d.has_value(), "D");
    if (d) {
        near(t, d->operator()(0, 0).real(), -1.5, 1e-15, "D00");
        near(t, d->operator()(0, 1).real(), 2.0, 1e-15, "D01");
        near(t, d->operator()(1, 2).real(), 0.5, 1e-15, "D12");
    }
    const std::vector<double> x{0.0, 0.3, 0.7, 1.5, 2.0};
    std::vector<double> quartic;
    for (const double v : x) {
        quartic.push_back(v * v * v * v);
    }
    const auto second = interpolate(x, quartic, 1.1, 2);
    t.expect(second.has_value(), "interpolate");
    if (second) {
        near(t, *second, 12.0 * 1.1 * 1.1, 1e-10, "second derivative");
    }
    const auto s = integration_matrix(x, 0.0);
    t.expect(s.has_value(), "integration");
    if (s) {
        double total = 0.0;
        for (std::size_t j = 0; j < x.size(); ++j) {
            total += s->operator()(4, j).real() * quartic[j];
        }
        near(t, total, 32.0 / 5.0, 1e-12, "integral of x^4 to 2");
    }
    // Hermite functions: (exp(-x^2/2))'' = (x^2 - 1) exp(-x^2/2).
    const auto hermite = gauss_hermite(10);
    const auto dh = differentiation_matrix(hermite->nodes, 2, Weight::hermite);
    t.expect(dh.has_value(), "Hermite functions");
    if (dh) {
        double sum = 0.0;
        for (std::size_t j = 0; j < 10; ++j) {
            sum += dh->operator()(3, j).real() * std::exp(-0.5 * hermite->nodes[j] * hermite->nodes[j]);
        }
        const double v = hermite->nodes[3];
        near(t, sum, (v * v - 1.0) * std::exp(-0.5 * v * v), 1e-11, "Hermite second derivative");
    }
    // sinc: the second derivative has -pi^2 / (3 h^2) on the diagonal and 2 / h^2 beside it.
    const auto sinc = sinc_derivative_matrix(5, 0.5, 2);
    t.expect(sinc.has_value(), "sinc");
    if (sinc) {
        near(t, sinc->operator()(2, 2).real(), -pi * pi / 0.75, 1e-13, "sinc diagonal");
        near(t, sinc->operator()(2, 3).real(), 8.0, 1e-13, "sinc beside");
    }
    // Rational Chebyshev: 1 / (1 + x^2) = 1 - t^2 on the line with scale 1.
    for (const auto domain : {RationalDomain::line, RationalDomain::half_line}) {
        const auto grid = rational_chebyshev(12, 1.0, 2, domain);
        t.expect(grid.has_value(), "rational");
        if (!grid) {
            continue;
        }
        const bool line = domain == RationalDomain::line;
        const auto f = [line](double v) { return line ? 1.0 / (1.0 + v * v) : 1.0 / (1.0 + v); };
        const auto exact = [line](double v) {
            return line ? (6.0 * v * v - 2.0) / std::pow(1.0 + v * v, 3) : 2.0 / std::pow(1.0 + v, 3);
        };
        for (std::size_t i = 2; i < 10; ++i) {
            double sum = 0.0;
            for (std::size_t j = 0; j < 12; ++j) {
                sum += grid->derivative(i, j).real() * f(grid->nodes[j]);
            }
            near(t, sum, exact(grid->nodes[i]), 1e-10, line ? "rational line" : "rational half line");
        }
    }
}

auto boundary_values(TestContext& t) -> void {
    // u'' = e^x, u(-1) = u(1) = 0: u = e^x - x sinh 1 - cosh 1.
    const BoundaryValueProblem p{.op = {{}, {}, constant(1.0)},
                                 .rhs = [](double x) { return ComplexDouble{std::exp(x)}; },
                                 .conditions = {dirichlet(0), dirichlet(1)}};
    const auto exact = [](double x) { return std::exp(x) - x * std::sinh(1.0) - std::cosh(1.0); };
    const std::array solutions{solve_collocation(p, 24), solve_adaptive(p),
                               solve_weighted_residual(p, 24, Method::tau),
                               solve_weighted_residual(p, 24, Method::galerkin),
                               solve_weighted_residual(p, 24, Method::petrov_galerkin),
                               solve_ultraspherical(p, 24)};
    for (const auto& u : solutions) {
        t.expect(u.has_value(), "a method solves");
        if (!u) {
            continue;
        }
        for (const double x : {-0.7, 0.1, 0.9}) {
            const auto v = evaluate_solution(*u, x);
            near(t, v ? v->real() : 0.0, exact(x), 1e-11, "u'' = e^x");
        }
    }
    // 0.001 u'' = x u between Airy values: u(x) = Ai(10 x) (mpmath.airyai).
    const BoundaryValueProblem airy{.op = {[](double x) { return ComplexDouble{-x}; }, {}, constant(1e-3)},
                                    .rhs = {},
                                    .conditions = {dirichlet(0, 0.040241238486443191),
                                                   dirichlet(1, 1.1047532552898686e-10)}};
    for (const auto& u : {solve_ultraspherical(airy, 90), solve_collocation(airy, 90), solve_adaptive(airy)}) {
        t.expect(u.has_value(), "Airy");
        if (u) {
            const auto half = evaluate_solution(*u, 0.5);
            const auto origin = evaluate_solution(*u, -0.5);
            near(t, half ? half->real() : 0.0, 0.00010834442813607442, 1e-13, "Ai(5)");
            near(t, origin ? origin->real() : 0.0, 0.35076100902411432, 1e-12, "Ai(-5)");
        }
    }
    const auto banded = ultraspherical_system(airy, 90);
    t.expect(banded && banded->upper_bandwidth <= 5 && banded->lower_bandwidth <= 1, "the operator is banded");
    // A general condition on another interval: u' + u = 0 with u(0) + u(2) = 1.
    const BoundaryValueProblem first{.op = {constant(1.0), constant(1.0)},
                                     .rhs = {},
                                     .conditions = {{.left = {1.0}, .right = {1.0}, .value = 1.0}},
                                     .a = 0.0,
                                     .b = 2.0};
    const auto u = solve_adaptive(first);
    const auto v = u ? evaluate_solution(*u, 1.0, 1) : make_error<ComplexDouble>(MathError::domain_error);
    near(t, v ? v->real() : 0.0, -std::exp(-1.0) / (1.0 + std::exp(-2.0)), 1e-11, "u' on [0, 2]");
}

auto eigenproblems(TestContext& t) -> void {
    // -u'' + x^2 u = lambda u: 1, 3, 5, 7 on a long interval.
    const DifferentialOperator oscillator{[](double x) { return ComplexDouble{x * x}; }, {}, constant(-1.0)};
    const std::vector conditions{dirichlet(0), dirichlet(1)};
    const auto modes = collocation_eigenvalues(oscillator, {constant(1.0)}, conditions, -10.0, 10.0, 80);
    t.expect(modes.has_value(), "oscillator");
    if (modes) {
        for (std::size_t k = 0; k < 4; ++k) {
            near(t, (*modes)[k].value.real(), 2.0 * static_cast<double>(k) + 1.0, 1e-9, "oscillator");
        }
    }
    // Orr-Sommerfeld for plane Poiseuille flow, R = 10000, alpha = 1. Orszag (1971):
    // c = 0.23752649 + 0.00373967 i. Rounding in a fourth-order operator on 100 nodes leaves 7 digits.
    const double r = 10000.0;
    const ComplexDouble iar{0.0, r};
    const DifferentialOperator l{[=](double x) { return 1.0 + iar * ((1.0 - x * x) - 2.0); }, {},
                                 [=](double x) { return -2.0 - iar * (1.0 - x * x); }, {}, constant(1.0)};
    const DifferentialOperator m{constant(iar), {}, constant(-iar)};
    const std::vector clamped{dirichlet(0), derivative_condition(0), dirichlet(1), derivative_condition(1)};
    const auto orr = collocation_eigenvalues(l, m, clamped, -1.0, 1.0, 100);
    t.expect(orr.has_value(), "Orr-Sommerfeld");
    if (orr) {
        ComplexDouble least_stable{0.0, -1e300};
        for (const auto& mode : *orr) {
            if (std::abs(mode.value) < 2.0 && mode.value.imag() > least_stable.imag()) {
                least_stable = mode.value;
            }
        }
        near(t, least_stable.real(), 0.23752649, 1e-7, "Orszag, real part");
        near(t, least_stable.imag(), 0.00373967, 1e-7, "Orszag, imaginary part");
    }
    // Mathieu, period pi and 2 pi: a0 at q = 5 is -5.800046020851508 (scipy.special.mathieu_a).
    const std::size_t n = 64;
    auto h = fourier_derivative_matrix(n, 2);
    t.expect(h.has_value(), "Fourier");
    if (h) {
        for (std::size_t i = 0; i < n; ++i) {
            for (ComplexDouble& v : h->row(i)) {
                v = -v;
            }
            h->operator()(i, i) += 10.0 * std::cos(4.0 * pi * static_cast<double>(i) / static_cast<double>(n));
        }
        const auto e = jacobi_eigen(*h);
        t.expect(e.has_value(), "Mathieu");
        if (e) {
            near(t, e->pairs[0].value.real(), -5.800046020851508, 1e-10, "Mathieu a0");
        }
    }
}

auto periodic(TestContext& t) -> void {
    // mpmath: phi_3(0.9), phi_3(-20), phi_2(0.3 i), phi_1(-5).
    const auto a = phi_functions(0.9);
    const auto b = phi_functions(-20.0);
    const auto c = phi_functions({0.0, 0.3});
    const auto d = phi_functions(-5.0);
    t.expect(a && b && c && d, "phi");
    if (a && b && c && d) {
        near(t, (*a)[2].real(), 0.21207559829485551, 1e-15, "phi3(0.9)");
        near(t, (*b)[2].real(), 0.022624999999742356, 1e-15, "phi3(-20)");
        near(t, (*c)[1].real(), 0.49626123193771089, 1e-15, "phi2(0.3i)");
        near(t, (*c)[1].imag(), 0.049775481540671386, 1e-15, "phi2(0.3i)");
        near(t, (*d)[0].real(), 0.19865241060018291, 1e-15, "phi1(-5)");
    }
    // cos(3x)^2 = 1/2 + cos(6x)/2 on 8 points: mode 6 must not fold back onto mode 2.
    ComplexVector u(8);
    u[3] = 0.5;
    u[5] = 0.5;
    const auto plain = dealiased_product(u, u, Dealias::none);
    const auto padded = dealiased_product(u, u, Dealias::three_halves);
    t.expect(plain && padded, "products");
    if (plain && padded) {
        near(t, (*plain)[2].real(), 0.25, 1e-15, "the alias of mode 6");
        near(t, std::abs((*padded)[2]), 0.0, 1e-15, "no alias");
        near(t, (*padded)[0].real(), 0.5, 1e-15, "mean");
    }
    // u' = -u + u^2, u(0) = 1/2: u = 1 / (1 + e^t).
    const ComplexVector linear{-1.0};
    const ComplexVector start{0.5};
    const Nonlinearity square = [](std::span<const ComplexDouble> v) { return ComplexVector{v[0] * v[0]}; };
    const double exact = 1.0 / (1.0 + std::exp(1.0));
    for (const auto scheme : {TimeScheme::etdrk4, TimeScheme::integrating_factor_rk4}) {
        const auto coarse = integrate_stiff(linear, square, start, 0.1, 10, scheme);
        const auto fine = integrate_stiff(linear, square, start, 0.05, 20, scheme);
        t.expect(coarse && fine, "stiff");
        if (coarse && fine) {
            const double first = std::abs((*coarse)[0] - exact);
            const double second = std::abs((*fine)[0] - exact);
            t.expect(second < 1e-7 && first / second > 12.0 && first / second < 22.0,
                     std::format("fourth order: {} {}", first, second));
        }
    }
}

auto multidimensional(TestContext& t) -> void {
    // -lap u + u = f with u the product of sin(pi x_d).
    for (const std::size_t d : {2U, 3U}) {
        const std::size_t n = d == 2 ? 24 : 16;
        const auto exact = [](std::span<const double> x) {
            double p = 1.0;
            for (const double v : x) {
                p *= std::sin(pi * v);
            }
            return p;
        };
        const auto u = helmholtz_box(d, n, 1.0, [&](std::span<const double> x) {
            return (static_cast<double>(d) * pi * pi + 1.0) * exact(x);
        });
        t.expect(u.has_value(), "box");
        if (!u) {
            continue;
        }
        std::vector<double> point(d, u->nodes.at(7));
        std::size_t flat = 0;
        for (std::size_t k = 0; k < d; ++k) {
            flat = flat * n + 7;
        }
        near(t, u->values.at(flat), exact(point), 1e-8, "box solution");
    }
    // cos(theta) = sqrt(4 pi / 3) Y_1^0, and x = r cos(phi) = (Z_1^{-1} + Z_1^{1}) / 2.
    const auto grid = sphere_grid(3);
    const auto disk = disk_grid(3);
    t.expect(grid && disk, "grids");
    if (!grid || !disk) {
        return;
    }
    ComplexVector f;
    for (const double theta : grid->radial) {
        f.insert(f.end(), grid->angles, std::cos(theta));
    }
    const auto c = sphere_analysis(3, f);
    t.expect(c.has_value(), "sphere");
    if (c) {
        near(t, (*c)[2].real(), std::sqrt(4.0 * pi / 3.0), 1e-14, "Y10");
    }
    ComplexVector g;
    for (const double r : disk->radial) {
        for (std::size_t j = 0; j < disk->angles; ++j) {
            g.emplace_back(r * std::cos(2.0 * pi * static_cast<double>(j) / static_cast<double>(disk->angles)));
        }
    }
    const auto z = disk_analysis(3, g);
    t.expect(z.has_value(), "disk");
    if (z) {
        near(t, (*z)[1].real(), 0.5, 1e-14, "Z1,-1");
        near(t, (*z)[2].real(), 0.5, 1e-14, "Z1,1");
        const auto back = disk_synthesis(*z, 0.6, 1.0);
        near(t, back ? back->real() : 0.0, 0.6 * std::cos(1.0), 1e-14, "disk synthesis");
    }
}

auto elements_and_filters(TestContext& t) -> void {
    // -u'' = pi^2 sin(pi x) on [0, 1], u(0) = 0, u'(1) = -pi: u = sin(pi x).
    const std::vector<double> mesh{0.0, 0.2, 0.55, 1.0};
    const std::vector<std::size_t> degrees{8, 10, 11};
    const auto u = spectral_elements([](double) { return 1.0; }, [](double) { return 0.0; },
                                     [](double x) { return pi * pi * std::sin(pi * x); }, mesh, degrees, {},
                                     {.dirichlet = false, .value = -pi});
    t.expect(u.has_value(), "elements");
    if (u) {
        for (const double x : {0.1, 0.4, 0.8, 1.0}) {
            const auto v = evaluate_elements(*u, x);
            near(t, v ? *v : 0.0, std::sin(pi * x), 1e-9, "element solution");
        }
    }
    const std::vector<double> one(5, 1.0);
    const auto filtered = exponential_filter(one, 2.0, 4.0);
    t.expect(filtered && std::abs((*filtered)[2] - std::exp(-1.0)) < 1e-15 && (*filtered)[0] == 1.0, "filter");
    // The Fourier partial sum of x on [-1, 1] rings everywhere near the ends; the reconstruction
    // recovers x (Gottlieb and Shu, 1997).
    const auto partial = [](double x) {
        double s = 0.0;
        for (int k = 1; k <= 128; ++k) {
            s += (k % 2 == 1 ? 2.0 : -2.0) * std::sin(k * pi * x) / (k * pi);
        }
        return s;
    };
    const auto g = gegenbauer_reconstruct(partial, -1.0, 1.0, 12.0, 12, 0.95);
    t.expect(g.has_value(), "reconstruction");
    if (g) {
        near(t, *g, 0.95, 1e-4, "Gegenbauer reconstruction");
        t.expect(std::abs(partial(0.95) - 0.95) > 1e-3, "the partial sum is poor there");
    }
}

auto clustered_nodes(TestContext& t) -> void {
    // The product of (x - x_k) / (1 - x_k) over the nodes near 0, which is x^3 and x^4.
    const std::vector<double> four{0.0, 1e-200, 2e-200, 1.0};
    const std::vector<double> five{0.0, 1e-100, 2e-100, 3e-100, 1.0};
    const auto a = interpolate(four, std::vector{0.0, 0.0, 0.0, 1.0}, 0.5);
    const auto b = interpolate(five, std::vector{0.0, 0.0, 0.0, 0.0, 1.0}, 0.5);
    near(t, a.value_or(0.0), 0.125, 1e-13, "a cluster of three nodes");
    near(t, b.value_or(0.0), 0.0625, 1e-13, "a cluster of four nodes");
    near(t, interpolate(five, std::vector(5, 3.0), 0.5).value_or(0.0), 3.0, 0.0, "a constant");
    // Values that differ inside the cluster have a polynomial of size 1e200.
    const auto lost = interpolate(std::vector{0.0, 1e-20, 1.0}, std::vector{0.0, 1e-20, 1.0}, 0.5);
    t.expect(lost && std::abs(*lost - 0.5) < 1e-12, "x through a pair of close nodes");
    const auto wrong = interpolate(std::vector{0.0, 1e-20, 2e-20, 1.0}, std::vector{0.0, 1e-20, 2e-20, 1.0}, 0.5);
    t.expect(wrong == std::unexpected(MathError::inexact), "the rounding of the data decides");
    // The basis values are about 1e12 here, with a rounding error of 1e-14 each.
    const std::vector<double> close_by{0.0, 2.028996176392751e-07, 4.057992352785502e-07, 1.0};
    t.expect_error(interpolate(close_by, close_by, 0.9), MathError::inexact, "the rounding of the basis decides");
    t.expect(barycentric_weights(four) == std::unexpected(MathError::overflow), "a weight of 1e-400");
    const auto w = barycentric_weights(std::vector{0.0, 1.0, 3.0});
    t.expect(w && std::abs((*w)[1] / (*w)[0] + 1.5) < 1e-14, "ordinary weights");
}

// u'' + (pi/2)^2 u = 1 with u = 0 at both ends has no solution: cos(pi x / 2) solves the homogeneous
// problem and its integral is not 0. With another constant, u = (1 - cos(w x) / cos(w)) / w^2.
auto resonance(TestContext& t) -> void {
    const auto solutions = [](double square) {
        const BoundaryValueProblem p{.op = {constant(square), {}, constant(1.0)},
                                     .rhs = constant(1.0),
                                     .conditions = {dirichlet(0), dirichlet(1)}};
        return std::array{solve_collocation(p, 24), solve_adaptive(p), solve_weighted_residual(p, 24, Method::tau),
                          solve_weighted_residual(p, 24, Method::galerkin),
                          solve_weighted_residual(p, 24, Method::petrov_galerkin), solve_ultraspherical(p, 24)};
    };
    const double critical = 0.25 * pi * pi;
    for (const auto& u : solutions(critical)) {
        t.expect(!u && u == std::unexpected(MathError::division_by_zero), "no solution at the resonance");
    }
    const double w = std::sqrt(critical + 1e-4);
    const double middle = (1.0 - 1.0 / std::cos(w)) / (w * w);
    for (const auto& u : solutions(critical + 1e-4)) {
        const auto v = u.and_then([](const SpectralSolution& s) { return evaluate_solution(s, 0.0); });
        near(t, v ? v->real() : 0.0, middle, 1e-7 * std::abs(middle), "near the resonance");
    }
    // u' = 15 u grows by e^30 over the interval, which costs 13 digits, not all of them.
    const BoundaryValueProblem growth{.op = {constant(-15.0), constant(1.0)}, .rhs = {}, .conditions = {dirichlet(0, 1.0)}};
    const auto grown = solve_adaptive(growth).and_then([](const SpectralSolution& s) { return evaluate_solution(s, 0.0); });
    near(t, grown ? grown->real() / std::exp(15.0) : 0.0, 1.0, 1e-2, "steep growth");
    const auto element = [](double q) {
        const auto one = [](double) { return 1.0; };
        return spectral_elements(one, [q](double) { return q; }, one, std::vector{-1.0, 0.2, 1.0},
                                 std::vector<std::size_t>{14, 14}, {}, {});
    };
    const auto refused = element(-critical);
    t.expect(!refused && refused == std::unexpected(MathError::division_by_zero), "elements at the resonance");
    const auto near_it = element(-critical - 1e-4);
    const auto v = near_it.and_then([](const ElementSolution& s) { return evaluate_elements(s, 0.0); });
    near(t, v.value_or(0.0), -middle, 1e-7 * std::abs(middle), "elements near the resonance");
}

auto refusals(TestContext& t) -> void {
    const std::vector<double> repeated{0.0, 0.0};
    t.expect(!differentiation_matrix(repeated) && !barycentric_weights(repeated), "repeated nodes");
    t.expect(!jacobi_rule(0, 0.0, 0.0) && !jacobi_rule(1, 0.0, 0.0, NodeType::lobatto) &&
                 !jacobi_rule(3, -1.0, 0.0),
             "bad rules");
    // Neumann at both ends without a reaction term has no unique solution.
    const BoundaryValueProblem neumann{.op = {{}, {}, constant(1.0)},
                                       .rhs = {},
                                       .conditions = {derivative_condition(0), derivative_condition(1)}};
    t.expect(!solve_collocation(neumann, 16), "singular");
    // A step is not resolved by any degree.
    const auto step = fit_chebyshev([](double x) { return x < 0.1 ? 0.0 : 1.0; }, -1.0, 1.0);
    t.expect(!step && step == std::unexpected(MathError::not_converged), "a jump does not converge");
    const auto smooth = fit_chebyshev([](double x) { return std::exp(x); }, -1.0, 1.0);
    t.expect(smooth && smooth->coefficients.size() < 20, "a smooth function needs few terms");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.collocation")
        .test("rules and polynomials", rules)
        .test("matrices", matrices)
        .test("boundary value problems", boundary_values)
        .test("eigenproblems", eigenproblems)
        .test("periodic", periodic)
        .test("multidimensional", multidimensional)
        .test("elements and filters", elements_and_filters)
        .test("clustered nodes", clustered_nodes)
        .test("resonance", resonance)
        .test("refusals", refusals)
        .run();
}
