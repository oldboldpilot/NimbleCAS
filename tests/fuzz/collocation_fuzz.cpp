// Fuzz tests for nimblecas.collocation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws manufacture the answer (a polynomial, a trigonometric sum, an exponential) and compare
// with it, or compute the same quantity another way here.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.quadrature;
import nimblecas.eigensolve;
import nimblecas.collocation;

using namespace nimblecas;
using std::numbers::pi;

namespace {

struct Case {
    std::uint64_t seed;
    std::size_t n;
    int kind;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("Case{{{}, {}, {}}}", seed, n, kind);
    }
};

auto cases(std::size_t low, std::size_t high) -> fuzz::Domain<Case> {
    return {.draw =
                [=](fuzz::Source& s) {
                    return Case{s.bits(), low + s.below(high - low + 1), static_cast<int>(s.below(12))};
                },
            .simpler =
                [=](const Case& c) {
                    std::vector<Case> out;
                    if (c.n > low) {
                        out.push_back({c.seed, c.n - 1, c.kind});
                    }
                    if (c.kind != 0) {
                        out.push_back({c.seed, c.n, 0});
                    }
                    return out;
                }};
}

auto uniform(std::mt19937_64& r) -> double { return static_cast<double>(r() >> 11) * 0x1p-52 - 1.0; }
auto between(std::mt19937_64& r, double a, double b) -> double { return a + 0.5 * (b - a) * (uniform(r) + 1.0); }
auto random_list(std::mt19937_64& r, std::size_t n) -> std::vector<double> {
    std::vector<double> v(n);
    std::ranges::generate(v, [&] { return uniform(r); });
    return v;
}
auto random_complex(std::mt19937_64& r, std::size_t n) -> ComplexVector {
    ComplexVector v(n);
    std::ranges::generate(v, [&] {
        const double a = uniform(r);
        return ComplexDouble{a, uniform(r)};
    });
    return v;
}

auto close(ComplexDouble got, ComplexDouble expected, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (std::abs(got - expected) <= tolerance) {
        return fuzz::pass();
    }
    return std::format("{}: ({}, {}), expected ({}, {}), tolerance {}", what, got.real(), got.imag(),
                       expected.real(), expected.imag(), tolerance);
}
auto refused(std::string_view what, MathError e) -> fuzz::Verdict {
    return std::format("{} refused: error {}", what, static_cast<int>(e));
}

// sum c_k x^k and its derivatives.
auto monomial(std::span<const double> c, double x, std::size_t order = 0) -> double {
    double sum = 0.0;
    for (std::size_t k = c.size(); k-- > order;) {
        double factor = 1.0;
        for (std::size_t j = 0; j < order; ++j) {
            factor *= static_cast<double>(k - j);
        }
        sum = sum * x + factor * c[k];
    }
    return sum;
}

auto row_dot(const DenseMatrix& d, std::size_t i, std::span<const double> f) -> std::pair<double, double> {
    double sum = 0.0;
    double size = 0.0;
    for (std::size_t j = 0; j < f.size(); ++j) {
        const double term = d(i, j).real() * f[j];
        sum += term;
        size += std::abs(term);
    }
    return {sum, size};
}

// Distinct nodes in [-1, 1]: Chebyshev points moved by up to a third of their spacing.
auto nodes_of(std::mt19937_64& r, std::size_t n) -> std::vector<double> {
    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double shift = (uniform(r)) / 3.0;
        x[i] = -std::cos(pi * (static_cast<double>(i) + 0.5 + shift) / static_cast<double>(n));
    }
    return x;
}

// --- Laws -------------------------------------------------------------------------

auto rule_exactness(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double alpha = c.kind % 2 == 0 ? 0.0 : between(r, -0.9, 6.0);
    const double beta = c.kind % 3 == 0 ? 0.0 : between(r, -0.9, 6.0);
    const std::array types{NodeType::gauss, NodeType::radau_left, NodeType::radau_right, NodeType::lobatto};
    const auto type = types.at(static_cast<std::size_t>(c.kind) % 4);
    const auto rule = jacobi_rule(c.n, alpha, beta, type);
    if (!rule) {
        return refused("jacobi_rule", rule.error());
    }
    const std::size_t lost = type == NodeType::gauss ? 1 : type == NodeType::lobatto ? 3 : 2;
    const std::size_t top = 2 * c.n - lost;
    for (std::size_t k = 0; k <= top; ++k) {
        double sum = 0.0;
        for (const auto [x, w] : std::views::zip(rule->nodes, rule->weights)) {
            sum += w * std::pow(0.5 * (1.0 + x), static_cast<double>(k));
        }
        const double b = beta + static_cast<double>(k);
        const double exact = std::exp((alpha + beta + 1.0) * std::numbers::ln2 + std::lgamma(alpha + 1.0) +
                                      std::lgamma(b + 1.0) - std::lgamma(alpha + b + 2.0));
        if (auto v = close(sum, exact, 1e-10 * exact, std::format("moment {}", k))) {
            return v;
        }
    }
    if (std::ranges::any_of(rule->weights, [](double w) { return !(w > 0.0); }) ||
        !std::ranges::is_sorted(rule->nodes)) {
        return "weights not positive or nodes not ascending";
    }
    const auto lag_type = c.kind % 2 == 0 ? NodeType::gauss : NodeType::radau_left;
    const auto lag = laguerre_rule(c.n, alpha, lag_type);
    if (!lag) {
        return refused("laguerre_rule", lag.error());
    }
    const std::size_t lag_top = 2 * c.n - (lag_type == NodeType::gauss ? 1 : 2);
    for (std::size_t k = 0; k <= lag_top; ++k) {
        double sum = 0.0;
        for (const auto [x, w] : std::views::zip(lag->nodes, lag->weights)) {
            sum += w * std::pow(x, static_cast<double>(k));
        }
        const double exact = std::tgamma(alpha + static_cast<double>(k) + 1.0);
        if (auto v = close(sum, exact, 1e-9 * exact, std::format("Laguerre moment {}", k))) {
            return v;
        }
    }
    return fuzz::pass();
}

auto transforms(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::array families{Family::chebyshev, Family::legendre, Family::gegenbauer,
                              Family::jacobi,    Family::hermite,  Family::laguerre};
    Basis basis{families.at(static_cast<std::size_t>(c.kind) % 6)};
    Result<GaussRule> rule = make_error<GaussRule>(MathError::domain_error);
    switch (basis.family) {
        case Family::chebyshev: rule = jacobi_rule(c.n, -0.5, -0.5); break;
        case Family::legendre: rule = jacobi_rule(c.n, 0.0, 0.0, c.n > 1 ? NodeType::lobatto : NodeType::gauss); break;
        case Family::gegenbauer:
            basis.alpha = between(r, 0.1, 3.0);
            rule = jacobi_rule(c.n, basis.alpha - 0.5, basis.alpha - 0.5);
            break;
        case Family::jacobi:
            basis.alpha = between(r, -0.8, 3.0);
            basis.beta = between(r, -0.8, 3.0);
            rule = jacobi_rule(c.n, basis.alpha, basis.beta);
            break;
        case Family::hermite: rule = gauss_hermite(c.n); break;
        case Family::laguerre:
            basis.alpha = between(r, -0.8, 3.0);
            rule = laguerre_rule(c.n, basis.alpha);
            break;
    }
    if (!rule) {
        return refused("rule", rule.error());
    }
    const auto coefficients = random_list(r, c.n);
    std::vector<double> values;
    std::vector<double> sizes;
    for (const double x : rule->nodes) {
        const auto v = series_value(basis, coefficients, x);
        const auto p = basis_values(basis, c.n, x);
        if (!v || !p) {
            return refused("series_value", v ? p.error() : v.error());
        }
        values.push_back(*v);
        double size = 0.0;
        for (const double q : *p) {
            size += std::abs(q);
        }
        sizes.push_back(size);
    }
    const auto back = to_coefficients(basis, *rule, values);
    if (!back) {
        return refused("to_coefficients", back.error());
    }
    // The discrete norm is the invariant: Parseval.
    double direct = 0.0;
    double from_modes = 0.0;
    std::vector<double> norms(c.n, 0.0);
    for (std::size_t j = 0; j < c.n; ++j) {
        const auto p = basis_values(basis, c.n, rule->nodes[j]);
        direct += rule->weights[j] * values[j] * values[j];
        for (std::size_t k = 0; k < c.n; ++k) {
            norms[k] += rule->weights[j] * (*p)[k] * (*p)[k];
        }
    }
    for (std::size_t k = 0; k < c.n; ++k) {
        from_modes += norms[k] * (*back)[k] * (*back)[k];
    }
    if (auto v = close(from_modes, direct, 1e-9 * (1.0 + direct), "Parseval")) {
        return v;
    }
    // Lobatto does not integrate the square of the last polynomial exactly, but the discrete
    // transform still inverts.
    double error = 0.0;
    for (std::size_t k = 0; k < c.n; ++k) {
        error += norms[k] * std::pow((*back)[k] - coefficients[k], 2);
    }
    double scale = 0.0;
    for (std::size_t k = 0; k < c.n; ++k) {
        scale += norms[k];
    }
    return close(std::sqrt(error), 0.0, 1e-8 * std::sqrt(scale), "coefficients");
}

auto differentiation(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const auto x = nodes_of(r, c.n);
    const auto p = random_list(r, c.n);  // degree below n
    const std::size_t order = 1 + static_cast<std::size_t>(c.kind) % 4;
    const auto weight = std::array{Weight::none, Weight::hermite, Weight::laguerre}.at(static_cast<std::size_t>(c.kind) / 4);
    auto points = x;
    if (weight == Weight::laguerre) {
        for (double& v : points) {
            v = 2.0 * (v + 1.0);
        }
    }
    std::vector<double> f;
    for (const double v : points) {
        const double w = weight == Weight::hermite    ? std::exp(-0.5 * v * v)
                         : weight == Weight::laguerre ? std::exp(-0.5 * v)
                                                      : 1.0;
        f.push_back(w * monomial(p, v));
    }
    const auto d = differentiation_matrix(points, order, weight);
    if (!d) {
        return refused("differentiation_matrix", d.error());
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        const double v = points[i];
        // Leibniz, with the derivatives of the weight.
        double exact = 0.0;
        double binomial = 1.0;
        std::vector<double> w{1.0};
        if (weight == Weight::hermite) {
            w = {1.0, -v, v * v - 1.0, -v * v * v + 3.0 * v, v * v * v * v - 6.0 * v * v + 3.0};
        } else if (weight == Weight::laguerre) {
            w = {1.0, -0.5, 0.25, -0.125, 0.0625};
        }
        const double base = weight == Weight::hermite    ? std::exp(-0.5 * v * v)
                            : weight == Weight::laguerre ? std::exp(-0.5 * v)
                                                         : 1.0;
        for (std::size_t k = 0; k <= order && k < w.size(); ++k) {
            exact += binomial * base * w[k] * monomial(p, v, order - k);
            binomial = binomial * static_cast<double>(order - k) / static_cast<double>(k + 1);
        }
        const auto [got, size] = row_dot(*d, i, f);
        if (auto verdict = close(got, exact, 1e-9 * (1.0 + size), std::format("order {} row {}", order, i))) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto interpolation(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const auto x = nodes_of(r, c.n);
    const auto p = random_list(r, c.n);
    std::vector<double> f;
    for (const double v : x) {
        f.push_back(monomial(p, v));
    }
    const std::size_t order = static_cast<std::size_t>(c.kind) % 3;
    const double at = c.kind >= 9 ? x.front() : uniform(r);
    const auto got = interpolate(x, f, at, order);
    if (!got) {
        return refused("interpolate", got.error());
    }
    const double size = std::pow(static_cast<double>(c.n), 2.0 * static_cast<double>(order));
    if (auto v = close(*got, monomial(p, at, order), 1e-10 * (1.0 + size), "value")) {
        return v;
    }
    const double lower = uniform(r);
    const auto s = integration_matrix(x, lower);
    if (!s) {
        return refused("integration_matrix", s.error());
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        std::vector<double> anti{0.0};
        for (std::size_t k = 0; k < p.size(); ++k) {
            anti.push_back(p[k] / static_cast<double>(k + 1));
        }
        const auto [sum, weight] = row_dot(*s, i, f);
        if (auto v = close(sum, monomial(anti, x[i]) - monomial(anti, lower), 1e-10 * (1.0 + weight), "integral")) {
            return v;
        }
    }
    const auto w = barycentric_weights(x);
    if (!w) {
        return refused("barycentric_weights", w.error());
    }
    // sum_j w_j x_j^k = 0 for k <= n - 2.
    for (std::size_t k = 0; k + 1 < c.n; ++k) {
        double sum = 0.0;
        double weight = 0.0;
        for (const auto [a, b] : std::views::zip(x, *w)) {
            sum += b * std::pow(a, static_cast<double>(k));
            weight += std::abs(b);
        }
        if (auto v = close(sum, 0.0, 1e-11 * weight, "barycentric weights")) {
            return v;
        }
    }
    return fuzz::pass();
}

// x^power through `count` nodes 0, h, 2h, .. and the node 1. The other law keeps its nodes apart.
auto clustered(std::int64_t count, double h, std::int64_t power, double x) -> fuzz::Verdict {
    if (power > count || (power > 0 && std::pow(h, static_cast<double>(power)) < 1e-300)) {
        return fuzz::skip();  // above the degree, or values that vanish
    }
    const auto f = [power](double v) { return std::pow(v, static_cast<double>(power)); };
    std::vector<double> nodes;
    for (std::int64_t j = 0; j < count; ++j) {
        nodes.push_back(static_cast<double>(j) * h);
    }
    nodes.push_back(1.0);
    std::vector<double> values;
    std::ranges::transform(nodes, std::back_inserter(values), f);
    // The basis polynomials of the cluster are of this size.
    const double large = std::pow(h, 1.0 - static_cast<double>(count));
    const auto got = interpolate(nodes, values, x);
    if (!got) {
        return large > 1e8 ? fuzz::pass() : refused("interpolate", got.error());
    }
    if (auto v = close(*got, f(x), large < 1e4 ? 1e-9 : 1e-2, "value")) {
        return v;
    }
    return fuzz::pass();
}

auto fourier_and_sinc(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::size_t order = static_cast<std::size_t>(c.kind) % 5;
    const auto d = fourier_derivative_matrix(c.n, order);
    if (!d) {
        return refused("fourier", d.error());
    }
    const std::size_t top = (c.n - 1) / 2;
    const auto a = random_list(r, top + 1);
    const auto b = random_list(r, top + 1);
    const auto value = [&](double x, std::size_t k) {
        double sum = 0.0;
        for (std::size_t m = 0; m <= top; ++m) {
            const auto mm = static_cast<double>(m);
            const double angle = mm * x + 0.5 * pi * static_cast<double>(k);
            sum += std::pow(mm, static_cast<double>(k)) * (a[m] * std::cos(angle) + b[m] * std::sin(angle));
        }
        return sum;
    };
    std::vector<double> f;
    for (std::size_t j = 0; j < c.n; ++j) {
        f.push_back(value(2.0 * pi * static_cast<double>(j) / static_cast<double>(c.n), 0));
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        const auto [got, size] = row_dot(*d, i, f);
        if (auto v = close(got, value(2.0 * pi * static_cast<double>(i) / static_cast<double>(c.n), order),
                           1e-10 * (1.0 + size), "Fourier")) {
            return v;
        }
    }
    // sinc entries against the integral that defines them.
    const std::size_t k = static_cast<std::size_t>(c.kind) % 9;
    const double h = between(r, 0.2, 2.0);
    const auto s = sinc_derivative_matrix(c.n, h, k);
    const auto rule = gauss_legendre(80 + 2 * c.n);
    if (!s || !rule) {
        return refused("sinc", s ? rule.error() : s.error());
    }
    const double size = std::pow(pi / h, static_cast<double>(k));
    for (std::size_t i = 0; i < c.n; ++i) {
        const std::size_t j = static_cast<std::size_t>(r() % c.n);
        const double m = static_cast<double>(i) - static_cast<double>(j);
        double sum = 0.0;
        for (const auto [t, w] : std::views::zip(rule->nodes, rule->weights)) {
            const double omega = pi * t;
            sum += w * std::pow(omega, static_cast<double>(k)) * std::cos(omega * m + 0.5 * pi * static_cast<double>(k));
        }
        sum *= 0.5 / std::pow(h, static_cast<double>(k));
        if (auto v = close(s->operator()(i, j), sum, 1e-11 * size, "sinc entry")) {
            return v;
        }
    }
    return fuzz::pass();
}

auto rational(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double scale = between(r, 0.3, 4.0);
    const bool line = c.kind % 2 == 0;
    const std::size_t order = static_cast<std::size_t>(c.kind / 2) % 3;
    const auto grid = rational_chebyshev(c.n, scale, order, line ? RationalDomain::line : RationalDomain::half_line);
    if (!grid) {
        return refused("rational_chebyshev", grid.error());
    }
    const auto p = random_list(r, std::min<std::size_t>(c.n, 6));  // a polynomial in t
    std::vector<double> f;
    std::vector<double> t;
    for (const double x : grid->nodes) {
        t.push_back(line ? x / std::hypot(x, scale) : (x - scale) / (x + scale));
        f.push_back(monomial(p, t.back()));
    }
    for (std::size_t i = 0; i < c.n; ++i) {
        const double x = grid->nodes[i];
        const double q = x * x + scale * scale;
        const double first = line ? scale * scale / std::pow(q, 1.5) : 2.0 * scale / std::pow(x + scale, 2);
        const double second = line ? -3.0 * x * scale * scale / std::pow(q, 2.5) : -4.0 * scale / std::pow(x + scale, 3);
        double exact = monomial(p, t[i]);
        if (order == 1) {
            exact = monomial(p, t[i], 1) * first;
        } else if (order == 2) {
            exact = monomial(p, t[i], 2) * first * first + monomial(p, t[i], 1) * second;
        }
        const auto [got, size] = row_dot(grid->derivative, i, f);
        if (auto v = close(got, exact, 1e-9 * (std::abs(exact) + size) + 1e-12, "rational derivative")) {
            return v;
        }
    }
    return fuzz::pass();
}

auto series(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double a = between(r, -3.0, 2.0);
    const double b = a + between(r, 0.1, 4.0);
    const double p = between(r, -2.0, 2.0);
    const double q = between(r, -8.0, 8.0);
    const auto f = [=](double x) { return std::exp(p * x) * std::cos(q * x); };
    const auto s = fit_chebyshev(f, a, b);
    if (!s) {
        return refused("fit_chebyshev", s.error());
    }
    double size = 0.0;
    for (const double v : s->coefficients) {
        size = std::max(size, std::abs(v));
    }
    for (int k = 0; k < 12; ++k) {
        const double x = k == 0 ? a : k == 1 ? b : between(r, a, b);
        const auto got = evaluate_series(*s, x);
        if (!got) {
            return refused("evaluate_series", got.error());
        }
        if (auto v = close(*got, f(x), 1e-11 * size, "series")) {
            return v;
        }
    }
    return fuzz::pass();
}

// u = exp(p x) cos(q x) on [a, b] solves u'' + s x u' + t u = f, with f taken from u.
auto boundary_methods(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double a = between(r, -2.0, 0.0);
    const double b = a + between(r, 0.5, 2.0);
    const double p = between(r, -1.0, 1.0);
    const double q = between(r, -3.0, 3.0);
    const double s = c.kind % 2 == 0 ? 0.0 : between(r, -1.0, 1.0);
    const double t = c.kind % 3 == 0 ? 0.0 : -between(r, 0.0, 3.0);
    const auto u = [=](double x, int order) {
        const ComplexDouble z{p, q};
        return (std::pow(z, order) * std::exp(z * x)).real();
    };
    BoundaryValueProblem problem{
        .op = {[t](double) { return ComplexDouble{t}; }, [s](double x) { return ComplexDouble{s * x}; },
               [](double) { return ComplexDouble{1.0}; }},
        .rhs = [=](double x) { return ComplexDouble{u(x, 2) + s * x * u(x, 1) + t * u(x, 0)}; },
        .conditions = {{.left = {1.0}, .right = {}, .value = u(a, 0)}, {.left = {}, .right = {1.0}, .value = u(b, 0)}},
        .a = a,
        .b = b};
    // With s = t = 0 also a Robin and a non-local condition, which stay uniquely solvable.
    if (c.kind == 6) {
        problem.conditions = {{.left = {1.0, -1.0}, .right = {}, .value = u(a, 0) - u(a, 1)},
                              {.left = {1.0}, .right = {1.0}, .value = u(a, 0) + u(b, 0)}};
    }
    const std::array solutions{solve_collocation(problem, 28),
                               solve_adaptive(problem),
                               solve_weighted_residual(problem, 24, Method::tau),
                               solve_weighted_residual(problem, 24, Method::galerkin),
                               solve_weighted_residual(problem, 24, Method::petrov_galerkin),
                               solve_ultraspherical(problem, 28)};
    for (std::size_t m = 0; m < solutions.size(); ++m) {
        if (!solutions.at(m)) {
            return refused(std::format("method {}", m), solutions.at(m).error());
        }
        for (const double x : {a, between(r, a, b), b}) {
            const auto v = evaluate_solution(*solutions.at(m), x);
            if (!v) {
                return refused("evaluate_solution", v.error());
            }
            if (auto verdict = close(*v, u(x, 0), 1e-7, std::format("method {}", m))) {
                return verdict;
            }
        }
    }
    const auto system = ultraspherical_system(problem, 28);
    if (!system) {
        return refused("ultraspherical_system", system.error());
    }
    // The solution satisfies the banded system, row by row.
    for (std::size_t i = 0; i < 28; ++i) {
        ComplexDouble sum{};
        double size = std::abs(system->rhs[i]);
        for (std::size_t j = 0; j < solutions.at(5)->coefficients.size(); ++j) {
            const ComplexDouble term = system->matrix(i, j) * solutions.at(5)->coefficients[j];
            sum += term;
            size += std::abs(term);
        }
        if (auto v = close(sum, system->rhs[i], 1e-9 * (1.0 + size), "system row")) {
            return v;
        }
    }
    return fuzz::pass();
}

// u'' + s u = 1 with u = 0 at -1 and 1, at s = (k pi / 2)^2 + distance for k = 1, 3 or 5. There is no
// solution at distance 0, and the other law stays below the first k.
auto near_resonance(std::int64_t half, double distance, std::int64_t method) -> fuzz::Verdict {
    const double k = static_cast<double>(2 * half + 1);
    const double s = 0.25 * k * k * pi * pi + distance;
    const BoundaryValueProblem p{.op = {[s](double) { return ComplexDouble{s}; }, {}, [](double) { return ComplexDouble{1.0}; }},
                                 .rhs = [](double) { return ComplexDouble{1.0}; },
                                 .conditions = {{.left = {1.0}, .right = {}}, {.left = {}, .right = {1.0}}}};
    const auto solve = [&]() -> Result<SpectralSolution> {
        switch (method) {
            case 0: return solve_collocation(p, 36);
            case 1: return solve_adaptive(p);
            case 2: return solve_weighted_residual(p, 36, Method::tau);
            case 3: return solve_weighted_residual(p, 36, Method::galerkin);
            case 4: return solve_weighted_residual(p, 36, Method::petrov_galerkin);
            default: return solve_ultraspherical(p, 36);
        }
    };
    const auto u = solve();
    if (!u) {
        return std::abs(distance) < 1e-8 ? fuzz::pass() : refused("solution", u.error());
    }
    if (distance == 0.0) {
        return "a problem without a solution was solved";
    }
    const double w = std::sqrt(s);
    const double want = (1.0 - 1.0 / std::cos(w)) / s;
    const auto got = evaluate_solution(*u, 0.0);
    if (!got) {
        return refused("evaluate_solution", got.error());
    }
    if (auto v = close(*got, want, 5e-2 * std::abs(want) + 1e-9, "middle")) {
        return v;
    }
    return fuzz::pass();
}

// -u'' + d u = lambda u with Dirichlet or Neumann ends on an interval of length L:
// lambda = d + (k pi / L)^2.
auto eigenvalues(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double a = between(r, -3.0, 3.0);
    const double length = between(r, 0.5, 5.0);
    const double shift = between(r, -20.0, 20.0);
    const bool neumann = c.kind % 2 == 1;
    LinearCondition left{.left = {1.0}, .right = {}};
    LinearCondition right{.left = {}, .right = {1.0}};
    if (neumann) {
        left.left = {0.0, 1.0};
        right.right = {0.0, 1.0};
    }
    const std::vector conditions{left, right};
    const auto modes = collocation_eigenvalues(
        {[shift](double) { return ComplexDouble{shift}; }, {}, [](double) { return ComplexDouble{-1.0}; }},
        {[](double) { return ComplexDouble{1.0}; }}, conditions, a, a + length, c.n);
    if (!modes) {
        return refused("collocation_eigenvalues", modes.error());
    }
    if (modes->size() != c.n - 2) {
        return "mode count";
    }
    std::vector<double> expected;
    for (std::size_t k = 0; k < c.n; ++k) {
        const double w = static_cast<double>(k + (neumann ? 0 : 1)) * pi / length;
        expected.push_back(shift + w * w);
    }
    std::ranges::sort(expected, {}, [](double v) { return std::abs(v); });
    // The shift reorders by modulus, so each computed mode is matched to the nearest known value.
    const std::size_t resolved = (c.n - 2) / 4;
    for (std::size_t k = 0; k < resolved; ++k) {
        const double w = static_cast<double>(k + (neumann ? 0 : 1)) * pi / length;
        const double target = shift + w * w;
        double best = std::numeric_limits<double>::infinity();
        for (const auto& mode : *modes) {
            best = std::min(best, std::abs(mode.value - target));
        }
        if (auto v = close(best, 0.0, 1e-6 * (1.0 + std::abs(target)), "eigenvalue")) {
            return v;
        }
    }
    for (const auto& mode : *modes) {
        if (!(mode.residual < 1e-8)) {
            return std::format("residual {}", mode.residual);
        }
    }
    return fuzz::pass();
}

auto dealiasing(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::size_t n = c.n;
    const auto u = random_complex(r, n);
    const auto v = random_complex(r, n);
    const auto wave = [n](std::size_t k) {
        return 2 * k < n ? static_cast<long>(k) : static_cast<long>(k) - static_cast<long>(n);
    };
    const std::array rules{Dealias::none, Dealias::three_halves, Dealias::two_thirds};
    const auto rule = rules.at(static_cast<std::size_t>(c.kind) % 3);
    const long kept = rule == Dealias::none ? static_cast<long>(n)
                      : rule == Dealias::two_thirds ? static_cast<long>((n - 1) / 3)
                                                    : static_cast<long>((n - 1) / 2);
    const auto got = dealiased_product(u, v, rule);
    if (!got) {
        return refused("dealiased_product", got.error());
    }
    for (std::size_t k = 0; k < n; ++k) {
        ComplexDouble sum{};
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const bool in = std::abs(wave(i)) <= kept && std::abs(wave(j)) <= kept && std::abs(wave(k)) <= kept;
                const bool meets = rule == Dealias::none ? (i + j) % n == k : wave(i) + wave(j) == wave(k);
                if (in && meets) {
                    sum += u[i] * v[j];
                }
            }
        }
        if (auto verdict = close((*got)[k], sum, 1e-11 * static_cast<double>(n), "convolution")) {
            return verdict;
        }
    }
    return fuzz::pass();
}

auto phi(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const double scale = std::array{1e-9, 1e-3, 0.5, 1.0, 1.0000001, 3.0, 12.0}.at(static_cast<std::size_t>(c.kind) % 7);
    ComplexDouble z{uniform(r) * scale, uniform(r) * scale};
    if (c.kind == 2) {
        z = z / std::abs(z) * between(r, 0.999, 1.001);
    }
    const auto got = phi_functions(z);
    const auto rule = gauss_legendre(40);
    if (!got || !rule) {
        return refused("phi_functions", got ? rule.error() : got.error());
    }
    // phi_k(z) = int_0^1 e^{(1-s) z} s^{k-1} / (k-1)! ds.
    for (std::size_t k = 1; k <= 3; ++k) {
        ComplexDouble sum{};
        double size = 0.0;
        for (const auto [t, w] : std::views::zip(rule->nodes, rule->weights)) {
            const double s = 0.5 * (t + 1.0);
            const ComplexDouble term = 0.5 * w * std::exp((1.0 - s) * z) * std::pow(s, static_cast<double>(k - 1)) /
                                       std::tgamma(static_cast<double>(k));
            sum += term;
            size += std::abs(term);
        }
        if (auto v = close(got->at(k - 1), sum, 1e-12 * size, std::format("phi_{}", k))) {
            return v;
        }
    }
    return fuzz::pass();
}

// ETDRK4 is exact for a constant forcing, both schemes for none.
auto time_stepping(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::size_t n = c.n;
    ComplexVector linear;
    for (std::size_t k = 0; k < n; ++k) {
        const double re = k % 3 == 0 ? 0.0 : -std::pow(10.0, between(r, -4.0, 3.0));
        linear.emplace_back(re, c.kind % 2 == 0 ? 0.0 : uniform(r));
    }
    const auto start = random_complex(r, n);
    const auto force = c.kind % 3 == 0 ? ComplexVector(n) : random_complex(r, n);
    const auto scheme = c.kind % 3 == 0 && c.kind % 2 == 0 ? TimeScheme::integrating_factor_rk4 : TimeScheme::etdrk4;
    const double dt = between(r, 0.01, 0.5);
    const std::size_t steps = 1 + static_cast<std::size_t>(r() % 8);
    const Nonlinearity n_of = [force](std::span<const ComplexDouble>) { return force; };
    const auto got = integrate_stiff(linear, n_of, start, dt, steps, scheme);
    if (!got) {
        return refused("integrate_stiff", got.error());
    }
    const double time = dt * static_cast<double>(steps);
    for (std::size_t k = 0; k < n; ++k) {
        const ComplexDouble z = linear[k] * time;
        const auto f = phi_functions(z);
        const ComplexDouble exact = std::exp(z) * start[k] + time * f->front() * force[k];
        if (auto v = close((*got)[k], exact, 1e-11 * (1.0 + time), "exact solution")) {
            return v;
        }
    }
    return fuzz::pass();
}

auto boxes(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    // apply_along_axis against the sums written out, on three axes.
    const std::array<std::size_t, 3> shape{1 + static_cast<std::size_t>(r() % 4), 1 + static_cast<std::size_t>(r() % 4),
                                           1 + static_cast<std::size_t>(r() % 4)};
    const std::size_t axis = static_cast<std::size_t>(c.kind) % 3;
    const std::size_t rows = 1 + static_cast<std::size_t>(r() % 4);
    DenseMatrix d(rows, shape.at(axis));
    for (std::size_t i = 0; i < rows; ++i) {
        std::ranges::copy(random_complex(r, shape.at(axis)), d.row(i).begin());
    }
    const auto values = random_complex(r, shape[0] * shape[1] * shape[2]);
    const auto got = apply_along_axis(d, values, shape, axis);
    if (!got) {
        return refused("apply_along_axis", got.error());
    }
    auto out_shape = shape;
    out_shape.at(axis) = rows;
    std::size_t index = 0;
    for (std::size_t i = 0; i < out_shape[0]; ++i) {
        for (std::size_t j = 0; j < out_shape[1]; ++j) {
            for (std::size_t k = 0; k < out_shape[2]; ++k, ++index) {
                ComplexDouble sum{};
                for (std::size_t m = 0; m < shape.at(axis); ++m) {
                    const std::array at{axis == 0 ? m : i, axis == 1 ? m : j, axis == 2 ? m : k};
                    sum += d.operator()(std::array{i, j, k}.at(axis), m) *
                           values.at((at[0] * shape[1] + at[1]) * shape[2] + at[2]);
                }
                if (auto v = close(got->at(index), sum, 1e-12, "axis product")) {
                    return v;
                }
            }
        }
    }
    // u = prod (1 - x_d^2)(1 + e_d x_d) is a polynomial, so the solve is exact.
    const std::size_t dimension = c.kind % 4 == 0 ? 3 : 2;
    const std::size_t n = dimension == 2 ? 5 + c.n : 5 + c.n % 5;
    const auto e = random_list(r, 3);
    const double sigma = between(r, 0.0, 5.0);
    const auto factor = [&](std::size_t k, double x) { return (1.0 - x * x) * (1.0 + e[k] * x); };
    const auto second = [&](std::size_t k, double x) { return -2.0 - 6.0 * e[k] * x; };
    const auto u = [&](std::span<const double> x) {
        double p = 1.0;
        for (std::size_t k = 0; k < x.size(); ++k) {
            p *= factor(k, x[k]);
        }
        return p;
    };
    const auto box = helmholtz_box(dimension, n, sigma, [&](std::span<const double> x) {
        double f = sigma * u(x);
        for (std::size_t k = 0; k < x.size(); ++k) {
            double term = second(k, x[k]);
            for (std::size_t j = 0; j < x.size(); ++j) {
                if (j != k) {
                    term *= factor(j, x[j]);
                }
            }
            f -= term;
        }
        return f;
    });
    if (!box) {
        return refused("helmholtz_box", box.error());
    }
    std::vector<double> point(dimension);
    for (std::size_t q = 0; q < box->values.size(); ++q) {
        std::size_t rest = q;
        for (std::size_t k = dimension; k-- > 0;) {
            point[k] = box->nodes.at(rest % n);
            rest /= n;
        }
        if (auto v = close(box->values[q], u(point), 1e-9, "box")) {
            return v;
        }
    }
    return fuzz::pass();
}

auto polar(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const std::size_t degree = c.n;
    const bool sphere = c.kind % 2 == 0;
    const auto grid = sphere ? sphere_grid(degree) : disk_grid(degree);
    if (!grid) {
        return refused("grid", grid.error());
    }
    const auto coefficients =
        random_complex(r, sphere ? (degree + 1) * (degree + 1) : (degree + 1) * (degree + 2) / 2);
    ComplexVector values;
    double norm = 0.0;
    for (std::size_t i = 0; i < grid->radial.size(); ++i) {
        for (std::size_t j = 0; j < grid->angles; ++j) {
            const double phi_at = 2.0 * pi * static_cast<double>(j) / static_cast<double>(grid->angles);
            const auto v = sphere ? sphere_synthesis(coefficients, grid->radial[i], phi_at)
                                  : disk_synthesis(coefficients, grid->radial[i], phi_at);
            if (!v) {
                return refused("synthesis", v.error());
            }
            values.push_back(*v);
            norm += std::norm(*v) * grid->weights[i] * 2.0 * pi / static_cast<double>(grid->angles);
        }
    }
    const auto back = sphere ? sphere_analysis(degree, values) : disk_analysis(degree, values);
    if (!back || back->size() != coefficients.size()) {
        return "analysis refused or wrong size";
    }
    for (std::size_t k = 0; k < coefficients.size(); ++k) {
        if (auto v = close((*back)[k], coefficients[k], 1e-10, std::format("coefficient {}", k))) {
            return v;
        }
    }
    // Parseval: the harmonics are orthonormal; int |Z_l^m|^2 over the disk is pi / (l + 1).
    double expected = 0.0;
    std::size_t index = 0;
    for (std::size_t l = 0; l <= degree; ++l) {
        for (std::size_t q = 0; q < (sphere ? 2 * l + 1 : l + 1); ++q, ++index) {
            expected += std::norm(coefficients.at(index)) * (sphere ? 1.0 : pi / static_cast<double>(l + 1));
        }
    }
    return close(norm, expected, 1e-10 * (1.0 + expected), "Parseval");
}

// -(p u')' + q u = f with p = 1 + x^2 / 10 and u a polynomial within every element's degree.
auto elements(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    std::vector<double> mesh{uniform(r)};
    std::vector<std::size_t> degrees;
    for (std::size_t e = 0; e < c.n; ++e) {
        mesh.push_back(mesh.back() + between(r, 0.05, 1.0));
        degrees.push_back(4 + static_cast<std::size_t>(r() % 8));
    }
    const auto poly = random_list(r, 4);
    const double q = c.kind % 2 == 0 ? 0.0 : between(r, 0.1, 3.0);
    const auto u = [&](double x, std::size_t k = 0) { return monomial(poly, x, k); };
    const auto p = [](double x) { return 1.0 + 0.1 * x * x; };
    const auto f = [&](double x) { return -(0.2 * x * u(x, 1) + p(x) * u(x, 2)) + q * u(x); };
    const double a = mesh.front();
    const double b = mesh.back();
    EndCondition left{.value = u(a)};
    EndCondition right{.value = u(b)};
    if (c.kind % 3 == 1) {
        const double k = between(r, 0.0, 2.0);
        right = {.dirichlet = false, .value = p(b) * u(b, 1) + k * u(b), .robin = k};
    }
    if (c.kind % 3 == 2) {
        const double k = between(r, 0.0, 2.0);
        left = {.dirichlet = false, .value = -p(a) * u(a, 1) + k * u(a), .robin = k};
    }
    const auto solution = spectral_elements(p, [q](double) { return q; }, f, mesh, degrees, left, right);
    if (!solution) {
        return refused("spectral_elements", solution.error());
    }
    for (int k = 0; k < 10; ++k) {
        const double x = k == 0 ? a : k == 1 ? b : between(r, a, b);
        const auto got = evaluate_elements(*solution, x);
        if (!got) {
            return refused("evaluate_elements", got.error());
        }
        if (auto v = close(*got, u(x), 1e-7 * (1.0 + std::abs(u(x))), "element solution")) {
            return v;
        }
    }
    return fuzz::pass();
}

auto filtering(const Case& c) -> fuzz::Verdict {
    std::mt19937_64 r(c.seed);
    const auto values = random_list(r, c.n);
    const double order = between(r, 1.0, 16.0);
    const double strength = between(r, 0.0, 36.0);
    const auto got = exponential_filter(values, order, strength);
    if (!got || got->size() != c.n) {
        return "filter refused or wrong size";
    }
    double before = 1.0;
    for (std::size_t k = 0; k < c.n; ++k) {
        const double factor = (*got)[k] / values[k];
        if (!(factor <= before + 1e-15 && factor >= 0.0)) {
            return "the factors do not decrease from 1";
        }
        before = factor;
    }
    if ((*got)[0] != values[0]) {
        return "the mean changed";
    }
    if (c.n > 1) {
        if (auto v = close(got->back(), values.back() * std::exp(-strength), 1e-15, "last factor")) {
            return v;
        }
    }
    // A polynomial of degree m is its own reconstruction.
    const std::size_t m = c.n % 9;
    const auto poly = random_list(r, m + 1);
    const double a = uniform(r);
    const double b = a + between(r, 0.1, 3.0);
    const double x = between(r, a, b);
    const auto g = gegenbauer_reconstruct([&](double t) { return monomial(poly, t); }, a, b,
                                          between(r, 0.2, 8.0), m, x);
    if (!g) {
        return refused("gegenbauer_reconstruct", g.error());
    }
    double size = 0.0;
    for (const double t : {a, b}) {
        double s = 0.0;
        for (std::size_t k = 0; k < poly.size(); ++k) {
            s += std::abs(poly[k]) * std::pow(std::abs(t), static_cast<double>(k));
        }
        size = std::max(size, s);
    }
    return close(*g, monomial(poly, x), 1e-9 * (1.0 + size), "reconstruction");
}

// --- Hostile input -----------------------------------------------------------------

struct Raw {
    std::vector<double> x;
    std::vector<double> y;
    ComplexVector z;
    double a = 0.0;
    double b = 1.0;
    std::size_t n = 0;
    std::size_t k = 0;
};
auto raws() -> fuzz::Domain<Raw> {
    return {.draw = [](fuzz::Source& source) {
        const auto value = fuzz::any_real();
        const bool finite = source.chance(0.7);
        const auto next = [&] {
            const double v = source.chance(0.7) ? static_cast<double>(source.below(5)) - 2.0 : value.draw(source);
            return finite && !std::isfinite(v) ? 0.5 : v;
        };
        Raw raw;
        raw.n = source.below(7);
        raw.k = source.below(5);
        raw.x.resize(source.below(7));
        std::ranges::generate(raw.x, next);
        if (source.chance(0.5)) {
            std::ranges::sort(raw.x, [](double l, double r) { return std::strong_order(l, r) < 0; });
        }
        raw.y.resize(source.chance(0.8) ? raw.x.size() : source.below(7));
        std::ranges::generate(raw.y, next);
        raw.z.resize(raw.n);
        for (ComplexDouble& v : raw.z) {
            const double re = next();
            v = {re, next()};
        }
        raw.a = next();
        raw.b = next();
        return raw;
    }};
}

auto basis_of(const Raw& r) -> Basis {
    const std::array families{Family::chebyshev, Family::legendre, Family::gegenbauer,
                              Family::jacobi,    Family::hermite,  Family::laguerre};
    return {families.at((r.n + r.k) % 6), r.a, r.b};
}
auto type_of(const Raw& r) -> NodeType {
    return std::array{NodeType::gauss, NodeType::radau_left, NodeType::radau_right, NodeType::lobatto}.at(r.k % 4);
}
auto problem_of(const Raw& r) -> BoundaryValueProblem {
    const double p = r.x.empty() ? 1.0 : r.x.front();
    const double q = r.y.empty() ? 0.0 : r.y.front();
    BoundaryValueProblem problem{
        .op = {[q](double) { return ComplexDouble{q}; }, {}, [p](double x) { return ComplexDouble{p + x * p * 0.0}; }},
        .rhs = [q](double x) { return ComplexDouble{q * x}; },
        .conditions = {{.left = {1.0}, .right = {}, .value = r.z.empty() ? ComplexDouble{} : r.z.front()},
                       {.left = {}, .right = {p, q}, .value = 0.0}},
        .a = r.a,
        .b = r.b};
    if (r.k == 0) {
        problem.conditions.pop_back();
    }
    return problem;
}
auto method_of(const Raw& r) -> Method {
    return std::array{Method::tau, Method::galerkin, Method::petrov_galerkin}.at(r.k % 3);
}

}  // namespace

auto main() -> int {
    const auto raw = raws();
    fuzz::Suite suite("fuzz: nimblecas.collocation", 150);
    suite
        .function("jacobi_rule", [](const Raw& r) { return jacobi_rule(r.n, r.a, r.b, type_of(r)).has_value(); }, raw)
        .function("laguerre_rule", [](const Raw& r) { return laguerre_rule(r.n, r.a, type_of(r)).has_value(); }, raw)
        .function("basis_values", [](const Raw& r) { return basis_values(basis_of(r), r.n, r.x.empty() ? r.a : r.x.front(), r.k); }, raw)
        .function("series_value", [](const Raw& r) { return series_value(basis_of(r), r.x, r.a, r.k); }, raw)
        .function("to_coefficients", [](const Raw& r) {
            const GaussRule rule{.nodes = r.x, .weights = r.y};
            return to_coefficients(basis_of(r), rule, r.y).has_value();
        }, raw)
        .function("barycentric_weights", [](const Raw& r) { return barycentric_weights(r.x); }, raw)
        .function("interpolate", [](const Raw& r) { return interpolate(r.x, r.y, r.a, r.k); }, raw)
        .function("differentiation_matrix", [](const Raw& r) {
            return differentiation_matrix(r.x, r.k, static_cast<Weight>(r.n % 3)).has_value();
        }, raw)
        .function("integration_matrix", [](const Raw& r) { return integration_matrix(r.x, r.a).has_value(); }, raw)
        .function("fourier_derivative_matrix", [](const Raw& r) { return fourier_derivative_matrix(r.n, r.k * 5).has_value(); }, raw)
        .function("sinc_derivative_matrix", [](const Raw& r) { return sinc_derivative_matrix(r.n, r.a, r.k * 3).has_value(); }, raw)
        .function("rational_chebyshev", [](const Raw& r) {
            return rational_chebyshev(r.n, r.a, r.k * 3, r.b > 0.0 ? RationalDomain::line : RationalDomain::half_line).has_value();
        }, raw)
        .function("evaluate_series", [](const Raw& r) { return evaluate_series({r.a, r.b, r.x}, r.y.empty() ? 0.5 : r.y.front()); }, raw)
        .function("fit_chebyshev", [](const Raw& r) {
            const double s = r.x.empty() ? 1.0 : r.x.front();
            return fit_chebyshev([s](double x) { return s * x; }, r.a, r.b).has_value();
        }, raw)
        .function("evaluate_solution", [](const Raw& r) { return evaluate_solution({r.a, r.b, r.z}, r.x.empty() ? r.a : r.x.front(), r.k).has_value(); }, raw)
        .function("solve_collocation", [](const Raw& r) { return solve_collocation(problem_of(r), r.n * 2).has_value(); }, raw)
        .function("solve_adaptive", [](const Raw& r) { return solve_adaptive(problem_of(r)).has_value(); }, raw)
        .function("solve_weighted_residual", [](const Raw& r) { return solve_weighted_residual(problem_of(r), r.n * 2, method_of(r)).has_value(); }, raw)
        .function("ultraspherical_system", [](const Raw& r) { return ultraspherical_system(problem_of(r), r.n * 2).has_value(); }, raw)
        .function("solve_ultraspherical", [](const Raw& r) { return solve_ultraspherical(problem_of(r), r.n * 2).has_value(); }, raw)
        .function("collocation_eigenvalues", [](const Raw& r) {
            const auto p = problem_of(r);
            return collocation_eigenvalues(p.op, {[](double) { return ComplexDouble{1.0}; }}, p.conditions, r.a, r.b, r.n * 2).has_value();
        }, raw)
        .function("dealiased_product", [](const Raw& r) {
            return dealiased_product(r.z, r.z, static_cast<Dealias>(r.k % 3)).has_value();
        }, raw)
        .function("phi_functions", [](const Raw& r) { return phi_functions({r.a, r.b}).has_value(); }, raw)
        .function("integrate_stiff", [](const Raw& r) {
            const Nonlinearity square = [](std::span<const ComplexDouble> u) {
                ComplexVector v(u.begin(), u.end());
                for (auto& x : v) {
                    x *= x;
                }
                return v;
            };
            return integrate_stiff(r.z, square, r.z, r.a, r.k, static_cast<TimeScheme>(r.n % 2)).has_value();
        }, raw)
        .function("apply_along_axis", [](const Raw& r) {
            const std::array<std::size_t, 2> shape{r.k, r.n};
            return apply_along_axis(DenseMatrix::identity(r.n), r.z, shape, r.k % 3).has_value();
        }, raw)
        .function("helmholtz_box", [](const Raw& r) {
            return helmholtz_box(r.k, r.n, r.a, [&](std::span<const double>) { return r.b; }).has_value();
        }, raw)
        .function("sphere_grid", [](const Raw& r) { return sphere_grid(r.n * r.k * 40).has_value(); }, raw)
        .function("disk_grid", [](const Raw& r) { return disk_grid(r.n * r.k * 20).has_value(); }, raw)
        .function("sphere_analysis", [](const Raw& r) { return sphere_analysis(r.k / 4, r.z).has_value(); }, raw)
        .function("sphere_synthesis", [](const Raw& r) { return sphere_synthesis(r.z, r.a, r.b).has_value(); }, raw)
        .function("disk_analysis", [](const Raw& r) { return disk_analysis(r.k / 4, r.z).has_value(); }, raw)
        .function("disk_synthesis", [](const Raw& r) { return disk_synthesis(r.z, r.a, r.b).has_value(); }, raw)
        .function("spectral_elements", [](const Raw& r) {
            const std::vector<std::size_t> degrees(r.x.empty() ? 0 : r.x.size() - 1, r.n);
            const auto one = [&](double) { return r.a; };
            return spectral_elements(one, one, one, r.x, degrees, {}, {.dirichlet = r.k % 2 == 0, .value = r.b}).has_value();
        }, raw)
        .function("evaluate_elements", [](const Raw& r) {
            const ElementSolution u{.mesh = r.x, .nodes = {r.x}, .values = {r.y}};
            return evaluate_elements(u, r.a).has_value();
        }, raw)
        .function("exponential_filter", [](const Raw& r) { return exponential_filter(r.x, r.a, r.b); }, raw)
        .function("gegenbauer_reconstruct", [](const Raw& r) {
            const double s = r.x.empty() ? 1.0 : r.x.front();
            return gegenbauer_reconstruct([s](double t) { return s * t; }, r.a, r.b, r.y.empty() ? 1.0 : r.y.front(), r.n, r.a);
        }, raw)
        .law("rules_are_exact", rule_exactness, cases(2, 14))
        .law("values_and_coefficients", transforms, cases(1, 14))
        .law("differentiation_is_exact", differentiation, cases(1, 9))
        .law("interpolation_and_integration", interpolation, cases(1, 10))
        .law("fourier_and_sinc_derivatives", fourier_and_sinc, cases(1, 12))
        .law("rational_derivatives", rational, cases(7, 16))
        .law("series_converge", series, cases(1, 4))
        .law("boundary_value_methods_agree", boundary_methods, cases(1, 4))
        .law("clustered_nodes", clustered, fuzz::integers(2, 5), fuzz::magnitudes(-250.0, -1.0), fuzz::integers(0, 5),
             fuzz::reals(0.1, 0.9))
        .law("boundary_values_near_resonance", near_resonance, fuzz::integers(0, 2),
             fuzz::mixed(fuzz::magnitudes(-12.0, 0.0, true), fuzz::one_of(std::vector{0.0}), 0.2), fuzz::integers(0, 5))
        .law("eigenvalues_of_the_laplacian", eigenvalues, cases(16, 40))
        .law("dealiased_products", dealiasing, cases(1, 17))
        .law("phi_functions_match_the_integral", phi, cases(1, 4))
        .law("linear_time_stepping", time_stepping, cases(1, 6))
        .law("tensor_products", boxes, cases(1, 8))
        .law("sphere_and_disk", polar, cases(0, 8))
        .law("elements_reproduce_polynomials", elements, cases(1, 5))
        .law("filter_and_reconstruction", filtering, cases(1, 30));
    return suite.run();
}
