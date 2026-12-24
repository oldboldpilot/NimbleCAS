// Nodes, differentiation and boundary value problems of nimblecas.collocation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.collocation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.eigensolve;
import nimblecas.spectral;

namespace nimblecas {
namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto all_finite(std::span<const ComplexDouble> v) -> bool {
    return std::ranges::all_of(
        v, [](ComplexDouble z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); });
}
auto distinct_nodes(std::span<const double> nodes) -> bool {
    if (nodes.empty() || nodes.size() > kMaxCollocationPoints || !all_finite(nodes)) {
        return false;
    }
    std::vector<double> sorted(nodes.begin(), nodes.end());
    std::ranges::sort(sorted);
    return std::ranges::adjacent_find(sorted) == sorted.end() &&
           std::isfinite(sorted.back() - sorted.front());
}

auto exponent_ok(double a) -> bool { return a > -1.0 && a <= 50.0; }

auto reversed(GaussRule rule) -> GaussRule {
    std::ranges::reverse(rule.nodes);
    std::ranges::reverse(rule.weights);
    for (double& x : rule.nodes) {
        x = x == 0.0 ? 0.0 : -x;
    }
    return rule;
}

// The end weight of the Radau and Lobatto rules (Shen, Tang and Wang, theorems 3.26 and 3.27),
// with m interior points for Radau and m + 1 for Lobatto, at the end where the exponent is beta.
auto end_weight(std::size_t big_n, double alpha, double beta, bool lobatto) -> double {
    const auto n = static_cast<double>(big_n);
    const double log_weight =
        (alpha + beta + 1.0) * std::numbers::ln2 + std::log(beta + 1.0) + 2.0 * std::lgamma(beta + 1.0) +
        std::lgamma(lobatto ? n : n + 1.0) + std::lgamma(n + alpha + 1.0) -
        std::lgamma(n + beta + (lobatto ? 1.0 : 2.0)) - std::lgamma(n + alpha + beta + 2.0);
    return std::exp(log_weight);
}

// x_i = cos((n-1-i) pi / (n-1)), ascending and exactly symmetric.
auto lobatto_points(std::size_t n) -> std::vector<double> {
    std::vector<double> x(n);
    const auto top = static_cast<double>(n - 1);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = std::sin(std::numbers::pi * (2.0 * static_cast<double>(i) - top) / (2.0 * top));
    }
    return x;
}
auto first_kind_points(std::size_t n) -> std::vector<double> {
    std::vector<double> x(n);
    const auto count = static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = std::sin(std::numbers::pi * (2.0 * static_cast<double>(i) + 1.0 - count) / (2.0 * count));
    }
    return x;
}

// p_0 .. p_{n-1} and their derivatives up to `order`, by differentiating the recurrence
// p_{k+1} = (a x + b) p_k - c p_{k-1}. table[d][k] is the derivative d of p_k.
auto polynomial_table(const Basis& basis, std::size_t n, double x, std::size_t order)
    -> std::vector<std::vector<double>> {
    std::vector<std::vector<double>> t(order + 1, std::vector<double>(n, 0.0));
    const double al = basis.alpha;
    const double be = basis.beta;
    for (std::size_t k = 0; k < n; ++k) {
        if (k == 0) {
            t[0][0] = 1.0;
            continue;
        }
        const auto j = static_cast<double>(k - 1);  // the step from p_j to p_{j+1}
        double a = 0.0;
        double b = 0.0;
        double c = 0.0;
        switch (basis.family) {
            case Family::chebyshev:
                a = k == 1 ? 1.0 : 2.0;
                c = 1.0;
                break;
            case Family::legendre:
                a = (2.0 * j + 1.0) / (j + 1.0);
                c = j / (j + 1.0);
                break;
            case Family::gegenbauer:
                a = 2.0 * (j + al) / (j + 1.0);
                c = (j + 2.0 * al - 1.0) / (j + 1.0);
                break;
            case Family::jacobi: {
                if (k == 1) {
                    a = 0.5 * (al + be + 2.0);
                    b = 0.5 * (al - be);
                    break;
                }
                const double s = 2.0 * j + al + be;
                const double d = 2.0 * (j + 1.0) * (j + al + be + 1.0) * s;
                a = (s + 1.0) * (s + 2.0) * s / d;
                b = (s + 1.0) * (al * al - be * be) / d;
                c = 2.0 * (j + al) * (j + be) * (s + 2.0) / d;
                break;
            }
            case Family::hermite:
                a = 2.0;
                c = 2.0 * j;
                break;
            case Family::laguerre:
                a = -1.0 / (j + 1.0);
                b = (2.0 * j + al + 1.0) / (j + 1.0);
                c = (j + al) / (j + 1.0);
                break;
        }
        for (std::size_t d = 0; d <= order; ++d) {
            double v = (a * x + b) * t[d].at(k - 1);
            if (d > 0) {
                v += static_cast<double>(d) * a * t.at(d - 1).at(k - 1);
            }
            if (k >= 2) {
                v -= c * t[d].at(k - 2);
            }
            t[d][k] = v;
        }
    }
    return t;
}

auto basis_ok(const Basis& b) -> bool {
    if (!std::isfinite(b.alpha) || !std::isfinite(b.beta) || std::abs(b.alpha) > 1000.0 ||
        std::abs(b.beta) > 1000.0) {
        return false;
    }
    switch (b.family) {
        case Family::gegenbauer: return b.alpha > -0.5 && b.alpha != 0.0;
        case Family::jacobi: return b.alpha > -1.0 && b.beta > -1.0;
        case Family::laguerre: return b.alpha > -1.0;
        default: return true;
    }
}

auto product_of(const DenseMatrix& a, const DenseMatrix& b) -> DenseMatrix {
    DenseMatrix c(a.rows(), b.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t k = 0; k < a.cols(); ++k) {
            const ComplexDouble s = a(i, k);
            if (s == ComplexDouble{}) {
                continue;
            }
            for (auto&& [out, in] : std::views::zip(c.row(i), b.row(k))) {
                out += s * in;
            }
        }
    }
    return c;
}

}  // namespace

// --- Nodes and polynomials -------------------------------------------------------

auto jacobi_rule(std::size_t n, double alpha, double beta, NodeType type) -> Result<GaussRule> {
    if (n == 0 || n > kMaxCollocationPoints || !exponent_ok(alpha) || !exponent_ok(beta) ||
        (type == NodeType::lobatto && n < 2)) {
        return make_error<GaussRule>(MathError::domain_error);
    }
    if (type == NodeType::gauss) {
        return gauss_jacobi(n, alpha, beta);
    }
    if (type == NodeType::radau_right) {
        auto left = jacobi_rule(n, beta, alpha, NodeType::radau_left);
        return left ? Result<GaussRule>{reversed(std::move(*left))} : left;
    }
    const bool lobatto = type == NodeType::lobatto;
    const std::size_t inner = n - (lobatto ? 2 : 1);
    GaussRule out;
    const auto branch = [&]() -> Result<void> {
        if (inner > 0) {
            // The interior points are Gauss points for the weight times the factors that vanish at
            // the fixed ends.
            const double a = alpha + (lobatto ? 1.0 : 0.0);
            const double b = beta + 1.0;
            if (a > 50.0 || b > 50.0) {
                return make_error<void>(MathError::domain_error);
            }
            return gauss_jacobi(inner, a, b).transform([&](auto rule) {
                for (const auto [x, w] : std::views::zip(rule.nodes, rule.weights)) {
                    out.nodes.push_back(x);
                    out.weights.push_back(w / (lobatto ? (1.0 - x) * (1.0 + x) : 1.0 + x));
                }
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<GaussRule> {
        const std::size_t big_n = lobatto ? inner + 1 : inner;
        const double first = big_n == 0 ? std::exp((alpha + beta + 1.0) * std::numbers::ln2 + std::lgamma(alpha + 1.0) +
                                                   std::lgamma(beta + 1.0) - std::lgamma(alpha + beta + 2.0))
                                        : end_weight(big_n, alpha, beta, lobatto);
        out.nodes.insert(out.nodes.begin(), -1.0);
        out.weights.insert(out.weights.begin(), first);
        if (lobatto) {
            out.nodes.push_back(1.0);
            out.weights.push_back(end_weight(big_n, beta, alpha, true));
        }
        return std::move(out);
    });
}

auto laguerre_rule(std::size_t n, double alpha, NodeType type) -> Result<GaussRule> {
    if (n == 0 || n > kMaxCollocationPoints || !exponent_ok(alpha) ||
        (type != NodeType::gauss && type != NodeType::radau_left)) {
        return make_error<GaussRule>(MathError::domain_error);
    }
    if (type == NodeType::gauss) {
        return gauss_laguerre(n, alpha);
    }
    GaussRule out{.nodes = {0.0}, .weights = {}};
    const auto count = static_cast<double>(n);
    out.weights.push_back(std::exp(std::log(alpha + 1.0) + 2.0 * std::lgamma(alpha + 1.0) + std::lgamma(count) -
                                   std::lgamma(count + alpha + 1.0)));
    const auto branch = [&]() -> Result<void> {
        if (n > 1) {
            if (alpha + 1.0 > 50.0) {
                return make_error<void>(MathError::domain_error);
            }
            return gauss_laguerre(n - 1, alpha + 1.0).transform([&](auto rule) {
                for (const auto [x, w] : std::views::zip(rule.nodes, rule.weights)) {
                    out.nodes.push_back(x);
                    out.weights.push_back(w / x);
                }
            });
        }
        return {};
    };
    return branch().and_then([&]() -> Result<GaussRule> { return std::move(out); });
}

auto basis_values(const Basis& basis, std::size_t n, double x, std::size_t order)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!basis_ok(basis) || n == 0 || n > kMaxCollocationPoints || order > 16 || !std::isfinite(x)) {
        return make_error<Out>(MathError::domain_error);
    }
    auto t = polynomial_table(basis, n, x, order);
    return all_finite(t.back()) ? Result<Out>{std::move(t.back())} : make_error<Out>(MathError::overflow);
}

auto series_value(const Basis& basis, std::span<const double> coefficients, double x, std::size_t order)
    -> Result<double> {
    if (!all_finite(coefficients)) {
        return make_error<double>(MathError::domain_error);
    }
    return basis_values(basis, coefficients.size(), x, order).and_then([&](const auto& p) -> Result<double> {
        const double sum = std::inner_product(p.begin(), p.end(), coefficients.begin(), 0.0);
        return std::isfinite(sum) ? Result<double>{sum} : make_error<double>(MathError::overflow);
    });
}

auto to_coefficients(const Basis& basis, const GaussRule& rule, std::span<const double> values)
    -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    const std::size_t n = values.size();
    if (!basis_ok(basis) || n == 0 || rule.nodes.size() != n || rule.weights.size() != n ||
        !distinct_nodes(rule.nodes) || !all_finite(rule.weights) || !all_finite(values)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out top(n, 0.0);
    Out bottom(n, 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        const auto p = polynomial_table(basis, n, rule.nodes[j], 0);
        for (std::size_t k = 0; k < n; ++k) {
            top[k] += rule.weights[j] * values[j] * p[0][k];
            bottom[k] += rule.weights[j] * p[0][k] * p[0][k];
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        top[k] /= bottom[k];
    }
    return all_finite(top) ? Result<Out>{std::move(top)} : make_error<Out>(MathError::overflow);
}

// --- Interpolation and differentiation --------------------------------------------

namespace {

// The barycentric weights by sign and logarithm, so that a thousand factors neither overflow nor
// vanish.
struct LogWeights {
    std::vector<double> logs;
    std::vector<double> signs;
    // w_j / w_i
    [[nodiscard]] auto ratio(std::size_t j, std::size_t i) const -> double {
        return signs[j] * signs[i] * std::exp(logs[j] - logs[i]);
    }
};
auto log_weights(std::span<const double> nodes) -> std::optional<LogWeights> {
    if (!distinct_nodes(nodes)) {
        return std::nullopt;
    }
    LogWeights out;
    for (std::size_t j = 0; j < nodes.size(); ++j) {
        double sum = 0.0;
        double sign = 1.0;
        for (std::size_t k = 0; k < nodes.size(); ++k) {
            if (k != j) {
                const double d = nodes[j] - nodes[k];
                sum -= std::log(std::abs(d));
                sign = d < 0.0 ? -sign : sign;
            }
        }
        out.logs.push_back(sum);
        out.signs.push_back(sign);
    }
    return out;
}

// The Lagrange polynomials of the nodes at x, which is not a node.
auto lagrange_values(std::span<const double> nodes, const LogWeights& w, double x) -> std::vector<double> {
    std::vector<double> logs;
    for (std::size_t j = 0; j < nodes.size(); ++j) {
        logs.push_back(w.logs[j] - std::log(std::abs(x - nodes[j])));
    }
    const double top = std::ranges::max(logs);
    std::vector<double> out;
    double sum = 0.0;
    double size = 0.0;
    for (std::size_t j = 0; j < nodes.size(); ++j) {
        const double term = w.signs[j] * (x < nodes[j] ? -1.0 : 1.0) * std::exp(logs[j] - top);
        out.push_back(term);
        sum += term;
        size += std::abs(term);
    }
    // Their sum is 1, which gives the common factor (the second barycentric form), unless the terms
    // cancel. That happens for clustered nodes seen from afar. The factor is then the product of all
    // x - x_k (the first form).
    if (std::abs(sum) > 1e-3 * size) {
        std::ranges::for_each(out, [sum](double& v) { v /= sum; });
        return out;
    }
    double whole = 0.0;
    double sign = 1.0;
    for (const double node : nodes) {
        whole += std::log(std::abs(x - node));
        sign = x < node ? -sign : sign;
    }
    for (std::size_t j = 0; j < nodes.size(); ++j) {
        out[j] = sign * w.signs[j] * (x < nodes[j] ? -1.0 : 1.0) * std::exp(logs[j] + whole);
    }
    return out;
}

}  // namespace

auto barycentric_weights(std::span<const double> nodes) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    const auto w = log_weights(nodes);
    if (!w) {
        return make_error<Out>(MathError::domain_error);
    }
    const double top = std::ranges::max(w->logs);
    Out out;
    for (const auto [log, sign] : std::views::zip(w->logs, w->signs)) {
        out.push_back(sign * std::exp(log - top));
        if (std::abs(out.back()) < std::numeric_limits<double>::min()) {
            return make_error<Out>(MathError::overflow);
        }
    }
    return out;
}

auto differentiation_matrix(std::span<const double> nodes, std::size_t order, Weight weight)
    -> Result<DenseMatrix> {
    const auto w = log_weights(nodes);
    const std::size_t n = nodes.size();
    if (!w || order > 16 || (weight == Weight::laguerre && std::ranges::any_of(nodes, [](double x) { return x < 0.0; }))) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    if (order == 0) {
        return DenseMatrix::identity(n);
    }
    // The weight w(x) at the nodes, and beta[l] = w^(l+1) / w.
    std::vector<double> alpha(n, 1.0);
    std::vector<std::vector<double>> beta(order, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        const double x = nodes[i];
        if (weight == Weight::hermite) {
            alpha[i] = std::exp(-0.5 * x * x);
            // w' = -x w, hence w^(l+1) = -x w^(l) - l w^(l-1).
            double older = 1.0;
            double newer = -x;
            for (std::size_t l = 0; l < order; ++l) {
                beta[l][i] = newer;
                const double next = -x * newer - static_cast<double>(l + 1) * older;
                older = newer;
                newer = next;
            }
        } else if (weight == Weight::laguerre) {
            alpha[i] = std::exp(-0.5 * x);
            double power = 1.0;
            for (std::size_t l = 0; l < order; ++l) {
                power *= -0.5;
                beta[l][i] = power;
            }
        }
    }
    if (std::ranges::contains(alpha, 0.0)) {
        return make_error<DenseMatrix>(MathError::overflow);
    }
    DenseMatrix d = DenseMatrix::identity(n);
    std::vector<std::vector<double>> y(order + 1, std::vector<double>(n, 0.0));  // row sums, per order
    // Welfert: each order from the one below, the diagonal by the sum that the weight implies.
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<double> inverse;
        std::vector<std::size_t> others;
        for (std::size_t k = 0; k < n; ++k) {
            if (k != i) {
                others.push_back(k);
                inverse.push_back(1.0 / (nodes[i] - nodes[k]));
            }
        }
        std::vector<double> column(others.size() + 1, 1.0);
        for (std::size_t l = 1; l <= order; ++l) {
            std::vector<double> next(others.size() + 1, 0.0);
            next.front() = beta.at(l - 1)[i];
            for (std::size_t q = 0; q < others.size(); ++q) {
                next.at(q + 1) = next[q] + static_cast<double>(l) * column[q] * inverse[q];
            }
            column = std::move(next);
            y[l][i] = column.back();
        }
    }
    std::vector<DenseMatrix> orders{DenseMatrix::identity(n)};
    for (std::size_t l = 1; l <= order; ++l) {
        DenseMatrix next(n, n);
        const DenseMatrix& last = orders.back();
        for (std::size_t i = 0; i < n; ++i) {
            double others_sum = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                if (i == j) {
                    continue;
                }
                // (w_j / w_i) is the ratio of barycentric weights; the weight function divides in.
                const double ratio = (alpha[i] / alpha[j]) * w->ratio(j, i);
                const double value = static_cast<double>(l) / (nodes[i] - nodes[j]) *
                                     (ratio * last(i, i).real() - last(i, j).real());
                next(i, j) = value;
                others_sum += value;
            }
            // Without a weight the rows of a derivative sum to zero, which is the accurate way.
            next(i, i) = weight == Weight::none ? -others_sum : y[l][i];
        }
        orders.push_back(std::move(next));
    }
    for (const ComplexDouble z : orders.back().entries()) {
        if (!std::isfinite(z.real())) {
            return make_error<DenseMatrix>(MathError::overflow);
        }
    }
    return std::move(orders.back());
}

auto interpolate(std::span<const double> nodes, std::span<const double> values, double x, std::size_t order)
    -> Result<double> {
    const auto w = log_weights(nodes);
    if (!w || values.size() != nodes.size() || !all_finite(values) || !std::isfinite(x)) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> f(values.begin(), values.end());
    return (order > 0 ? differentiation_matrix(nodes, order).transform([&](const auto& d) {
            for (std::size_t i = 0; i < f.size(); ++i) {
                double sum = 0.0;
                for (std::size_t j = 0; j < f.size(); ++j) {
                    sum += d(i, j).real() * values[j];
                }
                f[i] = sum;
            }
        }) : Result<void>{}).and_then([&]() -> Result<double> {
        for (const auto [node, value] : std::views::zip(nodes, f)) {
            if (x == node) {
                return std::isfinite(value) ? Result<double>{value} : make_error<double>(MathError::overflow);
            }
        }
        // Relative to the value at the nearest node, so that a large basis does not disturb near-constant
        // values. A difference of zero contributes nothing, even where its basis polynomial overflows.
        const auto basis = lagrange_values(nodes, *w, x);
        const auto nearest = std::ranges::min_element(nodes, {}, [x](double node) { return std::abs(x - node); });
        const double base = f.at(static_cast<std::size_t>(nearest - nodes.begin()));
        double result = base;
        double terms = 0.0;
        double size = 0.0;
        for (const auto [b, value] : std::views::zip(basis, f)) {
            size = std::max(size, std::abs(value));
            if (value != base) {
                result += b * (value - base);
                terms += std::abs(b * (value - base));
            }
        }
        if (!std::isfinite(result) || !std::isfinite(terms)) {
            return make_error<double>(MathError::overflow);
        }
        // The basis values are exponentials of sums of logarithms, whose rounding is relative to the logarithms.
        const double largest_log = std::ranges::max(nodes | std::views::transform([x](double v) { return std::abs(std::log(std::abs(x - v))); }));
        const double depth = largest_log + std::ranges::max(w->logs | std::views::transform([](double v) { return std::abs(v); }));
        const double rounding = std::numeric_limits<double>::epsilon() * (1.0 + depth);
        const bool lost = rounding * terms > 1e-3 * std::max(std::abs(result), size);
        return lost ? make_error<double>(MathError::inexact) : Result<double>{result};
    });
}

auto integration_matrix(std::span<const double> nodes, double lower) -> Result<DenseMatrix> {
    const auto w = log_weights(nodes);
    if (!w || !std::isfinite(lower)) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    const std::size_t n = nodes.size();
    return gauss_legendre(n / 2 + 1).and_then([&](auto rule) -> Result<DenseMatrix> {
        DenseMatrix s(n, n);
        for (std::size_t i = 0; i < n; ++i) {
            const double half = 0.5 * (nodes[i] - lower);
            for (const auto [t, weight] : std::views::zip(rule.nodes, rule.weights)) {
                const double x = lower + half * (t + 1.0);
                const auto hit = std::ranges::find(nodes, x);
                std::vector<double> basis(n, 0.0);
                if (hit != nodes.end()) {
                    basis.at(static_cast<std::size_t>(hit - nodes.begin())) = 1.0;
                } else {
                    basis = lagrange_values(nodes, *w, x);
                }
                for (std::size_t j = 0; j < n; ++j) {
                    s(i, j) += half * weight * basis[j];
                }
            }
        }
        for (const ComplexDouble z : s.entries()) {
            if (!std::isfinite(z.real())) {
                return make_error<DenseMatrix>(MathError::overflow);
            }
        }
        return std::move(s);
    });
}

auto fourier_derivative_matrix(std::size_t n, std::size_t order) -> Result<DenseMatrix> {
    if (n == 0 || n > kMaxCollocationPoints || order > 16) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    if (order == 1 && n % 2 == 0) {
        return fourier_differentiation_matrix(n).transform([n](const std::vector<std::vector<double>>& rows) {
            DenseMatrix d(n, n);
            for (std::size_t i = 0; i < n; ++i) {
                std::ranges::copy(rows[i], d.row(i).begin());
            }
            return d;
        });
    }
    // Sum over the modes; the Nyquist mode of an even n is a cosine, whose odd derivatives vanish
    // at the nodes.
    std::vector<double> first(n, order == 0 ? 1.0 / static_cast<double>(n) : 0.0);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t m = 1; 2 * m <= n; ++m) {
            const double angle = 2.0 * std::numbers::pi * static_cast<double>((m * j) % n) / static_cast<double>(n) +
                                 0.5 * std::numbers::pi * static_cast<double>(order % 4);
            const double share = 2 * m == n ? 1.0 : 2.0;
            first[j] += share * std::pow(static_cast<double>(m), static_cast<double>(order)) * std::cos(angle) /
                        static_cast<double>(n);
        }
    }
    DenseMatrix d(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            d(i, j) = first.at((i + n - j) % n);
        }
    }
    return d;
}

auto sinc_derivative_matrix(std::size_t n, double h, std::size_t order) -> Result<DenseMatrix> {
    if (n == 0 || n > kMaxCollocationPoints || order > 8 || !(h > 0.0) || !std::isfinite(h)) {
        return make_error<DenseMatrix>(MathError::domain_error);
    }
    // entry[s] = the derivative of sinc at the integer s: (1 / 2 pi) int (i w)^order e^{i w s} dw
    // over (-pi, pi), by parts.
    std::vector<double> entry(n, 0.0);
    const double scale = std::pow(h, -static_cast<double>(order));
    for (std::size_t s = 0; s < n; ++s) {
        double value = 0.0;
        if (s == 0) {
            const double sign = (order / 2) % 2 == 0 ? 1.0 : -1.0;
            value = order % 2 == 0 ? sign * std::pow(std::numbers::pi, static_cast<double>(order)) /
                                         static_cast<double>(order + 1)
                                   : 0.0;
        } else {
            const auto m = static_cast<double>(s);
            const double alternate = s % 2 == 0 ? 1.0 : -1.0;
            value = 0.0;  // I_0 = 0 away from the centre
            for (std::size_t k = 1; k <= order; ++k) {
                double boundary = 0.0;
                if (k % 2 == 1) {
                    const double sign = ((k - 1) / 2) % 2 == 0 ? 1.0 : -1.0;
                    boundary = sign * std::pow(std::numbers::pi, static_cast<double>(k - 1)) * alternate / m;
                }
                value = boundary - static_cast<double>(k) / m * value;
            }
        }
        entry[s] = scale * value;
        if (!std::isfinite(entry[s])) {
            return make_error<DenseMatrix>(MathError::overflow);
        }
    }
    DenseMatrix d(n, n);
    const double parity = order % 2 == 0 ? 1.0 : -1.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            d(i, j) = i >= j ? entry.at(i - j) : parity * entry.at(j - i);
        }
    }
    return d;
}

auto rational_chebyshev(std::size_t n, double scale, std::size_t order, RationalDomain domain)
    -> Result<RationalGrid> {
    if (n < 2 || n > kMaxCollocationPoints || order > 8 || !(scale > 0.0) || !std::isfinite(scale)) {
        return make_error<RationalGrid>(MathError::domain_error);
    }
    const std::vector<double> t = first_kind_points(n);
    const bool line = domain == RationalDomain::line;
    // d^order/dx^order = sum_j c_j(t) d^j/dt^j, with c_j = s^e p_j(t) (s = sqrt(1 - t^2)) on the
    // line and c_j = p_j(t) on the half line; p_j is a polynomial.
    using Poly = std::vector<double>;
    const auto add = [](Poly a, const Poly& b) {
        a.resize(std::max(a.size(), b.size()), 0.0);
        for (std::size_t i = 0; i < b.size(); ++i) {
            a[i] += b[i];
        }
        return a;
    };
    const auto times = [](const Poly& a, const Poly& b) {
        if (a.empty() || b.empty()) {
            return Poly{};
        }
        Poly c(a.size() + b.size() - 1, 0.0);
        for (std::size_t i = 0; i < a.size(); ++i) {
            for (std::size_t j = 0; j < b.size(); ++j) {
                c.at(i + j) += a[i] * b[j];
            }
        }
        return c;
    };
    const auto derivative = [](const Poly& a) {
        Poly d;
        for (std::size_t i = 1; i < a.size(); ++i) {
            d.push_back(static_cast<double>(i) * a[i]);
        }
        return d;
    };
    std::vector<Poly> p{Poly{1.0}};  // order 0
    for (std::size_t k = 0; k < order; ++k) {
        std::vector<Poly> next(k + 2);
        for (std::size_t j = 0; j <= k + 1; ++j) {
            const Poly own = j <= k ? p[j] : Poly{};
            const Poly below = j > 0 ? p.at(j - 1) : Poly{};
            const Poly inner = add(derivative(own), below);
            if (line) {
                // d/dx = (s^3 / scale) d/dt takes s^k p to s^(k+1) (-k t p + s^2 p') / scale.
                const auto power = static_cast<double>(k);
                next[j] = times(add(times(Poly{0.0, -power}, own), times(Poly{1.0, 0.0, -1.0}, inner)),
                                Poly{1.0 / scale});
            } else {
                next[j] = times(times(Poly{1.0, -2.0, 1.0}, inner), Poly{0.5 / scale});
            }
        }
        p = std::move(next);
    }
    RationalGrid out{.nodes = {}, .derivative = DenseMatrix(n, n)};
    for (const double v : t) {
        out.nodes.push_back(line ? scale * v / std::sqrt((1.0 - v) * (1.0 + v)) : scale * (1.0 + v) / (1.0 - v));
    }
    return try_for_each(std::views::iota(0UZ, order + 1), [&](std::size_t j) -> Result<void> {
        return differentiation_matrix(t, j).transform([&](const auto& d) {
            for (std::size_t i = 0; i < n; ++i) {
                double value = 0.0;
                for (std::size_t q = p[j].size(); q-- > 0;) {
                    value = value * t[i] + p[j][q];
                }
                if (line) {
                    const double s = std::sqrt((1.0 - t[i]) * (1.0 + t[i]));
                    value *= std::pow(s, static_cast<double>(order));
                }
                for (std::size_t q = 0; q < n; ++q) {
                    out.derivative(i, q) += value * d(i, q);
                }
            }
        });
    }).and_then([&]() -> Result<RationalGrid> { return std::move(out); });
}

// --- Chebyshev series ------------------------------------------------------------

namespace {

// Coefficients of the interpolant at the n Lobatto points (ascending values).
template <class T>
auto lobatto_coefficients(std::span<const T> values) -> std::vector<T> {
    const std::size_t n = values.size();
    if (n == 1) {
        return {values.front()};
    }
    const std::size_t top = n - 1;
    std::vector<double> cosine;
    for (std::size_t i = 0; i < 2 * top; ++i) {
        cosine.push_back(std::cos(std::numbers::pi * static_cast<double>(i) / static_cast<double>(top)));
    }
    std::vector<T> c(n, T{});
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            const double half = j == 0 || j == top ? 0.5 : 1.0;
            // x_j = cos((top - j) pi / top).
            c[k] += half * values[j] * cosine.at((k * (top - j)) % (2 * top));
        }
        c[k] *= (k == 0 || k == top ? 1.0 : 2.0) / static_cast<double>(top);
    }
    return c;
}

// The degree at which to cut, if the tail has decayed below the tolerance.
template <class T>
auto settled_length(const std::vector<T>& c, double tolerance) -> std::optional<std::size_t> {
    double largest = 0.0;
    for (const T& v : c) {
        largest = std::max(largest, std::abs(v));
    }
    if (largest == 0.0) {
        return 1;
    }
    const std::size_t tail = std::max<std::size_t>(3, c.size() / 8);
    const double level = tolerance * largest;
    for (std::size_t k = c.size() - std::min(tail, c.size()); k < c.size(); ++k) {
        if (std::abs(c[k]) > level) {
            return std::nullopt;
        }
    }
    std::size_t length = c.size();
    while (length > 1 && std::abs(c.at(length - 1)) <= level) {
        --length;
    }
    return length;
}

// sum c_k T_k^(order)(t).
template <class T>
auto chebyshev_sum(std::span<const T> c, double t, std::size_t order) -> T {
    const auto table = polynomial_table({Family::chebyshev}, c.size(), t, order);
    T sum{};
    for (std::size_t k = 0; k < c.size(); ++k) {
        sum += c[k] * table.back()[k];
    }
    return sum;
}

auto interval_ok(double a, double b) -> bool { return std::isfinite(b - a) && a < b; }

}  // namespace

auto evaluate_series(const ChebyshevSeries& series, double x) -> Result<double> {
    if (!interval_ok(series.a, series.b) || series.coefficients.empty() ||
        series.coefficients.size() > 2 * kMaxCollocationPoints * 4 + 1 || !all_finite(series.coefficients) ||
        !(x >= series.a && x <= series.b)) {
        return make_error<double>(MathError::domain_error);
    }
    const double t = std::clamp((2.0 * x - series.a - series.b) / (series.b - series.a), -1.0, 1.0);
    // Clenshaw.
    double b1 = 0.0;
    double b2 = 0.0;
    for (std::size_t k = series.coefficients.size(); k-- > 1;) {
        const double b0 = series.coefficients[k] + 2.0 * t * b1 - b2;
        b2 = b1;
        b1 = b0;
    }
    const double sum = series.coefficients.front() + t * b1 - b2;
    return std::isfinite(sum) ? Result<double>{sum} : make_error<double>(MathError::overflow);
}

auto fit_chebyshev(const std::function<double(double)>& f, double a, double b, double tolerance)
    -> Result<ChebyshevSeries> {
    if (!f || !interval_ok(a, b) || !(tolerance > 0.0 && tolerance < 1.0)) {
        return make_error<ChebyshevSeries>(MathError::domain_error);
    }
    for (std::size_t n = 17; n <= 4097; n = 2 * n - 1) {
        std::vector<double> values;
        for (const double t : lobatto_points(n)) {
            values.push_back(f(std::clamp(0.5 * (a + b) + 0.5 * (b - a) * t, a, b)));
        }
        if (!all_finite(values)) {
            return make_error<ChebyshevSeries>(MathError::domain_error);
        }
        auto c = lobatto_coefficients<double>(values);
        if (const auto length = settled_length(c, tolerance)) {
            c.resize(*length);
            return ChebyshevSeries{a, b, std::move(c)};
        }
    }
    return make_error<ChebyshevSeries>(MathError::not_converged);
}

// --- Boundary value problems ----------------------------------------------------------

namespace {

auto problem_ok(const DifferentialOperator& op, std::span<const LinearCondition> conditions, double a,
                double b) -> bool {
    if (op.size() < 2 || op.size() > 9 || !op.back() || !interval_ok(a, b)) {
        return false;
    }
    const std::size_t m = op.size() - 1;
    return conditions.size() == m && std::ranges::all_of(conditions, [&](const LinearCondition& c) {
               return c.left.size() <= m && c.right.size() <= m && all_finite(c.left) && all_finite(c.right) &&
                      std::isfinite(c.value.real()) && std::isfinite(c.value.imag());
           });
}

// The rows of an operator: entry (i, k) is (L phi_k)(x_i), with phi_k = T_k on [a, b], for points
// given on [-1, 1].
auto operator_rows(const DifferentialOperator& op, std::span<const double> points, std::size_t n, double a,
                   double b) -> Result<DenseMatrix> {
    DenseMatrix out(points.size(), n);
    const double slope = 2.0 / (b - a);
    for (std::size_t i = 0; i < points.size(); ++i) {
        const double x = 0.5 * (a + b) + 0.5 * (b - a) * points[i];
        const auto table = polynomial_table({Family::chebyshev}, n, points[i], op.size() - 1);
        double factor = 1.0;
        for (std::size_t d = 0; d < op.size(); ++d) {
            if (op[d]) {
                const ComplexDouble c = op[d](x) * factor;
                if (!std::isfinite(c.real()) || !std::isfinite(c.imag())) {
                    return make_error<DenseMatrix>(MathError::domain_error);
                }
                for (std::size_t k = 0; k < n; ++k) {
                    out(i, k) += c * table[d][k];
                }
            }
            factor *= slope;
        }
    }
    return out;
}

// One row per condition, over Chebyshev coefficients.
auto condition_rows(std::span<const LinearCondition> conditions, std::size_t order, std::size_t n, double a,
                    double b) -> DenseMatrix {
    DenseMatrix out(conditions.size(), n);
    const double slope = 2.0 / (b - a);
    const auto left = polynomial_table({Family::chebyshev}, n, -1.0, order);
    const auto right = polynomial_table({Family::chebyshev}, n, 1.0, order);
    for (std::size_t i = 0; i < conditions.size(); ++i) {
        const auto add = [&](const std::vector<ComplexDouble>& side, const auto& table) {
            double factor = 1.0;
            for (std::size_t d = 0; d < side.size(); ++d) {
                for (std::size_t k = 0; k < n; ++k) {
                    out(i, k) += side[d] * factor * table[d][k];
                }
                factor *= slope;
            }
        };
        add(conditions[i].left, left);
        add(conditions[i].right, right);
    }
    return out;
}

// Conditions above, equations below, each row scaled to unit size, then solved. division_by_zero where
// the matrix is singular to rounding: its error could then exceed a hundredth of the solution.
auto solve_scaled(DenseMatrix a, ComplexVector rhs) -> Result<ConditionedSolution> {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        double size = 0.0;
        for (const ComplexDouble z : a.row(i)) {
            size = std::max(size, std::abs(z));
        }
        if (!(size > 0.0) || !std::isfinite(size)) {
            return make_error<ConditionedSolution>(size == 0.0 ? MathError::division_by_zero : MathError::overflow);
        }
        for (ComplexDouble& z : a.row(i)) {
            z /= size;
        }
        rhs[i] /= size;
    }
    return solve_conditioned(a, rhs).and_then([](ConditionedSolution s) {
        const bool singular = !(std::numeric_limits<double>::epsilon() * s.amplification <= 1e-2);
        return singular ? make_error<ConditionedSolution>(MathError::division_by_zero)
                        : Result<ConditionedSolution>{std::move(s)};
    });
}

auto solve_rectangular(const BoundaryValueProblem& p, std::size_t n) -> Result<ConditionedSolution> {
    const std::size_t m = p.op.size() - 1;
    const std::vector<double> points = first_kind_points(n - m);
    return operator_rows(p.op, points, n, p.a, p.b).and_then([&](const auto& rows) -> Result<ConditionedSolution> {
        const DenseMatrix conditions = condition_rows(p.conditions, m, n, p.a, p.b);
        DenseMatrix system(n, n);
        ComplexVector rhs(n);
        for (std::size_t i = 0; i < m; ++i) {
            std::ranges::copy(conditions.row(i), system.row(i).begin());
            rhs[i] = p.conditions[i].value;
        }
        for (std::size_t i = m; i < n; ++i) {
            std::ranges::copy(rows.row(i - m), system.row(i).begin());
            const double x = 0.5 * (p.a + p.b) + 0.5 * (p.b - p.a) * points.at(i - m);
            rhs[i] = p.rhs ? p.rhs(x) : ComplexDouble{};
        }
        if (!all_finite(rhs)) {
            return make_error<ConditionedSolution>(MathError::domain_error);
        }
        return solve_scaled(std::move(system), std::move(rhs));
    });
}

auto size_ok(const BoundaryValueProblem& p, std::size_t n) -> bool {
    return problem_ok(p.op, p.conditions, p.a, p.b) && n >= p.op.size() && n <= kMaxCollocationPoints;
}

}  // namespace

auto evaluate_solution(const SpectralSolution& u, double x, std::size_t order) -> Result<ComplexDouble> {
    if (!interval_ok(u.a, u.b) || u.coefficients.empty() || u.coefficients.size() > kMaxCollocationPoints ||
        !all_finite(u.coefficients) || order > 16 || !(x >= u.a && x <= u.b)) {
        return make_error<ComplexDouble>(MathError::domain_error);
    }
    const double t = std::clamp((2.0 * x - u.a - u.b) / (u.b - u.a), -1.0, 1.0);
    const ComplexDouble v = chebyshev_sum<ComplexDouble>(u.coefficients, t, order) *
                            std::pow(2.0 / (u.b - u.a), static_cast<double>(order));
    return std::isfinite(v.real()) && std::isfinite(v.imag()) ? Result<ComplexDouble>{v}
                                                             : make_error<ComplexDouble>(MathError::overflow);
}

auto solve_collocation(const BoundaryValueProblem& problem, std::size_t n) -> Result<SpectralSolution> {
    if (!size_ok(problem, n)) {
        return make_error<SpectralSolution>(MathError::domain_error);
    }
    return solve_rectangular(problem, n).and_then([&](auto c) -> Result<SpectralSolution> { return SpectralSolution{problem.a, problem.b, std::move(c.x)}; });
}

auto solve_adaptive(const BoundaryValueProblem& problem, double tolerance) -> Result<SpectralSolution> {
    if (!size_ok(problem, 17) || !(tolerance > 0.0 && tolerance < 1.0)) {
        return make_error<SpectralSolution>(MathError::domain_error);
    }
    std::optional<ComplexVector> doubtful;  // the last settled solution, not yet confirmed
    for (std::size_t n = 17; n <= 513; n = 2 * n - 1) {
        auto solved = solve_rectangular(problem, n);
        if (!solved) {
            return make_error<SpectralSolution>(solved.error());
        }
        ComplexVector& c = solved->x;
        const auto length = settled_length(c, tolerance);
        if (!length) {
            doubtful.reset();
            continue;
        }
        c.resize(*length);
        // What is cut off acts like a change of the equations of relative size `tolerance`. Where the
        // problem would enlarge that to more than 1e-4, as near a problem with no solution, the next
        // degree must give the same.
        if (tolerance * solved->amplification > 1e-4) {
            const auto agrees = [&c](ComplexVector before) {
                before.resize(std::max(before.size(), c.size()));
                double change = 0.0;
                double size = 0.0;
                for (std::size_t k = 0; k < before.size(); ++k) {
                    const ComplexDouble now = k < c.size() ? c[k] : ComplexDouble{};
                    change = std::max(change, std::abs(now - before[k]));
                    size = std::max(size, std::abs(now));
                }
                return change <= 1e-3 * size;
            };
            if (!doubtful || !agrees(*doubtful)) {
                doubtful = c;
                continue;
            }
        }
        return SpectralSolution{problem.a, problem.b, std::move(c)};
    }
    return make_error<SpectralSolution>(MathError::not_converged);
}

namespace {

// An orthonormal basis of the vectors x with rows x = 0, as the columns of the result; nothing if
// the rows are dependent.
auto null_space(const DenseMatrix& rows) -> std::optional<DenseMatrix> {
    const std::size_t n = rows.cols();
    std::vector<ComplexVector> q;
    const auto add = [&](ComplexVector v) {
        const auto size = [](const ComplexVector& x) {
            double s = 0.0;
            for (const ComplexDouble z : x) {
                s = std::hypot(s, std::abs(z));
            }
            return s;
        };
        const double before = size(v);
        for (int pass = 0; pass < 2; ++pass) {
            for (const auto& u : q) {
                ComplexDouble dot{};
                for (const auto [a, b] : std::views::zip(u, v)) {
                    dot += std::conj(a) * b;
                }
                for (auto&& [a, b] : std::views::zip(u, v)) {
                    b -= dot * a;
                }
            }
        }
        const double after = size(v);
        if (!(after > 1e-10 * before)) {
            return false;
        }
        for (ComplexDouble& z : v) {
            z /= after;
        }
        q.push_back(std::move(v));
        return true;
    };
    for (std::size_t i = 0; i < rows.rows(); ++i) {
        ComplexVector v;
        for (const ComplexDouble z : rows.row(i)) {
            v.push_back(std::conj(z));
        }
        if (!add(std::move(v))) {
            return std::nullopt;
        }
    }
    for (std::size_t j = 0; j < n && q.size() < n; ++j) {
        // The unit vectors outside the span complete the basis.
        ComplexVector v(n);
        v[j] = 1.0;
        add(std::move(v));
    }
    if (q.size() != n) {
        return std::nullopt;
    }
    DenseMatrix z(n, n - rows.rows());
    for (std::size_t j = 0; j < z.cols(); ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            z(i, j) = q.at(rows.rows() + j)[i];
        }
    }
    return z;
}

auto apply_matrix(const DenseMatrix& a, std::span<const ComplexDouble> x) -> ComplexVector {
    ComplexVector y(a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (const auto [c, v] : std::views::zip(a.row(i), x)) {
            y[i] += c * v;
        }
    }
    return y;
}

}  // namespace

auto solve_weighted_residual(const BoundaryValueProblem& problem, std::size_t n, Method method)
    -> Result<SpectralSolution> {
    if (!size_ok(problem, n)) {
        return make_error<SpectralSolution>(MathError::domain_error);
    }
    const std::size_t m = problem.op.size() - 1;
    const std::size_t tests = n - m;
    // The Chebyshev weight for tau, the plain inner product otherwise.
    return (method == Method::tau ? jacobi_rule(2 * n + 16 > kMaxCollocationPoints ? kMaxCollocationPoints : 2 * n + 16, -0.5, -0.5)
                                            : gauss_legendre(std::min(2 * n + 16, kMaxCollocationPoints))).and_then([&](const auto& rule) -> Result<SpectralSolution> {
        return operator_rows(problem.op, rule.nodes, n, problem.a, problem.b).and_then([&](const auto& rows) -> Result<SpectralSolution> {
            const DenseMatrix conditions = condition_rows(problem.conditions, m, n, problem.a, problem.b);
            ComplexVector f;
            for (const double t : rule.nodes) {
                f.push_back(problem.rhs ? problem.rhs(0.5 * (problem.a + problem.b) + 0.5 * (problem.b - problem.a) * t)
                                        : ComplexDouble{});
            }
            if (!all_finite(f)) {
                return make_error<SpectralSolution>(MathError::domain_error);
            }
            // The test functions at the quadrature points, times the weights.
            DenseMatrix test(tests, rule.nodes.size());
            std::optional<DenseMatrix> trial;
            if (method != Method::tau) {
                trial = null_space(conditions);
                if (!trial) {
                    return make_error<SpectralSolution>(MathError::division_by_zero);
                }
            }
            for (std::size_t q = 0; q < rule.nodes.size(); ++q) {
                const auto family = method == Method::petrov_galerkin ? Family::legendre : Family::chebyshev;
                const auto p = polynomial_table({family}, n, rule.nodes[q], 0);
                for (std::size_t i = 0; i < tests; ++i) {
                    ComplexDouble value = p[0][i];
                    if (method == Method::galerkin) {
                        value = {};
                        for (std::size_t k = 0; k < n; ++k) {
                            value += std::conj(trial->operator()(k, i)) * p[0][k];
                        }
                    }
                    test(i, q) = value * rule.weights[q];
                }
            }
            const DenseMatrix weighted = product_of(test, rows);
            const ComplexVector moments = apply_matrix(test, f);
            DenseMatrix system(n, n);
            ComplexVector rhs(n);
            for (std::size_t i = 0; i < m; ++i) {
                std::ranges::copy(conditions.row(i), system.row(i).begin());
                rhs[i] = problem.conditions[i].value;
            }
            for (std::size_t i = 0; i < tests; ++i) {
                std::ranges::copy(weighted.row(i), system.row(i + m).begin());
                rhs.at(i + m) = moments[i];
            }
            // The conditions determine the part outside the trial space, the equations the part inside.
            return solve_scaled(std::move(system), std::move(rhs)).and_then([&](auto c) -> Result<SpectralSolution> { return SpectralSolution{problem.a, problem.b, std::move(c.x)}; });
        });
    });
}

auto collocation_eigenvalues(const DifferentialOperator& l, const DifferentialOperator& mass,
                             std::span<const LinearCondition> conditions, double a, double b, std::size_t n)
    -> Result<std::vector<CollocationMode>> {
    using Out = std::vector<CollocationMode>;
    if (!problem_ok(l, conditions, a, b) || mass.empty() || mass.size() > l.size() || n < l.size() ||
        n > kMaxCollocationPoints) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t order = l.size() - 1;
    const std::vector<double> points = first_kind_points(n - order);
    return zip_results(operator_rows(l, points, n, a, b), operator_rows(mass, points, n, a, b)).and_then(unpacked([&](const auto& left, const auto& right) -> Result<Out> {
        const auto z = null_space(condition_rows(conditions, order, n, a, b));
        if (!z) {
            return make_error<Out>(MathError::division_by_zero);
        }
        const DenseMatrix lz = product_of(left, *z);
        const DenseMatrix mz = product_of(right, *z);
        const std::size_t size = n - order;
        DenseMatrix reduced(size, size);
        return try_for_each(std::views::iota(0UZ, size), [&](std::size_t j) -> Result<void> {
            ComplexVector column(size);
            for (std::size_t i = 0; i < size; ++i) {
                column[i] = lz(i, j);
            }
            return solve_linear(mz, column).transform([&](const auto& y) {
                for (std::size_t i = 0; i < size; ++i) {
                    reduced(i, j) = y[i];
                }
            });
        }).and_then([&] { return general_eigen(reduced); }).and_then([&](const auto& eigen) -> Result<Out> {
            const auto frobenius = [](const DenseMatrix& d) {
                double s = 0.0;
                for (const ComplexDouble v : d.entries()) {
                    s = std::hypot(s, std::abs(v));
                }
                return s;
            };
            const double l_size = frobenius(lz);
            const double m_size = frobenius(mz);
            Out out;
            // general_eigen gives decreasing modulus.
            for (auto pair = eigen.pairs.rbegin(); pair != eigen.pairs.rend(); ++pair) {
                ComplexVector c = apply_matrix(*z, pair->vector);
                const ComplexVector lx = apply_matrix(lz, pair->vector);
                const ComplexVector mx = apply_matrix(mz, pair->vector);
                double r = 0.0;
                for (const auto [u, v] : std::views::zip(lx, mx)) {
                    r = std::hypot(r, std::abs(u - pair->value * v));
                }
                out.push_back({.value = pair->value,
                               .function = {a, b, std::move(c)},
                               .residual = r / (l_size + std::abs(pair->value) * m_size)});
            }
            return std::move(out);
        });
    }));
}

// --- Ultraspherical ----------------------------------------------------------------

namespace {

// Multiplication by x in the coefficients of C^lambda (Chebyshev T for lambda = 0), applied to m
// on the left.
auto times_x(std::size_t lambda, const DenseMatrix& m) -> DenseMatrix {
    DenseMatrix out(m.rows(), m.cols());
    const auto l = static_cast<double>(lambda);
    for (std::size_t k = 0; k < m.rows(); ++k) {
        const auto n = static_cast<double>(k);
        const double up = lambda == 0 ? (k == 0 ? 1.0 : 0.5) : (n + 1.0) / (2.0 * (n + l));
        const double down = lambda == 0 ? 0.5 : (n + 2.0 * l - 1.0) / (2.0 * (n + l));
        for (std::size_t j = 0; j < m.cols(); ++j) {
            const ComplexDouble v = m(k, j);
            if (v == ComplexDouble{}) {
                continue;
            }
            if (k + 1 < m.rows()) {
                out(k + 1, j) += up * v;
            }
            if (k > 0) {
                out(k - 1, j) += down * v;
            }
        }
    }
    return out;
}

// The conversion from C^lambda to C^(lambda+1) applied to m on the left.
auto convert(std::size_t lambda, const DenseMatrix& m) -> DenseMatrix {
    DenseMatrix out(m.rows(), m.cols());
    const auto l = static_cast<double>(lambda);
    for (std::size_t i = 0; i < m.rows(); ++i) {
        const auto n = static_cast<double>(i);
        const double here = lambda == 0 ? (i == 0 ? 1.0 : 0.5) : l / (l + n);
        const double above = lambda == 0 ? -0.5 : -l / (l + n + 2.0);
        for (std::size_t j = 0; j < m.cols(); ++j) {
            out(i, j) = here * m(i, j) + (i + 2 < m.rows() ? above * m(i + 2, j) : ComplexDouble{});
        }
    }
    return out;
}

// M[a] X in C^lambda, where a = sum a_k T_k, by Clenshaw's recurrence in the operator of x.
auto multiply_series(std::size_t lambda, std::span<const ComplexDouble> a, const DenseMatrix& x)
    -> DenseMatrix {
    DenseMatrix b1(x.rows(), x.cols());
    DenseMatrix b2(x.rows(), x.cols());
    for (std::size_t k = a.size(); k-- > 1;) {
        DenseMatrix b0 = times_x(lambda, b1);
        for (std::size_t i = 0; i < x.rows(); ++i) {
            for (std::size_t j = 0; j < x.cols(); ++j) {
                b0(i, j) = a[k] * x(i, j) + 2.0 * b0(i, j) - b2(i, j);
            }
        }
        b2 = std::move(b1);
        b1 = std::move(b0);
    }
    DenseMatrix out = times_x(lambda, b1);
    for (std::size_t i = 0; i < x.rows(); ++i) {
        for (std::size_t j = 0; j < x.cols(); ++j) {
            out(i, j) += a.front() * x(i, j) - b2(i, j);
        }
    }
    return out;
}

auto complex_series(const Coefficient& f, double a, double b) -> Result<ComplexVector> {
    if (!f) {
        return ComplexVector{};
    }
    return zip_results(fit_chebyshev([&](double x) { return f(x).real(); }, a, b, 1e-14), fit_chebyshev([&](double x) { return f(x).imag(); }, a, b, 1e-14)).and_then(unpacked([&](const auto& re, const auto& im) -> Result<ComplexVector> {
        ComplexVector c(std::max(re.coefficients.size(), im.coefficients.size()));
        for (std::size_t k = 0; k < re.coefficients.size(); ++k) {
            c[k] += re.coefficients[k];
        }
        for (std::size_t k = 0; k < im.coefficients.size(); ++k) {
            c[k] += ComplexDouble{0.0, im.coefficients[k]};
        }
        return std::move(c);
    }));
}

}  // namespace

auto ultraspherical_system(const BoundaryValueProblem& problem, std::size_t n) -> Result<UltrasphericalSystem> {
    using Out = UltrasphericalSystem;
    if (!size_ok(problem, n)) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t m = problem.op.size() - 1;
    std::vector<ComplexVector> series;
    std::size_t degree = 0;
    return try_for_each(problem.op, [&](const auto& a) -> Result<void> {
        return complex_series(a, problem.a, problem.b).transform([&](auto c) {
            degree = std::max(degree, c.empty() ? 0 : c.size() - 1);
            series.push_back(std::move(c));
        });
    }).and_then([&]() -> Result<Out> {
        // Work in a space large enough that the truncation to n rows is exact.
        const std::size_t wide = n + degree + 2 * m + 2;
        if (wide > 2 * kMaxCollocationPoints) {
            return make_error<Out>(MathError::domain_error);
        }
        DenseMatrix total(wide, n);
        const double slope = 2.0 / (problem.b - problem.a);
        for (std::size_t d = 0; d <= m; ++d) {
            if (series[d].empty()) {
                continue;
            }
            // D_d: T coefficients to C^(d) coefficients of the derivative.
            DenseMatrix block(wide, n);
            double factor = std::pow(slope, static_cast<double>(d));
            for (std::size_t j = 1; j < d; ++j) {
                factor *= 2.0 * static_cast<double>(j);
            }
            for (std::size_t k = d; k < n; ++k) {
                block(k - d, k) = d == 0 ? 1.0 : factor * static_cast<double>(k);
            }
            block = multiply_series(d, series[d], block);
            for (std::size_t lambda = d; lambda < m; ++lambda) {
                block = convert(lambda, block);
            }
            for (std::size_t i = 0; i < wide; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    total(i, j) += block(i, j);
                }
            }
        }
        return complex_series(problem.rhs, problem.a, problem.b).and_then([&](const auto& f) -> Result<Out> {
            DenseMatrix rhs(std::max(wide, f.size() + 2 * m), 1);
            for (std::size_t k = 0; k < f.size(); ++k) {
                rhs(k, 0) = f[k];
            }
            for (std::size_t lambda = 0; lambda < m; ++lambda) {
                rhs = convert(lambda, rhs);
            }
            Out out{.matrix = DenseMatrix(n, n), .rhs = ComplexVector(n)};
            const DenseMatrix conditions = condition_rows(problem.conditions, m, n, problem.a, problem.b);
            for (std::size_t i = 0; i < m; ++i) {
                std::ranges::copy(conditions.row(i), out.matrix.row(i).begin());
                out.rhs[i] = problem.conditions[i].value;
            }
            for (std::size_t i = m; i < n; ++i) {
                const std::size_t row = i - m;
                std::ranges::copy(total.row(row), out.matrix.row(i).begin());
                out.rhs[i] = rhs(row, 0);
                for (std::size_t j = 0; j < n; ++j) {
                    if (total(row, j) != ComplexDouble{}) {
                        out.upper_bandwidth = std::max(out.upper_bandwidth, j > row ? j - row : 0);
                        out.lower_bandwidth = std::max(out.lower_bandwidth, row > j ? row - j : 0);
                    }
                }
            }
            if (!all_finite(out.matrix.entries()) || !all_finite(out.rhs)) {
                return make_error<Out>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

auto solve_ultraspherical(const BoundaryValueProblem& problem, std::size_t n) -> Result<SpectralSolution> {
    return ultraspherical_system(problem, n).and_then([&](auto system) { return solve_scaled(std::move(system.matrix), std::move(system.rhs)); }).and_then([&](auto c) -> Result<SpectralSolution> { return SpectralSolution{problem.a, problem.b, std::move(c.x)}; });
}

}  // namespace nimblecas
