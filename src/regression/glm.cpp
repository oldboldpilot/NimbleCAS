// Generalized linear models.
// @author Olumuyiwa Oluwasanmi
module nimblecas.regression;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

using Values = std::vector<double>;

struct Mean {
    double mu{};
    double complement{};  // 1 - mu, kept separately for the binomial links
    double slope{};       // d mu / d eta
};

[[nodiscard]] auto inverse_link(GlmLink link, double eta) -> Mean {
    switch (link) {
        case GlmLink::identity: return {eta, 1.0 - eta, 1.0};
        case GlmLink::log: {
            const double mu = std::exp(eta);
            return {mu, 1.0 - mu, mu};
        }
        case GlmLink::logit: {
            const double e = std::exp(-std::abs(eta));
            const double small = e / (1.0 + e);
            const double large = 1.0 / (1.0 + e);
            const double slope = small * large;
            return eta >= 0.0 ? Mean{large, small, slope} : Mean{small, large, slope};
        }
        case GlmLink::probit:
            return {0.5 * std::erfc(-eta / std::numbers::sqrt2),
                    0.5 * std::erfc(eta / std::numbers::sqrt2),
                    std::exp(-0.5 * eta * eta) * std::numbers::inv_sqrtpi / std::numbers::sqrt2};
        case GlmLink::cloglog: {
            const double e = std::exp(eta);
            return {-std::expm1(-e), std::exp(-e), std::exp(eta - e)};
        }
        case GlmLink::inverse: {
            const double mu = 1.0 / eta;
            return {mu, 1.0 - mu, -mu * mu};
        }
    }
    return {};
}

[[nodiscard]] auto link_of(GlmLink link, double mu) -> double {
    switch (link) {
        case GlmLink::identity: return mu;
        case GlmLink::log: return std::log(mu);
        case GlmLink::logit: return std::log(mu) - std::log1p(-mu);
        // Only the starting point of a fit: the logistic value is close enough.
        case GlmLink::probit: return (std::log(mu) - std::log1p(-mu)) / 1.7;
        case GlmLink::cloglog: return std::log(-std::log1p(-mu));
        case GlmLink::inverse: return 1.0 / mu;
    }
    return 0.0;
}

[[nodiscard]] auto allowed(GlmFamily family, GlmLink link) -> bool {
    using enum GlmLink;
    switch (family) {
        case GlmFamily::gaussian: return link == identity || link == log || link == inverse;
        case GlmFamily::binomial: return link == logit || link == probit || link == cloglog;
        case GlmFamily::poisson:
        case GlmFamily::negative_binomial: return link == log || link == identity;
        case GlmFamily::gamma: return link == inverse || link == log || link == identity;
    }
    return false;
}

[[nodiscard]] auto in_support(GlmFamily family, double y) -> bool {
    switch (family) {
        case GlmFamily::gaussian: return std::isfinite(y);
        case GlmFamily::binomial: return y >= 0.0 && y <= 1.0;
        case GlmFamily::poisson:
        case GlmFamily::negative_binomial: return y >= 0.0 && std::isfinite(y);
        case GlmFamily::gamma: return y > 0.0 && std::isfinite(y);
    }
    return false;
}

[[nodiscard]] auto valid_mean(GlmFamily family, const Mean& m) -> bool {
    if (!std::isfinite(m.mu) || !std::isfinite(m.slope)) {
        return false;
    }
    switch (family) {
        case GlmFamily::gaussian: return true;
        // Exactly 0 or 1 is an underflow. It is admissible where the response agrees: elsewhere
        // the deviance is infinite.
        case GlmFamily::binomial: return m.mu >= 0.0 && m.complement >= 0.0;
        case GlmFamily::poisson:
        case GlmFamily::negative_binomial:
        case GlmFamily::gamma: return m.mu > 0.0;
    }
    return false;
}

[[nodiscard]] auto variance(const GlmSpec& spec, const Mean& m) -> double {
    switch (spec.family) {
        case GlmFamily::gaussian: return 1.0;
        case GlmFamily::binomial: return m.mu * m.complement;
        case GlmFamily::poisson: return m.mu;
        case GlmFamily::gamma: return m.mu * m.mu;
        case GlmFamily::negative_binomial: return m.mu + m.mu * m.mu / spec.shape;
    }
    return 1.0;
}

// y - mu, from the complement where mu is close to 1.
[[nodiscard]] auto residual(GlmFamily family, double y, const Mean& m) -> double {
    return family == GlmFamily::binomial && m.mu > 0.5 ? (y - 1.0) + m.complement : y - m.mu;
}

// a log((a + d) / a) for a > 0 and d > -a.
[[nodiscard]] auto scaled_log_ratio(double a, double d) -> double {
    return a * (std::abs(d) < 0.5 * a ? std::log1p(d / a) : std::log(a + d) - std::log(a));
}

[[nodiscard]] auto unit_deviance(const GlmSpec& spec, double y, const Mean& m) -> double {
    const double d = residual(spec.family, y, m);
    double value = 0.0;
    switch (spec.family) {
        case GlmFamily::gaussian: value = d * d; break;
        case GlmFamily::binomial:
            value = 2.0 * (deviance_term(y, m.mu, d) + deviance_term(1.0 - y, m.complement, -d));
            break;
        case GlmFamily::poisson: value = 2.0 * deviance_term(y, m.mu, d); break;
        case GlmFamily::gamma: value = 2.0 * deviance_term(m.mu, y, -d) / m.mu; break;
        case GlmFamily::negative_binomial: {
            const double k = spec.shape;
            if (k > m.mu) {
                value = 2.0 * (deviance_term(y, m.mu, d) - deviance_term(y + k, m.mu + k, d));
            } else {
                // y log(y (mu + k) / (mu (y + k))) - k log((y + k) / (mu + k)), each of order k
                const double shift = d * (k / m.mu) / (y + k);
                value = 2.0 * ((y > 0.0 ? y * std::log1p(shift) : 0.0) -
                               k / (m.mu + k) * scaled_log_ratio(m.mu + k, d));
            }
            break;
        }
    }
    return std::max(value, 0.0);
}

struct Problem {
    const RealMatrix& x;
    std::span<const double> y;
    Values weights;
    Values offset;
};

struct State {
    Values beta;
    Values eta;
    std::vector<Mean> means;
    double deviance{};
};

// The state at `beta`, if every mean there is admissible.
[[nodiscard]] auto evaluate(const Problem& pr, const GlmSpec& spec, Values beta)
    -> std::optional<State> {
    State s;
    s.beta = std::move(beta);
    const std::size_t n = pr.x.rows();
    s.eta.resize(n);
    s.means.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = pr.x.row(i);
        s.eta[i] = std::inner_product(row.begin(), row.end(), s.beta.begin(), pr.offset[i]);
        s.means[i] = inverse_link(spec.link, s.eta[i]);
        if (pr.weights[i] == 0.0) {
            continue;
        }
        if (!std::isfinite(s.eta[i]) || !valid_mean(spec.family, s.means[i])) {
            return std::nullopt;
        }
        s.deviance += pr.weights[i] * unit_deviance(spec, pr.y[i], s.means[i]);
    }
    if (!std::isfinite(s.deviance)) {
        return std::nullopt;
    }
    return s;
}

// The weighted least squares problem of one scoring step from `s`: solve for the change of beta.
[[nodiscard]] auto scoring_step(const Problem& pr, const GlmSpec& spec, const State& s)
    -> Result<LeastSquaresFit> {
    const std::size_t n = pr.x.rows();
    RealMatrix a(n, pr.x.cols());
    Values z(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const Mean& m = s.means[i];
        const double v = variance(spec, m);
        // An observation whose variance underflows carries no information about the step.
        if (pr.weights[i] == 0.0 || !(v > 1e-200)) {
            continue;
        }
        const double root = std::sqrt(pr.weights[i]) / std::sqrt(v);
        const double scale = root * std::abs(m.slope);
        std::ranges::transform(pr.x.row(i), a.row(i).begin(),
                               [scale](double e) { return e * scale; });
        z[i] = root * residual(spec.family, pr.y[i], m) * (m.slope < 0.0 ? -1.0 : 1.0);
    }
    return householder_least_squares(a, z);
}

// Newton's step for the gamma family with the log link, whose second derivative y / mu is
// positive. Scoring takes 1 for it, and crawls where the responses span many magnitudes.
[[nodiscard]] auto gamma_newton_step(const Problem& pr, const State& s) -> Result<LeastSquaresFit> {
    RealMatrix a(pr.x.rows(), pr.x.cols());
    Values z(pr.x.rows(), 0.0);
    for (std::size_t i = 0; i < z.size(); ++i) {
        const double ratio = pr.y[i] / s.means[i].mu;
        if (pr.weights[i] == 0.0 || !(ratio > 0.0)) {
            continue;
        }
        const double root = std::sqrt(pr.weights[i] * ratio);
        std::ranges::transform(pr.x.row(i), a.row(i).begin(), [root](double e) { return e * root; });
        z[i] = root - pr.weights[i] / root;
    }
    return householder_least_squares(a, z);
}

struct Solution {
    State state;
    RealMatrix unscaled;  // (X'WX)^-1 at the solution
    int iterations{};
};

[[nodiscard]] auto starting_state(const Problem& pr, const GlmSpec& spec) -> std::optional<State> {
    double total = 0.0;
    double weight = 0.0;
    for (std::size_t i = 0; i < pr.x.rows(); ++i) {
        total += pr.weights[i] * pr.y[i];
        weight += pr.weights[i];
    }
    double mean = total / weight;
    if (spec.family == GlmFamily::binomial) {
        mean = (total + 0.5) / (weight + 1.0);
    } else if (spec.family != GlmFamily::gaussian && !(mean > 0.0)) {
        mean = 0.1;
    }
    if ((spec.link == GlmLink::log || spec.link == GlmLink::inverse) && !(mean > 0.0)) {
        mean = 1.0;
    }
    // The coefficients that come closest to a constant mean: exact with an intercept.
    Values target(pr.x.rows());
    const double level = link_of(spec.link, mean);
    for (std::size_t i = 0; i < pr.x.rows(); ++i) {
        target[i] = level - pr.offset[i];
    }
    const auto ls = householder_least_squares(pr.x, target);
    if (!ls) {
        return std::nullopt;
    }
    return evaluate(pr, spec, ls->coefficients);
}

[[nodiscard]] auto scoring(const Problem& pr, const GlmSpec& spec) -> Result<Solution> {
    auto start = starting_state(pr, spec);
    const auto branch = [&]() -> Result<void> {
        const auto branch = [&]() -> Result<void> {
            if (!start) {
                // Distinguish a bad design from a start outside the link's domain.
                const auto check = householder_least_squares(pr.x, pr.y);
                return make_error<void>(check ? MathError::not_converged : check.error());
            }
            return {};
        };
        return branch();
    };
    return branch().and_then([&]() -> Result<Solution> {
        State current = std::move(*start);
        const std::size_t p = pr.x.cols();
        return try_find_first(std::views::iota(0, spec.max_iterations), [&](int before) -> Result<std::optional<Solution>> {
            const int iteration = before + 1;
            const auto step = scoring_step(pr, spec, current);
            if (!step) {
                return make_error<std::optional<Solution>>(iteration == 1 ? step.error() : MathError::not_converged);
            }
            // The step measured in standard errors.
            double size = 0.0;
            const double noise = spec.family == GlmFamily::gaussian || spec.family == GlmFamily::gamma
                                     ? std::sqrt(current.deviance / static_cast<double>(pr.x.rows()))
                                     : 1.0;
            for (std::size_t j = 0; j < p; ++j) {
                const double d = std::abs(step->coefficients[j]);
                if (d > 1e-13 * std::abs(current.beta[j])) {
                    size = std::max(size, d / (std::sqrt(step->unscaled_covariance.at(j, j)) * noise));
                }
            }
            const auto advance = [&](const Values& direction) {
                std::optional<State> moved;
                double t = 1.0;
                for (int halving = 0; halving < 60 && !moved; ++halving, t *= 0.5) {
                    Values beta = current.beta;
                    for (std::size_t j = 0; j < p; ++j) {
                        beta[j] += t * direction[j];
                    }
                    moved = evaluate(pr, spec, std::move(beta));
                    if (moved &&
                        moved->deviance > current.deviance + 1e-12 * (current.deviance + 0.1)) {
                        moved.reset();
                    }
                }
                return moved;
            };
            std::optional<State> next = advance(step->coefficients);
            if (spec.family == GlmFamily::gamma && spec.link == GlmLink::log) {
                const auto newton = gamma_newton_step(pr, current);
                auto other = newton ? advance(newton->coefficients) : std::nullopt;
                if (other && (!next || other->deviance < next->deviance)) {
                    next = std::move(other);
                }
            }
            const bool small = size <= 1e-10 || (!next && size <= 1e-6);
            if (!next && !small) {
                return make_error<std::optional<Solution>>(MathError::not_converged);
            }
            if (next) {
                current = std::move(*next);
            }
            if (small) {
                const auto last = scoring_step(pr, spec, current);
                if (!last) {
                    return make_error<std::optional<Solution>>(MathError::not_converged);
                }
                return Solution{std::move(current), last->unscaled_covariance, iteration};
            }
            return {};
        }).and_then([&](auto decided) -> Result<Solution> {
            if (decided) {
                return *std::move(decided);
            }
            return make_error<Solution>(MathError::not_converged);
        });
    });
}

// Phase 1 of the simplex method: is there z >= 0 with A z = b? `columns` holds the columns of A.
[[nodiscard]] auto feasible(const std::vector<Values>& columns, Values b) -> Result<bool> {
    const std::size_t m = b.size();
    const std::size_t n = columns.size();
    RealMatrix t(m, n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < m; ++i) {
            t.set(i, j, columns[j][i]);
        }
    }
    for (std::size_t i = 0; i < m; ++i) {
        if (b[i] < 0.0) {
            b[i] = -b[i];
            for (double& e : t.row(i)) {
                e = -e;
            }
        }
    }
    double start = 1.0;
    for (const double v : b) {
        start += v;
    }
    Values reduced(n, 0.0);  // minus the sum of the rows: the artificial variables are basic
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            reduced[j] -= t.at(i, j);
        }
    }
    std::vector<std::size_t> basis(m);
    std::iota(basis.begin(), basis.end(), n);  // indices >= n are artificial
    const std::size_t limit = 1000 + 200 * m;
    for (std::size_t pivot = 0; pivot < limit + n; ++pivot) {
        // Dantzig's rule, then Bland's, which cannot cycle.
        std::size_t enter = n;
        double best = -1e-9;
        for (std::size_t j = 0; j < n; ++j) {
            if (reduced[j] < best) {
                enter = j;
                if (pivot > limit / 2) {
                    break;
                }
                best = reduced[j];
            }
        }
        std::size_t leave = m;
        if (enter < n) {
            double ratio = std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < m; ++i) {
                const double a = t.at(i, enter);
                if (a <= 1e-11) {
                    continue;
                }
                const double r = b[i] / a;
                if (r < ratio || (r == ratio && leave < m && basis[i] < basis[leave])) {
                    ratio = r;
                    leave = i;
                }
            }
        }
        if (leave == m) {
            double rest = 0.0;
            for (std::size_t i = 0; i < m; ++i) {
                if (basis[i] >= n) {
                    rest += b[i];
                }
            }
            return rest <= 1e-8 * start;
        }
        const double a = t.at(leave, enter);
        for (double& e : t.row(leave)) {
            e /= a;
        }
        b[leave] /= a;
        for (std::size_t i = 0; i < m; ++i) {
            const double f = t.at(i, enter);
            if (i == leave || f == 0.0) {
                continue;
            }
            const auto row = t.row(i);
            const auto pivot_row = t.row(leave);
            for (std::size_t j = 0; j < n; ++j) {
                row[j] -= f * pivot_row[j];
            }
            b[i] = std::max(b[i] - f * b[leave], 0.0);
        }
        const double f = reduced[enter];
        const auto pivot_row = t.row(leave);
        for (std::size_t j = 0; j < n; ++j) {
            reduced[j] -= f * pivot_row[j];
        }
        basis[leave] = enter;
    }
    return make_error<bool>(MathError::not_converged);
}

[[nodiscard]] auto separated(const Problem& pr, GlmFamily family) -> Result<bool> {
    const std::size_t p = pr.x.cols();
    Values column_scale(p, 0.0);
    for (std::size_t i = 0; i < pr.x.rows(); ++i) {
        for (std::size_t j = 0; j < p; ++j) {
            column_scale[j] = std::max(column_scale[j], std::abs(pr.x.at(i, j)));
        }
    }
    // Stiemke: no separating direction exists iff the signed rows of X have a vanishing
    // combination with strictly positive weights (any sign for rows with an interior response).
    std::vector<Values> columns;
    Values target(p, 0.0);
    for (std::size_t i = 0; i < pr.x.rows(); ++i) {
        if (pr.weights[i] == 0.0) {
            continue;
        }
        Values row(p, 0.0);
        double norm = 0.0;
        for (std::size_t j = 0; j < p; ++j) {
            row[j] = column_scale[j] > 0.0 ? pr.x.at(i, j) / column_scale[j] : 0.0;
            norm = std::hypot(norm, row[j]);
        }
        if (norm == 0.0) {
            continue;
        }
        const double y = pr.y[i];
        const double sign = y == 0.0 ? -1.0 : 1.0;
        for (double& e : row) {
            e *= sign / norm;
        }
        const bool bounded = y == 0.0 || (family == GlmFamily::binomial && y == 1.0);
        if (bounded) {
            for (std::size_t j = 0; j < p; ++j) {
                target[j] -= row[j];
            }
            columns.push_back(std::move(row));
        } else {
            Values negated = row;
            for (double& e : negated) {
                e = -e;
            }
            columns.push_back(std::move(row));
            columns.push_back(std::move(negated));
        }
    }
    return feasible(columns, std::move(target)).and_then([&](const auto& overlap) -> Result<bool> { return !overlap; });
}

// The log probability of s successes in n trials (both real), with s - n mu = d.
[[nodiscard]] auto log_binomial(double s, double n, const Mean& m, double d) -> double {
    const double rest = n - s;
    if (s == 0.0 || rest == 0.0) {
        return s == 0.0 ? n * std::log(m.complement) : n * std::log(m.mu);
    }
    return log_gamma_correction(n) - log_gamma_correction(s) - log_gamma_correction(rest) -
           deviance_term(s, n * m.mu, d) - deviance_term(rest, n * m.complement, -d) +
           0.5 * (std::log(n / rest) - std::log(s) - std::log(2.0 * std::numbers::pi));
}

// The probabilities are taken from Stirling's formula and the deviance (C. Loader, 2000): the
// logarithms of the gamma functions of large arguments would cancel.
[[nodiscard]] auto log_likelihood(const Problem& pr, const GlmSpec& spec, const State& s,
                                  double dispersion, double count) -> double {
    const double log_two_pi = std::log(2.0 * std::numbers::pi);
    double sum = 0.0;
    for (std::size_t i = 0; i < pr.x.rows(); ++i) {
        const double w = pr.weights[i];
        if (w == 0.0) {
            continue;
        }
        const double y = pr.y[i];
        const Mean& m = s.means[i];
        const double d = residual(spec.family, y, m);
        switch (spec.family) {
            case GlmFamily::gaussian: sum += 0.5 * std::log(w); break;
            case GlmFamily::binomial: sum += log_binomial(w * y, w, m, w * d); break;
            case GlmFamily::poisson:
                sum += w * (y > 0.0 ? -deviance_term(y, m.mu, d) - log_gamma_correction(y) -
                                          0.5 * (log_two_pi + std::log(y))
                                    : -m.mu);
                break;
            case GlmFamily::gamma: {
                const double a = w / dispersion;
                sum += -0.5 * a * unit_deviance(spec, y, m) + 0.5 * (std::log(a) - log_two_pi) -
                       log_gamma_correction(a) - std::log(y);
                break;
            }
            case GlmFamily::negative_binomial: {
                const double k = spec.shape;
                if (y == 0.0) {
                    sum -= w * k * std::log1p(m.mu / k);
                    break;
                }
                // k / (k + y) times the probability of y in k + y trials
                const Mean share{m.mu / (m.mu + k), k / (m.mu + k), 0.0};
                sum += w * (log_binomial(y, y + k, share, k * d / (m.mu + k)) - std::log1p(y / k));
                break;
            }
        }
    }
    if (spec.family == GlmFamily::gaussian) {
        sum -= 0.5 * count * (log_two_pi + std::log(s.deviance / count) + 1.0);
    }
    return sum;
}

[[nodiscard]] auto finite_values(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double e) { return std::isfinite(e); });
}

[[nodiscard]] auto counts_family(GlmFamily family) -> bool {
    return family == GlmFamily::binomial || family == GlmFamily::poisson ||
           family == GlmFamily::negative_binomial;
}

}  // namespace

auto glm_separated(const RealMatrix& x, std::span<const double> y, GlmFamily family)
    -> Result<bool> {
    if (x.cols() == 0 || y.size() != x.rows() || !x.finite() || !counts_family(family) ||
        !std::ranges::all_of(y, [family](double v) { return in_support(family, v); }) ||
        !householder_least_squares(x, y)) {
        return make_error<bool>(MathError::domain_error);
    }
    return separated(Problem{x, y, Values(y.size(), 1.0), Values(y.size(), 0.0)}, family);
}

auto fit_glm(const RealMatrix& x, std::span<const double> y, const GlmSpec& spec)
    -> Result<GlmFit> {
    const std::size_t n = x.rows();
    const std::size_t p = x.cols();
    const auto bad = [] { return make_error<GlmFit>(MathError::domain_error); };
    if (p == 0 || y.size() != n || !x.finite() || !allowed(spec.family, spec.link) ||
        spec.max_iterations < 1 || spec.max_iterations > 100'000 || (!spec.weights.empty() && spec.weights.size() != n) ||
        (!spec.offset.empty() && spec.offset.size() != n) || !finite_values(spec.offset) ||
        !finite_values(spec.weights) ||
        std::ranges::any_of(spec.weights, [](double w) { return w < 0.0; }) ||
        (spec.family == GlmFamily::negative_binomial &&
         !(spec.shape > 0.0 && std::isfinite(spec.shape))) ||
        !std::ranges::all_of(y, [&](double v) { return in_support(spec.family, v); })) {
        return bad();
    }
    const Problem pr{x, y, spec.weights.empty() ? Values(n, 1.0) : spec.weights,
                     spec.offset.empty() ? Values(n, 0.0) : spec.offset};
    const auto count = static_cast<std::size_t>(
        std::ranges::count_if(pr.weights, [](double w) { return w > 0.0; }));
    const bool estimated_dispersion = !counts_family(spec.family);
    if (count < p || (estimated_dispersion && count == p)) {
        return bad();
    }
    // The design must have full column rank on the observations that count.
    RealMatrix used(n, p);
    for (std::size_t i = 0; i < n; ++i) {
        if (pr.weights[i] > 0.0) {
            std::ranges::copy(x.row(i), used.row(i).begin());
        }
    }
    return householder_least_squares(used, Values(n, 0.0)).and_then([&](const auto&) -> Result<GlmFit> {
        // An identity link keeps the mean from reaching the boundary at infinity.
        return ((counts_family(spec.family) && spec.link != GlmLink::identity) ? separated(pr, spec.family).and_then([&](const auto& check) -> Result<void> {
                if (check) {
                    return make_error<void>(MathError::undefined_value);
                }
                return {};
            }) : Result<void>{}).and_then([&] { return scoring(pr, spec); }).and_then([&](const auto& solved) -> Result<GlmFit> {
            const State& s = solved.state;

            GlmFit fit;
            fit.coefficients = s.beta;
            fit.linear_predictor = s.eta;
            fit.deviance = s.deviance;
            fit.iterations = solved.iterations;
            fit.df_residual = count - p;
            double total = 0.0;
            double weight = 0.0;
            double square = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                const double w = pr.weights[i];
                const Mean& m = s.means[i];
                const double r = residual(spec.family, y[i], m);
                const double v = variance(spec, m);
                fit.fitted.push_back(m.mu);
                fit.response_residuals.push_back(r);
                fit.pearson_residuals.push_back(
                    w > 0.0 && r != 0.0 ? std::sqrt(w) / std::sqrt(v) * r : 0.0);
                const double d = w > 0.0 ? std::sqrt(w * unit_deviance(spec, y[i], m)) : 0.0;
                fit.deviance_residuals.push_back(r < 0.0 ? -d : d);
                fit.pearson_chi_square += fit.pearson_residuals.back() * fit.pearson_residuals.back();
                total += w * y[i];
                weight += w;
                square += w * y[i] * y[i];
                double h = 0.0;
                if (w > 0.0 && v > 1e-200) {
                    for (std::size_t a = 0; a < p; ++a) {
                        const auto row = solved.unscaled.row(a);
                        h += x.at(i, a) *
                             std::inner_product(row.begin(), row.end(), x.row(i).begin(), 0.0);
                    }
                    h *= w * m.slope * m.slope / v;
                }
                fit.leverage.push_back(h);
            }
            if (estimated_dispersion && !(s.deviance > 1e-26 * square)) {
                return make_error<GlmFit>(MathError::undefined_value);
            }
            fit.dispersion = estimated_dispersion
                                 ? fit.pearson_chi_square / static_cast<double>(fit.df_residual)
                                 : 1.0;
            fit.covariance = RealMatrix(p, p);
            for (std::size_t a = 0; a < p; ++a) {
                for (std::size_t b = 0; b < p; ++b) {
                    fit.covariance.set(a, b, fit.dispersion * solved.unscaled.at(a, b));
                }
                fit.standard_errors.push_back(std::sqrt(fit.covariance.at(a, a)));
            }

            // The intercept-only model: without an offset its mean is the weighted mean of the response.
            const auto branch = [&]() -> Result<void> {
                if (spec.offset.empty()) {
                    const double mean = total / weight;
                    const Mean m{mean, 1.0 - mean, 0.0};
                    for (std::size_t i = 0; i < n; ++i) {
                        if (pr.weights[i] > 0.0) {
                            fit.null_deviance += pr.weights[i] * unit_deviance(spec, y[i], m);
                        }
                    }
                } else {
                    RealMatrix ones(n, 1);
                    for (std::size_t i = 0; i < n; ++i) {
                        ones.set(i, 0, 1.0);
                    }
                    const Problem null_problem{ones, y, pr.weights, pr.offset};
                    return scoring(null_problem, spec).transform([&](const auto& null_fit) { fit.null_deviance = null_fit.state.deviance; });
                }
                return {};
            };
            return branch().and_then([&]() -> Result<GlmFit> {

                const double observations = static_cast<double>(count);
                fit.log_likelihood = log_likelihood(pr, spec, s, fit.dispersion, observations);
                const double parameters = static_cast<double>(p);
                fit.aic = -2.0 * fit.log_likelihood + 2.0 * parameters;
                fit.bic = -2.0 * fit.log_likelihood + parameters * std::log(observations);
                if (!std::isfinite(fit.log_likelihood) || !std::isfinite(fit.null_deviance) ||
                    !std::isfinite(fit.pearson_chi_square) || !finite_values(fit.standard_errors) ||
                    !finite_values(fit.fitted) || !finite_values(fit.pearson_residuals) ||
                    !finite_values(fit.deviance_residuals) || !finite_values(fit.leverage) ||
                    !fit.covariance.finite()) {
                    return make_error<GlmFit>(MathError::overflow);
                }
                return std::move(fit);
            });
        });
    });
}

auto glm_predict(const RealMatrix& x, std::span<const double> coefficients, GlmLink link)
    -> Result<std::vector<double>> {
    if (x.cols() != coefficients.size() || !x.finite() || !finite_values(coefficients)) {
        return make_error<Values>(MathError::domain_error);
    }
    Values out;
    out.reserve(x.rows());
    for (std::size_t i = 0; i < x.rows(); ++i) {
        const auto row = x.row(i);
        const double eta =
            std::inner_product(row.begin(), row.end(), coefficients.begin(), 0.0);
        const double mu = inverse_link(link, eta).mu;
        if (!std::isfinite(eta) || !std::isfinite(mu)) {
            return make_error<Values>(MathError::overflow);
        }
        out.push_back(mu);
    }
    return out;
}

}  // namespace nimblecas
