// Quadratic programs by an interior point method, and model predictive control on them.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.linear_systems;

namespace nimblecas::design {

namespace {

using namespace detail;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto column(const std::vector<double>& v) -> RealMatrix {
    return RealMatrix{.rows = v.size(), .cols = 1, .values = v};
}

auto largest(const RealMatrix& a) -> double {
    double out = 0.0;
    for (const double v : a.values) {
        out = std::max(out, std::abs(v));
    }
    return out;
}

}  // namespace

auto solve_qp(const QuadraticProgram& program) -> Result<QpSolution> {
    const std::size_t n = program.f.size();
    const std::size_t mi = program.bound.size();
    const std::size_t me = program.value.size();
    const auto h = program.h.values.empty() ? lti::zeros(n, n) : program.h;
    const auto g = mi == 0 ? lti::zeros(0, n) : program.g;
    const auto e = me == 0 ? lti::zeros(0, n) : program.e;
    if (n == 0 || !good(h, n, n) || !good(g, mi, n) || !good(e, me, n) ||
        !good(column(program.f), n, 1) || !good(column(program.bound), mi, 1) ||
        !good(column(program.value), me, 1) || !semidefinite(h) || n + me > 600 || mi > 2000) {
        return fail<QpSolution>(n + me > 600 || mi > 2000 ? MathError::not_implemented
                                                          : MathError::domain_error);
    }
    const auto f = column(program.f);
    const auto bound = column(program.bound);
    const auto value = column(program.value);
    const auto gt = tr(g);
    const auto et = tr(e);
    auto x = lti::zeros(n, 1);
    auto y = lti::zeros(me, 1);
    auto z = lti::zeros(mi, 1);
    auto s = lti::zeros(mi, 1);
    const double size = 1.0 + std::max({largest(h), largest(f), largest(g), largest(bound),
                                        largest(e), largest(value)});
    for (std::size_t i = 0; i < mi; ++i) {
        s.ref(i, 0) = std::max(1.0, std::abs(bound.values[i]));
        z.ref(i, 0) = 1.0;
    }
    for (int it = 0; it < 100; ++it) {
        const auto dual = ms(ms(ms(mm(h, x), f, 1.0), mm(gt, z), 1.0), mm(et, y), 1.0);
        const auto slack = ms(ms(mm(g, x), s, 1.0), bound, -1.0);
        const auto equal = ms(mm(e, x), value, -1.0);
        double gap = 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            gap += s.values[i] * z.values[i] / static_cast<double>(mi);
        }
        const double scale = size * (1.0 + largest(x) + largest(y) + largest(z));
        const double residual =
            std::max({largest(dual), largest(slack), largest(equal), gap}) / scale;
        if (residual <= 1e-11 || (it > 40 && residual <= 1e-8)) {
            break;
        }
        // (h + g' (z/s) g) dx + e' dy = -dual - g' (z/s slack - target/s)
        auto k = lti::zeros(n + me, n + me);
        auto weighted = g;
        for (std::size_t i = 0; i < mi; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                weighted.ref(i, j) *= z.values[i] / s.values[i];
            }
        }
        put(k, 0, 0, ms(h, mm(gt, weighted), 1.0));
        for (std::size_t i = 0; i < n; ++i) {
            k.ref(i, i) += 1e-13 * size;
        }
        put(k, 0, n, et);
        put(k, n, 0, e);
        for (std::size_t i = n; i < n + me; ++i) {
            k.ref(i, i) = -1e-13 * size;
        }
        // target: the wanted change of s z, so that z ds + s dz = target.
        const auto direction = [&](const RealMatrix& target)
            -> std::optional<std::array<RealMatrix, 4>> {
            auto carry = lti::zeros(mi, 1);
            for (std::size_t i = 0; i < mi; ++i) {
                carry.ref(i, 0) =
                    (target.values[i] + z.values[i] * slack.values[i]) / s.values[i];
            }
            auto rhs = lti::zeros(n + me, 1);
            put(rhs, 0, 0, scaled(ms(dual, mm(gt, carry), 1.0), -1.0));
            put(rhs, n, 0, scaled(equal, -1.0));
            const auto step = lti::solve(k, rhs);
            if (!step) {
                return std::nullopt;
            }
            const auto dx = part(*step, 0, 0, n, 1);
            const auto dy = part(*step, n, 0, me, 1);
            const auto ds = scaled(ms(slack, mm(g, dx), 1.0), -1.0);
            auto dz = lti::zeros(mi, 1);
            for (std::size_t i = 0; i < mi; ++i) {
                dz.ref(i, 0) = (target.values[i] - z.values[i] * ds.values[i]) / s.values[i];
            }
            return std::array<RealMatrix, 4>{dx, dy, ds, dz};
        };
        const auto reach = [&](const RealMatrix& v, const RealMatrix& dv) {
            double alpha = 1.0;
            for (std::size_t i = 0; i < mi; ++i) {
                if (dv.values[i] < 0.0) {
                    alpha = std::min(alpha, -v.values[i] / dv.values[i]);
                }
            }
            return alpha;
        };
        auto target = lti::zeros(mi, 1);
        for (std::size_t i = 0; i < mi; ++i) {
            target.ref(i, 0) = -s.values[i] * z.values[i];
        }
        const auto predictor = direction(target);
        if (!predictor) {
            break;
        }
        const auto& [px, py, ps, pz] = *predictor;
        const double step = std::min(reach(s, ps), reach(z, pz));
        double predicted = 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            predicted += (s.values[i] + step * ps.values[i]) * (z.values[i] + step * pz.values[i]) /
                         static_cast<double>(mi);
        }
        const double sigma = gap > 0.0 ? std::pow(predicted / gap, 3) : 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            target.ref(i, 0) += sigma * gap - ps.values[i] * pz.values[i];
        }
        const auto corrected = direction(target);
        if (!corrected) {
            break;
        }
        const auto& [dx, dy, ds, dz] = *corrected;
        const double alpha = std::min(1.0, 0.99 * std::min(reach(s, ds), reach(z, dz)));
        x = ms(x, dx, alpha);
        y = ms(y, dy, alpha);
        s = ms(s, ds, alpha);
        z = ms(z, dz, alpha);
        if (!std::isfinite(largest(x)) || !std::isfinite(largest(z))) {
            break;
        }
    }
    // The answer is accepted on the optimality conditions, not on how it was reached.
    const auto gx = mm(g, x);
    const auto dual = ms(ms(ms(mm(h, x), f, 1.0), mm(gt, z), 1.0), mm(et, y), 1.0);
    const double magnitude = size * (1.0 + largest(x));
    double wrong = largest(dual) / (size * (1.0 + largest(x) + largest(y) + largest(z)));
    wrong = std::max(wrong, largest(ms(mm(e, x), value, -1.0)) / magnitude);
    for (std::size_t i = 0; i < mi; ++i) {
        const double room = bound.values[i] - gx.values[i];
        wrong = std::max(wrong, -room / magnitude);
        // The product and not the smaller of the two: a constraint that is active with a zero
        // multiplier has both near the square root of the gap.
        wrong = std::max(wrong,
                         z.values[i] * std::max(room, 0.0) / (magnitude * (1.0 + largest(z))));
    }
    if (!(wrong <= 1e-7)) {
        return fail<QpSolution>(MathError::not_converged);
    }
    QpSolution out{.x = x.values,
                   .inequality_multipliers = z.values,
                   .equality_multipliers = y.values,
                   .kkt_residual = wrong};
    out.objective = 0.5 * mm(tr(x), mm(h, x)).values.front() + mm(tr(f), x).values.front();
    return out;
}

auto mpc(const MpcProblem& problem, std::span<const double> x,
         std::span<const double> previous_input) -> Result<MpcStep> {
    const auto& model = problem.model;
    if (!lti::validate(model) || !(model.dt > 0.0)) {
        return fail<MpcStep>();
    }
    const std::size_t n = model.a.rows;
    const std::size_t m = model.b.cols;
    const std::size_t horizon = problem.horizon;
    if (n == 0 || m == 0 || x.size() != n || horizon == 0 || horizon > 200 || horizon * m > 500 ||
        !good(problem.q, n, n) || !good(problem.r, m, m) || !semidefinite(problem.q) ||
        !definite(problem.r) || !(previous_input.empty() || previous_input.size() == m)) {
        return fail<MpcStep>();
    }
    const auto fits = [](const Limits& l, std::size_t k) {
        const auto ok = [k](const std::vector<double>& v) {
            return v.empty() || (v.size() == k && std::ranges::none_of(v, [](double d) {
                                     return std::isnan(d);
                                 }));
        };
        return ok(l.lower) && ok(l.upper);
    };
    if (!fits(problem.input, m) || !fits(problem.state, n) || !fits(problem.input_rate, m)) {
        return fail<MpcStep>();
    }
    auto terminal = problem.terminal;
    if (terminal.values.empty()) {
        const auto end = dare(model.a, model.b, problem.q, problem.r);
        if (!end) {
            return fail<MpcStep>(end.error());
        }
        terminal = end->x;
    }
    if (!good(terminal, n, n) || !semidefinite(terminal)) {
        return fail<MpcStep>();
    }
    const auto x0 = column({x.begin(), x.end()});
    if (!good(x0, n, 1)) {
        return fail<MpcStep>();
    }
    const std::size_t nu = horizon * m;
    // x_k = free_k + gamma_k u
    auto free = lti::zeros((horizon + 1) * n, 1);
    auto gamma = lti::zeros((horizon + 1) * n, nu);
    put(free, 0, 0, x0);
    for (std::size_t k = 0; k < horizon; ++k) {
        put(free, (k + 1) * n, 0, mm(model.a, part(free, k * n, 0, n, 1)));
        auto next = mm(model.a, part(gamma, k * n, 0, n, nu));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                next.ref(i, k * m + j) += model.b.at(i, j);
            }
        }
        put(gamma, (k + 1) * n, 0, next);
    }
    auto qbar = lti::zeros((horizon + 1) * n, (horizon + 1) * n);
    auto rbar = lti::zeros(nu, nu);
    for (std::size_t k = 0; k < horizon; ++k) {
        put(qbar, k * n, k * n, problem.q);
        put(rbar, k * m, k * m, problem.r);
    }
    put(qbar, horizon * n, horizon * n, terminal);
    const auto weighted = mm(tr(gamma), qbar);
    QuadraticProgram qp{.h = symmetric(scaled(ms(mm(weighted, gamma), rbar, 1.0), 2.0)),
                        .f = scaled(mm(weighted, free), 2.0).values,
                        .g = {},
                        .bound = {},
                        .e = {},
                        .value = {}};
    std::vector<double> rows;
    // sign * (row of u) <= limit
    const auto add = [&](const std::vector<double>& row, double sign, double limit) {
        if (std::isfinite(limit)) {
            std::ranges::transform(row, std::back_inserter(rows),
                                   [sign](double v) { return sign * v; });
            qp.bound.push_back(limit);
            return true;
        }
        return limit > 0.0;  // an infinite limit on the loose side
    };
    bool possible = true;
    std::vector<double> row(nu, 0.0);
    for (std::size_t k = 0; k < horizon; ++k) {
        for (std::size_t j = 0; j < m; ++j) {
            std::ranges::fill(row, 0.0);
            row.at(k * m + j) = 1.0;
            if (!problem.input.upper.empty()) {
                possible &= add(row, 1.0, problem.input.upper[j]);
            }
            if (!problem.input.lower.empty()) {
                possible &= add(row, -1.0, -problem.input.lower[j]);
            }
            double before = 0.0;
            if (k > 0) {
                row.at((k - 1) * m + j) = -1.0;
            } else if (!previous_input.empty()) {
                before = previous_input[j];
            }
            if (!problem.input_rate.upper.empty()) {
                possible &= add(row, 1.0, problem.input_rate.upper[j] + before);
            }
            if (!problem.input_rate.lower.empty()) {
                possible &= add(row, -1.0, -(problem.input_rate.lower[j] + before));
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t at = (k + 1) * n + i;
            for (std::size_t j = 0; j < nu; ++j) {
                row.at(j) = gamma.at(at, j);
            }
            if (!problem.state.upper.empty()) {
                possible &= add(row, 1.0, problem.state.upper[i] - free.at(at, 0));
            }
            if (!problem.state.lower.empty()) {
                possible &= add(row, -1.0, free.at(at, 0) - problem.state.lower[i]);
            }
        }
    }
    if (!possible) {
        return fail<MpcStep>();
    }
    qp.g = RealMatrix{.rows = qp.bound.size(), .cols = nu, .values = std::move(rows)};
    const auto solution = solve_qp(qp);
    if (!solution) {
        return fail<MpcStep>(solution.error());
    }
    const auto u = column(solution->x);
    const auto states = ms(free, mm(gamma, u), 1.0);
    MpcStep out{.input = {}, .inputs = {}, .states = {}};
    out.input.assign(solution->x.begin(), solution->x.begin() + static_cast<std::ptrdiff_t>(m));
    out.inputs = RealMatrix{.rows = horizon, .cols = m, .values = solution->x};
    out.states = RealMatrix{.rows = horizon + 1, .cols = n, .values = states.values};
    out.cost = mm(tr(states), mm(qbar, states)).values.front() +
               mm(tr(u), mm(rbar, u)).values.front();
    return out;
}

}  // namespace nimblecas::design
