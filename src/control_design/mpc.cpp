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
    return RealMatrix(v.size(), 1, v);
}

auto largest(const RealMatrix& a) -> double {
    double out = 0.0;
    for (const double v : a.entries()) {
        out = std::max(out, std::abs(v));
    }
    return out;
}

}  // namespace

namespace {

// The program in its own units: minimize x'hx/2 + f'x, g x <= bound, e x = value.
struct Scaled {
    RealMatrix h, f, g, bound, e, value;
};
struct Point {
    RealMatrix x, y, z;
};

// What the optimality conditions of p miss at a point, each row and component against the size
// of its own terms, so that the answer does not depend on the units.
auto misses(const Scaled& p, const Point& at) -> double {
    const std::size_t n = p.f.rows();
    double top = 0.0;  // the largest term of the gradient
    std::vector<double> terms;
    for (std::size_t j = 0; j < n; ++j) {
        double t = std::abs(p.f.entries()[j]);
        for (std::size_t k = 0; k < n; ++k) {
            t += std::abs(p.h.at(j, k) * at.x.entries()[k]);
        }
        for (std::size_t i = 0; i < p.g.rows(); ++i) {
            t += std::abs(p.g.at(i, j) * at.z.entries()[i]);
        }
        for (std::size_t i = 0; i < p.e.rows(); ++i) {
            t += std::abs(p.e.at(i, j) * at.y.entries()[i]);
        }
        terms.push_back(t);
        top = std::max(top, t);
    }
    const auto dual =
        ms(ms(ms(mm(p.h, at.x), p.f, 1.0), mm(tr(p.g), at.z), 1.0), mm(tr(p.e), at.y), 1.0);
    double wrong = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double against = terms.at(j) + 1e-4 * top;
        if (std::abs(dual.entries()[j]) > 0.0) {
            wrong = std::max(wrong, std::abs(dual.entries()[j]) / against);
        }
    }
    const double reach = largest(at.x);
    const auto row = [&](const RealMatrix& a, std::size_t i, double limit) {
        double value = -limit;
        double size = std::abs(limit) + 1e-4 * reach;
        for (std::size_t j = 0; j < n; ++j) {
            value += a.at(i, j) * at.x.entries()[j];
            size += std::abs(a.at(i, j) * at.x.entries()[j]);
        }
        return std::pair{value, size};
    };
    const double worth = std::max(std::abs(mm(tr(p.f), at.x).entries().front()),
                                  std::abs(mm(tr(at.x), mm(p.h, at.x)).entries().front()));
    for (std::size_t i = 0; i < p.g.rows(); ++i) {
        const auto [value, size] = row(p.g, i, p.bound.entries()[i]);
        const double z = at.z.entries()[i];
        if (value > 0.0) {
            wrong = std::max(wrong, value / size);
        }
        // The product and not the smaller of the two: a constraint that is active with a zero
        // multiplier has both near the square root of the gap.
        const double product = std::abs(z) * std::max(-value, 0.0);
        if (product > 0.0) {
            wrong = std::max(wrong, product / (worth + 1e-4 * largest(at.z) * size));
        }
        if (z < 0.0) {
            wrong = std::max(wrong, -z / (largest(at.z) + 1e-4 * top));
        }
    }
    for (std::size_t i = 0; i < p.e.rows(); ++i) {
        const auto [value, size] = row(p.e, i, p.value.entries()[i]);
        if (std::abs(value) > 0.0) {
            wrong = std::max(wrong, std::abs(value) / size);
        }
    }
    return std::isfinite(wrong) ? wrong : std::numeric_limits<double>::infinity();
}

// Primal-dual interior point with Mehrotra's correction, for data of size about one. That correction can be so
// large that the steps go round in circles; a step that hardly closes the gap is replaced by a centred one without
// it. Ends when the optimality conditions hold to rounding, or when 30 steps have brought nothing better. Gives the
// last point and the best one: where the solution is 0, the conditions have nothing to be relative to, and the last is better.
auto interior(const Scaled& p) -> std::array<Point, 2> {
    const auto& [h, f, g, bound, e, value] = p;
    const std::size_t n = f.rows();
    const std::size_t mi = bound.rows();
    const std::size_t me = value.rows();
    const auto gt = tr(g);
    const auto et = tr(e);
    auto x = lti::zeros(n, 1);
    auto y = lti::zeros(me, 1);
    auto z = lti::zeros(mi, 1);
    auto s = lti::zeros(mi, 1);
    const double size = 1.0 + std::max({largest(h), largest(f), largest(g), largest(bound),
                                        largest(e), largest(value)});
    for (std::size_t i = 0; i < mi; ++i) {
        s(i, 0) = std::max(1.0, std::abs(bound.entries()[i]));
        z(i, 0) = 1.0;
    }
    Point best{.x = x, .y = y, .z = z};
    double least = std::numeric_limits<double>::infinity();
    int since = 0;
    for (int it = 0; it < 300 && since <= 30; ++it, ++since) {
        if (const double wrong = misses(p, {.x = x, .y = y, .z = z}); wrong < least) {
            least = wrong;
            best = {.x = x, .y = y, .z = z};
            since = 0;
        }
        if (least <= 1e-13) {
            break;
        }
        const auto dual = ms(ms(ms(mm(h, x), f, 1.0), mm(gt, z), 1.0), mm(et, y), 1.0);
        const auto slack = ms(ms(mm(g, x), s, 1.0), bound, -1.0);
        const auto equal = ms(mm(e, x), value, -1.0);
        double gap = 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            gap += s.entries()[i] * z.entries()[i] / static_cast<double>(mi);
        }
        const double scale = size * (1.0 + largest(x) + largest(y) + largest(z));
        if (std::max({largest(dual), largest(slack), largest(equal), gap}) <= 1e-13 * scale && least <= 1e-9) {
            break;
        }
        // (h + g' (z/s) g) dx + e' dy = -dual - g' (z/s slack - target/s)
        auto k = lti::zeros(n + me, n + me);
        auto weighted = g;
        for (std::size_t i = 0; i < mi; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                weighted(i, j) *= z.entries()[i] / s.entries()[i];
            }
        }
        put(k, 0, 0, ms(h, mm(gt, weighted), 1.0));
        for (std::size_t i = 0; i < n; ++i) {
            k(i, i) += 1e-13 * size;
        }
        put(k, 0, n, et);
        put(k, n, 0, e);
        for (std::size_t i = n; i < n + me; ++i) {
            k(i, i) = -1e-13 * size;
        }
        // target: the wanted change of s z, so that z ds + s dz = target.
        const auto direction = [&](const RealMatrix& target)
            -> std::optional<std::array<RealMatrix, 4>> {
            auto carry = lti::zeros(mi, 1);
            for (std::size_t i = 0; i < mi; ++i) {
                carry(i, 0) =
                    (target.entries()[i] + z.entries()[i] * slack.entries()[i]) / s.entries()[i];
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
                dz(i, 0) = (target.entries()[i] - z.entries()[i] * ds.entries()[i]) / s.entries()[i];
            }
            return std::array<RealMatrix, 4>{dx, dy, ds, dz};
        };
        const auto reach = [&](const RealMatrix& v, const RealMatrix& dv) {
            double alpha = 1.0;
            for (std::size_t i = 0; i < mi; ++i) {
                if (dv.entries()[i] < 0.0) {
                    alpha = std::min(alpha, -v.entries()[i] / dv.entries()[i]);
                }
            }
            return alpha;
        };
        auto target = lti::zeros(mi, 1);
        for (std::size_t i = 0; i < mi; ++i) {
            target(i, 0) = -s.entries()[i] * z.entries()[i];
        }
        const auto predictor = direction(target);
        if (!predictor) {
            break;
        }
        const auto& [px, py, ps, pz] = *predictor;
        const double step = std::min(reach(s, ps), reach(z, pz));
        double predicted = 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            predicted += (s.entries()[i] + step * ps.entries()[i]) * (z.entries()[i] + step * pz.entries()[i]) /
                         static_cast<double>(mi);
        }
        const double sigma = gap > 0.0 ? std::pow(predicted / gap, 3) : 0.0;
        for (std::size_t i = 0; i < mi; ++i) {
            target(i, 0) += sigma * gap - ps.entries()[i] * pz.entries()[i];
        }
        struct Step {
            std::array<RealMatrix, 4> to;
            double alpha;
            double gap;  // after it
        };
        const auto stepped = [&](const RealMatrix& wanted) {
            return direction(wanted).transform([&](std::array<RealMatrix, 4> to) {
                const auto& [dx, dy, ds, dz] = to;
                const double alpha = std::min(1.0, 0.99 * std::min(reach(s, ds), reach(z, dz)));
                double left = 0.0;
                for (std::size_t i = 0; i < mi; ++i) {
                    left += (s.at(i, 0) + alpha * ds.at(i, 0)) * (z.at(i, 0) + alpha * dz.at(i, 0)) / static_cast<double>(mi);
                }
                return Step{.to = std::move(to), .alpha = alpha, .gap = left};
            });
        };
        auto chosen = stepped(target);
        for (const double centre : {0.1, 0.5}) {
            if (mi == 0 || (chosen && (chosen->gap <= 0.5 * gap || (centre > 0.1 && chosen->alpha >= 0.5)))) {
                break;
            }
            for (std::size_t i = 0; i < mi; ++i) {
                target(i, 0) = centre * gap - s.at(i, 0) * z.at(i, 0);
            }
            auto other = stepped(target);
            if (other && (!chosen || other->gap < chosen->gap || other->alpha > std::max(chosen->alpha, 0.5))) {
                chosen = std::move(other);
            }
        }
        if (!chosen) {
            break;
        }
        const auto& [to, alpha, left] = *chosen;
        const auto& [dx, dy, ds, dz] = to;
        x = ms(x, dx, alpha);
        y = ms(y, dy, alpha);
        s = ms(s, ds, alpha);
        z = ms(z, dz, alpha);
        if (!std::isfinite(largest(x)) || !std::isfinite(largest(z))) {
            break;
        }
    }
    return {Point{.x = std::move(x), .y = std::move(y), .z = std::move(z)}, std::move(best)};
}

// The point at which the constraints named hold with equality and the gradient vanishes, if the
// equations have a solution: regularized and refined, so that constraints that repeat one
// another do no harm.
auto on_the_active(const Scaled& p, const std::vector<std::size_t>& active)
    -> std::optional<Point> {
    const std::size_t n = p.f.rows();
    const std::size_t rows = active.size() + p.e.rows();
    auto a = lti::zeros(rows, n);
    auto b = lti::zeros(rows, 1);
    std::size_t r = 0;
    for (const std::size_t i : active) {
        for (std::size_t j = 0; j < n; ++j) {
            a(r, j) = p.g.at(i, j);
        }
        b(r++, 0) = p.bound.entries()[i];
    }
    for (std::size_t i = 0; i < p.e.rows(); ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            a(r, j) = p.e.at(i, j);
        }
        b(r++, 0) = p.value.entries()[i];
    }
    auto k = lti::zeros(n + rows, n + rows);
    put(k, 0, 0, p.h);
    put(k, 0, n, tr(a));
    put(k, n, 0, a);
    auto loose = k;
    for (std::size_t i = 0; i < n + rows; ++i) {
        loose(i, i) += i < n ? 1e-9 : -1e-9;
    }
    auto rhs = lti::zeros(n + rows, 1);
    put(rhs, 0, 0, scaled(p.f, -1.0));
    put(rhs, n, 0, b);
    auto found = lti::zeros(n + rows, 1);
    for (int pass = 0; pass < 4; ++pass) {
        const auto step = lti::solve(loose, ms(rhs, mm(k, found), -1.0));
        if (!step) {
            return std::nullopt;
        }
        found = ms(found, *step, 1.0);
    }
    Point out{.x = part(found, 0, 0, n, 1),
              .y = lti::zeros(p.e.rows(), 1),
              .z = lti::zeros(p.g.rows(), 1)};
    r = n;
    for (const std::size_t i : active) {
        out.z(i, 0) = found.entries()[r++];
    }
    for (std::size_t i = 0; i < p.e.rows(); ++i) {
        out.y(i, 0) = found.entries()[r++];
    }
    return out;
}

// Units for the variables, the constraints and the cost in which the data are of size one: the
// variables by the diagonal of h where it is not zero, else together with the rows (Ruiz).
struct Units {
    std::vector<double> variable, inequality, equality;
    double cost = 1.0;
};

auto units_of(const Scaled& p) -> Units {
    const std::size_t n = p.f.rows();
    Units u{.variable = std::vector<double>(n, 1.0),
            .inequality = std::vector<double>(p.g.rows(), 1.0),
            .equality = std::vector<double>(p.e.rows(), 1.0)};
    for (std::size_t j = 0; j < n; ++j) {
        if (p.h.at(j, j) > 0.0) {
            u.variable.at(j) = 1.0 / std::sqrt(p.h.at(j, j));
        }
    }
    const auto rows = [&](const RealMatrix& a, std::vector<double>& unit) {
        for (std::size_t i = 0; i < a.rows(); ++i) {
            double most = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                most = std::max(most, std::abs(a.at(i, j) * u.variable.at(j)));
            }
            unit.at(i) = most > 0.0 ? 1.0 / most : 1.0;
        }
    };
    for (int pass = 0; pass < 20; ++pass) {
        rows(p.g, u.inequality);
        rows(p.e, u.equality);
        for (std::size_t j = 0; j < n; ++j) {
            if (p.h.at(j, j) > 0.0) {
                continue;
            }
            double most = 0.0;
            for (std::size_t i = 0; i < p.g.rows(); ++i) {
                most = std::max(most,
                                std::abs(u.inequality.at(i) * p.g.at(i, j) * u.variable.at(j)));
            }
            for (std::size_t i = 0; i < p.e.rows(); ++i) {
                most = std::max(most,
                                std::abs(u.equality.at(i) * p.e.at(i, j) * u.variable.at(j)));
            }
            if (most > 0.0) {
                u.variable.at(j) /= std::sqrt(most);
            }
        }
    }
    double most = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        most = std::max(most, std::abs(p.f.entries()[j] * u.variable.at(j)));
        for (std::size_t k = 0; k < n; ++k) {
            most = std::max(most, std::abs(p.h.at(j, k) * u.variable.at(j) * u.variable.at(k)));
        }
    }
    u.cost = most > 0.0 ? 1.0 / most : 1.0;
    return u;
}

auto in_units(const Scaled& p, const Units& u) -> Scaled {
    Scaled out = p;
    const std::size_t n = p.f.rows();
    for (std::size_t j = 0; j < n; ++j) {
        out.f(j, 0) *= u.cost * u.variable.at(j);
        for (std::size_t k = 0; k < n; ++k) {
            out.h(j, k) *= u.cost * u.variable.at(j) * u.variable.at(k);
        }
    }
    for (std::size_t i = 0; i < p.g.rows(); ++i) {
        out.bound(i, 0) *= u.inequality.at(i);
        for (std::size_t j = 0; j < n; ++j) {
            out.g(i, j) *= u.inequality.at(i) * u.variable.at(j);
        }
    }
    for (std::size_t i = 0; i < p.e.rows(); ++i) {
        out.value(i, 0) *= u.equality.at(i);
        for (std::size_t j = 0; j < n; ++j) {
            out.e(i, j) *= u.equality.at(i) * u.variable.at(j);
        }
    }
    return out;
}

}  // namespace

auto solve_qp(const QuadraticProgram& program) -> Result<QpSolution> {
    const std::size_t n = program.f.size();
    const std::size_t mi = program.bound.size();
    const std::size_t me = program.value.size();
    const Scaled own{.h = program.h.entries().empty() ? lti::zeros(n, n) : program.h,
                     .f = column(program.f),
                     .g = mi == 0 ? lti::zeros(0, n) : program.g,
                     .bound = column(program.bound),
                     .e = me == 0 ? lti::zeros(0, n) : program.e,
                     .value = column(program.value)};
    if (n == 0 || !good(own.h, n, n) || !good(own.g, mi, n) || !good(own.e, me, n) ||
        !good(own.f, n, 1) || !good(own.bound, mi, 1) || !good(own.value, me, 1) ||
        n + me > 600 || mi > 2000) {
        return fail<QpSolution>(n + me > 600 || mi > 2000 ? MathError::not_implemented
                                                          : MathError::domain_error);
    }
    const Units units = units_of(own);
    const Scaled p = in_units(own, units);
    if (!semidefinite(p.h)) {
        return fail<QpSolution>(MathError::domain_error);
    }
    // The constraints that the interior point finds active, held with equality: exact where the
    // guess is right, which the conditions decide.
    Point best;
    double wrong = std::numeric_limits<double>::infinity();
    const auto better = [&](Point at) {
        if (const double miss = misses(p, at); miss < wrong) {
            wrong = miss;
            best = std::move(at);
        }
    };
    for (const Point& inside : interior(p)) {
        const auto gx = mm(p.g, inside.x);
        for (const double margin : {1.0, 1e-3, 1e3}) {
            std::vector<std::size_t> active;
            for (std::size_t i = 0; i < mi; ++i) {
                if (inside.z.entries()[i] * margin > p.bound.entries()[i] - gx.entries()[i]) {
                    active.push_back(i);
                }
            }
            if (wrong > 1e-10) {
                better(on_the_active(p, active).value_or(inside));
            }
        }
        if (wrong > 1e-10) {
            better(inside);
        }
    }
    // The answer is accepted on the optimality conditions, not on how it was reached.
    if (!(wrong <= 1e-7)) {
        return fail<QpSolution>(MathError::not_converged);
    }
    QpSolution out{.x = std::vector<double>(n),
                   .inequality_multipliers = std::vector<double>(mi),
                   .equality_multipliers = std::vector<double>(me),
                   .kkt_residual = wrong};
    for (std::size_t j = 0; j < n; ++j) {
        out.x.at(j) = best.x.entries()[j] * units.variable.at(j);
    }
    for (std::size_t i = 0; i < mi; ++i) {
        out.inequality_multipliers.at(i) =
            std::max(0.0, best.z.entries()[i] * units.inequality.at(i) / units.cost);
    }
    for (std::size_t i = 0; i < me; ++i) {
        out.equality_multipliers.at(i) = best.y.entries()[i] * units.equality.at(i) / units.cost;
    }
    const auto x = column(out.x);
    out.objective = 0.5 * mm(tr(x), mm(own.h, x)).entries().front() +
                    mm(tr(own.f), x).entries().front();
    return out;
}

auto mpc(const MpcProblem& problem, std::span<const double> x,
         std::span<const double> previous_input) -> Result<MpcStep> {
    const auto& model = problem.model;
    if (!lti::validate(model) || !(model.dt > 0.0)) {
        return fail<MpcStep>();
    }
    const std::size_t n = model.a.rows();
    const std::size_t m = model.b.cols();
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
    if (terminal.entries().empty()) {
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
                next(i, k * m + j) += model.b.at(i, j);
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
                        .f = scaled(mm(weighted, free), 2.0).column(0),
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
    qp.g = RealMatrix(qp.bound.size(), nu, std::move(rows));
    const auto solution = solve_qp(qp);
    if (!solution) {
        return fail<MpcStep>(solution.error());
    }
    const auto u = column(solution->x);
    const auto states = ms(free, mm(gamma, u), 1.0);
    MpcStep out{.input = {}, .inputs = {}, .states = {}};
    out.input.assign(solution->x.begin(), solution->x.begin() + static_cast<std::ptrdiff_t>(m));
    out.inputs = RealMatrix(horizon, m, solution->x);
    out.states = states.reshaped(horizon + 1, n);
    out.cost = mm(tr(states), mm(qbar, states)).entries().front() +
               mm(tr(u), mm(rbar, u)).entries().front();
    return out;
}

}  // namespace nimblecas::design
