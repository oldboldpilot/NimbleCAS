// Nonlinear design by Lie derivatives, backstepping and model reference adaptive control.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.odesolve;
import nimblecas.linear_systems;

namespace nimblecas::design {

namespace {

// n / d as one number. For d = 0, which no caller asks for, it stays the quotient n * d^-1.
auto fraction(std::int64_t n, std::int64_t d) -> Expr {
    auto q = Expr::rational(n, d);
    return q ? *std::move(q) : Expr::product({Expr::integer(n), Expr::power(Expr::integer(d), Expr::integer(-1))});
}

using namespace detail;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto tidy(const Expr& e) -> Result<Expr> {
    const auto wide = expand(e);
    return simplify(wide ? *wide : e);
}

auto zero(const Expr& e) -> bool { return e.is_equivalent_to(Expr::integer(0)); }

auto negative(const Expr& e) -> Expr { return Expr::integer(-1).mul(e); }

auto divide(const Expr& a, const Expr& b) -> Expr {
    return a.mul(Expr::power(b, Expr::integer(-1)));
}

// True when e can be evaluated at some sample values of the states and is nothing at all of them.
auto vanishes(const Expr& e, std::span<const std::string> states) -> bool {
    std::size_t evaluated = 0;
    for (std::size_t point = 0; point < 6; ++point) {
        std::unordered_map<std::string, double> at;
        std::size_t k = 0;
        for (const auto& name : states) {
            at.emplace(name, 0.3 + 0.17 * static_cast<double>(point) +
                                 0.29 * static_cast<double>(k++) *
                                     static_cast<double>(point % 3 + 1));
        }
        const auto v = eval_double(e, at);
        if (v) {
            if (std::abs(*v) > 1e-9) {
                return false;
            }
            ++evaluated;
        }
    }
    return evaluated > 0;
}

auto shaped(const AffineSystem& s) -> bool {
    return !s.states.empty() && s.states.size() <= 12 && s.f.size() == s.states.size() &&
           s.g.size() == s.states.size();
}

}  // namespace

auto lie_derivative(const Expr& h, std::span<const Expr> f, std::span<const std::string> states)
    -> Result<Expr> {
    if (f.size() != states.size() || states.empty()) {
        return fail<Expr>();
    }
    std::vector<Expr> terms;
    auto along = f.begin();
    for (const auto& name : states) {
        const auto d = differentiate(h, name);
        if (!d) {
            return fail<Expr>(d.error());
        }
        terms.push_back(d->mul(*along++));
    }
    return tidy(Expr::sum(std::move(terms)));
}

auto relative_degree(const AffineSystem& system) -> Result<RelativeDegree> {
    if (!shaped(system)) {
        return fail<RelativeDegree>();
    }
    RelativeDegree out{.degree = 0, .lie = {system.h}, .decoupling = Expr::integer(0)};
    for (std::size_t r = 1; r <= system.states.size(); ++r) {
        const auto input = lie_derivative(out.lie.back(), system.g, system.states);
        const auto drift = lie_derivative(out.lie.back(), system.f, system.states);
        if (!input || !drift) {
            return fail<RelativeDegree>(!input ? input.error() : drift.error());
        }
        out.lie.push_back(*drift);
        if (!zero(*input)) {
            if (vanishes(*input, system.states)) {
                return fail<RelativeDegree>(MathError::not_implemented);
            }
            out.degree = r;
            out.decoupling = *input;
            return out;
        }
    }
    return fail<RelativeDegree>();
}

auto feedback_linearization(const AffineSystem& system, const Expr& v) -> Result<Expr> {
    const auto r = relative_degree(system);
    if (!r) {
        return fail<Expr>(r.error());
    }
    return simplify(divide(v.add(negative(r->lie.back())), r->decoupling));
}

auto sliding_mode(const AffineSystem& system, std::span<const double> coefficients, double gain,
                  double width) -> Result<SlidingMode> {
    const auto r = relative_degree(system);
    if (!r) {
        return fail<SlidingMode>(r.error());
    }
    if (coefficients.size() + 1 != r->degree || !(gain > 0.0) || !(width > 0.0) ||
        !std::isfinite(gain) || !std::isfinite(width) ||
        !std::ranges::all_of(coefficients, [](double v) { return std::isfinite(v); })) {
        return fail<SlidingMode>();
    }
    std::vector<Expr> surface;
    std::vector<Expr> drift;
    auto lie = r->lie.begin();
    for (const double c : coefficients) {
        surface.push_back(Expr::real(c).mul(*lie));
        drift.push_back(Expr::real(c).mul(*std::next(lie)));
        ++lie;
    }
    surface.push_back(*lie);
    drift.push_back(r->lie.back());
    const auto s = simplify(Expr::sum(std::move(surface)));
    if (!s) {
        return fail<SlidingMode>(s.error());
    }
    const auto push = negative(
        Expr::real(gain).mul(Expr::apply("tanh", {divide(*s, Expr::real(width))})));
    const auto u =
        simplify(divide(push.add(negative(Expr::sum(std::move(drift)))), r->decoupling));
    if (!u) {
        return fail<SlidingMode>(u.error());
    }
    return SlidingMode{.surface = *s, .input = *u};
}

auto backstepping(const StrictFeedback& system, std::span<const double> gains)
    -> Result<Backstepping> {
    const std::size_t n = system.states.size();
    if (n == 0 || n > 6 || system.f.size() != n || system.g.size() != n || gains.size() != n ||
        !std::ranges::all_of(gains, [](double k) { return k > 0.0 && std::isfinite(k); })) {
        return fail<Backstepping>(n > 6 ? MathError::not_implemented : MathError::domain_error);
    }
    // f_i and g_i may use the states up to x_i only.
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const auto later = Expr::symbol(system.states.at(j));
            if (!free_of(system.f.at(i), later) || !free_of(system.g.at(i), later)) {
                return fail<Backstepping>();
            }
        }
        if (zero(system.g.at(i))) {
            return fail<Backstepping>();
        }
    }
    Backstepping out{.z = {}, .virtual_inputs = {}, .input = Expr::integer(0),
                     .lyapunov = Expr::integer(0)};
    std::vector<Expr> squares;
    for (std::size_t i = 0; i < n; ++i) {
        auto z = Expr::symbol(system.states.at(i));
        if (i > 0) {
            z = z.add(negative(out.virtual_inputs.back()));
        }
        std::vector<Expr> terms{negative(system.f.at(i)),
                                negative(Expr::real(gains[i]).mul(z))};
        if (i > 0) {
            terms.push_back(negative(system.g.at(i - 1).mul(out.z.back())));
            // the rate of the previous virtual input along the system
            for (std::size_t j = 0; j < i; ++j) {
                const auto d = differentiate(out.virtual_inputs.back(), system.states.at(j));
                if (!d) {
                    return fail<Backstepping>(d.error());
                }
                const auto rate = system.f.at(j).add(
                    system.g.at(j).mul(Expr::symbol(system.states.at(j + 1))));
                terms.push_back(d->mul(rate));
            }
        }
        const auto alpha = simplify(divide(Expr::sum(std::move(terms)), system.g.at(i)));
        if (!alpha) {
            return fail<Backstepping>(alpha.error());
        }
        squares.push_back(fraction(1, 2).mul(z.pow(Expr::integer(2))));
        out.z.push_back(std::move(z));
        out.virtual_inputs.push_back(*alpha);
    }
    out.input = out.virtual_inputs.back();
    out.lyapunov = Expr::sum(std::move(squares));
    return out;
}

auto simulate_mrac(const Mrac& design, const std::function<double(double)>& reference, double end,
                   std::size_t samples) -> Result<MracResult> {
    const std::size_t n = design.a.rows;
    const std::size_t m = design.b.cols;
    if (n == 0 || m == 0 || !good(design.a, n, n) || !good(design.b, n, m) ||
        !good(design.am, n, n) || !good(design.bm, n, 1) || !good(design.q, n, n) ||
        !definite(design.q) || !(design.state_rate > 0.0) || !(design.reference_rate > 0.0) ||
        !reference || !(end > 0.0) || !std::isfinite(end) || samples < 2 || samples > 100000) {
        return fail<MracResult>();
    }
    const auto p = lti::lyapunov(tr(design.am), design.q);
    if (!p || !definite(*p)) {
        return fail<MracResult>();  // the reference model is not stable
    }
    const auto bp = mm(tr(design.b), *p);
    // state: x, xm, kx (m by n), kr (m)
    const std::size_t size = 2 * n + m * n + m;
    const OdeRhs rhs = [&](double t, std::span<const double> y,
                           std::span<double> dy) -> Result<void> {
        const double r = reference(t);
        const auto x = y.first(n);
        const auto xm = y.subspan(n, n);
        const auto kx = y.subspan(2 * n, m * n);
        const auto kr = y.last(m);
        const auto entry = [](std::span<const double> s, std::size_t i) {
            return s.subspan(i).front();
        };
        std::vector<double> u(m, 0.0);
        for (std::size_t i = 0; i < m; ++i) {
            u[i] = entry(kr, i) * r;
            for (std::size_t j = 0; j < n; ++j) {
                u[i] += entry(kx, i * n + j) * entry(x, j);
            }
        }
        auto out = dy.begin();
        for (std::size_t i = 0; i < n; ++i) {
            double v = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                v += design.a.at(i, j) * entry(x, j);
            }
            for (std::size_t j = 0; j < m; ++j) {
                v += design.b.at(i, j) * u[j];
            }
            *out++ = v;
        }
        for (std::size_t i = 0; i < n; ++i) {
            double v = design.bm.at(i, 0) * r;
            for (std::size_t j = 0; j < n; ++j) {
                v += design.am.at(i, j) * entry(xm, j);
            }
            *out++ = v;
        }
        std::vector<double> drive(m, 0.0);  // b' p e
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                drive[i] += bp.at(i, j) * (entry(x, j) - entry(xm, j));
            }
        }
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                *out++ = -design.state_rate * drive[i] * entry(x, j);
            }
        }
        for (std::size_t i = 0; i < m; ++i) {
            *out++ = -design.reference_rate * drive[i] * r;
        }
        return {};
    };
    const std::vector<double> start(size, 0.0);
    OdeOptions options;
    options.method = OdeMethod::automatic;
    options.relative = 1e-8;
    options.absolute = 1e-10;
    options.max_steps = 2'000'000;
    const auto solved = solve_ivp(rhs, 0.0, start, end, options);
    if (!solved) {
        return fail<MracResult>(solved.error());
    }
    MracResult out{.times = {},
                   .states = lti::zeros(samples, n),
                   .model_states = lti::zeros(samples, n),
                   .gains = lti::zeros(samples, m * n + m)};
    for (std::size_t k = 0; k < samples; ++k) {
        const double t = k + 1 == samples
                             ? end
                             : end * static_cast<double>(k) / static_cast<double>(samples - 1);
        const auto y = solved->at(t);
        if (!y) {
            return fail<MracResult>(y.error());
        }
        out.times.push_back(t);
        for (std::size_t i = 0; i < n; ++i) {
            out.states.ref(k, i) = y->at(i);
            out.model_states.ref(k, i) = y->at(n + i);
        }
        for (std::size_t i = 0; i < m * n + m; ++i) {
            out.gains.ref(k, i) = y->at(2 * n + i);
        }
    }
    double error = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        error = std::hypot(error, out.states.at(samples - 1, i) - out.model_states.at(samples - 1, i));
    }
    out.final_error = error;
    return out;
}

}  // namespace nimblecas::design
