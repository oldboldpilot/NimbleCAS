// Observers, linear quadratic design and H2 and H-infinity synthesis.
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

auto plain(const StateSpace& s) -> bool {
    const auto none = [](const std::vector<double>& d) {
        return std::ranges::all_of(d, [](double v) { return v == 0.0; });
    };
    return lti::validate(s).has_value() && none(s.input_delay) && none(s.output_delay);
}

struct Weighted {
    RealMatrix r2_inverse;  // (d12' d12)^-1
    RealMatrix r1_inverse;  // (d21 d21')^-1
};

auto checked(const GeneralizedPlant& p) -> std::optional<Weighted> {
    const std::size_t n = p.a.rows();
    const std::size_t m1 = p.b1.cols();
    const std::size_t m2 = p.b2.cols();
    const std::size_t p1 = p.c1.rows();
    const std::size_t p2 = p.c2.rows();
    if (n == 0 || m1 == 0 || m2 == 0 || p1 == 0 || p2 == 0 || !good(p.a, n, n) || !good(p.b1, n, m1) ||
        !good(p.b2, n, m2) || !good(p.c1, p1, n) || !good(p.c2, p2, n) || !good(p.d12, p1, m2) ||
        !good(p.d21, p2, m1)) {
        return std::nullopt;
    }
    const auto r2 = mm(tr(p.d12), p.d12);
    const auto r1 = mm(p.d21, tr(p.d21));
    if (!definite(r2) || !definite(r1)) {
        return std::nullopt;
    }
    const auto a = lti::solve(r2, lti::identity(m2));
    const auto b = lti::solve(r1, lti::identity(p2));
    if (!a || !b) {
        return std::nullopt;
    }
    return Weighted{.r2_inverse = *a, .r1_inverse = *b};
}

// The loop from w to z with the controller (ak, bk, ck).
auto close_loop(const GeneralizedPlant& p, StateSpace controller) -> Synthesis {
    const std::size_t n = p.a.rows();
    const std::size_t k = controller.a.rows();
    auto a = lti::zeros(n + k, n + k);
    put(a, 0, 0, p.a);
    put(a, 0, n, mm(p.b2, controller.c));
    put(a, n, 0, mm(controller.b, p.c2));
    put(a, n, n, controller.a);
    auto b = lti::zeros(n + k, p.b1.cols());
    put(b, 0, 0, p.b1);
    put(b, n, 0, mm(controller.b, p.d21));
    auto c = lti::zeros(p.c1.rows(), n + k);
    put(c, 0, 0, p.c1);
    put(c, 0, n, mm(p.d12, controller.c));
    return Synthesis{.controller = std::move(controller),
                     .closed_loop = StateSpace{.a = std::move(a),
                                               .b = std::move(b),
                                               .c = std::move(c),
                                               .d = lti::zeros(p.c1.rows(), p.b1.cols())}};
}

auto controller_of(RealMatrix a, RealMatrix b, RealMatrix c) -> StateSpace {
    auto d = lti::zeros(c.rows(), b.cols());
    return StateSpace{.a = std::move(a), .b = std::move(b), .c = std::move(c), .d = std::move(d)};
}

}  // namespace

auto observer_controller(const StateSpace& plant, const RealMatrix& k, const RealMatrix& l)
    -> Result<StateSpace> {
    if (!plain(plant) || !good(k, plant.b.cols(), plant.a.rows()) || !good(l, plant.a.rows(), plant.c.rows())) {
        return fail<StateSpace>();
    }
    auto a = ms(ms(plant.a, mm(plant.b, k), -1.0), mm(l, plant.c), -1.0);
    a = ms(a, mm(l, mm(plant.d, k)), 1.0);
    return lti::make_state_space(std::move(a), l, scaled(k, -1.0), lti::zeros(k.rows(), l.cols()),
                                 plant.dt);
}

auto lqr(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r)
    -> Result<RiccatiSolution> {
    if (!plain(plant) || !semidefinite(q)) {
        return fail<RiccatiSolution>();
    }
    return plant.dt > 0.0 ? dare(plant.a, plant.b, q, r) : care(plant.a, plant.b, q, r);
}

auto kalman_gain(const RealMatrix& a, const RealMatrix& c, const RealMatrix& g, const RealMatrix& w,
                 const RealMatrix& v, bool discrete) -> Result<KalmanGain> {
    if (!good(a, a.rows(), a.rows()) || !good(c, c.rows(), a.rows()) || !good(g, a.rows(), g.cols()) ||
        !good(w, g.cols(), g.cols()) || !semidefinite(w)) {
        return fail<KalmanGain>();
    }
    const auto noise = symmetric(mm(g, mm(w, tr(g))));
    const auto dual = discrete ? dare(tr(a), tr(c), noise, v) : care(tr(a), tr(c), noise, v);
    if (!dual) {
        return fail<KalmanGain>(dual.error());
    }
    return KalmanGain{.gain = tr(dual->gain), .covariance = dual->x};
}

auto lqi(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r)
    -> Result<RiccatiSolution> {
    if (!plain(plant)) {
        return fail<RiccatiSolution>();
    }
    const std::size_t n = plant.a.rows();
    const std::size_t p = plant.c.rows();
    const std::size_t m = plant.b.cols();
    const bool discrete = plant.dt > 0.0;
    const double h = discrete ? plant.dt : 1.0;
    auto a = lti::zeros(n + p, n + p);
    put(a, 0, 0, plant.a);
    put(a, n, 0, scaled(plant.c, -h));
    if (discrete) {
        put(a, n, n, lti::identity(p));
    }
    auto b = lti::zeros(n + p, m);
    put(b, 0, 0, plant.b);
    put(b, n, 0, scaled(plant.d, -h));
    if (!good(q, n + p, n + p) || !semidefinite(q)) {
        return fail<RiccatiSolution>();
    }
    return discrete ? dare(a, b, q, r) : care(a, b, q, r);
}

auto lqg(const StateSpace& plant, const RealMatrix& q, const RealMatrix& r, const RealMatrix& w,
         const RealMatrix& v) -> Result<StateSpace> {
    const auto feedback = lqr(plant, q, r);
    if (!feedback) {
        return fail<StateSpace>(feedback.error());
    }
    const auto filter = kalman_gain(plant.a, plant.c, lti::identity(plant.a.rows()), w, v,
                                    plant.dt > 0.0);
    if (!filter) {
        return fail<StateSpace>(filter.error());
    }
    return observer_controller(plant, feedback->gain, filter->gain);
}

auto h2_synthesis(const GeneralizedPlant& p) -> Result<Synthesis> {
    if (!checked(p)) {
        return fail<Synthesis>();
    }
    const auto control = care(p.a, p.b2, symmetric(mm(tr(p.c1), p.c1)),
                              symmetric(mm(tr(p.d12), p.d12)), mm(tr(p.c1), p.d12));
    if (!control) {
        return fail<Synthesis>(control.error());
    }
    const auto filter = care(tr(p.a), tr(p.c2), symmetric(mm(p.b1, tr(p.b1))),
                             symmetric(mm(p.d21, tr(p.d21))), mm(p.b1, tr(p.d21)));
    if (!filter) {
        return fail<Synthesis>(filter.error());
    }
    const auto& f = control->gain;
    const auto l = tr(filter->gain);
    auto a = ms(ms(p.a, mm(p.b2, f), -1.0), mm(l, p.c2), -1.0);
    auto out = close_loop(p, controller_of(std::move(a), l, scaled(f, -1.0)));
    const auto norm = lti::h2_norm(out.closed_loop);
    if (!norm) {
        return fail<Synthesis>(norm.error());
    }
    out.norm = *norm;
    return out;
}

auto hinf_central(const GeneralizedPlant& p, double gamma) -> Result<Synthesis> {
    const auto w = checked(p);
    if (!w || !(gamma > 0.0) || !std::isfinite(gamma)) {
        return fail<Synthesis>();
    }
    const std::size_t n = p.a.rows();
    const double g2 = 1.0 / (gamma * gamma);
    const auto& i2 = w->r2_inverse;
    const auto& i1 = w->r1_inverse;
    // Control equation, the cross term d12' c1 removed by a change of input.
    const auto shift = mm(i2, mm(tr(p.d12), p.c1));
    const auto ax = ms(p.a, mm(p.b2, shift), -1.0);
    const auto cx = ms(p.c1, mm(p.d12, shift), -1.0);
    const auto gx = symmetric(ms(mm(p.b2, mm(i2, tr(p.b2))), mm(p.b1, tr(p.b1)), -g2));
    const auto x = riccati(ax, gx, symmetric(mm(tr(cx), cx)));
    // Filter equation, its dual.
    const auto back = mm(mm(p.b1, tr(p.d21)), i1);
    const auto ay = ms(p.a, mm(back, p.c2), -1.0);
    const auto by = ms(p.b1, mm(back, p.d21), -1.0);
    const auto gy = symmetric(ms(mm(tr(p.c2), mm(i1, p.c2)), mm(tr(p.c1), p.c1), -g2));
    const auto y = riccati(tr(ay), gy, symmetric(mm(by, tr(by))));
    if (!x || !y || !semidefinite(*x) || !semidefinite(*y)) {
        return fail<Synthesis>();
    }
    const auto coupling = lti::eigenvalues(mm(*x, *y));
    if (!coupling) {
        return fail<Synthesis>(coupling.error());
    }
    for (const Complex& z : *coupling) {
        if (!(std::abs(z) * g2 < 1.0 - 1e-10)) {
            return fail<Synthesis>();
        }
    }
    const auto f = scaled(mm(i2, ms(mm(tr(p.b2), *x), mm(tr(p.d12), p.c1), 1.0)), -1.0);
    const auto l = scaled(mm(ms(mm(*y, tr(p.c2)), mm(p.b1, tr(p.d21)), 1.0), i1), -1.0);
    const auto z = lti::solve(ms(lti::identity(n), mm(*y, *x), -g2), lti::identity(n));
    if (!z) {
        return fail<Synthesis>();
    }
    const auto zl = mm(*z, l);
    const auto heard = ms(p.c2, mm(p.d21, mm(tr(p.b1), *x)), g2);
    auto a = ms(p.a, mm(p.b1, mm(tr(p.b1), *x)), g2);
    a = ms(ms(a, mm(p.b2, f), 1.0), mm(zl, heard), 1.0);
    auto out = close_loop(p, controller_of(std::move(a), scaled(zl, -1.0), f));
    const auto norm = lti::hinf_norm(out.closed_loop);
    if (!norm) {
        return fail<Synthesis>(norm.error());
    }
    const auto poles = lti::eigenvalues(out.closed_loop.a);
    if (!poles || unstable(*poles, false) || !(norm->norm <= gamma * (1.0 + 1e-6))) {
        return fail<Synthesis>(MathError::not_converged);
    }
    out.norm = norm->norm;
    out.gamma = gamma;
    return out;
}

auto hinf_synthesis(const GeneralizedPlant& p, double tolerance) -> Result<Synthesis> {
    if (!(tolerance > 1e-10) || !(tolerance < 1.0)) {
        return fail<Synthesis>();
    }
    // The H2 controller gives a level that can be reached.
    const auto start = h2_synthesis(p);
    if (!start) {
        return start;
    }
    const auto reached = lti::hinf_norm(start->closed_loop);
    if (!reached) {
        return fail<Synthesis>(reached.error());
    }
    double low = 0.0;
    double high = std::max(reached->norm * 1.01, 1e-8);
    auto best = hinf_central(p, high);
    for (int k = 0; k < 40 && !best; ++k) {
        low = high;
        high *= 2.0;
        best = hinf_central(p, high);
    }
    if (!best) {
        return best;
    }
    for (int k = 0; k < 60 && high - low > tolerance * high; ++k) {
        const double middle = 0.5 * (low + high);
        auto next = hinf_central(p, middle);
        if (next) {
            best = std::move(next);
            high = middle;
        } else {
            low = middle;
        }
    }
    return best;
}

}  // namespace nimblecas::design
