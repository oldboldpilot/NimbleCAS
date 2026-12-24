// Tests for nimblecas.linear_systems. Reference values: scipy 1.16.3 (scipy.signal.cont2discrete,
// scipy.signal.lsim and step, scipy.linalg.solve_continuous_lyapunov and eigvals), mpmath 1.3.0
// (findroot for the crossover frequencies), and closed forms derived by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.linear_systems;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::lti;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(double a, double b, double tol = 1e-10) -> bool {
    return std::abs(a - b) <= tol * std::max(1.0, std::abs(b));
}

auto matrix(const std::vector<std::vector<double>>& rows) -> RealMatrix {
    return from_rows(rows).value();
}

auto close(TestContext& t, const RealMatrix& a, const std::vector<std::vector<double>>& b,
           std::string_view what, double tol = 1e-12) -> void {
    const auto want = matrix(b);
    bool ok = a.rows() == want.rows() && a.cols() == want.cols();
    for (std::size_t i = 0; ok && i < want.entries().size(); ++i) {
        ok = near(a.entries()[i], want.entries()[i], tol);
    }
    t.expect(ok, what);
}

auto second_order() -> StateSpace {
    return make_state_space(matrix({{0, 1}, {-2, -3}}), matrix({{0}, {1}}), matrix({{1, 0}}),
                            matrix({{0}}))
        .value();
}

auto three_state() -> StateSpace {
    return make_state_space(matrix({{-1, 2, 0}, {0, -3, 1}, {1, 0, -4}}),
                            matrix({{1, 0}, {0, 1}, {1, 1}}), matrix({{1, 0, 1}, {0, 1, 0}}),
                            zeros(2, 2))
        .value();
}

auto tf(Poly num, Poly den, double dt = 0.0, double delay = 0.0) -> TransferFunction {
    return make_transfer(std::move(num), std::move(den), dt, delay).value();
}

auto big(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const auto v : c) {
        out.push_back(BigRational::from_int(v));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

auto kernel(TestContext& t) -> void {
    // exp of a rotation generator, and of a nilpotent block with a large norm.
    close(t, expm(matrix({{0, -3}, {3, 0}})).value(),
          {{std::cos(3.0), -std::sin(3.0)}, {std::sin(3.0), std::cos(3.0)}}, "rotation", 1e-13);
    close(t, expm(matrix({{-1, 100}, {0, -1}})).value(),
          {{std::exp(-1.0), 100 * std::exp(-1.0)}, {0, std::exp(-1.0)}}, "Jordan block", 1e-12);
    t.expect(!solve(matrix({{1, 2}, {2, 4}}), matrix({{1}, {1}})).has_value(), "singular");
    t.expect_eq(rank_of(matrix({{1, 2}, {2, 4}})).value().rank, std::size_t{1}, "rank 1");
    close(t, discrete_lyapunov(matrix({{0.5, 0.1}, {0, 0.3}}), identity(2)).value(),
          {{1.3531566472742942, 0.0387847446670976}, {0.0387847446670976, 1.0989010989010988}},
          "discrete Lyapunov (scipy)");
    // A X + X B = C with X = [[1, 2], [3, 4]].
    const auto a = matrix({{1, 1}, {0, 2}});
    const auto b = matrix({{3, 0}, {1, 4}});
    const auto x = matrix({{1, 2}, {3, 4}});
    const auto c = add(multiply(a, x).value(), multiply(x, b).value()).value();
    close(t, sylvester(a, b, c).value(), {{1, 2}, {3, 4}}, "Sylvester");
    t.expect(!lyapunov(matrix({{1, 0}, {0, -1}}), identity(2)).has_value(), "no unique solution");
}

auto conversions(TestContext& t) -> void {
    const auto g = to_transfer(second_order()).value();
    const auto& e = g.entries.front();
    t.expect(near(e.num.at(0), 1) && near(e.den.at(0), 2) && near(e.den.at(1), 3) &&
                 near(e.den.at(2), 1),
             "1 / (s^2 + 3 s + 2)");
    const auto p = poles(second_order()).value();
    t.expect(p.size() == 2 && near(p[0].real() + p[1].real(), -3) &&
                 near(p[0].real() * p[1].real(), 2),
             "poles -1 and -2");
    const auto zpk = to_zpk(tf({6, 5, 1}, {0, 2, 3, 1})).value();  // (s+2)(s+3) / s(s+1)(s+2)
    t.expect(zpk.zeros.size() == 2 && zpk.poles.size() == 3 && near(zpk.gain, 1), "zpk");
    const auto back = to_transfer(zpk).value();
    t.expect(near(back.num.at(0), 6, 1e-9) && near(back.den.at(3), 1), "and back");
    t.expect(!to_state_space(tf({0, 0, 1}, {1, 1})).has_value(), "improper");
    // Transmission zeros of a two by two system (scipy.linalg.eigvals of the pencil).
    const auto z = zeros(three_state()).value();
    t.expect(z.size() == 1 && near(z.at(0).real(), -3.5) && near(z.at(0).imag(), 0),
             "transmission zero");
    // Zeros of a fast system with a small direct term: D is not zero beside |A|.
    const auto fast = make_state_space(matrix({{-1e6, 0}, {0, -3e6}}), matrix({{1e3}, {1e3}}),
                                       matrix({{1e3, 1e3}}), matrix({{1e-3}}))
                          .value();
    auto q = zeros(fast).value();
    std::ranges::sort(q, {}, [](const auto& v) { return v.real(); });
    const double sum = -4e6 - 2e9;
    const double product = 3e12 + 4e15;
    const double large = 0.5 * (sum - std::sqrt(sum * sum - 4 * product));
    t.expect(q.size() == 2 && std::abs(q.at(0).real() / large - 1) < 1e-9 &&
                 std::abs(q.at(1).real() / (product / large) - 1) < 1e-9,
             "fast zeros");
    // A MIMO transfer matrix realized and read back.
    const TransferMatrix m{.outputs = 2, .inputs = 2,
                           .entries = {tf({1}, {1, 1}), tf({1}, {2, 1}), tf({1}, {1, 1}),
                                       tf({3}, {2, 1})}};
    const auto s = to_state_space(m).value();
    for (const double w : {0.0, 0.7, 5.0}) {
        const auto h = frequency_response(s, w).value();
        for (std::size_t k = 0; k < 4; ++k) {
            const auto want = evaluate(m.entries.at(k), {0, w}).value();
            t.expect(std::abs(h.at(k) - want) < 1e-10, "realization of a matrix");
        }
    }
}

auto structure(TestContext& t) -> void {
    // Modes: -1 both, -2 controllable only, -3 observable only, -4 neither.
    auto s = make_state_space(
                 matrix({{-1, 0, 0, 0}, {0, -2, 0, 0}, {0, 0, -3, 0}, {0, 0, 0, -4}}),
                 matrix({{1}, {1}, {0}, {0}}), matrix({{1, 0, 1, 0}}), matrix({{0}}))
                 .value();
    const auto k = kalman_decomposition(s).value();
    t.expect(k.controllable_observable == 1 && k.controllable_unobservable == 1 &&
                 k.uncontrollable_observable == 1 && k.uncontrollable_unobservable == 1,
             "one mode in each block");
    t.expect(near(k.system.a.at(0, 0), -1) && near(k.system.a.at(1, 1), -2) &&
                 near(k.system.a.at(2, 2), -3) && near(k.system.a.at(3, 3), -4),
             "the modes in the stated order");
    t.expect_eq(controllability(s).value().rank, std::size_t{2}, "controllable subspace");
    t.expect_eq(observability(s).value().rank, std::size_t{2}, "observable subspace");
    const auto m = minimal_realization(s).value();
    t.expect(m.removed == 3 && near(m.system.a.at(0, 0), -1), "minimal");
    // What the first reduction leaves of A is rounding noise: the second must not count it.
    const auto noisy = make_state_space(matrix({{2, 2, 2}, {-2, -2, -2}, {2, 2, 2}}),
                                        matrix({{1, 0}, {-1, -1}, {0, 1}}),
                                        matrix({{0, 1, 1}, {0, 0, 0}}), zeros(2, 2))
                           .value();
    t.expect_eq(minimal_realization(noisy).value().system.a.rows(), std::size_t{1}, "noise");
    close(t, controllability_matrix(second_order()).value(), {{0, 1}, {1, -3}}, "[B AB]");
    close(t, observability_matrix(second_order()).value(), {{1, 0}, {0, 1}}, "[C; CA]");
    const auto badly = make_state_space(matrix({{1, 1e6}, {1e-6, 2}}), matrix({{1e3}, {1e-3}}),
                                        matrix({{1e-3, 1e3}}), matrix({{0}}))
                           .value();
    const auto balanced = balance(badly).value();
    t.expect(std::abs(balanced.system.a.at(0, 1)) < 10 && std::abs(balanced.system.a.at(1, 0)) < 10,
             "balanced");
}

auto connections(TestContext& t) -> void {
    const auto g = tf({1}, {1, 1});
    const auto loop = feedback(g, tf({2}, {1})).value();
    t.expect(near(loop.num.at(0), 1) && near(loop.den.at(0), 3) && near(loop.den.at(1), 1),
             "1 / (s + 3)");
    const auto state = feedback(to_state_space(g).value(), to_state_space(tf({2}, {1})).value());
    t.expect(state && near(state->a.at(0, 0), -3), "the same in state space");
    t.expect(!feedback(tf({1}, {1}, 0, 1.0), g).has_value(), "a delay in the loop");
    const auto p = parallel(g, g).value();
    t.expect(near(evaluate(p, {0, 0}).value().real(), 2), "parallel");
    const auto q = pade(0.5, 6).value();
    t.expect(std::abs(evaluate(q, {0, 2}).value() - std::polar(1.0, -1.0)) < 1e-12, "Pade");
    // A discrete delay of two steps becomes two states.
    auto d = make_state_space(matrix({{0.5}}), matrix({{1}}), matrix({{1}}), matrix({{0}}), 1.0)
                 .value();
    d.input_delay = {2.0};
    const auto a = absorb_delays(d).value();
    t.expect_eq(a.a.rows(), std::size_t{3}, "two more states");
    const std::vector<double> at{0, 1, 2, 3, 4};
    const auto r = step_response(a, at).value();
    const auto r2 = step_response(d, at).value();
    t.expect(r.outputs == r2.outputs && r.outputs.at(3, 0) == 1.0 && r.outputs.at(4, 0) == 1.5,
             "delayed step");
}

auto discretization(TestContext& t) -> void {
    using D = Discretization;
    const auto zoh = c2d(second_order(), 0.1, D::zero_order_hold).value();
    close(t, zoh.a, {{0.9909440829939373, 0.0861066649579777},
                     {-0.17221332991595545, 0.7326240881200041}}, "zoh A (scipy)");
    close(t, zoh.b, {{0.004527958503031356}, {0.08610666495797772}}, "zoh B");
    const auto foh = c2d(second_order(), 0.1, D::first_order_hold).value();
    close(t, foh.b, {{0.008412820361438164}, {0.0737335293377508}}, "foh B (scipy)");
    close(t, foh.d, {{0.0015472976646410844}}, "foh D");
    const auto tustin = c2d(second_order(), 0.1, D::tustin).value();
    close(t, tustin.a, {{0.9913419913419913, 0.08658008658008659},
                        {-0.17316017316017318, 0.7316017316017317}}, "Tustin A (scipy)");
    close(t, tustin.c, {{0.9956709956709957, 0.0432900432900433}}, "Tustin C");
    close(t, tustin.d, {{0.0021645021645021654}}, "Tustin D");
    close(t, d2c(tustin).value().a, {{0, 1}, {-2, -3}}, "inverse Tustin", 1e-11);
    // Prewarping: exact at the chosen frequency.
    const auto g = tf({1}, {1, 0.2, 1});
    const auto w = c2d(g, 0.5, D::tustin, 1.0).value();
    t.expect(std::abs(evaluate(w, std::polar(1.0, 0.5)).value() -
                      evaluate(g, {0, 1}).value()) < 1e-12,
             "prewarped");
    // Matched: 1 / (s + 1) has no zero left to add, the gain at 0 is 1.
    const auto m = c2d(tf({1}, {1, 1}), 0.2, D::matched).value();
    t.expect(near(-m.den.at(0), std::exp(-0.2)) && near(m.num.at(0), 1 - std::exp(-0.2)),
             "matched first order");
    // An integrator: the gain matches K / s, that is dt / (z - 1).
    const auto i = c2d(tf({3}, {0, 1}), 0.2, D::matched).value();
    t.expect(near(i.num.at(0), 0.6) && near(i.den.at(0), -1), "matched integrator");
    const auto h = c2d(tf({1}, {1, 1}), 0.2, D::zero_order_hold).value();
    t.expect(near(h.num.at(0), 1 - std::exp(-0.2)), "zoh of a transfer function");
}

auto responses(TestContext& t) -> void {
    // y'' + 0.6 y' + y = 1.
    const auto s = to_state_space(tf({1}, {1, 0.6, 1})).value();
    std::vector<double> at;
    for (int i = 0; i <= 3000; ++i) {
        at.push_back(0.01 * i);
    }
    const auto r = step_response(s, at).value();
    t.expect(near(r.outputs.at(100, 0), 0.3814165382879297, 1e-12) &&
                 near(r.outputs.at(500, 0), 1.057276067863431, 1e-12),
             "step (scipy)");
    std::vector<double> y;
    for (std::size_t k = 0; k < at.size(); ++k) {
        y.push_back(r.outputs.at(k, 0));
    }
    const auto info = step_info(at, y, 1.0).value();
    t.expect(near(info.overshoot_percent, 100 * std::exp(-0.3 * pi / std::sqrt(0.91)), 1e-4),
             "overshoot, closed form");
    t.expect(near(info.peak_time, pi / std::sqrt(0.91), 3e-3), "peak time");
    t.expect(info.rise_time && *info.rise_time > 1.0 && *info.rise_time < 1.5, "rise time");
    t.expect(info.settling_time && *info.settling_time > 10 && *info.settling_time < 13,
             "settling time");
    // Closed forms for 1 / (s + 2).
    const auto first = to_state_space(tf({1}, {2, 1})).value();
    const std::vector<double> times{0.0, 0.3, 1.7};
    const auto impulse = impulse_response(first, times).value();
    const auto ramp = ramp_response(first, times).value();
    for (std::size_t k = 0; k < times.size(); ++k) {
        const double x = times[k];
        t.expect(near(impulse.outputs.at(k, 0), std::exp(-2 * x)), "impulse");
        t.expect(near(ramp.outputs.at(k, 0), x / 2 - (1 - std::exp(-2 * x)) / 4), "ramp");
    }
    RealMatrix u = zeros(11, 1);
    for (std::size_t k = 0; k <= 10; ++k) {
        u(k, 0) = std::sin(0.1 * static_cast<double>(k));
    }
    const auto foh = simulate(second_order(), u, 0.1, {}, Hold::first_order).value();
    const auto zoh = simulate(second_order(), u, 0.1).value();
    t.expect(near(foh.outputs.at(5, 0), 0.014345100826403608) &&
                 near(foh.outputs.at(10, 0), 0.0788631048471905),
             "lsim, interpolated (scipy)");
    t.expect(near(zoh.outputs.at(5, 0), 0.010761407658799805) &&
                 near(zoh.outputs.at(10, 0), 0.07016532898162467),
             "lsim, held (scipy)");
    close(t, dc_gain(second_order()).value(), {{0.5}}, "gain at 0");
    t.expect(!dc_gain(to_state_space(tf({1}, {0, 1})).value()).has_value(), "integrator");
    auto delayed = first;
    delayed.output_delay = {1.0};
    const auto d = step_response(delayed, times).value();
    t.expect(d.outputs.at(1, 0) == 0.0 && near(d.outputs.at(2, 0), (1 - std::exp(-1.4)) / 2),
             "delayed step");
}

auto norms(TestContext& t) -> void {
    const auto s = three_state();
    t.expect(near(h2_norm(s).value(), 1.6078592188390226, 1e-12), "H2 (scipy)");
    const auto h = hankel_singular_values(s).value();
    t.expect(h.size() == 3 && near(h[0], 1.2538040718108547) && near(h[1], 0.1626159722368756) &&
                 near(h[2], 0.0427894709630354),
             "Hankel singular values (scipy)");
    t.expect(near(hinf_norm(s).value().norm, 2.5424786852360004, 1e-9), "H-infinity (scipy)");
    // 1 / (s^2 + 2 z s + 1): the peak 1 / (2 z sqrt(1 - z^2)) at sqrt(1 - 2 z^2).
    const auto peak = hinf_norm(to_state_space(tf({1}, {1, 0.2, 1})).value()).value();
    t.expect(near(peak.norm, 1 / (0.2 * std::sqrt(0.99)), 1e-8), "resonance");
    t.expect(near(peak.peak_frequency, std::sqrt(0.98), 1e-3), "resonance frequency");
    t.expect(!hinf_norm(to_state_space(tf({1}, {-1, 1})).value()).has_value(), "unstable");
    t.expect(!h2_norm(to_state_space(tf({2, 1}, {1, 1})).value()).has_value(), "infinite H2");
    // H2 of 1 / (s + a) is 1 / sqrt(2 a).
    t.expect(near(h2_norm(to_state_space(tf({1}, {3, 1})).value()).value(), 1 / std::sqrt(6.0)),
             "first order");
}

auto frequency(TestContext& t) -> void {
    const auto g = tf({4}, {0, 2, 3, 1});  // 4 / (s (s+1) (s+2))
    const auto m = margins(g).value();
    t.expect(m.closed_loop_stable, "stable");
    t.expect(m.gain_margin && near(*m.gain_margin, 1.5, 1e-9), "gain margin 6 / 4");
    t.expect(!m.phase_crossovers.empty() &&
                 near(m.phase_crossovers.front().omega, std::sqrt(2.0), 1e-9),
             "phase crossover");
    t.expect(m.phase_margin_deg && near(*m.phase_margin_deg, 11.4249818449214, 1e-8),
             "phase margin (mpmath)");
    t.expect(m.gain_crossovers.size() == 1 &&
                 near(m.gain_crossovers.front().omega, 1.14320304396107, 1e-9),
             "gain crossover (mpmath)");
    const auto n = nyquist(g).value();
    t.expect(n.encirclements == 0 && n.closed_loop_unstable == 0, "no encirclement");
    const auto n2 = nyquist(tf({12}, {0, 2, 3, 1})).value();
    t.expect(n2.encirclements == 2 && n2.closed_loop_unstable == 2, "two encirclements");
    const auto n3 = nyquist(tf({2}, {-1, 1})).value();  // 2 / (s - 1)
    t.expect(n3.encirclements == -1 && n3.open_loop_unstable == 1 && n3.closed_loop_unstable == 0,
             "one counter-clockwise");
    // k exp(-s) / s is stable exactly for k < pi / 2.
    t.expect_eq(nyquist(tf({1.5}, {0, 1}, 0, 1)).value().closed_loop_unstable, 0, "below pi/2");
    t.expect_eq(nyquist(tf({1.65}, {0, 1}, 0, 1)).value().closed_loop_unstable, 2, "above pi/2");
    const auto d = margins(tf({1}, {0, 1}, 0, 1)).value();
    t.expect(d.gain_margin && near(*d.gain_margin, pi / 2, 1e-9), "delay gain margin");
    t.expect(d.delay_margin && near(*d.delay_margin, pi / 2 - 1, 1e-9), "delay margin");
    // Discrete: k / (z - 1) is stable for 0 < k < 2.
    const auto z = margins(tf({0.5}, {-1, 1}, 0.1)).value();
    t.expect(z.closed_loop_stable && z.gain_margin && near(*z.gain_margin, 4.0, 1e-9),
             "discrete margin");
    t.expect_eq(nyquist(tf({2.5}, {-1, 1}, 0.1)).value().closed_loop_unstable, 1,
                "discrete count");
    // -4.25 (s + 1) / (s + 0.5): a pole crosses through infinity at the gain 1 / 4.25.
    const auto high = margins(tf({-4.25, -4.25}, {0.5, 1})).value();
    t.expect(high.closed_loop_stable && high.lower_gain_margin &&
                 near(*high.lower_gain_margin, 1 / 4.25),
             "crossover at infinity");
    // Five poles turn the phase by more than a revolution between two frequencies.
    const std::vector<double> far{0.001, 1000.0};
    const auto five = bode(tf({1}, {1, 5, 10, 10, 5, 1}), far).value();
    t.expect(near(five[1].phase_deg, -5 * std::atan(1000.0) * 180 / pi), "over a revolution");
    // Matched with a triple pole keeps the gain at 0.
    const auto triple = c2d(tf({-3}, {0.125, 0.875, 2.25, 2.5, 1}), 0.25, Discretization::matched);
    t.expect(near(evaluate(triple.value(), {1, 0}).value().real(), -24, 1e-8), "matched gain");
    const std::vector<double> w{0.01, 1, 100};
    const auto b = bode(tf({1}, {1, 3, 3, 1}), w).value();  // (s + 1)^-3
    t.expect(near(b[2].phase_deg, -3 * std::atan(100.0) * 180 / pi), "unwrapped past -180");
    t.expect(near(b[1].magnitude_db, -30 * std::log10(2.0)), "magnitude");
    const auto nic = nichols(tf({1}, {1, 1}), w).value();
    t.expect(near(nic[1].phase_deg, -45), "Nichols");
}

auto locus(TestContext& t) -> void {
    // k / (s (s+1) (s+2)): breakaway at -1 + 1/sqrt(3), k = 2 / (3 sqrt(3)); centroid -1.
    const std::vector<double> k{0, 0.1, 0.3849, 1, 6, 20};
    const auto r = root_locus(tf({1}, {0, 2, 3, 1}), k).value();
    t.expect(r.breakaway.size() == 1 &&
                 near(r.breakaway[0].point.real(), -1 + 1 / std::sqrt(3.0), 1e-9) &&
                 near(r.breakaway[0].gain, 2 / (3 * std::sqrt(3.0)), 1e-9),
             "breakaway");
    t.expect(r.asymptote_centroid && near(*r.asymptote_centroid, -1) &&
                 r.asymptote_angles_deg.size() == 3 && near(r.asymptote_angles_deg[0], 60) &&
                 near(r.asymptote_angles_deg[1], 180) && near(r.asymptote_angles_deg[2], 300),
             "asymptotes");
    t.expect_eq(r.branches.size(), std::size_t{3}, "three branches");
    // At k = 6 two branches cross the axis at +- i sqrt(2).
    const auto it = std::ranges::find(r.gains, 6.0);
    const auto at = static_cast<std::size_t>(it - r.gains.begin());
    int crossing = 0;
    for (const auto& branch : r.branches) {
        crossing += std::abs(std::abs(branch.at(at).imag()) - std::sqrt(2.0)) < 1e-9 &&
                            std::abs(branch.at(at).real()) < 1e-9
                        ? 1
                        : 0;
    }
    t.expect_eq(crossing, 2, "imaginary-axis crossing");
}

auto reduction(TestContext& t) -> void {
    const auto s = three_state();
    const auto full = hankel_singular_values(s).value();
    for (const std::size_t order : {1U, 2U}) {
        const auto bt = balanced_truncation(s, order).value();
        const auto sp = singular_perturbation(s, order).value();
        double bound = 0;
        for (std::size_t k = order; k < full.size(); ++k) {
            bound += 2 * full[k];
        }
        t.expect(near(bt.error_bound, bound, 1e-9), "the bound");
        const auto kept = hankel_singular_values(bt.system).value();
        t.expect(near(kept[0], full[0], 0.05), "keeps the large values");
        close(t, dc_gain(sp.system).value(),
              {{dc_gain(s)->at(0, 0), dc_gain(s)->at(0, 1)},
               {dc_gain(s)->at(1, 0), dc_gain(s)->at(1, 1)}},
              "residualization keeps the gain at 0", 1e-9);
    }
    const auto siso = to_state_space(tf({2, 3, 1}, {6, 11, 6, 1.5})).value();
    const auto moments_full = moments(siso, 2).value();
    const auto mm = moment_matching(siso, 2).value();
    const auto moments_small = moments(mm, 2).value();
    t.expect(near(moments_small[0], moments_full[0]) && near(moments_small[1], moments_full[1]),
             "two moments match");
    const auto hsv = hankel_singular_values(siso).value();
    const auto h = hankel_reduction(siso, 1).value();
    t.expect_eq(h.system.a.rows(), std::size_t{1}, "order 1");
    // The error system's H-infinity norm lies between the Hankel norm and the bound.
    auto minus = h.system;
    for (auto& v : minus.c.entries()) {
        v = -v;
    }
    for (auto& v : minus.d.entries()) {
        v = -v;
    }
    const double error = hinf_norm(parallel(siso, minus).value()).value().norm;
    t.expect(error >= hsv[1] * (1 - 1e-6) && error <= h.error_bound * (1 + 1e-6), "Glover");
    t.expect(!balanced_truncation(to_state_space(tf({1}, {-1, 1})).value(), 0).has_value(),
             "unstable");
}

auto exact(TestContext& t) -> void {
    const auto counts = [&](const RootDistribution& d, std::size_t a, std::size_t b, std::size_t c,
                            std::string_view what) {
        t.expect(d.stable == a && d.marginal == b && d.unstable == c, what);
    };
    // The classic singular cases of the Routh table.
    counts(root_distribution(big({10, 11, 4, 2, 2, 1})).value(), 3, 0, 2,
           "zero pivot: s^5+s^4+2s^3+2s^2+11s+10");
    counts(root_distribution(big({1, 0, 2, 0, 1})).value(), 0, 4, 0, "(s^2+1)^2");
    counts(root_distribution(big({0, 0, -1, 0, 1})).value(), 1, 2, 1, "s^2 (s^2-1)");
    counts(root_distribution(big({4, 0, 0, 0, 1})).value(), 2, 0, 2, "s^4+4");
    counts(root_distribution(big({6, 11, 6, 1})).value(), 3, 0, 0, "stable cubic");
    counts(unit_circle_distribution(big({-1, 0, 0, 1})).value(), 0, 3, 0, "z^3 = 1");
    counts(unit_circle_distribution(big({1, 1})).value(), 0, 1, 0, "z = -1");
    counts(unit_circle_distribution(big({-1, 0, 4})).value(), 2, 0, 0, "4z^2 - 1");
    counts(unit_circle_distribution(big({2, -5, 2})).value(), 1, 0, 1, "z = 1/2 and 2");

    const ExactTransfer g{.num = big({1}), .den = big({1, 1})};
    const auto loop = feedback(g, g).value();
    t.expect(loop.num.is_equal(big({1, 1})) && loop.den.is_equal(big({2, 2, 1})), "exact loop");
    const auto both = reduce(parallel(g, g).value()).value();
    t.expect(both.num.is_equal(big({2})) && both.den.is_equal(big({1, 1})), "reduced");
    const auto state = to_state_space(series(g, g).value()).value();
    const auto back = to_transfer(state).value();
    t.expect(back.num.is_equal(big({1})) && back.den.is_equal(big({1, 2, 1})), "exact round trip");
    t.expect_eq(controllability_rank(state).value(), std::size_t{2}, "rank");
    t.expect_eq(observability_rank(state).value(), std::size_t{2}, "rank");
    // (s + 1) / (s + 1)^2 has one mode to remove.
    const auto redundant = to_state_space(ExactTransfer{.num = big({1, 1}), .den = big({1, 2, 1})});
    const auto small = minimal_realization(redundant.value()).value();
    t.expect_eq(small.a.rows(), std::size_t{1}, "minimal");
    t.expect(near(to_double(small).value().a.at(0, 0), -1), "the mode left");
    t.expect(near(to_double(g).value().den.at(0), 1), "to double");
}

auto symbolic(TestContext& t) -> void {
    const auto k = Expr::symbol("k");
    const auto n = [](std::int64_t v) { return Expr::integer(v); };
    // s^3 + 3 s^2 + 2 s + k is stable exactly for 0 < k < 6.
    const std::vector<Expr> c{k, n(2), n(3), n(1)};
    const auto table = routh_table(c).value();
    t.expect_eq(table.first_column.size(), std::size_t{4}, "rows");
    for (const double v : {-1.0, 0.5, 5.9, 6.1}) {
        const bool stable = std::ranges::all_of(table.first_column, [&](const Expr& e) {
            return eval_double(e, "k", v).value() > 0;
        });
        t.expect_eq(stable, v > 0 && v < 6, "the range of k");
    }
    // z^2 + a z + 1/4 ... z - a is stable exactly for |a| < 1.
    const std::vector<Expr> d{Expr::product({n(-1), k}), n(1)};
    const auto jury = jury_table(d).value();
    for (const double v : {-1.5, -0.5, 0.9, 1.5}) {
        const double a = eval_double(jury.first_column.at(0), "k", v).value();
        const double b = eval_double(jury.first_column.at(1), "k", v).value();
        t.expect_eq(a * b > 0, std::abs(v) < 1, "Jury");
    }
    t.expect(!routh_table(std::vector<Expr>{n(1), n(0), n(1)}).has_value(), "zero pivot");
}

auto hostile(TestContext& t) -> void {
    t.expect(!make_transfer({1}, {0, 0}).has_value(), "zero denominator");
    t.expect(!make_state_space(zeros(2, 2), zeros(1, 1), zeros(1, 2), zeros(1, 1)).has_value(),
             "shapes");
    t.expect(!series(tf({1}, {1, 1}), tf({1}, {1, 1}, 0.1)).has_value(), "mixed time");
    const auto one = tf({1}, {1});
    t.expect(!feedback(one, tf({-1}, {1})).has_value(), "no solution of the algebraic loop");
    t.expect(!nyquist(tf({6}, {0, 2, 3, 1})).has_value(), "through -1");
    const auto s = make_state_space(zeros(0, 0), zeros(0, 1), zeros(1, 0), matrix({{2}})).value();
    t.expect(near(to_transfer(s).value().entries.front().num.at(0), 2), "static gain");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.linear_systems")
        .test("linear algebra and matrix equations", kernel)
        .test("conversions, poles and zeros", conversions)
        .test("structure", structure)
        .test("interconnections and delays", connections)
        .test("discretization", discretization)
        .test("time responses", responses)
        .test("norms", norms)
        .test("frequency domain", frequency)
        .test("root locus", locus)
        .test("model reduction", reduction)
        .test("exact models and root counts", exact)
        .test("symbolic tables", symbolic)
        .test("errors", hostile)
        .run();
}
