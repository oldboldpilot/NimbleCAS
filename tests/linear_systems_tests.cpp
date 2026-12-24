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

auto near(const Result<double>& a, double b, double tol = 1e-10) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tol * std::max(1.0, std::abs(b)); }).value_or(false);
}

auto matrix(const std::vector<std::vector<double>>& rows) -> RealMatrix {
    return from_rows(rows).transform([&](const auto& value) -> RealMatrix { return value; }).value_or(RealMatrix{});
}

auto close(TestContext& t, const RealMatrix& a, const std::vector<std::vector<double>>& b,
           std::string_view what, double tol = 1e-12) -> void {
    const auto want = matrix(b);
    bool ok = a.rows == want.rows && a.cols == want.cols;
    for (std::size_t i = 0; ok && i < want.values.size(); ++i) {
        ok = near(a.values[i], want.values[i], tol);
    }
    t.expect(ok, what);
}

auto second_order() -> StateSpace {
    return make_state_space(matrix({{0, 1}, {-2, -3}}), matrix({{0}, {1}}), matrix({{1, 0}}),
                            matrix({{0}})).transform([&](const auto& value) -> StateSpace { return value; }).value_or(StateSpace{});
}

auto three_state() -> StateSpace {
    return make_state_space(matrix({{-1, 2, 0}, {0, -3, 1}, {1, 0, -4}}),
                            matrix({{1, 0}, {0, 1}, {1, 1}}), matrix({{1, 0, 1}, {0, 1, 0}}),
                            zeros(2, 2)).transform([&](const auto& value) -> StateSpace { return value; }).value_or(StateSpace{});
}

auto tf(Poly num, Poly den, double dt = 0.0, double delay = 0.0) -> Result<TransferFunction> {
    return make_transfer(std::move(num), std::move(den), dt, delay);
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
    t.with(expm(matrix({{0, -3}, {3, 0}})), "expm gives a value", [&](const auto& value) {
        close(t, value,
              {{std::cos(3.0), -std::sin(3.0)}, {std::sin(3.0), std::cos(3.0)}}, "rotation", 1e-13);
    });
    t.with(expm(matrix({{-1, 100}, {0, -1}})), "expm gives a value", [&](const auto& value) {
        close(t, value,
              {{std::exp(-1.0), 100 * std::exp(-1.0)}, {0, std::exp(-1.0)}}, "Jordan block", 1e-12);
    });
    t.expect(!solve(matrix({{1, 2}, {2, 4}}), matrix({{1}, {1}})).has_value(), "singular");
    t.with(rank_of(matrix({{1, 2}, {2, 4}})), "rank_of gives a value", [&](const auto& value) {
        t.expect_eq(value.rank, std::size_t{1}, "rank 1");
    });
    t.with(discrete_lyapunov(matrix({{0.5, 0.1}, {0, 0.3}}), identity(2)), "discrete_lyapunov gives a value", [&](const auto& value) {
        close(t, value,
              {{1.3531566472742942, 0.0387847446670976}, {0.0387847446670976, 1.0989010989010988}},
              "discrete Lyapunov (scipy)");
    });
    // A X + X B = C with X = [[1, 2], [3, 4]].
    const auto a = matrix({{1, 1}, {0, 2}});
    const auto b = matrix({{3, 0}, {1, 4}});
    const auto x = matrix({{1, 2}, {3, 4}});
    t.with(zip_results(multiply(a, x), multiply(x, b)).and_then(unpacked([&](const auto& first, const auto& second) { return add(first, second); })), "zip_results gives a value", [&](const auto& c) {
        t.with(sylvester(a, b, c), "sylvester gives a value", [&](const auto& value) {
            close(t, value, {{1, 2}, {3, 4}}, "Sylvester");
        });
    });
    t.expect(!lyapunov(matrix({{1, 0}, {0, -1}}), identity(2)).has_value(), "no unique solution");
}

auto conversions(TestContext& t) -> void {
    t.with(to_transfer(second_order()), "to_transfer gives a value", [&](const auto& g) {
        const auto& e = g.entries.front();
        t.expect(near(e.num.at(0), 1) && near(e.den.at(0), 2) && near(e.den.at(1), 3) &&
                     near(e.den.at(2), 1),
                 "1 / (s^2 + 3 s + 2)");
    });
    t.with(poles(second_order()), "poles gives a value", [&](const auto& p) {
        t.expect(p.size() == 2 && near(p[0].real() + p[1].real(), -3) &&
                     near(p[0].real() * p[1].real(), 2),
                 "poles -1 and -2");
    });
    t.with(tf({6, 5, 1}, {0, 2, 3, 1}).and_then([&](const auto& value) { return to_zpk(value); }), "tf gives a value", [&](const auto& zpk) {  // (s+2)(s+3) / s(s+1)(s+2)
        t.expect(zpk.zeros.size() == 2 && zpk.poles.size() == 3 && near(zpk.gain, 1), "zpk");
        t.with(to_transfer(zpk), "to_transfer gives a value", [&](const auto& back) {
            t.expect(near(back.num.at(0), 6, 1e-9) && near(back.den.at(3), 1), "and back");
        });
    });
    t.expect_that(tf({0, 0, 1}, {1, 1}), [&](const auto& value) { return !to_state_space(value).has_value(); }, "improper");
    // Transmission zeros of a two by two system (scipy.linalg.eigvals of the pencil).
    t.with(zeros(three_state()), "zeros gives a value", [&](const auto& z) {
        t.expect(z.size() == 1 && near(z.at(0).real(), -3.5) && near(z.at(0).imag(), 0),
                 "transmission zero");
    });
    // Zeros of a fast system with a small direct term: D is not zero beside |A|.
    t.with(make_state_space(matrix({{-1e6, 0}, {0, -3e6}}), matrix({{1e3}, {1e3}}),
                                       matrix({{1e3, 1e3}}), matrix({{1e-3}})), "make_state_space gives a value", [&](const auto& fast) {
        t.with(zeros(fast), "zeros gives a value", [&](auto q) {
            std::ranges::sort(q, {}, [](const auto& v) { return v.real(); });
            const double sum = -4e6 - 2e9;
            const double product = 3e12 + 4e15;
            const double large = 0.5 * (sum - std::sqrt(sum * sum - 4 * product));
            t.expect(q.size() == 2 && std::abs(q.at(0).real() / large - 1) < 1e-9 &&
                         std::abs(q.at(1).real() / (product / large) - 1) < 1e-9,
                     "fast zeros");
        });
    });
    // A MIMO transfer matrix realized and read back.
    t.with(zip_results(tf({1}, {1, 1}), tf({1}, {2, 1}), tf({3}, {2, 1})), "tf gives a value", [&](const auto& made) {
        const auto& [first, second, third] = made;
        const TransferMatrix m{.outputs = 2, .inputs = 2,
                               .entries = {first, second, first,
                                           third}};
        t.with(to_state_space(m), "to_state_space gives a value", [&](const auto& s) {
            for (const double w : {0.0, 0.7, 5.0}) {
                t.with(frequency_response(s, w), "frequency_response gives a value", [&](const auto& h) {
                    for (std::size_t k = 0; k < 4; ++k) {
                        t.with(evaluate(m.entries.at(k), {0, w}), "evaluate gives a value", [&](const auto& want) {
                            t.expect(std::abs(h.at(k) - want) < 1e-10, "realization of a matrix");
                        });
                    }
                });
            }
        });
    });
}

auto structure(TestContext& t) -> void {
    // Modes: -1 both, -2 controllable only, -3 observable only, -4 neither.
    t.with(make_state_space(
                 matrix({{-1, 0, 0, 0}, {0, -2, 0, 0}, {0, 0, -3, 0}, {0, 0, 0, -4}}),
                 matrix({{1}, {1}, {0}, {0}}), matrix({{1, 0, 1, 0}}), matrix({{0}})), "make_state_space gives a value", [&](auto s) {
        t.with(kalman_decomposition(s), "kalman_decomposition gives a value", [&](const auto& k) {
            t.expect(k.controllable_observable == 1 && k.controllable_unobservable == 1 &&
                         k.uncontrollable_observable == 1 && k.uncontrollable_unobservable == 1,
                     "one mode in each block");
            t.expect(near(k.system.a.at(0, 0), -1) && near(k.system.a.at(1, 1), -2) &&
                         near(k.system.a.at(2, 2), -3) && near(k.system.a.at(3, 3), -4),
                     "the modes in the stated order");
        });
        t.with(controllability(s), "controllability gives a value", [&](const auto& value) {
            t.expect_eq(value.rank, std::size_t{2}, "controllable subspace");
        });
        t.with(observability(s), "observability gives a value", [&](const auto& value) {
            t.expect_eq(value.rank, std::size_t{2}, "observable subspace");
        });
        t.with(minimal_realization(s), "minimal_realization gives a value", [&](const auto& m) {
            t.expect(m.removed == 3 && near(m.system.a.at(0, 0), -1), "minimal");
        });
    });
    // What the first reduction leaves of A is rounding noise: the second must not count it.
    t.with(make_state_space(matrix({{2, 2, 2}, {-2, -2, -2}, {2, 2, 2}}),
                                        matrix({{1, 0}, {-1, -1}, {0, 1}}),
                                        matrix({{0, 1, 1}, {0, 0, 0}}), zeros(2, 2)), "make_state_space gives a value", [&](const auto& noisy) {
        t.with(minimal_realization(noisy), "minimal_realization gives a value", [&](const auto& value) {
            t.expect_eq(value.system.a.rows, std::size_t{1}, "noise");
        });
    });
    t.with(controllability_matrix(second_order()), "controllability_matrix gives a value", [&](const auto& value) {
        close(t, value, {{0, 1}, {1, -3}}, "[B AB]");
    });
    t.with(observability_matrix(second_order()), "observability_matrix gives a value", [&](const auto& value) {
        close(t, value, {{1, 0}, {0, 1}}, "[C; CA]");
    });
    t.with(make_state_space(matrix({{1, 1e6}, {1e-6, 2}}), matrix({{1e3}, {1e-3}}),
                                        matrix({{1e-3, 1e3}}), matrix({{0}})), "make_state_space gives a value", [&](const auto& badly) {
        t.with(balance(badly), "balance gives a value", [&](const auto& balanced) {
            t.expect(std::abs(balanced.system.a.at(0, 1)) < 10 && std::abs(balanced.system.a.at(1, 0)) < 10,
                     "balanced");
        });
    });
}

auto connections(TestContext& t) -> void {
    t.with(tf({1}, {1, 1}), "tf gives a value", [&](const auto& g) {
        t.with(tf({2}, {1}).and_then([&](const auto& value) { return feedback(g, value); }), "tf gives a value", [&](const auto& loop) {
            t.expect(near(loop.num.at(0), 1) && near(loop.den.at(0), 3) && near(loop.den.at(1), 1),
                     "1 / (s + 3)");
        });
        t.with(zip_results(to_state_space(g), tf({2}, {1}).and_then([&](const auto& value) { return to_state_space(value); })), "to_state_space and tf give values", [&](const auto& made) {
            const auto& [first, second] = made;
            const auto state = feedback(first, second);
            t.expect(state && near(state->a.at(0, 0), -3), "the same in state space");
        });
        t.expect_that(tf({1}, {1}, 0, 1.0), [&](const auto& value) { return !feedback(value, g).has_value(); }, "a delay in the loop");
        t.with(parallel(g, g), "parallel gives a value", [&](const auto& p) {
            t.expect_that(evaluate(p, {0, 0}), [&](const auto& value) { return near(value.real(), 2); }, "parallel");
        });
    });
    t.with(pade(0.5, 6), "pade gives a value", [&](const auto& q) {
        t.expect_that(evaluate(q, {0, 2}), [&](const auto& value) { return std::abs(value - std::polar(1.0, -1.0)) < 1e-12; }, "Pade");
    });
    // A discrete delay of two steps becomes two states.
    t.with(make_state_space(matrix({{0.5}}), matrix({{1}}), matrix({{1}}), matrix({{0}}), 1.0), "make_state_space gives a value", [&](auto d) {
        d.input_delay = {2.0};
        t.with(absorb_delays(d), "absorb_delays gives a value", [&](const auto& a) {
            t.expect_eq(a.a.rows, std::size_t{3}, "two more states");
            const std::vector<double> at{0, 1, 2, 3, 4};
            t.with(zip_results(step_response(a, at), step_response(d, at)), "step_response gives a value", [&](const auto& made) {
                const auto& [r, r2] = made;
                t.expect(r.outputs == r2.outputs && r.outputs.at(3, 0) == 1.0 && r.outputs.at(4, 0) == 1.5,
                         "delayed step");
            });
        });
    });
}

auto discretization(TestContext& t) -> void {
    using D = Discretization;
    t.with(c2d(second_order(), 0.1, D::zero_order_hold), "c2d gives a value", [&](const auto& zoh) {
        close(t, zoh.a, {{0.9909440829939373, 0.0861066649579777},
                         {-0.17221332991595545, 0.7326240881200041}}, "zoh A (scipy)");
        close(t, zoh.b, {{0.004527958503031356}, {0.08610666495797772}}, "zoh B");
    });
    t.with(c2d(second_order(), 0.1, D::first_order_hold), "c2d gives a value", [&](const auto& foh) {
        close(t, foh.b, {{0.008412820361438164}, {0.0737335293377508}}, "foh B (scipy)");
        close(t, foh.d, {{0.0015472976646410844}}, "foh D");
    });
    t.with(c2d(second_order(), 0.1, D::tustin), "c2d gives a value", [&](const auto& tustin) {
        close(t, tustin.a, {{0.9913419913419913, 0.08658008658008659},
                            {-0.17316017316017318, 0.7316017316017317}}, "Tustin A (scipy)");
        close(t, tustin.c, {{0.9956709956709957, 0.0432900432900433}}, "Tustin C");
        close(t, tustin.d, {{0.0021645021645021654}}, "Tustin D");
        t.with(d2c(tustin), "d2c gives a value", [&](const auto& value) {
            close(t, value.a, {{0, 1}, {-2, -3}}, "inverse Tustin", 1e-11);
        });
        // Prewarping: exact at the chosen frequency.
        t.with(tf({1}, {1, 0.2, 1}), "tf gives a value", [&](const auto& g) {
            t.with(c2d(g, 0.5, D::tustin, 1.0), "c2d gives a value", [&](const auto& w) {
                t.expect_that(zip_results(evaluate(w, std::polar(1.0, 0.5)), evaluate(g, {0, 1})), [&](const auto& made) {
                    const auto& [first, second] = made;
                    return std::abs(first - second) < 1e-12;
                }, "prewarped");
            });
        });
    });
    // Matched: 1 / (s + 1) has no zero left to add, the gain at 0 is 1.
    t.with(tf({1}, {1, 1}).and_then([&](const auto& value) { return c2d(value, 0.2, D::matched); }), "tf gives a value", [&](const auto& m) {
        t.expect(near(-m.den.at(0), std::exp(-0.2)) && near(m.num.at(0), 1 - std::exp(-0.2)),
                 "matched first order");
    });
    // An integrator: the gain matches K / s, that is dt / (z - 1).
    t.with(tf({3}, {0, 1}).and_then([&](const auto& value) { return c2d(value, 0.2, D::matched); }), "tf gives a value", [&](const auto& i) {
        t.expect(near(i.num.at(0), 0.6) && near(i.den.at(0), -1), "matched integrator");
    });
    t.with(tf({1}, {1, 1}).and_then([&](const auto& value) { return c2d(value, 0.2, D::zero_order_hold); }), "tf gives a value", [&](const auto& h) {
        t.expect(near(h.num.at(0), 1 - std::exp(-0.2)), "zoh of a transfer function");
    });
}

auto responses(TestContext& t) -> void {
    // y'' + 0.6 y' + y = 1.
    t.with(tf({1}, {1, 0.6, 1}).and_then([&](const auto& value) { return to_state_space(value); }), "tf gives a value", [&](const auto& s) {
        std::vector<double> at;
        for (int i = 0; i <= 3000; ++i) {
            at.push_back(0.01 * i);
        }
        t.with(step_response(s, at), "step_response gives a value", [&](const auto& r) {
            t.expect(near(r.outputs.at(100, 0), 0.3814165382879297, 1e-12) &&
                         near(r.outputs.at(500, 0), 1.057276067863431, 1e-12),
                     "step (scipy)");
            std::vector<double> y;
            for (std::size_t k = 0; k < at.size(); ++k) {
                y.push_back(r.outputs.at(k, 0));
            }
            t.with(step_info(at, y, 1.0), "step_info gives a value", [&](const auto& info) {
                t.expect(near(info.overshoot_percent, 100 * std::exp(-0.3 * pi / std::sqrt(0.91)), 1e-4),
                         "overshoot, closed form");
                t.expect(near(info.peak_time, pi / std::sqrt(0.91), 3e-3), "peak time");
                t.expect(info.rise_time && *info.rise_time > 1.0 && *info.rise_time < 1.5, "rise time");
                t.expect(info.settling_time && *info.settling_time > 10 && *info.settling_time < 13,
                         "settling time");
            });
        });
    });
    // Closed forms for 1 / (s + 2).
    t.with(tf({1}, {2, 1}).and_then([&](const auto& value) { return to_state_space(value); }), "tf gives a value", [&](const auto& first) {
        const std::vector<double> times{0.0, 0.3, 1.7};
        t.with(zip_results(impulse_response(first, times), ramp_response(first, times)), "impulse_response and ramp_response give values", [&](const auto& made) {
            const auto& [impulse, ramp] = made;
            for (std::size_t k = 0; k < times.size(); ++k) {
                const double x = times[k];
                t.expect(near(impulse.outputs.at(k, 0), std::exp(-2 * x)), "impulse");
                t.expect(near(ramp.outputs.at(k, 0), x / 2 - (1 - std::exp(-2 * x)) / 4), "ramp");
            }
        });
        RealMatrix u = zeros(11, 1);
        for (std::size_t k = 0; k <= 10; ++k) {
            u.ref(k, 0) = std::sin(0.1 * static_cast<double>(k));
        }
        t.with(zip_results(simulate(second_order(), u, 0.1, {}, Hold::first_order), simulate(second_order(), u, 0.1)), "simulate gives a value", [&](const auto& made) {
            const auto& [foh, zoh] = made;
            t.expect(near(foh.outputs.at(5, 0), 0.014345100826403608) &&
                         near(foh.outputs.at(10, 0), 0.0788631048471905),
                     "lsim, interpolated (scipy)");
            t.expect(near(zoh.outputs.at(5, 0), 0.010761407658799805) &&
                         near(zoh.outputs.at(10, 0), 0.07016532898162467),
                     "lsim, held (scipy)");
        });
        t.with(dc_gain(second_order()), "dc_gain gives a value", [&](const auto& value) {
            close(t, value, {{0.5}}, "gain at 0");
        });
        t.expect_that(tf({1}, {0, 1}).and_then([&](const auto& value) { return to_state_space(value); }), [&](const auto& got) {
            return !dc_gain(got).has_value();
        }, "integrator");
        auto delayed = first;
        delayed.output_delay = {1.0};
        t.with(step_response(delayed, times), "step_response gives a value", [&](const auto& d) {
            t.expect(d.outputs.at(1, 0) == 0.0 && near(d.outputs.at(2, 0), (1 - std::exp(-1.4)) / 2),
                     "delayed step");
        });
    });
}

auto norms(TestContext& t) -> void {
    const auto s = three_state();
    t.expect(near(h2_norm(s), 1.6078592188390226, 1e-12), "H2 (scipy)");
    t.with(hankel_singular_values(s), "hankel_singular_values gives a value", [&](const auto& h) {
        t.expect(h.size() == 3 && near(h[0], 1.2538040718108547) && near(h[1], 0.1626159722368756) &&
                     near(h[2], 0.0427894709630354),
                 "Hankel singular values (scipy)");
    });
    t.expect_that(hinf_norm(s), [&](const auto& value) { return near(value.norm, 2.5424786852360004, 1e-9); }, "H-infinity (scipy)");
    // 1 / (s^2 + 2 z s + 1): the peak 1 / (2 z sqrt(1 - z^2)) at sqrt(1 - 2 z^2).
    t.with(tf({1}, {1, 0.2, 1}).and_then([&](const auto& value) { return to_state_space(value); }).and_then([&](const auto& got) { return hinf_norm(got); }), "tf gives a value", [&](const auto& peak) {
        t.expect(near(peak.norm, 1 / (0.2 * std::sqrt(0.99)), 1e-8), "resonance");
        t.expect(near(peak.peak_frequency, std::sqrt(0.98), 1e-3), "resonance frequency");
    });
    t.expect_that(tf({1}, {-1, 1}).and_then([&](const auto& value) { return to_state_space(value); }), [&](const auto& got) {
        return !hinf_norm(got).has_value();
    }, "unstable");
    t.expect_that(tf({2, 1}, {1, 1}).and_then([&](const auto& value) { return to_state_space(value); }), [&](const auto& got) {
        return !h2_norm(got).has_value();
    }, "infinite H2");
    // H2 of 1 / (s + a) is 1 / sqrt(2 a).
    t.expect_that(tf({1}, {3, 1}).and_then([&](const auto& value) { return to_state_space(value); }), [&](const auto& got) {
        return near(h2_norm(got), 1 / std::sqrt(6.0));
    }, "first order");
}

auto frequency(TestContext& t) -> void {
    t.with(tf({4}, {0, 2, 3, 1}), "tf gives a value", [&](const auto& g) {  // 4 / (s (s+1) (s+2))
        t.with(margins(g), "margins gives a value", [&](const auto& m) {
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
        });
        t.with(nyquist(g), "nyquist gives a value", [&](const auto& n) {
            t.expect(n.encirclements == 0 && n.closed_loop_unstable == 0, "no encirclement");
        });
    });
    t.with(tf({12}, {0, 2, 3, 1}).and_then([&](const auto& value) { return nyquist(value); }), "tf gives a value", [&](const auto& n2) {
        t.expect(n2.encirclements == 2 && n2.closed_loop_unstable == 2, "two encirclements");
    });
    t.with(tf({2}, {-1, 1}).and_then([&](const auto& value) { return nyquist(value); }), "tf gives a value", [&](const auto& n3) {  // 2 / (s - 1)
        t.expect(n3.encirclements == -1 && n3.open_loop_unstable == 1 && n3.closed_loop_unstable == 0,
                 "one counter-clockwise");
    });
    // k exp(-s) / s is stable exactly for k < pi / 2.
    t.with(tf({1.5}, {0, 1}, 0, 1).and_then([&](const auto& value) { return nyquist(value); }), "tf gives a value", [&](const auto& got) {
        t.expect_eq(got.closed_loop_unstable, 0, "below pi/2");
    });
    t.with(tf({1.65}, {0, 1}, 0, 1).and_then([&](const auto& value) { return nyquist(value); }), "tf gives a value", [&](const auto& got) {
        t.expect_eq(got.closed_loop_unstable, 2, "above pi/2");
    });
    t.with(tf({1}, {0, 1}, 0, 1).and_then([&](const auto& value) { return margins(value); }), "tf gives a value", [&](const auto& d) {
        t.expect(d.gain_margin && near(*d.gain_margin, pi / 2, 1e-9), "delay gain margin");
        t.expect(d.delay_margin && near(*d.delay_margin, pi / 2 - 1, 1e-9), "delay margin");
    });
    // Discrete: k / (z - 1) is stable for 0 < k < 2.
    t.with(tf({0.5}, {-1, 1}, 0.1).and_then([&](const auto& value) { return margins(value); }), "tf gives a value", [&](const auto& z) {
        t.expect(z.closed_loop_stable && z.gain_margin && near(*z.gain_margin, 4.0, 1e-9),
                 "discrete margin");
    });
    t.with(tf({2.5}, {-1, 1}, 0.1).and_then([&](const auto& value) { return nyquist(value); }), "tf gives a value", [&](const auto& got) {
        t.expect_eq(got.closed_loop_unstable, 1,
                    "discrete count");
    });
    // -4.25 (s + 1) / (s + 0.5): a pole crosses through infinity at the gain 1 / 4.25.
    t.with(tf({-4.25, -4.25}, {0.5, 1}).and_then([&](const auto& value) { return margins(value); }), "tf gives a value", [&](const auto& high) {
        t.expect(high.closed_loop_stable && high.lower_gain_margin &&
                     near(*high.lower_gain_margin, 1 / 4.25),
                 "crossover at infinity");
    });
    // Five poles turn the phase by more than a revolution between two frequencies.
    const std::vector<double> far{0.001, 1000.0};
    t.with(tf({1}, {1, 5, 10, 10, 5, 1}).and_then([&](const auto& value) { return bode(value, far); }), "tf gives a value", [&](const auto& five) {
        t.expect(near(five[1].phase_deg, -5 * std::atan(1000.0) * 180 / pi), "over a revolution");
    });
    // Matched with a triple pole keeps the gain at 0.
    t.with(tf({-3}, {0.125, 0.875, 2.25, 2.5, 1}), "tf gives a value", [&](const auto& value) {
        const auto triple = c2d(value, 0.25, Discretization::matched);
        t.expect_that(triple.and_then([&](const auto& value) { return evaluate(value, {1, 0}); }), [&](const auto& got) {
            return near(got.real(), -24, 1e-8);
        }, "matched gain");
    });
    const std::vector<double> w{0.01, 1, 100};
    t.with(tf({1}, {1, 3, 3, 1}).and_then([&](const auto& value) { return bode(value, w); }), "tf gives a value", [&](const auto& b) {  // (s + 1)^-3
        t.expect(near(b[2].phase_deg, -3 * std::atan(100.0) * 180 / pi), "unwrapped past -180");
        t.expect(near(b[1].magnitude_db, -30 * std::log10(2.0)), "magnitude");
    });
    t.with(tf({1}, {1, 1}).and_then([&](const auto& value) { return nichols(value, w); }), "tf gives a value", [&](const auto& nic) {
        t.expect(near(nic[1].phase_deg, -45), "Nichols");
    });
}

auto locus(TestContext& t) -> void {
    // k / (s (s+1) (s+2)): breakaway at -1 + 1/sqrt(3), k = 2 / (3 sqrt(3)); centroid -1.
    const std::vector<double> k{0, 0.1, 0.3849, 1, 6, 20};
    t.with(tf({1}, {0, 2, 3, 1}).and_then([&](const auto& value) { return root_locus(value, k); }), "tf gives a value", [&](const auto& r) {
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
    });
}

auto reduction(TestContext& t) -> void {
    const auto s = three_state();
    t.with(hankel_singular_values(s), "hankel_singular_values gives a value", [&](const auto& full) {
        for (const std::size_t order : {1U, 2U}) {
            t.with(zip_results(balanced_truncation(s, order), singular_perturbation(s, order)), "balanced_truncation and singular_perturbation give values", [&](const auto& made) {
                const auto& [bt, sp] = made;
                double bound = 0;
                for (std::size_t k = order; k < full.size(); ++k) {
                    bound += 2 * full[k];
                }
                t.expect(near(bt.error_bound, bound, 1e-9), "the bound");
                t.with(hankel_singular_values(bt.system), "hankel_singular_values gives a value", [&](const auto& kept) {
                    t.expect(near(kept[0], full[0], 0.05), "keeps the large values");
                });
                t.with(zip_results(dc_gain(sp.system), dc_gain(s)), "dc_gain gives a value", [&](const auto& made) {
                    const auto& [first, second] = made;
                    close(t, first,
                          {{second.at(0, 0), second.at(0, 1)},
                           {second.at(1, 0), second.at(1, 1)}},
                          "residualization keeps the gain at 0", 1e-9);
                });
            });
        }
    });
    t.with(tf({2, 3, 1}, {6, 11, 6, 1.5}).and_then([&](const auto& value) { return to_state_space(value); }), "tf gives a value", [&](const auto& siso) {
        t.with(zip_results(moments(siso, 2), moment_matching(siso, 2)), "moments and moment_matching give values", [&](const auto& made) {
            const auto& [moments_full, mm] = made;
            t.with(moments(mm, 2), "moments gives a value", [&](const auto& moments_small) {
                t.expect(near(moments_small[0], moments_full[0]) && near(moments_small[1], moments_full[1]),
                         "two moments match");
            });
        });
        t.with(zip_results(hankel_singular_values(siso), hankel_reduction(siso, 1)), "hankel_singular_values and hankel_reduction give values", [&](const auto& made) {
            const auto& [hsv, h] = made;
            t.expect_eq(h.system.a.rows, std::size_t{1}, "order 1");
            // The error system's H-infinity norm lies between the Hankel norm and the bound.
            auto minus = h.system;
            for (auto& v : minus.c.values) {
                v = -v;
            }
            for (auto& v : minus.d.values) {
                v = -v;
            }
            t.with(parallel(siso, minus).and_then([&](const auto& value) { return hinf_norm(value); }), "parallel gives a value", [&](const auto& got) {
                const double error = got.norm;
                t.expect(error >= hsv[1] * (1 - 1e-6) && error <= h.error_bound * (1 + 1e-6), "Glover");
            });
        });
    });
    t.expect_that(tf({1}, {-1, 1}).and_then([&](const auto& value) { return to_state_space(value); }), [&](const auto& got) {
        return !balanced_truncation(got, 0).has_value();
    }, "unstable");
}

auto exact(TestContext& t) -> void {
    const auto counts = [&](const RootDistribution& d, std::size_t a, std::size_t b, std::size_t c,
                            std::string_view what) {
        t.expect(d.stable == a && d.marginal == b && d.unstable == c, what);
    };
    // The classic singular cases of the Routh table.
    t.with(root_distribution(big({10, 11, 4, 2, 2, 1})), "root_distribution gives a value", [&](const auto& value) {
        counts(value, 3, 0, 2,
               "zero pivot: s^5+s^4+2s^3+2s^2+11s+10");
    });
    t.with(root_distribution(big({1, 0, 2, 0, 1})), "root_distribution gives a value", [&](const auto& value) {
        counts(value, 0, 4, 0, "(s^2+1)^2");
    });
    t.with(root_distribution(big({0, 0, -1, 0, 1})), "root_distribution gives a value", [&](const auto& value) {
        counts(value, 1, 2, 1, "s^2 (s^2-1)");
    });
    t.with(root_distribution(big({4, 0, 0, 0, 1})), "root_distribution gives a value", [&](const auto& value) {
        counts(value, 2, 0, 2, "s^4+4");
    });
    t.with(root_distribution(big({6, 11, 6, 1})), "root_distribution gives a value", [&](const auto& value) {
        counts(value, 3, 0, 0, "stable cubic");
    });
    t.with(unit_circle_distribution(big({-1, 0, 0, 1})), "unit_circle_distribution gives a value", [&](const auto& value) {
        counts(value, 0, 3, 0, "z^3 = 1");
    });
    t.with(unit_circle_distribution(big({1, 1})), "unit_circle_distribution gives a value", [&](const auto& value) {
        counts(value, 0, 1, 0, "z = -1");
    });
    t.with(unit_circle_distribution(big({-1, 0, 4})), "unit_circle_distribution gives a value", [&](const auto& value) {
        counts(value, 2, 0, 0, "4z^2 - 1");
    });
    t.with(unit_circle_distribution(big({2, -5, 2})), "unit_circle_distribution gives a value", [&](const auto& value) {
        counts(value, 1, 0, 1, "z = 1/2 and 2");
    });

    const ExactTransfer g{.num = big({1}), .den = big({1, 1})};
    t.with(feedback(g, g), "feedback gives a value", [&](const auto& loop) {
        t.expect(loop.num.is_equal(big({1, 1})) && loop.den.is_equal(big({2, 2, 1})), "exact loop");
    });
    t.with(parallel(g, g).and_then([&](const auto& value) { return reduce(value); }), "parallel gives a value", [&](const auto& both) {
        t.expect(both.num.is_equal(big({2})) && both.den.is_equal(big({1, 1})), "reduced");
    });
    t.with(series(g, g).and_then([&](const auto& value) { return to_state_space(value); }), "series gives a value", [&](const auto& state) {
        t.with(to_transfer(state), "to_transfer gives a value", [&](const auto& back) {
            t.expect(back.num.is_equal(big({1})) && back.den.is_equal(big({1, 2, 1})), "exact round trip");
        });
        t.with(controllability_rank(state), "controllability_rank gives a value", [&](const auto& value) {
            t.expect_eq(value, std::size_t{2}, "rank");
        });
        t.with(observability_rank(state), "observability_rank gives a value", [&](const auto& value) {
            t.expect_eq(value, std::size_t{2}, "rank");
        });
    });
    // (s + 1) / (s + 1)^2 has one mode to remove.
    const auto redundant = to_state_space(ExactTransfer{.num = big({1, 1}), .den = big({1, 2, 1})});
    t.with(redundant.and_then([&](const auto& value) { return minimal_realization(value); }), "redundant gives a value", [&](const auto& small) {
        t.expect_eq(small.a.rows(), std::size_t{1}, "minimal");
        t.expect_that(to_double(small), [&](const auto& value) { return near(value.a.at(0, 0), -1); }, "the mode left");
    });
    t.expect_that(to_double(g), [&](const auto& value) { return near(value.den.at(0), 1); }, "to double");
}

auto symbolic(TestContext& t) -> void {
    const auto k = Expr::symbol("k");
    const auto n = [](std::int64_t v) { return Expr::integer(v); };
    // s^3 + 3 s^2 + 2 s + k is stable exactly for 0 < k < 6.
    const std::vector<Expr> c{k, n(2), n(3), n(1)};
    t.with(routh_table(c), "routh_table gives a value", [&](const auto& table) {
        t.expect_eq(table.first_column.size(), std::size_t{4}, "rows");
        for (const double v : {-1.0, 0.5, 5.9, 6.1}) {
            const bool stable = std::ranges::all_of(table.first_column, [&](const Expr& e) {
                return eval_double(e, "k", v).value_or(std::nan("")) > 0;
            });
            t.expect_eq(stable, v > 0 && v < 6, "the range of k");
        }
    });
    // z^2 + a z + 1/4 ... z - a is stable exactly for |a| < 1.
    const std::vector<Expr> d{Expr::product({n(-1), k}), n(1)};
    t.with(jury_table(d), "jury_table gives a value", [&](const auto& jury) {
        for (const double v : {-1.5, -0.5, 0.9, 1.5}) {
            t.with(zip_results(eval_double(jury.first_column.at(0), "k", v), eval_double(jury.first_column.at(1), "k", v)), "eval_double gives a value", [&](const auto& made) {
                const auto& [a, b] = made;
                t.expect_eq(a * b > 0, std::abs(v) < 1, "Jury");
            });
        }
    });
    t.expect(!routh_table(std::vector<Expr>{n(1), n(0), n(1)}).has_value(), "zero pivot");
}

auto hostile(TestContext& t) -> void {
    t.expect(!make_transfer({1}, {0, 0}).has_value(), "zero denominator");
    t.expect(!make_state_space(zeros(2, 2), zeros(1, 1), zeros(1, 2), zeros(1, 1)).has_value(),
             "shapes");
    t.expect_that(zip_results(tf({1}, {1, 1}), tf({1}, {1, 1}, 0.1)), [&](const auto& made) {
        const auto& [first, second] = made;
        return !series(first, second).has_value();
    }, "mixed time");
    t.with(tf({1}, {1}), "tf gives a value", [&](const auto& one) {
        t.expect_that(tf({-1}, {1}), [&](const auto& value) { return !feedback(one, value).has_value(); }, "no solution of the algebraic loop");
    });
    t.expect_that(tf({6}, {0, 2, 3, 1}), [&](const auto& value) { return !nyquist(value).has_value(); }, "through -1");
    t.with(make_state_space(zeros(0, 0), zeros(0, 1), zeros(1, 0), matrix({{2}})), "make_state_space gives a value", [&](const auto& s) {
        t.expect_that(to_transfer(s), [&](const auto& value) { return near(value.entries.front().num.at(0), 2); }, "static gain");
    });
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
