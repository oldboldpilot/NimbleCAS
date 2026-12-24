// Tests for nimblecas.control_design. Reference values: scipy 1.16.3 (scipy.linalg
// solve_continuous_are and solve_discrete_are, scipy.optimize.minimize with SLSQP,
// scipy.integrate.quad), and closed forms derived by hand, named at each case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.linear_systems;
import nimblecas.control_design;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::design;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(const Result<double>& a, const Result<double>& b, double tol = 1e-10) -> bool {
    return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= tol * std::max(1.0, std::abs(y)); })).value_or(false);
}

auto matrix(const std::vector<std::vector<double>>& rows) -> RealMatrix {
    return lti::from_rows(rows).value_or(RealMatrix{});
}

auto close(TestContext& t, const RealMatrix& a, const std::vector<std::vector<double>>& b,
           std::string_view what, double tol = 1e-10) -> void {
    const auto want = matrix(b);
    bool ok = a.rows() == want.rows() && a.cols() == want.cols() && a.entries().size() == want.entries().size();
    if (ok) {
        ok = std::ranges::equal(a.entries(), want.entries(),
                                [tol](double x, double y) { return near(x, y, tol); });
    }
    t.expect(ok, what);
}

auto plant(const std::vector<std::vector<double>>& a, const std::vector<std::vector<double>>& b,
           const std::vector<std::vector<double>>& c, double dt = 0.0) -> StateSpace {
    const auto am = matrix(a);
    const auto bm = matrix(b);
    const auto cm = matrix(c);
    return lti::make_state_space(am, bm, cm, lti::zeros(cm.rows(), bm.cols()), dt).value_or(StateSpace{});
}

auto at(const Expr& e, const std::unordered_map<std::string, double>& values) -> double {
    return eval_double(e, values).value_or(std::numeric_limits<double>::quiet_NaN());
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.control_design")
        .test("Riccati equations (scipy)",
              [](TestContext& t) {
                  const auto a = matrix({{0, 1}, {2, -1}});
                  const auto b = matrix({{0}, {1}});
                  const auto q = matrix({{1, 0}, {0, 0.5}});
                  const auto r = matrix({{2}});
                  t.with(care(a, b, q, r), "care gives a value", [&](const auto& c) {
                      close(t, c.x, {{17.071630822821888, 8.242640687119287},
                                     {8.242640687119287, 4.162025863989631}}, "care x");
                      close(t, c.gain, {{4.121320343559644, 2.081012931994815}}, "care gain");
                  });
                  const auto s = matrix({{0.1}, {0.2}});
                  t.with(care(a, b, q, r, s), "care gives a value", [&](const auto& value) {
                      close(t, value.x,
                            {{17.080976420267962, 8.047288270665511},
                             {8.047288270665511, 3.963534139003528}}, "care with a cross term");
                  });
                  t.with(dare(matrix({{1.1, 0.1}, {0, 0.9}}), b, q, r, s), "dare gives a value", [&](const auto& d) {
                      close(t, d.x, {{25.90631482965659, 4.313296212968039},
                                     {4.313296212968039, 1.64428742547306}}, "dare x");
                      close(t, d.gain, {{1.329375339717055, 0.579314433177155}}, "dare gain");
                  });
                  // x^2 = 1 has the roots 1 and -1; a = 0 wants the positive one.
                  t.with(riccati(matrix({{0}}), matrix({{1}}), matrix({{1}})), "riccati gives a value", [&](const auto& value) {
                      close(t, value, {{1}},
                            "riccati");
                  });
                  // An unstable mode the input does not reach.
                  t.expect(!care(matrix({{1, 0}, {0, -1}}), b, q, r), "no stabilizing solution");
              })
        .test("pole placement",
              [](TestContext& t) {
                  const auto a = matrix({{0, 1}, {0, 0}});
                  const auto b = matrix({{0}, {1}});
                  // (s + 2 - i)(s + 2 + i) = s^2 + 4 s + 5
                  const std::vector<Complex> poles{{-2, 1}, {-2, -1}};
                  t.with(ackermann(a, b, poles), "ackermann gives a value", [&](const auto& value) {
                      close(t, value, {{5, 4}}, "ackermann");
                  });
                  t.with(place(a, b, poles), "place gives a value", [&](const auto& value) {
                      close(t, value.gain, {{5, 4}}, "place");
                  });
                  // Two inputs for two states: m = a - k, the poles repeated once each.
                  const std::vector<Complex> twice{-3, -3};
                  t.with(place(a, lti::identity(2), twice), "place gives a value", [&](const auto& value) {
                      close(t, value.gain, {{3, 1}, {0, 3}},
                            "two inputs");
                  });
                  t.with(observer_gain(a, matrix({{1, 0}}), poles), "observer_gain gives a value", [&](const auto& value) {
                      close(t, value, {{4}, {5}},
                            "observer");
                  });
                  t.expect(!ackermann(matrix({{1, 0}, {0, 2}}), b, poles), "not controllable");
                  t.expect(!place(a, b, twice), "a pole more often than the inputs");
              })
        .test("linear quadratic design",
              [](TestContext& t) {
                  // Double integrator, q = diag(1, 0), r = 1: k = (1, sqrt 2).
                  const auto p = plant({{0, 1}, {0, 0}}, {{0}, {1}}, {{1, 0}});
                  t.with(lqr(p, matrix({{1, 0}, {0, 0}}), matrix({{1}})), "lqr gives a value", [&](const auto& k) {
                      close(t, k.gain, {{1, std::numbers::sqrt2}}, "lqr");
                  });
                  t.with(kalman_gain(matrix({{0, 1}, {2, -1}}), matrix({{1, 0}}),
                                             matrix({{0}, {1}}), matrix({{0.3}}), matrix({{0.1}})), "kalman_gain gives a value", [&](const auto& f) {
                      close(t, f.gain, {{2.208037191512776}, {2.437714119551811}}, "kalman (scipy)");
                  });
                  t.with(lqi(p, lti::identity(3), matrix({{1}})), "lqi gives a value", [&](const auto& i) {
                      t.expect_eq(i.gain.cols(), std::size_t{3}, "integrator state");
                  });
                  // The separation principle: the LQG loop has the poles of both designs.
                  t.with(lqg(p, lti::identity(2), matrix({{1}}), lti::identity(2),
                                     matrix({{1}})), "lqg gives a value", [&](const auto& c) {
                      t.with(lti::feedback(p, c, 1), "feedback gives a value", [&](const auto& loop) {
                          t.with(zip_results(lti::eigenvalues(loop.a), lqr(p, lti::identity(2), matrix({{1}}))), "eigenvalues and lqr give values", [&](const auto& made) {
                              const auto& [got, one] = made;
                              bool found = got.size() == 4;
                              for (const Complex& z : one.closed_loop_poles) {
                                  found = found && std::ranges::any_of(got, [&](Complex g) {
                                              return std::abs(g - z) < 1e-6;
                                          });
                              }
                              t.expect(found, "separation");
                          });
                      });
                  });
              })
        .test("H2 and H-infinity synthesis",
              [](TestContext& t) {
                  // x' = x + w1 + u, z = (x, u), y = x + w2.
                  const GeneralizedPlant p{.a = matrix({{1}}),
                                           .b1 = matrix({{1, 0}}),
                                           .b2 = matrix({{1}}),
                                           .c1 = matrix({{1}, {0}}),
                                           .c2 = matrix({{1}}),
                                           .d12 = matrix({{0}, {1}}),
                                           .d21 = matrix({{0, 1}})};
                  t.with(h2_synthesis(p), "h2_synthesis gives a value", [&](const auto& two) {
                      // Both Riccati equations are x^2 - 2x - 1 = 0, x = 1 + sqrt 2, and
                      // ||.||^2 = tr(b1' x b1) + tr(f' y f) with f = y = x.
                      const double x = 1.0 + std::numbers::sqrt2;
                      t.expect(near(two.norm, std::sqrt(x + x * x * x), 1e-9), "h2 norm");
                  });
                  t.with(hinf_synthesis(p, 1e-6), "hinf_synthesis gives a value", [&](const auto& best) {
                      // The levels of this problem: x = y solves x^2 (1 - 1/g^2) - 2x - 1 = 0, and
                      // the coupling x^2 < g^2 is what binds.
                      const auto excess = [](double g) {
                          const double e = 1.0 - 1.0 / (g * g);
                          return (1.0 + std::sqrt(1.0 + e)) / e - g;
                      };
                      double low = 1.5;
                      double high = 20.0;
                      for (int i = 0; i < 100; ++i) {
                          const double middle = 0.5 * (low + high);
                          (excess(middle) > 0.0 ? low : high) = middle;
                      }
                      t.expect(near(best.gamma, high, 1e-5), "optimal level");
                      t.expect(best.norm <= best.gamma * (1.0 + 1e-6), "achieved");
                      t.expect(!hinf_central(p, high * 0.99), "below the optimum there is none");
                  });
              })
        .test("PID rules and compensators (published formulas)",
              [](TestContext& t) {
                  const Fopdt m{.gain = 2, .time = 10, .delay = 1};
                  // a = K L / T = 0.2
                  t.with(tune_step(m, TuningRule::ziegler_nichols, PidKind::pid), "tune_step gives a value", [&](const auto& zn) {
                      t.expect(near(zn.kp, 6.0) && near(zn.ki, 3.0) && near(zn.kd, 3.0), "z-n");
                  });
                  t.with(tune_step(m, TuningRule::simc, PidKind::pi), "tune_step gives a value", [&](const auto& simc) {
                      t.expect(near(simc.kp, 2.5) && near(simc.ki, 2.5 / 8.0), "simc");
                      t.with(tune_step(m, TuningRule::cohen_coon, PidKind::p), "tune_step gives a value", [&](const auto& cc) {
                          t.expect(near(cc.kp, 5.0 * (1.0 + 0.1 / 3.0)), "cohen-coon");
                      });
                      t.with(tune_step(m, TuningRule::amigo, PidKind::pid), "tune_step gives a value", [&](const auto& amigo) {
                          t.expect(near(amigo.kp, 0.5 * (0.2 + 4.5)) && near(amigo.ki, 2.35 / 4.2),
                                   "amigo");
                      });
                      t.expect(!tune_step(m, TuningRule::simc, PidKind::pid), "simc has no pid");
                  });
                  const auto u = tune_ultimate(10, 4, UltimateRule::tyreus_luyben, PidKind::pi);
                  t.expect_that(u, [&](const auto& value) { return near(value.kp, 3.125) && near(value.ki, 3.125 / 8.8); }, "tyreus-luyben");
                  // A step response of 2 (1 - e^-(t-1)/10): gain 2, T 10, L 1.
                  std::vector<double> times;
                  std::vector<double> output;
                  for (int k = 0; k <= 4000; ++k) {
                      const double s = 0.025 * k;
                      times.push_back(s);
                      output.push_back(s < 1 ? 0.0 : 6.0 * (1.0 - std::exp(-(s - 1) / 10.0)));
                  }
                  t.with(fit_fopdt(times, output, 3.0), "fit_fopdt gives a value", [&](const auto& fit) {
                      t.expect(near(fit.gain, 2.0, 1e-3) && near(fit.time, 10.0, 0.01) &&
                                   near(fit.delay, 1.0, 0.1),
                               "fit");
                  });
                  t.with(lead_lag(45, 3, 2), "lead_lag gives a value", [&](const auto& lead) {
                      t.with(lti::evaluate(lead, {0, 3}), "evaluate gives a value", [&](const auto& at3) {
                          t.expect(near(std::abs(at3), 2.0) && near(std::arg(at3), pi / 4), "lead");
                      });
                  });
                  t.with(lti::make_transfer({1}, {0, 1, 1}), "make_transfer gives a value", [&](const auto& g) {
                      for (const auto kind : {PidKind::pi, PidKind::pid}) {
                          t.with(design_pid(g, 0.5, 45, kind), "design_pid gives a value", [&](const auto& c) {
                              const Complex jw{0, 0.5};
                              t.with(lti::evaluate(g, jw), "evaluate gives a value", [&](const auto& value) {
                                  const Complex loop = (c.kp + c.ki / jw + c.kd * jw) *
                                                       value;
                                  t.expect(near(std::abs(loop), 1.0) && near(std::arg(loop), -0.75 * pi),
                                           "phase margin at the crossover");
                              });
                          });
                      }
                  });
                  t.expect_that(pid_transfer({.kp = 2, .ki = 3}), [&](const auto& value) { return near(value.num.at(0), 3.0); }, "pi");
                  t.expect(!pid_transfer({.kp = 1, .kd = 1}), "improper");
                  t.with(lti::make_transfer({1}, {1, 1}), "make_transfer gives a value", [&](auto slow) {
                      slow.delay = 0.5;
                      t.with(pid_transfer({.kp = 4}).and_then([&](const auto& value) { return smith_predictor(slow, value); }), "pid_transfer gives a value", [&](const auto& smith) {
                          // 4 / (s + 5), delayed
                          t.with(lti::evaluate(smith.nominal, {0, 1}), "evaluate gives a value", [&](const auto& n) {
                              t.expect(std::abs(n - 4.0 / Complex(5, 1) * std::exp(Complex(0, -0.5))) < 1e-9,
                                       "smith nominal");
                          });
                      });
                  });
              })
        .test("badly scaled quadratic programs",
              [](TestContext& t) {
                  // x0 = 1 lies inside its limit 2, whatever the weight of x0.
                  const auto first = solve_qp({.h = matrix({{1e-10, 0}, {0, 1}}),
                                               .f = {-1e-10, -1}, .g = matrix({{1, 0}}),
                                               .bound = {2}, .e = {}, .value = {}});
                  t.expect(first && near(first->x.at(0), 1.0, 1e-6) &&
                               near(first->x.at(1), 1.0, 1e-6),
                           first ? std::format("{}", first->x.at(0)) : "refused");
                  const auto second = solve_qp({.h = matrix({{1e-16, 0}, {0, 1}}),
                                                .f = {-1e-8, -1}, .g = matrix({{1e-8, 0}}),
                                                .bound = {0.5}, .e = {}, .value = {}});
                  t.expect(second && near(second->x.at(0) / 5e7, 1.0, 1e-6),
                           second ? std::format("{}", second->x.at(0)) : "refused");
                  const auto parallel = solve_qp({.h = matrix({{1, 0}, {0, 1}}), .f = {-3, -3},
                                                  .g = matrix({{1, 1}, {1, 1}, {2, 2}}),
                                                  .bound = {2, 2, 4}, .e = {}, .value = {}});
                  t.expect(parallel && near(parallel->x.at(0), 1.0, 1e-6) &&
                               near(parallel->x.at(1), 1.0, 1e-6),
                           parallel ? std::format("{}", parallel->x.at(0)) : "refused");
              })
        .test("quadratic programs and predictive control",
              [](TestContext& t) {
                  // scipy.optimize.minimize, SLSQP
                  const QuadraticProgram qp{.h = matrix({{2, 0.5}, {0.5, 1}}),
                                            .f = {-4, -3},
                                            .g = matrix({{1, 1}, {1, 0}, {-1, 0}, {0, -1}}),
                                            .bound = {1.5, 1, 0, 0},
                                            .e = {},
                                            .value = {}};
                  t.with(solve_qp(qp), "solve_qp gives a value", [&](const auto& s) {
                      t.expect(near(s.x.at(0), 0.875, 1e-7) && near(s.x.at(1), 0.625, 1e-7), "x");
                      t.expect(near(s.objective, -4.140625, 1e-7), "value");
                  });
                  const QuadraticProgram none{.h = matrix({{1}}), .f = {0}, .g = matrix({{1}, {-1}}),
                                              .bound = {-1, -1}, .e = {}, .value = {}};
                  t.expect(!solve_qp(none), "infeasible");
                  // The limit is active and its multiplier is zero.
                  const QuadraticProgram edge{.h = matrix({{1}}), .f = {-1}, .g = matrix({{1}}),
                                              .bound = {1}, .e = {}, .value = {}};
                  t.expect_that(solve_qp(edge), [&](const auto& value) { return near(value.x.at(0), 1.0, 1e-4); }, "degenerate");
                  // Without active limits the first move is the Riccati feedback.
                  const auto p = plant({{1, 0.1}, {0, 1}}, {{0.005}, {0.1}}, {{1, 0}}, 0.1);
                  MpcProblem problem{.model = p, .q = lti::identity(2), .r = matrix({{1}}),
                                     .terminal = {}, .horizon = 5, .input = {}, .state = {}};
                  const std::vector<double> x{1, 0};
                  t.with(lqr(p, problem.q, problem.r), "lqr gives a value", [&](const auto& value) {
                      const auto k = value.gain;
                      t.expect_that(mpc(problem, x), [&](const auto& value) { return near(value.input.at(0), -k.at(0, 0), 1e-7); }, "unconstrained is lqr");
                  });
                  problem.input = {.lower = {-0.2}, .upper = {0.2}};
                  t.expect_that(mpc(problem, x), [&](const auto& value) { return near(value.input.at(0), -0.2, 1e-7); }, "limited");
                  problem.input = {};
                  problem.input_rate = {.lower = {-0.05}, .upper = {0.05}};
                  const std::vector<double> before{0.0};
                  t.expect_that(mpc(problem, x, before), [&](const auto& value) { return near(value.input.at(0), -0.05, 1e-7); }, "rate");
              })
        // Almost unobservable along an unstable direction. The covariance is from the stable eigenvectors of the Hamiltonian
        // matrix, with 60 digits.
        .test("a filter with a covariance of 1e8",
              [](TestContext& t) {
                  const auto found = kalman_gain(matrix({{0, -1.5, 0.5}, {-2, 0.75, 1.5}, {0.5, 0.5, 0.75}}), matrix({{2, 1.5, -1.25}}), lti::identity(3),
                                                 matrix({{2.375, -0.0625, 2}, {-0.0625, 0.625, 0.3125}, {2, 0.3125, 4.375}}), matrix({{3.5625}}), false);
                  t.with(found, "refused", [&](const KalmanGain& k) {
                      t.expect(near(k.covariance.at(0, 0) / 104165163.017, 1.0, 1e-7) && near(k.covariance.at(1, 2) / -36896219.2724, 1.0, 1e-7) &&
                                   near(k.covariance.at(2, 2) / 166392552.721, 1.0, 1e-7),
                               "covariance");
                  });
              })
        // Unstable plants on which the correction of the interior point method goes round in circles. The inputs come from
        // the optimality conditions in rational numbers, over all combinations of active limits.
        .test("predictive control on which the correction cycles",
              [](TestContext& t) {
                  struct Case {
                      std::vector<std::vector<double>> a;
                      std::vector<std::vector<double>> b;
                      std::vector<double> x;
                      double limit;
                      std::vector<double> inputs;
                      double cost;
                  };
                  const std::vector<Case> cases{
                      {{{2, 2.5}, {1, 2.5}}, {{2}, {0}}, {-0.25, 0.25}, 0.375,
                       {-0.375, -0.1637845570924616, 0.10222536196554236, 0.05975504819331464, 0.022581781527210493, 0.003225968789601499},
                       1.472904033043307},
                      {{{-1.5, -3}, {0.5, 3}}, {{1}, {3}}, {-0.75, -0.5}, 0.5,
                       {0.3271031858743358, 0.5, -0.19306777300916714, 0.19062196381695048, -0.009102379013200101, 0.002982480724219176},
                       13.130727170869802},
                      {{{2.5, -3}, {-0.5, -1}}, {{2}, {-2}}, {0.25, -0.5}, 0.625,
                       {-0.3259500227482546, -0.625, 0.2809207765399295, -0.23148571928694664, 0.0387689181533316, -0.011256949975861005},
                       5.171326759484583}};
                  for (const auto& c : cases) {
                      const MpcProblem problem{.model = plant(c.a, c.b, {{1, 0}}, 1.0), .q = lti::identity(2), .r = lti::identity(1),
                                               .terminal = lti::identity(2), .horizon = 6,
                                               .input = {.lower = {-c.limit}, .upper = {c.limit}}, .state = {}};
                      t.with(mpc(problem, c.x), std::format("limit {}", c.limit), [&](const MpcStep& step) {
                          t.expect(std::ranges::equal(step.inputs.entries(), c.inputs, [](double x, double y) { return near(x, y, 1e-9); }), "inputs");
                          t.expect(near(step.cost, c.cost, 1e-9 * c.cost), "cost");
                      });
                  }
              })
        .test("nonlinear design (closed forms)",
              [](TestContext& t) {
                  const auto x = Expr::symbol("x");
                  const auto y = Expr::symbol("y");
                  // x' = y, y' = -sin x + u, output x
                  const AffineSystem pendulum{
                      .states = {"x", "y"},
                      .f = {y, Expr::integer(-1).mul(Expr::apply("sin", {x}))},
                      .g = {Expr::integer(0), Expr::integer(1)},
                      .h = x};
                  t.with(relative_degree(pendulum), "relative_degree gives a value", [&](const auto& r) {
                      t.expect_eq(r.degree, std::size_t{2}, "degree");
                  });
                  const std::unordered_map<std::string, double> p{{"x", 0.7}, {"y", -0.4}};
                  t.with(feedback_linearization(pendulum, Expr::integer(5)), "feedback_linearization gives a value", [&](const auto& u) {
                      t.expect(near(at(u, p), 5.0 + std::sin(0.7)), "linearizing input");
                  });
                  const std::vector<double> c{3};
                  t.with(sliding_mode(pendulum, c, 2.0, 0.5), "sliding_mode gives a value", [&](const auto& s) {
                      // s = 3x + y, u = sin x - 3y - 2 tanh(2 s)
                      t.expect(near(at(s.input, p),
                                    std::sin(0.7) + 1.2 - 2.0 * std::tanh((2.1 - 0.4) / 0.5)),
                               "sliding");
                  });
                  const StrictFeedback chain{.states = {"x", "y"},
                                             .f = {x.pow(Expr::integer(2)), Expr::integer(0)},
                                             .g = {Expr::integer(1), Expr::integer(1)}};
                  const std::vector<double> gains{1, 2};
                  t.with(backstepping(chain, gains), "backstepping gives a value", [&](const auto& b) {
                      // a1 = -x^2 - x, z2 = y - a1, u = -x - 2 z2 + (-2x - 1)(x^2 + y)
                      const double a1 = -0.49 - 0.7;
                      const double z2 = -0.4 - a1;
                      t.expect(near(at(b.input, p), -0.7 - 2 * z2 + (-2.4) * (0.49 - 0.4)),
                               "backstepping");
                  });
                  const AffineSystem deaf{.states = {"x"}, .f = {x}, .g = {Expr::integer(0)}, .h = x};
                  t.expect(!relative_degree(deaf), "the input never appears");
              })
        .test("adaptive control",
              [](TestContext& t) {
                  const Mrac m{.a = matrix({{1}}), .b = matrix({{2}}), .am = matrix({{-2}}),
                               .bm = matrix({{2}}), .q = matrix({{1}})};
                  t.with(simulate_mrac(
                                     m, [](double s) { return std::sin(s) + std::sin(3 * s); }, 60,
                                     7), "simulate_mrac gives a value", [&](const auto& r) {
                      t.expect(r.final_error < 0.02, "follows the model");
                      // The matching gains are (am - a) / b = -1.5 and bm / b = 1.
                      t.expect(near(r.gains.at(6, 0), -1.5, 0.05) && near(r.gains.at(6, 1), 1.0, 0.05),
                               "gains");
                  });
              })
        .test("describing functions (closed forms, scipy quad)",
              [](TestContext& t) {
                  t.expect_that(describing_function([](double v) { return v * v * v; }, 2), [&](const auto& value) { return near(value.real(), 3.0, 1e-9); }, "cubic");
                  const auto sat = [](double v) { return std::clamp(3 * v, -3.0, 3.0); };
                  t.expect_that(describing_function(sat, 2.5), [&](const auto& value) { return near(value.real(), df_saturation(3, 1, 2.5), 1e-8); }, "saturation");
                  const auto relay = [](double v) { return v > 0 ? 2.0 : v < 0 ? -2.0 : 0.0; };
                  t.expect_that(describing_function(relay, 0.3), [&](const auto& value) { return near(value.real(), df_relay(2, 0.3), 1e-6); }, "relay");
                  t.expect(near(df_dead_zone(3, 1, 0.5), 0.0), "inside the dead zone");
                  t.with(df_hysteresis_relay(1, 0.6, 1), "df_hysteresis_relay gives a value", [&](const auto& h) {
                      t.expect(near(h.real(), 3.2 / pi) && near(h.imag(), -2.4 / pi), "hysteresis");
                  });
                  // A relay around 1 / (s (s+1)^2): crossing at w = 1 with gain 2, so a = 2 / pi.
                  t.with(lti::make_transfer({1}, {0, 1, 2, 1}), "make_transfer gives a value", [&](const auto& g) {
                      t.with(limit_cycles(g, [](double a) { return df_relay(1, a); }, 0.01, 100), "limit_cycles gives a value", [&](const auto& cycles) {
                          t.expect(cycles.size() == 1 && near(cycles.front().amplitude, 2 / pi, 1e-6) &&
                                       near(cycles.front().frequency, 1.0, 1e-6),
                                   "limit cycle");
                      });
                  });
              })
        .test("absolute stability and structured singular value",
              [](TestContext& t) {
                  // 1 / (s^2 + s + 1): Re((d + k n) conj(d)) with x = w^2 is x^2 - (1 + k) x + 1 + k,
                  // positive exactly for k < 3.
                  t.with(lti::make_transfer({1}, {1, 1, 1}), "make_transfer gives a value", [&](const auto& g) {
                      t.expect(circle_criterion(g, 0, 2.9) == true, "inside");
                      t.expect(circle_criterion(g, 0, 3.1) == false, "outside");
                      t.expect_that(popov_criterion(g, 100), [&](const auto& value) { return value.satisfied; }, "popov goes further");
                  });
                  t.expect_that(lti::make_transfer({1}, {6, 11, 6, 1}).and_then([&](const auto& value) { return popov_criterion(value, 1000); }), [&](const auto& got) {
                      return !got.satisfied;
                  }, "beyond the linear gain 60");
                  // m = u v^H with two scalar blocks: mu = |u1 v1| + |u2 v2| (by hand).
                  const std::vector<std::vector<Complex>> m{{{0.5, 0.5}, {-1, 1}}, {1, {0, 2}}};
                  const std::vector<std::size_t> blocks{1, 1};
                  t.with(mu_bounds(m, blocks), "mu_bounds gives a value", [&](const auto& mu) {
                      t.expect(near(mu.upper, 2.7071067811865475, 1e-6) &&
                                   near(mu.lower, 2.7071067811865475, 1e-6),
                               "mu");
                  });
              })
        .test("gain scheduling",
              [](TestContext& t) {
                  // x' = p x + u, q = 1, r = 1: k = p + sqrt(p^2 + 1)
                  const std::vector<double> points{0, 1};
                  t.with(schedule_lqr(
                                     [](double p) -> Result<StateSpace> {
                                         return plant({{p}}, {{1}}, {{1}});
                                     },
                                     points, matrix({{1}}), matrix({{1}})), "schedule_lqr gives a value", [&](const auto& s) {
                      const double one = 1.0 + std::numbers::sqrt2;
                      t.with(scheduled_gain(s, 0.25), "scheduled_gain gives a value", [&](const auto& value) {
                          close(t, value, {{0.75 + 0.25 * one}}, "between");
                      });
                      t.with(scheduled_gain(s, 9), "scheduled_gain gives a value", [&](const auto& value) {
                          close(t, value, {{one}}, "outside");
                      });
                  });
              })
        .test("identification of data from a known model",
              [](TestContext& t) {
                  std::vector<double> u;
                  std::vector<double> y;
                  std::vector<double> noisy;
                  std::mt19937 engine(11);
                  std::vector<double> e;
                  for (int k = 0; k < 400; ++k) {
                      u.push_back((engine() % 2 == 0) ? 1.0 : -1.0);
                      e.push_back(0.05 * (static_cast<double>(engine() % 2001) / 1000.0 - 1.0));
                      const auto lag = [&](const std::vector<double>& v, int i) {
                          return k >= i ? v.at(static_cast<std::size_t>(k - i)) : 0.0;
                      };
                      y.push_back(1.5 * lag(y, 1) - 0.7 * lag(y, 2) + lag(u, 1) + 0.5 * lag(u, 2));
                      noisy.push_back(1.5 * lag(noisy, 1) - 0.7 * lag(noisy, 2) + lag(u, 1) +
                                      0.5 * lag(u, 2) + e.back() + 0.6 * lag(e, 1));
                  }
                  t.with(arx(u, y, 2, 2), "arx gives a value", [&](const auto& a) {
                      t.expect(near(a.a.at(0), -1.5, 1e-9) && near(a.a.at(1), 0.7, 1e-9) &&
                                   near(a.b.at(0), 1.0, 1e-9) && near(a.b.at(1), 0.5, 1e-9),
                               "arx");
                  });
                  t.with(armax(u, noisy, 2, 2, 1), "armax gives a value", [&](const auto& m) {
                      t.expect(near(m.a.at(0), -1.5, 0.01) && near(m.b.at(1), 0.5, 0.05) &&
                                   near(m.c.at(0), 0.6, 0.15),
                               "armax");
                  });
                  const auto column = [](const std::vector<double>& v) {
                      return RealMatrix(v.size(), 1, v);
                  };
                  t.with(subspace_identify(column(u), column(y), 2, 6), "subspace_identify gives a value", [&](const auto& s) {
                      t.with(lti::to_transfer(s.system), "to_transfer gives a value", [&](const auto& value) {
                          const auto g = value.entries.at(0);
                          t.expect(near(g.den.at(0), 0.7, 1e-8) && near(g.den.at(1), -1.5, 1e-8) &&
                                       near(g.num.at(0), 0.5, 1e-8) && near(g.num.at(1), 1.0, 1e-8),
                                   "subspace");
                      });
                  });
                  const std::vector<double> w{0.1, 0.3, 1, 2, 5, 10};
                  std::vector<Complex> h;
                  for (const double v : w) {
                      const Complex s2{0, v};
                      h.push_back((2.0 * s2 + 3.0) / (s2 * s2 + s2 + 4.0));
                  }
                  t.with(fit_frequency_response(w, h, 1, 2), "fit_frequency_response gives a value", [&](const auto& f) {
                      t.expect(near(f.num.at(0), 3.0, 1e-9) && near(f.den.at(0), 4.0, 1e-9) &&
                                   near(f.den.at(1), 1.0, 1e-9),
                               "frequency fit");
                  });
              })
        .run();
}
