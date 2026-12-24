// Tests for nimblecas.tensor_algebra.
// @author Olumuyiwa Oluwasanmi
//
// Known answers: hand derivations for the algebra; the Schwarzschild vacuum solution
// (Ricci-flat, Kretschmann scalar 48 M^2 / r^6, K. Schwarzschild 1916 and e.g. Carroll,
// Spacetime and Geometry, ch. 5); maximally symmetric spaces for the curvature identities.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.tensor;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto mul(std::vector<Expr> f) -> Expr { return Expr::product(std::move(f)); }
auto plus(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto pow(const Expr& b, std::int64_t n) -> Expr { return Expr::power(b, num(n)); }
auto neg(const Expr& a) -> Expr { return mul({num(-1), a}); }

auto equals(const Expr& a, const Expr& b) -> bool {
    const auto p = prove_zero(plus({a, neg(b)}));
    return p && *p == Proof::yes;
}

auto is_zero_tensor(const Result<Tensor>& t) -> bool {
    if (!t) {
        return false;
    }
    const auto p = prove_all_zero(t->components());
    return p && *p == Proof::yes;
}

auto at(const Result<Tensor>& t, std::vector<std::size_t> i) -> Expr {
    return t ? t->at(i).value_or(sym("bad index")) : sym("no tensor");
}

using enum Position;

auto diagonal(std::vector<std::string> coords, const std::vector<Expr>& d) -> Metric {
    ExprMatrix g(d.size(), std::vector<Expr>(d.size(), num(0)));
    for (std::size_t i = 0; i < d.size(); ++i) {
        g.at(i).at(i) = d.at(i);
    }
    return Metric{std::move(coords), std::move(g)};
}

auto sphere(const Expr& a) -> Metric {
    return diagonal({"theta", "phi"}, {pow(a, 2), mul({pow(a, 2), pow(fn("sin", sym("theta")), 2)})});
}

auto plane_polar() -> Metric { return diagonal({"r", "phi"}, {num(1), pow(sym("r"), 2)}); }

auto schwarzschild() -> Metric {
    const Expr r = sym("r");
    const Expr f = plus({num(1), mul({num(-2), sym("M"), pow(r, -1)})});
    return diagonal({"t", "r", "theta", "phi"},
                    {neg(f), pow(f, -1), pow(r, 2), mul({pow(r, 2), pow(fn("sin", sym("theta")), 2)})});
}

auto vector2(std::vector<std::string> coords, Position p, Expr a, Expr b) -> Result<Tensor> {
    return Tensor::make(std::move(coords), {p}, {std::move(a), std::move(b)});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.tensor_algebra")
        .test("zero test: proofs, refutations and the undecided",
              [](TestContext& t) {
                  const Expr x = sym("x");
                  const auto is = [&](const Expr& e, Proof p, std::string_view what) {
                      const auto got = prove_zero(e);
                      t.expect(got && *got == p, what);
                  };
                  const Expr s2 = pow(fn("sin", x), 2);
                  const Expr c2 = pow(fn("cos", x), 2);
                  is(plus({s2, c2, num(-1)}), Proof::yes, "sin^2 + cos^2 = 1");
                  is(plus({fn("tan", x), neg(mul({fn("sin", x), pow(fn("cos", x), -1)}))}),
                     Proof::yes, "tan = sin/cos");
                  is(plus({pow(fn("cosh", x), 2), neg(pow(fn("sinh", x), 2)), num(-1)}), Proof::yes,
                     "cosh^2 - sinh^2 = 1");
                  is(plus({fn("sin", neg(x)), fn("sin", x)}), Proof::yes, "sin is odd");
                  // Arguments with coefficients beyond 64 bits (found by the fuzz test on macOS).
                  const Expr big = pow(ratio(-18, 5), 16);
                  for (const std::string name : {"atan", "exp", "abs", "sqrt", "ln", "cosh"}) {
                      const Expr f = fn(name, mul({big, pow(x, 2)}));
                      is(plus({pow(plus({f, num(1)}), 2), neg(pow(f, 2)), mul({num(-2), f}), num(-1)}), Proof::yes, name);
                      const Expr other = fn(name, mul({plus({big, num(1)}), pow(x, 2)}));
                      t.expect(prove_zero(plus({f, neg(other)})) != Proof::yes, "two different large numbers");
                  }
                  const Expr nested = fn("atan", Expr::power(mul({ratio(9, 5), num(-2)}), pow(num(2), 4)));
                  is(plus({pow(plus({nested, num(1)}), 2), neg(pow(nested, 2)), mul({num(-2), nested}), num(-1)}), Proof::yes,
                     "an exponent to be evaluated");
                  is(plus({Expr::power(x, pow(num(2), 2)), neg(pow(x, 4))}), Proof::yes, "x^2^2 = x^4");
                  const Expr high = pow(plus({x, num(1)}), 512);
                  is(plus({pow(plus({high, num(1)}), 2), neg(pow(high, 2)), mul({num(-2), high}), num(-1)}), Proof::yes, "a power too high to expand");
                  is(plus({pow(fn("sin", big), 2), pow(fn("cos", big), 2), num(-1)}), Proof::yes, "at a large number");
                  is(plus({Expr::power(plus({pow(x, 2), num(1)}), ratio(3, 2)),
                           neg(mul({plus({pow(x, 2), num(1)}),
                                    fn("sqrt", plus({pow(x, 2), num(1)}))}))}),
                     Proof::yes, "q^(3/2) = q sqrt(q)");
                  // sqrt(x^2) is |x|, so this is 0 only for x >= 0.
                  is(plus({fn("sqrt", pow(x, 2)), neg(x)}), Proof::no, "sqrt(x^2) is not x");
                  is(plus({s2, num(-1)}), Proof::no, "sin^2 is not 1");
                  // True, but double-angle formulas are outside the normal form.
                  is(plus({fn("sin", mul({num(2), x})),
                           mul({num(-2), fn("sin", x), fn("cos", x)})}),
                     Proof::undecided, "sin 2x is not proved");
                  is(fn("mystery", x), Proof::undecided, "unknown function");
                  // Found by fuzzing: a constant root that is not real still obeys the algebra.
                  const Expr w = fn("sqrt", ratio(-512, 27));
                  is(plus({pow(plus({x, w}), 2), neg(pow(x, 2)), mul({num(-2), x, w}),
                           neg(pow(w, 2))}),
                     Proof::yes, "(x + sqrt(-c))^2");
                  is(Expr::real(0.5), Proof::no, "a nonzero double");
                  is(plus({Expr::real(0.5), Expr::real(-0.5)}), Proof::undecided, "doubles prove nothing");
                  const auto pole = prove_zero(pow(plus({s2, c2, num(-1)}), -1));
                  t.expect(!pole && pole == std::unexpected(MathError::division_by_zero), "1/0");
                  t.expect(to_string_view(Proof::undecided) == "undecided", "names");
              })
        .test("tidy and enclose",
              [](TestContext& t) {
                  const Expr x = sym("x");
                  const auto one = tidy(plus({pow(fn("sin", x), 2), pow(fn("cos", x), 2)}));
                  t.expect(one && *one == num(1), "tidy");
                  const auto same = tidy(x);
                  t.expect(same && *same == x, "nothing to do");
                  const auto v = enclose(mul({x, x}), {{"x", 1.5}});
                  t.expect(v && std::abs(v->value - 2.25) <= v->radius && v->radius < 1e-13, "square");
                  const auto p = enclose(pow(fn("sin", sym("pi")), -1), {});
                  t.expect(!p && p == std::unexpected(MathError::domain_error), "1/sin(pi) is not certified");
                  t.expect(!enclose(fn("mystery", x), {{"x", 1.0}}), "unknown function");
                  const std::vector<std::pair<std::string, Expr>> swap{{"x", sym("y")}, {"y", x}};
                  t.expect(substitute_symbols(plus({x, mul({num(2), sym("y")})}), swap) ==
                               plus({sym("y"), mul({num(2), x})}),
                           "simultaneous substitution");
              })
        .test("construction, limits and indexing",
              [](TestContext& t) {
                  const auto bad = [&](const Result<Tensor>& r, MathError e, std::string_view what) {
                      t.expect(!r && r.error() == e, what);
                  };
                  bad(Tensor::make({"x", "x"}, {up}, {num(1), num(2)}), MathError::domain_error,
                      "repeated coordinate");
                  bad(Tensor::make({}, {}, {num(1)}), MathError::domain_error, "no coordinates");
                  bad(Tensor::make({"x", "y"}, {up}, {num(1)}), MathError::domain_error, "too few");
                  bad(Tensor::zero({"x", "y"}, std::vector<Position>(7, up)), MathError::not_implemented,
                      "rank cap");
                  bad(Tensor::zero({"a", "b", "c", "d", "e", "f", "g", "h"},
                                   std::vector<Position>(5, up)),
                      MathError::not_implemented, "component cap");
                  t.with(Tensor::make({"x", "y"}, {up, down}, {num(1), num(2), num(3), num(4)}), "shape", [&](const auto& m) {
                      t.expect(m.rank() == 2 && m.dimension() == 2 && m.coords().at(1) == "y" &&
                               m.positions().at(1) == down && m.components().size() == 4, "shape");
                      t.expect(at(m, {1, 0}) == num(3), "last index fastest");
                      const std::vector<std::size_t> out{2, 0};
                      t.expect(!m.at(out), "index out of range");
                  });
              })
        .test("algebra",
              [](TestContext& t) {
                  const std::vector<std::string> xy{"x", "y"};
                  t.with(zip_results(vector2(xy, up, num(1), num(2)), vector2(xy, down, num(3), num(5))), "vector2 gives a value", [&](const auto& made) {
                      const auto& [a, b] = made;
                      const auto ab = outer(a, b);
                      t.expect(at(ab, {1, 0}) == num(6), "outer");
                      const auto trace = contract(*ab, 0, 1);
                      t.expect(at(trace, {}) == num(13), "contraction");
                      t.expect_that(outer(a, a), [&](const auto& value) { return !contract(value, 0, 1); }, "two upper indices");
                      t.expect(at(add(a, a), {1}) == num(4), "sum");
                      t.expect(is_zero_tensor(subtract(a, a)), "difference");
                      t.expect(!add(a, b), "positions differ");
                      t.expect(at(scale(a, num(3)), {1}) == num(6), "scalar");
                      t.with(vector2(xy, up, num(3), num(5)), "vector2 gives a value", [&](const auto& value) {
                          const auto aa = outer(a, value);
                          const std::vector<std::size_t> both{0, 1};
                          const auto s = symmetrize(*aa, both);
                          const auto k = antisymmetrize(*aa, both);
                          t.expect(at(s, {0, 1}) == ratio(11, 2) && at(s, {1, 0}) == ratio(11, 2), "sym");
                          t.expect(at(k, {0, 1}) == ratio(-1, 2) && at(k, {1, 0}) == ratio(1, 2), "antisym");
                          t.expect(!symmetrize(*ab, both), "mixed positions");
                          const std::vector<std::size_t> twice{0, 0};
                          t.expect(!symmetrize(*aa, twice), "repeated index");
                      });
                  });
              })
        .test("delta, Levi-Civita and raising",
              [](TestContext& t) {
                  const std::vector<std::string> xyz{"x", "y", "z"};
                  const auto d = kronecker_delta(xyz);
                  t.expect(at(contract(*d, 0, 1), {}) == num(3), "trace of delta");
                  const auto low = levi_civita_symbol(xyz, down);
                  const auto high = levi_civita_symbol(xyz, up);
                  t.expect(at(low, {0, 1, 2}) == num(1) && at(low, {1, 0, 2}) == num(-1) &&
                               at(low, {2, 0, 1}) == num(1) && at(low, {0, 0, 2}) == num(0),
                           "symbol");
                  // eps^abc eps_abc = 3!
                  auto full = outer(*high, *low);
                  for (std::size_t left = 3; left > 0; --left) {
                      full = contract(*full, 0, left);
                  }
                  t.expect(at(full, {}) == num(6), "eps eps");
                  const Metric g = plane_polar();
                  const auto e_low = levi_civita_tensor(g, down, DeterminantSign::positive);
                  const auto e_up = levi_civita_tensor(g, up, DeterminantSign::positive);
                  t.with(e_low, "sqrt g", [&](const auto& e_low_value) {
                      t.expect(equals(at(e_low, {0, 1}), fn("sqrt", pow(sym("r"), 2))), "sqrt g");
                      t.with(raise_index(e_low_value, g, 0), "raise_index gives a value", [&](const auto& value) {
                          const auto raised = raise_index(value, g, 1);
                          t.expect(raised && is_zero_tensor(subtract(*raised, *e_up)), "raising the volume form");
                      });
                  });
                  // Minkowski: eps^{01} = -1.
                  const Metric flat = diagonal({"t", "x"}, {num(-1), num(1)});
                  const auto m_up = levi_civita_tensor(flat, up, DeterminantSign::negative);
                  t.expect(at(m_up, {0, 1}) == num(-1), "Lorentzian sign");
                  t.with(vector2({"r", "phi"}, up, num(1), num(1)), "vector2 gives a value", [&](const Tensor& v) {
                      const auto lowered = lower_index(v, g, 0);
                      t.expect(equals(at(lowered, {1}), pow(sym("r"), 2)), "lower");
                      t.expect(!raise_index(v, g, 0), "already upper");
                      t.expect_that(raise_index(*lowered, g, 0), [&](const auto& value) { return is_zero_tensor(subtract(value, v)); }, "round trip");
                  });
                  const auto gg = metric_tensor(g);
                  const auto gi = inverse_metric_tensor(g);
                  t.expect_that(zip_results(outer(*gi, *gg).and_then([&](const auto& value) { return contract(value, 1, 2); }), kronecker_delta({"r", "phi"})), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return is_zero_tensor(subtract(first, second));
                  }, "g^ab g_bc = delta");
                  const Metric singular = diagonal({"x", "y"}, {num(1), num(0)});
                  t.expect(!inverse_metric_tensor(singular), "singular");
                  const Metric skew{{"x", "y"}, {{num(1), num(1)}, {num(0), num(1)}}};
                  t.expect(!metric_tensor(skew), "not symmetric");
              })
        .test("covariant derivative",
              [](TestContext& t) {
                  const Metric g = sphere(sym("a"));
                  const auto gamma = christoffel_symbols(g);
                  const Expr theta = sym("theta");
                  t.expect(equals(at(gamma, {0, 1, 1}),
                                  neg(mul({fn("sin", theta), fn("cos", theta)}))),
                           "Gamma^theta_phiphi");
                  t.expect_that(metric_tensor(g), [&](const auto& value) { return is_zero_tensor(covariant_derivative(value, g)); }, "nabla g = 0");
                  t.expect_that(inverse_metric_tensor(g), [&](const auto& value) { return is_zero_tensor(covariant_derivative(value, g)); }, "nabla g^-1 = 0");
                  t.with(vector2(g.coords, up, theta, mul({theta, sym("phi")})), "vector2 gives a value", [&](const Tensor& v) {
                      const auto general = covariant_derivative(v, g);
                      const auto old = covariant_derivative_vector(g, {theta, mul({theta, sym("phi")})});
                      for (std::size_t i = 0; i < 2; ++i) {
                          for (std::size_t k = 0; k < 2; ++k) {
                              t.expect(equals(at(general, {i, k}), old->at(i).at(k)), "nimblecas.tensor");
                          }
                      }
                      t.expect(!covariant_derivative(v, plane_polar()), "other coordinates");
                  });
              })
        .test("Lie derivative and Killing fields",
              [](TestContext& t) {
                  const Metric g = sphere(num(1));
                  const Expr theta = sym("theta");
                  const Expr phi = sym("phi");
                  const std::vector<Expr> about_z{num(0), num(1)};
                  const std::vector<Expr> about_x{
                      fn("sin", phi), mul({fn("cot", theta), fn("cos", phi)})};
                  const std::vector<Expr> south{num(1), num(0)};
                  const auto yes = is_killing_field(g, about_z);
                  const auto also = is_killing_field(g, about_x);
                  const auto no = is_killing_field(g, south);
                  t.expect(yes && *yes == Proof::yes, "rotation about z");
                  t.expect(also && *also == Proof::yes, "rotation about x");
                  t.expect(no && *no == Proof::no, "d/dtheta");
                  // (L_X g)_phiphi = 2 sin cos for X = d/dtheta.
                  t.expect(equals(at(killing_residual(g, south), {1, 1}),
                                  mul({num(2), fn("sin", theta), fn("cos", theta)})),
                           "residual");
                  // [x d/dx, d/dx] = -d/dx
                  t.with(vector2({"x", "y"}, up, num(1), num(0)), "vector2 gives a value", [&](const Tensor& w) {
                      const std::vector<Expr> x{sym("x"), num(0)};
                      t.expect(at(lie_derivative(w, x), {0}) == num(-1), "bracket");
                      t.expect(!lie_derivative(w, std::vector<Expr>{num(1)}), "wrong size");
                  });
              })
        .test("curvature of the sphere",
              [](TestContext& t) {
                  const Expr a = sym("a");
                  const Metric g = sphere(a);
                  const auto r = riemann_curvature(g);
                  t.expect(equals(at(r, {0, 1, 0, 1}),
                                  mul({pow(a, 2), pow(fn("sin", sym("theta")), 2)})),
                           "R_0101");
                  t.expect(equals(at(ricci_curvature(g), {0, 0}), num(1)), "Ricci = g / a^2");
                  const auto k = kretschmann_scalar(g);
                  t.expect(k && equals(*k, mul({num(4), pow(a, -4)})), "4 / a^4");
                  t.expect(!weyl_tensor(g), "no Weyl in two dimensions");
              })
        .test("conformally flat: the Weyl tensor of S^2 x R vanishes, S^2 x S^2 does not",
              [](TestContext& t) {
                  const Expr s = pow(fn("sin", sym("theta")), 2);
                  const Metric cylinder = diagonal({"theta", "phi", "z"}, {num(1), s, num(1)});
                  t.expect(is_zero_tensor(weyl_tensor(cylinder)), "three dimensions");
                  const Metric product = diagonal(
                      {"theta", "phi", "u", "v"}, {num(1), s, num(1), pow(fn("sin", sym("u")), 2)});
                  // Ricci = g and R = 4: C_0101 = R_0101 - (g00 R11 + g11 R00)/2 + 4 g00 g11 / 6 = 2 sin^2/3.
                  t.expect(equals(at(weyl_tensor(product), {0, 1, 0, 1}), mul({ratio(2, 3), s})),
                           "S^2 x S^2");
              })
        .test("Schwarzschild",
              [](TestContext& t) {
                  const Metric g = schwarzschild();
                  t.expect(is_zero_tensor(ricci_curvature(g)), "Ricci-flat");
                  const auto k = kretschmann_scalar(g);
                  t.expect(k && equals(*k, mul({num(48), pow(sym("M"), 2), pow(sym("r"), -6)})),
                           "48 M^2 / r^6");
                  const auto w = weyl_tensor(g);
                  const auto r = riemann_curvature(g);
                  t.expect(w && r && is_zero_tensor(subtract(*w, *r)), "Weyl = Riemann");
              })
        .test("parallel transport",
              [](TestContext& t) {
                  const Metric g = sphere(num(1));
                  const Expr s = sym("s");
                  // Along the latitude theta = theta0 with V = (V0(s), V1(s)).
                  const TransportPath path{
                      "s", {sym("theta0"), s}, {fn("V0", s), fn("V1", s)}};
                  const auto eq = parallel_transport(g, path);
                  t.expect(eq && eq->size() == 2, "two equations");
                  if (eq) {
                      const Expr d0 = Expr::apply("Derivative", {fn("V0", s), s});
                      t.expect(equals(eq->at(0),
                                      plus({d0, mul({num(-1), fn("sin", sym("theta0")),
                                                     fn("cos", sym("theta0")), fn("V1", s)})})),
                               "dV0/ds - sin cos V1");
                  }
                  t.expect(!parallel_transport(g, TransportPath{"s", {s}, {s}}), "sizes");
                  t.expect(!parallel_transport(sphere(s), path), "s is already a constant");
              })
        .test("change of coordinates",
              [](TestContext& t) {
                  const Expr r = sym("r");
                  const Expr p = sym("phi");
                  const Metric flat = diagonal({"x", "y"}, {num(1), num(1)});
                  const CoordinateMap polar{{"r", "phi"},
                                            {mul({r, fn("cos", p)}), mul({r, fn("sin", p)})}};
                  const auto g = change_coordinates(flat, polar);
                  t.expect(g && equals(g->g.at(0).at(0), num(1)) && equals(g->g.at(0).at(1), num(0)) &&
                               equals(g->g.at(1).at(1), pow(r, 2)),
                           "polar metric");
                  // The position vector x d/dx + y d/dy is r d/dr.
                  t.with(vector2({"x", "y"}, up, sym("x"), sym("y")), "vector2 gives a value", [&](const Tensor& v) {
                      const auto moved = change_coordinates(v, polar);
                      t.expect(equals(at(moved, {0}), r) && equals(at(moved, {1}), num(0)), "vector");
                      const CoordinateMap flattening{{"a", "b"}, {sym("a"), sym("a")}};
                      const auto none = change_coordinates(v, flattening);
                      t.expect(!none && none == std::unexpected(MathError::domain_error), "singular Jacobian");
                      t.expect(!change_coordinates(v, CoordinateMap{{"a"}, {sym("a")}}), "sizes");
                      const Metric scaled = diagonal({"x", "y"}, {sym("r"), num(1)});
                      t.expect(!change_coordinates(scaled, polar), "r is already a constant");
                      // Old and new names may coincide: the swap of the axes.
                      const CoordinateMap swap{{"x", "y"}, {sym("y"), sym("x")}};
                      const auto w = change_coordinates(v, swap);
                      t.expect(at(w, {0}) == sym("x") && at(w, {1}) == sym("y"), "swap");
                  });
              })
        .run();
}
