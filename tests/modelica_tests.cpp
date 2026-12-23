// Tests for nimblecas.modelica: models of the subset against closed forms, and refusals.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.simulation;
import nimblecas.modelica;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto final_of(TestContext& t, std::string_view source, double end, std::string_view name)
    -> double {
    const auto model = import_modelica(source);
    t.expect(model.has_value(), model ? "" : model.error().message);
    if (!model) {
        return std::nan("");
    }
    const auto run = simulate(*model, end);
    t.expect(run.has_value(), run ? "" : run.error().message);
    if (!run) {
        return std::nan("");
    }
    const auto values = series(*run, name);
    t.expect(values.has_value(), std::string(name));
    return values ? values->back() : std::nan("");
}

constexpr std::string_view kCircuit = R"(
// A resistor and a capacitor charged by a source.
connector Pin
  Real v;
  flow Real i;
end Pin;

model Resistor
  parameter Real R = 1 "ohm";
  Pin p, n;
equation
  p.v - n.v = R * p.i;
  p.i + n.i = 0;
end Resistor;

model Capacitor
  parameter Real C = 1;
  Pin p, n;
  Real v(start = 0, fixed = true, unit = "V");
equation
  v = p.v - n.v;
  C * der(v) = p.i;
  p.i + n.i = 0;
end Capacitor;

model Source
  parameter Real E = 1;
  Pin p, n;
equation
  p.v - n.v = E;
  p.i + n.i = 0;
end Source;

model Ground
  Pin p;
equation
  p.v = 0;
end Ground;

model RC "the imported one"
  parameter Real r = 2e3;
  Resistor res(R = r);
  Capacitor cap(C = 1 / r);
  Source src(E = 5);
  Ground g;
equation
  connect(src.p, res.p);
  connect(res.n, cap.p);
  connect(cap.n, src.n);
  connect(src.n, g.p) annotation(Line(points = {{0, 0}, {1, 1}}));
  annotation(experiment(StopTime = 2));
end RC;
)";

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.modelica")
        .test("a flat model",
              [](TestContext& t) {
                  // x'' = -w^2 x with x(0) = 1: x = cos(w t).
                  constexpr std::string_view text = R"(
model Oscillator
  constant Real w = 3;
  Real x(start = 1, fixed = true), v(start = 0, fixed = true);
equation
  der(x) = v;
  der(v) = -w^2 * x;
end Oscillator;)";
                  t.expect(std::abs(final_of(t, text, 2, "Oscillator.x") - std::cos(6.0)) < 1e-6,
                           "cosine");
                  // Precedence: -2^2 = -4, 1 - 2 - 3 = -4, 8 / 4 / 2 = 1.
                  constexpr std::string_view order = R"(
model P
  Real a, b, c;
equation
  a = -2^2;
  b = 1 - 2 - 3 + time;
  c = 8 / 4 / 2 * sqrt(abs(-16)) "description";
end P;)";
                  t.expect(final_of(t, order, 1, "P.a") == -4 && final_of(t, order, 1, "P.b") == -3 &&
                               final_of(t, order, 1, "P.c") == 4,
                           "precedence");
              })
        .test("connectors and connect",
              [](TestContext& t) {
                  // v = 5 (1 - exp(-t / (R C))), R C = 1.
                  const double v = final_of(t, kCircuit, 2, "cap.v");
                  t.expect(std::abs(v - 5 * (1 - std::exp(-2.0))) < 1e-6, std::format("{}", v));
              })
        .test("signals",
              [](TestContext& t) {
                  // y = integral of 2 t.
                  constexpr std::string_view text = R"(
model Ramp
  parameter Real k = 1;
  output Real y;
equation
  y = k * time;
end Ramp;
model Sum
  input Real u;
  output Real y(start = 0, fixed = true);
equation
  der(y) = u;
end Sum;
model Top
  Ramp r(k = 2);
  Sum s;
equation
  connect(r.y, s.u);
end Top;)";
                  t.expect(std::abs(final_of(t, text, 3, "s.y") - 9) < 1e-6, "integral");
                  t.expect(import_modelica(text, "Sum").has_value() == false, "interface refused");
              })
        .test("arrays, loops, records and functions",
              [](TestContext& t) {
                  // A chain of three first-order lags: x1' = -x1, xk' = x(k-1) - xk from
                  // (1, 0, 0), so x3 = t^2 / 2 exp(-t).
                  constexpr std::string_view chain = R"(
model Chain
  constant Real n = 3;
  Real x[n](start = {1, 0, 0}, each fixed = true);
equation
  der(x[1]) = -x[1];
  for i in 2:n loop
    der(x[i]) = x[i - 1] - x[i];
  end for;
end Chain;)";
                  t.expect(std::abs(final_of(t, chain, 2, "Chain.x[3]") - 2 * std::exp(-2.0)) <
                               1e-7,
                           "chain");
                  // A record of a position and a speed, and a function with a local value:
                  // p' = v, v' = -spring(p, 4) = -4 p, so p = cos 2t.
                  constexpr std::string_view parts = R"(
record State
  Real p(start = 1, fixed = true);
  Real v(start = 0, fixed = true);
end State;
function square
  input Real a;
  output Real y;
algorithm
  y := a * a;
end square;
function spring
  input Real x;
  input Real w;
  output Real f;
protected
  Real k;
algorithm
  k := square(w);
  f := k * x;
  f := f + 0 * x;
end spring;
model Swing
  parameter Real w[2] = {2, 7};
  State s;
equation
  der(s.p) = s.v;
  der(s.v) = -spring(s.p, w[1]);
end Swing;)";
                  t.expect(std::abs(final_of(t, parts, 2, "Swing.s.p") - std::cos(4.0)) < 1e-7,
                           "record and function");
              })
        .test("what is outside is refused",
              [](TestContext& t) {
                  const auto refused = [&](std::string_view text, MathError code,
                                           std::string_view line) {
                      const auto m = import_modelica(text);
                      t.expect(!m && m.error().code == code &&
                                   m.error().message.starts_with(line),
                               std::format("{}: {}", text,
                                           m ? "accepted" : m.error().message));
                  };
                  const auto no = MathError::not_implemented;
                  const auto bad = MathError::domain_error;
                  refused("model A Real x;\nequation\nwhen x > 0 then end when; end A;", no,
                          "line 3:");
                  refused("model A Real x; equation x = if time > 1 then 1 else 0; end A;", no,
                          "line 1:");
                  refused("model A Real x[3, 3]; end A;", bad, "line 1:");
                  refused("model A Real x[2](start = 1); end A;", bad, "line 1:");
                  refused("model A Real x[0]; end A;", bad, "line 1:");
                  refused("model A Real x[2]; equation x[3] = 1; end A;", bad, "line 1:");
                  refused("model A Real x[2]; equation for i in 2:1 loop x[i] = 1; end for; end A;",
                          no, "line 1:");
                  refused("function f input Real a; output Real y; algorithm y := y; end f;\n"
                          "model A Real x; equation x = f(1); end A;",
                          bad, "line 1:");
                  refused("function f input Real a; output Real y; algorithm y := time; end f;\n"
                          "model A Real x; equation x = f(1); end A;",
                          no, "line 1:");
                  refused("model A Real x; equation x = g(1); end A;", no, "line 1:");
                  // 2 a is computed when B is read: changing a would leave it behind.
                  refused("model B parameter Real a = 1; parameter Real b = 2 * a; Real x;\n"
                          "equation x = b; end B;\nmodel A B m(a = 3); end A;",
                          no, "line 3:");
                  refused("model A Integer n; end A;", no, "line 1:");
                  refused("model A extends B; end A;", no, "line 1:");
                  refused("model A Modelica.Electrical.Resistor r; end A;", no, "line 1:");
                  refused("model A Resistor r; end A;", no, "line 1:");
                  refused("package P end P;", no, "line 1:");
                  refused("model A Real x; initial equation x = 1; end A;", no, "line 1:");
                  refused("model A Real x; algorithm x := 1; end A;", no, "line 1:");
                  refused("model A Real x(min = 0); equation x = 1; end A;", no, "line 1:");
                  refused("model A Real x; equation x = sign(time); end A;", no, "line 1:");
                  refused("model A Real x; equation x = y; end A;", bad, "line 1:");
                  refused("model A Real x, x; end A;", bad, "line 1:");
                  refused("model A Real x; equation x = 2^3^2; end A;", bad, "line 1:");
                  refused("model A parameter Real p; Real x; equation x = p; end A;", bad,
                          "line 1:");
                  refused("model A Real x; equation x = 1 end A;", bad, "line 1:");
                  refused("model A Real x; equation x = 1; end B;", bad, "line 1:");
                  refused("", bad, "line 1:");
                  refused("model A /* x", bad, "line 1:");
                  std::string deep = "model A Real x; equation x = ";
                  deep.append(5000, '(');
                  refused(deep, no, "line 1:");
              })
        .run();
}
