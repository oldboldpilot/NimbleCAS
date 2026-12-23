// Fuzz laws for nimblecas.modelica.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.simulation;
import nimblecas.modelica;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

// An expression in time as text, with its value at `t` computed beside it.
struct Written {
    std::string text;
    double value = 0.0;
};

auto expression(std::mt19937_64& engine, double t, int depth) -> Written {
    const auto kind = engine() % (depth > 3 ? 2 : 8);
    if (kind == 0) {
        const auto n = static_cast<int>(engine() % 9 + 1);
        return {std::to_string(n), static_cast<double>(n)};
    }
    if (kind == 1) {
        return {"time", t};
    }
    const Written a = expression(engine, t, depth + 1);
    if (kind == 2) {
        return {"sin(" + a.text + ")", std::sin(a.value)};
    }
    if (kind == 3) {
        return {"(-" + a.text + ")", -a.value};
    }
    const Written b = expression(engine, t, depth + 1);
    if (kind == 4) {
        return {"(" + a.text + " + " + b.text + ")", a.value + b.value};
    }
    if (kind == 5) {
        return {"(" + a.text + " - " + b.text + ")", a.value - b.value};
    }
    if (kind == 6) {
        return {"(" + a.text + " * " + b.text + ")", a.value * b.value};
    }
    return {"(" + a.text + " / (1 + " + b.text + "^2))", a.value / (1 + b.value * b.value)};
}

// What is written means what it says.
auto expression_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const Written e = expression(engine, 1.0, 0);
    const auto model =
        import_modelica("model M Real y; equation y = " + e.text + "; end M;");
    if (!model) {
        return model.error().message + " for " + e.text;
    }
    const auto run = simulate(*model, 1.0, {.samples = 2});
    if (!run) {
        return run.error().message + " for " + e.text;
    }
    const auto y = series(*run, "M.y");
    if (!y || !(std::abs(y->back() - e.value) <= 1e-9 * (1 + std::abs(e.value)))) {
        return "wrong value of " + e.text;
    }
    return fuzz::pass();
}

// A damaged source is taken or refused with a line, the same way twice.
auto damage_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    std::string text =
        "connector Pin Real v; flow Real i; end Pin;\n"
        "model R parameter Real R = 2; Pin p, n; equation p.v - n.v = R*p.i; p.i + n.i = 0; end R;\n"
        "model T parameter Real k = 1; R a(R = k), b; Real x(start = 1, fixed = true);\n"
        "equation der(x) = -k*x; connect(a.p, b.n); /* c */ end T;\n"
        "record S Real q(start = 1); end S; function f input Real a; output Real y; algorithm "
        "y := a; end f;\n"
        "model U parameter Real n[2] = {2, 3}; S s; Real z[n[1]](each start = 0); equation "
        "s.q = f(1); for i in 1:n[1] loop z[i] = s.q + i; end for; end U;\n";
    const std::string_view letters = "()=;,.+-*/^\"ab1 [x\n{}]:sfi";
    for (auto changes = engine() % 4 + 1; changes > 0; --changes) {
        const auto at = static_cast<std::size_t>(engine() % text.size());
        const auto how = engine() % 3;
        if (how == 0) {
            text.erase(at, 1 + engine() % 5);
        } else if (how == 1) {
            text.insert(at, 1, letters.at(engine() % letters.size()));
        } else {
            text.at(at) = letters.at(engine() % letters.size());
        }
    }
    const auto one = import_modelica(text);
    const auto two = import_modelica(text);
    if (one.has_value() != two.has_value()) {
        return "two answers";
    }
    if (!one && !one.error().message.starts_with("line ")) {
        return "no line in: " + one.error().message;
    }
    return fuzz::pass();
}

// A function of one argument is the expression in its place, and a loop over an array is what is
// written out.
auto function_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const Written e = expression(engine, 1.0, 1);
    const auto n = static_cast<int>(engine() % 5 + 1);
    const std::string source = std::format(
        "function twice input Real a; output Real y; algorithm y := a + a; end twice;\n"
        "model M Real x[{0}]; equation x[1] = {1}; for i in 1:{0} - 1 loop\n"
        "x[i + 1] = twice(x[i]) - x[i] + i; end for; end M;",
        std::max(n, 2), e.text);
    const auto model = import_modelica(source);
    if (!model) {
        return model.error().message + " for " + source;
    }
    const auto run = simulate(*model, 1.0, {.samples = 2});
    if (!run) {
        return run.error().message + " for " + source;
    }
    const int size = std::max(n, 2);
    const auto last = series(*run, std::format("M.x[{}]", size));
    const double want = e.value + size * (size - 1) / 2.0;
    if (!last || !(std::abs(last->back() - want) <= 1e-8 * (1 + std::abs(want)))) {
        return "wrong value of " + source;
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.modelica", 200)
        .function("import_modelica", expression_law, seed)
        .function("import_modelica", damage_law, seed)
        .function("import_modelica", function_law, seed)
        .run();
}
