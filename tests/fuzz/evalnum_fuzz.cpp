// Fuzz tests for nimblecas.evalnum.
// @author Olumuyiwa Oluwasanmi
//
// Evaluation is a homomorphism: the value of a sum, product or function of expressions is
// that of their values, and an unbound symbol or unknown function is refused.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

auto homomorphic(const Expr& a, const Expr& b, double x) -> fuzz::Verdict {
    const auto u = eval_double(a, "x", x);
    const auto v = eval_double(b, "x", x);
    if (!u || !v) {
        return fuzz::skip();
    }
    const auto same = [](const Result<double>& got, double want) {
        if (!std::isfinite(want)) {
            return !got.has_value();
        }
        return got && std::abs(*got - want) <= 1e-9 * std::max(1.0, std::abs(want));
    };
    if (!same(eval_double(Expr::sum({a, b}), "x", x), *u + *v) ||
        !same(eval_double(Expr::product({a, b}), "x", x), *u * *v) ||
        !same(eval_double(Expr::apply("sin", {a}), "x", x), std::sin(*u)) ||
        !same(eval_double(Expr::apply("atan2", {a, b}), "x", x), std::atan2(*u, *v))) {
        return "not the combination of the values";
    }
    if (eval_double(Expr::sum({a, Expr::symbol("unbound")}), "x", x) ||
        eval_double(Expr::apply("no_such_function", {a}), "x", x)) {
        return "an unknown name has a value";
    }
    return fuzz::pass();
}

// The function for many points gives the value of eval_double, or a NaN where there is none.
auto compiled_is_the_same(const Expr& a, const Expr& b, double x, double y) -> fuzz::Verdict {
    const std::array<std::string_view, 2> names{"x", "y"};
    for (const Expr& e : {a, Expr::product({a, Expr::symbol("y")}), Expr::power(a, b), Expr::apply("log", {a}), Expr::apply("atan2", {a, b}),
                          Expr::sum({b, Expr::symbol("pi"), Expr::symbol("e")})}) {
        const auto f = compile_double(e, names);
        const auto value = eval_double(e, std::unordered_map<std::string, double>{{"x", x}, {"y", y}});
        const double got = f.transform([&](const auto& g) { return g(std::array{x, y}); }).value_or(std::numeric_limits<double>::quiet_NaN());
        if (value ? value != got : !std::isnan(got)) {
            return std::format("{} rather than {}", got, value.value_or(std::numeric_limits<double>::quiet_NaN()));
        }
    }
    return compile_double(Expr::sum({a, Expr::symbol("unbound")}), names) ? fuzz::Verdict{"an unknown name has a value"} : fuzz::pass();
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("fuzz: nimblecas.evalnum", 500)
        .function("eval_double",
                  [](const Expr& e, double x) { return eval_double(e, "x", x); },
                  fuzz::Arbitrary<Expr>::make(), fuzz::any_real())
        .function("eval_double",
                  [](const Expr& e, double x) {
                      return eval_double(e, std::unordered_map<std::string, double>{{"x", x}});
                  },
                  fuzz::Arbitrary<Expr>::make(), fuzz::any_real())
        .function("compile_double", compiled_is_the_same, fuzz::Arbitrary<Expr>::make(), fuzz::Arbitrary<Expr>::make(),
                  fuzz::any_real(), fuzz::reals(-5.0, 5.0))
        .law("homomorphic", homomorphic, fuzz::Arbitrary<Expr>::make(),
             fuzz::Arbitrary<Expr>::make(), fuzz::reals(-5.0, 5.0))
        .run();
}
