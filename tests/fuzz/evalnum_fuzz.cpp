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
        .law("homomorphic", homomorphic, fuzz::Arbitrary<Expr>::make(),
             fuzz::Arbitrary<Expr>::make(), fuzz::reals(-5.0, 5.0))
        .run();
}
