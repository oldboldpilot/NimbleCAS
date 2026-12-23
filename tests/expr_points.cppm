// Comparison of expressions by their values, for the tests of symbolic modules: a result may be
// written in many ways, and equal values at several points are what the tests ask for.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.expr_points;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.testing;

export namespace nimblecas::testing {

inline auto symbols_of(const Expr& e, std::set<std::string>& out) -> void {
    if (const auto s = get_ref<SymbolNode>(e.node().value)) {
        out.insert(s->get().name);
    } else if (const auto a = get_ref<AddNode>(e.node().value)) {
        std::ranges::for_each(a->get().terms, [&](const Expr& p) { symbols_of(p, out); });
    } else if (const auto m = get_ref<MulNode>(e.node().value)) {
        std::ranges::for_each(m->get().factors, [&](const Expr& p) { symbols_of(p, out); });
    } else if (const auto p = get_ref<PowerNode>(e.node().value)) {
        symbols_of(p->get().base, out);
        symbols_of(p->get().exponent, out);
    } else if (const auto f = get_ref<FunctionNode>(e.node().value)) {
        std::ranges::for_each(f->get().args, [&](const Expr& q) { symbols_of(q, out); });
    }
}

// Equal values at `points` points, where each symbol of either has a value in (0.2, 0.2 + spread) that
// depends on its name's place only. Both must have a value at each point.
[[nodiscard]] inline auto same_values(const Expr& a, const Expr& b, double spread = 1.0, double tolerance = 1e-8,
                                      int points = 4) -> bool {
    std::set<std::string> names;
    symbols_of(a, names);
    symbols_of(b, names);
    double x = 0.137;
    for (int i = 0; i < points; ++i) {
        std::unordered_map<std::string, double> at;
        for (const std::string& name : names) {
            x = std::fmod(x + std::numbers::phi, 1.0);
            at.emplace(name, 0.2 + spread * x);
        }
        const auto u = eval_double(a, at);
        const auto v = eval_double(b, at);
        if (!u || !v || !(std::abs(*u - *v) <= tolerance * (1.0 + std::abs(*u) + std::abs(*v)))) {
            return false;
        }
    }
    return true;
}
[[nodiscard]] inline auto same_values(const Result<Expr>& a, const Expr& b, double spread = 1.0, double tolerance = 1e-8) -> bool {
    return a && same_values(*a, b, spread, tolerance);
}

// The result, compared with an expression in the syntax of the reader.
inline auto expect_values(TestContext& t, const Result<Expr>& got, std::string_view want, std::string_view what,
                          double spread = 1.0) -> void {
    const auto expected = parse(want);
    t.expect(got && expected && same_values(*got, *expected, spread),
             std::format("{}: {}, expected {}", what, got ? got->to_string() : std::string{to_string_view(got.error())}, want));
}

}  // namespace nimblecas::testing
