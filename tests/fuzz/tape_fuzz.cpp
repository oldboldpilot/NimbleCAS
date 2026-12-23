// Fuzz tests for nimblecas.tape (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.diff;
import nimblecas.tape;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

auto names() -> std::vector<std::string> { return {"x", "y"}; }

// A random expression with repeated parts.
auto expression(std::mt19937_64& g, int depth) -> Expr {
    if (depth == 0 || g() % 4 == 0) {
        switch (g() % 4) {
            case 0: return Expr::symbol("x");
            case 1: return Expr::symbol("y");
            case 2: return Expr::integer(static_cast<std::int64_t>(g() % 5) - 2);
            default: return Expr::real(static_cast<double>(g() % 2000) / 1000.0 - 1.0);
        }
    }
    const auto a = expression(g, depth - 1);
    switch (g() % 9) {
        case 0: return a.add(expression(g, depth - 1));
        case 1: return a.mul(expression(g, depth - 1));
        case 2: return Expr::apply("sin", {a});
        case 3: return Expr::apply("cos", {a});
        case 4: return Expr::apply("tanh", {a});
        case 5: return Expr::apply("atan", {a});
        case 6: return a.mul(a).add(a);
        case 7: return Expr::apply("exp", {Expr::apply("sin", {a})});
        default: return Expr::power(a, Expr::integer(2));
    }
}

struct Case {
    Expr e;
    std::unordered_map<std::string, double> at;
    std::array<double, 2> in;
};

auto draw(std::int64_t seed) -> Case {
    std::mt19937_64 g(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 3);
    const double x = static_cast<double>(g() % 4001) / 1000.0 - 2.0;
    const double y = static_cast<double>(g() % 4001) / 1000.0 - 2.0;
    auto e = expression(g, 4);
    return {.e = std::move(e), .at = {{"x", x}, {"y", y}}, .in = {x, y}};
}

auto near(double a, double b) -> bool { return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(b)); }

// The arithmetic of the builder, bindings and the counts.
auto builder_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto in = names();
    tape::Builder b(in);
    const auto x = b.named("x");
    const auto y = b.named("y");
    if (!x || !y) {
        return "no inputs";
    }
    b.bind("z", b.sum(*x, b.product(*y, b.constant(2.0))));
    const auto z = b.named("z");
    const auto bound = b.compile(Expr::symbol("z").mul(Expr::symbol("z")));
    if (!z || !bound) {
        return "no binding";
    }
    const std::array<tape::Node, 3> out{*bound, b.quotient(*z, b.constant(4.0)), b.negate(*z)};
    const auto tape = b.finish(out);
    if (!tape || tape->input_count() != 2 || tape->output_count() != 3 ||
        tape->instruction_count() < 3) {
        return "counts";
    }
    std::vector<double> work;
    std::array<double, 3> got{};
    if (!tape->run(c.in, work, got)) {
        return "does not run";
    }
    const double v = c.in[0] + 2.0 * c.in[1];
    const auto text = tape->to_cpp("f" + std::to_string(seed));
    return near(got[0], v * v) && near(got[1], v / 4) && near(got[2], -v) && text &&
                   text->contains("out[2] = t")
               ? fuzz::pass()
               : Verdict{"wrong values"};
}

auto run_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto in = names();
    const std::vector<Expr> out{c.e, c.e.mul(c.e)};
    const auto tape = tape::Tape::compile(out, in);
    const auto want = eval_double(c.e, c.at);
    if (!tape) {
        return want ? Verdict{"does not compile"} : fuzz::skip();
    }
    std::vector<double> work;
    std::array<double, 2> got{};
    const auto ran = tape->run(c.in, work, got);
    if (!ran || !want) {
        // An overflow of the square alone is the tape's right.
        return !ran && !want ? fuzz::pass() : (want && std::abs(*want) > 1e150 ? fuzz::skip()
                                                  : Verdict{"one fails and not the other"});
    }
    if (!near(got[0], *want) || !near(got[1], *want * *want)) {
        return std::format("{} instead of {}", got[0], *want);
    }
    return fuzz::pass();
}

auto derivative_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto in = names();
    tape::Builder b(in);
    const auto by = b.named("y");
    const auto node = b.compile(c.e);
    const auto exact = differentiate(c.e, "y");
    if (!node || !by || !exact) {
        return fuzz::skip();
    }
    const auto d = b.derivative(*node, *by);
    if (!d) {
        return "no derivative";
    }
    const auto want = eval_double(*exact, c.at);
    const auto got = b.evaluate(*d, c.in);
    if (!want || !got || std::abs(*want) > 1e12) {
        return fuzz::skip();
    }
    return near(*got, *want) ? fuzz::pass()
                             : Verdict{std::format("{} instead of {}", *got, *want)};
}

auto replace_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto in = names();
    tape::Builder b(in);
    const auto x = b.named("x");
    const auto y = b.named("y");
    const auto node = b.compile(c.e);
    if (!node || !x || !y) {
        return fuzz::skip();
    }
    const auto swapped = b.replace(*node, *x, *y);
    const std::array<double, 2> same{c.in[1], c.in[1]};
    const auto a = b.evaluate(swapped, c.in);
    const auto want = b.evaluate(*node, same);
    if (!a || !want) {
        return fuzz::skip();
    }
    const auto support = b.support(swapped);
    if (std::ranges::find(support, std::size_t{0}) != support.end()) {
        return "x is still there";
    }
    return near(*a, *want) ? fuzz::pass() : Verdict{"replacement changed the value"};
}

// floor, min and max, which the expression evaluator does not know, against the library.
auto steps_law(std::int64_t seed) -> Verdict {
    const auto c = draw(seed);
    const auto d = draw(seed + 1);
    const std::vector<Expr> out{Expr::apply("floor", {c.e}), Expr::apply("min", {c.e, d.e}),
                                Expr::apply("max", {c.e, d.e})};
    const auto parts = tape::Tape::compile(std::array{c.e, d.e}, names());
    const auto whole = tape::Tape::compile(out, names());
    if (!parts || !whole) {
        return "compile";
    }
    std::vector<double> work;
    std::array<double, 2> v{};
    std::array<double, 3> got{};
    if (!parts->run(c.in, work, v)) {
        return fuzz::pass();
    }
    return whole->run(c.in, work, got) && got[0] == std::floor(v[0]) &&
                   got[1] == std::min(v[0], v[1]) && got[2] == std::max(v[0], v[1])
               ? fuzz::pass()
               : Verdict{"floor, min or max"};
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.tape", 300)
        .function("Tape::compile", run_law, seed)
        .function("derivative", derivative_law, seed)
        .function("Builder::compile", steps_law, seed)
        .function("replace", replace_law, seed)
        .function("Builder::bind", builder_law, seed)
        .function("Builder::constant", builder_law, seed)
        .function("Builder::finish", builder_law, seed)
        .function("Builder::negate", builder_law, seed)
        .function("Builder::product", builder_law, seed)
        .function("Builder::quotient", builder_law, seed)
        .function("Builder::sum", builder_law, seed)
        .function("Tape::input_count", builder_law, seed)
        .function("Tape::instruction_count", builder_law, seed)
        .function("Tape::output_count", builder_law, seed)
        .function("Tape::to_cpp", builder_law, seed)
        .run();
}
