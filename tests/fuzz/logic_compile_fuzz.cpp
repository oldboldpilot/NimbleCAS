// Fuzz tests for nimblecas.logic_compile.
// @author Olumuyiwa Oluwasanmi
//
// What the compiler accepts and refuses, and the symbols it emits. The emitted source is not
// compiled here.

import std;
import nimblecas.core;
import nimblecas.logic;
import nimblecas.logic_parser;
import nimblecas.logic_compile;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::logic_compile;

namespace {

[[nodiscard]] auto fragments() -> std::vector<std::string> {
    return {"p(X, Y) :- Y is X + 1. ",
            "p(0, 1). ",
            "p(N, F) :- N > 0, M is N - 1, p(M, G), F is N * G. ",
            "p(X, Y) :- q(X, Y). ",
            "q(X, Y) :- Y is X mod 7. ",
            "q(X, Y) :- X >= 0, Y = X. ",
            "p(a, b). ",
            "p(X, _) :- X = 1. ",
            "p(X, Y) :- findall(Z, q(X, Z), Y). ",
            "p(X, Y) :- !, Y = X. ",
            "p(X, Y) :- \\+ q(X, Y). ",
            "p(X, Y) :- Y is X ^ 2. ",
            "p(X, Y) :- Y is X / 0. ",
            "p([H|T], H) :- q(T, _). ",
            "p(X, Y) :- Y is -9223372036854775808 + X. ",
            "p(X). ",
            "r(X, Y) :- p(X, Y). "};
}

[[nodiscard]] auto program_of(const std::vector<std::string>& parts) -> Program {
    std::string source;
    for (const std::string& s : parts) {
        source += s;
    }
    return logic_parser::parse_program(source).value_or(Program{});
}

[[nodiscard]] auto signature(const std::string& name, const std::vector<std::int64_t>& modes)
    -> PredicateSignature {
    PredicateSignature sig{name, {}};
    for (const std::int64_t m : modes) {
        sig.modes.push_back(m == 0 ? ArgMode::input : ArgMode::output);
    }
    return sig;
}

[[nodiscard]] auto options(std::int64_t target, std::int64_t width, std::int64_t style,
                           std::int64_t scale, bool batch) -> CompileOptions {
    return {static_cast<Target>(target), static_cast<Width>(width),
            static_cast<std::int32_t>(scale), static_cast<Style>(style), batch, batch};
}

auto accepted(const std::vector<std::string>& parts, const std::vector<std::int64_t>& modes,
              std::int64_t target, std::int64_t width, std::int64_t style, std::int64_t scale)
    -> fuzz::Verdict {
    const Program program = program_of(parts);
    const PredicateSignature sig = signature("p", modes);
    const CompileOptions o = options(target, width, style, scale, false);
    const auto out = compile(program, sig, o);
    const bool impossible =
        (o.target == Target::triton && o.width != Width::bits64) ||
        (o.target == Target::cuda && o.width == Width::arbitrary) ||
        (o.width == Width::decimal128 && (scale < 0 || scale > 18)) ||
        (o.style == Style::continuation && o.target != Target::cpp);
    if (impossible && out) {
        return "emitted what the target cannot express";
    }
    if (out && !out->contains("p_p_" + std::to_string(modes.size()))) {
        return "the entry predicate is missing";
    }
    const auto plain = compile(program, sig, o.target);
    return plain.has_value() == is_compilable(program, sig, o.target).has_value()
               ? fuzz::pass()
               : fuzz::Verdict{"is_compilable disagrees with compile"};
}

// Predicates with different names are emitted under different symbols.
auto symbols(const std::string& a, const std::string& b) -> fuzz::Verdict {
    if (a == b) {
        return fuzz::skip();
    }
    const Term x = make_var("X");
    const auto emitted = [&](const std::string& name) {
        const Program program{{make_compound(name, {x, x}), {}}};
        return compile(program, signature(name, {0, 1}), Target::cpp)
            .transform([](const std::string& text) {
                const std::size_t at = text.find("auto p_");
                return at == std::string::npos ? std::string{}
                                               : text.substr(at, text.find('(', at) - at);
            });
    };
    const auto one = emitted(a);
    const auto two = emitted(b);
    if (!one || !two) {
        return fuzz::skip();
    }
    return !one->empty() && *one != *two ? fuzz::pass()
                                         : fuzz::Verdict{"one symbol for two names: " + *one};
}

}  // namespace

auto main() -> int {
    const auto parts = fuzz::vectors_of(fuzz::one_of(fragments()), 0, 4);
    const auto modes = fuzz::vectors_of(fuzz::integers(0, 1), 0, 3);
    const auto two = fuzz::vectors_of(fuzz::integers(0, 1), 2, 2);
    const auto targets = fuzz::integers(0, 2);
    const auto widths = fuzz::integers(0, 3);
    const auto styles = fuzz::integers(0, 1);
    const auto scales = fuzz::one_of(std::vector<std::int64_t>{-1, 0, 2, 18, 19});
    const auto names = fuzz::one_of(std::vector<std::string>{
        "a", "a-", "a_x2d", "a+", "a_x2b", "a_", "a_x", "a_x5f", "a b", "a_x20", "x", "_x"});

    return fuzz::Suite("fuzz: nimblecas.logic_compile", 200)
        .function("to_string_view",
                  [](std::int64_t t, std::int64_t w) {
                      return std::string{to_string_view(static_cast<Target>(t))} +
                             std::string{to_string_view(static_cast<Width>(w))};
                  },
                  targets, widths)
        .function("arity",
                  [](const std::vector<std::int64_t>& m) { return signature("p", m).arity(); },
                  modes)
        .function("compile",
                  [](const std::vector<std::string>& p, const std::vector<std::int64_t>& m,
                     std::int64_t t, std::int64_t w, std::int64_t s) {
                      return std::pair{
                          compile(program_of(p), signature("p", m), options(t, w, s, 2, true)),
                          compile(program_of(p), signature("p", m), static_cast<Target>(t))};
                  },
                  parts, modes, targets, widths, styles)
        .function("is_compilable",
                  [](const std::vector<std::string>& p, const std::vector<std::int64_t>& m,
                     std::int64_t t) {
                      return is_compilable(program_of(p), signature("p", m),
                                           static_cast<Target>(t))
                          .transform([] { return true; });
                  },
                  parts, modes, targets)
        .law("accepted", accepted, parts, two, targets, widths, styles, scales)
        .law("symbols", symbols, names, names)
        .run();
}
