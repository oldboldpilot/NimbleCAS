// Fuzz tests for nimblecas.zero_test (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws test SOUNDNESS: a `zero` verdict is never wrong (the expression evaluates to ~0 at random
// points), a self-difference is always proved zero, and canonical_radicals preserves value. Random
// expressions come from nimblecas.fuzz_exact::expressions; soundness and value are checked numerically.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.zero_test;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// Soundness: when decide_zero PROVES zero, e really is 0 at every real point where it is defined.
// Checked numerically (the actual functions), since the arbitrary-function exact model reads, say,
// sqrt(0) as nonzero while decide_zero legitimately sees it as 0.
auto law_zero_is_sound(const Expr& e) -> fuzz::Verdict {
    const auto decision = decide_zero(e);
    if (!decision || decision->verdict != ZeroVerdict::zero) {
        return fuzz::skip();  // only the `zero` proof is under test here
    }
    for (const auto& [x, y] : std::initializer_list<std::pair<double, double>>{{0.7, 1.3}, {1.9, 0.4}, {2.6, 3.1}, {0.25, 1.75}}) {
        const auto v = eval_double(e, std::unordered_map<std::string, double>{{"x", x}, {"y", y}});
        if (v && std::abs(*v) > 1e-9 * (1.0 + std::abs(*v))) {
            return "a proved-zero expression is nonzero at a point";
        }
    }
    return fuzz::pass();
}

// A self-difference is always identically zero, so decide_zero must prove it -- unless e itself is
// undefined (a 0 to a negative power), where a zero denominator is the honest answer, not a defect.
auto law_self_difference(const Expr& e) -> fuzz::Verdict {
    const auto decision = decide_zero(Expr::sum({e, Expr::product({Expr::integer(-1), e})}));
    if (!decision) {
        return decision == std::unexpected(MathError::division_by_zero) ? fuzz::skip() : fuzz::Verdict{"e - e errored"};
    }
    return holds(decision->verdict == ZeroVerdict::zero, "e - e not proved zero");
}

// canonical_radicals is an equal expression on the principal branch. It splits sqrt(c u) = sqrt(c) sqrt(u)
// for a positive rational c, an identity the arbitrary-function exact model cannot see, so it is checked
// NUMERICALLY at real points (a point where a square root is of a negative number is simply skipped).
auto law_canonical_value(const Expr& e) -> fuzz::Verdict {
    const Expr c = canonical_radicals(e);
    bool compared = false;
    for (const auto& [x, y] : std::initializer_list<std::pair<double, double>>{{0.7, 1.3}, {1.9, 0.4}, {2.6, 3.1}, {0.25, 1.75}}) {
        const std::unordered_map<std::string, double> binds{{"x", x}, {"y", y}};
        const auto a = eval_double(e, binds);
        const auto b = eval_double(c, binds);
        if (a && b) {
            compared = true;
            if (std::abs(*a - *b) > 1e-9 * (1.0 + std::abs(*a) + std::abs(*b))) {
                return "canonical_radicals changed the value";
            }
        }
    }
    return compared ? fuzz::pass() : fuzz::skip();
}

// decide_zero and is_zero_proved are total (a value or a MathError) and agree.
auto law_total(const Expr& e) -> fuzz::Verdict {
    const auto decision = decide_zero(e);
    if (!decision) {
        return holds(decision == std::unexpected(MathError::division_by_zero), "an unexpected error");
    }
    const std::string_view name = to_string_view(decision->verdict);
    const bool named = name == (decision->verdict == ZeroVerdict::zero ? "zero" : decision->verdict == ZeroVerdict::nonzero ? "nonzero" : "undecided");
    return holds(named && is_zero_proved(e) == (decision->verdict == ZeroVerdict::zero), "is_zero_proved disagrees");
}

}  // namespace

auto main() -> int {
    const auto trees = [] { return fuzz::expressions(3); };
    return fuzz::Suite("fuzz: nimblecas.zero_test", 300)
        .function("decide_zero", law_zero_is_sound, trees())
        .function("is_zero_proved", law_self_difference, trees())
        .function("canonical_radicals", law_canonical_value, trees())
        .function("to_string_view", law_total, trees())
        .run();
}
