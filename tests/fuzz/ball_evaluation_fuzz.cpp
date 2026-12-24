// Fuzz tests for nimblecas.ball_evaluation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: the exact rational value of an expression without functions, which the ball has to hold; nimblecas.evalnum, which
// shares no code; and the ball with more bits, which has to meet the one with fewer.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.ball_evaluation;
import nimblecas.evalnum;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }

// e without functions, and with numbers as exponents: another exponent needs a positive base.
auto plain(const Expr& e) -> Expr {
    const auto all = [](const std::vector<Expr>& v) { return v | std::views::transform(plain) | std::ranges::to<std::vector>(); };
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, AddNode>) {
                return Expr::sum(all(n.terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return Expr::product(all(n.factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return Expr::power(plain(n.base), get_ref<ConstantNode>(n.exponent.node().value) ? n.exponent : Expr::integer(2));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                return n.args.empty() ? Expr::integer(1) : plain(n.args.front());
            } else {
                return e;
            }
        },
        e.node().value);
}

// |v - m 2^e| <= the radius, in rational numbers.
auto inside(const balls::Ball& b, const BigRational& v) -> bool {
    const auto power = [](std::int64_t e) { return BigRational::from_int(2).pow(e).value_or(BigRational{}); };
    const BigRational middle = BigRational::from_bigint(b.m).multiply(power(b.e));
    const BigRational radius = b.r.is_zero() ? BigRational{} : BigRational::from_bigint(BigInt::from_u64(b.r.m)).multiply(power(b.r.e));
    const BigRational gap = v.subtract(middle);
    return (gap.sign() < 0 ? gap.negate() : gap) <= radius;
}

auto exact(const Expr& any, std::int64_t n, std::int64_t d, std::int64_t bits) -> fuzz::Verdict {
    const Expr e = plain(any);
    const BigRational x = q(n, d);
    const BigRational y = q(d, 7);
    const auto want = fuzz::exact_value(e, x, y);
    if (!want) {
        return fuzz::skip();
    }
    const auto ball = evaluate_ball(e, {{"x", x}, {"y", y}}, bits);
    if (ball == std::unexpected(MathError::not_converged)) {
        return fuzz::skip();
    }
    return ball.transform([&](const balls::Ball& b) { return holds(inside(b, *want), "the ball misses " + want->to_string()); }).value_or(fuzz::Verdict{"refused"});
}
// At a point that is a double, so that both have the same one.
auto against_double(const Expr& e, std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    const std::int64_t whole = (n << 20) / d;
    const double x = static_cast<double>(whole) * 0x1p-20;
    const auto want = eval_double(e, {{"x", x}, {"y", 0.25}});
    const auto near = eval_double(e, {{"x", x * (1 + 0x1p-40)}, {"y", 0.25}});  // tells an ill-conditioned point
    const auto have = separate_from_zero(e, {{"x", q(whole, std::int64_t{1} << 20)}, {"y", q(1, 4)}}, 256);
    return zip_results(want, near, have).transform([](const auto& all) -> fuzz::Verdict {
        const auto& [a, b, s] = all;
        const double size = 1 + std::abs(a) + std::abs(b);
        return std::abs(a - b) > 1e-8 * size || size > 1e9 ? fuzz::skip() : holds(std::abs(a - s.value) <= 1e-6 * size + s.radius, std::format("{} for {}", s.value, a));
    }).value_or(fuzz::skip());
}
auto nested(const Expr& e, std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    const RationalPoint at{{"x", q(n, d)}, {"y", q(5, 3)}};
    const auto coarse = evaluate_ball(e, at, 80).and_then(balls::to_bigfloat);
    const auto fine = evaluate_ball(e, at, 300).and_then(balls::to_bigfloat);
    return zip_results(coarse, fine).transform([](const auto& both) -> fuzz::Verdict {
        const auto& [a, b] = both;
        const auto far = zip_results(a.middle.subtract(b.middle, 400), a.radius.add(b.radius, 400)).transform([](const auto& gap) {
            const auto& [distance, reach] = gap;
            return (distance.sign() < 0 ? distance.negate() : distance) > reach;
        });
        return holds(!far.value_or(true), "two balls of one number do not meet");
    }).value_or(fuzz::skip());
}
// A sign is one that the exact value has, and an exact 0 is 0.
auto signs(const Expr& any, std::int64_t n, std::int64_t d) -> fuzz::Verdict {
    const Expr e = plain(any);
    const BigRational x = q(n, d);
    const BigRational y = q(d, 7);
    const auto want = fuzz::exact_value(e, x, y);
    if (!want) {
        return fuzz::skip();
    }
    return separate_from_zero(e, {{"x", x}, {"y", y}}, 512).transform([&](const Separation& s) {
        const bool sign = want->sign() == 0 ? s.sign == 0 : s.sign == want->sign();
        return holds(sign && (!s.exact || want->is_zero()) && std::abs(want->to_double() - s.value) <= s.radius + 1e-15 * std::abs(s.value), "sign or bounds");
    }).value_or(fuzz::skip());
}

// The ball for an interval holds the value at every point in it, the ends included.
auto over(const Expr& any, i64 n, i64 d, i64 width, i64 part) -> fuzz::Verdict {
    const Expr e = substitute(plain(any), Expr::symbol("y"), Expr::integer(2));
    const BigRational lower = q(n, d);
    const BigRational upper = lower.add(q(width, 8));
    const auto ball = evaluate_over(e, "x", lower, upper, 100);
    if (evaluate_over(e, "x", upper, lower, 100).has_value() != (width == 0 && ball.has_value())) {
        return "the ends are exchanged";
    }
    const auto want = fuzz::exact_value(e, lower.add(q(width * part, 32)), BigRational::from_int(2));
    if (!want) {
        return fuzz::skip();
    }
    return ball.transform([&](const balls::Ball& b) { return holds(inside(b, *want), "a value outside of the ball: " + want->to_string()); }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    const auto trees = [] { return fuzz::expressions(3); };
    const auto top = fuzz::integers(-20, 20);
    const auto bottom = fuzz::integers(1, 9);
    return fuzz::Suite("fuzz: nimblecas.ball_evaluation", 300)
        .function("evaluate_ball", exact, trees(), top, bottom, fuzz::integers(-3, 200))
        .function("separate_from_zero", signs, trees(), top, bottom)
        .function("evaluate_over", over, trees(), top, bottom, fuzz::integers(0, 16), fuzz::integers(0, 4))
        .law("evaluate_ball_and_doubles", against_double, trees(), top, bottom)
        .law("evaluate_ball_with_more_bits", nested, trees(), top, bottom)
        .run();
}
