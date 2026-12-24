// Fuzz tests for nimblecas.zero_test (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Completeness: expressions that are 0 by construction, with random rational coefficients, have to be proved 0. Soundness: the same
// ones with a small disturbance have to be proved not to be 0, and what is proved 0 has the value 0 at other points, by
// nimblecas.evalnum, which shares no code.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.zero_test;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto num(i64 n, i64 d = 1) -> Expr { return Expr::rational(n, d).value_or(Expr::integer(0)); }
auto call(std::string name, const Expr& u) -> Expr { return Expr::apply(std::move(name), {u}); }
auto sum(std::vector<Expr> v) -> Expr { return Expr::sum(std::move(v)); }
auto times(std::vector<Expr> v) -> Expr { return Expr::product(std::move(v)); }
auto minus(const Expr& a, const Expr& b) -> Expr { return sum({a, times({num(-1), b})}); }
const Expr x = Expr::symbol("x");
const Expr y = Expr::symbol("y");

// An argument that is not constant and, for logarithms and roots, has points where it is positive.
auto argument(i64 which) -> Expr {
    const std::array<Expr, 8> all{x, sum({x, num(1)}), times({x, x}), times({x, y}), sum({times({x, x}), num(1)}), call("exp", x), sum({x, y}), Expr::power(sum({x, num(3)}), num(-1))};
    return all.at(static_cast<std::size_t>(which) % all.size());
}
// 0, written with two rational numbers p and r and an argument u.
auto zero(i64 which, const Expr& u, const Expr& p, const Expr& r, i64 n) -> Expr {
    const Expr a = times({p, u});
    const Expr b = times({r, u});
    const Expr both = times({sum({p, r}), u});
    const auto e = [](const Expr& v) { return call("exp", v); };
    const auto s = [](const Expr& v) { return call("sin", v); };
    const auto c = [](const Expr& v) { return call("cos", v); };
    switch (which % 12) {
        case 0:  return minus(times({e(a), e(b)}), e(both));
        case 1:  return minus(s(both), sum({times({s(a), c(b)}), times({c(a), s(b)})}));
        case 2:  return minus(c(both), sum({times({c(a), c(b)}), times({num(-1), s(a), s(b)})}));
        case 3:  return minus(call("ln", Expr::power(u, sum({p, r}))), times({sum({p, r}), call("ln", u)}));
        case 4:  return minus(times({Expr::power(u, p), Expr::power(u, r)}), Expr::power(u, sum({p, r})));
        case 5:  return minus(Expr::power(call("sqrt", u), num(2 * n)), Expr::power(u, num(n)));
        case 6:  return minus(call("tanh", both), times({sum({call("tanh", a), call("tanh", b)}), Expr::power(sum({num(1), times({call("tanh", a), call("tanh", b)})}), num(-1))}));
        case 7:  return minus(e(times({num(n), call("ln", u)})), Expr::power(u, num(n)));
        case 8:  return minus(call("tan", times({num(1, 2), a})), times({s(a), Expr::power(sum({num(1), c(a)}), num(-1))}));
        case 9:  return minus(Expr::power(num(6), a), times({Expr::power(num(2), a), Expr::power(num(3), a)}));
        case 10: return minus(call("sqrt", times({u, u, sum({times({x, x}), num(n)})})), times({call("abs", u), call("sqrt", sum({times({x, x}), num(n)}))}));
        default: return minus(call("sin", sum({a, times({num(n, 6), Expr::symbol("pi")})})), sum({times({s(a), c(times({num(n, 6), Expr::symbol("pi")}))}), times({c(a), s(times({num(n, 6), Expr::symbol("pi")}))})}));
    }
}

struct Case {
    Expr zero;
    Expr factor;
};
auto drawn(i64 which, i64 first, i64 pn, i64 pd, i64 rn, i64 rd, i64 n) -> Expr { return zero(which, argument(first), num(pn, pd), num(rn, rd), n); }

auto complete(i64 which, i64 first, i64 pn, i64 pd, i64 rn, i64 rd, i64 n) -> fuzz::Verdict {
    const Expr z = drawn(which, first, pn, pd, rn, rd, n);
    return decide_zero(z).transform([&](const ZeroDecision& d) { return holds(d.verdict == ZeroVerdict::zero && d.proved, std::format("{} for {}", to_string_view(d.verdict), z.to_string())); }).value_or("an error for " + z.to_string());
}
// 10^-30 of something is not 0, whatever stands beside it.
auto disturbed(i64 which, i64 first, i64 pn, i64 pd, i64 rn, i64 rd, i64 n) -> fuzz::Verdict {
    const Expr tiny = times({num(1, 1'000'000'000'000'000), num(1, 1'000'000'000'000'000)});
    const Expr z = sum({drawn(which, first, pn, pd, rn, rd, n), times({tiny, sum({times({x, x}), num(1)})})});
    return decide_zero(z).transform([&](const ZeroDecision& d) { return holds(d.verdict == ZeroVerdict::nonzero && d.proved, std::format("{} for {}", to_string_view(d.verdict), z.to_string())); }).value_or("an error for " + z.to_string());
}
// Two zeros with a factor each are 0 together: their generators have to agree.
auto together(i64 which, i64 first, i64 pn, i64 pd, i64 other, i64 second) -> fuzz::Verdict {
    const Expr z = sum({times({call("cos", x), zero(which, argument(first), num(pn, pd), num(1, 2), 2)}), times({call("exp", times({num(1, 3), x})), zero(other, argument(second), num(1, 3), num(pn, pd), 3)})});
    return decide_zero(z).transform([&](const ZeroDecision& d) { return holds(d.verdict == ZeroVerdict::zero, std::format("{} for {}", to_string_view(d.verdict), z.to_string())); }).value_or(fuzz::Verdict{"an error for " + z.to_string()});
}

// e - e is 0, or has no value at any point as with the root of sin(-1)/x^2, and a proof is never contradicted by a value.
auto sound(const Expr& e) -> fuzz::Verdict {
    const auto own = decide_zero(minus(e, e));
    if (own != std::unexpected(MathError::division_by_zero) && own != std::unexpected(MathError::domain_error) && own != std::unexpected(MathError::undefined_value) &&
        !own.transform([](const ZeroDecision& d) { return d.verdict == ZeroVerdict::zero || (d.verdict == ZeroVerdict::undecided && d.points == 0); }).value_or(false)) {
        return "e - e";
    }
    const auto d = decide_zero(e);
    const bool proved = d.transform([](const ZeroDecision& z) { return z.verdict == ZeroVerdict::zero; }).value_or(false);
    for (const auto& [a, b] : {std::pair{0.7, 1.3}, std::pair{1.9, 0.4}, std::pair{-0.6, 3.1}, std::pair{0.25, -1.75}, std::pair{-2.5, -0.5}}) {
        if (proved && std::abs(eval_double(e, {{"x", a}, {"y", b}}).value_or(0.0)) > 1e-6) {
            return "proved to be 0, with another value";
        }
    }
    return holds(is_zero_proved(e) == proved, "is_zero_proved");
}

// |u| is u or -u where the sign is known, and neither where it changes.
auto intervals(i64 root, i64 width, i64 power) -> fuzz::Verdict {
    const auto q = [](i64 n, i64 d) { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); };
    const Expr u = Expr::power(minus(x, num(root, 3)), num(2 * power - 1));
    const Expr size = call("sqrt", times({u, u}));
    const auto is = [&](const Expr& e, i64 from, i64 to, ZeroVerdict want) {
        return decide_zero_on(e, "x", q(from, 3), q(to, 3)).transform([&](const ZeroDecision& d) { return d.verdict == want; }).value_or(false);
    };
    return holds(is(minus(size, u), root, root + width, ZeroVerdict::zero) && is(sum({size, u}), root - width, root, ZeroVerdict::zero) && is(minus(size, u), root - width, root + width, ZeroVerdict::nonzero) &&
                     decide_zero_on(size, "x", q(root, 1), q(root - width, 1)) == std::unexpected(MathError::domain_error),
                 "|u| on an interval");
}
// 2 cos a cos b = cos(a + b) + cos(a - b) for rational multiples of pi, and the sum of Gauss for sqrt(p), alone and 10^-15 off.
auto angles(i64 n, i64 a, i64 b, i64 which) -> fuzz::Verdict {
    const auto at = [](const std::string& f, i64 k, i64 m) { return call(f, times({num(k, m), Expr::symbol("pi")})); };
    const i64 p = std::array<i64, 7>{3, 5, 7, 11, 13, 17, 19}.at(static_cast<std::size_t>(which));
    // sum of cos(2 pi k^2/p) + sin(2 pi k^2/p) is sqrt(p) for every odd p.
    std::vector<Expr> squares{times({num(-1), call("sqrt", num(p))})};
    for (i64 k = 0; k < p; ++k) {
        squares.push_back(at("cos", 2 * k * k, p));
        squares.push_back(at("sin", 2 * k * k, p));
    }
    const Expr products = sum({times({num(2), at("cos", a, n), at("cos", b, n)}), times({num(-1), at("cos", a + b, n)}), times({num(-1), at("cos", a - b, n)})});
    const auto is = [](const Expr& e, ZeroVerdict want) { return decide_zero(e).transform([&](const ZeroDecision& d) { return d.verdict == want; }).value_or(false); };
    for (const Expr& z : {products, sum(squares), sum({products, times({num(a), sum(squares)})})}) {
        if (z.to_string().size() < 2000 && std::lcm(n, p) <= 60 && !(is(z, ZeroVerdict::zero) && is(sum({z, num(1, 1'000'000'000'000'000)}), ZeroVerdict::nonzero))) {
            return z.to_string();
        }
    }
    return holds(is(products, ZeroVerdict::zero), products.to_string());
}
auto names(i64 v) -> fuzz::Verdict {
    const std::array<std::pair<ZeroVerdict, std::string_view>, 3> all{{{ZeroVerdict::zero, "zero"}, {ZeroVerdict::nonzero, "nonzero"}, {ZeroVerdict::undecided, "undecided"}}};
    const auto& [verdict, name] = all.at(static_cast<std::size_t>(v));
    return holds(to_string_view(verdict) == name, "a name");
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::integers(0, 1000);
    const auto top = fuzz::integers(-5, 7);
    const auto bottom = fuzz::integers(1, 6);
    const auto n = fuzz::integers(1, 5);
    return fuzz::Suite("fuzz: nimblecas.zero_test", 250)
        .function("decide_zero", complete, any, any, top, bottom, top, bottom, n)
        .law("decide_zero_disturbed", disturbed, any, any, top, bottom, top, bottom, n)
        .law("decide_zero_of_two", together, any, any, top, bottom, any, any)
        .function("is_zero_proved", sound, fuzz::expressions(3))
        .function("decide_zero_on", intervals, fuzz::integers(-20, 20), fuzz::integers(1, 20), fuzz::integers(1, 3))
        .law("decide_zero_angles", angles, fuzz::integers(1, 40), fuzz::integers(-30, 30), fuzz::integers(-30, 30), fuzz::integers(0, 6))
        .function("to_string_view", names, fuzz::integers(0, 2))
        .run();
}
