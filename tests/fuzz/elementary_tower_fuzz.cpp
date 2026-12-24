// Fuzz tests for nimblecas.elementary_tower (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// An expression is read and written again: both have the same value, by nimblecas.ball_evaluation, wherever the signs of the absolute
// values are the ones that were taken. And exponents with random rational multiples share one generator for each independent argument.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.ball_evaluation;
import nimblecas.elementary_tower;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto minus(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, Expr::product({Expr::integer(-1), b})}); }

// Random calls and roots around random polynomials in x and y.
auto wrapped(const Expr& e, i64 code) -> Expr {
    static const std::vector<std::string> names{"exp", "sin", "cos", "tan", "sinh", "cosh", "tanh", "atan", "sqrt", "ln", "asinh", "abs", "asin", "atanh"};
    const auto pick = static_cast<std::size_t>(code);
    const Expr u = Expr::product({Expr::rational(code % 5 + 1, code % 3 + 1).value_or(Expr::integer(1)), e});
    return Expr::apply(names.at(pick % names.size()), {u});
}
auto round_trip(const Expr& a, const Expr& b, i64 first, i64 second, i64 n, i64 d) -> fuzz::Verdict {
    const Expr e = Expr::sum({Expr::product({wrapped(a, first), b}), wrapped(b, second)});
    const RationalPoint at{{"x", q(2 * n + 1, 2 * d)}, {"y", q(d + 2, 7)}};
    const auto value = evaluate_ball(e, at, 200);
    if (value.transform([](const balls::Ball& b) { return b.top() > 1000; }).value_or(true)) {
        return fuzz::skip();  // not defined at the point, or too large to be compared with the bits below
    }
    std::size_t asked = 0;
    std::size_t tried = 0;
    bool undefined = false;
    // One of the choices of signs is the one at the point.
    for (std::size_t choice = 0; choice < (1UZ << asked) || choice == 0; ++choice) {
        std::vector<bool> signs;
        for (std::size_t k = 0; k < asked; ++k) {
            signs.push_back((choice >> k & 1U) != 0);
        }
        const auto reading = read_tower(std::array{e}, signs);
        if (reading == std::unexpected(MathError::not_implemented)) {
            return fuzz::skip();
        }
        bool defined_there = false;
        const auto same = reading.and_then([&](const TowerReading& r) {
            asked = std::min(r.signs_asked, 4UZ);
            defined_there = r.possible;
            return r.possible ? tower_expression(r, r.elements.front()) : make_error<std::pair<Expr, Expr>>(MathError::domain_error);
        }).and_then([&](const std::pair<Expr, Expr>& parts) {
            return zip_results(separate_from_zero(minus(e, parts.first), at, 8192), separate_from_zero(parts.second, at, 8192));
        }).transform([](const auto& both) {
            const auto& [real, imaginary] = both;
            return real.sign == 0 && imaginary.sign == 0 && (real.exact || real.zero_bits > 60);
        });
        ++tried;
        undefined = undefined || (defined_there && same == std::unexpected(MathError::domain_error));
        if (same.value_or(false)) {
            return fuzz::pass();
        }
        if (same == std::unexpected(MathError::not_converged) || same == std::unexpected(MathError::division_by_zero)) {
            return fuzz::skip();  // asin(1) as atan(1/sqrt(0))
        }
    }
    if (undefined) {
        return fuzz::skip();  // (0^y)^x as exp(x log(0^y)): the element holds where bases are positive
    }
    return std::format("no choice of {} gives the value of {}", tried, e.to_string());
}

// exp of p_j u + r_j v for two independent arguments: two generators, and products of them agree.
auto one_generator(i64 a, i64 b, i64 c, i64 d, i64 e, i64 f) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const auto times = [](i64 n, i64 m, const Expr& u) { return Expr::product({Expr::rational(n, m).value_or(Expr::integer(0)), u}); };
    const Expr first = Expr::sum({times(a, e, x), times(b, f, y)});
    const Expr second = Expr::sum({times(c, f, x), times(d, e, y)});
    for (const std::string name : {"exp", "cos"}) {
        const auto reading = read_tower(std::array{Expr::apply(name, {first}), Expr::apply(name, {second}), Expr::apply(name, {Expr::sum({first, second})}), Expr::apply(name, {times(1, 6, first)})});
        const auto count = reading.transform([](const TowerReading& r) { return std::ranges::count(r.generators, GeneratorKind::exponential, &TowerGenerator::kind); });
        // The rank of the two rows, which are over the same denominators up to a transposition.
        const bool zero1 = a == 0 && b == 0;
        const bool zero2 = c == 0 && d == 0;
        const bool dependent = a * d * f * f == b * c * e * e;
        const auto rank = zero1 && zero2 ? 0 : zero1 || zero2 || dependent ? 1 : 2;
        if (count != rank) {
            return std::format("{} exponentials of {} for {}", count.value_or(-1), name, rank);
        }
    }
    return fuzz::pass();
}
auto expressions_of_reading(const Expr& e) -> fuzz::Verdict {
    // The element of a sum is the sum of the elements: read all in one field.
    const Expr f = Expr::apply("exp", {Expr::product({Expr::symbol("x"), Expr::rational(1, 2).value_or(Expr::integer(1))})});
    const auto r = read_tower(std::array{e, f, Expr::sum({e, f}), Expr::product({e, f, f}), minus(e, e)});
    if (!r) {
        return fuzz::skip();
    }
    return r.transform([](const TowerReading& t) { return holds(t.elements.back().is_zero() && t.elements.size() == 5 && (t.elements.at(0) == t.elements.at(2)) == t.elements.at(1).is_zero(), "sums"); }).value_or(fuzz::skip());
}

}  // namespace

auto main() -> int {
    const auto trees = [] { return fuzz::expressions(2); };
    const auto code = fuzz::integers(0, 400);
    const auto small = fuzz::integers(-5, 5);
    const auto bottom = fuzz::integers(1, 6);
    return fuzz::Suite("fuzz: nimblecas.elementary_tower", 250)
        .function("read_tower", one_generator, small, small, small, small, bottom, bottom)
        .function("tower_expression", round_trip, trees(), trees(), code, code, fuzz::integers(-9, 12), bottom)
        .law("read_tower_together", expressions_of_reading, fuzz::expressions(3))
        .run();
}
