// Fuzz tests for nimblecas.hadamard_products (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The value from the factorization alone is compared with the function itself, both as balls of 100 bits: the constant, Q, the zeros and the sums over the
// far zeros all have to be right for that. For arguments of higher degree and functions without a formula for the zeros, Q and the
// polynomial are compared with the Taylor coefficients of log f by differences of balls at a small z.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.expr_operators;
import nimblecas.bigfloat;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.entire_growth;
import nimblecas.fuzz;
import nimblecas.hadamard_products;

using namespace nimblecas;
using balls::complex_ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto num(std::int64_t n, std::int64_t d = 1) -> Expr { return Expr::rational(n, d).value_or(Expr::integer(0)); }
auto ball(const balls::ComplexBounded& b) -> ComplexBall { return widened(ComplexBall{balls::from_bigfloat(b.re), balls::from_bigfloat(b.im)}, upper_bound(balls::from_bigfloat(b.radius))); }

struct Factor {
    std::string_view name;
    std::vector<std::int64_t> halves;  // the coefficients of the argument, times 2
    bool of_pi = false;                // the whole argument times pi
    std::int64_t power = 1;
};
struct Case {
    std::vector<std::int64_t> polynomial;
    std::vector<std::int64_t> exponent;
    std::vector<Factor> factors;
    std::complex<double> x;
    [[nodiscard]] auto formula() const -> Expr {
        const Expr z = Expr::symbol("z");
        const auto poly = [&](const std::vector<std::int64_t>& c, std::int64_t below) {
            Expr sum = num(0);
            std::int64_t k = 0;
            for (const std::int64_t v : c) {
                sum = sum + num(v, below) * Expr::power(z, num(k++));
            }
            return sum;
        };
        Expr f = poly(polynomial, 1) * Expr::apply("exp", {poly(exponent, 1)});
        for (const Factor& g : factors) {
            const Expr w = poly(g.halves, 2);
            f = f * Expr::power(Expr::apply(std::string{g.name}, {g.of_pi ? Expr::symbol("pi") * w : w}), num(g.power));
        }
        return f;
    }
    [[nodiscard]] auto to_string() const -> std::string { return std::format("{} at ({}, {})", formula().to_string(), x.real(), x.imag()); }
};
auto cases(std::uint64_t degree) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const auto coefficients = [&](std::uint64_t n, std::int64_t most) {
            std::vector<std::int64_t> c;
            for (std::uint64_t k = 0; k <= n; ++k) {
                c.push_back(static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most);
            }
            if (c.back() == 0) {
                c.back() = 1;
            }
            return c;
        };
        static constexpr std::array<std::string_view, 5> kNames{"sin", "cos", "sinh", "cosh", "reciprocal_gamma"};
        Case c;
        c.polynomial = coefficients(s.below(3), 3);
        c.exponent = coefficients(s.below(3), 2);
        const std::uint64_t count = s.below(2) + 1;
        for (std::uint64_t k = 0; k < count; ++k) {
            Factor f;
            f.name = kNames.at(static_cast<std::size_t>(s.below(kNames.size())));
            f.halves = coefficients(degree == 1 ? 1 : s.below(degree) + 1, 6);
            f.of_pi = s.below(2) == 0 && f.name != "reciprocal_gamma";
            f.power = static_cast<std::int64_t>(s.below(2)) + 1;
            c.factors.push_back(std::move(f));
        }
        const auto u = static_cast<double>(static_cast<std::int64_t>(s.below(33)) - 16) / 8.0;
        const auto v = static_cast<double>(static_cast<std::int64_t>(s.below(33)) - 16) / 8.0;
        c.x = {u, v};
        return c;
    }};
}

// The function itself.
auto direct(const Case& c, const ComplexArithmetic& a, const ComplexBall& x) -> ComplexBall {
    const auto poly = [&](const std::vector<std::int64_t>& p, std::int64_t below) {
        return std::ranges::fold_left(p | std::views::reverse, ComplexBall{}, [&](const ComplexBall& v, std::int64_t k) { return a.add(a.multiply(v, x), a.divide(complex_ball(k), balls::whole(below))); });
    };
    ComplexBall value = a.multiply(poly(c.polynomial, 1), a.exp(poly(c.exponent, 1)));
    for (const Factor& f : c.factors) {
        const ComplexBall w = poly(f.halves, 2);
        const ComplexBall turn = f.of_pi ? w : a.divide(w, a.real().pi());
        const ComplexBall rotated = a.multiply(turn, complex_ball(0, 1));
        const ComplexBall g = f.name == "sin"    ? a.sin_pi(turn)
                              : f.name == "cos"  ? a.cos_pi(turn)
                              : f.name == "sinh" ? a.multiply(a.sin_pi(rotated), complex_ball(0, -1))
                              : f.name == "cosh" ? a.cos_pi(rotated)
                                                 : balls::reciprocal_gamma(a, w);
        value = a.multiply(value, a.power(g, f.power));
    }
    return value;
}

auto values(const Case& c) -> fuzz::Verdict {
    const auto f = hadamard_factorization(c.formula(), "z");
    if (!f) {
        return holds(f.transform([](const HadamardFactorization&) { return true; }) == std::unexpected(MathError::not_implemented), "an error for an entire function");
    }
    const ComplexArithmetic a{160};
    const ComplexBall x = complex_ball(c.x);
    return f.and_then([&](const HadamardFactorization& h) { return hadamard_value(h, x, 100); }).transform([&](const balls::ComplexBounded& v) { return holds(overlap(ball(v), direct(c, a, x)), "the value of the factorization"); }).value_or(fuzz::Verdict{"no value"});
}

// At a small x the product over the families differs from 1 by the order x^(p + 1).
auto near_zero(const Case& c) -> fuzz::Verdict {
    const auto f = hadamard_factorization(c.formula(), "z");
    if (!f) {
        return holds(f.transform([](const HadamardFactorization&) { return true; }) == std::unexpected(MathError::not_implemented), "an error for an entire function");
    }
    return f.transform([&](const HadamardFactorization& h) -> fuzz::Verdict {
        const ComplexArithmetic a{900};
        const std::int64_t small = 60;
        const ComplexBall x = a.multiply(complex_ball({1.0, 0.5}), balls::scaled(balls::whole(1), -small));
        const auto poly = [&](const std::vector<Expr>& p) { return std::ranges::fold_left(p | std::views::reverse, ComplexBall{}, [&](const ComplexBall& v, const Expr& e) { return a.add(a.multiply(v, x), constant_ball(e, a)); }); };
        const ComplexBall front = a.multiply(a.multiply(constant_ball(h.constant, a), a.power(x, h.multiplicity)), a.multiply(poly(h.polynomial), a.exp(poly(h.exponent))));
        const ComplexBall rest = a.subtract(a.divide(direct(c, a, x), front), complex_ball(1));
        std::int64_t genus = std::numeric_limits<std::int64_t>::max();
        for (const ZeroFamily& g : h.families) {
            genus = std::min(genus, g.genus);
        }
        if (!rest.usable()) {
            return "too few bits";
        }
        return holds(upper_bound(rest).top() < 24 - small * (genus + 1), "Q, P or the constant");
    }).value_or(fuzz::pass());
}

auto constants(std::int64_t n, std::int64_t d, std::int64_t k) -> fuzz::Verdict {
    const ComplexArithmetic a{200};
    const Expr q = num(n, d);
    const auto of = [&](std::string_view name, std::vector<Expr> args) { return constant_ball(Expr::apply(std::string{name}, std::move(args)), a); };
    const ComplexBall x = constant_ball(q, a);
    const Expr sum = Expr::power(Expr::apply("sin", {q}), num(2)) + Expr::power(Expr::apply("cos", {q}), num(2));
    if (!overlap(constant_ball(sum, a), complex_ball(1)) || !overlap(a.multiply(of("exp", {q}), of("exp", {num(-n, d)})), complex_ball(1)) || !overlap(a.add(of("sinh", {q}), of("cosh", {q})), of("exp", {q}))) {
        return "elementary functions";
    }
    if (n > 0 && (!overlap(of("exp", {Expr::apply("ln", {q})}), x) || !overlap(a.power(of("sqrt", {q}), 2), x) || !overlap(constant_ball(Expr::power(q, num(1, 2)), a), of("sqrt", {q})) || !overlap(a.multiply(of("gamma", {q}), of("reciprocal_gamma", {q})), complex_ball(1)))) {
        return "logarithm, roots and gamma";
    }
    return holds(n <= 0 || overlap(of("polygamma", {num(k), q}), balls::polygamma(a, k, x)), "polygamma");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.hadamard_products", 25)
        .law("hadamard_value", values, cases(1))
        .law("hadamard_factorization", near_zero, cases(3))
        .law("constant_ball", constants, fuzz::integers(-20, 20), fuzz::integers(1, 9), fuzz::integers(0, 4))
        .run();
}
