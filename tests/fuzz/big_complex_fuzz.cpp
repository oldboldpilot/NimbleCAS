// Fuzz tests for nimblecas.big_complex (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The law of a ball: f of it holds f of every number in it. Points are drawn in the balls, also on their edge, and f is computed again with many more
// bits. The values are compared with std::complex, and the results of exact arguments have to be sharp.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::balls;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Function {
    std::string_view name;
    std::function<ComplexBall(const ComplexArithmetic&, const ComplexBall&, const ComplexBall&)> ball;
    std::function<C(C, C)> value;
};
auto functions() -> const std::vector<Function>& {
    using A = ComplexArithmetic;
    using B = ComplexBall;
    static const double pi = std::numbers::pi;
    static const std::vector<Function> all{
        {"add", [](const A& a, const B& x, const B& y) { return a.add(x, y); }, [](C x, C y) { return x + y; }},
        {"subtract", [](const A& a, const B& x, const B& y) { return a.subtract(x, y); }, [](C x, C y) { return x - y; }},
        {"multiply", [](const A& a, const B& x, const B& y) { return a.multiply(x, y); }, [](C x, C y) { return x * y; }},
        {"multiply_real", [](const A& a, const B& x, const B& y) { return a.multiply(x, y.re); }, [](C x, C y) { return x * y.real(); }},
        {"divide", [](const A& a, const B& x, const B& y) { return a.divide(x, y); }, [](C x, C y) { return x / y; }},
        {"divide_real", [](const A& a, const B& x, const B& y) { return a.divide(x, y.re); }, [](C x, C y) { return x / y.real(); }},
        {"norm", [](const A& a, const B& x, const B&) { return real_ball(a.norm(x)); }, [](C x, C) { return C{std::norm(x)}; }},
        {"modulus", [](const A& a, const B& x, const B&) { return real_ball(a.modulus(x)); }, [](C x, C) { return C{std::abs(x)}; }},
        {"argument", [](const A& a, const B& x, const B&) { return real_ball(a.argument(x)); }, [](C x, C) { return C{std::atan2(x.imag() == 0.0 ? 0.0 : x.imag(), x.real())}; }},
        {"exp", [](const A& a, const B& x, const B&) { return a.exp(x); }, [](C x, C) { return std::polar(std::exp(x.real()), x.imag()); }},
        {"log", [](const A& a, const B& x, const B&) { return a.log(x); }, [](C x, C) { return C{std::log(std::abs(x)), std::atan2(x.imag() == 0.0 ? 0.0 : x.imag(), x.real())}; }},
        {"sqrt", [](const A& a, const B& x, const B&) { return a.sqrt(x); }, [](C x, C) { return std::polar(std::sqrt(std::abs(x)), 0.5 * std::atan2(x.imag() == 0.0 ? 0.0 : x.imag(), x.real())); }},
        {"sin_pi", [](const A& a, const B& x, const B&) { return a.sin_pi(x); }, [](C x, C) { return C{std::sin(pi * x.real()) * std::cosh(pi * x.imag()), std::cos(pi * x.real()) * std::sinh(pi * x.imag())}; }},
        {"cos_pi", [](const A& a, const B& x, const B&) { return a.cos_pi(x); }, [](C x, C) { return C{std::cos(pi * x.real()) * std::cosh(pi * x.imag()), -std::sin(pi * x.real()) * std::sinh(pi * x.imag())}; }},
        {"pow", [](const A& a, const B& x, const B& y) { return a.pow(x, y); },
         [](C x, C y) {
             const C e = y * C{std::log(std::abs(x)), std::atan2(x.imag() == 0.0 ? 0.0 : x.imag(), x.real())};
             return std::polar(std::exp(e.real()), e.imag());
         }},
        {"power", [](const A& a, const B& x, const B&) { return a.power(x, -5); }, [](C x, C) { return 1.0 / (x * x * x * x * x); }}};
    return all;
}

struct Case {
    std::size_t f = 0;
    C x;
    C y;
    std::int64_t width = 20;  // the radius is 2^-width; none above 200
    C at;                     // the point in the ball, in units of the radius
    std::int64_t bits = 64;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[{} of ({}, {}) and ({}, {}), radius 2^-{}, at ({}, {}), {} bits]", functions().at(f).name, x.real(), x.imag(), y.real(), y.imag(), width, at.real(), at.imag(), bits);
    }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        // Eighths, with many zeros and whole numbers.
        const auto part = [&] {
            const std::uint64_t kind = s.below(4);
            const auto v = static_cast<double>(static_cast<std::int64_t>(s.below(97)) - 48);
            return kind == 0 ? 0.0 : kind == 1 ? std::round(v / 8.0) : v / 8.0;
        };
        Case c;
        c.f = static_cast<std::size_t>(s.below(functions().size()));
        const double a = part();
        const double b = part();
        const double d = part();
        const double e = part();
        c.x = {a, b};
        c.y = {d, e};
        c.width = static_cast<std::int64_t>(s.below(260)) + 3;
        const auto t = static_cast<double>(static_cast<std::int64_t>(s.below(5)) - 2) / 2.0;
        const auto u = static_cast<double>(static_cast<std::int64_t>(s.below(5)) - 2) / 2.0;
        c.at = {t, u};
        c.bits = static_cast<std::int64_t>(s.below(200)) + 20;
        return c;
    }};
}

auto inclusion(const Case& c) -> fuzz::Verdict {
    const Function& f = functions().at(c.f);
    const ComplexArithmetic low{c.bits};
    const ComplexArithmetic high{2 * c.bits + 500};
    const bool exact = c.width > 200;
    const auto ball = [&](C z) { return exact ? complex_ball(z) : widened(complex_ball(z), power_of_two(-c.width)); };
    const auto point = [&](C z) {
        const auto moved = [&](double v, double t) { return high.real().add(from_double(v), exact ? Ball{} : scaled(from_double(t), -c.width)); };
        return ComplexBall{moved(z.real(), c.at.real()), moved(z.imag(), c.at.imag())};
    };
    const ComplexBall got = f.ball(low, ball(c.x), ball(c.y));
    const ComplexBall more = f.ball(high, point(c.x), point(c.y));
    if (got.usable() && more.usable() && !overlap(got, more)) {
        return "a number of the ball has its value outside";
    }
    if (got.failure() && !more.failure()) {
        return "a failure for a ball with good numbers";
    }
    if (exact) {
        // For an exact argument only a singularity is an obstacle, and the result is sharp.
        const C v = f.value(c.x, c.y);
        const bool singular = !std::isfinite(v.real()) || !std::isfinite(v.imag()) || (c.x == C{} && (f.name == "log" || f.name == "argument" || f.name == "pow"));
        if (got.usable() == singular) {
            return "which arguments have a value";
        }
        if (!singular && (got.re.r + got.im.r).top() > std::max<std::int64_t>(upper_bound(got).top(), -4) - c.bits + 24) {
            return "not sharp";
        }
        if (!singular && !overlap(got, widened(complex_ball(v), power_of_two(static_cast<std::int64_t>(std::ceil(std::log2(std::abs(v) + 0.02))) - 38)))) {
            return "not the value of std::complex";
        }
    }
    return fuzz::pass();
}

auto unity(std::int64_t k, std::int64_t n, std::int64_t bits) -> fuzz::Verdict {
    const ComplexArithmetic a{bits};
    const ComplexBall w = a.root_of_unity(k, n);
    const ComplexBall one = complex_ball(1);
    const double angle = 2.0 * std::numbers::pi * static_cast<double>(k % n) / static_cast<double>(n);
    return holds(overlap(a.power(w, n), one) && overlap(a.multiply(w, a.root_of_unity(-k, n)), one) && overlap(w, widened(complex_ball(std::polar(1.0, angle)), power_of_two(-40))) && a.root_of_unity(k, -n).failure() == MathError::domain_error, "a root of unity");
}

auto bounds(double x, double y, std::int64_t e) -> fuzz::Verdict {
    const ComplexBall z = widened(complex_ball(C{x, y}), power_of_two(e));
    const double r = std::ldexp(1.0, static_cast<int>(e));
    // The bounds have 32 bits: which side of an edge this near a number lies is not told.
    if (std::abs(std::abs(x) - r) < 1e-6 * r || std::abs(std::abs(y) - r) < 1e-6 * r) {
        return fuzz::skip();
    }
    const double bound = std::ldexp(static_cast<double>(upper_bound(z).m), static_cast<int>(upper_bound(z).e));
    if (bound < std::abs(C{std::abs(x) + r, std::abs(y) + r}) || bound > 1.001 * (std::abs(x) + std::abs(y) + 2.0 * r)) {
        return "upper_bound";
    }
    if (z.may_be_zero() != (std::abs(x) <= r && std::abs(y) <= r)) {
        return "may_be_zero";
    }
    if (overlap(z, complex_ball(0)) != (std::abs(x) <= r && std::abs(y) <= r) || overlap(conjugate(z), -(-conjugate(z))) != true) {
        return "overlap";
    }
    if (z.exact_zero() || z.is_real() || complex_ball(C{x, 0.0}).is_real() != true || complex_ball(C{0.0, 0.0}).exact_zero() != true) {
        return "is_real or exact_zero";
    }
    const ComplexArithmetic a{100};
    const auto third = BigRational::make(BigInt::from_i64(static_cast<std::int64_t>(x)), BigInt::from_i64(3)).value_or(BigRational{});
    return holds(overlap(a.multiply(real_ball(a.rational(third)), complex_ball(3)), complex_ball(static_cast<std::int64_t>(x))) && to_bounded(z).transform([&](const ComplexBounded& b) { return b.re.to_double() == x && b.im.to_double() == y && b.radius.to_double() == r; }).value_or(false), "rational or to_bounded");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.big_complex", 400)
        .law("inclusion", inclusion, cases())
        .law("root_of_unity", unity, fuzz::integers(-50, 50), fuzz::integers(1, 40), fuzz::integers(60, 300))
        .law("upper_bound", bounds, fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0), fuzz::integers(-40, 4))
        .law("overlap", bounds, fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0), fuzz::integers(-40, 4))
        .law("to_bounded", bounds, fuzz::reals(-9.0, 9.0), fuzz::reals(-9.0, 9.0), fuzz::integers(-40, 4))
        .excluded("real_ball", "in the law inclusion")
        .excluded("complex_ball", "in every law")
        .excluded("complex_failure", "in root_of_unity")
        .excluded("widened", "in every law")
        .excluded("conjugate", "in the law overlap, and in every division")
        .run();
}
