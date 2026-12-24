// Fuzz tests for nimblecas.big_zeta (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every value with few bits has to hold the value with many more bits at a point of the argument's ball. The functional equations of the functions
// are checked between balls of very different ways: other shifts, other arguments, other formulas.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.diophantine;
import nimblecas.special;
import nimblecas.zeta_functions;
import nimblecas.fuzz;
import nimblecas.big_zeta;

using namespace nimblecas;
using balls::Ball;
using balls::complex_ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;
using balls::ComplexBounded;
using balls::power_of_two;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Case {
    C z;
    C q;
    std::int64_t bits = 100;
    std::int64_t width = 60;  // the radius of z is 2^-width; none above 100
    std::int64_t order = 0;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[z ({}, {}), q ({}, {}), {} bits, radius 2^-{}, order {}]", z.real(), z.imag(), q.real(), q.imag(), bits, width, order); }
};
auto cases(double left, double right, double up) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        // Sixteenths, a third of them on the real axis.
        const auto part = [&](double lo, double hi) { return std::floor((lo + (hi - lo) * static_cast<double>(s.below(1001)) / 1000.0) * 16.0) / 16.0; };
        Case c;
        const double x = part(left, right);
        const double y = s.below(3) == 0 ? 0.0 : part(-up, up);
        const double u = part(0.1, 6.0) + 0.0625;
        const double v = s.below(2) == 0 ? 0.0 : part(-3.0, 3.0);
        c.z = {x, y};
        c.q = {u, v};
        c.bits = static_cast<std::int64_t>(s.below(160)) + 60;
        c.width = static_cast<std::int64_t>(s.below(120)) + 30;
        c.order = static_cast<std::int64_t>(s.below(5));
        return c;
    }};
}
auto ball_of(const Case& c) -> ComplexBall { return c.width > 100 ? complex_ball(c.z) : widened(complex_ball(c.z), power_of_two(-c.width)); }
// A point of that ball, half way to its edge.
auto point_of(const Case& c) -> ComplexBall { return c.width > 100 ? complex_ball(c.z) : ComplexArithmetic{600}.add(complex_ball(c.z), ComplexBall{balls::from_double(std::ldexp(0.5, static_cast<int>(-c.width))), balls::from_double(std::ldexp(-0.5, static_cast<int>(-c.width)))}); }
auto whole_number(C z) -> bool { return z.imag() == 0.0 && z.real() == std::round(z.real()); }

using Function = std::function<ComplexBall(const ComplexArithmetic&, const ComplexBall&)>;
// Few bits against many, and for an exact argument the few bits have to be there.
auto included(const Case& c, const Function& f, std::string_view name) -> std::optional<std::string> {
    const ComplexBall few = f(ComplexArithmetic{c.bits}, ball_of(c));
    const ComplexBall many = f(ComplexArithmetic{2 * c.bits + 150}, point_of(c));
    if (few.usable() && many.usable() && !overlap(few, many)) {
        return std::format("{}: the value lies outside", name);
    }
    if (few.failure() && !many.failure()) {
        return std::format("{}: a failure for a ball with good numbers", name);
    }
    if (c.width > 100 && few.usable() != many.usable()) {
        return std::format("{}: few bits are not enough for any bound", name);
    }
    if (c.width > 100 && few.usable() && balls::Radius{few.re.r + few.im.r}.top() > std::max<std::int64_t>(upper_bound(few).top(), 0) - c.bits + 40) {
        return std::format("{}: not sharp", name);
    }
    return std::nullopt;
}
auto near(const ComplexBall& a, const Result<C>& b, double tolerance) -> bool {
    return !b || b.transform([&](C v) { return overlap(a, widened(complex_ball(v), power_of_two(static_cast<std::int64_t>(std::ceil(std::log2((std::abs(v) + 1e-3) * tolerance)))))); }).value_or(false);
}

auto gammas(const Case& c) -> fuzz::Verdict {
    const std::array<std::pair<std::string_view, Function>, 4> all{{{"log_gamma", [](const ComplexArithmetic& a, const ComplexBall& z) { return balls::log_gamma(a, z); }},
                                                                    {"gamma", [](const ComplexArithmetic& a, const ComplexBall& z) { return balls::gamma(a, z); }},
                                                                    {"reciprocal_gamma", [](const ComplexArithmetic& a, const ComplexBall& z) { return balls::reciprocal_gamma(a, z); }},
                                                                    {"polygamma", [&](const ComplexArithmetic& a, const ComplexBall& z) { return balls::polygamma(a, c.order, z); }}}};
    for (const auto& [name, f] : all) {
        if (const auto fault = included(c, f, name)) {
            return *fault;
        }
    }
    const bool pole = whole_number(c.z) && c.z.real() <= 0.0;
    const ComplexArithmetic a{c.bits + 40};
    const ComplexBall z = complex_ball(c.z);
    const ComplexBall next = a.add(z, complex_ball(1));
    if (balls::gamma(a, z).failure().has_value() != pole || balls::polygamma(a, c.order, z).failure().has_value() != pole || balls::reciprocal_gamma(a, z).exact_zero() != pole) {
        return "where the poles are";
    }
    if (pole) {
        return fuzz::pass();
    }
    // gamma(z + 1) = z gamma(z), also for the logarithm: log gamma(z + 1) = log z + log gamma(z).
    if (!overlap(balls::gamma(a, next), a.multiply(z, balls::gamma(a, z))) || !overlap(balls::log_gamma(a, next), a.add(a.log(z), balls::log_gamma(a, z))) || !overlap(a.exp(balls::log_gamma(a, z)), balls::gamma(a, z))) {
        return "the step to z + 1";
    }
    // Reflection and duplication.
    if (!overlap(a.multiply(a.multiply(balls::gamma(a, z), balls::reciprocal_gamma(a, a.subtract(complex_ball(1), z))), complex_ball(1)), a.multiply(a.multiply(balls::gamma(a, z), balls::gamma(a, z)), a.multiply(a.sin_pi(z), a.real().divide(balls::whole(1), a.real().pi())))) && !whole_number(c.z)) {
        return "reflection";
    }
    const ComplexBall half = a.add(z, complex_ball({0.5, 0.0}));
    const ComplexBall twice = a.multiply(z, balls::whole(2));
    if (!(whole_number(2.0 * c.z) && c.z.real() <= 0.0) &&
        !overlap(a.multiply(balls::gamma(a, z), balls::gamma(a, half)), a.multiply(a.multiply(a.pow(complex_ball(2), a.subtract(complex_ball(1), twice)), a.real().sqrt(a.real().pi())), balls::gamma(a, twice)))) {
        return "duplication";
    }
    // psi^(m)(z + 1) - psi^(m)(z) = (-1)^m m! z^-(m + 1).
    const std::int64_t factorial = std::array<std::int64_t, 5>{1, 1, 2, 6, 24}.at(static_cast<std::size_t>(c.order));
    if (!overlap(a.subtract(balls::polygamma(a, c.order, next), balls::polygamma(a, c.order, z)), a.multiply(a.power(z, -c.order - 1), balls::whole(c.order % 2 == 0 ? factorial : -factorial)))) {
        return "the step of polygamma";
    }
    // psi^(m)(z) = (-1)^(m + 1) m! zeta(m + 1, z).
    if (c.order > 0 && c.z.real() > 0.0 && !overlap(balls::polygamma(a, c.order, z), a.multiply(balls::hurwitz_zeta_series(a, complex_ball(c.order + 1), z, 0).front(), balls::whole(c.order % 2 == 1 ? factorial : -factorial)))) {
        return "polygamma and Hurwitz";
    }
    return holds(near(balls::log_gamma(a, z), c.z.imag() == 0.0 && c.z.real() < 0.0 ? Result<C>{std::unexpected(MathError::domain_error)} : complex_log_gamma(c.z), 1e-10) && near(balls::polygamma(a, 0, z), complex_digamma(c.z), 1e-10), "nimblecas.special");
}

auto zetas(const Case& c) -> fuzz::Verdict {
    const std::array<std::pair<std::string_view, Function>, 4> all{{{"zeta", [](const ComplexArithmetic& a, const ComplexBall& s) { return balls::zeta(a, s); }},
                                                                    {"eta", [](const ComplexArithmetic& a, const ComplexBall& s) { return balls::dirichlet_eta(a, s); }},
                                                                    {"beta", [](const ComplexArithmetic& a, const ComplexBall& s) { return balls::dirichlet_beta(a, s); }},
                                                                    {"hurwitz", [&](const ComplexArithmetic& a, const ComplexBall& s) { return balls::hurwitz_zeta_series(a, s, complex_ball(c.q), c.order).back(); }}}};
    for (const auto& [name, f] : all) {
        if (const auto fault = included(c, f, name)) {
            return *fault;
        }
    }
    const ComplexArithmetic a{c.bits + 40};
    const ComplexBall s = complex_ball(c.z);
    const ComplexBall q = complex_ball(c.q);
    const bool pole = c.z == C{1.0, 0.0};
    if (balls::zeta(a, s).failure().has_value() != pole || !balls::dirichlet_eta(a, s).usable() || !balls::dirichlet_beta(a, s).usable()) {
        return "where the pole is";
    }
    if (pole) {
        return fuzz::pass();
    }
    // By the functional equation for Re s < 0, and without it.
    const ComplexBall direct = balls::hurwitz_zeta_series(a, s, complex_ball(1), 0).front();
    if (!overlap(balls::zeta(a, s), direct)) {
        return "the functional equation";
    }
    const auto hurwitz = [&](const ComplexBall& at) { return balls::hurwitz_zeta_series(a, s, at, 0).front(); };
    if (!overlap(a.subtract(hurwitz(q), hurwitz(a.add(q, complex_ball(1)))), a.pow(q, -s))) {
        return "the step to q + 1";
    }
    // zeta(s, q / 2) + zeta(s, (q + 1) / 2) = 2^s zeta(s, q).
    const auto half = [&](const ComplexBall& v) { return a.divide(v, balls::whole(2)); };
    if (!overlap(a.add(hurwitz(half(q)), hurwitz(half(a.add(q, complex_ball(1))))), a.multiply(a.pow(complex_ball(2), s), hurwitz(q)))) {
        return "the multiplication theorem";
    }
    // The series at s + h, up to the term of h^9.
    const ComplexBall h = real_ball(balls::scaled(balls::whole(1), -30));
    const auto series = balls::hurwitz_zeta_series(a, s, q, 8);
    ComplexBall sum;
    for (const ComplexBall& v : series | std::views::reverse) {
        sum = a.add(a.multiply(sum, h), v);
    }
    const bool near_pole = std::abs(c.z - 1.0) < 0.1;
    if (!near_pole && !overlap(widened(sum, power_of_two(-160)), balls::hurwitz_zeta_series(a, a.add(s, h), q, 0).front())) {
        return "the derivatives";
    }
    const auto finite = balls::hurwitz_zeta_series(a, s, q, 2, true);
    const ComplexBall inverse = a.divide(complex_ball(1), a.subtract(s, complex_ball(1)));
    const auto first = balls::hurwitz_zeta_series(a, s, q, 2);
    if (!overlap(finite.front(), a.subtract(first.front(), inverse)) || !overlap(finite.back(), a.subtract(first.back(), a.power(inverse, 3)))) {
        return "the finite part";
    }
    return holds(near(direct, complex_zeta(c.z), 1e-9), "nimblecas.special");
}

auto characters(std::int64_t modulus, std::int64_t index, double x, double y) -> fuzz::Verdict {
    const C at{std::round(x * 8.0) / 8.0, std::round(y * 8.0) / 8.0};
    const ComplexArithmetic a{120};
    const ComplexBall s = complex_ball(at);
    const auto chi = diophantine::dirichlet_character(static_cast<std::uint64_t>(modulus), static_cast<std::uint64_t>(index));
    return chi.transform([&](const diophantine::DirichletCharacter& c) -> fuzz::Verdict {
        const ComplexBall value = balls::dirichlet_l(a, s, c);
        const bool principal = index == 0;
        if (value.failure().has_value() != (principal && at == C{1.0, 0.0})) {
            return "where the pole is";
        }
        if (principal && value.usable()) {
            // zeta(s) times 1 - p^-s for the primes of the modulus.
            ComplexBall expected = balls::zeta(a, s);
            for (std::int64_t p = 2; p <= modulus; ++p) {
                const bool prime = std::ranges::none_of(std::views::iota(std::int64_t{2}, p), [&](std::int64_t d) { return p % d == 0; });
                if (prime && modulus % p == 0) {
                    expected = a.multiply(expected, a.subtract(complex_ball(1), a.pow(complex_ball(p), -s)));
                }
            }
            return holds(overlap(value, expected), "the principal character");
        }
        return holds(!value.usable() || near(value, dirichlet_l(at, c), 1e-9), "nimblecas.zeta_functions");
    }).value_or(fuzz::skip());
}

// What the functions with a precision promise.
auto promised(const Case& c) -> fuzz::Verdict {
    const std::int64_t prec = c.bits;
    const ComplexBall z = complex_ball(c.z);
    const auto kept = [&](const Result<ComplexBounded>& v, const Function& f) {
        return v.transform([&](const ComplexBounded& b) {
            const Ball radius = balls::from_bigfloat(b.radius);
            const ComplexBall middle{balls::from_bigfloat(b.re), balls::from_bigfloat(b.im)};
            const bool small = radius.exact_zero() || radius.top() <= std::max(upper_bound(middle).top() - prec, 1 - 2 * prec);
            return small && overlap(widened(middle, balls::upper_bound(radius)), f(ComplexArithmetic{3 * prec}, z));
        }).value_or(f(ComplexArithmetic{100}, z).failure() == MathError::domain_error);
    };
    if (!kept(to_precision([&](const ComplexArithmetic& a) { return a.exp(z); }, prec), [](const auto& a, const auto& v) { return a.exp(v); })) {
        return "exp";
    }
    const auto last = [&](const ComplexArithmetic& a, const std::vector<ComplexBall>& s) { return c.order < 2 ? s.back() : a.multiply(s.back(), balls::whole(std::array<std::int64_t, 5>{1, 1, 2, 6, 24}.at(static_cast<std::size_t>(c.order)))); };
    if (!kept(big_log_gamma(z, prec), [](const auto& a, const auto& v) { return balls::log_gamma(a, v); }) || !kept(big_gamma(z, prec), [](const auto& a, const auto& v) { return balls::gamma(a, v); }) ||
        !kept(big_polygamma(c.order, z, prec), [&](const auto& a, const auto& v) { return balls::polygamma(a, c.order, v); })) {
        return "gamma";
    }
    if (!kept(big_zeta(z, prec), [](const auto& a, const auto& v) { return balls::zeta(a, v); }) || !kept(big_dirichlet_eta(z, prec), [](const auto& a, const auto& v) { return balls::dirichlet_eta(a, v); }) ||
        !kept(big_dirichlet_beta(z, prec), [](const auto& a, const auto& v) { return balls::dirichlet_beta(a, v); })) {
        return "zeta";
    }
    if (!kept(big_hurwitz_zeta(z, complex_ball(c.q), c.order, prec), [&](const auto& a, const auto& v) { return last(a, balls::hurwitz_zeta_series(a, v, complex_ball(c.q), c.order)); })) {
        return "hurwitz";
    }
    // gamma_n(q + 1) = gamma_n(q) - log(q)^n / q.
    const ComplexArithmetic a{prec + 40};
    const auto stieltjes = [&](C q) {
        return big_stieltjes(c.order, complex_ball(q), prec).transform([](const ComplexBounded& b) { return widened(ComplexBall{balls::from_bigfloat(b.re), balls::from_bigfloat(b.im)}, balls::upper_bound(balls::from_bigfloat(b.radius))); }).value_or(balls::complex_failure(MathError::domain_error));
    };
    const ComplexBall q = complex_ball(c.q);
    return holds(overlap(stieltjes(c.q + 1.0), a.subtract(stieltjes(c.q), a.divide(a.power(a.log(q), c.order), q))), "the constants of Stieltjes");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.big_zeta", 12)
        .law("log_gamma", gammas, cases(-9.0, 14.0, 12.0))
        .law("reciprocal_gamma", gammas, cases(-3.0, 3.0, 2.0))
        .law("gamma", gammas, cases(-40.0, 40.0, 40.0))
        .law("polygamma", gammas, cases(-6.0, 6.0, 6.0))
        .law("zeta", zetas, cases(-6.0, 8.0, 12.0))
        .law("hurwitz_zeta_series", zetas, cases(-2.0, 3.0, 4.0))
        .law("dirichlet_eta", zetas, cases(0.0, 2.0, 1.0))
        .law("dirichlet_beta", zetas, cases(0.0, 2.0, 1.0))
        .law("dirichlet_l", characters, fuzz::integers(1, 13), fuzz::integers(0, 11), fuzz::reals(-2.0, 4.0), fuzz::reals(-3.0, 3.0))
        .law("to_precision", promised, cases(-4.0, 5.0, 6.0))
        .law("big_log_gamma", promised, cases(0.0, 3.0, 1.0))
        .law("big_gamma", promised, cases(-4.0, 5.0, 6.0))
        .law("big_polygamma", promised, cases(-4.0, 5.0, 6.0))
        .law("big_hurwitz_zeta", promised, cases(-4.0, 5.0, 6.0))
        .law("big_zeta", promised, cases(-4.0, 5.0, 6.0))
        .law("big_dirichlet_eta", promised, cases(-4.0, 5.0, 6.0))
        .law("big_dirichlet_beta", promised, cases(-4.0, 5.0, 6.0))
        .law("big_stieltjes", promised, cases(-4.0, 5.0, 6.0))
        .excluded("big_dirichlet_l", "the law dirichlet_l, with the same loop as the others")
        .run();
}
