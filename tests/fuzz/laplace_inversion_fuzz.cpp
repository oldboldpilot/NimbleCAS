// Fuzz tests for nimblecas.laplace_inversion (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Sums of (A (s + a) + B b) / ((s + a)^2 + b^2), the transforms of exp(-a t) (A cos(b t) + B sin(b t)): the value has to be this one within the error that is
// given, and that error has to be small.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigfloat;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.fuzz;
import nimblecas.laplace_inversion;

using namespace nimblecas;
using balls::Arithmetic;
using balls::Ball;
using balls::ComplexArithmetic;
using balls::ComplexBall;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Term {
    double a = 0.0;
    double b = 0.0;
    double even = 0.0;
    double odd = 0.0;
};
struct Case {
    std::vector<Term> terms;
    double t = 1.0;
    std::int64_t prec = 60;
    [[nodiscard]] auto to_string() const -> std::string {
        std::string out = std::format("[t {}, {} bits", t, prec);
        for (const Term& v : terms) {
            out += std::format(", exp(-{} t) ({} cos {} t + {} sin)", v.a, v.even, v.b, v.odd);
        }
        return out + "]";
    }
    [[nodiscard]] auto where() const -> LaplaceSingularities {
        return {.abscissa = std::ranges::max(terms | std::views::transform([](const Term& v) { return -v.a; })), .height = std::ranges::max(terms | std::views::transform(&Term::b))};
    }
};
// All numbers are multiples of 1/8.
auto cases(double highest) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const auto eighths = [&](std::int64_t lo, std::int64_t hi) { return static_cast<double>(static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(hi - lo + 1))) + lo) / 8.0; };
        Case c;
        const std::uint64_t count = s.below(3) + 1;
        for (std::uint64_t k = 0; k < count; ++k) {
            Term v;
            v.a = eighths(-8, 24);
            v.b = s.below(3) == 0 ? 0.0 : eighths(1, static_cast<std::int64_t>(8.0 * highest));
            v.even = eighths(-16, 16);
            v.odd = eighths(-16, 16);
            c.terms.push_back(v);
        }
        c.t = eighths(1, 40);
        c.prec = static_cast<std::int64_t>(s.below(100)) + 20;
        return c;
    }};
}
auto image(const std::vector<Term>& terms, C s) -> C {
    return std::ranges::fold_left(terms, C{}, [&](C sum, const Term& v) {
        const C z = s + v.a;
        return sum + (v.even * z + v.odd * v.b) / (z * z + v.b * v.b);
    });
}
auto original(const std::vector<Term>& terms, double t) -> double {
    return std::ranges::fold_left(terms, 0.0, [&](double sum, const Term& v) { return sum + std::exp(-v.a * t) * (v.even * std::cos(v.b * t) + v.odd * std::sin(v.b * t)); });
}
auto size(const std::vector<Term>& terms, double t) -> double {
    return std::ranges::fold_left(terms, 0.0, [&](double sum, const Term& v) { return sum + std::exp(-v.a * t) * (std::abs(v.even) + std::abs(v.odd)); });
}
auto formula(const std::vector<Term>& terms) -> Expr {
    std::vector<Expr> sum;
    for (const Term& v : terms) {
        const auto eighth = [](double x) { return Expr::rational(static_cast<std::int64_t>(8.0 * x), 8).value_or(Expr::integer(0)); };
        const Expr z = Expr::sum({Expr::symbol("p"), eighth(v.a)});
        const Expr below = Expr::sum({Expr::power(z, Expr::integer(2)), Expr::power(eighth(v.b), Expr::integer(2))});
        sum.push_back(Expr::product({Expr::sum({Expr::product({eighth(v.even), z}), Expr::product({eighth(v.odd), eighth(v.b)})}), Expr::power(below, Expr::integer(-1))}));
    }
    return Expr::sum(std::move(sum));
}

// Within 10 errors, and an error below `most` of what the caller allows.
auto good(const Result<LaplaceEstimate>& r, double wanted, double allowed, std::string_view what) -> fuzz::Verdict {
    return r.transform([&](const LaplaceEstimate& e) {
        return std::abs(e.value - wanted) <= 10.0 * e.error && e.error <= allowed ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} with the error {}, not {}", what, e.value, e.error, wanted)};
    }).value_or(fuzz::Verdict{std::format("{}: no answer", what)});
}
// The size of f in a neighbourhood that the method sees: exp(-a t) can be small beside the fastest growing one.
auto scale(const Case& c) -> double { return std::exp(std::max(c.where().abscissa, 0.0) * c.t) * (1.0 + size(c.terms, 0.0)); }

auto on_line(const Case& c) -> fuzz::Verdict {
    const auto f = [&](C s) -> Result<C> { return image(c.terms, s); };
    return good(inverse_laplace_at(f, c.t, {.abscissa = c.where().abscissa}), original(c.terms, c.t), 1e-6 * scale(c), "on the line");
}
auto on_hyperbola(const Case& c) -> fuzz::Verdict {
    const double wanted = original(c.terms, c.t);
    const auto f = [&](C s) -> Result<C> { return image(c.terms, s); };
    if (const auto v = good(inverse_laplace_at(f, c.t, c.where()), wanted, 1e-6 * scale(c), "with the height known")) {
        return v;
    }
    if (const auto v = good(inverse_laplace_at(formula(c.terms), "p", c.t, c.where()), wanted, 1e-6 * scale(c), "a formula")) {
        return v;
    }
    // Poles on the real axis: the points alone.
    auto real = c.terms;
    for (Term& v : real) {
        v.b = 0.0;
    }
    const auto sum = laplace_contour(c.t, 12, c.where().abscissa).transform([&](const std::vector<LaplaceNode>& nodes) {
        return std::ranges::fold_left(nodes, 0.0, [&](double s, const LaplaceNode& n) { return s + (n.weight * image(real, n.s)).real(); });
    });
    return holds(sum.transform([&](double v) { return std::abs(v - original(real, c.t)) <= 1e-9 * scale(c); }).value_or(false), "laplace_contour");
}
auto from_real(const Case& c) -> fuzz::Verdict {
    // Without oscillations, and no fast ones among the others.
    auto real = c.terms;
    for (Term& v : real) {
        v.b = 0.0;
    }
    const auto f = [&](double s) -> Result<double> { return image(real, {s, 0.0}).real(); };
    return good(inverse_laplace_from_real(f, c.t, c.where().abscissa), original(real, c.t), 0.05 * scale(c), "inverse_laplace_from_real");
}

auto big_original(const std::vector<Term>& terms, const Ball& t) -> Ball {
    const Arithmetic a{600};
    return std::ranges::fold_left(terms, Ball{}, [&](const Ball& sum, const Term& v) {
        const auto [sine, cosine] = a.sincos(a.multiply(balls::from_double(v.b), t));
        const Ball wave = a.add(a.multiply(balls::from_double(v.even), cosine), a.multiply(balls::from_double(v.odd), sine));
        return a.add(sum, a.multiply(a.exp(-a.multiply(balls::from_double(v.a), t)), wave));
    });
}
auto big_image(const std::vector<Term>& terms, const ComplexArithmetic& a, const ComplexBall& s) -> ComplexBall {
    const auto number = [](double v) { return balls::complex_ball({v, 0.0}); };
    return std::ranges::fold_left(terms, ComplexBall{}, [&](const ComplexBall& sum, const Term& v) {
        const ComplexBall z = a.add(s, number(v.a));
        const ComplexBall above = a.add(a.multiply(number(v.even), z), a.multiply(number(v.odd), number(v.b)));
        return a.add(sum, a.divide(above, a.add(a.multiply(z, z), a.multiply(number(v.b), number(v.b)))));
    });
}
auto holds_value(const Result<balls::Bounded>& r, const Ball& wanted, std::int64_t prec) -> bool {
    return r.transform([&](const balls::Bounded& v) {
        const Ball middle = balls::from_bigfloat(v.middle);
        const Ball radius = balls::from_bigfloat(v.radius);
        return overlap(real_ball(widened(middle, balls::upper_bound(radius))), real_ball(wanted)) && radius.top() <= std::max(middle.top() + 1 - prec, -2 * prec + 1);
    }).value_or(false);
}
auto big(const Case& c) -> fuzz::Verdict {
    const BigRational t = BigRational::make(BigInt::from_i64(static_cast<std::int64_t>(8.0 * c.t)), BigInt::from_i64(8)).value_or(BigRational{});
    const auto f = [&](const ComplexArithmetic& a, const ComplexBall& s) { return big_image(c.terms, a, s); };
    if (!holds_value(big_inverse_laplace_at(f, t, c.where(), c.prec), big_original(c.terms, balls::from_double(c.t)), c.prec)) {
        return "big_inverse_laplace_at";
    }
    auto real = c.terms;
    for (Term& v : real) {
        v.b = 0.0;
    }
    const std::int64_t prec = std::min<std::int64_t>(c.prec, 50);
    const auto g = [&](const Arithmetic& a, const Ball& s) {
        return std::ranges::fold_left(real, Ball{}, [&](const Ball& sum, const Term& v) { return a.add(sum, a.divide(balls::from_double(v.even), a.add(s, balls::from_double(v.a)))); });
    };
    return holds(holds_value(big_inverse_laplace_from_real(g, t, c.where().abscissa, prec), big_original(real, balls::from_double(c.t)), prec), "big_inverse_laplace_from_real");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.laplace_inversion", 60)
        .law("inverse_laplace_at", on_line, cases(4.0))
        .law("laplace_contour", on_hyperbola, cases(2.0))
        .law("inverse_laplace_from_real", from_real, cases(1.0))
        .law("big_inverse_laplace_at", big, cases(3.0))
        .law("big_inverse_laplace_from_real", big, cases(1.0))
        .run();
}
