// Fuzz tests for nimblecas.contour_integrals (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.quadrature;
import nimblecas.evalnum;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.contour_integrals;

using namespace nimblecas;
using std::numbers::pi;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using C = std::complex<double>;
using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
const Expr kX = Expr::symbol("x");
auto points(double size) -> fuzz::Domain<C> { return fuzz::complex_of(fuzz::reals(-size, size), fuzz::reals(-size, size)); }

// Winding number by many small steps.
auto stepped(const Contour& c, C p) -> std::optional<int> {
    double sum = 0.0;
    for (const Contour::Piece& piece : c.pieces()) {
        C last = piece.at(0.0) - p;
        for (int k = 1; k <= 3000; ++k) {
            const C next = piece.at(k / 3000.0) - p;
            if (std::abs(next) < 0.02) {
                return std::nullopt;
            }
            sum += std::arg(next / last);
            last = next;
        }
    }
    return static_cast<int>(std::lround(sum / (2 * pi)));
}
auto windings(const std::vector<C>& corners, double sweep, C p) -> Verdict {
    const auto polygon = Contour::polygon(corners);
    if (polygon) {
        const auto want = stepped(*polygon, p);
        if (want && winding_about(*polygon, p) != *want) {
            return "a polygon";
        }
        if (want && winding_about(polygon->reversed(), p) != -*want) {
            return "a reversed polygon";
        }
    }
    // An arc of any length, closed by its chord.
    const auto closed = Contour::arc({0.5, 0.25}, 1.5, 0.3, sweep).and_then([](const Contour& arc) {
        const Contour::Piece& a = arc.pieces().front();
        return Contour::line(a.to, a.from).and_then([&](const Contour& chord) { return arc.then(chord); });
    });
    if (!closed) {
        return fuzz::skip();
    }
    const auto want = stepped(*closed, p);
    return !want || winding_about(*closed, p) == *want ? fuzz::pass() : Verdict{"an arc"};
}

auto shapes(double a, double b, double c) -> Verdict {
    const auto key = Contour::keyhole(a, b, c);
    // A point nearer to the contour than 1e-12 of its size counts as a point on it.
    if (key && a > 1e-20 * b && (!key->is_closed() || winding_about(*key, -std::sqrt(a) * std::sqrt(b)) != 1)) {
        return "a keyhole";
    }
    const auto top = Contour::upper_semicircle(a);
    if (top && winding_about(*top, C{0.0, a / 2}) != 1) {
        return "a half disc";
    }
    const auto circle = Contour::circle({b, c}, a);
    return circle && std::abs(b) + std::abs(c) < 1e3 * a && winding_about(*circle, C{b, c}) != 1 ? Verdict{"a circle"} : fuzz::pass();
}

// The integral of a polynomial over any path is the difference of its antiderivative.
auto antiderivative(const std::vector<C>& c, C from, C to, double sweep) -> Verdict {
    const auto path = Contour::line(from, to).and_then([&](const Contour& l) {
        return Contour::arc(to - 1.0, 1.0, 0.0, sweep).and_then([&](const Contour& a) { return l.then(a); });
    });
    if (!path) {
        return fuzz::skip();
    }
    const auto value = [&](C z, bool integrated) {
        C sum{};
        for (const auto& [n, a] : std::views::zip(std::views::iota(0), c)) {
            sum += integrated ? a * std::pow(z, n + 1) / static_cast<double>(n + 1) : a * std::pow(z, n);
        }
        return sum;
    };
    const auto r = integrate_along([&](C z) { return value(z, false); }, *path);
    const C want = value(path->pieces().back().to, true) - value(from, true);
    return r && std::abs(r->value - want) <= 1e-7 * (1.0 + std::abs(want)) + r->error ? fuzz::pass() : Verdict{"the integral"};
}

// With known zeros and poles: their count, the Laurent coefficients, and the count from the coefficients.
auto counts(const std::vector<C>& zeros, const std::vector<C>& poles, double radius) -> Verdict {
    const auto close = [&](C z) { return std::abs(std::abs(z) - radius) < 0.05; };
    if (std::ranges::any_of(zeros, close) || std::ranges::any_of(poles, close)) {
        return fuzz::skip();
    }
    const PlaneFunction f = [&](C z) {
        C v{1.0, 0.5};
        std::ranges::for_each(zeros, [&](C a) { v *= z - a; });
        std::ranges::for_each(poles, [&](C a) { v /= z - a; });
        return v;
    };
    const auto inside = [&](const std::vector<C>& v) { return static_cast<int>(std::ranges::count_if(v, [&](C a) { return std::abs(a) < radius; })); };
    const auto circle = Contour::circle(0.0, radius);
    if (!circle) { return "circle gives an error"; }
    const int want = inside(zeros) - inside(poles);
    if (zeros_minus_poles(f, *circle) != want) {
        return "the count";
    }
    const auto r = rouche_test(f, [&](C z) { return 0.5 * f(z) * std::exp(C{0.0, 1.0} * z.real()); }, *circle);
    if (!r || std::abs(r->margin - 0.5) > 1e-9 || r->of_f != want || r->of_sum != want) {
        return "Rouche";
    }
    const auto mean = numerical_laurent(f, 0.0, radius, -1, 3);
    const auto line = integrate_along(f, *circle);
    return mean && line && std::abs(C{0.0, 2 * pi} * mean->coefficients.front() - line->value) > 1e-6 * (1.0 + std::abs(line->value))
               ? Verdict{"the coefficient -1"}
               : fuzz::pass();
}
auto dominated(const Codes& c, std::int64_t top, std::int64_t bottom) -> Verdict {
    std::vector<BigRational> q;
    std::ranges::transform(c, std::back_inserter(q), [](std::int64_t n) { return BigRational::from_int(n); });
    const auto radius = BigRational::from_int(top).divide(BigRational::from_int(bottom));
    if (!radius) { return "divide gives an error"; }
    const auto n = dominated_zero_count(BigRationalPoly::from_coeffs(q), *radius);
    if (!n || !*n) {
        return fuzz::skip();
    }
    const auto circle_result = Contour::circle(0.0, radius->to_double());
    if (!circle_result) { return "circle gives an error"; }
    const auto count = zeros_minus_poles(
        [&](C z) { return std::ranges::fold_left(c | std::views::reverse, C{}, [&](C s, std::int64_t a) { return s * z + static_cast<double>(a); }); },
        *circle_result);
    return count == static_cast<int>(**n) ? fuzz::pass() : Verdict{"the count"};
}

// top(x) over the product of ((x - a)^2 + b^2)^m, or of (x + b)^m on a half line.
struct Quotient {
    Expr f = num(1);
    std::int64_t fall = 0;
};
auto quotient(const Codes& top, const Codes& below, bool half_line) -> Quotient {
    std::vector<Expr> terms{num(0)};
    std::int64_t degree = 0;
    for (const auto& [n, a] : std::views::zip(std::views::iota(0), top)) {
        terms.push_back(n == 0 ? num(a) : Expr::product({num(a), Expr::power(kX, num(n))}));
        degree = a != 0 ? n : degree;
    }
    Quotient out{Expr::sum(terms), -degree};
    for (const std::int64_t code : below) {
        const std::int64_t a = code % 3 - 1;
        const std::int64_t b = code / 3 % 3 + 1;
        const std::int64_t m = code / 9 % 2 + 1;
        const Expr x2 = Expr::sum({Expr::power(kX, num(2)), Expr::product({num(half_line ? 0 : -2 * a), kX}), num((half_line ? 0 : a * a) + b * b)});
        const Expr base = half_line && code % 2 == 0 ? Expr::sum({kX, num(b)}) : x2;
        out.f = Expr::product({out.f, Expr::power(base, num(-m))});
        out.fall += (half_line && code % 2 == 0 ? 1 : 2) * m;
    }
    return out;
}
auto numeric(const Expr& f, double from, double to, const std::function<double(double)>& weight, std::vector<double> breaks = {}) -> std::optional<double> {
    const auto r = integrate_adaptive([&](double x) { return eval_double(f, "x", x).value_or(std::nan("")) * weight(x); }, from, to,
                                      {.absolute = 1e-9, .relative = 1e-9, .max_evaluations = 40000, .breakpoints = std::move(breaks)});
    return r ? std::optional{r->value} : std::nullopt;
}
constexpr double kInf = std::numeric_limits<double>::infinity();
auto agrees(const Result<Expr>& exact, C want) -> bool {
    const auto v = exact ? eval_complex(*exact, {}) : make_error<C>(MathError::undefined_value);
    return v && std::abs(*v - want) <= 1e-6 * (1.0 + std::abs(want));
}

auto whole_line(const Codes& top, const Codes& below, std::int64_t k) -> Verdict {
    const auto [f, fall] = quotient(top, below, false);
    const bool zero = std::ranges::all_of(top, [](std::int64_t a) { return a == 0; });
    const auto exact = real_line_integral(f, "x");
    if (fall < 2 && !zero) {
        return exact ? Verdict{"a divergent integral has a value"} : fuzz::pass();
    }
    const auto want = numeric(f, -kInf, kInf, [](double) { return 1.0; });
    if (want && !agrees(exact, *want)) {
        return "the line: " + f.to_string();
    }
    if (k == 0) {
        return fuzz::pass();
    }
    // On a finite range, the oscillating rest being at most 2 |f| there.
    const auto wave = fourier_integral(f, "x", num(k));
    const auto v = wave ? eval_complex(*wave, {}) : make_error<C>(wave.error());
    if (!v) {
        return "no Fourier integral";
    }
    if (fall < 4) {
        return fuzz::pass();
    }
    const double w = static_cast<double>(k);
    const auto re = numeric(f, -400.0, 400.0, [w](double x) { return std::cos(w * x); }, {-20, -5, 0, 5, 20});
    const auto im = numeric(f, -400.0, 400.0, [w](double x) { return std::sin(w * x); }, {-20, -5, 0, 5, 20});
    return !re || !im || std::abs(*v - C{*re, *im}) < 1e-5 * (1.0 + std::abs(*v)) ? fuzz::pass() : Verdict{"the Fourier integral of " + f.to_string()};
}

auto half_line(const Codes& top, const Codes& below, std::int64_t p) -> Verdict {
    const auto [f, fall] = quotient(top, below, true);
    if (fall < 2) {
        return fuzz::skip();
    }
    const auto by_square = [&](const std::function<double(double)>& weight) {
        // x = u^4 takes the root and the logarithm out of 0.
        return integrate_adaptive(
            [&](double u) { return eval_double(f, "x", u * u * u * u).value_or(std::nan("")) * weight(u * u * u * u) * 4 * u * u * u; }, 0.0, kInf,
            {.absolute = 1e-9, .relative = 1e-9, .max_evaluations = 40000});
    };
    const auto check = [&](const Result<Expr>& exact, const std::function<double(double)>& weight) {
        const auto want = by_square(weight);
        return !want || agrees(exact, want->value);
    };
    if (!check(half_line_integral(f, "x"), [](double) { return 1.0; })) {
        return "the half line: " + f.to_string();
    }
    if (!check(half_line_log_integral(f, "x"), [](double x) { return std::log(x); })) {
        return "with ln x: " + f.to_string();
    }
    const auto s = expr_ratio(p, 4);
    return check(mellin_integral(f, "x", s), [p](double x) { return std::pow(x, static_cast<double>(p) / 4 - 1); })
               ? fuzz::pass()
               : Verdict{"with a power: " + f.to_string()};
}

auto period(const Codes& a, std::int64_t b, std::int64_t k) -> Verdict {
    const auto wave = [](const std::string& name, std::int64_t n) { return Expr::apply(name, {Expr::product({num(n), kX})}); };
    Expr top = num(0);
    for (const auto& [n, c] : std::views::zip(std::views::iota(1), a)) {
        top = Expr::sum({top, Expr::product({num(c), wave(n % 2 == 0 ? "sin" : "cos", n)})});
    }
    // The zeros of b + cos stay off the circle.
    const Expr f = Expr::product({top, Expr::power(Expr::sum({num(b), wave("cos", k)}), num(-1))});
    const auto want = numeric(f, 0.0, 2 * pi, [](double) { return 1.0; });
    const auto exact = full_period_integral(f, "x");
    return want && agrees(exact, *want) ? fuzz::pass() : Verdict{f.to_string() + (exact ? " is not " + exact->to_string() : std::string{" refused"})};
}

// The theorem against the integral itself, on a square.
auto theorem(const Codes& top, const Codes& below, C centre) -> Verdict {
    const auto [f, fall] = quotient(top, below, false);
    const std::vector<C> corners{centre + C{-1.3, -1.7}, centre + C{1.9, -1.1}, centre + C{1.4, 1.6}, centre + C{-1.8, 1.2}};
    const auto path = Contour::polygon(corners);
    if (!path) { return "polygon gives an error"; }
    const auto exact = residue_theorem(f, "x", *path);
    const auto want = integrate_along([&](C z) { return eval_complex(f, {{"x", z}}).value_or(C{std::nan(""), 0.0}); }, *path,
                                      {.absolute = 1e-8, .relative = 1e-8, .max_evaluations = 4000});
    // Twice round, and backwards, the integral is twice as large, and the opposite.
    const auto twice = path->then(*path).and_then([&](const Contour& c) { return residue_theorem(f, "x", c); });
    const auto back = residue_theorem(f, "x", path->reversed());
    return !want || !exact || (agrees(exact, want->value) && agrees(twice, 2.0 * want->value) && agrees(back, -want->value)) ? fuzz::pass() : Verdict{f.to_string()};
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    const auto top = fuzz::vectors_of(small, 1, 3);
    const auto below = fuzz::vectors_of(fuzz::integers(0, 17), 1, 2);
    return fuzz::Suite("contour_integrals", 12)
        .function("winding_about, polygon, arc, then, reversed, pieces, line", windings, fuzz::vectors_of(points(2.0), 0, 7), fuzz::reals(-20.0, 20.0), points(2.5))
        .law("keyhole, upper_semicircle, circle, is_closed", shapes, fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .function("integrate_along", antiderivative, fuzz::vectors_of(points(3.0), 1, 5), points(2.0), points(2.0), fuzz::reals(-9.0, 9.0))
        .function("zeros_minus_poles, rouche_test, numerical_laurent", counts, fuzz::vectors_of(points(2.0), 0, 5), fuzz::vectors_of(points(2.0), 0, 4), fuzz::reals(0.3, 2.5))
        .function("dominated_zero_count", dominated, fuzz::vectors_of(fuzz::integers(-20, 20), 0, 6), fuzz::integers(1, 9), fuzz::integers(1, 9))
        .function("real_line_integral, fourier_integral", whole_line, top, below, small)
        .function("half_line_integral, half_line_log_integral, mellin_integral", half_line, top, below, fuzz::integers(1, 7))
        .function("full_period_integral", period, fuzz::vectors_of(small, 1, 3), fuzz::integers(2, 4), fuzz::integers(1, 2))
        .function("residue_theorem", theorem, top, below, points(2.0))
        .function("rouche_test", [](double a, double r) { return Contour::circle(0.0, r).and_then([&](const Contour& c) { return rouche_test([](C z) { return z * z; }, [&](C z) { return a * z; }, c); }).transform([](const RoucheTest& t) { return t.margin; }); },
                  fuzz::reals(-3.0, 3.0), fuzz::reals(0.0, 3.0))
        .function("numerical_laurent", [](C centre, double r, std::int64_t n) { return numerical_laurent([](C z) { return 1.0 / (z * z + 1.0); }, centre, r, -static_cast<int>(n), static_cast<int>(n)).transform([](const NumericalLaurent& l) { return l.coefficients; }); },
                  points(2.0), fuzz::reals(0.0, 3.0), fuzz::integers(-1, 8))
        .function("fourier_integral", [](const Codes& t, const Codes& b, std::int64_t k) { return fourier_integral(quotient(t, b, false).f, "x", num(k)); }, top, below, small)
        .function("half_line_log_integral", [](const Expr& f) { return half_line_log_integral(f, "x"); }, fuzz::expressions(2))
        .function("mellin_integral", [](const Codes& t, const Codes& b, std::int64_t k) { return mellin_integral(quotient(t, b, false).f, "x", *Expr::rational(k, 3)); }, top, below, small)
        .function("length", [](C a, C b) { return Contour::line(a, b).transform([](const Contour& c) { return c.length(); }); }, points(2.0), points(2.0))
        .run();
}
