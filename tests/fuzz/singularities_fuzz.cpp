// Fuzz tests for nimblecas.singularities (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.singularities;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
const Expr kZ = Expr::symbol("z");

// A product of simple factors, each with a power, some of them exponentials with a pole inside.
auto build(const Codes& codes) -> Expr {
    const Expr i = Expr::symbol("i");
    std::vector<Expr> factors{num(1)};
    for (const std::int64_t code : codes) {
        const std::int64_t k = code % 5 - 2;
        const std::int64_t m = code / 5 % 4;
        const Expr power = num(std::array<std::int64_t, 4>{-1, 1, -2, 2}.at(static_cast<std::size_t>(m)));
        const Expr shifted = Expr::sum({kZ, num(k)});
        const Expr turned = Expr::sum({kZ, Expr::product({num(k), i})});
        switch (code / 20 % 7) {
            case 0: factors.push_back(Expr::power(shifted, power)); break;
            case 1: factors.push_back(Expr::power(turned, power)); break;
            case 2: factors.push_back(Expr::power(Expr::apply("sin", {kZ}), power)); break;
            case 3: factors.push_back(Expr::apply("exp", {Expr::product({num(k), kZ})})); break;
            case 4: factors.push_back(Expr::power(Expr::sum({Expr::apply("cosh", {kZ}), num(k)}), power)); break;
            case 5: factors.push_back(Expr::sum({Expr::apply("cos", {kZ}), Expr::power(shifted, num(-1))})); break;
            default: factors.push_back(Expr::power(Expr::sum({Expr::power(kZ, num(2)), num(k), i}), power)); break;
        }
    }
    return Expr::product(std::move(factors));
}
auto codes(std::size_t n) -> fuzz::Domain<Codes> { return fuzz::vectors_of(fuzz::integers(0, 139), 1, n); }

// (1/2 pi i) times the integral of f(z) (z - c)^(-n - 1) over a circle, by the trapezoidal rule with two
// numbers of points, and nothing when they differ.
auto circle_mean(const Expr& f, C centre, double radius, std::int64_t n) -> std::optional<C> {
    const auto rule = [&](int points) -> std::optional<C> {
        C sum{};
        for (int k = 0; k < points; ++k) {
            const C w = std::polar(radius, 2 * std::numbers::pi * (k + 0.5) / points);
            const auto v = eval_complex(f, {{"z", centre + w}});
            if (!v) {
                return std::nullopt;
            }
            sum += *v * std::pow(w, -n);
        }
        return sum / static_cast<double>(points);
    };
    const auto a = rule(128);
    const auto b = rule(200);
    return a && b && std::abs(*a - *b) < 1e-8 * (1.0 + std::abs(*b)) ? b : std::nullopt;
}
auto close(C a, C b) -> bool { return std::abs(a - b) <= 1e-6 * (1.0 + std::abs(b)); }

// Near a point the coefficients are the integrals over a small circle, the residue is number -1, and
// the order is that of the first nonzero one.
auto near_a_point(const Codes& c, std::int64_t re, std::int64_t im) -> Verdict {
    const Expr f = build(c);
    const Expr point = Expr::sum({num(re), Expr::product({num(im), Expr::symbol("i")})});
    const C at{static_cast<double>(re), static_cast<double>(im)};
    const auto s = singularity_at(f, "z", point);
    const auto all = laurent_coefficients(f, "z", point, -3, 2);
    if (!s || !all) {
        return fuzz::skip();
    }
    // The nearest other singular point is at a distance of sqrt(2) - 1 or more only for some; the rule tells.
    for (const auto& [n, value] : std::views::zip(std::views::iota(-3), *all)) {
        const auto want = circle_mean(f, at, 0.2, n);
        const auto got = eval_complex(value, {});
        if (!want) {
            return fuzz::skip();
        }
        if (!got || !close(*got, *want)) {
            return std::format("coefficient {} is {} in {}", n, value.to_string(), f.to_string());
        }
        if (s->kind == SingularityKind::pole && n < s->order && std::abs(*got) > 0.0) {
            return "a coefficient below the order";
        }
        if (n == s->order && s->kind != SingularityKind::essential && std::abs(*got) == 0.0) {
            return "the leading coefficient is 0";
        }
        if (n == -1 && s->residue && !close(eval_complex(*s->residue, {}).value_or(1e300), *want)) {
            return "the residue";
        }
    }
    const auto r = complex_residue(f, "z", point);
    return r && !close(eval_complex(*r, {}).value_or(1e300), eval_complex(all->at(2), {}).value_or(0.0)) ? Verdict{"complex_residue"} : fuzz::pass();
}

// The residues in a disc add up to the integral over its circle; so do those of the annulus outside.
auto in_a_disc(const Codes& c, std::int64_t size) -> Verdict {
    const Expr f = build(c);
    const double radius = 0.37 + static_cast<double>(size);
    const auto found = isolated_singularities(f, "z", {}, radius);
    if (!found) {
        return fuzz::skip();
    }
    const auto want = circle_mean(f, {}, radius, -1);
    if (!want) {
        return fuzz::skip();
    }
    C sum{};
    for (const Singularity& s : *found) {
        const auto r = s.residue ? eval_complex(*s.residue, {}) : make_error<C>(MathError::not_implemented);
        if (!r) {
            return fuzz::skip();
        }
        sum += *r;
    }
    if (!close(sum, *want)) {
        return std::format("({}, {}) against ({}, {}) for {}", sum.real(), sum.imag(), want->real(), want->imag(), f.to_string());
    }
    const auto ring = annulus_coefficients(f, "z", num(0), radius, -1, 1);
    const auto second = circle_mean(f, {}, radius, 1);
    if (!ring) {
        return ring == std::unexpected(MathError::not_implemented) ? fuzz::skip() : Verdict{"no annulus"};
    }
    return close(eval_complex(ring->at(0), {}).value_or(1e300), *want) &&
                   (!second || close(eval_complex(ring->at(2), {}).value_or(1e300), *second))
               ? fuzz::pass()
               : Verdict{"the annulus of " + f.to_string()};
}

// The multiplicities less the orders of the poles are the winding number of f round the circle.
auto zeros_and_poles(const Codes& c, std::int64_t size) -> Verdict {
    const Expr f = build(c);
    const double radius = 0.37 + static_cast<double>(size);
    const auto zeros = complex_zeros(f, "z", {}, radius);
    const auto poles = isolated_singularities(f, "z", {}, radius);
    if (!zeros || !poles) {
        return fuzz::skip();
    }
    std::int64_t count = 0;
    for (const ComplexZero& z : *zeros) {
        const auto v = eval_complex(z.point, {});
        if (!v || std::abs(*v) > radius * (1 + 1e-9)) {
            return "a zero outside";
        }
        count += z.multiplicity;
    }
    for (const Singularity& s : *poles) {
        count += s.kind == SingularityKind::pole ? s.order : 0;
    }
    double turn = 0.0;
    std::optional<C> last;
    constexpr int kSteps = 1500;
    for (int k = 0; k <= kSteps; ++k) {
        const auto v = eval_complex(f, {{"z", std::polar(radius, 2 * std::numbers::pi * k / kSteps)}});
        if (!v || *v == 0.0) {
            return fuzz::skip();
        }
        const double step = last ? std::arg(*v / *last) : 0.0;
        if (std::abs(step) > 1.0) {
            return fuzz::skip();
        }
        turn += step;
        last = *v;
    }
    const auto winding = std::llround(turn / (2 * std::numbers::pi));
    return winding == count ? fuzz::pass() : Verdict{std::format("{} against a winding of {} for {}", count, winding, f.to_string())};
}

// All residues of a rational function, with the one at infinity, add up to 0.
auto residues_add_up(const Codes& top, const Codes& roots) -> Verdict {
    std::vector<Expr> f;
    std::vector<Expr> terms{num(0)};
    for (const auto& [n, a] : std::views::zip(std::views::iota(0), top)) {
        terms.push_back(n == 0 ? num(a) : Expr::product({num(a), Expr::power(kZ, num(n))}));
    }
    f.push_back(Expr::sum(std::move(terms)));
    for (const std::int64_t r : roots) {
        f.push_back(Expr::power(Expr::sum({kZ, num(r % 4), Expr::product({num(r / 4), Expr::symbol("i")})}), num(-1)));
    }
    const Expr g = Expr::product(std::move(f));
    const auto found = isolated_singularities(g, "z", {}, 10.0);
    const auto far = residue_at_infinity(g, "z");
    if (!found || !far) {
        return "refused";
    }
    Expr sum = *far;
    for (const Singularity& s : *found) {
        sum = Expr::sum({sum, s.residue.value_or(num(1000))});
    }
    return cartesian_form(sum) == num(0) ? fuzz::pass() : Verdict{"the sum is " + cartesian_form(sum).value_or(sum).to_string()};
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-2, 2);
    return fuzz::Suite("singularities", 30)
        .function("singularity_at, laurent_coefficients, complex_residue", near_a_point, codes(3), small, small)
        .function("isolated_singularities, annulus_coefficients", in_a_disc, codes(2), fuzz::integers(0, 3))
        .function("complex_zeros", zeros_and_poles, codes(3), fuzz::integers(0, 3))
        .function("residue_at_infinity", residues_add_up, fuzz::vectors_of(fuzz::integers(-3, 3), 0, 5), fuzz::vectors_of(fuzz::integers(-11, 11), 0, 4))
        .function("complex_residue", [](const Expr& f, std::int64_t p) { return complex_residue(f, "x", Expr::integer(p)); }, fuzz::expressions(2), small)
        .function("laurent_coefficients", [](const Expr& f, std::int64_t p) { return laurent_coefficients(f, "x", Expr::integer(p), -2, 2).transform([](const auto& c) { return c.back(); }); },
                  fuzz::expressions(2), small)
        .function("annulus_coefficients", [](const Expr& f, std::int64_t p) { return annulus_coefficients(f, "x", Expr::integer(p), 1.5, -1, 1).transform([](const auto& c) { return c.back(); }); },
                  fuzz::expressions(2), small)
        .run();
}
