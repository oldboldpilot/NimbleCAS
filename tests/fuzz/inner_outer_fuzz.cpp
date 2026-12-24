// Fuzz tests for nimblecas.inner_outer (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Rational functions with known zeros and poles: the inner function has to be the Blaschke product of the zeros inside, exactly, and the way by values on the
// circle has to give the same in double precision.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.exact_complex;
import nimblecas.polynomial_zeros;
import nimblecas.schur_interpolation;
import nimblecas.fuzz;
import nimblecas.inner_outer;

using namespace nimblecas;

namespace {

using C = std::complex<double>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto over(std::int64_t re, std::int64_t im, std::int64_t d) -> ExactComplex {
    const auto part = [&](std::int64_t v) { return BigRational::make(BigInt::from_i64(v), BigInt::from_i64(d)).value_or(BigRational{}); };
    return {part(re), part(im)};
}
auto linear(const ExactComplex& root) -> ExactComplexPoly { return ExactComplexPoly{{-root, exact_complex(1)}}; }

struct Case {
    std::vector<ExactComplex> inside;
    std::vector<ExactComplex> on;
    std::vector<ExactComplex> outside;
    std::vector<ExactComplex> poles;
    ExactComplex lead;
    ExactComplex point;  // of the open disc
    [[nodiscard]] auto function() const -> ExactComplexQuotient {
        const auto product = [](ExactComplexPoly p, const std::vector<ExactComplex>& zeros) { return std::ranges::fold_left(zeros, std::move(p), [](const ExactComplexPoly& q, const ExactComplex& z) { return q * linear(z); }); };
        const ExactComplexPoly one{{exact_complex(1)}};
        return {product(product(product(one.scaled(lead), inside), on), outside), product(one, poles)};
    }
    [[nodiscard]] auto to_string() const -> std::string {
        const ExactComplexQuotient f = function();
        return std::format("[({}) / ({}) at {}]", f.numerator.to_string(), f.denominator.to_string(), point.to_string());
    }
};
auto cases(bool boundary) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const auto grid = [&](std::int64_t most, std::int64_t d) {
            const auto x = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most;
            const auto y = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * most + 1))) - most;
            return over(x, y, d);
        };
        // Parts up to 4/7: |z| <= 0.81. Inverted they lie outside.
        const auto outside = [&] { return grid(4, 7).inverse().value_or(exact_complex(3)); };
        Case c;
        const std::uint64_t n = s.below(4);
        for (std::uint64_t k = 0; k < n; ++k) {
            c.inside.push_back(grid(4, 7));
        }
        const std::uint64_t m = boundary ? s.below(3) : 0;
        for (std::uint64_t k = 0; k < m; ++k) {
            c.on.push_back(s.below(2) == 0 ? over(3, 4, 5) : over(-5, 12, 13));
        }
        const std::uint64_t j = s.below(3);
        for (std::uint64_t k = 0; k < j; ++k) {
            c.outside.push_back(outside());
            c.poles.push_back(outside());
        }
        c.lead = grid(3, 1);
        if (c.lead.is_zero()) {
            c.lead = exact_complex(1);
        }
        c.point = grid(4, 7);
        return c;
    }};
}
// The product of (z - a) / (1 - conj(a) z).
auto blaschke(const Case& c) -> ExactComplexQuotient {
    ExactComplexQuotient b{ExactComplexPoly{{exact_complex(1)}}, ExactComplexPoly{{exact_complex(1)}}};
    for (const ExactComplex& a : c.inside) {
        b = {b.numerator * linear(a), b.denominator * ExactComplexPoly{{exact_complex(1), -a.conjugate()}}};
    }
    return b;
}
auto count(const std::vector<PolynomialZero>& v) -> std::size_t { return static_cast<std::size_t>(std::ranges::fold_left(v, std::int64_t{0}, [](std::int64_t s, const PolynomialZero& z) { return s + z.multiplicity; })); }

auto rational(const Case& c) -> fuzz::Verdict {
    const ExactComplexQuotient f = c.function();
    const auto parts = rational_inner_outer(f, 40);
    const auto verdict = parts.transform([&](const RationalInnerOuter& r) -> fuzz::Verdict {
        if (!r.inner || !r.outer || reduced(blaschke(c)) != *r.inner || count(r.zeros) != c.inside.size()) {
            return "the inner function";
        }
        // Zeros and poles that are the same number cancel; those on the circle are no poles.
        if (count(r.boundary) != c.on.size()) {
            return "the zeros on the circle";
        }
        if (reduced({r.inner->numerator * r.outer->numerator, r.inner->denominator * r.outer->denominator}) != reduced(f)) {
            return "I F is not f";
        }
        // F is its own outer function, and I its own inner one.
        const bool outer = rational_inner_outer(*r.outer, 40).transform([&](const RationalInnerOuter& again) { return again.zeros.empty() && again.outer == r.outer; }).value_or(false);
        return holds(outer && is_blaschke_product(*r.inner) == true, "F has an inner factor");
    });
    if (verdict.transform([](const fuzz::Verdict& v) { return v.has_value(); }) != false) {
        return verdict.value_or(fuzz::Verdict{"an error"});
    }
    const balls::ComplexArithmetic a{200};
    const auto ball_of = [&](const ExactComplex& z) { return balls::ComplexBall{a.rational(z.re), a.rational(z.im)}; };
    const auto contains = [&](const balls::ComplexBounded& v, const Result<ExactComplex>& wanted) {
        return wanted.transform([&](const ExactComplex& w) { return overlap(widened(balls::ComplexBall{balls::from_bigfloat(v.re), balls::from_bigfloat(v.im)}, upper_bound(balls::from_bigfloat(v.radius))), ball_of(w)); }).value_or(false);
    };
    return holds(inner_outer_values(f, ball_of(c.point), 80).transform([&](const InnerOuterValues& v) {
        const auto inner = value_at(blaschke(c), c.point);
        const auto outer = parts.and_then([&](const RationalInnerOuter& r) { return value_at(r.outer.value_or(ExactComplexQuotient{}), c.point); });
        return contains(v.inner, inner) && contains(v.outer, outer);
    }) == true, "inner_outer_values");
}

auto boundary(const Case& c) -> fuzz::Verdict {
    const ExactComplexQuotient f = c.function();
    const auto evaluated = [](const ExactComplexPoly& p, C z) { return std::ranges::fold_left(p.coefficients() | std::views::reverse, C{}, [&](const C& v, const ExactComplex& k) { return v * z + k.to_double(); }); };
    const auto value = [&](double t) {
        const C z{std::cos(t), std::sin(t)};
        return evaluated(f.numerator, z) / evaluated(f.denominator, z);
    };
    const auto found = boundary_inner_outer(value);
    const auto outer = outer_function([&](double t) { return std::abs(value(t)); });
    const auto exact = rational_inner_outer(f, 40).transform([](const RationalInnerOuter& r) { return r.outer.value_or(ExactComplexQuotient{}); });
    const C z = c.point.to_double();
    const C first = exact.and_then([](const ExactComplexQuotient& g) { return value_at(g, {}); }).transform([](const ExactComplex& v) { return v.to_double(); }).value_or(C{});
    const C at_point = exact.and_then([&](const ExactComplexQuotient& g) { return value_at(g, c.point); }).transform([](const ExactComplex& v) { return v.to_double(); }).value_or(C{});
    // The one here has F(0) > 0.
    const C turn = std::abs(first) / first;
    const auto close = [&](const Result<C>& got, C wanted) { return got.transform([&](C v) { return std::abs(v - wanted) < 1e-8 * (1.0 + std::abs(wanted)); }).value_or(false); };
    if (!close(outer.and_then([&](const OuterFunction& g) { return g.value(z); }), at_point * turn) || !close(found.and_then([&](const BoundaryInnerOuter& b) { return b.outer.value(z); }), at_point * turn)) {
        return "the outer function";
    }
    // log F(0) is the first coefficient, and the estimated error is small.
    if (!outer.transform([&](const OuterFunction& g) { return std::abs(std::exp(g.logarithm().front().real()) - std::abs(first)) < 1e-8 * std::abs(first) && g.error() >= 0.0 && g.error() < 1e-9; }).value_or(false)) {
        return "the coefficients of the logarithm";
    }
    const C inner = value_at(blaschke(c), c.point).transform([](const ExactComplex& v) { return v.to_double(); }).value_or(C{});
    return holds(close(found.transform([&](const BoundaryInnerOuter& b) { return std::ranges::fold_left(b.inner | std::views::reverse, C{}, [&](const C& v, const C& k) { return v * z + k; }); }), inner / turn), "the inner function");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.inner_outer", 60)
        .law("rational_inner_outer", rational, cases(true))
        .law("inner_outer_values", rational, cases(false))
        .law("outer_function", boundary, cases(false))
        .law("boundary_inner_outer", boundary, cases(false))
        .run();
}
