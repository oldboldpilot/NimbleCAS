// Fuzz tests for nimblecas.polynomial_zeros (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Polynomials with known zeros, some of them on the circle, and polynomials with whole coefficients, whose zeros multiplied out have to give the
// coefficients again; the number of zeros on each side of the circle is compared with the Sturm sequences of nimblecas.linear_systems.exact.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.exact_complex;
import nimblecas.linear_systems.exact;
import nimblecas.fuzz;
import nimblecas.polynomial_zeros;

using namespace nimblecas;
using balls::ComplexArithmetic;
using balls::ComplexBall;

namespace {

const ComplexArithmetic kA{600};
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto exact_ball(const ExactComplex& c) -> ComplexBall { return {kA.rational(c.re), kA.rational(c.im)}; }
auto linear(const ExactComplex& root) -> ExactComplexPoly { return ExactComplexPoly{{-root, exact_complex(1)}}; }

// 0 and 24 numbers inside, on and outside the circle: the powers 0 .. 4 of (3 + 4 i) / 5 times 1/2, 1, 2, and pairs of mirror images near the circle.
auto number(std::int64_t n) -> ExactComplex {
    const auto over = [](std::int64_t re, std::int64_t im, std::int64_t d) {
        const auto part = [&](std::int64_t v) { return BigRational::make(BigInt::from_i64(v), BigInt::from_i64(d)).value_or(BigRational{}); };
        return ExactComplex{part(re), part(im)};
    };
    ExactComplex z = exact_complex(1);
    for (std::int64_t k = 0; k < n % 5; ++k) {
        z = z * over(3, 4, 5);
    }
    static const std::array<ExactComplex, 5> factors{over(1, 0, 2), over(1, 0, 1), over(2, 0, 1), over(1'000'001, 0, 1'000'000), over(1'000'000, 0, 1'000'001)};
    return n == 24 ? ExactComplex{} : z * factors.at(static_cast<std::size_t>(n / 5));
}
auto side(const ExactComplex& z) -> int {
    const auto order = z.norm() <=> BigRational::from_int(1);
    return order < 0 ? -1 : order > 0 ? 1 : 0;
}

auto known(const std::vector<std::int64_t>& roots, std::int64_t prec) -> fuzz::Verdict {
    ExactComplexPoly p{{exact_complex(2, -3)}};
    ExactComplexPoly inside{{exact_complex(1)}};
    std::vector<std::pair<ExactComplex, std::int64_t>> wanted;
    for (const std::int64_t n : roots) {
        const ExactComplex z = number(n);
        p = p * linear(z);
        inside = side(z) < 0 ? inside * linear(z) : inside;
        const auto at = std::ranges::find(wanted, z, &std::pair<ExactComplex, std::int64_t>::first);
        if (at == wanted.end()) {
            wanted.emplace_back(z, 1);
        } else {
            ++at->second;
        }
    }
    const auto matches = [&](const std::vector<PolynomialZero>& found, const auto& chosen) {
        std::size_t count = 0;
        for (const auto& [z, k] : wanted) {
            if (chosen(z)) {
                ++count;
                const ComplexBall exact = exact_ball(z);
                if (std::ranges::count_if(found, [&, m = k](const PolynomialZero& f) { return f.multiplicity == m && overlap(f.at, exact); }) != 1) {
                    return false;
                }
            }
        }
        return count == found.size() && std::ranges::all_of(found, [&](const PolynomialZero& f) { return f.at.re.r.top() <= std::max<std::int64_t>(upper_bound(f.at).top(), 0) - prec + 1; });
    };
    if (polynomial_zeros(p, prec).transform([&](const auto& found) { return matches(found, [](const ExactComplex&) { return true; }); }) != true) {
        return "polynomial_zeros";
    }
    const auto on_side = [](int s) { return [s](const ExactComplex& z) { return side(z) == s; }; };
    if (zeros_by_circle(p, prec).transform([&](const ZerosByCircle& c) { return matches(c.inside, on_side(-1)) && matches(c.on, on_side(0)) && matches(c.outside, on_side(1)); }) != true) {
        return "zeros_by_circle";
    }
    return holds(inside_factor(p).transform([&](const std::optional<ExactComplexPoly>& f) { return f == inside; }) == true, "inside_factor");
}

// Points near different zeros, moved by about 2^-far: each disc holds its zero, or the answer is that they are too close.
auto discs(const std::vector<std::int64_t>& roots, std::int64_t far, std::int64_t turn) -> fuzz::Verdict {
    std::vector<ExactComplex> zeros;
    for (const std::int64_t n : roots) {
        if (!std::ranges::contains(zeros, number(n))) {
            zeros.push_back(number(n));
        }
    }
    const ExactComplexPoly p = std::ranges::fold_left(zeros, ExactComplexPoly{{exact_complex(2, -3)}}, [](const ExactComplexPoly& q, const ExactComplex& z) { return q * linear(z); });
    std::vector<ComplexBall> points;
    double angle = static_cast<double>(turn);
    for (const ExactComplex& z : zeros) {
        const double r = std::exp2(static_cast<double>(-far));
        points.push_back(kA.add(exact_ball(z), balls::complex_ball({r * std::cos(angle), r * std::sin(angle)})));
        angle += 2.0;
    }
    const auto found = zero_discs(p, points);
    if (zeros.empty()) {
        return holds(found == std::unexpected(MathError::domain_error), "a constant");
    }
    if (!found) {
        return holds(far < 32 && found == std::unexpected(MathError::not_converged), "good points are refused");
    }
    return holds(found.transform([&](const std::vector<ComplexBall>& v) {
        return std::ranges::equal(v, zeros, [](const ComplexBall& a, const ExactComplex& b) { return overlap(a, exact_ball(b)); });
    }) == true, "a disc without its zero");
}

auto whole(const std::vector<std::int64_t>& c, std::int64_t prec) -> fuzz::Verdict {
    const ExactComplexPoly p{c | std::views::transform([](std::int64_t v) { return exact_complex(v); }) | std::ranges::to<std::vector>()};
    const auto zeros = polynomial_zeros(p, prec);
    if (p.is_zero()) {
        return holds(zeros == std::unexpected(MathError::domain_error), "0");
    }
    // The leading coefficient times the product of the z - z_i.
    const auto coefficients = zeros.transform([&](const std::vector<PolynomialZero>& found) {
        std::vector<ComplexBall> product{exact_ball(p.coefficients().back())};
        for (const PolynomialZero& f : found) {
            for (std::int64_t k = 0; k < f.multiplicity; ++k) {
                ComplexBall before;
                for (ComplexBall& v : product) {
                    const ComplexBall next = kA.subtract(before, kA.multiply(v, f.at));
                    before = std::exchange(v, next);
                }
                product.push_back(before);
            }
        }
        return std::ranges::equal(product, p.coefficients(), [](const ComplexBall& a, const ExactComplex& b) { return overlap(a, exact_ball(b)); });
    });
    if (coefficients != true) {
        return "the zeros do not give the coefficients";
    }
    // In ascending order, as far as the real parts are told apart.
    const bool ascending = zeros.transform([](const std::vector<PolynomialZero>& v) {
        return std::ranges::is_sorted(v, [](const PolynomialZero& a, const PolynomialZero& b) {
            const balls::Ball gap = kA.real().subtract(a.at.re, b.at.re);
            return gap.has_sign() && !gap.exact_zero() && gap.negative();
        });
    }).value_or(false);
    if (!ascending) {
        return "the order";
    }
    const auto many = [](const std::vector<PolynomialZero>& v) { return std::ranges::fold_left(v, std::int64_t{0}, [](std::int64_t s, const PolynomialZero& z) { return s + z.multiplicity; }); };
    const auto real = BigRationalPoly::from_coeffs(c | std::views::transform([](std::int64_t v) { return BigRational::from_int(v); }) | std::ranges::to<std::vector>());
    const auto wanted = lti::unit_circle_distribution(real).transform([](const auto& d) { return std::array{static_cast<std::int64_t>(d.stable), static_cast<std::int64_t>(d.marginal), static_cast<std::int64_t>(d.unstable)}; });
    if (zeros_by_circle(p, prec).transform([&](const ZerosByCircle& s) { return std::array{many(s.inside), many(s.on), many(s.outside)}; }) != wanted) {
        return "the sides of the circle";
    }
    // Its product with the rest is p, and it is Schur stable.
    return holds(inside_factor(p).transform([&](const std::optional<ExactComplexPoly>& f) {
        return !f || p.divide(*f).transform([](const auto& d) { return d.second.is_zero(); }).value_or(false);
    }) == true, "inside_factor");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.polynomial_zeros", 60)
        .law("polynomial_zeros", known, fuzz::vectors_of(fuzz::integers(0, 24), 0, 7), fuzz::integers(2, 200))
        .law("zeros_by_circle", whole, fuzz::vectors_of(fuzz::integers(-4, 4), 1, 12), fuzz::integers(2, 200))
        .law("inside_factor", whole, fuzz::vectors_of(fuzz::integers(-1, 1), 1, 9), fuzz::integers(2, 100))
        .law("zero_discs", discs, fuzz::vectors_of(fuzz::integers(0, 24), 0, 6), fuzz::integers(1, 60), fuzz::integers(0, 6))
        .run();
}
