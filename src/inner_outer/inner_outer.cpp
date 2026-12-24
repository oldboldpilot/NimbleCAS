// Inner and outer functions: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.inner_outer;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;
import nimblecas.big_complex;
import nimblecas.big_zeta;
import nimblecas.exact_complex;
import nimblecas.fft;
import nimblecas.polynomial_zeros;

namespace nimblecas {
namespace {

using C = std::complex<double>;
using balls::ComplexArithmetic;
using balls::ComplexBall;

constexpr std::size_t kMostPoints = std::size_t{1} << 18U;

// f in lowest terms, if it is not 0 and has no pole in the closed disc.
auto analytic(const ExactComplexQuotient& f) -> Result<ExactComplexQuotient> {
    return reduced(f).and_then([](const ExactComplexQuotient& g) -> Result<ExactComplexQuotient> {
        if (g.numerator.is_zero()) {
            return make_error<ExactComplexQuotient>(MathError::domain_error);
        }
        return zeros_by_circle(g.denominator, 16).and_then([&](const ZerosByCircle& poles) {
            return poles.inside.empty() && poles.on.empty() ? Result<ExactComplexQuotient>{g} : make_error<ExactComplexQuotient>(MathError::domain_error);
        });
    });
}

auto at(const ComplexArithmetic& a, const ExactComplexPoly& p, const ComplexBall& z) -> ComplexBall {
    return std::ranges::fold_left(p.coefficients() | std::views::reverse, ComplexBall{}, [&](const ComplexBall& v, const ExactComplex& c) {
        return a.add(a.multiply(v, z), ComplexBall{a.rational(c.re), a.rational(c.im)});
    });
}

// The samples at 2 pi k / n, k = 0 .. n - 1.
template <class T>
auto samples(const std::function<T(double)>& f, std::size_t n) -> std::vector<T> {
    std::vector<T> out;
    out.reserve(n);
    for (std::size_t k = 0; k < n; ++k) {
        out.push_back(f(2.0 * std::numbers::pi * (static_cast<double>(k) / static_cast<double>(n))));
    }
    return out;
}
auto largest(std::span<const C> v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double m, const C& c) { return std::max(m, std::abs(c)); });
}
// The Fourier coefficients of the samples: the mean, those of exp(i n t), then those of exp(-i n t) backwards.
auto coefficients(const std::vector<C>& v) -> Result<std::vector<C>> {
    return fft(v).transform([&](std::vector<C> c) {
        for (C& x : c) {
            x /= static_cast<double>(v.size());
        }
        return c;
    });
}

// The outer function from the logarithms of the modulus, when the coefficients in the middle are below the tolerance; nothing when not.
auto from_logarithms(const std::vector<double>& logarithms, double tolerance) -> Result<std::optional<OuterFunction>> {
    const std::vector<C> complex(logarithms.begin(), logarithms.end());
    return coefficients(complex).transform([&](const std::vector<C>& c) -> std::optional<OuterFunction> {
        const std::size_t half = c.size() / 2;
        const double tail = largest(std::span{c}.subspan(half / 2, half));
        const double floor = 1e-15 * (1.0 + largest(c));
        if (tail > std::max(tolerance / static_cast<double>(half), floor)) {
            return std::nullopt;
        }
        // h = c_0 + 2 Re of the sum of c_n z^n on the circle.
        std::vector<C> logarithm(c.begin(), c.begin() + static_cast<std::ptrdiff_t>(half));
        logarithm.front() = logarithm.front().real();
        for (C& x : logarithm | std::views::drop(1)) {
            x *= 2.0;
        }
        // The last ones go as long as all of them together do not count.
        double dropped = 0.0;
        while (logarithm.size() > 1 && dropped + std::abs(logarithm.back()) <= floor) {
            dropped += std::abs(logarithm.back());
            logarithm.pop_back();
        }
        return OuterFunction{std::move(logarithm), 2.0 * static_cast<double>(half) * tail + dropped + 1e-14};
    });
}
auto logarithms_of(const std::vector<double>& modulus) -> Result<std::vector<double>> {
    return try_transform(modulus, [](double v) { return std::isfinite(v) && v > 0.0 ? Result<double>{std::log(v)} : make_error<double>(MathError::domain_error); });
}

struct Sampled {
    std::vector<C> values;
    OuterFunction outer;
};
// With more and more points, until the coefficients fall below the tolerance.
auto resolved(const std::function<C(double)>& f, double tolerance) -> Result<Sampled> {
    if (!(tolerance >= 1e-14 && tolerance <= 1.0) || !f) {
        return make_error<Sampled>(MathError::domain_error);
    }
    for (std::size_t n = 64; n <= kMostPoints; n *= 2) {
        std::vector<C> values = samples(f, n);
        const auto modulus = values | std::views::transform([](const C& v) { return std::abs(v); }) | std::ranges::to<std::vector>();
        auto outer = logarithms_of(modulus).and_then([&](const std::vector<double>& v) { return from_logarithms(v, tolerance); });
        if (!outer) {
            return outer.transform([](const std::optional<OuterFunction>&) { return Sampled{}; });
        }
        if (const auto& found = outer.value_or(std::nullopt)) {
            return Sampled{std::move(values), *found};
        }
    }
    return make_error<Sampled>(MathError::not_converged);
}

}  // namespace

// --- Rational functions --------------------------------------------------------------------------------

auto rational_inner_outer(const ExactComplexQuotient& f, std::int64_t prec) -> Result<RationalInnerOuter> {
    return analytic(f).and_then([&](const ExactComplexQuotient& g) {
        return zip_results(zeros_by_circle(g.numerator, prec), inside_factor(g.numerator)).and_then([&](const auto& parts) -> Result<RationalInnerOuter> {
            const auto& [zeros, factor] = parts;
            RationalInnerOuter out{zeros.inside, zeros.on, std::nullopt, std::nullopt};
            if (!factor) {
                return out;
            }
            // I = P / P*, with P the factor and P*(z) = z^n conj(P(1 / conj(z))).
            return factor->reversed(factor->degree()).and_then([&](const ExactComplexPoly& mirror) {
                return zip_results(reduced({*factor, mirror}), g.numerator.divide(*factor).and_then([&](const auto& rest) { return reduced({rest.first * mirror, g.denominator}); }));
            }).transform([&](const auto& both) {
                std::tie(out.inner, out.outer) = both;
                return out;
            });
        });
    });
}

auto inner_outer_values(const ExactComplexQuotient& f, const ComplexBall& z, std::int64_t prec) -> Result<InnerOuterValues> {
    return analytic(f).and_then([&](const ExactComplexQuotient& g) {
        // The factors z - a and 1 - conj(a) z, apart: F = f / I has no 0 / 0 at the zeros of I then.
        struct Products {
            ComplexBall zeros;
            ComplexBall mirror;
        };
        const auto products = [&](const ComplexArithmetic& a) {
            return zeros_by_circle(g.numerator, std::min<std::int64_t>(a.bits(), 10'000)).transform([&](const ZerosByCircle& zeros) {
                Products p{balls::complex_ball(1), balls::complex_ball(1)};
                for (const PolynomialZero& v : zeros.inside) {
                    p.zeros = a.multiply(p.zeros, a.power(a.subtract(z, v.at), v.multiplicity));
                    p.mirror = a.multiply(p.mirror, a.power(a.subtract(balls::complex_ball(1), a.multiply(conjugate(v.at), z)), v.multiplicity));
                }
                // The other zeros and the leading coefficient.
                ComplexBall rest{a.rational(g.numerator.coefficients().back().re), a.rational(g.numerator.coefficients().back().im)};
                for (const auto& side : {zeros.on, zeros.outside}) {
                    for (const PolynomialZero& v : side) {
                        rest = a.multiply(rest, a.power(a.subtract(z, v.at), v.multiplicity));
                    }
                }
                return std::pair{p, rest};
            });
        };
        const auto value = [&](const auto& combine) {
            return to_precision([&](const ComplexArithmetic& outer) {
                const ComplexArithmetic a{outer.bits() + 32};
                const auto v = products(a).transform([&](const auto& p) { return combine(a, p.first, p.second); });
                return v.or_else([](MathError e) -> Result<ComplexBall> { return balls::complex_failure(e); }).value_or(ComplexBall{});
            }, prec).transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
        };
        return zip_results(value([&](const ComplexArithmetic& a, const Products& p, const ComplexBall&) { return a.divide(p.zeros, p.mirror); }),
                           value([&](const ComplexArithmetic& a, const Products& p, const ComplexBall& rest) { return a.divide(a.multiply(rest, p.mirror), at(a, g.denominator, z)); }))
            .transform([](const auto& both) { return InnerOuterValues{std::get<0>(both), std::get<1>(both)}; });
    });
}

// --- Values on the circle ---------------------------------------------------------------------------------

auto OuterFunction::value(C z) const -> Result<C> {
    if (!(std::abs(z) <= 1.0 + 1e-14)) {
        return make_error<C>(MathError::domain_error);
    }
    const C exponent = std::ranges::fold_left(logarithm_ | std::views::reverse, C{}, [&](const C& v, const C& c) { return v * z + c; });
    const double size = std::exp(exponent.real());
    return std::isfinite(size) ? Result<C>{C{size * std::cos(exponent.imag()), size * std::sin(exponent.imag())}} : make_error<C>(MathError::overflow);
}

auto outer_function(const std::function<double(double)>& modulus, double tolerance) -> Result<OuterFunction> {
    if (!modulus) {
        return make_error<OuterFunction>(MathError::domain_error);
    }
    // A value below 0 must not pass as its modulus.
    return resolved([&](double t) {
        const double v = modulus(t);
        return C{v > 0.0 ? v : std::numeric_limits<double>::quiet_NaN(), 0.0};
    }, tolerance).transform([](const Sampled& s) { return s.outer; });
}

auto boundary_inner_outer(const std::function<C(double)>& f, double tolerance) -> Result<BoundaryInnerOuter> {
    return resolved(f, tolerance).and_then([&](const Sampled& s) {
        // The outer function at the same points: the transform of the coefficients, the last ones being 0.
        std::vector<C> padded = s.outer.logarithm();
        padded.resize(s.values.size());
        return ifft(padded).and_then([&](const std::vector<C>& exponents) {
            std::vector<C> inner = s.values;
            const auto n = static_cast<double>(s.values.size());
            std::ranges::transform(inner, exponents, inner.begin(), [&](const C& v, const C& e) {
                const double size = std::exp(-n * e.real());
                return v * C{size * std::cos(n * e.imag()), -size * std::sin(n * e.imag())};
            });
            return coefficients(inner);
        }).and_then([&](const std::vector<C>& c) -> Result<BoundaryInnerOuter> {
            const std::size_t half = c.size() / 2;
            const double allowed = std::max(1e3 * tolerance, 1e-9);
            if (largest(std::span{c}.subspan(half)) > allowed) {
                return make_error<BoundaryInnerOuter>(MathError::domain_error);
            }
            std::vector<C> taylor(c.begin(), c.begin() + static_cast<std::ptrdiff_t>(half));
            while (taylor.size() > 1 && std::abs(taylor.back()) <= 1e-17) {
                taylor.pop_back();
            }
            return BoundaryInnerOuter{s.outer, std::move(taylor)};
        });
    });
}

}  // namespace nimblecas
