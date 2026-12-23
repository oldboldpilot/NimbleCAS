// Implementation of nimblecas.meijer_g.
// @author Olumuyiwa Oluwasanmi

module nimblecas.meijer_g;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Parameters = std::vector<WideComplex>;

auto integer(const WideComplex& z) -> bool { return z.im.is_zero() && (z.re - z.re.nearest_integer()).is_zero(); }

auto exponential(const WideBall& x) -> WideBall {
    const WideBall v = ball_exp(x.value());
    return v.widened(v.exponent() + x.error() + 1);
}

// 16.17.2 for |z| < 1 or p < q. The logarithm of z is given apart, since that of 1 / z is not the principal one for
// negative z.
struct Problem {
    std::size_t m;
    std::size_t n;
    Parameters a;
    Parameters b;
    WideComplex z;
    WideBall logarithm;
};

auto residues(const Problem& g, const Parameters& b) -> WideBall {
    const WideComplex one{1.0};
    const WideComplex argument = (g.a.size() + g.m + g.n) % 2 == 0 ? g.z : -g.z;
    WideBall sum;
    for (const auto& [k, bk] : b | std::views::take(g.m) | std::views::enumerate) {
        WideBall factor = exponential(WideBall{bk} * g.logarithm);
        Parameters upper;
        Parameters lower;
        for (const auto& [i, bl] : b | std::views::enumerate) {
            if (i == k) {
                continue;
            }
            factor = factor * (static_cast<std::size_t>(i) < g.m ? ball_gamma(bl - bk) : ball_reciprocal_gamma(one + bk - bl));
            lower.push_back(one + bk - bl);
        }
        for (const auto& [i, al] : g.a | std::views::enumerate) {
            factor = factor * (static_cast<std::size_t>(i) < g.n ? ball_gamma(one + bk - al) : ball_reciprocal_gamma(al - bk));
            upper.push_back(one + bk - al);
        }
        if (factor.value().is_zero() && !factor.failure()) {
            continue;  // 1 / Gamma at a pole
        }
        sum = sum + factor * ball_pfq(upper, lower, argument);
    }
    return sum;
}

auto evaluated(const Problem& g) -> WideBall {
    if (g.m == 0) {
        return WideBall{0.0};
    }
    bool meeting = false;
    for (const auto& [k, bk] : g.b | std::views::take(g.m) | std::views::enumerate) {
        for (const auto& [i, bl] : g.b | std::views::enumerate) {
            meeting = meeting || (i != k && integer(bl - bk));
        }
    }
    if (!meeting) {
        return residues(g, g.b);
    }
    return ball_limit([&](const WideComplex& d) {
        Parameters moved = g.b;
        for (auto&& [k, bk] : moved | std::views::take(g.m) | std::views::enumerate) {
            bk += d * WideComplex{k + 1.0};
        }
        return residues(g, moved);
    });
}

}  // namespace

auto meijer_g(int m, int n, std::span<const Complex> a, std::span<const Complex> b, Complex z) -> Result<Complex> {
    const auto finite = [](Complex v) { return std::isfinite(v.real()) && std::isfinite(v.imag()); };
    if (m < 0 || n < 0 || std::cmp_greater(m, b.size()) || std::cmp_greater(n, a.size()) || !std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite) || !finite(z) || z == Complex{}) {
        return make_error<Complex>(MathError::domain_error);
    }
    const auto widened = [](std::span<const Complex> v) { return v | std::views::transform([](Complex c) { return WideComplex{c}; }) | std::ranges::to<Parameters>(); };
    Problem g{static_cast<std::size_t>(m), static_cast<std::size_t>(n), widened(a), widened(b), WideComplex{z}, ball_log(WideComplex{z})};
    for (const WideComplex& u : g.a | std::views::take(g.n)) {
        for (const WideComplex& v : g.b | std::views::take(g.m)) {
            const WideComplex d = u - v;
            if (integer(d) && !d.re.negative() && !d.re.is_zero()) {
                return make_error<Complex>(MathError::domain_error);
            }
        }
    }
    if (g.a.size() + g.b.size() > 40) {
        return make_error<Complex>(MathError::not_implemented);
    }
    const WideComplex one{1.0};
    if (g.a.size() > g.b.size() || (g.a.size() == g.b.size() && g.z.norm() > WideReal{1.0})) {
        // 16.19.1
        const auto mirrored = [&](const Parameters& v) { return v | std::views::transform([&](const WideComplex& c) { return one - c; }) | std::ranges::to<Parameters>(); };
        g = Problem{g.n, g.m, mirrored(g.b), mirrored(g.a), one / g.z, -g.logarithm};
    }
    return evaluated(g).rounded();
}

}  // namespace nimblecas
