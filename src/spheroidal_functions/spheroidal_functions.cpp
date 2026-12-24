// Implementation of nimblecas.spheroidal_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.spheroidal_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.bessel_complex_order;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_pencil;
import nimblecas.wide_linear_ode;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr int kMostDegree = 300;
constexpr double kMostGamma2 = 1e5;
// Bits that a sum of a few hundred terms keeps of the size of its largest term.
constexpr std::int64_t kKept = 430;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto inverted(const WideComplex& z) -> WideComplex { return WideComplex{1.0} / z; }
auto ball(const WideComplex& v, std::int64_t size) -> WideBall { return WideBall{v, size - kKept}; }
auto is_real(const WideComplex& v) -> bool { return v.im.is_zero(); }
auto finite(Complex v) -> bool { return std::isfinite(v.real()) && std::isfinite(v.imag()); }
auto modulus(const WideComplex& v) -> double { return wide_abs(v).to_double(); }

// c_l^2 = (l^2 - m^2) / (4 l^2 - 1), where x P_l = c_(l+1) P_(l+1) + c_l P_(l-1) for the Ferrers functions with
// norm 1 on [-1, 1].
auto coupling2(int l, int m) -> WideReal {
    const double x = l;
    return wide((x - m) * (x + m)) / wide(4.0 * x * x - 1.0);
}

// Ps = sum d_l P_l with l = first, first + 2, .., with the functions P_l of norm 1. These d_l have the size 1 for
// the largest one; `norm` is the factor to the normalization 30.4.6. For complex gamma^2 all follow from gamma = 0.
struct Expansion {
    int n;
    int m;
    WideComplex gamma2;
    int first;
    WideComplex lambda;
    std::vector<WideComplex> d;
    WideComplex norm;
    WideReal ratio;       // (n + m)! / (n - m)!
    WideBall at_zero;     // Ps(0), or Ps'(0) when n - m is odd
};

auto matrix(int first, int m, const WideReal& gamma2, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal t;
    WideReal before = coupling2(first, m);
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const int l = first + 2 * static_cast<int>(i);
        const WideReal here = coupling2(l + 1, m);
        const WideReal next = coupling2(l + 2, m);
        const double x = l;
        t.diagonal.push_back(wide(x * (x + 1.0)) - gamma2 * (wide(1.0) - before - here));
        t.above.push_back(gamma2 * wide_sqrt(here * next));
        t.below.push_back(i == 0 ? WideReal{} : gamma2 * wide_sqrt(before * coupling2(l - 1, m)));
        before = coupling2(l + 2, m);
    });
    return t;
}

// The same as a function of gamma^2; index is the row of the degree n.
auto pencil(int first, int m, std::size_t index, std::size_t rows) -> WidePencil {
    const WideTridiagonal fixed = matrix(first, m, WideReal{}, rows);
    WideTridiagonal slope = matrix(first, m, wide(1.0), rows);
    std::ranges::transform(slope.diagonal, fixed.diagonal, slope.diagonal.begin(), [](const WideReal& a, const WideReal& b) { return a - b; });
    return {fixed.diagonal, std::move(slope.diagonal), std::move(slope.above), index};
}

// The values P_l(x) and derivatives P_l'(0), when x = 0, for l = m, m + 1, .., m + count - 1.
struct Ferrers {
    std::vector<WideReal> value;
    std::vector<WideReal> slope;
};
auto ferrers(int m, const WideReal& x, std::size_t count) -> Ferrers {
    WideReal square = wide(m + 0.5);
    for (const int i : std::views::iota(1, m + 1)) {
        square *= wide(2.0 * i - 1.0) / wide(2.0 * i);
    }
    const WideReal sine2 = (wide(1.0) - x) * (wide(1.0) + x);
    WideReal power{1.0};
    std::ranges::for_each(std::views::iota(0, m), [&](int) { power *= sine2; });
    WideReal now = wide_sqrt(square * power);
    if (m % 2 != 0) {
        now = -now;
    }
    WideReal before;
    WideReal slope;
    WideReal slope_before;
    WideReal c;
    Ferrers out;
    std::ranges::for_each(std::views::iota(0uz, count), [&](std::size_t i) {
        out.value.push_back(now);
        out.slope.push_back(slope);
        const WideReal up = wide_sqrt(coupling2(m + static_cast<int>(i) + 1, m));
        const WideReal next = (x * now - c * before) / up;
        const WideReal slope_next = (now + x * slope - c * slope_before) / up;
        before = std::exchange(now, next);
        slope_before = std::exchange(slope, slope_next);
        c = up;
    });
    return out;
}

// sum d_l v_l over the values at l = first, first + 2, ..
auto sum_over(const std::vector<WideComplex>& d, const std::vector<WideReal>& v, int skipped) -> WideBall {
    WideComplex sum;
    std::int64_t largest = -(std::int64_t{1} << 60);
    WideReal before;
    auto values = v | std::views::drop(skipped);
    auto at = values.begin();
    for (const WideComplex& c : d) {
        const WideReal now = *at++;
        const WideReal beside = at == values.end() ? before : *at++;
        sum += c * WideComplex{now};
        // Near a zero of P_l the error is that of its neighbours.
        largest = std::max(largest, c.exponent() + std::max(now.exponent(), beside.exponent()));
        before = beside;
    }
    return ball(sum, largest);
}

auto expansion(int n, int m, const WideComplex& gamma2, std::size_t extra) -> Result<Expansion> {
    if (m < 0 || m > n || !gamma2.defined()) {
        return make_error<Expansion>(MathError::domain_error);
    }
    const double size = modulus(gamma2);
    if (n > kMostDegree || size > kMostGamma2) {
        return make_error<Expansion>(MathError::not_implemented);
    }
    const int index = (n - m) / 2;
    const int first = m + (n - m) % 2;
    const auto rows = static_cast<std::size_t>(index + static_cast<int>(std::sqrt(size))) + 60 + extra;
    const auto real_pair = [&] {
        return tridiagonal_limit([&](std::size_t r) { return matrix(first, m, gamma2.re, r); }, [&](const WideTridiagonal& t) { return tridiagonal_eigenpair(t, static_cast<std::size_t>(index)); }, rows).transform([](const WideEigenpair& v) {
            return WideComplexEigenpair{v.value, {v.vector.begin(), v.vector.end()}};
        });
    };
    const bool real = is_real(gamma2);
    const auto pair_at = real ? real_pair() : pencil_eigenpair([&](std::size_t r) { return pencil(first, m, static_cast<std::size_t>(index), r); }, gamma2, rows);
    return pair_at
        .transform([&](const WideComplexEigenpair& pair) {
            Expansion e{n, m, gamma2, first, pair.value, pair.vector, {}, wide(1.0), {}};
            for (const int j : std::views::iota(n - m + 1, n + m + 1)) {
                e.ratio *= wide(j);
            }
            const WideComplex squares = std::ranges::fold_left(e.d, WideComplex{}, [](const WideComplex& s, const WideComplex& v) { return s + v * v; });
            e.norm = real ? wide_sqrt(WideComplex{e.ratio / wide(n + 0.5)} / squares) : WideComplex{wide_sqrt(e.ratio / wide(n + 0.5))};
            const Ferrers zero = ferrers(m, WideReal{}, 2 * e.d.size() + 1);
            const bool odd = (n - m) % 2 != 0;
            e.at_zero = sum_over(e.d, odd ? zero.slope : zero.value, first - m) * ball(e.norm, e.norm.exponent());
            // 30.4(i): the sign is (-1)^((n + m) / 2), or (-1)^((n + m - 1) / 2). An eigenvector of `pencil` has it already.
            const bool negative = ((n + m) / 2) % 2 != 0;
            if (real && e.at_zero.value().re.negative() != negative) {
                e.norm = -e.norm;
                e.at_zero = -e.at_zero;
            }
            return e;
        });
}

// The numbers (-1)^k a_(n,k)^(-m) of 30.8, and their sum A_n^(-m) and that of (-1)^k a_(n,k)^m.
struct Radial {
    std::vector<WideComplex> lower;
    WideBall lower_sum;
    WideBall upper_sum;
};
auto radial_coefficients(const Expansion& e) -> Radial {
    Radial out;
    // (l + m)! / (l - m)!
    WideReal ratio{1.0};
    for (const int j : std::views::iota(e.first - e.m + 1, e.first + e.m + 1)) {
        ratio *= wide(j);
    }
    const WideReal first_ratio = ratio;
    WideComplex lower;
    WideComplex upper;
    std::int64_t lower_size = -(std::int64_t{1} << 60);
    std::int64_t upper_size = lower_size;
    for (const auto& [i, d] : e.d | std::views::enumerate) {
        const double l = e.first + 2.0 * static_cast<double>(i);
        const WideComplex b = e.norm * d * WideComplex{wide_sqrt(wide(l + 0.5) / ratio)};
        const WideComplex a = b * WideComplex{ratio / e.ratio};
        out.lower.push_back(a);
        lower += a;
        upper += b;
        lower_size = std::max(lower_size, a.exponent());
        upper_size = std::max(upper_size, b.exponent());
        ratio *= wide((l + 1.0 + e.m) * (l + 2.0 + e.m)) / wide((l + 1.0 - e.m) * (l + 2.0 - e.m));
    }
    // A_n^m (30.11.4) also has the terms of the degrees l = first - 2, .., >= -m, where P_l^m is 0. By 30.8.4 from below:
    // with b_l = (-1)^k a^m_(n,k) = share_l b_(l+2), (B_l - lambda - A_l share_(l-2)) b_l = C_l b_(l+2).
    std::vector<WideComplex> shares;
    const double m = e.m;
    const auto whole = [](double v) { return WideComplex{v}; };
    WideComplex share;
    for (int degree = e.first - 2 * ((e.first + e.m) / 2); degree < e.first; degree += 2) {
        const double l = degree;
        const WideComplex down = -(e.gamma2 * whole((l - m - 1.0) * (l - m)) / whole((2.0 * l - 3.0) * (2.0 * l - 1.0)));
        const WideComplex up = -(e.gamma2 * whole((l + m + 1.0) * (l + m + 2.0)) / whole((2.0 * l + 3.0) * (2.0 * l + 5.0)));
        const WideComplex middle = whole(l * (l + 1.0)) - e.gamma2.scaled(1) * whole(l * (l + 1.0) - 1.0 + m * m) / whole((2.0 * l - 1.0) * (2.0 * l + 3.0));
        share = up / (middle - e.lambda - down * share);
        shares.push_back(share);
    }
    WideComplex below = e.norm * e.d.front() * WideComplex{wide_sqrt(wide(e.first + 0.5) / first_ratio)};
    for (const WideComplex& s : shares | std::views::reverse) {
        below *= s;
        upper += below;
        upper_size = std::max(upper_size, below.exponent());
    }
    out.lower_sum = ball(lower, lower_size);
    out.upper_sum = ball(upper, upper_size);
    return out;
}

// A value with the size of its neighbours in the order, which bounds its error.
struct Sized {
    WideComplex value;
    std::int64_t size;
};

// j_l(x), or h_l^(1)(x) and h_l^(2)(x), for l = 0 .. count - 1.
auto spherical_j(const WideComplex& x, std::size_t count) -> Result<std::vector<Sized>> {
    const WideBall root = ball_pow(x * WideComplex{2.0}, WideComplex{-0.5}) * ball_pow(ball_pi().value(), WideComplex{0.5});
    const auto start = [&](std::size_t l) { return ball_bessel_j(WideComplex{static_cast<double>(l) + 0.5}, x) * root; };
    const WideBall above = start(count);
    const WideBall top = start(count - 1);
    if (above.failure() || top.failure() || std::min(above.bits(), top.bits()) < kKept) {
        return make_error<std::vector<Sized>>(MathError::not_implemented);
    }
    const WideComplex inverse = inverted(x);
    WideComplex before = above.value();
    WideComplex now = top.value();
    std::vector<Sized> out;
    for (const std::size_t l : std::views::iota(0uz, count) | std::views::reverse) {
        out.push_back({now, std::max(now.exponent(), before.exponent())});
        const WideComplex next = WideComplex{2.0 * static_cast<double>(l) + 1.0} * inverse * now - before;
        before = std::exchange(now, next);
    }
    std::ranges::reverse(out);
    return out;
}
auto spherical_h(const WideComplex& x, bool first, std::size_t count) -> std::vector<Sized> {
    const WideComplex i{WideReal{}, wide(first ? 1.0 : -1.0)};
    const WideComplex inverse = inverted(x);
    const WideComplex wave = wide_exp(i * x) * inverse;
    // The value for the order -1 is that for 0 times i, or -i.
    WideComplex now = -(i * wave);
    WideComplex before = wave;
    std::vector<Sized> out;
    std::ranges::for_each(std::views::iota(0uz, count), [&](std::size_t l) {
        out.push_back({now, std::max(now.exponent(), before.exponent())});
        const WideComplex next = WideComplex{2.0 * static_cast<double>(l) + 1.0} * inverse * now - before;
        before = std::exchange(now, next);
    });
    return out;
}

// 30.11.3 and its derivative in z, for |z| >= 3, or any z for the first kind.
auto radial_series(const Expansion& e, const Radial& r, int kind, const WideComplex& gamma, const WideComplex& z) -> Result<BallJet> {
    const WideComplex x = gamma * z;
    const std::size_t count = static_cast<std::size_t>(e.first) + 2 * r.lower.size() + 1;
    const auto summed = [&](const std::vector<Sized>& f) {
        WideComplex value;
        WideComplex slope;
        std::int64_t value_size = -(std::int64_t{1} << 60);
        std::int64_t slope_size = value_size;
        std::int64_t last = value_size;
        const WideComplex inverse = inverted(z);
        // f_l' = (l / x) f_l - f_(l+1).
        auto rest = f | std::views::drop(e.first);
        auto at = rest.begin();
        for (const auto& [i, a] : r.lower | std::views::enumerate) {
            const double l = e.first + 2.0 * static_cast<double>(i);
            const Sized& here = *at++;
            const Sized& above = *at++;
            // `lower` has the factor (-1)^k, k = (l - n) / 2, and 30.11.3 has not.
            const WideComplex c = (i + (e.n - e.first) / 2) % 2 == 0 ? a : -a;
            value += c * here.value;
            const WideComplex part = WideComplex{l} * inverse * here.value;
            slope += c * (part - gamma * above.value);
            last = a.exponent() + std::max(here.size, above.size);
            value_size = std::max(value_size, last);
            slope_size = std::max({slope_size, last + inverse.exponent() + 9, last + gamma.exponent()});
        }
        const std::int64_t cut = last + 4;
        return BallJet{WideBall{value, std::max(value_size - kKept, cut)}, WideBall{slope, std::max(slope_size - kKept, cut + 9 + std::max(inverse.exponent(), gamma.exponent()))}};
    };
    const auto finished = [&](const BallJet& sum) {
        // (1 - z^(-2))^(m / 2) and its logarithmic derivative m / (z (z^2 - 1)).
        const WideComplex one{1.0};
        const WideComplex inverse = inverted(z);
        const WideComplex base = (one - inverse) * (one + inverse);
        const WideBall factor = ball_pow(base, WideComplex{0.5 * e.m}) / r.lower_sum;
        const WideComplex turn = WideComplex{static_cast<double>(e.m)} * inverted(z * (z - one) * (z + one));
        return BallJet{factor * sum.value, factor * (sum.derivative + WideBall{turn, turn.exponent() - kKept} * sum.value)};
    };
    if (kind == 1) {
        return spherical_j(x, count).transform(summed).transform(finished);
    }
    if (kind != 2) {
        return finished(summed(spherical_h(x, kind == 3, count)));
    }
    const BallJet up = summed(spherical_h(x, true, count));
    const BallJet down = summed(spherical_h(x, false, count));
    const WideBall half{WideComplex{WideReal{}, wide(-0.5)}, -500};
    return finished(BallJet{(up.value - down.value) * half, (up.derivative - down.derivative) * half});
}

// The equation multiplied by 1 - z^2.
auto equation(const Expansion& e) -> WideLinearOde {
    const WideReal m2 = wide(static_cast<double>(e.m) * e.m);
    const auto c = [](const WideReal& v) { return WideComplex{v}; };
    const WideReal zero;
    return {
        {c(wide(1.0)), c(zero), c(wide(-2.0)), c(zero), c(wide(1.0))},
        {c(zero), c(wide(-2.0)), c(zero), c(wide(2.0))},
        {e.lambda + e.gamma2 - c(m2), c(zero), -(e.lambda + e.gamma2.scaled(1)), c(zero), e.gamma2},
        {c(wide(1.0)), c(wide(-1.0))},
    };
}

// Qs and Qs' at 0 by 30.5.4, where Ps or Ps' vanishes, and Qs has the other parity.
auto second_at_zero(const Expansion& e) -> BallJet {
    const Radial r = radial_coefficients(e);
    const WideBall quotient = ball(WideComplex{e.ratio}, e.ratio.exponent()) * r.lower_sum * r.upper_sum / e.at_zero;
    return (e.n - e.m) % 2 != 0 ? BallJet{-quotient, WideBall{0.0}} : BallJet{WideBall{0.0}, quotient};
}
auto longest_step(const Expansion& e) -> double {
    return 20.0 / (1.0 + std::sqrt(modulus(e.lambda) + modulus(e.gamma2)) + e.m);
}

// Ps and Qs off the cut (-inf, 1] for Im z >= 0, from their values above the point 0 of the cut (30.6.5):
// (-i)^m Ps(0) and (-i)^m (Qs(0) - i pi / 2 Ps(0)).
auto off_the_cut(const Expansion& e, bool second, const WideComplex& z) -> Result<WideBall> {
    const WideBall imaginary{WideComplex{WideReal{}, WideReal{1.0}}};
    const bool odd = (e.n - e.m) % 2 != 0;
    const BallJet first = odd ? BallJet{WideBall{0.0}, e.at_zero} : BallJet{e.at_zero, WideBall{0.0}};
    BallJet start = first;
    if (second) {
        const BallJet q = second_at_zero(e);
        const WideBall factor = imaginary * ball_pi().scaled(-1);
        start = {q.value - factor * first.value, q.derivative - factor * first.derivative};
    }
    for (int i = 0; i < e.m % 4; ++i) {
        start = {-(imaginary * start.value), -(imaginary * start.derivative)};
    }
    const WideLinearOde ode = equation(e);
    const auto on = [&](const WideComplex& from, const BallJet& jet, const WideComplex& to) { return ode_continued(ode, from, jet, to, longest_step(e)); };
    // Around the points 1 and -1.
    const double side = z.re.to_double();
    const WideComplex corner{WideReal{side < 0.0 ? -1.0 : 1.0}, WideReal{1.0}};
    const auto end = std::abs(side) < 0.5 ? on({}, start, z) : on({}, start, corner).and_then([&](const BallJet& jet) { return on(corner, jet, z); });
    return end.transform([](const BallJet& jet) { return jet.value; });
}

auto complex_angular(int n, int m, Complex gamma2, Complex z, bool second) -> Result<Complex> {
    if (!finite(z) || !finite(gamma2) || (z.imag() == 0.0 && z.real() <= 1.0)) {
        return make_error<Complex>(MathError::domain_error);
    }
    // The conjugate of both arguments gives the conjugate.
    const bool below = z.imag() < 0.0;
    const bool real = z.imag() == 0.0 && gamma2.imag() == 0.0;
    return expansion(n, m, WideComplex{below ? std::conj(gamma2) : gamma2}, 0)
        .and_then([&](const Expansion& e) { return off_the_cut(e, second, WideComplex{{z.real(), std::abs(z.imag())}}); })
        .and_then([](const WideBall& v) { return v.rounded(); })
        .transform([&](Complex v) { return real ? Complex{v.real()} : below ? std::conj(v) : v; });
}

// S^(k) and its derivative at `target`, from the series at `from`.
auto radial_jet(const Expansion& e, int kind, const WideComplex& gamma, const WideComplex& from, const WideComplex& target) -> Result<BallJet> {
    const double rate = 1.0 + std::sqrt(modulus(e.lambda)) + modulus(gamma) + e.m;
    const bool there = from == target;
    return radial_series(e, radial_coefficients(e), kind, gamma, from).and_then([&](const BallJet& start) { return there ? Result<BallJet>{start} : ode_continued(equation(e), from, start, target, 20.0 / rate); });
}

auto squared(Spheroid kind, double c) -> WideReal {
    const WideReal square = wide(c) * wide(c);
    return kind == Spheroid::oblate ? -square : square;
}
auto usable(double c) -> bool { return std::isfinite(c) && c >= 0.0; }

auto lambda_of(int n, int m, Complex gamma2) -> Result<WideBall> {
    return expansion(n, m, WideComplex{gamma2}, 0).transform([](const Expansion& e) { return ball(e.lambda, std::max({e.lambda.exponent(), e.gamma2.exponent(), std::int64_t{0}}) + 20); });
}
auto ps_between(int n, int m, Complex gamma2, double x) -> Result<WideBall> {
    if (!(std::abs(x) <= 1.0) || !finite(gamma2)) {
        return make_error<WideBall>(MathError::domain_error);
    }
    if (std::abs(x) == 1.0 && m > 0 && m <= n) {
        return WideBall{0.0};
    }
    return expansion(n, m, WideComplex{gamma2}, 0).transform([&](const Expansion& e) {
        const Ferrers f = ferrers(m, wide(x), 2 * e.d.size() + 1);
        return sum_over(e.d, f.value, e.first - m) * ball(e.norm, e.norm.exponent());
    });
}
auto qs_between(int n, int m, Complex gamma2, double x) -> Result<WideBall> {
    if (!(std::abs(x) < 1.0) || !finite(gamma2)) {
        return make_error<WideBall>(MathError::domain_error);
    }
    return expansion(n, m, WideComplex{gamma2}, 0).and_then([&](const Expansion& e) -> Result<WideBall> {
        const BallJet start = second_at_zero(e);
        if (x == 0.0) {
            return start.value;
        }
        return ode_continued(equation(e), WideComplex{}, start, WideComplex{x}, longest_step(e)).transform([](const BallJet& j) { return j.value; });
    });
}
auto rounded_real(const WideBall& v) -> Result<double> { return v.rounded_real(); }
auto rounded(const WideBall& v) -> Result<Complex> { return v.rounded(); }

}  // namespace

auto spheroidal_lambda(int n, int m, double gamma2) -> Result<double> { return lambda_of(n, m, gamma2).and_then(rounded_real); }
auto spheroidal_ps(int n, int m, double gamma2, double x) -> Result<double> { return ps_between(n, m, gamma2, x).and_then(rounded_real); }
auto spheroidal_qs(int n, int m, double gamma2, double x) -> Result<double> { return qs_between(n, m, gamma2, x).and_then(rounded_real); }
auto complex_spheroidal_lambda(int n, int m, Complex gamma2) -> Result<Complex> { return lambda_of(n, m, gamma2).and_then(rounded); }
auto spheroidal_ps_of_complex_gamma(int n, int m, Complex gamma2, double x) -> Result<Complex> { return ps_between(n, m, gamma2, x).and_then(rounded); }
auto spheroidal_qs_of_complex_gamma(int n, int m, Complex gamma2, double x) -> Result<Complex> { return qs_between(n, m, gamma2, x).and_then(rounded); }

auto complex_spheroidal_ps(int n, int m, Complex gamma2, Complex z) -> Result<Complex> { return complex_angular(n, m, gamma2, z, false); }
auto complex_spheroidal_qs(int n, int m, Complex gamma2, Complex z) -> Result<Complex> { return complex_angular(n, m, gamma2, z, true); }

auto spheroidal_radial(int kind, int n, int m, Complex gamma, Complex z) -> Result<Complex> {
    if (kind < 1 || kind > 4 || !finite(gamma) || !finite(z) || gamma == Complex{} || (z.imag() == 0.0 && std::abs(z.real()) <= 1.0)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (std::abs(gamma) * std::max(std::abs(z), 3.0) > 1e5) {
        return m < 0 || m > n ? make_error<Complex>(MathError::domain_error) : make_error<Complex>(MathError::not_implemented);
    }
    const WideComplex g{gamma};
    const WideComplex target{z};
    const double length = std::abs(z);
    const bool direct = kind == 1 || length >= 3.0;
    const WideComplex from = direct ? target : target * WideComplex{3.0 / length};
    return expansion(n, m, g * g, kind == 1 ? 0 : 150).and_then([&](const Expansion& e) { return radial_jet(e, kind, g, from, target); }).and_then([](const BallJet& j) { return j.value.rounded(); });
}

auto flammer_lambda(Spheroid kind, int n, int m, double c) -> Result<double> {
    if (!usable(c)) {
        return make_error<double>(MathError::domain_error);
    }
    return expansion(n, m, squared(kind, c), 0).and_then([](const Expansion& e) {
        return ball(e.lambda + e.gamma2, std::max({e.lambda.exponent(), e.gamma2.exponent(), std::int64_t{0}}) + 20).rounded_real();
    });
}

auto flammer_angular(Spheroid kind, int n, int m, double c, double eta) -> Result<double> {
    if (!usable(c) || !(std::abs(eta) < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    return expansion(n, m, squared(kind, c), 0).and_then([&](const Expansion& e) -> Result<double> {
        const bool odd = (n - m) % 2 != 0;
        // (-1)^m P_n^m(0) or its derivative, from the function of norm 1.
        const Ferrers zero = ferrers(m, WideReal{}, static_cast<std::size_t>(n - m) + 1);
        const WideComplex last = (odd ? zero.slope : zero.value).back() * wide_sqrt(e.ratio / wide(n + 0.5));
        const WideBall given = ball(m % 2 == 0 ? last : -last, last.exponent());
        const BallJet start = odd ? BallJet{WideBall{0.0}, given} : BallJet{given, WideBall{0.0}};
        if (eta == 0.0) {
            return start.value.rounded_real();
        }
        return ode_continued(equation(e), WideComplex{}, start, WideComplex{eta}, longest_step(e)).and_then([](const BallJet& j) { return j.value.rounded_real(); });
    });
}

auto flammer_radial(Spheroid kind, int k, int n, int m, double c, double xi) -> Result<double> {
    const bool oblate = kind == Spheroid::oblate;
    if (k < 1 || k > 2 || m < 0 || m > n || !usable(c) || c == 0.0 || !std::isfinite(xi) || !(oblate ? xi >= 0.0 : xi > 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    if (c * std::max(xi, 3.0) > 1e5) {
        return make_error<double>(MathError::not_implemented);
    }
    // gamma z = c xi for both.
    const auto along = [oblate](double v) { return oblate ? WideComplex{WideReal{}, wide(v)} : WideComplex{wide(v)}; };
    const WideComplex gamma = oblate ? WideComplex{WideReal{}, wide(-c)} : WideComplex{wide(c)};
    // The series needs z away from 0, that of the second kind |z| >= 3.
    const double from = k == 2 ? std::max(xi, 3.0) : std::max(xi, 0.5);
    return expansion(n, m, squared(kind, c), k == 1 ? 0 : 150).and_then([&](const Expansion& e) { return radial_jet(e, k, gamma, along(from), along(xi)); }).and_then([](const BallJet& j) {
        return j.value.rounded().transform([](Complex v) { return v.real(); });
    });
}

}  // namespace nimblecas
