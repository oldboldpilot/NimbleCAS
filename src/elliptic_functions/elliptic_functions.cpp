// Implementation of nimblecas.elliptic_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.elliptic_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.widefloat;
import nimblecas.theta_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto ratio(std::int64_t n, std::int64_t d) -> WideComplex { return WideComplex{WideReal::ratio(n, d)}; }
auto imaginary_unit() -> WideComplex { return {WideReal{}, WideReal{1.0}}; }
auto half_pi() -> WideComplex { return WideComplex{wide_pi().scaled(-1)}; }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
template <class T>
auto fail(MathError e) -> Result<T> {
    return make_error<T>(e);
}

// The arithmetic-geometric mean by the root nearer to the mean, which gives the principal K.
auto wide_agm(WideComplex a, WideComplex b) -> WideComplex {
    for (int i = 0; i < 100; ++i) {
        const WideComplex d = a - b;
        if (d.is_zero() || !d.defined() || d.exponent() < a.exponent() - WideReal::kBits + 10) {
            break;
        }
        const WideComplex mean = (a + b).scaled(-1);
        b = a * wide_sqrt(b / a);
        a = mean;
    }
    return a;
}

// Whether the theta functions take these.
auto in_range(const WideComplex& zeta, const WideComplex& tau) -> bool {
    return zeta.defined() && tau.defined() && zeta.exponent() < 60 && tau.exponent() < 50 && tau.im > WideReal{} && tau.im.exponent() > -50;
}

// The nome of a parameter other than 0 and 1.
struct Modulus {
    WideComplex rate;  // pi / (2 K)
    WideComplex tau;   // i K' / K
    explicit Modulus(Complex m)
        : rate(wide_agm(number(1.0), wide_sqrt(number(1.0) - WideComplex{m}))),
          tau(imaginary_unit() * rate / wide_agm(number(1.0), wide_sqrt(WideComplex{m}))) {}
};

// theta_s, theta_c, theta_d, theta_n of Neville: sn : cn : dn : 1 = s : c : d : n.
struct Neville {
    WideComplex s, c, d, n;
};
auto neville(Complex u, Complex m) -> Result<Neville> {
    if (!finite(u) || !finite(m)) {
        return fail<Neville>(MathError::domain_error);
    }
    const WideComplex z{u};
    if (m == Complex{}) {
        return z.exponent() > 60 ? fail<Neville>(MathError::not_implemented)
                                 : Result<Neville>{Neville{wide_sin(z), wide_cos(z), number(1.0), number(1.0)}};
    }
    if (m == Complex{1.0}) {
        const WideComplex turned = imaginary_unit() * z;
        return z.exponent() > 60 ? fail<Neville>(MathError::not_implemented)
                                 : Result<Neville>{Neville{-(imaginary_unit() * wide_sin(turned)), number(1.0), number(1.0), wide_cos(turned)}};
    }
    const Modulus p(m);
    const WideComplex zeta = z * p.rate;
    if (!in_range(zeta, p.tau)) {
        return fail<Neville>(MathError::not_implemented);
    }
    const auto at = [&](int j) { return wide_theta(j, zeta, p.tau, 0).front() / wide_theta(j, {}, p.tau, 0).front(); };
    // theta_3^2(0) = 2 K / pi.
    return Neville{wide_theta(1, zeta, p.tau, 0).front() / (wide_theta(1, {}, p.tau, 1).back() * p.rate), at(2), at(3), at(4)};
}

// a / b, a pole being an error.
auto quotient(const WideComplex& a, const WideComplex& b) -> Result<Complex> {
    return b.is_zero() ? fail<Complex>(MathError::domain_error) : rounded_or_overflow(a / b);
}

// Z(u), and E / K.
struct Zeta {
    WideComplex value;
    WideComplex slope;
};
auto zeta_function(Complex u, Complex m) -> Result<Zeta> {
    if (!finite(u) || !finite(m)) {
        return fail<Zeta>(MathError::domain_error);
    }
    if (m == Complex{}) {
        return Zeta{{}, number(1.0)};
    }
    if (m == Complex{1.0}) {
        return neville(u, m).and_then([](const Neville& f) {
            return f.n.is_zero() ? fail<Zeta>(MathError::domain_error) : Result<Zeta>{Zeta{f.s / f.n, {}}};
        });
    }
    const Modulus p(m);
    const WideComplex zeta = WideComplex{u} * p.rate;
    if (!in_range(zeta, p.tau)) {
        return fail<Zeta>(MathError::not_implemented);
    }
    // 22.16.32: the logarithmic derivative of theta_4. epsilon'(0) = dn^2(0) = 1 gives E / K, where the
    // last coefficient is half the second derivative.
    const auto at = wide_theta(4, zeta, p.tau, 1);
    const auto origin = wide_theta(4, {}, p.tau, 2);
    if (at.front().is_zero()) {
        return fail<Zeta>(MathError::domain_error);
    }
    return Zeta{p.rate * at.back() / at.front(), number(1.0) - p.rate * p.rate * origin.back().scaled(1) / origin.front()};
}

auto is_odd(const WideReal& n) -> bool { return wide_sincos_pi(n).cos.negative(); }

}  // namespace

// --- Jacobi ----------------------------------------------------------------------

auto complex_jacobi_elliptic(Complex u, Complex m) -> Result<ComplexJacobi> {
    return neville(u, m).and_then([](const Neville& f) {
        return zip_results(quotient(f.s, f.n), quotient(f.c, f.n), quotient(f.d, f.n)).transform([](const auto& v) {
            return std::apply([](Complex s, Complex c, Complex d) { return ComplexJacobi{s, c, d}; }, v);
        });
    });
}

auto complex_jacobi_ratio(JacobiRatio which, Complex u, Complex m) -> Result<Complex> {
    return neville(u, m).and_then([&](const Neville& f) {
        switch (which) {
            case JacobiRatio::ns: return quotient(f.n, f.s);
            case JacobiRatio::nc: return quotient(f.n, f.c);
            case JacobiRatio::nd: return quotient(f.n, f.d);
            case JacobiRatio::sc: return quotient(f.s, f.c);
            case JacobiRatio::sd: return quotient(f.s, f.d);
            case JacobiRatio::cd: return quotient(f.c, f.d);
            case JacobiRatio::cs: return quotient(f.c, f.s);
            case JacobiRatio::ds: return quotient(f.d, f.s);
            case JacobiRatio::dc: return quotient(f.d, f.c);
        }
        return fail<Complex>(MathError::domain_error);
    });
}

auto jacobi_amplitude(double x, double m) -> Result<double> {
    if (!std::isfinite(x) || !std::isfinite(m) || m > 1.0) {
        return fail<double>(MathError::domain_error);
    }
    if (m == 0.0) {
        return x;
    }
    if (m == 1.0) {
        // 2 arctan(tanh(x / 2)), which is pi / 2 to 512 bits for a large x.
        const WideReal half = WideReal{std::clamp(x, -2000.0, 2000.0)}.scaled(-1);
        return wide_atan2(wide_sinh(half), wide_cosh(half)).scaled(1).rounded();
    }
    // x = 2 n K + rest with |rest| <= K, and am(x) = n pi + am(rest).
    const WideReal n = (WideReal{x} * Modulus(m).rate.re / wide_pi()).nearest_integer();
    return neville(x, m).and_then([&](const Neville& f) {
        // theta_n is positive, and theta_s and theta_c change sign with every period 2 K.
        const WideReal angle = is_odd(n) ? wide_atan2(-f.s.re, -f.c.re) : wide_atan2(f.s.re, f.c.re);
        return (angle + n * wide_pi()).rounded();
    });
}

auto jacobi_epsilon(Complex u, Complex m) -> Result<Complex> {
    return zeta_function(u, m).and_then([&](const Zeta& z) { return rounded_or_overflow(z.value + z.slope * WideComplex{u}); });
}

auto jacobi_zeta(Complex u, Complex m) -> Result<Complex> {
    return zeta_function(u, m).and_then([](const Zeta& z) { return rounded_or_overflow(z.value); });
}

// --- Weierstrass --------------------------------------------------------------------

namespace {

// The sum, and 0 when it is less than the rounding of its terms: a double is never so close to a zero without being one.
// `size` is the binary exponent of what the terms are made of, for terms that are all 0 up to rounding.
auto settled(std::initializer_list<WideComplex> terms, std::int64_t size = WideReal{}.exponent()) -> WideComplex {
    constexpr std::int64_t kReliable = 430;
    WideComplex sum;
    std::int64_t largest = size;
    for (const WideComplex& t : terms) {
        sum += t;
        largest = t.is_zero() ? largest : std::max(largest, t.exponent());
    }
    return sum.defined() && sum.exponent() < largest - kReliable ? WideComplex{} : sum;
}

struct Lattice {
    WideComplex tau;
    WideComplex rate;  // pi / (2 omega1)
};
auto lattice_of(const WeierstrassLattice& given) -> Result<Lattice> {
    if (!finite(given.omega1) || !finite(given.omega3) || given.omega1 == Complex{}) {
        return fail<Lattice>(MathError::domain_error);
    }
    const WideComplex omega{given.omega1};
    const WideComplex tau = WideComplex{given.omega3} / omega;
    if (!(tau.im > WideReal{})) {
        return fail<Lattice>(MathError::domain_error);
    }
    return in_range({}, tau) ? Result<Lattice>{Lattice{tau, half_pi() / omega}} : fail<Lattice>(MathError::not_implemented);
}

// theta_1 at rate z, and at 0.
struct FirstTheta {
    std::vector<WideComplex> at;  // Taylor coefficients
    WideComplex slope;            // theta_1'(0)
    WideComplex third;            // theta_1'''(0) / theta_1'(0)
};
auto first_theta(Complex z, const Lattice& l, int order) -> Result<FirstTheta> {
    if (!finite(z)) {
        return fail<FirstTheta>(MathError::domain_error);
    }
    const WideComplex zeta = WideComplex{z} * l.rate;
    if (!in_range(zeta, l.tau)) {
        return fail<FirstTheta>(MathError::not_implemented);
    }
    const auto origin = wide_theta(1, {}, l.tau, 3);
    return FirstTheta{wide_theta(1, zeta, l.tau, order), origin.at(1), origin.back() * number(6.0) / origin.at(1)};
}

// Whether z = 2 a omega1 + 2 b omega3 for integers, which rounding hides in theta_1.
auto is_lattice_point(Complex z, const WeierstrassLattice& given) -> bool {
    const WideComplex first = WideComplex{given.omega1}.scaled(1);
    const WideComplex third = WideComplex{given.omega3}.scaled(1);
    const WideComplex tau = third / first;
    const WideComplex at = WideComplex{z} / first;
    const WideComplex b{(at.im / tau.im).nearest_integer()};
    const WideComplex a{(at - b * tau).re.nearest_integer()};
    return (WideComplex{z} - a * first - b * third).is_zero();
}

// f of the lattice and theta_1 with derivatives up to this order; a lattice point is a pole of f, and
// for order 0, sigma, a zero.
template <class F>
auto at_point(Complex z, const WeierstrassLattice& lattice, int order, F f) -> Result<Complex> {
    return lattice_of(lattice).and_then([&](const Lattice& l) {
        return first_theta(z, l, order).and_then([&](const FirstTheta& t) {
            if (is_lattice_point(z, lattice)) {
                return order > 0 ? fail<Complex>(MathError::domain_error) : Result<Complex>{Complex{}};
            }
            return rounded_or_overflow(f(l, t));
        });
    });
}

// e_1, e_2, e_3 by 23.6.5 - 23.6.7.
auto roots_of(const Lattice& l) -> std::array<WideComplex, 3> {
    const auto fourth = [&](int j) { return wide_power(wide_theta(j, {}, l.tau, 0).front(), 4); };
    const WideComplex a = fourth(2);
    const WideComplex b = fourth(4);
    const WideComplex scale = l.rate * l.rate * ratio(1, 3);
    return {scale * settled({a, b.scaled(1)}), scale * settled({a, -b}), -(scale * settled({a.scaled(1), b}))};
}

// The roots of 4 t^3 - g2 t - g3, by Cardano with the larger cube.
auto cubic_roots(const WideComplex& g2, const WideComplex& g3) -> std::array<WideComplex, 3> {
    const WideComplex q = g3.scaled(-3);
    const WideComplex p = g2 * ratio(1, 12);  // t^3 = 3 p t + 2 q
    const WideComplex root = wide_sqrt(q * q - p * p * p);
    const WideComplex plus = q + root;
    const WideComplex minus = q - root;
    const WideComplex c = wide_exp(wide_log(plus.norm() < minus.norm() ? minus : plus) * ratio(1, 3));
    const WideComplex turn{WideReal{-0.5}, wide_sqrt(WideReal{3.0}).scaled(-1)};
    std::array<WideComplex, 3> t{};
    WideComplex w = c;
    for (WideComplex& r : t) {
        r = w + p / w;
        w *= turn;
    }
    return t;
}

}  // namespace

auto lattice_roots(const WeierstrassLattice& lattice) -> Result<LatticeRoots> {
    return lattice_of(lattice).and_then([](const Lattice& l) {
        const auto [a, b, c] = roots_of(l);
        return zip_results(rounded_or_overflow(a), rounded_or_overflow(b), rounded_or_overflow(c)).transform([](const auto& v) {
            return std::apply([](Complex x, Complex y, Complex z) { return LatticeRoots{x, y, z}; }, v);
        });
    });
}

auto lattice_invariants(const WeierstrassLattice& lattice) -> Result<ComplexInvariants> {
    return lattice_of(lattice).and_then([](const Lattice& l) {
        const auto [a, b, c] = roots_of(l);
        const WideComplex g2 = settled({a * a, b * b, c * c}).scaled(1);
        const WideComplex g3 = (a * b * c).scaled(2);
        return zip_results(rounded_or_overflow(g2), rounded_or_overflow(g3)).transform([](const auto& v) {
            return std::apply([](Complex x, Complex y) { return ComplexInvariants{x, y}; }, v);
        });
    });
}

auto lattice_from_invariants(const ComplexInvariants& invariants) -> Result<WeierstrassLattice> {
    if (!finite(invariants.g2) || !finite(invariants.g3)) {
        return fail<WeierstrassLattice>(MathError::domain_error);
    }
    const WideComplex g2{invariants.g2};
    const WideComplex g3{invariants.g3};
    if ((g2 * g2 * g2 - number(27.0) * g3 * g3).is_zero()) {
        return fail<WeierstrassLattice>(MathError::domain_error);
    }
    const auto [e1, e2, e3] = cubic_roots(g2, g3);
    // With u = sqrt(e1 - e3): omega1 = K / u and omega3 = i K' / u for m = (e2 - e3) / (e1 - e3).
    const WideComplex root = wide_sqrt(e1 - e3);
    const WideComplex m = (e2 - e3) / (e1 - e3);
    WideComplex first = half_pi() / (root * wide_agm(number(1.0), wide_sqrt(number(1.0) - m)));
    WideComplex third = imaginary_unit() * half_pi() / (root * wide_agm(number(1.0), wide_sqrt(m)));
    if ((third / first).im.negative()) {
        third = -third;
    }
    // Gauss's reduction of the pair.
    for (int i = 0; i < 1000; ++i) {
        third -= WideComplex{(third / first).re.nearest_integer()} * first;
        if (!((third / first).norm() < WideReal{1.0})) {
            break;
        }
        first = std::exchange(third, -first);
    }
    return zip_results(rounded_or_overflow(first), rounded_or_overflow(third)).transform([](const auto& v) {
        return std::apply([](Complex x, Complex y) { return WeierstrassLattice{x, y}; }, v);
    });
}

auto complex_weierstrass_p(Complex z, const WeierstrassLattice& lattice) -> Result<Complex> {
    // 23.6.9 in the form theta_1''' / (3 theta_1') - (log theta_1)''.
    return at_point(z, lattice, 2, [](const Lattice& l, const FirstTheta& t) {
        const WideComplex first = t.at.at(1) / t.at.front();
        const WideComplex second = t.at.back().scaled(1) / t.at.front();
        return l.rate * l.rate * settled({t.third * ratio(1, 3), -second, first * first});
    });
}

auto complex_weierstrass_p_prime(Complex z, const WeierstrassLattice& lattice) -> Result<Complex> {
    return at_point(z, lattice, 3, [](const Lattice& l, const FirstTheta& t) {
        const WideComplex a = t.at.at(1) / t.at.front();
        const WideComplex b = t.at.at(2).scaled(1) / t.at.front();
        const WideComplex c = t.at.back() * number(6.0) / t.at.front();
        return -(l.rate * l.rate * l.rate * settled({c, number(-3.0) * a * b, number(2.0) * a * a * a}, 3 * std::max(b.exponent(), t.third.exponent()) / 2));
    });
}

auto complex_weierstrass_zeta(Complex z, const WeierstrassLattice& lattice) -> Result<Complex> {
    // 23.6.13 with eta1 / omega1 = -rate^2 theta_1''' / (3 theta_1').
    return at_point(z, lattice, 1, [&](const Lattice& l, const FirstTheta& t) {
        return l.rate * settled({t.at.back() / t.at.front(), -(WideComplex{z} * l.rate * t.third * ratio(1, 3))});
    });
}

auto complex_weierstrass_sigma(Complex z, const WeierstrassLattice& lattice) -> Result<Complex> {
    return at_point(z, lattice, 0, [&](const Lattice& l, const FirstTheta& t) {
        const WideComplex zeta = WideComplex{z} * l.rate;
        return wide_exp(-(zeta * zeta * t.third * ratio(1, 6))) * t.at.front() / (t.slope * l.rate);
    });
}

}  // namespace nimblecas
