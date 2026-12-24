// Implementation of nimblecas.heun_pairs.
// @author Olumuyiwa Oluwasanmi
//
// A map of the line brings the pair to 0 and 1 and a third point to a > 1, the fourth to infinity. There the function is a series of
// the polynomials y_j(x) = 2F1(-j, j + omega; gamma; x), omega = gamma + delta - 1 (Svartholm; DLMF 31.11), which converges in the
// ellipse with the foci 0 and 1 through a. The power series at 0, whose recurrence has products of one sign, tells which eigenvalue
// has the number m.

module nimblecas.heun_pairs;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_linear_ode;
import nimblecas.heun_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr int kMostNumber = 300;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// Heun's equation for the pair (0, 1).
struct Canonical {
    WideReal a;  // > 1
    WideReal alpha;
    WideReal beta;
    WideReal gamma;
    WideReal delta;
    WideReal epsilon;
};
// How it comes from the given one: q = offset + factor q'. With an affine map x = (z - origin) / span. With infinity as the second
// point x = (z - origin) / (z - centre), and w = ((origin - centre) / (z - centre))^alpha y(x).
struct Mapped {
    Canonical equation;
    WideReal offset;
    WideReal factor;
    WideReal origin;
    WideReal span;
    WideReal centre;
    bool from_infinity = false;
    bool turned = false;  // the first point is at x = 1
};

struct Point {
    WideReal at;
    WideReal parameter;
};
auto point(HeunPoint which, const HeunRealParameters& p) -> Point {
    const WideReal epsilon = wide(p.alpha) + wide(p.beta) + wide(1.0) - wide(p.gamma) - wide(p.delta);
    return which == HeunPoint::zero ? Point{wide(0.0), wide(p.gamma)} : which == HeunPoint::one ? Point{wide(1.0), wide(p.delta)} : Point{wide(p.a), epsilon};
}
auto positive(const WideReal& v) -> bool { return !v.is_zero() && !v.negative(); }

auto affine(const Point& s, const Point& t, const Point& third, const HeunRealParameters& p) -> Result<Mapped> {
    const WideReal one{1.0};
    const WideReal alpha = wide(p.alpha);
    const WideReal beta = wide(p.beta);
    const auto from = [&](const Point& origin, const Point& end, bool turned) {
        const WideReal span = end.at - origin.at;
        return Mapped{{(third.at - origin.at) / span, alpha, beta, origin.parameter, end.parameter, third.parameter}, alpha * beta * origin.at, span, origin.at, span, {}, false, turned};
    };
    const Mapped direct = from(s, t, false);
    if (direct.equation.a > one) {
        return direct;
    }
    return direct.equation.a.negative() ? Result<Mapped>{from(t, s, true)} : make_error<Mapped>(MathError::domain_error);
}
auto projective(const Point& s, const Point& u, const Point& v, const HeunRealParameters& p) -> Result<Mapped> {
    const WideReal one{1.0};
    const WideReal alpha = wide(p.alpha);
    const WideReal beta = wide(p.beta);
    const WideReal a = (v.at - s.at) / (v.at - u.at);
    if (a.negative()) {
        return projective(s, v, u, p);  // v is the nearer one
    }
    if (!(a > one) || !(beta < alpha + one)) {
        return make_error<Mapped>(MathError::domain_error);
    }
    const WideReal other = alpha + one - u.parameter;
    if (!positive(other)) {
        return make_error<Mapped>(MathError::not_implemented);
    }
    return Mapped{{a, alpha, other, s.parameter, one + alpha - beta, v.parameter}, alpha * beta * s.at + (v.at - s.at) * alpha * s.parameter, u.at - v.at, s.at, {}, u.at, true, false};
}

auto mapped(HeunPoint first, HeunPoint second, const HeunRealParameters& p) -> Result<Mapped> {
    const bool known = std::ranges::all_of(std::array{first, second}, [](HeunPoint h) { return h <= HeunPoint::infinity; });
    const bool usable = std::ranges::all_of(std::array{p.a, p.alpha, p.beta, p.gamma, p.delta}, [](double v) { return std::isfinite(v); });
    if (!known || !usable || first == second || first == HeunPoint::infinity || p.a == 0.0 || p.a == 1.0 || !(p.alpha > 0.0) || !(p.beta > 0.0)) {
        return make_error<Mapped>(MathError::domain_error);
    }
    std::vector<Point> others;
    std::ranges::for_each(std::array{HeunPoint::zero, HeunPoint::one, HeunPoint::a}, [&](HeunPoint h) {
        if (h != first && h != second) {
            others.push_back(point(h, p));
        }
    });
    const Point s = point(first, p);
    if (!positive(s.parameter)) {
        return make_error<Mapped>(MathError::domain_error);
    }
    if (second == HeunPoint::infinity) {
        return projective(s, others.front(), others.back(), p);
    }
    const Point t = point(second, p);
    return positive(t.parameter) ? affine(s, t, others.front(), p) : make_error<Mapped>(MathError::domain_error);
}

// --- The eigenvalues -----------------------------------------------------------------

// The recurrence 31.3.3 of the power series at 0; its eigenvalues are -q.
auto power_matrix(const Canonical& e, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal t;
    const WideReal one{1.0};
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const WideReal j = wide(static_cast<double>(i));
        t.below.push_back(-((j - one + e.alpha) * (j - one + e.beta)));
        t.diagonal.push_back(j * ((j - one + e.gamma) * (one + e.a) + e.a * e.delta + e.epsilon));
        t.above.push_back(-(e.a * (j + one) * (j + e.gamma)));
    });
    return t;
}

// x y_j = up y_(j+1) + middle y_j + down y_(j-1).
struct Step {
    WideReal up;
    WideReal middle;
    WideReal down;
};
auto step(const Canonical& e, double number) -> Step {
    const WideReal one{1.0};
    const WideReal omega = e.gamma + e.delta - one;
    const WideReal j = wide(number);
    const WideReal twice = j.scaled(1) + omega;
    const WideReal up = number == 0.0 ? -(e.gamma / (omega + one)) : -((j + omega) * (j + e.gamma) / (twice * (twice + one)));
    const WideReal down = number == 0.0 ? WideReal{} : -(j * (j + e.delta - one) / (twice * (twice - one)));
    return {up, -(up + down), down};
}
// The recurrence of the coefficients of y_j; its eigenvalues are q.
auto polynomial_matrix(const Canonical& e, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal t;
    const WideReal one{1.0};
    const WideReal omega = e.gamma + e.delta - one;
    const WideReal product = e.alpha * e.beta;
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const auto number = static_cast<double>(i);
        const WideReal j = wide(number);
        const WideReal before = j - one;
        const WideReal after = j + one;
        const Step here = step(e, number);
        const WideReal lambda = j * (j + omega);
        t.below.push_back(i == 0 ? WideReal{} : step(e, number - 1.0).up * (before + e.alpha) * (before + e.beta));
        t.diagonal.push_back(here.middle * (lambda + product) - e.a * lambda + e.epsilon * ((j + omega) * here.down - j * here.up));
        t.above.push_back(step(e, number + 1.0).down * (after + omega - e.alpha) * (after + omega - e.beta));
    });
    return t;
}

// The logarithm of the size of the ellipse with the foci 0 and 1 through x.
auto ellipse(Complex x) -> double { return std::log(std::abs(x) + std::abs(x - 1.0) + std::sqrt(std::max(std::pow(std::abs(x) + std::abs(x - 1.0), 2.0) - 1.0, 0.0))); }

struct Function {
    Mapped map;
    WideReal q;
    std::vector<WideReal> c;
};
auto solved(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p) -> Result<Function> {
    if (m < 0) {
        return make_error<Function>(MathError::domain_error);
    }
    return mapped(first, second, p).and_then([&](const Mapped& map) -> Result<Function> {
        const double a = map.equation.a.to_double();
        // The power series only has to tell the eigenvalues apart, which grow as m^2.
        const double rough = 2.0 * m + (70.0 + 2.0 * std::log2(m + 1.0)) / std::log2(a) + 20.0;
        const double fine = m + 460.0 / (ellipse(a) / std::numbers::ln2) + 20.0;
        if (m > kMostNumber || !(std::max(rough, fine) <= static_cast<double>(kMostRows))) {
            return make_error<Function>(MathError::not_implemented);
        }
        return tridiagonal_eigenpair(power_matrix(map.equation, static_cast<std::size_t>(rough)), static_cast<std::size_t>(m)).and_then([&](const WideEigenpair& near) {
            const WideReal guess = -near.value;
            return tridiagonal_limit([&](std::size_t rows) { return polynomial_matrix(map.equation, rows); }, [&](const WideTridiagonal& t) { return tridiagonal_refined(t, guess); }, static_cast<std::size_t>(fine)).and_then([&](WideEigenpair pair) {
                const WideReal moved = pair.value - guess;
                const bool same = moved.is_zero() || moved.exponent() < std::max<std::int64_t>(guess.exponent(), 0) - 40;
                return same ? Result<Function>{Function{map, pair.value, std::move(pair.vector)}} : make_error<Function>(MathError::not_implemented);
            });
        });
    });
}

// --- The functions ---------------------------------------------------------------------

// The sum and its derivative at x, inside of the ellipse.
auto summed(const Function& f, const WideComplex& x) -> BallJet {
    WideComplex before;
    WideComplex slope_before;
    WideComplex now{1.0};
    WideComplex slope;
    WideComplex sum;
    WideComplex slopes;
    std::int64_t largest = -(std::int64_t{1} << 60);
    std::int64_t last = largest;
    for (const auto& [i, v] : f.c | std::views::enumerate) {
        const WideComplex c{v};
        sum += c * now;
        slopes += c * slope;
        // Near a zero of y_j the error is that of its neighbours.
        last = v.exponent() + std::max({now.exponent(), before.exponent(), slope.exponent(), slope_before.exponent()});
        largest = std::max(largest, last);
        const Step s = step(f.map.equation, static_cast<double>(i));
        const WideComplex shifted = x - WideComplex{s.middle};
        const WideComplex down{s.down};
        const WideComplex up{s.up};
        const WideComplex next = (shifted * now - down * before) / up;
        const WideComplex slope_next = (now + shifted * slope - down * slope_before) / up;
        before = std::exchange(now, next);
        slope_before = std::exchange(slope, slope_next);
    }
    const std::int64_t error = std::max(largest - 420, last + 8);
    return {WideBall{sum, error}, WideBall{slopes, error}};
}

// The function at x with any norm, for x that is not in [a, infinity).
auto canonical_value(const Function& f, const WideComplex& x) -> Result<WideBall> {
    const Canonical& e = f.map.equation;
    const Complex near = x.rounded().value_or(Complex{1e300});
    const double most = ellipse(e.a.to_double());
    if (ellipse(near) <= 0.5 * most) {
        return summed(f, x).value;
    }
    // From a point of a smaller ellipse in the same half plane, or on the same side of the pair.
    const double wide_axis = std::cosh(0.45 * most);
    const double narrow_axis = std::sinh(0.45 * most);
    const Complex start = near.imag() > 0.0 ? Complex{0.5, 0.5 * narrow_axis} : near.imag() < 0.0 ? Complex{0.5, -0.5 * narrow_axis} : Complex{0.5 + (near.real() < 0.0 ? -0.5 : 0.5) * wide_axis};
    const WideComplex one{1.0};
    const WideComplex a{e.a};
    const WideComplex gamma{e.gamma};
    const WideComplex delta{e.delta};
    const WideComplex epsilon{e.epsilon};
    const WideLinearOde ode{
        {WideComplex{}, a, -(one + a), one},
        {gamma * a, -(gamma * (one + a) + delta * a + epsilon), gamma + delta + epsilon},
        {WideComplex{-f.q}, WideComplex{e.alpha * e.beta}},
        {WideComplex{}, one, a},
    };
    const WideComplex from{start};
    return ode_continued(ode, from, summed(f, from), x, 1e200).or_else([](MathError why) { return make_error<BallJet>(why == MathError::domain_error ? MathError::not_implemented : why); }).transform([](const BallJet& j) { return j.value; });
}

auto evaluated(const Function& f, const WideComplex& z) -> Result<WideBall> {
    const Mapped& map = f.map;
    const WideComplex one{1.0};
    const WideComplex origin{map.origin};
    const WideComplex centre{map.centre};
    if (map.from_infinity && (z - centre).is_zero()) {
        return make_error<WideBall>(MathError::domain_error);
    }
    const WideComplex x = map.from_infinity ? (z - origin) / (z - centre) : (z - origin) / WideComplex{map.span};
    const bool real = z.im.is_zero();
    if (real && (!(x.re < map.equation.a) || (map.from_infinity && !(x.re < one.re)))) {
        return make_error<WideBall>(MathError::domain_error);
    }
    const WideBall norm = summed(f, map.turned ? one : WideComplex{}).value;
    const WideBall factor = map.from_infinity ? ball_pow((origin - centre) / (z - centre), WideComplex{map.equation.alpha}) : WideBall{1.0};
    return canonical_value(f, x).transform([&](const WideBall& v) { return factor * v / norm; });
}

}  // namespace

auto heun_pair_eigenvalue(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p) -> Result<double> {
    return solved(first, second, m, p).and_then([](const Function& f) {
        const WideReal moved = f.map.factor * f.q;
        const std::int64_t size = std::max({f.map.offset.exponent(), moved.exponent(), f.map.factor.exponent()});
        return WideBall{WideComplex{f.map.offset + moved}, size - 440}.rounded_real();
    });
}
auto heun_pair(HeunPoint first, HeunPoint second, int m, const HeunRealParameters& p, Complex z) -> Result<Complex> {
    if (!finite(z)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return solved(first, second, m, p).and_then([&](const Function& f) { return evaluated(f, WideComplex{z}); }).and_then([](const WideBall& v) { return v.rounded(); });
}

}  // namespace nimblecas
