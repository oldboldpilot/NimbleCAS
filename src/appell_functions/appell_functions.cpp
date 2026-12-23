// Implementation of nimblecas.appell_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.appell_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Parameters = std::vector<WideComplex>;

constexpr double kMostRatio = 0.9;

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto distance(const WideComplex& z) -> double { return std::abs(Complex{z.re.to_double(), z.im.to_double()}); }

// (upper_1)_k .. / ((lower_1)_k ..) x^k, and also / k! when `factorial`.
struct Factor {
    Parameters upper;
    Parameters lower;
    WideComplex x;
    bool factorial;
};
class Sequence {
public:
    explicit Sequence(Factor f) : f_(std::move(f)) {}
    auto next() -> WideComplex {
        const WideComplex out = now_;
        const WideComplex k = number(static_cast<double>(k_));
        WideComplex top = f_.x;
        WideComplex bottom = f_.factorial ? k + number(1.0) : number(1.0);
        std::ranges::for_each(f_.upper, [&](const WideComplex& v) { top *= v + k; });
        std::ranges::for_each(f_.lower, [&](const WideComplex& v) { bottom *= v + k; });
        now_ *= top / bottom;
        ++k_;
        return out;
    }

private:
    Factor f_;
    WideComplex now_{1.0};
    int k_ = 0;
};

// sum over m and n of S(m + n) P(m) Q(n), by the diagonals m + n = k. `ratio` is that of the diagonals for large k.
auto double_series(const Factor& s, const Factor& p, const Factor& q, double ratio) -> WideBall {
    constexpr int kMostDiagonals = 2500;
    double settled = 4.0;
    for (const Factor& f : {s, p, q}) {
        for (const WideComplex& v : f.upper) {
            settled = std::max(settled, 2.0 * distance(v));
        }
        for (const WideComplex& v : f.lower) {
            settled = std::max(settled, 2.0 * distance(v));
        }
    }
    if (!(ratio <= kMostRatio) || settled > 600.0) {
        return WideBall{MathError::not_implemented};
    }
    const auto rest = static_cast<std::int64_t>(-std::log2(1.0 - ratio)) + 4;
    WideBall result{MathError::not_implemented};
    // Twice as many bits when the first sum has lost too many.
    for (const std::int64_t bits : {120, 260}) {
        Sequence outer{s};
        Sequence first{p};
        Sequence second{q};
        std::vector<WideComplex> a;
        std::vector<WideComplex> b;
        WideComplex sum;
        std::int64_t largest = -(std::int64_t{1} << 60);
        int small = 0;
        for (int k = 0; k < kMostDiagonals && small < 4; ++k) {
            const WideComplex weight = outer.next();
            a.push_back(first.next());
            b.push_back(second.next());
            WideComplex diagonal;
            std::int64_t size = -(std::int64_t{1} << 60);
            for (const auto& [u, v] : std::views::zip(a, b | std::views::reverse)) {
                diagonal += u * v;
                size = u.is_zero() || v.is_zero() ? size : std::max(size, u.exponent() + v.exponent());
            }
            sum += weight * diagonal;
            size += weight.is_zero() ? -(std::int64_t{1} << 60) : weight.exponent() + static_cast<std::int64_t>(std::bit_width(a.size()));
            largest = std::max(largest, size);
            small = size < largest - bits && (static_cast<double>(k) > settled || size < -(std::int64_t{1} << 50)) ? small + 1 : 0;
            if (largest > 2000) {
                return WideBall{MathError::not_implemented};
            }
        }
        if (small < 4) {
            return WideBall{MathError::not_implemented};
        }
        result = WideBall{sum, std::max(largest - bits + rest, largest - 480)};
        if (result.bits() >= 58) {
            break;
        }
    }
    return result;
}

auto single(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& x) -> WideBall { return ball_olver_f(a, b, c, x) * ball_gamma(c); }
auto power(const WideComplex& z, const WideComplex& a) -> WideBall { return ball_pow(z, a); }

struct Candidate {
    double ratio;
    std::function<WideBall()> value;
};
auto best(const std::vector<Candidate>& candidates) -> WideBall {
    const auto chosen = std::ranges::min_element(candidates, {}, &Candidate::ratio);
    return chosen == candidates.end() || !(chosen->ratio <= kMostRatio) ? WideBall{MathError::not_implemented} : chosen->value();
}
// Whether (a)_k is 0 from some k on.
auto ends(const WideComplex& a) -> bool { return a.im.is_zero() && !(WideReal{} < a.re) && (a.re - a.re.nearest_integer()).is_zero(); }
auto larger(const WideComplex& x, const WideComplex& y) -> double { return std::max(distance(x), distance(y)); }

auto f1(const WideComplex& a, const WideComplex& b, const WideComplex& b2, const WideComplex& c, const WideComplex& x, const WideComplex& y) -> WideBall {
    const WideComplex one{1.0};
    if (y.is_zero()) {
        return single(a, b, c, x);
    }
    if (x.is_zero()) {
        return single(a, b2, c, y);
    }
    if ((x - y).is_zero()) {
        return single(a, b + b2, c, x);
    }
    const auto series = [&](const WideComplex& upper, const WideComplex& p, const WideComplex& q, const WideComplex& u, const WideComplex& v) {
        const bool finite = ends(upper) || (ends(p) && ends(q));
        return double_series({{upper}, {c}, one, false}, {{p}, {}, u, true}, {{q}, {}, v, true}, finite ? 0.0 : larger(u, v));
    };
    if (ends(a) || (ends(b) && ends(b2))) {
        return series(a, b, b2, x, y);
    }
    const WideComplex p = one - x;
    const WideComplex r = one - y;
    std::vector<Candidate> all{{larger(x, y), [&] { return series(a, b, b2, x, y); }}};
    const WideComplex third = c - b - b2;
    if (!p.is_zero() && !r.is_zero()) {
        const WideComplex u = -(x / p);
        const WideComplex v = -(y / r);
        const WideComplex over_x = (y - x) / p;
        const WideComplex over_y = (x - y) / r;
        all.push_back({larger(u, v), [=] { return power(p, -b) * power(r, -b2) * series(c - a, b, b2, u, v); }});
        all.push_back({larger(u, over_x), [=] { return power(p, -a) * series(a, third, b2, u, over_x); }});
        all.push_back({larger(v, over_y), [=] { return power(r, -a) * series(a, b, third, over_y, v); }});
        // For Re x < 1 the ratio along (t x, t y) stays below 1, so that no cut is crossed.
        if (!p.re.negative()) {
            all.push_back({larger(over_x, y), [=] { return power(p, -b) * power(r, c - a - b2) * series(c - a, b, third, over_x, y); }});
        }
        if (!r.re.negative()) {
            all.push_back({larger(x, over_y), [=] { return power(r, -b2) * power(p, c - a - b) * series(c - a, third, b2, x, over_y); }});
        }
    }
    return best(all);
}

auto f2(const WideComplex& a, const WideComplex& b, const WideComplex& b2, const WideComplex& c, const WideComplex& c2, const WideComplex& x, const WideComplex& y) -> WideBall {
    const WideComplex one{1.0};
    if (y.is_zero()) {
        return single(a, b, c, x);
    }
    if (x.is_zero()) {
        return single(a, b2, c2, y);
    }
    if (ends(a) || (ends(b) && ends(b2))) {
        return double_series({{a}, {}, one, false}, {{b}, {c}, x, true}, {{b2}, {c2}, y, true}, 0.0);
    }
    const double size = distance(x) + distance(y);
    std::vector<Candidate> all;
    const auto add = [&](const WideComplex& divisor, bool first, bool second) {
        if (divisor.is_zero()) {
            return;
        }
        const double ratio = size / distance(divisor);
        const WideComplex u = first ? -(x / divisor) : x / divisor;
        const WideComplex v = second ? -(y / divisor) : y / divisor;
        const WideComplex p = first ? c - b : b;
        const WideComplex q = second ? c2 - b2 : b2;
        all.push_back({ratio, [=] { return power(divisor, -a) * double_series({{a}, {}, one, false}, {{p}, {c}, u, true}, {{q}, {c2}, v, true}, ratio); }});
    };
    add(one, false, false);
    add(one - x, true, false);
    add(one - y, false, true);
    add(one - x - y, true, true);
    return best(all);
}

auto f4_series(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& c2, const WideComplex& x, const WideComplex& y, double ratio) -> WideBall {
    return double_series({{a, b}, {}, number(1.0), false}, {{}, {c}, x, true}, {{}, {c2}, y, true}, ratio);
}
// 16.16.10, for large y.
auto f4_far(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& c2, const WideComplex& x, const WideComplex& y, double ratio) -> WideBall {
    const WideComplex one{1.0};
    const WideComplex u = x / y;
    const WideComplex v = one / y;
    const auto part = [&](const WideComplex& p, const WideComplex& q) {
        return ball_gamma(q - p) * ball_reciprocal_gamma(c2 - p) * ball_reciprocal_gamma(q) * power(-y, -p) * f4_series(p, p - c2 + one, c, p - q + one, u, v, ratio);
    };
    const auto whole = [&](const WideComplex& p, const WideComplex& q) { return part(p, q) + part(q, p); };
    const WideComplex difference = b - a;
    const bool integer = difference.im.is_zero() && (difference.re - difference.re.nearest_integer()).is_zero();
    const WideBall sum = integer ? ball_limit([&](const WideComplex& d) { return whole(a, b + d); }) : whole(a, b);
    return sum * ball_gamma(c2);
}
auto f4(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& c2, const WideComplex& x, const WideComplex& y) -> WideBall {
    if (y.is_zero()) {
        return single(a, b, c, x);
    }
    if (x.is_zero()) {
        return single(a, b, c2, y);
    }
    if (ends(a) || ends(b)) {
        return f4_series(a, b, c, c2, x, y, 0.0);
    }
    const double p = std::sqrt(distance(x));
    const double q = std::sqrt(distance(y));
    const auto square = [](double v) { return v * v; };
    std::vector<Candidate> all{{square(p + q), [&] { return f4_series(a, b, c, c2, x, y, square(p + q)); }}};
    const auto positive = [](const WideComplex& z) { return z.im.is_zero() && !z.re.negative(); };
    if (!positive(y)) {
        all.push_back({square((p + 1.0) / q), [&] { return f4_far(a, b, c, c2, x, y, square((p + 1.0) / q)); }});
    }
    if (!positive(x)) {
        all.push_back({square((q + 1.0) / p), [&] { return f4_far(a, b, c2, c, y, x, square((q + 1.0) / p)); }});
    }
    return best(all);
}

auto finite(std::initializer_list<Complex> all) -> bool {
    return std::ranges::all_of(all, [](Complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); });
}
auto pole(Complex c) -> bool { return c.imag() == 0.0 && c.real() <= 0.0 && c.real() == std::round(c.real()); }

}  // namespace

auto appell_f1(Complex a, Complex b, Complex b2, Complex c, Complex x, Complex y) -> Result<Complex> {
    if (!finite({a, b, b2, c, x, y}) || pole(c)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f1(WideComplex{a}, WideComplex{b}, WideComplex{b2}, WideComplex{c}, WideComplex{x}, WideComplex{y}).rounded();
}
auto appell_f2(Complex a, Complex b, Complex b2, Complex c, Complex c2, Complex x, Complex y) -> Result<Complex> {
    if (!finite({a, b, b2, c, c2, x, y}) || pole(c) || pole(c2)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f2(WideComplex{a}, WideComplex{b}, WideComplex{b2}, WideComplex{c}, WideComplex{c2}, WideComplex{x}, WideComplex{y}).rounded();
}
auto appell_f3(Complex a, Complex a2, Complex b, Complex b2, Complex c, Complex x, Complex y) -> Result<Complex> {
    if (!finite({a, a2, b, b2, c, x, y}) || pole(c)) {
        return make_error<Complex>(MathError::domain_error);
    }
    const WideComplex u{x};
    const WideComplex v{y};
    const WideComplex lower{c};
    if (v.is_zero()) {
        return single(WideComplex{a}, WideComplex{b}, lower, u).rounded();
    }
    if (u.is_zero()) {
        return single(WideComplex{a2}, WideComplex{b2}, lower, v).rounded();
    }
    const bool finite_sum = (ends(WideComplex{a}) || ends(WideComplex{b})) && (ends(WideComplex{a2}) || ends(WideComplex{b2}));
    return double_series({{}, {lower}, number(1.0), false}, {{WideComplex{a}, WideComplex{b}}, {}, u, true}, {{WideComplex{a2}, WideComplex{b2}}, {}, v, true}, finite_sum ? 0.0 : larger(u, v)).rounded();
}
auto appell_f4(Complex a, Complex b, Complex c, Complex c2, Complex x, Complex y) -> Result<Complex> {
    if (!finite({a, b, c, c2, x, y}) || pole(c) || pole(c2)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return f4(WideComplex{a}, WideComplex{b}, WideComplex{c}, WideComplex{c2}, WideComplex{x}, WideComplex{y}).rounded();
}

}  // namespace nimblecas
