// Implementation of nimblecas.elliptic_integrals.
// @author Olumuyiwa Oluwasanmi
//
// Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10
// (1995), 13-26, with the series DLMF 19.36.1 and 19.36.2 once the arguments agree.

module nimblecas.elliptic_integrals;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr int kMaxSteps = 4000;

// How many bits of a result are computed. The duplication stops when the arguments agree to 2^-agree. What its series leave
// out is below 2^(12 - 8 agree); of 300 random results each had 120 bits with 14, and 488 with 60.
struct Effort {
    std::int64_t agree;
    std::int64_t bits;
    int words;  // of 64 bits in the numbers between
};
constexpr Effort kUsual{.agree = 14, .bits = 100, .words = 4};
constexpr Effort kMost{.agree = 60, .bits = 460, .words = WideReal::kLimbs};  // for sums that lose digits

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto all_finite(std::initializer_list<Complex> zs) -> bool { return std::ranges::all_of(zs, finite); }
auto on_cut(Complex z) -> bool { return z.imag() == 0.0 && z.real() < 0.0; }
auto zeros(std::initializer_list<Complex> zs) -> std::ptrdiff_t { return std::ranges::count(zs, Complex{}); }
auto w(double v) -> WideComplex { return WideComplex{v}; }
auto frac(std::int64_t n, std::int64_t d) -> WideComplex { return WideComplex{WideReal::ratio(n, d)}; }
auto undefined() -> WideComplex { return WideComplex{WideReal{std::numeric_limits<double>::quiet_NaN()}}; }

// Whether every difference is below 2^-bits of the mean.
auto agree(std::int64_t bits, std::initializer_list<WideComplex> differences, const WideComplex& mean) -> bool {
    return !mean.is_zero() && std::ranges::all_of(differences, [&](const WideComplex& d) { return d.is_zero() || d.exponent() < mean.exponent() - bits; });
}

// The next arguments (v + lambda) / 4.
struct Duplication {
    int words;
    WideComplex sx, sy, sz, lambda;
    Duplication(const WideComplex& x, const WideComplex& y, const WideComplex& z, const Effort& effort)
        : words(effort.words), sx(root(x)), sy(root(y)), sz(root(z)), lambda(sx * sy + (sx + sy) * sz) {}
    [[nodiscard]] auto root(const WideComplex& v) const -> WideComplex { return wide_sqrt(v, words).truncated(words); }
    auto step(WideComplex& v) const -> void { v = (v + lambda).scaled(-2).truncated(words); }
};

auto rf(WideComplex x, WideComplex y, WideComplex z, const Effort& effort = kUsual) -> WideComplex {
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + z) * frac(1, 3);
        const WideComplex dx = mean - x;
        const WideComplex dy = mean - y;
        const WideComplex dz = mean - z;
        if (!mean.defined()) {
            break;
        }
        if (agree(effort.agree, {dx, dy, dz}, mean)) {
            const WideComplex a = dx / mean;
            const WideComplex b = dy / mean;
            const WideComplex c = -(a + b);
            const WideComplex e2 = a * b - c * c;
            const WideComplex e3 = a * b * c;
            const WideComplex series = w(1.0) - e2 * frac(1, 10) + e3 * frac(1, 14) + e2 * e2 * frac(1, 24) - e2 * e3 * frac(3, 44) -
                                       e2 * e2 * e2 * frac(5, 208) + e3 * e3 * frac(3, 104) + e2 * e2 * e3 * frac(1, 16);
            return series / wide_sqrt(mean);
        }
        const Duplication d(x, y, z, effort);
        d.step(x);
        d.step(y);
        d.step(z);
    }
    return undefined();
}

// The common series of R_J and R_D (19.36.2), in the elementary symmetric functions.
auto rj_series(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& p) -> WideComplex {
    const WideComplex p2 = p * p;
    const WideComplex abc = a * b * c;
    const WideComplex e2 = a * b + a * c + b * c - w(3.0) * p2;
    const WideComplex e3 = abc + w(2.0) * e2 * p + w(4.0) * p2 * p;
    const WideComplex e4 = (w(2.0) * abc + e2 * p + w(3.0) * p2 * p) * p;
    const WideComplex e5 = abc * p2;
    return w(1.0) - e2 * frac(3, 14) + e3 * frac(1, 6) + e2 * e2 * frac(9, 88) - e4 * frac(3, 22) - e2 * e3 * frac(9, 52) +
           e5 * frac(3, 26) - e2 * e2 * e2 * frac(1, 16) + e3 * e3 * frac(3, 40) + e2 * e4 * frac(3, 20) +
           e2 * e2 * e3 * frac(45, 272) - (e3 * e4 + e2 * e5) * frac(9, 68);
}

auto rd(WideComplex x, WideComplex y, WideComplex z, const Effort& effort = kUsual) -> WideComplex {
    WideComplex sum;
    std::int64_t power = 0;  // of 1/4
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + w(3.0) * z) * frac(1, 5);
        if (!mean.defined()) {
            break;
        }
        if (agree(effort.agree, {mean - x, mean - y, mean - z}, mean)) {
            const WideComplex a = (mean - x) / mean;
            const WideComplex b = (mean - y) / mean;
            const WideComplex c = -(a + b) * frac(1, 3);
            return w(3.0) * sum + (rj_series(a, b, c, c) / (mean * wide_sqrt(mean))).scaled(-2 * power);
        }
        const Duplication d(x, y, z, effort);
        sum += (w(1.0) / (d.sz * (z + d.lambda))).scaled(-2 * power);
        d.step(x);
        d.step(y);
        d.step(z);
        ++power;
    }
    return undefined();
}

// R_C(1, 1 + e) = arctan(sqrt(e)) / sqrt(e).
auto rc_one(const WideComplex& e, const Effort& effort) -> WideComplex {
    if (e.is_zero()) {
        return w(1.0);
    }
    if (e.exponent() < -10) {
        WideComplex sum = w(1.0);
        WideComplex power = w(1.0);
        const WideComplex factor = -e.truncated(effort.words);
        for (int k = 1; k < 60 && power.exponent() > -effort.bits - 20; ++k) {
            power = (power * factor).truncated(effort.words);
            sum += power / w(2.0 * k + 1.0);
        }
        return sum;
    }
    const WideComplex root = wide_sqrt(e);
    const WideComplex i{WideReal{}, WideReal{1.0}};
    return (wide_log(w(1.0) + i * root) - wide_log(w(1.0) - i * root)) / (w(2.0) * i * root);
}

auto rc(const WideComplex& x, const WideComplex& y, const Effort& effort = kUsual) -> WideComplex { return rf(x, y, y, effort); }

auto rj(WideComplex x, WideComplex y, WideComplex z, WideComplex p, const Effort& effort = kUsual) -> WideComplex {
    const WideComplex delta = (p - x) * (p - y) * (p - z);
    if (delta.is_zero()) {
        // p equals an argument.
        return (p - x).is_zero() ? rd(y, z, x, effort) : (p - y).is_zero() ? rd(x, z, y, effort) : rd(x, y, z, effort);
    }
    WideComplex sum;
    std::int64_t power = 0;
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + z + p.scaled(1)) * frac(1, 5);
        if (!mean.defined()) {
            break;
        }
        if (agree(effort.agree, {mean - x, mean - y, mean - z, mean - p}, mean)) {
            const WideComplex a = (mean - x) / mean;
            const WideComplex b = (mean - y) / mean;
            const WideComplex c = (mean - z) / mean;
            const WideComplex q = -(a + b + c).scaled(-1);
            return w(6.0) * sum + (rj_series(a, b, c, q) / (mean * wide_sqrt(mean))).scaled(-2 * power);
        }
        const Duplication d(x, y, z, effort);
        const WideComplex root = d.root(p);
        const WideComplex dm = ((root + d.sx) * (root + d.sy)).truncated(effort.words) * (root + d.sz);
        const WideComplex e = delta.scaled(-6 * power) / (dm * dm);
        sum += (rc_one(e, effort) / dm).scaled(-2 * power);
        d.step(x);
        d.step(y);
        d.step(z);
        d.step(p);
        ++power;
    }
    return undefined();
}

auto domain() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
auto unproved() -> std::unexpected<MathError> { return std::unexpected(MathError::not_implemented); }

// A value and the number of its bits that are right.
struct Approximate {
    WideComplex value;
    std::int64_t bits;
};
// The sum of parts with `bits` right bits each; those that cancel are lost.
auto sum_of(std::int64_t bits, std::initializer_list<WideComplex> parts) -> Approximate {
    Approximate sum{.value = {}, .bits = bits};
    std::int64_t largest = std::numeric_limits<std::int64_t>::min();
    for (const WideComplex& part : parts) {
        sum.value += part;
        largest = part.is_zero() ? largest : std::max(largest, part.exponent());
    }
    if (largest != std::numeric_limits<std::int64_t>::min()) {
        sum.bits = sum.value.is_zero() ? 0 : bits + sum.value.exponent() - largest;
    }
    return sum;
}
// f(effort) with enough right bits for a double. When it has too few, it is computed again with the most bits.
template <class F>
auto settled(F f) -> Result<WideComplex> {
    const auto attempt = [&](const Effort& effort) {
        return Result<Approximate>{f(effort)}.and_then([](const Approximate& v) -> Result<WideComplex> { return v.bits >= 60 || !v.value.defined() ? Result<WideComplex>{v.value} : unproved(); });
    };
    return attempt(kUsual).or_else([&](MathError error) { return error == MathError::not_implemented ? attempt(kMost) : make_error<WideComplex>(error); });
}

// 19.20.14 with q = -p > 0 and z the largest.
auto rj_principal(WideReal x, WideReal y, WideReal z, const WideReal& q, const Effort& effort) -> Approximate {
    if (x > z) {
        std::swap(x, z);
    }
    if (y > z) {
        std::swap(y, z);
    }
    const WideReal p = (z * (x + y + q) - x * y) / (z + q);
    const WideReal pq = p * q;
    const WideReal s = x * y + pq;
    const WideComplex last = w(3.0) * WideComplex{wide_sqrt(x * y * z / s)} * rc(s, pq, effort);
    const Approximate sum = sum_of(effort.bits, {WideComplex{p - z} * rj(x, y, z, p, effort), w(-3.0) * rf(x, y, z, effort), last});
    return {sum.value / WideComplex{z + q}, sum.bits};
}

auto rg(WideComplex x, WideComplex y, WideComplex z, const Effort& effort) -> Approximate {
    // z is an argument of the largest size.
    if (x.exponent() > z.exponent()) {
        std::swap(x, z);
    }
    if (y.exponent() > z.exponent()) {
        std::swap(y, z);
    }
    if (x.is_zero() && y.is_zero()) {
        return {wide_sqrt(z).scaled(-1), effort.bits};
    }
    const WideComplex last = wide_sqrt(x) * wide_sqrt(y) / wide_sqrt(z);
    const Approximate sum = sum_of(effort.bits, {z * rf(x, y, z, effort), (x - z) * (z - y) * rd(x, y, z, effort) * frac(1, 3), last});
    return {sum.value.scaled(-1), sum.bits};
}

// R_J from its definition, 3/2 int_0^inf dt / ((t + p) sqrt((t + x) (t + y) (t + z))), for arguments for which the
// duplication is not proved. With t = v^2 the integral up to T is computed by Gauss rules, and what is left is R_J of the
// arguments plus T, whose real parts are positive.
class Definition {
public:
    Definition(const WideComplex& x, const WideComplex& y, const WideComplex& z, const WideComplex& p, const Effort& effort)
        : effort_(effort), rule_(wide_gauss_legendre(static_cast<std::size_t>(effort.bits + 20) * 10 / 46 + 1)), all_{x, y, z, p}, pole_(p) {
        for (const WideComplex& a : {x, y, z}) {
            zero_ = zero_ || a.is_zero();
            if (!a.is_zero()) {
                roots_.push_back(a);
            }
        }
        for (const WideComplex& a : roots_) {
            singular_.insert(singular_.end(), {wide_sqrt(-a), -wide_sqrt(-a)});
        }
        singular_.insert(singular_.end(), {wide_sqrt(-p), -wide_sqrt(-p)});
    }

    // A real negative x, y or z stands for the limit from above, and a real negative p for Cauchy's principal value.
    auto integral() -> Result<Approximate> {
        WideReal end;
        for (const WideComplex& a : all_) {
            const WideReal least = a.re.negative() || a.re.is_zero() ? wide_abs(a).scaled(-1) - a.re : WideReal{};
            end = end < least ? least : end;
        }
        const WideReal last = wide_sqrt(end);
        std::vector<WideComplex> points;
        // Singular points on the way, and those so near to it that the steps past them would be short.
        std::vector<WideComplex> blocked;
        std::ranges::copy_if(singular_, std::back_inserter(blocked), [](const WideComplex& c) { return !c.re.negative() && c.im.abs() < c.re.scaled(-3); });
        std::ranges::sort(blocked, [](const WideComplex& a, const WideComplex& b) { return a.re == b.re ? a.im < b.im : a.re < b.re; });
        const auto same = std::ranges::unique(blocked, [](const WideComplex& a, const WideComplex& b) { return (a - b).is_zero(); });
        blocked.erase(same.begin(), same.end());
        for (const WideComplex& c : blocked) {
            // Around it on the other side, and above it when it is on the way; on a triangle that no other one is in or near.
            const WideReal radius = std::ranges::fold_left(singular_, c.re * WideReal::ratio(1, 8), [&](const WideReal& least, const WideComplex& other) {
                return (other - c).is_zero() ? least : std::min(least, wide_abs(other - WideComplex{c.re}).scaled(-2));
            });
            if (!radius.is_zero()) {
                const WideReal aside = c.im.is_zero() || c.im.negative() ? radius : -radius;
                points.insert(points.end(), {WideComplex{c.re - radius}, WideComplex{c.re, aside}, WideComplex{c.re + radius}});
            }
        }
        points.emplace_back(last);
        at_ = WideComplex{};
        // Here each root has its principal value; from here on their product is continued.
        function_ = w(1.0) / (pole_ * std::ranges::fold_left(roots_, w(1.0), [](const WideComplex& u, const WideComplex& a) { return u * wide_sqrt(a); }));
        for (const WideComplex& to : points) {
            if (!integrate(to)) {
                return unproved();
            }
        }
        const WideComplex shift{end};
        const WideComplex rest = rj(all_[0] + shift, all_[1] + shift, all_[2] + shift, pole_ + shift, effort_);
        WideComplex sum = rest + sum_ * w(1.5);
        largest_ = std::max({largest_, rest.exponent(), sum_.exponent()});
        if (pole_.im.is_zero() && pole_.re.negative()) {
            // The limit from above is the principal value - 3/2 i pi / g(-p).
            WideComplex g = w(1.0);
            for (const WideComplex& a : {all_[0], all_[1], all_[2]}) {
                g *= wide_sqrt(a - pole_);
            }
            const WideComplex half = WideComplex{WideReal{}, wide_pi() * WideReal{1.5}} / g;
            sum += half;
            largest_ = std::max(largest_, half.exponent());
        }
        const std::int64_t bits = sum.exponent() - largest_ + effort_.bits - 10;
        return sum.defined() && bits >= 60 ? Result<Approximate>{Approximate{sum, bits}} : unproved();
    }

private:
    // g = 1 / ((v^2 + p) prod sqrt(v^2 + a)), where the integrand is 2 v g, or 2 g when an argument is 0; that one of its two
    // values which is nearer to `before`, the value at a point close by.
    [[nodiscard]] auto continued(const WideComplex& v, const WideComplex& before) const -> WideComplex {
        const int words = effort_.words;
        const WideComplex square = (v * v).truncated(words);
        WideComplex under = w(1.0);
        for (const WideComplex& a : roots_) {
            under = (under * (square + a)).truncated(words);
        }
        const WideComplex g = w(1.0) / ((square + pole_) * wide_sqrt(under, words)).truncated(words);
        const bool opposite = (g.re.truncated(1) * before.re.truncated(1) + g.im.truncated(1) * before.im.truncated(1)).negative();
        return opposite ? -g : g;
    }

    // |log z|, which may be far above or below the range of double.
    static auto logarithmic(const WideComplex& z) -> double {
        const std::int64_t e = z.exponent();
        return std::abs(std::log(std::complex{z.scaled(-e).re.to_double(), z.scaled(-e).im.to_double()}) + static_cast<double>(e) * std::numbers::ln2);
    }
    // The least of distance(c) over the singular points c.
    template <class Distance>
    [[nodiscard]] auto nearest(Distance distance) const {
        return std::ranges::min(singular_ | std::views::transform(distance));
    }

    // The integral from at_ to `to`; false when that takes too many steps, or runs into a singular point.
    auto integrate(const WideComplex& to) -> bool {
        for (; steps_ < 600; ++steps_) {
            const WideComplex rest = to - at_;
            if (rest.is_zero()) {
                return true;
            }
            // Half of the way to the next singular point +-sqrt(-a).
            const WideReal length = wide_abs(rest);
            const WideReal reach = nearest([&](const WideComplex& c) { return wide_abs(c - at_); }).scaled(-1);
            // On the real axis v = at exp(s) takes longer steps between singular points of very different size.
            const bool real = at_.im.is_zero() && to.im.is_zero() && !at_.is_zero();
            const double ratio = real ? std::min(4.0, nearest([&](const WideComplex& c) { return logarithmic(c / at_); }) / 2.0) : 0.0;
            if (reach.is_zero()) {
                return false;
            }
            if (!(reach < length)) {
                step(rest);
                at_ = to;
            } else if (reach * WideReal{2.0} < at_.re * WideReal{std::expm1(ratio)}) {
                const WideReal whole = wide_log(to.re / at_.re);
                const bool last = !(WideReal{ratio} < whole);
                at_ = geometric_step(last ? whole : WideReal{ratio});
                at_ = last ? to : at_;
            } else {
                const WideComplex h = rest * WideComplex{reach / length};
                step(h);
                at_ = at_ + h;
            }
            function_ = continued(at_, function_);
            if (!function_.defined()) {
                return false;
            }
        }
        return false;
    }

    // Adds the integral from at to at + h. The nearest singular points are at least 2 |h| from `at`, so the integrand is
    // analytic in the ellipse around the way with the sum 5 of its half axes, in units of |h| / 2. There it is less than 2^17
    // times as large as on the way: every distance from a singular point is at least a tenth of the one before, with
    // exponents that add up to 5. So a rule with n points has a relative error below 2^19 5^(-2n).
    auto step(const WideComplex& h) -> void {
        const WideComplex half = h.scaled(-1);
        const WideComplex middle = at_ + half;
        sum_ += by_rule([&](const WideReal& node) { return std::pair{(middle + half * WideComplex{node}).truncated(effort_.words), w(1.0)}; }, h.exponent()) * h;
    }
    // The same for s from 0 to h in v = at exp(s), whose singular points are the logarithms. With h <= 4 the integrand, which
    // is between v^-3 and v^2 times a constant away from them, is less than 2^20 times as large in the ellipse as on the way.
    auto geometric_step(const WideReal& h) -> WideComplex {
        const WideReal half = h.scaled(-1);
        sum_ += by_rule(
                    [&](const WideReal& node) {
                        const WideComplex v = WideComplex{(at_.re * wide_exp(half + half * node)).truncated(effort_.words)};
                        return std::pair{v, v};
                    },
                    h.exponent()) *
                WideComplex{h};
        return WideComplex{at_.re * wide_exp(h)};
    }
    // The sum of weight f(v) rate over the nodes x, where place(x) is the pair v, rate.
    template <class Place>
    auto by_rule(Place place, std::int64_t size) -> WideComplex {
        WideComplex sum;
        for (const auto& [node, weight] : std::views::zip(rule_->nodes, rule_->weights)) {
            const auto [v, rate] = place(node);
            function_ = continued(v, function_);
            const WideComplex value = (zero_ ? function_ : function_ * v).truncated(effort_.words) * rate;
            largest_ = std::max(largest_, value.exponent() + size + 1);
            sum += value * WideComplex{weight.truncated(effort_.words)};
        }
        return sum;
    }

    Effort effort_;
    std::shared_ptr<const WideGaussRule> rule_;
    std::array<WideComplex, 4> all_;
    WideComplex pole_;
    std::vector<WideComplex> roots_;
    std::vector<WideComplex> singular_;  // +-sqrt(-a) of all of them
    bool zero_ = false;
    WideComplex at_;
    WideComplex function_;
    WideComplex sum_;
    std::int64_t largest_ = -(std::int64_t{1} << 60);
    int steps_ = 0;
};

// R_J for any arguments: a real negative x, y or z is the limit from above, and a real negative p gives the principal value.
auto rj_value(const WideComplex& x, const WideComplex& y, const WideComplex& z, const WideComplex& p, const Effort& effort) -> Result<Approximate> {
    const auto positive = [](const WideComplex& a) { return !a.re.negative(); };
    if (positive(x) && positive(y) && positive(z)) {
        if (positive(p) && !p.re.is_zero()) {
            return Approximate{rj(x, y, z, p, effort), effort.bits};
        }
        if (x.im.is_zero() && y.im.is_zero() && z.im.is_zero() && p.im.is_zero()) {
            return rj_principal(x.re, y.re, z.re, -p.re, effort);
        }
    }
    if (p.im.is_zero() && p.re.negative() && ((x - p).is_zero() || (y - p).is_zero() || (z - p).is_zero())) {
        return domain();
    }
    return Definition{x, y, z, p, effort}.integral();
}

// first + factor R_J(x, y, z, p) / 3.
auto third_kind(const WideComplex& first, const WideComplex& factor, const std::array<WideComplex, 4>& arguments, const Effort& effort) -> Result<Approximate> {
    const auto& [x, y, z, p] = arguments;
    return rj_value(x, y, z, p, effort).transform([&](const Approximate& j) { return sum_of(std::min(j.bits, effort.bits), {first, factor * j.value * frac(1, 3)}); });
}

// A real result of a computation with real arguments.
auto real_part(const WideComplex& v) -> Result<double> { return v.re.rounded(); }

// The period and the rest of phi = k pi + rest with |Re rest| <= pi / 2.
struct Reduced {
    WideReal k;
    WideComplex sine;
    WideComplex cosine;
};
auto reduced(const WideComplex& phi) -> Reduced {
    const WideReal k = (phi.re / wide_pi()).nearest_integer();
    const WideComplex rest{phi.re - k * wide_pi(), phi.im};
    return {k, wide_sin(rest), wide_cos(rest)};
}

// f(c^2, 1 - m s^2, s, effort) of phi, plus 2 k times the complete integral whole(m, effort).
template <class Incomplete, class Complete>
auto incomplete(Complex phi, Complex m, Incomplete f, Complete whole) -> Result<Complex> {
    if (!all_finite({phi, m})) {
        return domain();
    }
    if (std::abs(phi) > 1e6 || std::abs(phi.imag()) > 300.0) {
        return unproved();
    }
    const Reduced r = reduced(phi);
    const WideComplex delta = w(1.0) - WideComplex{m} * r.sine * r.sine;
    const WideComplex square = r.cosine * r.cosine;
    if (delta.is_zero() || (delta.im.is_zero() && delta.re.negative()) || (square.im.is_zero() && square.re.negative())) {
        return unproved();
    }
    if (!r.k.is_zero() && m.imag() == 0.0 && m.real() >= 1.0) {
        return unproved();
    }
    return settled([&](const Effort& effort) -> Result<Approximate> {
               const Result<Approximate> part = f(square, delta, r.sine, effort);
               if (r.k.is_zero()) {
                   return part;
               }
               return zip_results(part, Result<Approximate>{whole(WideComplex{m}, effort)}).transform([&](const auto& v) {
                   const auto& [rest, period] = v;
                   return sum_of(std::min(rest.bits, period.bits), {rest.value, WideComplex{r.k.scaled(1)} * period.value});
               });
           })
        .and_then([](const WideComplex& v) { return v.rounded(); });
}

auto k_wide(const WideComplex& m, const Effort& effort) -> Approximate { return {rf(w(0.0), w(1.0) - m, w(1.0), effort), effort.bits}; }
auto e_wide(const WideComplex& m, const Effort& effort) -> Approximate {
    const Approximate half = rg(w(0.0), w(1.0) - m, w(1.0), effort);
    return {half.value.scaled(1), half.bits};
}
auto d_wide(const WideComplex& m, const Effort& effort) -> Approximate { return {rd(w(0.0), w(1.0) - m, w(1.0), effort) * frac(1, 3), effort.bits}; }
auto pi_wide(const WideComplex& n, const WideComplex& m, const Effort& effort) -> Result<Approximate> {
    const WideReal one{1.0};
    const WideComplex y = w(1.0) - m;
    if (n.im.is_zero() && m.im.is_zero() && one < n.re && m.re < one) {
        // 19.7.8: the principal value is K - Pi(m / n), whose parts would cancel for large n.
        const WideComplex other = m / n;
        return Approximate{-(other * rj(w(0.0), y, w(1.0), w(1.0) - other, effort) * frac(1, 3)), effort.bits};
    }
    const WideComplex p = w(1.0) - n;
    if (wide_abs(n) > WideReal{2.0} * std::max(one, wide_abs(m))) {
        // 19.7.9, where the parts above would cancel. The roots continue the values for n -> -inf.
        const WideComplex other = m / n;
        const WideComplex q = w(1.0) - other;
        return third_kind(WideComplex{wide_pi().scaled(-1)} / (wide_sqrt(p) * wide_sqrt(q)), -other, {w(0.0), y, w(1.0), q}, effort);
    }
    return third_kind(k_wide(m, effort).value, n, {w(0.0), y, w(1.0), p}, effort);
}

}  // namespace

auto wide_carlson_rf(const WideComplex& x, const WideComplex& y, const WideComplex& z) -> WideComplex { return rf(x, y, z); }

// --- Symmetric integrals -------------------------------------------------------

auto complex_carlson_rf(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z) || zeros({x, y, z}) > 1) {
        return domain();
    }
    return rf(x, y, z).rounded();
}

auto complex_carlson_rc(Complex x, Complex y) -> Result<Complex> {
    if (!all_finite({x, y}) || on_cut(x) || y == Complex{}) {
        return domain();
    }
    if (on_cut(y)) {
        if (x.imag() != 0.0) {
            return domain();
        }
        const WideComplex d = WideComplex{x} - WideComplex{y};
        return (wide_sqrt(WideComplex{x} / d) * rc(d, -WideComplex{y})).rounded();
    }
    return rc(x, y).rounded();
}

auto complex_carlson_rd(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z) || z == Complex{} || zeros({x, y}) > 1) {
        return domain();
    }
    return rd(x, y, z).rounded();
}

auto complex_carlson_rj(Complex x, Complex y, Complex z, Complex p) -> Result<Complex> {
    if (!all_finite({x, y, z, p}) || on_cut(x) || on_cut(y) || on_cut(z) || p == Complex{} || zeros({x, y, z}) > 1) {
        return domain();
    }
    return settled([&](const Effort& effort) { return rj_value(WideComplex{x}, WideComplex{y}, WideComplex{z}, WideComplex{p}, effort); })
        .and_then([](const WideComplex& v) { return v.rounded(); });
}

auto complex_carlson_rg(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z)) {
        return domain();
    }
    return settled([&](const Effort& effort) { return rg(x, y, z, effort); }).and_then([](const WideComplex& v) { return v.rounded(); });
}

auto carlson_rg(double x, double y, double z) -> Result<double> {
    return complex_carlson_rg(x, y, z).transform([](Complex v) { return v.real(); });
}

auto carlson_r(double a, std::span<const double> b, std::span<const double> z) -> Result<double> {
    const auto finite_real = [](double v) { return std::isfinite(v); };
    if (!std::isfinite(a) || b.empty() || b.size() != z.size() || !std::ranges::all_of(b, finite_real) ||
        !std::ranges::all_of(z, [](double v) { return std::isfinite(v) && v > 0.0; })) {
        return domain();
    }
    const double rest = std::ranges::fold_left(b, -a, std::plus{});
    if (!(a > 0.0) || !(rest > 0.0)) {
        return domain();
    }
    if (a < 0.01 || rest < 0.01 || std::ranges::fold_left(b, 0.0, [](double s, double v) { return s + std::abs(v); }) > 200.0 ||
        std::ranges::any_of(z, [](double v) { return v < 1e-100 || v > 1e100; })) {
        return unproved();
    }
    // 19.16.9 with t = exp(u): the trapezoidal rule for exp(rest u) prod (exp(u) + z_j)^-b_j over the
    // line converges geometrically, the poles being at distance pi from it.
    const auto [low, high] = std::ranges::minmax(z);
    const auto logarithm = [&](double u) {
        const double t = std::exp(u);
        double sum = rest * u;
        for (const auto [bj, zj] : std::views::zip(b, z)) {
            sum -= bj * (u > 0.0 ? u + std::log1p(zj / t) : std::log(t + zj));
        }
        return sum;
    };
    const double start = std::log(low);
    const double end = std::log(high);
    double peak = -std::numeric_limits<double>::infinity();
    constexpr double kStep = 0.03125;
    for (double u = start - 40.0; u <= end + 40.0; u += kStep) {
        peak = std::max(peak, logarithm(u));
    }
    const double below = start - 45.0 / rest;
    const double above = end + 45.0 / a;
    const auto steps = static_cast<std::int64_t>((above - below) / kStep) + 1;
    double sum = 0.0;
    double carry = 0.0;
    for (std::int64_t i = 0; i <= steps; ++i) {
        const double term = std::exp(logarithm(below + static_cast<double>(i) * kStep) - peak) - carry;
        const double next = sum + term;
        carry = (next - sum) - term;
        sum = next;
    }
    const WideReal scale = wide_exp(WideReal{peak}) * WideReal{sum * kStep};
    const WideReal over_beta = (wide_reciprocal_gamma(a) * wide_reciprocal_gamma(rest) * wide_gamma(WideReal{a} + WideReal{rest})).re;
    return (scale * over_beta).rounded();
}

// --- Legendre's integrals --------------------------------------------------------

auto elliptic_d(double m) -> Result<double> {
    if (!std::isfinite(m) || m >= 1.0) {
        return domain();
    }
    return real_part(rd(w(0.0), w(1.0) - w(m), w(1.0)) * frac(1, 3));
}

auto elliptic_d_inc(double phi, double m) -> Result<double> {
    if (!std::isfinite(phi) || !std::isfinite(m)) {
        return domain();
    }
    if (std::abs(phi) > 1e15) {
        return unproved();
    }
    const Reduced r = reduced(w(phi));
    const WideComplex delta = w(1.0) - w(m) * r.sine * r.sine;
    if (m >= 1.0 && (!r.k.is_zero() || delta.is_zero() || delta.re.negative())) {
        return domain();
    }
    const WideComplex part = r.sine * r.sine * r.sine * rd(r.cosine * r.cosine, delta, w(1.0));
    const WideComplex whole = r.k.is_zero() ? WideComplex{} : WideComplex{r.k.scaled(1)} * rd(w(0.0), w(1.0) - w(m), w(1.0));
    return real_part((part + whole) * frac(1, 3));
}

auto complex_elliptic_k(Complex m) -> Result<Complex> {
    if (!finite(m) || m == Complex{1.0}) {
        return domain();
    }
    return k_wide(m, kUsual).value.rounded();
}

auto complex_elliptic_e(Complex m) -> Result<Complex> {
    if (!finite(m)) {
        return domain();
    }
    return settled([&](const Effort& effort) { return e_wide(m, effort); }).and_then([](const WideComplex& v) { return v.rounded(); });
}

auto complex_elliptic_pi(Complex n, Complex m) -> Result<Complex> {
    if (!all_finite({n, m}) || m == Complex{1.0} || n == Complex{1.0}) {
        return domain();
    }
    return settled([&](const Effort& effort) { return pi_wide(WideComplex{n}, WideComplex{m}, effort); }).and_then([](const WideComplex& v) { return v.rounded(); });
}

auto complex_elliptic_pi_inc(Complex phi, Complex n, Complex m) -> Result<Complex> {
    if (!all_finite({phi, n, m})) {
        return domain();
    }
    const Reduced r = reduced(WideComplex{phi});
    const WideComplex p = w(1.0) - WideComplex{n} * r.sine * r.sine;
    if (std::abs(phi.imag()) < 300.0 && p.is_zero()) {
        return domain();
    }
    const bool real = phi.imag() == 0.0 && n.imag() == 0.0 && m.imag() == 0.0;
    if (p.im.is_zero() && p.re.negative() && !real) {
        return unproved();
    }
    if (!r.k.is_zero() && n == Complex{1.0}) {
        return domain();
    }
    return incomplete(phi, m,
                      [&](const WideComplex& c, const WideComplex& d, const WideComplex& s, const Effort& effort) {
                          return third_kind(s * rf(c, d, w(1.0), effort), WideComplex{n} * s * s * s, {c, d, w(1.0), p}, effort);
                      },
                      [&](const WideComplex& wide_m, const Effort& effort) { return pi_wide(WideComplex{n}, wide_m, effort); });
}

auto complex_elliptic_d(Complex m) -> Result<Complex> {
    if (!finite(m) || m == Complex{1.0}) {
        return domain();
    }
    return d_wide(m, kUsual).value.rounded();
}

auto complex_elliptic_d_inc(Complex phi, Complex m) -> Result<Complex> {
    return incomplete(phi, m,
                      [](const WideComplex& c, const WideComplex& d, const WideComplex& s, const Effort& effort) {
                          return Approximate{s * s * s * rd(c, d, w(1.0), effort) * frac(1, 3), effort.bits};
                      },
                      d_wide);
}

auto complex_elliptic_f(Complex phi, Complex m) -> Result<Complex> {
    return incomplete(phi, m, [](const WideComplex& c, const WideComplex& d, const WideComplex& s, const Effort& effort) { return Approximate{s * rf(c, d, w(1.0), effort), effort.bits}; }, k_wide);
}

auto complex_elliptic_e_inc(Complex phi, Complex m) -> Result<Complex> {
    const WideComplex mw{m};
    return incomplete(
        phi, m,
        [&](const WideComplex& c, const WideComplex& d, const WideComplex& s, const Effort& effort) {
            return sum_of(effort.bits, {s * rf(c, d, w(1.0), effort), -mw * s * s * s * rd(c, d, w(1.0), effort) * frac(1, 3)});
        },
        e_wide);
}

// --- Bulirsch's integrals ----------------------------------------------------------

namespace {

auto valid(std::initializer_list<double> values, double kc) -> bool {
    return kc != 0.0 && std::ranges::all_of(values, [](double v) { return std::isfinite(v); }) && std::isfinite(kc);
}
// R_J of real arguments, the principal value for p < 0.
auto rj_real(const WideReal& x, const WideReal& y, const WideReal& z, const WideReal& p, const Effort& effort) -> Approximate {
    return p.negative() ? rj_principal(x, y, z, -p, effort) : Approximate{rj(x, y, z, p, effort), effort.bits};
}
// r = 1 / x^2, r + kc^2, r + 1: with them el1 = sign(x) R_F.
struct Arguments {
    WideReal r, y, z;
    Arguments(double x, double kc)
        : r(WideReal{1.0} / (WideReal{x} * WideReal{x})), y(r + WideReal{kc} * WideReal{kc}), z(r + WideReal{1.0}) {}
};
auto signed_by(double x, const WideComplex& v) -> Result<double> { return real_part(x < 0.0 ? -v : v); }
// first(effort) + factor second(effort) / 3.
template <class First, class Second>
auto two_kinds(First first, const WideComplex& factor, Second second) -> Result<WideComplex> {
    return settled([&](const Effort& effort) {
        const Approximate other = second(effort);
        return sum_of(std::min(other.bits, effort.bits), {first(effort), factor * other.value * frac(1, 3)});
    });
}

}  // namespace

auto bulirsch_cel(double kc, double p, double a, double b) -> Result<double> {
    if (!valid({p, a, b}, kc) || p == 0.0) {
        return domain();
    }
    const WideReal y = WideReal{kc} * WideReal{kc};
    if (std::abs(kc) == 1.0) {
        // An elementary integral. For p < 0 it can be 0, which no sum of approximate parts can show.
        const WideReal root = wide_sqrt(WideReal{std::abs(p)});
        const WideReal quarter = wide_pi().scaled(-1);
        return (p < 0.0 ? quarter * (WideReal{a} - WideReal{b}) / (WideReal{1.0} - WideReal{p}) : quarter * (WideReal{a} * root + WideReal{b}) / (root * (WideReal{1.0} + root))).rounded();
    }
    const WideComplex weight{WideReal{b} - WideReal{p} * WideReal{a}};
    return two_kinds([&](const Effort& effort) { return w(a) * rf(w(0.0), y, w(1.0), effort); }, weight, [&](const Effort& effort) { return rj_real(0.0, y, 1.0, p, effort); })
        .and_then(real_part);
}

auto bulirsch_el1(double x, double kc) -> Result<double> {
    if (!valid({x}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    return signed_by(x, rf(g.r, g.y, g.z));
}

auto bulirsch_el2(double x, double kc, double a, double b) -> Result<double> {
    if (!valid({x, a, b}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    const WideComplex weight{WideReal{b} - WideReal{a}};
    return two_kinds([&](const Effort& effort) { return w(a) * rf(g.r, g.y, g.z, effort); }, weight, [&](const Effort& effort) { return Approximate{rd(g.r, g.y, g.z, effort), effort.bits}; })
        .and_then([&](const WideComplex& v) { return signed_by(x, v); });
}

auto bulirsch_el3(double x, double kc, double p) -> Result<double> {
    if (!valid({x, p}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    const WideReal q = g.r + WideReal{p};
    // q = 0 is the pole at the end of the interval. In exact arithmetic it is p x^2 = -1.
    const WideReal pole = WideReal{1.0} + WideReal{p} * WideReal{x} * WideReal{x};
    if (pole.is_zero()) {
        return domain();
    }
    if (std::abs(kc) == 1.0) {
        // arctan(sqrt(p) x) / sqrt(p), artanh(..) for p < 0, and after the pole arcoth(..).
        return real_part(pole.negative() ? -rc(w(1.0), WideComplex{WideReal{1.0} + WideReal{1.0} / (pole - WideReal{1.0})}) / (w(p) * w(x)) : w(x) * rc(w(1.0), WideComplex{pole}));
    }
    const WideComplex weight{WideReal{1.0} - WideReal{p}};
    return two_kinds([&](const Effort& effort) { return rf(g.r, g.y, g.z, effort); }, weight, [&](const Effort& effort) { return rj_real(g.r, g.y, g.z, q, effort); })
        .and_then([&](const WideComplex& v) { return signed_by(x, v); });
}

}  // namespace nimblecas
