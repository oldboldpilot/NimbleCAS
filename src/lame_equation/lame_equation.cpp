// Implementation of nimblecas.lame_equation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.lame_equation;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

auto wide(double v) -> WideReal { return WideReal{v}; }

}  // namespace

// sn(z) + i cn(z) by the descending Landen transformation (22.20(ii)).
auto wide_jacobi_phase(const WideReal& z, const WideReal& k2) -> WideComplex {
    std::vector<WideReal> ratios;
    WideReal a{1.0};
    WideReal g = wide_sqrt(wide(1.0) - k2);
    for (int i = 0; i < 40 && (a - g).exponent() > -500; ++i) {
        const WideReal mean = (a + g).scaled(-1);
        ratios.push_back((a - g).scaled(-1) / mean);
        g = wide_sqrt(a * g);
        a = mean;
    }
    WideReal phi = (a * z).scaled(static_cast<std::int64_t>(ratios.size()));
    for (const WideReal& ratio : ratios | std::views::reverse) {
        const WideReal s = ratio * wide_sincos(phi).sin;
        phi = (phi + wide_atan2(s, wide_sqrt(wide(1.0) - s * s))).scaled(-1);
    }
    const auto [sine, cosine] = wide_sincos(phi);
    return {sine, cosine};
}

namespace {

// sn^2 and its derivative at x + i y, from the functions of x for k and those of y for k' (22.6(iv), 22.8).
struct Square {
    WideComplex value;
    WideComplex derivative;
};
auto sn_squared(const WideReal& x, const WideReal& y, const WideReal& k2) -> Square {
    const WideReal one{1.0};
    const WideComplex a = wide_jacobi_phase(x, k2);
    const WideComplex b = wide_jacobi_phase(y, one - k2);
    const WideReal& s = a.re;
    const WideReal& c = a.im;
    const WideReal& s1 = b.re;
    const WideReal& c1 = b.im;
    const WideReal d = wide_sqrt(one - k2 * s * s);
    const WideReal d1 = wide_sqrt(one - (one - k2) * s1 * s1);
    const WideComplex under{c1 * c1 + k2 * s * s * s1 * s1};
    const WideComplex sn = WideComplex{s * d1, c * d * s1 * c1} / under;
    const WideComplex cn = WideComplex{c * c1, -(s * d * s1 * d1)} / under;
    const WideComplex dn = WideComplex{d * c1 * d1, -(k2 * s * c * s1)} / under;
    return {sn * sn, (sn * cn * dn).scaled(1)};
}

struct End {
    WideComplex value;
    WideComplex slope;
};
constexpr std::int64_t kDepth = 230;  // bits of one step: a double, and what the steps may lose

// The two solutions with (w, h w') = (1, 0) and (0, 1) at the start, at the distance h, by the Taylor series of
// S = sn^2 from S'' = 2 - 4 (1 + k^2) S + 6 k^2 S^2 and of w from w'' = (kappa S - energy) w.
auto transferred(const Square& at, const WideReal& k2, const WideReal& kappa, const WideReal& energy, const WideComplex& h) -> std::optional<std::array<End, 2>> {
    constexpr int kMostTerms = 700;
    const WideComplex h2 = h * h;
    const WideComplex linear = h2 * WideComplex{(wide(1.0) + k2).scaled(2)};
    const WideComplex quadratic = h2 * WideComplex{k2 * wide(6.0)};
    const WideComplex coupling = h2 * WideComplex{kappa};
    const WideComplex constant = h2 * WideComplex{energy};
    std::vector<WideComplex> square{at.value, at.derivative * h};
    std::array<std::vector<WideComplex>, 2> w{{{WideComplex{1.0}, WideComplex{}}, {WideComplex{}, WideComplex{1.0}}}};
    std::array<End, 2> out{{{WideComplex{1.0}, WideComplex{}}, {WideComplex{1.0}, WideComplex{1.0}}}};
    const auto convolution = [](const std::vector<WideComplex>& a, const std::vector<WideComplex>& b, int n) {
        WideComplex sum;
        for (const auto& [x, y] : std::views::zip(a | std::views::take(n + 1), b | std::views::take(n + 1) | std::views::reverse)) {
            sum += x * y;
        }
        return sum;
    };
    std::int64_t largest = 1;
    int small = 0;
    for (int n = 0; n < kMostTerms; ++n) {
        const WideReal under = wide(1.0) / wide((n + 1.0) * (n + 2.0));
        bool tiny = true;
        for (auto&& [v, end] : std::views::zip(w, out)) {
            const WideComplex next = (coupling * convolution(square, v, n) - constant * *std::prev(v.end(), 2)) * WideComplex{under};
            if (!next.defined()) {
                return std::nullopt;
            }
            v.push_back(next);
            end.value += next;
            const WideComplex slope = next * WideComplex{n + 2.0};
            end.slope += slope;
            largest = std::max(largest, slope.is_zero() ? largest : slope.exponent());
            tiny = tiny && (slope.is_zero() || slope.exponent() < largest - kDepth);
        }
        small = tiny ? small + 1 : 0;
        if (small > 5) {
            return out;
        }
        const WideComplex drive = n == 0 ? h2.scaled(1) : WideComplex{};
        square.push_back((drive - linear * *std::prev(square.end(), 2) + quadratic * convolution(square, square, n)) * WideComplex{under});
    }
    return std::nullopt;
}

// pi / (2 agm(1, k')).
auto quarter(const WideReal& complement) -> WideReal {
    WideReal a{1.0};
    WideReal g = wide_sqrt(complement);
    for (int i = 0; i < 40 && (a - g).exponent() > -500; ++i) {
        const WideReal mean = (a + g).scaled(-1);
        g = wide_sqrt(a * g);
        a = mean;
    }
    return wide_pi().scaled(-1) / a;
}

// The distance from the nearest pole of sn^2.
auto clearance(const QuarterPeriods& p, const WideComplex& z) -> WideReal {
    const auto rest = [](const WideReal& v, const WideReal& period) { return v - (v / period).nearest_integer() * period; };
    return wide_abs({rest(z.re, p.real.scaled(1)), rest(z.im - p.imaginary, p.imaginary.scaled(1))});
}

}  // namespace

auto wide_quarter_periods(const WideReal& k2) -> QuarterPeriods { return {quarter(wide(1.0) - k2), quarter(k2)}; }

auto lame_continued(const LameEquation& equation, const WideComplex& from, const LameJet& start, const WideComplex& to, int most) -> Result<LameJet> {
    const bool inside = equation.k2 > WideReal{} && equation.k2 < wide(1.0);
    if (!inside || !from.defined() || !to.defined() || !equation.h.defined() || !equation.kappa.defined()) {
        return make_error<LameJet>(MathError::domain_error);
    }
    const QuarterPeriods periods = wide_quarter_periods(equation.k2);
    if (clearance(periods, from).exponent() < -480 || clearance(periods, to).exponent() < -480) {
        return make_error<LameJet>(MathError::domain_error);
    }
    // A step is short enough for the exponential growth of w.
    const double rate = std::sqrt(std::abs(equation.h.to_double()) + std::abs(equation.kappa.to_double())) + 1.0;
    const WideReal longest = wide(40.0 / rate);
    LameJet now = start;
    WideComplex at = from;
    for (int step = 0; step < most; ++step) {
        const WideComplex rest = to - at;
        if (rest.is_zero()) {
            return now;
        }
        const WideReal third = clearance(periods, at) * WideReal::ratio(1, 3);
        const WideReal reach = third < longest ? third : longest;
        const WideReal length = wide_abs(rest);
        const bool last = !(reach < length);
        const WideComplex h = last ? rest : rest * WideComplex{reach / length};
        const auto ends = transferred(sn_squared(at.re, at.im, equation.k2), equation.k2, equation.kappa, equation.h, h);
        if (!ends) {
            break;
        }
        const auto entry = [](const WideComplex& v) { return WideBall{v, std::max<std::int64_t>(v.exponent(), 0) - kDepth + 14}; };
        const auto& [first, second] = *ends;
        const WideBall scaled = now.derivative * WideBall{h};
        now = {now.value * entry(first.value) + scaled * entry(second.value), (now.value * entry(first.slope) + scaled * entry(second.slope)) / WideBall{h}};
        at = last ? to : at + h;
    }
    return at == to ? Result<LameJet>{now} : make_error<LameJet>(MathError::not_implemented);
}

auto lame_along(const LameEquation& equation, const LameJet& start, std::initializer_list<WideComplex> points, int most) -> Result<LameJet> {
    Result<LameJet> now{start};
    std::optional<WideComplex> from;
    for (const WideComplex& p : points) {
        if (from) {
            now = std::move(now).and_then([&](const LameJet& v) { return lame_continued(equation, *from, v, p, most); });
        }
        from = p;
    }
    return now;
}

auto lame_middle(const QuarterPeriods& periods, const WideReal& x) -> WideReal {
    const WideReal twice = periods.real.scaled(1);
    const WideReal column = (x / twice).nearest_integer() * twice;
    return x < column ? column - periods.real : column + periods.real;
}

}  // namespace nimblecas
