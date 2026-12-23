// Implementation of nimblecas.wide_linear_ode.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wide_linear_ode;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

// The coefficients of the polynomial in powers of (z - at), times `unit` to the power.
auto shifted(std::vector<WideComplex> c, const WideComplex& at, const WideComplex& unit) -> std::vector<WideComplex> {
    for (std::size_t first = 0; first + 1 < c.size(); ++first) {
        WideComplex carry;
        for (WideComplex& v : c | std::views::drop(first) | std::views::reverse) {
            v += carry * at;
            carry = v;
        }
    }
    WideComplex power{1.0};
    for (WideComplex& v : c) {
        v *= power;
        power *= unit;
    }
    return c;
}

struct Matrix {
    // w and h w' at the end of the step, for (w, h w') = (1, 0) and (0, 1) at its start.
    WideComplex value_first;
    WideComplex slope_first;
    WideComplex value_second;
    WideComplex slope_second;
};

struct End {
    WideComplex value;
    WideComplex slope;
};

// With z = at + h t the equation is P w_tt + h Q w_t + h^2 R w = 0, and c_n are the coefficients of w in t.
auto taylor(const std::vector<WideComplex>& p, const std::vector<WideComplex>& q, const std::vector<WideComplex>& r, WideComplex c0, WideComplex c1) -> End {
    constexpr int kMostTerms = 2000;
    // The newest coefficient first.
    std::vector<WideComplex> c{c1, c0};
    End sum{c0 + c1, c1};
    std::int64_t largest = std::max(c0.exponent(), c1.exponent());
    const WideComplex lead = WideComplex{1.0} / p.front();
    int small = 0;
    const std::size_t keep = std::max({p.size(), q.size(), r.size()}) + 2;
    for (int n = 0; n < kMostTerms && small < 6; ++n) {
        // The coefficient of t^n: sum_j p_j (n-j+2)(n-j+1) c_(n-j+2) + q_j (n-j+1) c_(n-j+1) + r_j c_(n-j) = 0.
        WideComplex rest;
        for (const auto& [j, v] : p | std::views::enumerate | std::views::drop(1)) {
            const double k = static_cast<double>(n - j);
            if (k + 2.0 >= 0.0 && static_cast<std::size_t>(j) <= c.size()) {
                rest += v * *(c.begin() + j - 1) * WideComplex{(k + 2.0) * (k + 1.0)};
            }
        }
        for (const auto& [j, v] : q | std::views::enumerate) {
            const double k = static_cast<double>(n - j);
            if (k + 1.0 >= 0.0) {
                rest += v * *(c.begin() + j) * WideComplex{k + 1.0};
            }
        }
        for (const auto& [j, v] : r | std::views::enumerate) {
            if (n >= j) {
                rest += v * *(c.begin() + j + 1);
            }
        }
        const WideComplex next = -rest * lead / WideComplex{(n + 2.0) * (n + 1.0)};
        c.insert(c.begin(), next);
        if (c.size() > keep) {
            c.pop_back();
        }
        const WideComplex slope = next * WideComplex{n + 2.0};
        sum.value += next;
        sum.slope += slope;
        largest = std::max(largest, slope.exponent());
        small = slope.exponent() < largest - 520 ? small + 1 : 0;
    }
    return small < 6 ? End{WideComplex{WideReal::ratio(1, 0)}, {}} : sum;
}

// log2 of a bound for |a| x + |b| y, where the arguments are log2 of the factors.
auto log_sum(double a, double b) -> double { return std::max(a, b) + std::log2(1.0 + std::exp2(-std::abs(a - b))); }

}  // namespace

auto ode_continued(const WideLinearOde& ode, const WideComplex& from, const BallJet& start, const WideComplex& to, double longest) -> Result<BallJet> {
    const auto defined = [](const std::vector<WideComplex>& v) { return std::ranges::all_of(v, [](const WideComplex& x) { return x.defined(); }); };
    if (const auto failure = start.value.failure() ? start.value.failure() : start.derivative.failure()) {
        return make_error<BallJet>(*failure);
    }
    if (ode.p.empty() || !defined(ode.p) || !defined(ode.q) || !defined(ode.r) || !defined(ode.singular) || !from.defined() || !to.defined() || !(longest > 0.0) || !start.value.value().defined() || !start.derivative.value().defined()) {
        return make_error<BallJet>(MathError::domain_error);
    }
    constexpr int kMostSteps = 250;
    // Each step to a singular point on the line would be shorter than the last, without an end.
    const WideComplex whole = to - from;
    const bool blocked = !whole.is_zero() && std::ranges::any_of(ode.singular, [&](const WideComplex& s) {
        const WideComplex ratio = (s - from) / whole;
        return !ratio.re.negative() && !(WideReal{1.0} < ratio.re) && (ratio.im.is_zero() || ratio.im.exponent() < ratio.re.exponent() - 480);
    });
    if (blocked || std::ranges::contains(ode.singular, from) || std::ranges::contains(ode.singular, to)) {
        return make_error<BallJet>(MathError::domain_error);
    }
    WideComplex at = from;
    WideComplex value = start.value.value();
    WideComplex slope = start.derivative.value();
    // log2 of the errors.
    double value_error = static_cast<double>(std::max(start.value.error(), value.exponent() - 505));
    double slope_error = static_cast<double>(std::max(start.derivative.error(), slope.exponent() - 505));
    for (int k = 0; k < kMostSteps; ++k) {
        const WideComplex rest = to - at;
        if (rest.is_zero()) {
            const auto bound = [](double e) { return static_cast<std::int64_t>(std::ceil(e)) + 2; };
            return BallJet{WideBall{value, bound(value_error)}, WideBall{slope, bound(slope_error)}};
        }
        // A third of the way to the next singular point.
        const WideReal reach = std::ranges::fold_left(ode.singular, WideReal{longest}, [&](const WideReal& m, const WideComplex& s) {
            const WideReal d = wide_abs(s - at) * WideReal::ratio(1, 3);
            return d < m ? d : m;
        });
        if (reach.is_zero()) {
            break;
        }
        const WideReal length = wide_abs(rest);
        const bool last = !(reach < length);
        const WideComplex h = last ? rest : rest * WideComplex{reach / length};
        const auto p = shifted(ode.p, at, h);
        auto q = shifted(ode.q, at, h);
        auto r = shifted(ode.r, at, h);
        std::ranges::for_each(q, [&](WideComplex& v) { v *= h; });
        std::ranges::for_each(r, [&](WideComplex& v) { v *= h * h; });
        const End first = taylor(p, q, r, WideComplex{1.0}, WideComplex{});
        const End second = taylor(p, q, r, WideComplex{}, WideComplex{1.0});
        const WideComplex scaled = slope * h;
        const WideComplex next = value * first.value + scaled * second.value;
        const WideComplex turn = (value * first.slope + scaled * second.slope) / h;
        if (!next.defined() || !turn.defined()) {
            return make_error<BallJet>(MathError::not_implemented);
        }
        // The errors of the start of the step, transferred, and the rounding of its terms.
        const auto log = [](const WideComplex& v) { return static_cast<double>(v.exponent()) + 0.5; };
        const double width = log(h);
        const double from_value = std::max(value_error, log(value) - 490.0);
        const double from_slope = std::max(slope_error, log(slope) - 490.0);
        value_error = log_sum(log(first.value) + from_value, log(second.value) + width + from_slope);
        slope_error = log_sum(log(first.slope) - width + from_value, log(second.slope) + from_slope);
        value = next;
        slope = turn;
        at = last ? to : at + h;
    }
    return make_error<BallJet>(MathError::not_implemented);
}

}  // namespace nimblecas
