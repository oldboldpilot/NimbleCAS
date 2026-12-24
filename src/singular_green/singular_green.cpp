// NimbleCAS Green functions with singular ends.
// @author Olumuyiwa Oluwasanmi

module nimblecas.singular_green;

import std;
import nimblecas.core;
import nimblecas.bessel_complex_order;
import nimblecas.hypergeometric_functions;
import nimblecas.legendre_general;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.widefloat;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto finite(Z z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto wide(double x) -> WideComplex { return WideComplex{WideReal{x}}; }
auto ball(const WideComplex& z) -> WideBall { return WideBall{z}; }
auto ball(double x) -> WideBall { return ball(wide(x)); }

auto is_nothing(const WideBall& b) -> bool { return b.exponent() == WideReal{}.exponent(); }

// Ai and Bi for x > 0 by the functions of the order 1/3 (DLMF 9.6.2, 9.6.4).
struct AiryPair {
    WideBall ai;
    WideBall bi;
};
auto airy_pair(double x) -> AiryPair {
    const WideReal third = WideReal::ratio(1, 3);
    const WideReal root = wide_sqrt(WideReal{x});
    const WideComplex zeta{WideReal::ratio(2, 3) * WideReal{x} * root};
    const WideBall factor = ball(WideComplex{wide_sqrt(WideReal{x} * third)});
    return {.ai = factor * ball_bessel_k(WideComplex{third}, zeta) / ball_pi(), .bi = factor * (ball_bessel_i(WideComplex{third}, zeta) + ball_bessel_i(WideComplex{-third}, zeta))};
}

// U(a, z), DLMF 12.7.14 for z >= 0 and 12.2.6 to 12.4.1 for z < 0, where all terms have one sign for real a > -1/2.
auto cylinder_u(const WideComplex& a, double z) -> WideBall {
    const WideReal half = WideReal::ratio(1, 2);
    const WideComplex quarter{WideReal::ratio(1, 4)};
    const WideComplex b = a * WideComplex{half};
    const WideComplex argument{WideReal{z} * WideReal{z} * half};
    const WideBall decay = ball_exp(-(argument * WideComplex{half}));
    const WideComplex two = wide(2.0);
    if (z >= 0.0) {
        return ball_pow(two, -(b + quarter)) * decay * ball_tricomi_u(b + quarter, WideComplex{half}, argument);
    }
    const WideComplex three_quarters{WideReal::ratio(3, 4)};
    const WideBall even = ball_pi() * ball_pow(two, -(b + quarter)) * ball_reciprocal_gamma(b + three_quarters) * ball_olver_m(b + quarter, WideComplex{half}, argument);
    const WideBall odd = ball_pi() * ball_pow(two, quarter - b) * ball_reciprocal_gamma(b + quarter) * ball_olver_m(b + three_quarters, WideComplex{WideReal::ratio(3, 2)}, argument) * ball(WideComplex{WideReal{z} * half});
    return decay * (even - odd);
}

// Two solutions with r^(n-1) (P Q' - P' Q) = -1, P bounded at 0 and Q for infinity, and their slopes.
struct Radial {
    WideBall p;
    WideBall q;
    WideBall p_slope;
    WideBall q_slope;
};
auto solutions(const RadialProblem& problem, double r) -> Radial {
    const WideComplex at = wide(r);
    const WideComplex l = wide(problem.angular);
    const WideComplex n = wide(problem.dimension);
    const WideComplex one = wide(1.0);
    const WideComplex two = wide(2.0);
    if (problem.sigma == 0.0) {
        const WideBall p = ball_pow(at, l);
        const WideBall p_slope = problem.angular == 0.0 ? ball(0.0) : ball(l) * ball_pow(at, l - one);
        if (problem.angular == 0.0 && problem.dimension == 2) {
            return {.p = p, .q = -ball_log(at), .p_slope = p_slope, .q_slope = -(ball(one) / ball(at))};
        }
        const WideComplex power = two - l - n;
        return {.p = p, .q = ball_pow(at, power) / ball(-power + l), .p_slope = p_slope, .q_slope = ball(power) * ball_pow(at, power - one) / ball(-power + l)};
    }
    // Above the cut of the root the decaying function has to be the outgoing one.
    WideComplex kappa = wide_sqrt(WideComplex{WideReal{problem.sigma.real()}, WideReal{problem.sigma.imag()}});
    if (problem.sigma.imag() == 0.0 && problem.sigma.real() < 0.0) {
        kappa = kappa.conj();
    }
    const WideComplex shift = n * WideComplex{WideReal::ratio(1, 2)} - one;
    const WideComplex nu = l + shift;
    const WideComplex z = kappa * at;
    const WideBall factor = ball_pow(at, -shift);
    const WideBall i = ball_bessel_i(nu, z);
    const WideBall k = ball_bessel_k(nu, z);
    const WideBall slope = ball(l) / ball(at);
    return {.p = factor * i, .q = factor * k, .p_slope = factor * (ball(kappa) * ball_bessel_i(nu + one, z) + slope * i), .q_slope = factor * (slope * k - ball(kappa) * ball_bessel_k(nu + one, z))};
}

auto check(const RadialProblem& p, double r, double s, int derivative) -> Result<void> {
    const auto good_end = [](const RadialEnd& e) { return std::isfinite(e.value) && std::isfinite(e.slope) && (e.value != 0.0 || e.slope != 0.0); };
    return require(p.dimension >= 1 && p.dimension <= 100 && p.angular >= 0.0 && std::isfinite(p.angular) && finite(p.sigma) && p.inner >= 0.0 && p.inner < p.outer && r >= p.inner && s >= p.inner && r <= p.outer && s <= p.outer &&
                   r > 0.0 && s > 0.0 && std::isfinite(r) && std::isfinite(s) && good_end(p.at_inner) && good_end(p.at_outer) && (derivative == 0 || derivative == 1));
}

// free = P(low) Q(high). With a = B[P] / B[Q] at the inner end and c = B[Q] / B[P] at the outer end the Green function is
// (P(low) - a Q(low)) (Q(high) - c P(high)) / (1 - a c), and the rest after the free one is written without a difference.
struct Parts {
    WideBall free;
    WideBall reflected;
};
auto parts(const RadialProblem& problem, double r, double s, int derivative) -> Parts {
    const Radial at_r = solutions(problem, r);
    const Radial at_s = solutions(problem, s);
    const WideBall& ps = derivative == 0 ? at_s.p : at_s.p_slope;
    const WideBall& qs = derivative == 0 ? at_s.q : at_s.q_slope;
    const auto ratio = [&](double end, const RadialEnd& e, bool inner) {
        const Radial u = solutions(problem, end);
        const WideBall p = ball(e.value) * u.p + ball(e.slope) * u.p_slope;
        const WideBall q = ball(e.value) * u.q + ball(e.slope) * u.q_slope;
        const WideBall& below = inner ? q : p;
        return is_nothing(below) ? WideBall{MathError::domain_error} : (inner ? p : q) / below;
    };
    const WideBall zero = ball(0.0);
    const WideBall a = problem.inner > 0.0 ? ratio(problem.inner, problem.at_inner, true) : zero;
    const WideBall c = std::isfinite(problem.outer) ? ratio(problem.outer, problem.at_outer, false) : zero;
    const WideBall whole = r < s ? at_r.p * qs : ps * at_r.q;
    const WideBall crossed = r < s ? at_r.q * ps : qs * at_r.p;
    if (problem.inner > 0.0 && std::isinf(problem.outer) && problem.sigma == 0.0 && problem.angular == 0.0 && problem.dimension <= 2) {
        // Outside, the bounded solution is P = 1: the limit of an infinite c.
        return {.free = whole, .reflected = is_nothing(a) ? WideBall{MathError::domain_error} : at_r.p * ps / a - whole - crossed};
    }
    const WideBall reflected = (a * c * (whole + crossed) - a * at_r.q * qs - c * at_r.p * ps) / (ball(1.0) - a * c);
    return {.free = whole, .reflected = reflected};
}

// The logarithms of P and Q and their slopes over themselves at one place, for the angular numbers from l on.
struct RadialColumn {
    std::vector<Z> log_p;
    std::vector<Z> log_q;
    std::vector<Z> p_rate;
    std::vector<Z> q_rate;
};
auto column_at(const RadialProblem& problem, double r, std::size_t count) -> Result<RadialColumn> {
    RadialColumn out;
    const double l = problem.angular;
    const double n = problem.dimension;
    if (problem.sigma == 0.0) {
        // Q for l = 0 in the plane is a logarithm, whose own logarithm is complex where it is negative.
        for (const std::size_t i : std::views::iota(std::size_t{0}, count)) {
            const double at = l + static_cast<double>(i);
            const double fall = at + n - 2.0;
            out.log_p.emplace_back(at * std::log(r));
            out.p_rate.emplace_back(at / r);
            out.log_q.push_back(at + fall == 0.0 ? std::log(Z{-std::log(r)}) : Z{-fall * std::log(r)} - std::log(Z{at + fall}));
            out.q_rate.emplace_back(at + fall == 0.0 ? 1.0 / (r * std::log(r)) : -fall / r);
        }
        return out;
    }
    const bool wave = problem.sigma.imag() == 0.0 && problem.sigma.real() < 0.0;
    const Z kappa = wave ? Z{0.0, -std::sqrt(-problem.sigma.real())} : std::sqrt(problem.sigma);
    const Z z = kappa * r;
    if (std::abs(z) > 1e5) {
        return std::unexpected(MathError::not_implemented);
    }
    const double shift = n / 2.0 - 1.0;
    const double nu = l + shift;
    // I(m + 1) / I(m) downward from where it is z / (2 m), and K(m + 1) / K(m) upward: both are the stable directions.
    const auto more = static_cast<std::size_t>(40.0 + 1.5 * std::abs(z));
    std::vector<Z> up(count);
    Z ratio = z / (2.0 * (nu + static_cast<double>(count + more)) + 2.0);
    for (std::size_t i = count + more; i-- > 0;) {
        ratio = 1.0 / (2.0 * (nu + static_cast<double>(i) + 1.0) / z + ratio);
        if (i < count) {
            up[i] = ratio;
        }
    }
    // The logarithm of K(nu), and K(nu + 1) / K(nu).
    const auto start = [&]() -> Result<std::pair<Z, Z>> {
        if (nu <= 30.0 && std::abs(z) >= 0.05 && std::abs(z) <= 500.0) {
            return zip_results(complex_bessel_k(nu, z), complex_bessel_k(nu + 1.0, z)).transform(unpacked([](Z a, Z b) { return std::pair{std::log(a), b / a}; }));
        }
        const auto first = ball_bessel_k(wide(nu), WideComplex{z});
        const auto second = ball_bessel_k(wide(nu + 1.0), WideComplex{z});
        const std::int64_t e = first.exponent();
        return zip_results(first.scaled(-e).rounded(), (second / first).rounded()).transform(unpacked([&](Z k, Z step) { return std::pair{std::log(k) + static_cast<double>(e) * std::numbers::ln2, step}; }));
    }();
    return start.transform([&](const std::pair<Z, Z>& from) {
        auto [log_k, next] = from;
        for (const std::size_t i : std::views::iota(std::size_t{0}, count)) {
            const double at = l + static_cast<double>(i);
            // I K' - I' K = -1 / z gives I from K and the two ratios.
            out.log_q.push_back(log_k - shift * std::log(r));
            out.log_p.push_back(-log_k - std::log(z * (next + up[i])) - shift * std::log(r));
            out.p_rate.push_back(kappa * up[i] + at / r);
            out.q_rate.push_back(at / r - kappa * next);
            log_k += std::log(next);
            next = 2.0 * (nu + static_cast<double>(i) + 1.0) / z + 1.0 / next;
        }
        return out;
    });
}
// B[P] / B[Q] at an end, or the inverse, as a logarithm and a factor that may be 0.
struct EndRatio {
    Z log;
    Z factor;
};
auto end_ratio(const RadialColumn& c, const RadialEnd& e, std::size_t i, bool inner) -> EndRatio {
    const Z p = e.value + e.slope * c.p_rate[i];
    const Z q = e.value + e.slope * c.q_rate[i];
    return inner ? EndRatio{.log = c.log_p[i] - c.log_q[i], .factor = p / q} : EndRatio{.log = c.log_q[i] - c.log_p[i], .factor = q / p};
}
auto good_count(std::size_t count) -> Result<void> { return require(count >= 1 && count <= 10'000); }

}  // namespace

auto airy_green(double x, double s) -> Result<Z> {
    return require(std::isfinite(x) && std::isfinite(s)).and_then([&]() -> Result<Z> {
        const double low = std::min(x, s);
        const double high = std::max(x, s);
        if (low > 5.0) {
            const AiryPair a = airy_pair(low);
            const AiryPair b = airy_pair(high);
            return zip_results((ball_pi() * b.ai * a.bi).rounded_real(), (ball_pi() * b.ai * a.ai).rounded_real()).transform(unpacked([](double re, double im) { return Z{re, im}; }));
        }
        return zip_results(airy_ai(high), airy_ai(low), airy_bi(low)).transform(unpacked([](double a, double b, double c) { return std::numbers::pi * a * Z{c, b}; }));
    });
}

auto oscillator_green(Z a, double x, double s) -> Result<Z> {
    return require(finite(a) && std::isfinite(x) && std::isfinite(s)).and_then([&] {
        const WideComplex w{WideReal{a.real()}, WideReal{a.imag()}};
        const WideBall root = ball(WideComplex{wide_sqrt(wide_pi() * WideReal{2.0})});
        const WideBall g = ball_gamma(w + WideComplex{WideReal::ratio(1, 2)}) / root * cylinder_u(w, std::max(x, s)) * cylinder_u(w, -std::min(x, s));
        return g.rounded();
    });
}

auto legendre_green(Z nu, double m, double x, double s) -> Result<Z> {
    return require(finite(nu) && std::isfinite(m) && m >= 0.0 && std::abs(x) < 1.0 && std::abs(s) < 1.0).and_then([&] {
        const WideComplex degree{WideReal{nu.real()}, WideReal{nu.imag()}};
        const WideComplex order = wide(m);
        const auto factor = (ball_gamma(order - degree) * ball_gamma(order + degree + wide(1.0)) * ball(0.5)).rounded();
        return zip_results(factor, ferrers_p(nu, -m, -std::min(x, s)), ferrers_p(nu, -m, std::max(x, s))).and_then(unpacked([](Z f, Z a, Z b) {
            const Z g = f * a * b;
            return require(finite(g), MathError::overflow).transform([&] { return g; });
        }));
    });
}
auto legendre_zero_green(double x, double s) -> Result<double> {
    return require(std::abs(x) < 1.0 && std::abs(s) < 1.0).transform([&] { return std::numbers::ln2 - 0.5 - (std::log1p(-std::min(x, s)) + std::log1p(std::max(x, s))) / 2.0; });
}

auto radial_green(const RadialProblem& problem, double r, double s, int source_derivative) -> Result<Z> {
    return check(problem, r, s, source_derivative).and_then([&] {
        const Parts p = parts(problem, r, s, source_derivative);
        return (p.free + p.reflected).rounded();
    });
}
auto radial_reflections(const RadialProblem& problem, double r, double s, std::size_t count) -> Result<std::vector<Z>> {
    const bool hole = problem.inner > 0.0;
    const bool wall = std::isfinite(problem.outer);
    const auto column = [&](double at) { return column_at(problem, at, count); };
    return check(problem, r, s, 0).and_then([&] { return good_count(count); }).and_then([&] { return zip_results(column(r), column(s), column(hole ? problem.inner : r), column(wall ? problem.outer : r)); }).and_then(unpacked([&](const RadialColumn& x, const RadialColumn& y, const RadialColumn& a, const RadialColumn& b) {
        return try_transform(std::views::iota(std::size_t{0}, count), [&](std::size_t i) -> Result<Z> {
            // The angular number 0 for sigma = 0 has cases of its own.
            if (problem.sigma == 0.0 && problem.angular + static_cast<double>(i) == 0.0) {
                return radial_reflection(problem, r, s);
            }
            const EndRatio in = hole ? end_ratio(a, problem.at_inner, i, true) : EndRatio{};
            const EndRatio out = wall ? end_ratio(b, problem.at_outer, i, false) : EndRatio{};
            const Z both = in.factor * out.factor * (hole && wall ? std::exp(in.log + out.log) : Z{});
            const Z crossed = both == 0.0 ? Z{} : both * (std::exp(x.log_p[i] + y.log_q[i]) + std::exp(x.log_q[i] + y.log_p[i]));
            const Z from_hole = hole ? in.factor * std::exp(in.log + x.log_q[i] + y.log_q[i]) : Z{};
            const Z from_wall = wall ? out.factor * std::exp(out.log + x.log_p[i] + y.log_p[i]) : Z{};
            const Z v = (crossed - from_hole - from_wall) / (1.0 - both);
            return require(finite(v)).transform([&] { return v; });
        });
    }));
}

auto radial_carriers(const RadialProblem& problem, double r, bool from_outer, std::size_t count) -> Result<std::vector<Z>> {
    const double from = from_outer ? problem.outer : problem.inner;
    const double other = from_outer ? problem.inner : problem.outer;
    const bool open = other == 0.0 || std::isinf(other);
    const auto column = [&](double at) { return column_at(problem, at, count); };
    return check(problem, r, r, 0).and_then([&] { return good_count(count); }).and_then([&] { return require(from > 0.0 && std::isfinite(from)); }).and_then([&] { return zip_results(column(r), column(from), column(open ? from : other)); }).and_then(unpacked([&](const RadialColumn& x, const RadialColumn& y, const RadialColumn& z) {
        return try_transform(std::views::iota(std::size_t{0}, count), [&](std::size_t i) -> Result<Z> {
            const bool flat = problem.sigma == 0.0 && problem.angular + static_cast<double>(i) == 0.0 && problem.dimension <= 2;
            if (flat && open) {
                return Z{1.0};  // the bounded one
            }
            if (flat) {  // B[Q] P - B[P] Q with P = 1 and Q = -log r or -r
                const auto q = [&](double at) { return problem.dimension == 2 ? -std::log(at) : -at; };
                const RadialEnd& e = from_outer ? problem.at_inner : problem.at_outer;
                const double b = e.value * q(other) - e.slope * (problem.dimension == 2 ? 1.0 / other : 1.0);
                const double v = (b - e.value * q(r)) / (b - e.value * q(from));
                return require(std::isfinite(v)).transform([&] { return Z{v}; });
            }
            // The solution for the other end is main - w minor, with main = P seen from outside and Q seen from inside.
            const auto& main = from_outer ? x.log_p : x.log_q;
            const auto& minor = from_outer ? x.log_q : x.log_p;
            const auto& main_there = from_outer ? y.log_p : y.log_q;
            const auto& minor_there = from_outer ? y.log_q : y.log_p;
            const EndRatio w = open ? EndRatio{} : end_ratio(z, from_outer ? problem.at_inner : problem.at_outer, i, from_outer);
            const auto part = [&](const std::vector<Z>& m, const std::vector<Z>& n, Z scale) { return std::exp(m[i] - scale) - (open ? Z{} : w.factor * std::exp(w.log + n[i] - scale)); };
            const Z v = part(main, minor, main_there[i]) / part(main_there, minor_there, main_there[i]);
            return require(finite(v)).transform([&] { return v; });
        });
    }));
}

auto radial_reflection(const RadialProblem& problem, double r, double s, int source_derivative) -> Result<Z> {
    return check(problem, r, s, source_derivative).and_then([&] { return parts(problem, r, s, source_derivative).reflected.rounded(); });
}

}  // namespace nimblecas::green
