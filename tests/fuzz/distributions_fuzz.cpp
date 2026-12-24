// Fuzz tests for nimblecas.distributions (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.fuzz;
import nimblecas.quadrature;
import nimblecas.rng;
import nimblecas.special;

using namespace nimblecas;

namespace {

using fuzz::agree;
using fuzz::integers;
using fuzz::magnitudes;
using fuzz::mapped;
using fuzz::reals;
using fuzz::Source;
using fuzz::Verdict;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kEps = std::numeric_limits<double>::epsilon();

using Made = Result<Distribution>;

// --- Arguments ---

auto draw_shape(Source& s) -> double { return magnitudes(-1.0, 2.0).draw(s); }
auto draw_scale(Source& s) -> double { return magnitudes(-3.0, 3.0).draw(s); }
auto draw_place(Source& s) -> double { return reals(-20.0, 20.0).draw(s); }
auto draw_share(Source& s) -> double { return reals(0.001, 0.999).draw(s); }
auto draw_count(Source& s, std::int64_t lo, std::int64_t hi) -> std::int64_t { return integers(lo, hi).draw(s); }

auto draw_continuous(Source& s) -> Made {
    const double a = draw_shape(s);
    const double b = draw_shape(s);
    const double m = draw_place(s);
    const double c = draw_scale(s);
    switch (s.below(29)) {
        case 0: return normal_distribution(m, c);
        case 1: return lognormal_distribution(m, reals(0.01, 3.0).draw(s));
        case 2: return uniform_distribution(m, m + c);
        case 3: return exponential_distribution(c);
        case 4: return gamma_distribution(a, c);
        case 5: return inverse_gamma_distribution(a, c);
        case 6: return beta_distribution(a, b);
        case 7: return chi_squared_distribution(a);
        case 8: return noncentral_chi_squared_distribution(a, b);
        case 9: return chi_distribution(a);
        case 10: return student_t_distribution(a);
        case 11: return noncentral_t_distribution(reals(0.5, 60.0).draw(s), reals(-10.0, 10.0).draw(s));
        case 12: return f_distribution(a, b);
        case 13: return weibull_distribution(a, c);
        case 14: return gumbel_distribution(m, c);
        case 15: return frechet_distribution(a, c, 0.0);
        case 16: return generalized_extreme_value_distribution(m, c, reals(-2.0, 2.0).draw(s));
        case 17: return generalized_pareto_distribution(m, c, reals(-2.0, 2.0).draw(s));
        case 18: return pareto_distribution(c, a);
        case 19: return cauchy_distribution(m, c);
        case 20: return laplace_distribution(m, c);
        case 21: return logistic_distribution(m, c);
        case 22: return rayleigh_distribution(c);
        case 23: return maxwell_distribution(c);
        case 24: return rice_distribution(reals(0.0, 20.0).draw(s) * c, c);
        case 25: return triangular_distribution(m, m + c * draw_share(s), m + c);
        case 26: return arcsine_distribution(m, m + c);
        case 27: return von_mises_distribution(reals(-3.0, 3.0).draw(s), a);
        default: return s.chance(0.5) ? inverse_gaussian_distribution(c, c * a) : levy_distribution(m, c);
    }
}

auto draw_discrete(Source& s) -> Made {
    const double p = draw_share(s);
    switch (s.below(11)) {
        case 0: return bernoulli_distribution(p);
        case 1: return binomial_distribution(draw_count(s, 0, 300), p);
        case 2: return poisson_distribution(magnitudes(-2.0, 3.0).draw(s));
        case 3: return geometric_distribution(p);
        case 4: return negative_binomial_distribution(draw_shape(s), p);
        case 5: {
            const std::int64_t items = draw_count(s, 1, 300);
            return hypergeometric_distribution(items, draw_count(s, 0, items), draw_count(s, 0, items));
        }
        case 6: {
            const std::int64_t low = draw_count(s, -50, 50);
            return discrete_uniform_distribution(low, low + draw_count(s, 0, 40));
        }
        case 7: return logarithmic_distribution(p);
        case 8: return zeta_distribution(reals(1.5, 30.0).draw(s));
        case 9: return beta_binomial_distribution(draw_count(s, 0, 100), draw_shape(s), draw_shape(s));
        default: return skellam_distribution(draw_shape(s), draw_shape(s));
    }
}

// Redraws a refused family, which is rare: the parameters above are valid.
auto drawn(Made (&draw)(Source&), Source& s) -> Distribution {
    while (true) {
        if (const Made d = draw(s)) {
            return *d;
        }
    }
}

auto continuous() -> fuzz::Domain<Distribution> {
    return {.draw = [](Source& s) { return drawn(draw_continuous, s); }};
}
auto discrete() -> fuzz::Domain<Distribution> {
    return {.draw = [](Source& s) { return drawn(draw_discrete, s); }};
}

// Everything, and what can be made from it.
auto draw_any(Source& s) -> Made {
    const Distribution base = s.chance(0.6) ? drawn(draw_continuous, s) : drawn(draw_discrete, s);
    switch (s.below(8)) {
        case 0:
            return base.quantile(0.2).and_then([&](double low) {
                return base.quantile(0.7).and_then([&](double high) { return truncated_distribution(base, low, high); });
            });
        case 1: {
            const std::vector weights{0.3, 0.7};
            const std::vector parts{base, base.is_discrete() ? drawn(draw_discrete, s) : drawn(draw_continuous, s)};
            return mixture_distribution(weights, parts);
        }
        case 2: return affine_distribution(base, s.chance(0.5) ? -0.7 : 1.3, 0.1);
        case 3: {
            const std::int64_t n = draw_count(s, 1, 12);
            return order_statistic_distribution(base, draw_count(s, 1, n), n);
        }
        case 4: {
            std::vector<double> data(1 + s.below(12));
            std::ranges::generate(data, [&] { return std::round(4.0 * draw_place(s)) / 4.0; });
            return empirical_distribution(data);
        }
        default: return base;
    }
}
auto distributions() -> fuzz::Domain<Distribution> {
    return {.draw = [](Source& s) { return drawn(draw_any, s); }};
}

auto probabilities() -> fuzz::Domain<double> {
    return fuzz::mixed(reals(0.0, 1.0), magnitudes(-300.0, -1.0), 0.4);
}
auto inner() -> fuzz::Domain<double> { return reals(0.02, 0.95); }

// Mostly `domain`, which reaches values, and sometimes anything the type can hold.
template <class T>
auto or_any(fuzz::Domain<T> domain) -> fuzz::Domain<T> {
    return fuzz::mixed(std::move(domain), fuzz::Arbitrary<T>::make(), 0.15);
}

// --- Laws ---

// One comparison of several: if it cannot be made, the others still count.
auto compared(Verdict v) -> Verdict { return v == fuzz::skip() ? fuzz::pass() : v; }

// NaN for an error, so that every comparison with it fails.
auto known(const Result<double>& r) -> double { return r.value_or(std::numeric_limits<double>::quiet_NaN()); }

// The rounding of x moves a logarithmic tail by its slope times x. This is the error that a law about
// tails at a computed x has to allow.
auto tail_error(const Distribution& d, double x, double log_tail) -> double {
    const double slope = d.log_density(x).transform([=](double v) { return std::exp(v - log_tail); }).value_or(0.0);
    return 1e-11 * (1.0 + std::abs(log_tail)) + 8.0 * kEps * std::abs(x) * slope;
}

// Families with a location lose digits next to a finite end that is not 0, because x - end does.
auto loses_digits(const Distribution& d, double x) -> bool {
    const auto near = [x](const std::optional<double>& end) {
        return end && *end != 0.0 && std::abs(x - *end) < 1e-3 * std::abs(*end);
    };
    return near(d.support().lower) || near(d.support().upper);
}

auto tails_add_to_one(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    if (!x) {
        return fuzz::skip();
    }
    return agree(d.cdf(*x).and_then([&](double a) { return d.survival(*x).transform([a](double b) { return a + b; }); }),
                 1.0, 1e-13);
}

auto cdf_rises(const Distribution& d, double x, double y) -> Verdict {
    const auto a = d.cdf(std::min(x, y));
    const auto b = d.cdf(std::max(x, y));
    const auto s = d.survival(std::min(x, y));
    const auto u = d.survival(std::max(x, y));
    if (!a || !b || !s || !u) {
        return "a tail was refused";
    }
    return *a >= 0.0 && *b <= 1.0 && *a <= *b * (1.0 + 1e-12) && *u <= *s * (1.0 + 1e-12)
               ? fuzz::pass()
               : Verdict{std::format("cdf {} then {}, survival {} then {}", *a, *b, *s, *u)};
}

auto limits_of_the_cdf(const Distribution& d) -> Verdict {
    const auto ends = d.support();
    const double low = ends.lower.value_or(-kInf);
    const double high = ends.upper.value_or(kInf);
    const bool right = d.cdf(-kInf) == 0.0 && d.survival(-kInf) == 1.0 && d.cdf(kInf) == 1.0 &&
                       d.survival(kInf) == 0.0 && d.cdf(high) == 1.0 && d.survival(high) == 0.0 &&
                       d.cdf(std::nextafter(low, -kInf)) == 0.0 && d.density(std::nextafter(high, kInf)) == 0.0;
    return right ? fuzz::pass() : Verdict{"a limit is wrong"};
}

auto quantile_inverts(const Distribution& d, double p, bool upper) -> Verdict {
    const auto x = upper ? d.survival_quantile(p) : d.quantile(p);
    if (p == 0.0 || p == 1.0) {
        return fuzz::skip();
    }
    if (!x) {
        // The parameters are ordinary, so only a quantile beyond the doubles may be refused.
        return x == std::unexpected(MathError::overflow) ? fuzz::skip() : Verdict{"the quantile was refused"};
    }
    if (d.is_discrete()) {
        // The least point: it satisfies the condition, and nothing to its left does.
        const double before = std::nextafter(*x, -kInf);
        const auto at = upper ? d.survival(*x) : d.cdf(*x);
        const auto left = upper ? d.survival(before) : d.cdf(before);
        const double slack = 1e-12 * p + (upper ? 0.0 : 1.2e-16);
        const bool right = upper ? known(at) <= p + slack && known(left) > p - slack
                                 : known(at) >= p - slack && known(left) < p + slack;
        return right ? fuzz::pass() : Verdict{std::format("{}: {} there, {} before", *x, at.value_or(-1.0), left.value_or(-1.0))};
    }
    if (loses_digits(d, *x) || std::abs(*x) < 1e-300) {
        return fuzz::skip();  // the last case: the exact quantile is below the smallest double
    }
    const bool small_side = upper || p <= 0.5;
    const auto log_tail = small_side == upper ? d.log_survival(*x) : d.log_cdf(*x);
    const double target = small_side ? std::log(p) : std::log1p(-p);
    const auto side = [&](double direction) {
        const double next = *x + direction * 8.0 * kEps * std::abs(*x);
        return known(small_side != upper ? d.log_cdf(next) : d.log_survival(next));
    };
    if ((side(-1.0) - target) * (side(1.0) - target) <= 0.0) {
        return fuzz::pass();  // the root is within 8 units in the last place
    }
    if (!small_side) {
        return agree(d.log_survival(*x), target, tail_error(d, *x, target), 1.0);
    }
    return agree(log_tail, target, tail_error(d, *x, target), 1.0);
}

auto density_is_the_derivative(const Distribution& d, double p) -> Verdict {
    const auto a = d.quantile(p);
    const auto b = d.quantile(p + 0.03);
    if (!a || !b || loses_digits(d, *a) || loses_digits(d, *b)) {
        return fuzz::skip();
    }
    const auto mass = integrate_adaptive([&](double x) { return d.density(x).value_or(kInf); }, *a, *b,
                                         {.absolute = 1e-13, .relative = 1e-11, .max_evaluations = 20'000});
    return agree(mass.transform([](const QuadratureResult& r) { return r.value; }), 0.03, 1e-9);
}

auto masses_are_steps(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    if (!x) {
        return fuzz::skip();
    }
    const auto step = [&](bool upper) {
        const double before = std::nextafter(*x, -kInf);
        return (upper ? d.survival(before) : d.cdf(*x)).and_then([&](double a) {
            return (upper ? d.survival(*x) : d.cdf(before)).transform([a](double b) { return a - b; });
        });
    };
    return agree(step(p > 0.5), d.density(*x), 1e-11, std::min(p, 1.0 - p) + d.density(*x).value_or(0.0));
}

auto survival_is_a_sum(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    const auto far = x.and_then([&](double v) { return d.survival(v); }).and_then([&](double tail) {
        return d.survival_quantile(1e-16 * tail);
    });
    if (!x || !far || *far - *x > 20'000.0) {
        return fuzz::skip();
    }
    double sum = 0.0;
    for (double k = *far; k > *x; k -= 1.0) {
        const auto mass = d.density(k);
        if (!mass) {
            return "a mass was refused";
        }
        sum += *mass;
    }
    return agree(d.survival(*x), sum, 1e-11);
}

auto moments_match_expectations(const Distribution& d) -> Verdict {
    const auto mean = d.mean();
    const auto variance = d.variance();
    if (!mean || !variance || !d.raw_moment(6)) {
        return fuzz::skip();  // a heavy tail makes the quadrature slow or impossible
    }
    const double sd = std::sqrt(*variance);
    if (!(sd > 1e-7 * std::abs(*mean))) {
        return fuzz::skip();
    }
    const double m = *mean;
    if (!d.expectation([](double x) { return x; }) || !d.expectation([=](double x) { return (x - m) * (x - m); })) {
        return "an expectation was refused";
    }
    if (auto v = compared(agree(d.expectation([](double x) { return x; }), m, 1e-8, sd))) {
        return "mean: " + *v;
    }
    if (auto v = compared(agree(d.expectation([=](double x) { return (x - m) * (x - m); }), *variance, 1e-7))) {
        return "variance: " + *v;
    }
    if (auto v = compared(agree(d.expectation([=](double x) { return std::pow((x - m) / sd, 3); }), d.skewness(), 1e-7,
                               1.0 + std::abs(d.skewness().value_or(0.0))))) {
        return "skewness: " + *v;
    }
    const auto fourth = d.expectation([=](double x) { return std::pow((x - m) / sd, 4); });
    if (auto v = compared(agree(fourth, d.kurtosis(), 1e-6))) {
        return "kurtosis: " + *v;
    }
    if (auto v = compared(agree(d.raw_moment(2), *variance + m * m, 1e-8))) {
        return "raw moment 2: " + *v;
    }
    if (d.standard_deviation() != sd || !(std::abs(known(d.excess_kurtosis()) + 3.0 - known(d.kurtosis())) <= 1e-12 * known(d.kurtosis()))) {
        return "the standard deviation or the excess kurtosis is another number";
    }
    return agree(d.central_moment(4), d.kurtosis().transform([=](double k) { return k * sd * sd * sd * sd; }), 1e-8);
}

auto entropy_is_an_expectation(const Distribution& d) -> Verdict {
    const auto numeric = d.expectation([&](double x) { return -d.log_density(x).value_or(-kInf); });
    return d.entropy() ? agree(d.entropy(), numeric, 1e-7, 1.0) : Verdict{"the entropy was refused"};
}

auto mode_is_the_top(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    const auto top = d.mode().and_then([&](double m) { return d.log_density(m); });
    if (!x || !top) {
        return top == std::unexpected(MathError::domain_error) ? Verdict{"the density at the mode is 0"} : fuzz::skip();
    }
    const auto here = d.log_density(*x);
    return !here || *here <= *top + 1e-10 * (1.0 + std::abs(*top))
               ? fuzz::pass()
               : Verdict{std::format("{} is denser than the mode", *x)};
}

auto hazard_is_a_ratio(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    if (!x) {
        return fuzz::skip();
    }
    const auto from = d.is_discrete() ? d.survival(std::nextafter(*x, -kInf)) : d.survival(*x);
    return agree(d.hazard(*x), d.density(*x).and_then([&](double f) {
                     return from.transform([f](double s) { return f / s; });
                 }),
                 1e-11);
}

auto logarithms_agree(const Distribution& d, double p) -> Verdict {
    const auto x = d.quantile(p);
    if (!x) {
        return fuzz::skip();
    }
    const auto exp = [](double v) { return std::exp(v); };
    if (auto v = compared(agree(d.log_cdf(*x).transform(exp), d.cdf(*x), 1e-12 * (1.0 - std::log(p + 1e-300))))) {
        return v;
    }
    if (auto v = compared(agree(d.log_survival(*x).transform(exp), d.survival(*x), 1e-12))) {
        return v;
    }
    return agree(d.log_density(*x).transform(exp), d.density(*x), 1e-12);
}

auto variates_are_in_the_support(const Distribution& d, std::int64_t seed) -> Verdict {
    const auto xs = d.samples(5, static_cast<std::uint64_t>(seed));
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto first = d.sample(rng);
    if (!xs || !first) {
        return fuzz::skip();
    }
    const auto [low, high] = d.support();
    const bool inside = std::ranges::all_of(*xs, [&](double x) {
        return x >= low.value_or(-kInf) && x <= high.value_or(kInf) && (!d.is_discrete() || known(d.density(x)) > 0.0);
    });
    return inside && xs->front() == *first ? fuzz::pass() : Verdict{"outside the support, or not reproducible"};
}

auto reflection(const Distribution& d, double p) -> Verdict {
    const auto image = affine_distribution(d, -2.0, 0.0);
    const auto x = d.quantile(p);
    if (!image || !x) {
        return fuzz::skip();
    }
    const auto from = d.survival(d.is_discrete() ? std::nextafter(*x, -kInf) : *x);
    if (auto v = compared(agree(image->cdf(-2.0 * *x), from, 1e-11))) {
        return "cdf: " + *v;
    }
    if (auto v = compared(agree(image->survival(-2.0 * *x), d.cdf(d.is_discrete() ? std::nextafter(*x, -kInf) : *x), 1e-11))) {
        return "survival: " + *v;
    }
    if (d.is_discrete()) {
        return image->median().transform([&](const auto& value) -> fuzz::Verdict { return image->median().has_value() && known(image->density(value)) > 0.0 ? fuzz::pass()
                                                                                       : Verdict{"no median"}; }).value_or(fuzz::Verdict{"median gives an error"});
    }
    return agree(image->quantile(p), d.survival_quantile(p).transform([](double v) { return -2.0 * v; }), 1e-9,
                 std::abs(2.0 * *x) + std::abs(2.0 * d.survival_quantile(p).value_or(0.0)));
}

auto truncation_is_conditioning(const Distribution& d, double p, double q) -> Verdict {
    const auto low = d.quantile(std::min(p, q));
    const auto high = d.quantile(std::max(p, q));
    if (!low || !high || (!d.is_discrete() && std::abs(p - q) < 1e-3)) {
        return fuzz::skip();
    }
    const double before = d.is_discrete() ? std::nextafter(*low, -kInf) : *low;
    const double mass = d.cdf(*high).value_or(0.0) - d.cdf(before).value_or(0.0);
    const auto part = truncated_distribution(d, *low, *high);
    const auto x = d.quantile(0.5 * (p + q));
    if (!part || !x) {
        return "a truncated distribution was refused";
    }
    if (auto v = compared(agree(part->density(*x), d.density(*x).transform([=](double f) { return f / mass; }), 1e-9))) {
        return "density: " + *v;
    }
    return agree(part->cdf(*x), d.cdf(*x).transform([&](double c) { return (c - d.cdf(before).value_or(0.0)) / mass; }),
                 1e-12 / mass, 1.0);
}

// The number of variables that are at most x is binomial, so the CDFs of the order statistics add to n F(x).
auto order_statistics_add_up(const Distribution& d, double p, int n) -> Verdict {
    const auto x = d.quantile(p);
    if (!x || d.density(*x) == std::unexpected(MathError::undefined_value)) {  // at a pole
        return fuzz::skip();
    }
    double sum = 0.0;
    double masses = 0.0;
    for (int k = 1; k <= n; ++k) {
        const auto one = order_statistic_distribution(d, k, n);
        const auto c = one.and_then([&](const Distribution& v) { return v.cdf(*x); });
        const auto f = one.and_then([&](const Distribution& v) { return v.density(*x); });
        if (!c || !f) {
            return "refused";
        }
        sum += *c;
        masses += *f;
    }
    if (auto v = compared(agree(sum, d.cdf(*x).transform([n](double c) { return n * c; }), 1e-11))) {
        return "cdf: " + *v;
    }
    return agree(masses, d.density(*x).transform([n](double f) { return n * f; }), 1e-10, d.is_discrete() ? 1.0 * n : 0.0);
}

// Skewness and kurtosis have no scale.
auto shape_has_no_scale(double a, double scale, int which) -> Verdict {
    const auto at = [&](double s) -> Made {
        switch (which) {
            case 0: return weibull_distribution(a, s);
            case 1: return gamma_distribution(a, s);
            case 2: return frechet_distribution(4.5 + a, s, 0.0);
            case 3: return rice_distribution(std::min(a, 50.0) * s, s);
            case 4: return laplace_distribution(0.0, s);
            case 5: return lognormal_distribution(std::log(s), std::min(a, 2.0));
            default: return triangular_distribution(0.0, s * a / 100.0, s);
        }
    };
    const auto one = at(1.0);
    const auto far = at(scale);
    if (auto v = compared(agree(far.and_then(&Distribution::skewness), one.and_then(&Distribution::skewness), 1e-11, 1.0))) {
        return "skewness: " + *v;
    }
    return agree(far.and_then(&Distribution::excess_kurtosis), one.and_then(&Distribution::excess_kurtosis), 1e-11, 1.0);
}

// For independent gamma variables X and Y the pair (X / (X + Y), X + Y) has the entropy of (X, Y) less E[log(X + Y)].
auto entropy_of_a_share(double a, double b) -> Verdict {
    const auto gamma = [](double s) { return gamma_distribution(s, 1.0).and_then(&Distribution::entropy); };
    const auto sum = gamma(a).and_then([&](double x) {
        return gamma(b).and_then([&](double y) {
            return gamma(a + b).and_then([&](double z) {
                return digamma(a + b).transform([&](double e) { return x + y - z - e; });
            });
        });
    });
    return agree(beta_distribution(a, b).and_then(&Distribution::entropy), sum, 1e-13, 30.0 + 1.0 / std::min(a, b));
}

// P(K > k) = P(fewer than r successes in k + r trials), by its r terms.
auto rare_successes(int r, double p, double expected) -> Verdict {
    const double k = std::floor(expected / p);
    const double n = k + r;
    double term = std::exp(n * std::log1p(-p));
    double sum = 0.0;
    for (int j = 0; j < r; ++j) {
        sum += term;
        term *= (n - j) / (j + 1.0) * p / (1.0 - p);
    }
    return agree(negative_binomial_distribution(r, p).and_then([&](const Distribution& d) { return d.survival(k); }), sum, 1e-12);
}

auto mixture_is_linear(const Distribution& a, const Distribution& b, double w, double p) -> Verdict {
    const std::vector weights{w, 1.0 - w};
    const std::vector parts{a, b};
    const auto both = mixture_distribution(weights, parts);
    const auto x = a.quantile(p);
    if (!both || !x) {
        return fuzz::skip();
    }
    const auto linear = [&](const Result<double>& u, const Result<double>& v) {
        return u.and_then([&](double f) { return v.transform([&](double g) { return w * f + (1.0 - w) * g; }); });
    };
    if (auto v = compared(agree(both->density(*x), linear(a.density(*x), b.density(*x)), 1e-11))) {
        return "density: " + *v;
    }
    return agree(both->survival(*x), linear(a.survival(*x), b.survival(*x)), 1e-11);
}

// --- Relations between families, computed on different paths ---

template <class F>
auto with(const Made& d, F f) -> Result<double> {
    return d.and_then(f);
}
auto cdf_at(const Made& d, double x) -> Result<double> {
    return with(d, [x](const Distribution& v) { return v.cdf(x); });
}
auto survival_at(const Made& d, double x) -> Result<double> {
    return with(d, [x](const Distribution& v) { return v.survival(x); });
}
auto density_at(const Made& d, double x) -> Result<double> {
    return with(d, [x](const Distribution& v) { return v.density(x); });
}

// P(a, x) - P(a + 1, x) = x^a e^-x / gamma(a + 1), DLMF 8.8.5: Poisson and gamma.
auto gamma_recurrence(double a, double x) -> Verdict {
    const auto left = survival_at(gamma_distribution(a + 1.0, 1.0), x).and_then([&](double s) {
        return survival_at(gamma_distribution(a, 1.0), x).transform([s](double r) { return s - r; });
    });
    const double term = std::exp(a * std::log(x) - x - std::lgamma(a + 1.0));
    return agree(left, term, 1e-11, 1.0);
}
// I_x(a, b) - I_x(a + 1, b) = x^a (1-x)^b / (a B(a, b)), DLMF 8.17.20.
auto beta_recurrence(double a, double b, double x) -> Verdict {
    const auto left = cdf_at(beta_distribution(a, b), x).and_then([&](double u) {
        return cdf_at(beta_distribution(a + 1.0, b), x).transform([u](double v) { return u - v; });
    });
    const double term = std::exp(a * std::log(x) + b * std::log1p(-x) + std::lgamma(a + b) - std::lgamma(a + 1.0) -
                                 std::lgamma(b));
    return agree(left, term, 1e-11, 1.0);
}
// t^2 has the F(1, v) distribution, and t(v) tends to the normal distribution.
auto t_and_f(double v, double t) -> Verdict {
    if (!(known(survival_at(student_t_distribution(v), t)) > 1e-290)) {
        return fuzz::skip();  // near the smallest doubles digits are lost
    }
    return agree(survival_at(student_t_distribution(v), t).transform([](double s) { return 2.0 * s; }),
                 survival_at(f_distribution(1.0, v), t * t), 1e-11);
}
// With no noncentrality the integral of the noncentral t must give the incomplete beta function.
auto central_t(double v, double t) -> Verdict {
    if (auto w = compared(agree(survival_at(noncentral_t_distribution(v, 0.0), t), survival_at(student_t_distribution(v), t),
                       1e-10))) {
        return "survival: " + *w;
    }
    return agree(density_at(noncentral_t_distribution(v, 0.0), t), density_at(student_t_distribution(v), t), 1e-10);
}
// T(v, d) reflected is T(v, -d).
auto noncentral_t_reflects(double v, double d, double t) -> Verdict {
    return agree(cdf_at(noncentral_t_distribution(v, d), -t), survival_at(noncentral_t_distribution(v, -d), t), 1e-10);
}
// A square of a unit normal variable around c is noncentral chi-squared with 1 degree.
auto square_of_a_normal(double c, double x) -> Verdict {
    const auto z = normal_distribution(c, 1.0);
    const double r = std::sqrt(x);
    const auto outside = survival_at(z, r).and_then([&](double u) {
        return cdf_at(z, -r).transform([u](double v) { return u + v; });
    });
    return agree(survival_at(noncentral_chi_squared_distribution(1.0, c * c), x), outside, 1e-10);
}
// Two degrees more: the density is minus twice the derivative of the CDF in the degrees.
auto noncentral_degrees(double k, double l, double x) -> Verdict {
    const auto gap = cdf_at(noncentral_chi_squared_distribution(k, l), x).and_then([&](double a) {
        return cdf_at(noncentral_chi_squared_distribution(k + 2.0, l), x).transform([a](double b) { return a - b; });
    });
    return agree(gap, density_at(noncentral_chi_squared_distribution(k + 2.0, l), x).transform([](double f) {
                     return 2.0 * f;
                 }),
                 1e-10, 1.0);
}
// The inverse Gaussian law under scaling.
auto inverse_gaussian_scales(double m, double l, double x, double c) -> Verdict {
    return agree(survival_at(inverse_gaussian_distribution(m, l), x),
                 survival_at(inverse_gaussian_distribution(c * m, c * l), c * x), 1e-9);
}
// Tends to a Levy law for a large mean, and its reciprocal is known: P(1/X) by the density of X.
auto extreme_values_join(double z, double s) -> Verdict {
    // The Gumbel law is the limit of shape 0, and the difference is of the order of the shape.
    return agree(cdf_at(generalized_extreme_value_distribution(0.0, 1.0, s), z), cdf_at(gumbel_distribution(0.0, 1.0), z),
                 4.0 * std::abs(s) * (1.0 + z * z) * (1.0 + std::exp(-z)) + 1e-14, 1.0);
}
auto frechet_is_extreme_value(double a, double c, double p) -> Verdict {
    const auto f = frechet_distribution(a, c);
    const auto x = f.and_then([p](const Distribution& d) { return d.quantile(p); });
    return x ? agree(cdf_at(generalized_extreme_value_distribution(c, c / a, 1.0 / a), *x), p, 1e-9) : fuzz::skip();
}
auto weibull_is_a_power(double k, double x) -> Verdict {
    return agree(survival_at(weibull_distribution(k, 1.0), x), survival_at(exponential_distribution(1.0), std::pow(x, k)),
                 1e-12 * (1.0 + std::pow(x, k) * (1.0 + k)));
}
// Kumaraswamy(1, b) is beta(1, b), and with b = 1 it is beta(a, 1).
auto kumaraswamy_and_beta(double a, double x) -> Verdict {
    if (auto v = compared(agree(survival_at(kumaraswamy_distribution(1.0, a), x), survival_at(beta_distribution(1.0, a), x), 1e-10))) {
        return v;
    }
    return agree(cdf_at(kumaraswamy_distribution(a, 1.0), x), cdf_at(beta_distribution(a, 1.0), x), 1e-10);
}

// --- Fits ---

auto data() -> fuzz::Domain<std::vector<double>> { return fuzz::vectors_of(magnitudes(-1.0, 1.0), 2, 12); }

auto fit_is_a_maximum(const std::vector<double>& x, double u, double v) -> Verdict {
    const auto better = [&](FitFamily family, std::span<const double> values,
                            const std::function<Made(double, double)>& make) -> Verdict {
        const auto best = fit_distribution(family, values);
        if (!best) {
            return fuzz::pass();
        }
        const auto p = best->parameters();
        const auto top = best->log_likelihood(values);
        const auto near = make(p.front() * u, p.back() * v).and_then([&](const Distribution& d) {
            return d.log_likelihood(values);
        });
        return !top || (near && *near > *top + 1e-9 * (1.0 + std::abs(*top)))
                   ? Verdict{std::format("{} is not the maximum: {} against {}", best->to_string(), top.value_or(-kInf),
                                         near.value_or(-kInf))}
                   : fuzz::pass();
    };
    const std::vector<double> unit = x | std::views::transform([](double t) { return t / 11.0; }) |
                                     std::ranges::to<std::vector>();
    for (const Verdict& verdict : {better(FitFamily::gamma, x, gamma_distribution),
                                   better(FitFamily::weibull, x, weibull_distribution),
                                   better(FitFamily::gumbel, x, gumbel_distribution),
                                   better(FitFamily::normal, x, normal_distribution),
                                   better(FitFamily::lognormal, x, lognormal_distribution),
                                   better(FitFamily::laplace, x, laplace_distribution),
                                   better(FitFamily::inverse_gaussian, x, inverse_gaussian_distribution),
                                   better(FitFamily::beta, unit, beta_distribution)}) {
        if (verdict) {
            return verdict;
        }
    }
    return fuzz::pass();
}

// --- Several variables ---

struct Pair {  // a covariance matrix in 2 dimensions by deviations and correlation
    double a;
    double b;
    double r;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("Pair{{{}, {}, {}}}", a, b, r); }
    [[nodiscard]] auto make(double m1, double m2) const -> Result<MultivariateNormal> {
        return MultivariateNormal::make({m1, m2}, {{a * a, r * a * b}, {r * a * b, b * b}});
    }
};
auto pairs() -> fuzz::Domain<Pair> {
    return {.draw = [](Source& s) {
        return Pair{draw_scale(s), draw_scale(s), reals(-0.99, 0.99).draw(s)};
    }};
}

// f(x, y) = f(x) f(y | x).
auto normal_factors(const Pair& c, double x, double y) -> Verdict {
    const auto d = c.make(0.5, -1.0);
    if (!d) {
        return "refused a covariance";
    }
    const std::vector<double> at{0.5 + c.a * x, -1.0 + c.b * y};
    const auto product = d->marginal(0).and_then([&](const Distribution& first) {
        return first.log_density(at.front()).and_then([&](double u) {
            return normal_distribution(-1.0 + c.r * c.b * x, c.b * std::sqrt((1.0 - c.r) * (1.0 + c.r)))
                .and_then([&](const Distribution& second) { return second.log_density(at.back()); })
                .transform([u](double v) { return u + v; });
        });
    });
    if (auto v = compared(agree(d->log_density(at), product, 1e-9, 1.0 + std::abs(product.value_or(0.0))))) {
        return v;
    }
    const double determinant = c.a * c.a * c.b * c.b * (1.0 - c.r) * (1.0 + c.r);
    const double half_square = 0.5 * d->mahalanobis_squared(at).value_or(0.0);
    if (half_square > 600.0) {
        return fuzz::pass();  // the density is next to the smallest doubles
    }
    if (auto v = compared(agree(d->density(at), std::exp(-half_square) / (2.0 * std::numbers::pi * std::sqrt(determinant)), 1e-9))) {
        return v;
    }
    return agree(d->entropy(), 1.0 + std::log(2.0 * std::numbers::pi) + 0.5 * std::log(determinant), 1e-10, 1.0);
}

// Cutting a box in two, and exchanging the coordinates.
auto boxes_add_up(const Pair& c, double x, double y, double z) -> Verdict {
    const auto d = c.make(0.0, 0.0);
    const Pair turned{c.b, c.a, c.r};
    const auto e = turned.make(0.0, 0.0);
    if (!d || !e) {
        return "refused a covariance";
    }
    std::array cuts{x, y, z};
    std::ranges::sort(cuts);
    const auto [low, middle, high] = cuts;
    const auto box = [&](double from, double to) {
        const std::vector lower{from * c.a, -0.3 * c.b};
        const std::vector upper{to * c.a, 1.7 * c.b};
        return d->box_probability(lower, upper);
    };
    const auto sum = box(low, middle).and_then([&](double u) {
        return box(middle, high).transform([u](double v) { return u + v; });
    });
    if (auto v = compared(agree(box(low, high), sum, 1e-10))) {
        return "two halves: " + *v;
    }
    const std::vector lower{-0.3 * c.b, low * c.a};
    const std::vector upper{1.7 * c.b, high * c.a};
    return agree(box(low, high), e->box_probability(lower, upper), 1e-10);
}

auto dirichlet_of_two_is_beta(double a, double b, double x) -> Verdict {
    const auto d = DirichletDistribution::make({a, b});
    if (!d) {
        return "refused";
    }
    const std::vector at{x, 1.0 - x};
    if (auto v = compared(agree(d->density(at), density_at(beta_distribution(a, b), x), 1e-10))) {
        return v;
    }
    if (auto v = compared(agree(d->log_density(at), density_at(d->marginal(0), x).transform([](double f) { return std::log(f); }),
                       1e-10, 1.0))) {
        return v;
    }
    return agree(d->entropy(), with(beta_distribution(a, b), [](const Distribution& v) { return v.entropy(); }), 1e-9, 1.0);
}

auto multinomial_of_two_is_binomial(int n, int k, double p) -> Verdict {
    const auto d = MultinomialDistribution::make(n, {p, 1.0 - p});
    if (!d || k > n) {
        return fuzz::skip();
    }
    const std::vector<std::int64_t> counts{k, n - k};
    if (auto v = compared(agree(d->mass(counts), density_at(binomial_distribution(n, p), k), 1e-12))) {
        return v;
    }
    return agree(d->log_mass(counts).transform([](double v) { return std::exp(v); }), density_at(d->marginal(0), k), 1e-11);
}

// The rows of a multinomial covariance add to 0, and so do those of a Dirichlet covariance.
auto covariances_vanish(double a, double b, double c) -> Verdict {
    const double sum = a + b + c;
    const auto dirichlet = DirichletDistribution::make({a, b, c});
    const auto votes = MultinomialDistribution::make(10, {a / sum, b / sum, 1.0 - a / sum - b / sum});
    if (!dirichlet || !votes) {
        return fuzz::skip();
    }
    for (const auto& rows : {dirichlet->covariance(), votes->covariance()}) {
        for (const auto& row : rows) {
            const double total = std::ranges::fold_left(row, 0.0, std::plus<>{});
            if (std::abs(total) > 1e-14) {
                return std::format("a row adds to {}", total);
            }
        }
    }
    Rng rng = Rng::seeded(3);
    const auto point = dirichlet->sample(rng);
    const auto counts = votes->sample(rng);
    const double whole = std::ranges::fold_left(point, 0.0, std::plus<>{}) +
                         std::ranges::fold_left(dirichlet->mean(), 0.0, std::plus<>{}) +
                         std::ranges::fold_left(votes->mean(), 0.0, std::plus<>{});
    return std::abs(whole - 12.0) < 1e-12 && counts && std::ranges::fold_left(*counts, 0, std::plus<>{}) == votes->trials() &&
                   dirichlet->concentration().size() == votes->probabilities().size()
               ? fuzz::pass()
               : Verdict{"samples or means do not add up"};
}

auto normal_samples(const Pair& c, std::int64_t seed) -> Verdict {
    const auto d = c.make(3.0, 4.0);
    if (!d || d->covariance().front().front() != c.a * c.a || d->mean() != std::vector{3.0, 4.0}) {
        return "the parameters changed";
    }
    Rng one = Rng::seeded(static_cast<std::uint64_t>(seed));
    Rng two = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto x = d->sample(one);
    return x == d->sample(two) && d->mahalanobis_squared(x).value_or(kInf) < 100.0 ? fuzz::pass() : Verdict{"a bad variate"};
}

auto small(int lo, int hi) -> fuzz::Domain<int> {
    return mapped(integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}
auto any_shape() -> fuzz::Domain<double> { return or_any(magnitudes(-3.0, 6.0)); }
auto any_place() -> fuzz::Domain<double> { return or_any(reals(-50.0, 50.0)); }
auto any_scale() -> fuzz::Domain<double> { return or_any(magnitudes(-10.0, 10.0)); }
auto any_share() -> fuzz::Domain<double> { return or_any(reals(0.0, 1.0)); }
auto any_count() -> fuzz::Domain<std::int64_t> { return or_any(integers(-2, 1000)); }

// A factory is judged by what the distribution answers: two tails, a quantile and a density.
template <class F>
auto answers(F& factory) {
    return [&factory](const auto&... args) -> Result<std::vector<double>> {
        return factory(args...).and_then([](const Distribution& d) -> Result<std::vector<double>> {
            std::vector<double> out;
            for (const auto& v : {d.quantile(0.3), d.survival_quantile(1e-9), d.cdf(0.7), d.survival(2.0), d.density(1.5)}) {
                if (!v) {
                    return std::unexpected(v.error());
                }
                out.push_back(*v);
            }
            return out;
        });
    };
}

}  // namespace

auto main() -> int {
    using Numbers = std::vector<double>;
    return fuzz::Suite("fuzz: nimblecas.distributions", 150)
        .function("normal_distribution", answers(normal_distribution), any_place(), any_scale())
        .function("lognormal_distribution", answers(lognormal_distribution), any_place(), any_shape())
        .function("uniform_distribution", answers(uniform_distribution), any_place(), any_place())
        .function("exponential_distribution", answers(exponential_distribution), any_scale())
        .function("gamma_distribution", answers(gamma_distribution), any_shape(), any_scale())
        .function("inverse_gamma_distribution", answers(inverse_gamma_distribution), any_shape(), any_scale())
        .function("beta_distribution", answers(beta_distribution), any_shape(), any_shape())
        .function("chi_squared_distribution", answers(chi_squared_distribution), any_shape())
        .function("noncentral_chi_squared_distribution", answers(noncentral_chi_squared_distribution), any_shape(),
                  or_any(magnitudes(-3.0, 3.0)))
        .function("chi_distribution", answers(chi_distribution), any_shape())
        .function("student_t_distribution", answers(student_t_distribution), any_shape())
        .function("noncentral_t_distribution", answers(noncentral_t_distribution), or_any(magnitudes(-0.3, 6.0)),
                  or_any(reals(-100.0, 100.0)))
        .function("f_distribution", answers(f_distribution), any_shape(), any_shape())
        .function("weibull_distribution", answers(weibull_distribution), any_shape(), any_scale())
        .function("gumbel_distribution", answers(gumbel_distribution), any_place(), any_scale())
        .function("frechet_distribution", answers(frechet_distribution), any_shape(), any_scale(), any_place())
        .function("generalized_extreme_value_distribution", answers(generalized_extreme_value_distribution), any_place(),
                  any_scale(), or_any(reals(-3.0, 3.0)))
        .function("generalized_pareto_distribution", answers(generalized_pareto_distribution), any_place(), any_scale(),
                  or_any(reals(-3.0, 3.0)))
        .function("pareto_distribution", answers(pareto_distribution), any_scale(), any_shape())
        .function("cauchy_distribution", answers(cauchy_distribution), any_place(), any_scale())
        .function("laplace_distribution", answers(laplace_distribution), any_place(), any_scale())
        .function("logistic_distribution", answers(logistic_distribution), any_place(), any_scale())
        .function("rayleigh_distribution", answers(rayleigh_distribution), any_scale())
        .function("maxwell_distribution", answers(maxwell_distribution), any_scale())
        .function("rice_distribution", answers(rice_distribution), or_any(magnitudes(-10.0, 3.0)), any_scale())
        .function("triangular_distribution", answers(triangular_distribution), or_any(reals(-50.0, 0.0)),
                  or_any(reals(0.0, 1.0)), or_any(reals(1.0, 50.0)))
        .function("arcsine_distribution", answers(arcsine_distribution), any_place(), any_place())
        .function("von_mises_distribution", answers(von_mises_distribution), any_place(), or_any(magnitudes(-5.0, 6.0)))
        .function("kumaraswamy_distribution", answers(kumaraswamy_distribution), any_shape(), any_shape())
        .function("inverse_gaussian_distribution", answers(inverse_gaussian_distribution), or_any(magnitudes(-1.0, 1.0)),
                  or_any(magnitudes(-1.0, 4.0)))
        .function("levy_distribution", answers(levy_distribution), any_place(), any_scale())
        .function("bernoulli_distribution", answers(bernoulli_distribution), any_share())
        .function("binomial_distribution", answers(binomial_distribution), any_count(), any_share())
        .function("poisson_distribution", answers(poisson_distribution), or_any(magnitudes(-9.0, 9.0)))
        .function("geometric_distribution", answers(geometric_distribution), any_share())
        .function("negative_binomial_distribution", answers(negative_binomial_distribution), any_shape(), any_share())
        .function("hypergeometric_distribution", answers(hypergeometric_distribution), or_any(integers(100, 1000)),
                  or_any(integers(-1, 100)), or_any(integers(-1, 100)))
        .function("discrete_uniform_distribution", answers(discrete_uniform_distribution), any_count(), any_count())
        .function("logarithmic_distribution", answers(logarithmic_distribution), any_share())
        .function("zeta_distribution", answers(zeta_distribution), or_any(magnitudes(0.0, 3.0)))
        .function("beta_binomial_distribution", answers(beta_binomial_distribution), any_count(), any_shape(), any_shape())
        .function("skellam_distribution", answers(skellam_distribution), or_any(magnitudes(-6.0, 3.0)),
                  or_any(magnitudes(-6.0, 3.0)))
        .function("truncated_distribution",
                  [](const Distribution& d, double a, double b) {
                      return truncated_distribution(d, a, b).and_then([](const Distribution& v) { return v.cdf(0.5); });
                  },
                  distributions(), any_place(), any_place())
        .function("mixture_distribution",
                  [](const Numbers& w, const Distribution& a, const Distribution& b) {
                      return mixture_distribution(w, std::vector{a, b}).and_then([](const Distribution& v) {
                          return v.quantile(0.4);
                      });
                  },
                  fuzz::vectors_of(or_any(reals(0.0, 5.0)), 1, 3), continuous(), distributions())
        .function("affine_distribution",
                  [](const Distribution& d, double a, double b) {
                      return affine_distribution(d, a, b).and_then([](const Distribution& v) { return v.quantile(0.4); });
                  },
                  distributions(), any_place(), any_place())
        .function("order_statistic_distribution",
                  [](const Distribution& d, std::int64_t k, std::int64_t n) {
                      return order_statistic_distribution(d, k, n).and_then([](const Distribution& v) {
                          return v.quantile(0.4);
                      });
                  },
                  distributions(), or_any(integers(1, 5)), or_any(integers(1, 50)))
        .function("empirical_distribution",
                  [](const Numbers& x) {
                      return empirical_distribution(x).and_then([](const Distribution& d) { return d.quantile(0.4); });
                  },
                  fuzz::vectors_of(or_any(reals(-5.0, 5.0)), 0, 4))
        .function("finite_distribution",
                  [](const Numbers& x, const Numbers& w) {
                      return finite_distribution(x, w).and_then([](const Distribution& d) { return d.variance(); });
                  },
                  fuzz::vectors_of(or_any(reals(-5.0, 5.0)), 2, 3), fuzz::vectors_of(or_any(reals(0.0, 5.0)), 2, 3))
        .function("fit_distribution",
                  [](int family, const Numbers& x) {
                      return fit_distribution(static_cast<FitFamily>(family), x).transform([](const Distribution& d) {
                          return d.parameters();
                      });
                  },
                  small(0, 14), fuzz::vectors_of(or_any(reals(0.0, 5.0)), 0, 6))
        .function("MultivariateNormal", [](double a, double b, double c, double x) {
                      return MultivariateNormal::make({0.0, 1.0}, {{a, b}, {b, c}}).and_then([x](const auto& d) {
                          const std::vector at{x, 1.0};
                          return d.log_density(at);
                      });
                  }, any_scale(), any_place(), any_scale(), any_place())
        .function("DirichletDistribution", [](double a, double b, double x) {
                      return DirichletDistribution::make({a, b}).and_then([x](const auto& d) {
                          const std::vector at{x, 1.0 - x};
                          return d.density(at);
                      });
                  }, any_shape(), any_shape(), any_share())
        .function("MultinomialDistribution", [](std::int64_t n, std::int64_t k, double p) {
                      return MultinomialDistribution::make(n, {p, 1.0 - p}).and_then([=](const auto& d) {
                          const std::vector<std::int64_t> at{k, n - k};
                          return d.mass(at);
                      });
                  }, or_any(integers(0, 50)), integers(-1, 50), any_share())
        // Laws.
        .law("tails_add_to_one", tails_add_to_one, distributions(), probabilities())
        .law("cdf_rises", cdf_rises, distributions(), reals(-60.0, 60.0), reals(-60.0, 60.0))
        .law("limits_of_the_cdf", limits_of_the_cdf, distributions())
        .law("quantile_inverts", quantile_inverts, distributions(), probabilities(),
             fuzz::one_of(std::vector<bool>{false, true}))
        .law("density_is_the_derivative", density_is_the_derivative, continuous(), inner())
        .law("masses_are_steps", masses_are_steps, discrete(), reals(0.0, 1.0))
        .law("survival_is_a_sum", survival_is_a_sum, discrete(), reals(0.0, 1.0))
        .law("moments_match_expectations", moments_match_expectations, distributions())
        .law("entropy_is_an_expectation", entropy_is_an_expectation, continuous())
        .law("mode_is_the_top", mode_is_the_top, distributions(), reals(0.0, 1.0))
        .law("hazard_is_a_ratio", hazard_is_a_ratio, distributions(), inner())
        .law("logarithms_agree", logarithms_agree, distributions(), probabilities())
        .law("variates_are_in_the_support", variates_are_in_the_support, distributions(), integers(0, 1'000'000))
        .law("reflection", reflection, distributions(), inner())
        .law("truncation_is_conditioning", truncation_is_conditioning, distributions(), inner(), inner())
        .law("order_statistics_add_up", order_statistics_add_up, distributions(), inner(), small(1, 6))
        .law("shape_has_no_scale", shape_has_no_scale, magnitudes(-0.5, 1.9), magnitudes(-250.0, 250.0), small(0, 6))
        .law("entropy_of_a_share", entropy_of_a_share, magnitudes(-2.9, 8.6), magnitudes(-2.9, 8.6))
        .law("rare_successes", rare_successes, small(1, 6), magnitudes(-11.0, -1.0), magnitudes(-2.0, 2.0))
        .law("mixture_is_linear", mixture_is_linear, continuous(), continuous(), reals(0.01, 0.99), inner())
        .law("gamma_recurrence", gamma_recurrence, magnitudes(-2.5, 3.0), magnitudes(-3.0, 3.0))
        .law("beta_recurrence", beta_recurrence, magnitudes(-2.5, 2.0), magnitudes(-2.5, 2.0), reals(0.001, 0.999))
        .law("t_and_f", t_and_f, magnitudes(-1.0, 4.0), magnitudes(-3.0, 4.0))
        .law("central_t", central_t, magnitudes(-0.3, 5.0), magnitudes(-3.0, 2.0))
        .law("noncentral_t_reflects", noncentral_t_reflects, magnitudes(-0.3, 4.0), reals(-30.0, 30.0), reals(-40.0, 40.0))
        .law("square_of_a_normal", square_of_a_normal, reals(0.0, 30.0), magnitudes(-3.0, 3.0))
        .law("noncentral_degrees", noncentral_degrees, magnitudes(-2.0, 2.0), magnitudes(-2.0, 3.0), magnitudes(-2.0, 3.0))
        .law("inverse_gaussian_scales", inverse_gaussian_scales, magnitudes(-1.0, 1.0), magnitudes(-1.0, 3.0),
             magnitudes(-1.0, 2.0), magnitudes(-5.0, 5.0))
        .law("extreme_values_join", extreme_values_join, reals(-4.0, 20.0), magnitudes(-300.0, -4.0, true))
        .law("frechet_is_extreme_value", frechet_is_extreme_value, magnitudes(-1.0, 2.0), magnitudes(-3.0, 3.0), inner())
        .law("weibull_is_a_power", weibull_is_a_power, magnitudes(-1.0, 1.0), magnitudes(-1.0, 1.0))
        .law("kumaraswamy_and_beta", kumaraswamy_and_beta, magnitudes(-2.0, 2.0), reals(0.001, 0.999))
        .law("fit_is_a_maximum", fit_is_a_maximum, data(), reals(0.9, 1.1), reals(0.9, 1.1))
        .law("normal_factors", normal_factors, pairs(), reals(-6.0, 6.0), reals(-6.0, 6.0))
        .law("boxes_add_up", boxes_add_up, pairs(), reals(-6.0, 6.0), reals(-6.0, 6.0), reals(-6.0, 6.0))
        .law("dirichlet_of_two_is_beta", dirichlet_of_two_is_beta, magnitudes(-1.0, 2.0), magnitudes(-1.0, 2.0),
             reals(0.01, 0.99))
        .law("multinomial_of_two_is_binomial", multinomial_of_two_is_binomial, small(0, 200), small(0, 200), reals(0.0, 1.0))
        .law("covariances_vanish", covariances_vanish, magnitudes(-1.0, 1.0), magnitudes(-1.0, 1.0), magnitudes(-1.0, 1.0))
        .law("normal_samples", normal_samples, pairs(), integers(0, 1'000'000))
        .run();
}
