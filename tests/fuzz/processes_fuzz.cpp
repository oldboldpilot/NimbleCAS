// Fuzz tests for nimblecas.processes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.rng;
import nimblecas.processes;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::agree;
using fuzz::integers;
using fuzz::magnitudes;
using fuzz::reals;
using fuzz::Source;
using fuzz::Verdict;
using Values = std::vector<double>;

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto known(const Result<double>& r) -> double { return r.value_or(kNan); }
auto when(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string{what}}; }
// One comparison of several, where both sides must have a value.
auto same(std::string_view what, const Result<double>& a, const Result<double>& b, double tolerance, double scale) -> Verdict {
    if (!a || !b) {
        return Verdict{std::format("{}: refused", what)};
    }
    const Verdict v = agree(a, b, tolerance, scale);
    return v ? Verdict{std::format("{}: {}", what, *v)} : fuzz::pass();
}
auto near(std::string_view what, const Result<double>& a, const Result<double>& b, double tolerance) -> Verdict {
    return same(what, a, b, tolerance, std::max({std::abs(a.value_or(0.0)), std::abs(b.value_or(0.0)), 1e-290}));
}
auto all_of(std::initializer_list<Verdict> verdicts) -> Verdict {
    const auto bad = std::ranges::find_if(verdicts, [](const Verdict& v) { return v.has_value(); });
    return bad == verdicts.end() ? fuzz::pass() : *bad;
}
auto of(const Result<Distribution>& d, auto f) -> Result<double> {
    return d.and_then([&](const Distribution& v) -> Result<double> { return f(v); });
}
auto cdf_of(const Result<Distribution>& d, double x) -> Result<double> {
    return of(d, [x](const Distribution& v) { return v.cdf(x); });
}

// The composite Simpson rule on smooth functions, independent of the quadrature in the module.
auto simpson(const std::function<double(double)>& f, double a, double b, int halves) -> double {
    const double h = (b - a) / (2.0 * halves);
    double sum = f(a) + f(b);
    for (int i = 1; i < 2 * halves; ++i) {
        sum += (i % 2 == 1 ? 4.0 : 2.0) * f(a + i * h);
    }
    return sum * h / 3.0;
}

// --- Counting ---

auto poisson_counts(double rate, double t, std::int64_t n, double p) -> Verdict {
    const auto x = PoissonProcess::make(rate);
    if (!x) {
        return "refused";
    }
    const auto count = x->count(t);
    const auto few = cdf_of(count, static_cast<double>(n - 1));
    // Given N(t) = m, summed over m, the count up to p t is that of the process.
    const double m = static_cast<double>(n);
    double sum = 0.0;
    for (std::int64_t k = n; k < n + 200; ++k) {
        sum += known(of(count, [k](const auto& d) { return d.density(static_cast<double>(k)); })) *
               known(of(x->count_given(p * t, t, k), [m](const auto& d) { return d.density(m); }));
    }
    const auto joined = x->thinned(p).and_then([&](const auto& a) {
        return x->thinned(1.0 - p).and_then([&](const auto& b) { return a.merged(b); });
    }).transform([](const auto& y) { return y.rate(); });
    return all_of({same("an arrival is a count", of(x->arrival(n), [t](const auto& d) { return d.survival(t); }), few, 1e-11, 1.0),
                   same("conditioning", sum, of(x->count(p * t), [m](const auto& d) { return d.density(m); }), 1e-11, 1.0),
                   near("thinning and merging", joined, rate, 1e-14)});
}
auto constant_rate(double rate, double from, double length, std::int64_t n) -> Verdict {
    const auto x = InhomogeneousPoisson::make([rate](double) { return rate; });
    const auto y = InhomogeneousPoisson::make([rate, from](double t) { return t < from ? rate : 3.0 * rate; }, {from});
    const auto plain = PoissonProcess::make(rate);
    if (!x || !y || !plain) {
        return "refused";
    }
    return all_of({near("mean", x->mean_count(from, from + length), rate * length, 1e-12),
                   near("a step", y->mean_count(0.0, from + length), rate * (from + 3.0 * length), 1e-12),
                   near("arrival", x->arrival_cdf(n, length), cdf_of(plain->arrival(n), length), 1e-11),
                   near("count", cdf_of(x->count(from, from + length), 2.0), cdf_of(plain->count(length), 2.0), 1e-11)});
}
auto arrivals_are_ordered(double rate, double horizon, std::int64_t seed) -> Verdict {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto x = PoissonProcess::make(rate).and_then([&](const auto& p) { return p.arrivals(horizon, rng); });
    const auto y = InhomogeneousPoisson::make([rate](double t) { return rate * std::exp(-t); }).and_then([&](const auto& p) {
        return p.arrivals(horizon, rate, rng);
    });
    const auto right = [horizon](const Values& v) {
        return std::ranges::is_sorted(v) && std::ranges::all_of(v, [&](double t) { return t >= 0.0 && t <= horizon; });
    };
    return when(x && y && right(*x) && right(*y), "arrivals out of order or outside");
}
auto compound_masses(double rate, double t, double p, std::int64_t k) -> Verdict {
    // Bernoulli jumps thin the process; then the sum is Poisson.
    const auto x = bernoulli_distribution(p).and_then([&](const auto& d) { return CompoundPoisson::make(rate, d); });
    const auto direct = poisson_distribution(rate * t * p);
    const auto masses = x.and_then([&](const auto& c) { return c.masses(t, static_cast<std::size_t>(k + 1)); });
    if (!x || !masses) {
        return "refused";
    }
    const auto at = static_cast<double>(k);
    return all_of({same("mass", masses->back(), of(direct, [at](const auto& d) { return d.density(at); }), 1e-12, 1.0),
                   same("cdf", x->cdf(t, at), cdf_of(direct, at), 1e-11, 1.0),
                   near("mean", x->mean(t), rate * t * p, 1e-13), near("variance", x->variance(t), rate * t * p, 1e-13)});
}
auto renewal_laws(double shape, double scale, double t) -> Verdict {
    // A Weibull wait of shape 1 is exponential; an integer shape of the gamma wait has a closed form.
    const auto erlang = gamma_distribution(2.0, scale).and_then([&](const auto& d) { return renewal_function(d, t); });
    const double s = t / scale;
    const auto by_equation = weibull_distribution(1.0, scale).and_then([&](const auto& d) { return renewal_function(d, t); });
    const auto law = gamma_distribution(shape, scale);
    // m >= F, and m >= t / mean - 1 (Wald).
    const double m = known(of(law, [t](const auto& d) { return renewal_function(d, t); }));
    return all_of({near("two phases", erlang, 0.5 * s + 0.25 * std::expm1(-2.0 * s), s < 0.01 ? 1e-7 : 1e-11), near("the renewal equation", by_equation, s, 1e-6),
                   when(m >= known(cdf_of(law, t)) * (1.0 - 1e-12) && m >= s / shape - 1.0 - 1e-9, "below a bound")});
}
auto renewal_tends(double shape, double scale) -> Verdict {
    const auto law = gamma_distribution(shape, scale);
    const double t = 60.0 * shape * scale;
    return near("the asymptote", of(law, [t](const auto& d) { return renewal_function(d, t); }),
                of(law, [t](const auto& d) { return renewal_asymptote(d, t); }), 1e-6);
}

struct Rates {
    Values births;
    Values deaths;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("Rates{{{}, {}}}", births, deaths); }
};
auto rates() -> fuzz::Domain<Rates> {
    return {.draw = [](Source& s) {
        const std::size_t n = 1 + s.below(5);
        Rates r;
        for (std::size_t i = 0; i < n; ++i) {
            r.births.push_back(magnitudes(-1.0, 1.0).draw(s));
            r.deaths.push_back(magnitudes(-1.0, 1.0).draw(s));
        }
        return r;
    }};
}
auto chain_laws(const Rates& r, double s, double t, std::int64_t from) -> Verdict {
    const auto x = BirthDeathChain::make(r.births, r.deaths);
    if (!x) {
        return "refused";
    }
    const std::size_t n = x->size();
    const std::size_t start = static_cast<std::size_t>(from) % n;
    const auto first = x->transient(start, s);
    const auto whole = x->transient(start, s + t);
    if (!first || !whole) {
        return "refused";
    }
    Values joined(n, 0.0);
    Values kept(n, 0.0);
    const Values balance = x->stationary();
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = x->transient(i, t).value_or(Values(n, kNan));
        for (const auto& [a, b, p] : std::views::zip(joined, kept, row)) {
            a += first->at(i) * p;
            b += balance.at(i) * p;
        }
    }
    const auto apart = [](const Values& a, const Values& b) {
        return std::ranges::fold_left(std::views::zip_transform([](double u, double v) { return std::abs(u - v); }, a, b), 0.0, std::plus<>{});
    };
    // The mean times there and back, with the next step conditioned on.
    const double there = known(x->mean_hitting_time(0, n - 1));
    double sum = 0.0;
    for (std::size_t i = 1; i < n; ++i) {
        sum += known(x->mean_hitting_time(i - 1, i));
    }
    return all_of({when(apart(joined, *whole) < 1e-11, "Chapman-Kolmogorov"), when(apart(kept, balance) < 1e-11, "the equilibrium moves"),
                   when(std::abs(std::ranges::fold_left(*whole, 0.0, std::plus<>{}) - 1.0) < 1e-12, "the total"),
                   near("hitting times add up", there, sum, 1e-12)});
}
auto chain_is_harmonic(const Rates& r) -> Verdict {
    const auto x = BirthDeathChain::make(r.births, r.deaths);
    if (!x) {
        return "refused";
    }
    const std::size_t top = x->size() - 1;
    for (std::size_t i = 1; i < top; ++i) {
        const double up = r.births.at(i);
        const std::size_t before = i - 1;
        const double down = r.deaths.at(before);
        const double mean = (up * known(x->up_probability(0, i + 1, top)) + down * known(x->up_probability(0, before, top))) / (up + down);
        const double time = (1.0 + up * known(x->mean_hitting_time(i + 1, 0)) + down * known(x->mean_hitting_time(before, 0))) / (up + down);
        if (auto v = all_of({near("the probability is not harmonic", x->up_probability(0, i, top), mean, 1e-12),
                             near("the time downwards", x->mean_hitting_time(i, 0), time, 1e-12)})) {
            return v;
        }
    }
    return when(x->up_probability(0, 0, top) == 0.0 && std::abs(known(x->up_probability(0, top, top)) - 1.0) < 1e-13, "the ends");
}

auto offspring() -> fuzz::Domain<Values> {
    return {.draw = [](Source& s) {
        Values p(2 + s.below(4));
        std::ranges::generate(p, [&] { return s.chance(0.2) ? 0.0 : reals(0.0, 1.0).draw(s); });
        p.front() += 0.1;
        const double total = std::ranges::fold_left(p, 0.0, std::plus<>{});
        std::ranges::transform(p, p.begin(), [total](double v) { return v / total; });
        return p;
    }};
}
auto branching_laws(const Values& p, std::int64_t n) -> Verdict {
    const auto x = BranchingProcess::make(p);
    if (!x) {
        return "refused";
    }
    const auto count = static_cast<std::size_t>(std::pow(p.size() - 1, n)) + 1;
    const auto masses = x->generation_masses(n, std::min<std::size_t>(count, 600));
    const double q = known(x->extinction_probability());
    if (!masses) {
        return "refused";
    }
    double at = 0.0;
    double image = 0.0;
    double power = 1.0;
    double mean = 0.0;
    double second = 0.0;
    for (const double v : p) {
        image += v * power;
        power *= q;
    }
    for (const double v : *masses) {
        mean += v * at;
        second += v * at * at;
        at += 1.0;
    }
    const double m = x->offspring_mean();
    const auto family = x->family_masses(1200).value_or(Values{kNan});
    // E of the family size is 1 / (1 - m) below criticality, where its law is short.
    double size = 0.0;
    double k = 0.0;
    for (const double v : family) {
        size += v * k;
        k += 1.0;
    }
    return all_of({near("extinction is a fixed point", q, image, 1e-13), when(m <= 1.0 - 1e-12 ? q == 1.0 : (m > 1.0 + 1e-12 ? q < 1.0 : true), "criticality"),
                   near("extinct by", x->extinct_by(n), masses->front(), 1e-12),
                   when(known(x->extinct_by(n)) <= q * (1.0 + 1e-13), "extinction decreases"),
                   count <= 600 ? near("mean", x->mean(n), mean, 1e-11) : fuzz::pass(),
                   count <= 600 ? same("variance", x->variance(n), second - mean * mean, 1e-10, 1.0 + second) : fuzz::pass(),
                   m < 0.7 ? near("family size", size, 1.0 / (1.0 - m), 1e-6) : fuzz::pass(),
                   when(x->offspring_variance() >= 0.0, "a negative variance")});
}

// --- Walks ---

auto walk_laws(double p, std::int64_t n, std::int64_t k) -> Verdict {
    const auto x = SimpleWalk::make(p);
    const auto mirror = SimpleWalk::make(1.0 - p);
    if (!x || !mirror) {
        return "refused";
    }
    double hits = 0.0;
    double renewal = 0.0;
    for (std::int64_t i = 0; i <= n; ++i) {
        hits += known(x->hitting_mass(k, i));
        renewal += i > 0 ? known(x->first_return_mass(i)) * known(x->position_mass(n - i, 0)) : 0.0;
    }
    const double step = n == 0 ? (k == 0 ? 1.0 : 0.0)
                               : p * known(x->position_mass(n - 1, k - 1)) + (1.0 - p) * known(x->position_mass(n - 1, k + 1));
    return all_of({same("hits add up", x->hitting_cdf(k, n), hits, 1e-12, 1.0), same("one step", x->position_mass(n, k), step, 1e-13, 1.0),
                   n > 0 ? same("returns", x->position_mass(n, 0), renewal, 1e-12, 1.0) : fuzz::pass(),
                   same("reflection", x->hitting_cdf(k, n), mirror->hitting_cdf(-k, n), 1e-12, 1.0),
                   when(known(x->hitting_cdf(k, n)) <= known(x->hitting_probability(k)) + 1e-13, "more by a time than ever"),
                   when(known(x->maximum_survival(n, k)) >= known(x->hitting_cdf(k, n)) - 1e-15 || k < 0, "the maximum"),
                   near("the return", x->return_probability(), p * known(x->hitting_probability(-1)) + (1.0 - p) * known(x->hitting_probability(1)), 1e-13)});
}
auto ruin_laws(double p, std::int64_t top, double where) -> Verdict {
    const auto start = 1 + static_cast<std::int64_t>(where * static_cast<double>(top - 2));
    const auto x = SimpleWalk::make(p);
    const auto mirror = SimpleWalk::make(1.0 - p);
    if (!x || !mirror) {
        return "refused";
    }
    const double mean = p * known(x->ruin_probability(start + 1, top)) + (1.0 - p) * known(x->ruin_probability(start - 1, top));
    const double time = 1.0 + p * known(x->mean_duration(start + 1, top)) + (1.0 - p) * known(x->mean_duration(start - 1, top));
    return all_of({near("ruin is harmonic", x->ruin_probability(start, top), mean, 1e-10),
                   near("duration", x->mean_duration(start, top), time, 1e-10),
                   same("the other end", known(x->ruin_probability(start, top)) + known(mirror->ruin_probability(top - start, top)), 1.0, 1e-13, 1.0)});
}
auto paths_step(double p, std::int64_t n, std::int64_t seed) -> Verdict {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto path = SimpleWalk::make(p).transform([&](const auto& x) { return x.path(static_cast<std::size_t>(n), rng); });
    return when(path && path->size() == static_cast<std::size_t>(n) + 1 && path->front() == 0 &&
                    std::ranges::all_of(std::views::zip(*path, *path | std::views::drop(1)), [](const auto& pair) {
                        return std::abs(std::get<0>(pair) - std::get<1>(pair)) == 1;
                    }), "a step that is not 1");
}
auto adjusted(double mean, double deviation, double rate) -> Verdict {
    const auto normal = normal_distribution(-mean, deviation).and_then(adjustment_coefficient);
    // An exponential claim less a constant premium c: r / rate = 1 - exp(-r c).
    const double c = (1.0 + mean) / rate;
    const auto claim = exponential_distribution(rate).and_then([c](const auto& d) { return affine_distribution(d, 1.0, -c); });
    const auto r = claim.and_then(adjustment_coefficient);
    return all_of({near("normal", normal, 2.0 * mean / deviation / deviation, 1e-9),
                   r ? near("exponential", *r / rate, -std::expm1(-*r * c), 1e-7) : fuzz::pass()});
}
auto random_sums(double mean, double deviation, double count) -> Verdict {
    const auto x = normal_distribution(mean, deviation);
    const auto n = poisson_distribution(count);
    const auto s = x.and_then([&](const auto& a) { return n.and_then([&](const auto& b) { return random_sum_moments(a, b); }); });
    const auto c = x.and_then([&](const auto& a) { return CompoundPoisson::make(count, a); });
    if (!s || !c) {
        return "refused";
    }
    return all_of({near("mean", s->mean, c->mean(1.0), 1e-12), near("variance", s->variance, c->variance(1.0), 1e-11),
                   near("Wald", of(x, [&](const auto& a) { return wald_mean(a, count); }), s->mean, 1e-12)});
}

// --- Diffusions ---

auto passage_laws(double drift, double volatility, double level, double t) -> Verdict {
    const auto x = BrownianMotion::make(drift, volatility);
    const auto mirror = BrownianMotion::make(-drift, volatility);
    if (!x || !mirror) {
        return "refused";
    }
    const double b = level;
    const auto at = x->passage_cdf(b, t);
    // The derivative of the CDF by a central difference in log t.
    const double h = 1e-3 / (1.0 + (std::abs(b) / std::sqrt(t) + std::abs(drift) * std::sqrt(t)) / volatility);
    const auto f = [&](double s) { return known(x->passage_cdf(b, t * std::exp(s))); };
    const double slope = (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h);
    const double y = std::min(0.4 * b, 0.0);
    // The law of the position, split by whether the maximum exceeds m = |b|.
    const double m = std::abs(b);
    return all_of({same("density", known(x->passage_density(b, t)) * t, slope, 1e-8, 1.0),
                   same("mirror", at, mirror->passage_cdf(-b, t), 1e-14, 1.0),
                   when(known(at) <= known(x->passage_probability(b)) * (1.0 + 1e-13), "more by a time than ever"),
                   b > 0.0 ? same("maximum", known(x->maximum_cdf(t, b)) + known(at), 1.0, 1e-13, 1.0)
                           : same("minimum", x->minimum_cdf(t, b), at, 1e-14, 1.0),
                   same("maximum at its level", known(x->maximum_and_position(t, m, m)) + known(of(x->position(t), [m](const auto& d) { return d.survival(m); })),
                        x->passage_cdf(m, t), 1e-13, 1.0),
                   when(known(x->maximum_and_position(t, m, y)) <= known(cdf_of(x->position(t), y)) + 1e-14, "a part above the whole")});
}
auto passage_mean(double drift, double volatility, double level) -> Verdict {
    const auto x = BrownianMotion::make(drift, volatility);
    // Up to the mean of the inverse Gaussian law, whose CDF comes from another module.
    const auto law = inverse_gaussian_distribution(level / drift, level * level / volatility / volatility);
    const double t = 1.3 * level / drift;
    if (!law) {
        return fuzz::skip();  // its shape has a smaller range
    }
    return all_of({when(x && x->drift() == drift && x->volatility() == volatility, "the parameters"),
                   near("mean", x.and_then([&](const auto& v) { return v.mean_passage_time(level); }), of(law, [](const auto& d) { return d.mean(); }), 1e-13),
                   same("cdf", x.and_then([&](const auto& v) { return v.passage_cdf(level, t); }), cdf_of(law, t), 1e-12, 1.0)});
}
auto exit_laws(double drift, double volatility, double below, double above, double t) -> Verdict {
    const auto x = BrownianMotion::make(drift, volatility);
    const auto mirror = BrownianMotion::make(-drift, volatility);
    if (!x || !mirror) {
        return "refused";
    }
    const double up = known(x->exit_up_probability(-below, above));
    const double mean = known(x->mean_exit_time(-below, above));
    // Wald: E X_T = drift E T.
    const double end = up * above - (1.0 - up) * below;
    const auto at = [&](double s) { return known(x->exit_survival(-below, above, s)); };
    const double scale = std::min(std::pow((below + above) / volatility, 2), mean);
    const double one = at(t * scale);
    const auto passed = known(x->passage_cdf(above, t * scale)) + known(x->passage_cdf(-below, t * scale));
    return all_of({same("the other end", up + known(mirror->exit_up_probability(-above, below)), 1.0, 1e-13, 1.0),
                   same("Wald", end, drift * mean, 1e-12, below + above), when(one <= at(0.5 * t * scale) + 1e-12, "survival grows"),
                   when(1.0 - one <= passed + 1e-12 && one <= 1.0 && one >= 0.0, "more exits than passages"),
                   same("mirror", one, mirror->exit_survival(-above, below, t * scale), 1e-11, 1.0)});
}
auto exit_mean_is_an_integral(double drift, double below, double above) -> Verdict {
    const auto x = BrownianMotion::make(drift, 1.0);
    if (!x) {
        return "refused";
    }
    const double scale = std::pow(below + above, 2);
    // In u = sqrt(t): the integral of 2 u S(u^2).
    const double integral = simpson([&](double u) { return 2.0 * u * known(x->exit_survival(-below, above, u * u)); }, 0.0, 3.0 * std::sqrt(scale), 400);
    return near("the integral of the survival", x->mean_exit_time(-below, above), integral, 1e-7);
}
auto semigroup(double drift, double volatility, double s, double t, double y) -> Verdict {
    const auto x = BrownianMotion::make(drift, volatility);
    if (!x) {
        return "refused";
    }
    const double end = drift * (s + t) + y * volatility * std::sqrt(s + t);
    const double wide = 12.0 * volatility * std::sqrt(s);
    const double sum = simpson([&](double u) { return known(x->transition_density(s, 0.0, u)) * known(x->transition_density(t, u, end)); },
                               drift * s - wide, drift * s + wide, 2000);
    return all_of({same("Chapman-Kolmogorov", x->transition_density(s + t, 0.0, end), sum, 1e-9, 1.0 / (volatility * std::sqrt(s + t))),
                   same("covariance", x->covariance(s, t), volatility * volatility * std::min(s, t), 1e-14, volatility * volatility * (s + t))});
}
auto bridge_laws(double start, double end, double duration, double volatility, double p, double m) -> Verdict {
    const auto x = BrownianBridge::make(start, end, duration, volatility);
    const auto back = BrownianBridge::make(end, start, duration, volatility);
    const auto w = BrownianMotion::make(0.0, volatility);
    if (!x || !back || !w) {
        return "refused";
    }
    const double t = p * duration;
    const double level = std::max(start, end) + m * volatility * std::sqrt(duration);
    // For Brownian motion the density of the end together with a maximum above m, over that of the end.
    const auto log_density = [&](double distance) { return known(of(w->position(duration), [=](const auto& d) { return d.log_density(distance); })); };
    const double ratio = std::exp(log_density(2.0 * level - start - end) - log_density(end - start));
    return all_of({same("reversed", of(x->position(t), [](const auto& d) { return d.mean(); }),
                        of(back->position((1.0 - p) * duration), [](const auto& d) { return d.mean(); }), 1e-13, std::abs(start) + std::abs(end)),
                   near("variance", of(x->position(t), [](const auto& d) { return d.variance(); }), x->covariance(t, t), 1e-12),
                   near("maximum", x->maximum_survival(level), ratio, 1e-9),
                   near("minimum", BrownianBridge::make(-start, -end, duration, volatility).and_then([&](const auto& b) { return b.minimum_cdf(-level); }),
                        x->maximum_survival(level), 1e-13)});
}
auto geometric_laws(double start, double drift, double volatility, double t, double level) -> Verdict {
    const auto x = GeometricBrownian::make(start, drift, volatility);
    if (!x) {
        return "refused";
    }
    const auto log_law = x->logarithm().and_then([t](const auto& y) { return y.position(t); });
    return all_of({near("mean", x->mean(t), of(x->position(t), [](const auto& d) { return d.mean(); }), 1e-12),
                   near("variance", x->covariance(t, t), of(x->position(t), [](const auto& d) { return d.variance(); }), 1e-10),
                   same("logarithm", cdf_of(x->position(t), start * level), cdf_of(log_law, std::log(level)), 1e-12, 1.0),
                   when(level == 1.0 || known(x->passage_cdf(start * level, t)) + 1e-13 >=
                            known(of(x->position(t), [&](const auto& d) { return level > 1.0 ? d.survival(start * level) : d.cdf(start * level); })),
                        "past the level without passing it")});
}
auto reverting_laws(double reversion, double mean, double volatility, double start, double s, double t) -> Verdict {
    const auto x = OrnsteinUhlenbeck::make(reversion, mean, volatility);
    if (!x) {
        return "refused";
    }
    const auto first = x->position(start, s);
    const double m = known(of(first, [](const auto& d) { return d.mean(); }));
    const double v = known(of(first, [](const auto& d) { return d.variance(); }));
    const double decay = std::exp(-reversion * t);
    const auto rest = x->position(m, t);
    const auto whole = x->position(start, s + t);
    const double level = start + (mean > start ? 1.0 : -1.0) * volatility / std::sqrt(reversion);
    const double middle = std::midpoint(start, level);
    return all_of({same("mean of two steps", of(whole, [](const auto& d) { return d.mean(); }), of(rest, [](const auto& d) { return d.mean(); }), 1e-12,
                        std::abs(mean) + std::abs(start)),
                   near("variance of two steps", of(whole, [](const auto& d) { return d.variance(); }),
                        v * decay * decay + known(of(rest, [](const auto& d) { return d.variance(); })), 1e-12),
                   near("covariance", x->covariance(s, s + t), v * decay, 1e-12),
                   near("stationary", x->stationary_covariance(0.0), of(x->stationary(), [](const auto& d) { return d.variance(); }), 1e-13),
                   near("passages add up", x->mean_passage_time(start, level),
                        known(x->mean_passage_time(start, middle)) + known(x->mean_passage_time(middle, level)), 1e-10)});
}

// --- Gaussian processes ---

auto kernels() -> fuzz::Domain<int> { return fuzz::mapped(integers(0, 5), [](std::int64_t v) { return static_cast<int>(v); }); }
auto kernel(int kind, double amplitude, double length) -> Result<CovarianceFunction> {
    switch (kind) {
        case 0: return squared_exponential_covariance(amplitude, length);
        case 1: return rational_quadratic_covariance(amplitude, length, 1.5);
        case 2: return periodic_covariance(amplitude, 1.0, length + 5.0);
        default: return matern_covariance(amplitude, length, kind - 3);
    }
}
auto conditioning(int kind, double amplitude, double length, double a, double gap, double at, double noise) -> Verdict {
    const auto process = kernel(kind, amplitude, length).and_then([](const auto& k) {
        return GaussianProcess::make([](double t) { return 0.3 * t; }, k);
    });
    const double b = a + gap;
    const std::array both{a, b};
    const std::array values{1.0, -0.5};
    // Both values at once, or one after the other.
    const auto once = process.and_then([&](const auto& g) { return g.given(both, values, noise); });
    const auto twice = process.and_then([&](const auto& g) { return g.given(std::array{a}, std::array{1.0}, noise); }).and_then([&](const auto& g) {
        return g.given(std::array{b}, std::array{-0.5}, noise);
    });
    const auto exact = process.and_then([&](const auto& g) { return g.given(both, values, 0.0); }).and_then([&](const auto& g) { return g.at(b); });
    if (!process || !once || !twice || !exact) {
        return fuzz::skip();
    }
    const auto u = once->at(at);
    const auto v = twice->at(at);
    const double prior = known(process->covariance(at, at));
    if (!u || !v) {
        return "refused";
    }
    const double scale = 1.0 + std::abs(at) + amplitude * amplitude / (noise + 1e-3);
    return all_of({same("mean", u->mean, v->mean, 1e-9, scale), same("variance", u->variance, v->variance, 1e-9, prior),
                   when(u->variance <= prior * (1.0 + 1e-12), "knowledge adds variance"), same("the value itself", exact->mean, -0.5, 1e-7, 1.0),
                   when(exact->variance <= 1e-9 * prior, "variance at a known point"),
                   same("symmetry", process->covariance(a, at), process->covariance(at, a), 1e-14, prior)});
}
auto fractional_scales(double hurst, double s, double t, double c) -> Verdict {
    const auto k = [&](double a, double b) {
        return fractional_brownian_covariance(hurst).transform([=](const CovarianceFunction& f) { return f(a, b); });
    };
    const double power = std::pow(c, 2.0 * hurst);
    return same("self-similarity", k(c * s, c * t), k(s, t).transform([power](double v) { return power * v; }), 1e-11,
                std::pow(c * (s + t), 2.0 * hurst));
}

// --- Queues ---

auto erlang_laws(std::int64_t servers, double share) -> Verdict {
    const auto c = static_cast<double>(servers);
    const double load = share * c;
    const double b = known(erlang_b(servers, load));
    const double waiting = known(erlang_c(servers, load));
    const auto lost = MarkovQueue::with_capacity(load, 1.0, servers, servers);
    const auto infinite = MarkovQueue::make(load, 1.0, servers);
    const auto large = MarkovQueue::with_capacity(load, 1.0, servers, servers + 3000);
    if (!lost || !infinite || !large) {
        return "refused";
    }
    const auto measures = infinite->measures();
    return all_of({near("B is a loss", b, lost->measures().transform([](const auto& m) { return m.loss; }), 1e-12), when(waiting >= b, "C below B"),
                   near("C from B", waiting, b / (1.0 - share * (1.0 - b)), 1e-12),
                   near("the wait at 0", infinite->waiting_survival(0.0), waiting, 1e-13),
                   share < 0.98 ? near("a large capacity", large->measures().transform([](const auto& m) { return m.number; }),
                                       measures.transform([](const auto& m) { return m.number; }), 1e-9) : fuzz::pass()});
}
auto queue_balance(double arrival, double service, std::int64_t servers, std::int64_t room, double t) -> Verdict {
    const auto q = MarkovQueue::with_capacity(arrival, service, servers, servers + room);
    const auto m = q.and_then([](const auto& v) { return v.measures(); });
    if (!m) {
        return "refused";
    }
    double total = 0.0;
    double number = 0.0;
    double met = 0.0;
    for (std::int64_t n = 0; n <= servers + room; ++n) {
        const double p = known(q->state_probability(n));
        total += p;
        number += p * static_cast<double>(n);
        met += n >= servers && n < servers + room ? p : 0.0;
        const double flow = service * static_cast<double>(std::min(n + 1, servers)) * known(q->state_probability(n + 1));
        if (auto v = n < servers + room ? same("balance", arrival * p, flow, 1e-12, arrival * p) : fuzz::pass()) {
            return v;
        }
    }
    const double entering = arrival * (1.0 - m->loss);
    // The mean wait is the integral of its survival.
    const double end = 40.0 * static_cast<double>(room + 2) / service / static_cast<double>(servers);
    const double integral = simpson([&](double s) { return known(q->waiting_survival(s)); }, 0.0, end, 500);
    return all_of({near("total", total, 1.0, 1e-12), near("number", m->number, number, 1e-11), near("Little", little_number(entering, m->time), m->number, 1e-10),
                   near("Little for the queue", 1.0 + known(little_number(entering, m->waiting_time)), 1.0 + m->number_waiting, 1e-10),
                   near("work", m->utilisation * static_cast<double>(servers) * service, entering, 1e-10),
                   same("the wait at 0", q->waiting_survival(0.0), met / (1.0 - m->loss), 1e-11, 1.0),
                   when(known(q->waiting_survival(t)) <= known(q->waiting_survival(0.5 * t)) + 1e-13, "the wait grows"),
                   same("mean wait", m->waiting_time, integral, 1e-5, end)});
}
auto open_queue(double load, std::int64_t servers, double service, double t) -> Verdict {
    const double arrival = load * service * static_cast<double>(servers);
    const auto q = MarkovQueue::make(arrival, service, servers);
    const auto m = q.and_then([](const auto& v) { return v.measures(); });
    if (!m) {
        return "refused";
    }
    const double s = t / service;
    // The time in the system is a wait and an independent service.
    const double integral = simpson([&](double u) { return service * std::exp(-service * u) * known(q->waiting_survival(s - u)); }, 0.0, s, 400);
    const double p = known(q->state_probability(servers));
    const double before = known(q->state_probability(servers - 1));
    return all_of({near("time", q->time_survival(s), std::exp(-service * s) + integral, 1e-8), near("Little", little_number(arrival, m->time), m->number, 1e-12),
                   near("balance", arrival * before, service * static_cast<double>(servers) * p, 1e-10)});
}
auto khinchine(double load, double service, double s) -> Verdict {
    const double arrival = load * service;
    const auto law = exponential_distribution(service);
    const auto phases = gamma_distribution(3.0, 1.0 / (3.0 * service));
    const auto measures = [&](const Result<Distribution>& d) { return d.and_then([&](const auto& v) { return pollaczek_khinchine(arrival, v); }); };
    const auto m = measures(law);
    const auto markov = MarkovQueue::make(arrival, service, 1).and_then([](const auto& q) { return q.measures(); });
    if (!m || !markov) {
        return "refused";
    }
    const double u = s * service;
    const double transform = known(of(phases, [&](const auto& d) { return waiting_transform(arrival, d, u); }));
    // The derivative of the transform at 0 is minus the mean wait.
    const double h = 1e-4 * service * (1.0 - load);
    const double slope = (1.0 - known(of(phases, [&](const auto& d) { return waiting_transform(arrival, d, h); }))) / h;
    const double wait = measures(phases).transform([](const auto& q) { return q.waiting_time; }).value_or(kNan);
    return all_of({near("M/M/1", m->number, markov->number, 1e-12), near("time", m->time, markov->time, 1e-12),
                   near("three phases", wait, 2.0 / 3.0 * m->waiting_time, 1e-12),
                   near("transform", transform, (1.0 - load) * u / (u - arrival * (1.0 - std::pow(1.0 + u / (3.0 * service), -3.0))), 1e-8),
                   near("slope", slope, wait, 1e-3)});
}
auto waits_follow(double load, std::int64_t seed) -> Verdict {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto gaps = exponential_distribution(load);
    const auto service = exponential_distribution(1.0);
    const auto waits = gaps.and_then([&](const auto& a) { return service.and_then([&](const auto& b) { return simulate_waits(a, b, 50, rng); }); });
    return when(waits && waits->size() == 50 && waits->front() == 0.0 && std::ranges::all_of(*waits, [](double w) { return w >= 0.0; }), "waits");
}

// --- Levy processes ---

struct Levy {
    std::string name;
    LevyProcess process;
    [[nodiscard]] auto to_string() const -> std::string { return name; }
};
auto levies() -> fuzz::Domain<Levy> {
    return {.draw = [](Source& s) {
        while (true) {
            const double a = reals(-2.0, 2.0).draw(s);
            const double b = magnitudes(-0.7, 0.7).draw(s);
            const double c = magnitudes(-0.7, 0.7).draw(s);
            const auto made = [&]() -> std::pair<std::string_view, Result<LevyProcess>> {
                switch (s.below(6)) {
                    case 0: return {"brownian", LevyProcess::brownian(a, b)};
                    case 1: return {"gamma", LevyProcess::gamma(b, c)};
                    case 2: return {"inverse_gaussian", LevyProcess::inverse_gaussian(b, c)};
                    case 3: return {"variance_gamma", LevyProcess::variance_gamma(a, b, c)};
                    case 4: return {"normal_inverse_gaussian", LevyProcess::normal_inverse_gaussian(b + std::abs(a), a, c)};
                    default: return {"compound_poisson", normal_distribution(a, b).and_then([&](const auto& d) { return LevyProcess::compound_poisson(c, d); })};
                }
            }();
            if (made.second) {
                return Levy{std::format("{}(a = {}, b = {}, c = {})", made.first, a, b, c), *made.second};
            }
        }
    }};
}
auto exponent_laws(const Levy& x, const Levy& y, double u, double t) -> Verdict {
    const auto& p = x.process;
    const auto psi = p.exponent(u);
    const auto back = p.exponent(-u);
    const auto sum = p.plus(y.process).exponent(u);
    const auto other = y.process.exponent(u);
    const auto phi = p.characteristic(t, u);
    if (!psi || !back || !sum || !other || !phi) {
        return "refused";
    }
    const double mean = known(p.mean(1.0));
    const double variance = known(p.variance(1.0));
    // psi(h) = i h mean - h^2 variance / 2 + O(h^3).
    const double h = 1e-3 / (1.0 + std::sqrt(variance) + std::abs(mean));
    const auto at = p.exponent(h).value_or(std::complex{kNan, kNan});
    return all_of({when(std::abs(*psi - std::conj(*back)) <= 1e-13 * (1.0 + std::abs(*psi)), "conjugate symmetry"),
                   when(psi->real() <= 1e-14, "a real part above 0"), when(std::abs(*sum - *psi - *other) <= 1e-13 * (1.0 + std::abs(*sum)), "sum"),
                   when(std::abs(*phi - std::exp(t * *psi)) <= 1e-13, "the exponential"),
                   same("mean", at.imag() / h, mean, 1e-3, 1.0 + std::abs(mean)), same("variance", -2.0 * at.real() / h / h, variance, 1e-3, 1.0 + variance)});
}
auto levy_is_known(double a, double b, double t, double p) -> Verdict {
    // Marginals that are families of nimblecas.distributions.
    const auto w = LevyProcess::brownian(a, b);
    const auto direct = normal_distribution(a * t, b * std::sqrt(t));
    const auto g = LevyProcess::inverse_gaussian(b, 2.0 * b);
    const auto wald = inverse_gaussian_distribution(b * t, 2.0 * b * t * t);
    const auto at = [p](const Result<Distribution>& d) { return known(of(d, [p](const auto& v) { return v.quantile(p); })); };
    const double x = at(direct);
    const double y = at(wald);
    const double spread = b * std::sqrt(t);
    return all_of({same("Brownian cdf", w.and_then([&](const auto& v) { return v.cdf(t, x); }), p, 1e-9, 1.0),
                   same("Brownian density", w.and_then([&](const auto& v) { return v.density(t, x); }), of(direct, [x](const auto& d) { return d.density(x); }), 1e-8, 1.0 / spread),
                   same("inverse Gaussian cdf", g.and_then([&](const auto& v) { return v.cdf(t, y); }), p, 1e-8, 1.0),
                   same("Cauchy", LevyProcess::cauchy(a, b).and_then([&](const auto& v) { return v.cdf(t, a * t + b * t); }), 0.75, 1e-9, 1.0)});
}

auto every_path(double t, std::int64_t seed, const Levy& x) -> Verdict {
    const std::array times{0.0, 0.5 * t, 0.5 * t, t};
    const auto twice = [&](auto draw) {
        Rng one = Rng::seeded(static_cast<std::uint64_t>(seed));
        Rng two = one;
        const Result<Values> a = draw(one);
        const Result<Values> b = draw(two);
        return a && b && *a == *b && a->size() == 4 && a->at(1) == a->at(2) && std::ranges::all_of(*a, [](double v) { return std::isfinite(v); });
    };
    const auto w = BrownianMotion::make(0.3, 1.0);
    const auto g = GeometricBrownian::make(2.0, 0.1, 0.3);
    const auto o = OrnsteinUhlenbeck::make(1.0, 0.0, 1.0);
    const auto b = BrownianBridge::make(1.0, 2.0, t, 1.0);
    const auto c = exponential_distribution(1.0).and_then([](const auto& d) { return CompoundPoisson::make(1.0, d); });
    if (!w || !g || !o || !b || !c) {
        return "refused";
    }
    return when(twice([&](Rng& r) { return w->path(times, r); }) && twice([&](Rng& r) { return g->path(times, r); }) &&
                    twice([&](Rng& r) { return o->path(0.5, times, r); }) && twice([&](Rng& r) { return c->path(times, r); }) &&
                    twice([&](Rng& r) { return b->path(times, r); }) && twice([&](Rng& r) { return x.process.path(times, r); }), "a path");
}
auto draws_of_others(const Values& p, std::int64_t seed) -> Verdict {
    Rng rng = Rng::seeded(static_cast<std::uint64_t>(seed));
    const auto tree = BranchingProcess::make(p).and_then([&](const auto& x) { return x.path(6, rng); });
    const auto k = matern_covariance(1.0, 1.0, 0);
    const auto g = k.and_then([](const auto& c) { return GaussianProcess::make([](double) { return 0.0; }, c); });
    const auto path = g.and_then([&](const auto& x) { return x.path(std::array{0.0, 1.0, 3.0}, rng); });
    const auto law = g.and_then([](const auto& x) { return x.joint(std::array{0.0, 1.0}); });
    return when(tree && tree->size() == 7 && tree->front() == 1 && std::ranges::none_of(*tree, [](std::int64_t n) { return n < 0; }) && path &&
                    path->size() == 3 && law && std::abs(law->covariance().at(0).at(1) - std::exp(-1.0)) < 1e-15, "a draw");
}

template <class T>
auto or_any(fuzz::Domain<T> domain) -> fuzz::Domain<T> {
    return fuzz::mixed(std::move(domain), fuzz::Arbitrary<T>::make(), 0.2);
}
auto wide() -> fuzz::Domain<double> { return or_any(magnitudes(-3.0, 3.0, true)); }
auto scale() -> fuzz::Domain<double> { return magnitudes(-1.0, 1.0); }
auto inner() -> fuzz::Domain<double> { return reals(0.02, 0.98); }
auto seed() -> fuzz::Domain<std::int64_t> { return integers(0, 1'000'000); }
auto call(const Result<CovarianceFunction>& k) -> Result<double> { return k.transform([](const auto& f) { return f(0.5, 0.75); }); }

}  // namespace

auto main() -> int {
    return fuzz::Suite("fuzz: nimblecas.processes", 100)
        // Any arguments at all: an answer or a refusal.
        .function("PoissonProcess", [](double rate, double t) {
            return PoissonProcess::make(rate).and_then([t](const auto& x) { return x.count(t); }).and_then([](const auto& d) { return d.mean(); });
        }, wide(), wide())
        .function("InhomogeneousPoisson", [](double a, double t) {
            return InhomogeneousPoisson::make([a](double s) { return a + s; }).and_then([t](const auto& x) { return x.mean_count(0.0, t); });
        }, wide(), wide())
        .function("CompoundPoisson", [](double rate, double t, double x) {
            return exponential_distribution(1.0).and_then([rate](const auto& d) { return CompoundPoisson::make(rate, d); })
                .and_then([&](const auto& c) { return c.cdf(t, x); });
        }, wide(), or_any(magnitudes(-3.0, 0.0)), wide())
        .function("renewal_function", [](double shape, double t) {
            return gamma_distribution(shape, 1.0).and_then([t](const auto& d) { return renewal_function(d, t); });
        }, or_any(magnitudes(-1.0, 2.0)), or_any(magnitudes(-3.0, 2.0)))
        .function("renewal_asymptote", [](double shape, double t) {
            return gamma_distribution(shape, 1.0).and_then([t](const auto& d) { return renewal_asymptote(d, t); });
        }, wide(), wide())
        .function("BirthDeathChain", [](const Rates& r, double t) {
            return BirthDeathChain::make(r.births, r.deaths).and_then([t](const auto& x) { return x.transient(0, t); });
        }, rates(), wide())
        .function("BranchingProcess", [](const Values& p, std::int64_t n) {
            return BranchingProcess::make(p).and_then([n](const auto& x) { return x.variance(n); });
        }, offspring(), or_any(integers(0, 50)))
        .function("SimpleWalk", [](double p, std::int64_t k, std::int64_t n) {
            return SimpleWalk::make(p).and_then([&](const auto& x) { return x.hitting_cdf(k, n); });
        }, or_any(reals(0.0, 1.0)), or_any(integers(-50, 50)), or_any(integers(0, 100'000)))
        .function("random_sum_moments", [](double m, double s) {
            return normal_distribution(m, s).and_then([](const auto& x) {
                return poisson_distribution(3.0).and_then([&](const auto& n) { return random_sum_moments(x, n); });
            }).transform([](const SumMoments& r) { return Values{r.mean, r.variance}; });
        }, wide(), wide())
        .function("wald_mean", [](double m, double n) { return normal_distribution(m, 1.0).and_then([n](const auto& x) { return wald_mean(x, n); }); },
                  wide(), wide())
        .function("adjustment_coefficient", [](double m, double s) { return normal_distribution(m, s).and_then(adjustment_coefficient); }, wide(), wide())
        .function("BrownianMotion", [](double m, double s, double b, double t) {
            return BrownianMotion::make(m, s).and_then([&](const auto& x) {
                return x.passage_cdf(b, t).and_then([&](double p) {
                    return x.exit_survival(-1.0, 2.0, t).and_then([&](double q) {
                        return x.maximum_cdf(t, b).and_then([&](double r) {
                            return x.mean_exit_time(-1.0, 2.0).transform([&](double e) { return Values{p, q, r, e}; });
                        });
                    });
                });
            });
        }, wide(), wide(), wide(), wide())
        .function("BrownianBridge", [](double a, double b, double t, double m) {
            return BrownianBridge::make(a, b, t, 1.0).and_then([m](const auto& x) { return x.maximum_survival(m); });
        }, wide(), wide(), wide(), wide())
        .function("GeometricBrownian", [](double x, double m, double s, double t) {
            return GeometricBrownian::make(x, m, s).and_then([t](const auto& g) { return g.passage_cdf(2.0, t); });
        }, wide(), wide(), wide(), wide())
        .function("OrnsteinUhlenbeck", [](double r, double s, double a, double b) {
            return OrnsteinUhlenbeck::make(r, 0.5, s).and_then([&](const auto& x) { return x.mean_passage_time(a, b); });
        }, wide(), wide(), wide(), wide())
        .function("squared_exponential_covariance", [](double a, double b) { return call(squared_exponential_covariance(a, b)); }, or_any(scale()), wide())
        .function("matern_covariance", [](double a, double b) { return call(matern_covariance(a, b, 2)); }, or_any(scale()), wide())
        .function("rational_quadratic_covariance", [](double a, double b) { return call(rational_quadratic_covariance(1.0, a, b)); }, wide(), wide())
        .function("periodic_covariance", [](double a, double b) { return call(periodic_covariance(1.0, a, b)); }, wide(), wide())
        .function("fractional_brownian_covariance", [](double h) { return call(fractional_brownian_covariance(h)); }, or_any(reals(0.0, 1.0)))
        .function("GaussianProcess", [](double a, double b, double v) {
            return matern_covariance(1.0, 1.0, 1).and_then([](const auto& k) { return GaussianProcess::make([](double) { return 0.0; }, k); })
                .and_then([&](const auto& g) { return g.given(std::array{a, b}, std::array{1.0, v}, 0.1); })
                .and_then([](const auto& g) { return g.at(0.5); }).transform([](const auto& p) { return Values{p.mean, p.variance}; });
        }, wide(), wide(), wide())
        .function("erlang_b", erlang_b, or_any(integers(0, 1000)), wide())
        .function("erlang_c", erlang_c, or_any(integers(0, 1000)), wide())
        .function("little_number", little_number, wide(), wide())
        .function("MarkovQueue", [](double a, double b, std::int64_t c, double t) {
            return MarkovQueue::make(a, b, c).and_then([t](const auto& q) { return q.time_survival(t); });
        }, wide(), wide(), or_any(integers(0, 100)), wide())
        .function("pollaczek_khinchine", [](double a, double b) {
            return exponential_distribution(b).and_then([a](const auto& d) { return pollaczek_khinchine(a, d); }).transform([](const auto& q) { return q.number; });
        }, wide(), wide())
        .function("waiting_transform", [](double a, double b, double s) {
            return exponential_distribution(b).and_then([&](const auto& d) { return waiting_transform(a, d, s); });
        }, wide(), wide(), wide())
        .function("simulate_waits", [](double a, double b) {
            Rng rng = Rng::seeded(1);
            return exponential_distribution(a).and_then([&](const auto& x) {
                return exponential_distribution(b).and_then([&](const auto& y) { return simulate_waits(x, y, 20, rng); });
            });
        }, wide(), wide())
        .function("LevyProcess", [](double a, double b, double c, double u) {
            return LevyProcess::variance_gamma(a, b, c).and_then([u](const auto& x) { return x.exponent(u); }).transform([](auto z) { return Values{z.real(), z.imag()}; });
        }, wide(), wide(), wide(), wide())
        // Laws.
        .law("poisson_counts", poisson_counts, scale(), reals(0.1, 5.0), integers(1, 12), inner())
        .law("constant_rate", constant_rate, scale(), reals(0.1, 5.0), reals(0.1, 5.0), integers(1, 20))
        .law("arrivals_are_ordered", arrivals_are_ordered, scale(), reals(0.0, 9.0), seed())
        .law("compound_masses", compound_masses, scale(), reals(0.1, 9.0), inner(), integers(0, 60))
        .law("renewal_laws", renewal_laws, magnitudes(-0.7, 1.0), scale(), magnitudes(-1.0, 1.0))
        .law("renewal_tends", renewal_tends, reals(0.5, 3.0), scale())
        .law("chain_laws", chain_laws, rates(), magnitudes(-2.0, 1.0), magnitudes(-2.0, 1.0), integers(0, 5))
        .law("chain_is_harmonic", chain_is_harmonic, rates())
        .law("branching_laws", branching_laws, offspring(), integers(0, 5))
        .law("walk_laws", walk_laws, inner(), integers(0, 60), integers(-20, 20))
        .law("ruin_laws", ruin_laws, inner(), integers(2, 200), reals(0.0, 1.0))
        .law("paths_step", paths_step, inner(), integers(0, 50), seed())
        .law("adjusted", adjusted, magnitudes(-2.0, 0.5), scale(), scale())
        .law("random_sums", random_sums, reals(-3.0, 3.0), scale(), scale())
        .law("passage_laws", passage_laws, reals(-2.0, 2.0), scale(), magnitudes(-1.0, 1.0, true), magnitudes(-2.0, 2.0))
        .law("passage_mean", passage_mean, scale(), scale(), scale())
        .law("exit_laws", exit_laws, reals(-3.0, 3.0), scale(), scale(), scale(), magnitudes(-2.0, 0.7))
        .law("exit_mean_is_an_integral", exit_mean_is_an_integral, reals(-2.0, 2.0), reals(0.3, 3.0), reals(0.3, 3.0))
        .law("semigroup", semigroup, reals(-3.0, 3.0), scale(), scale(), scale(), reals(-4.0, 4.0))
        .law("bridge_laws", bridge_laws, reals(-3.0, 3.0), reals(-3.0, 3.0), scale(), scale(), inner(), reals(0.0, 2.0))
        .law("geometric_laws", geometric_laws, scale(), reals(-1.0, 1.0), reals(0.1, 1.0), magnitudes(-1.0, 0.7), magnitudes(-0.5, 0.5))
        .law("reverting_laws", reverting_laws, scale(), reals(-2.0, 2.0), scale(), reals(-2.0, 2.0), scale(), scale())
        .law("conditioning", conditioning, kernels(), scale(), scale(), reals(-3.0, 3.0), reals(0.2, 3.0), reals(-5.0, 5.0), magnitudes(-3.0, 0.0))
        .law("fractional_scales", fractional_scales, inner(), scale(), scale(), scale())
        .law("erlang_laws", erlang_laws, integers(1, 300), inner())
        .law("queue_balance", queue_balance, scale(), scale(), integers(1, 8), integers(1, 12), scale())
        .law("open_queue", open_queue, inner(), integers(1, 12), scale(), scale())
        .law("khinchine", khinchine, inner(), scale(), scale())
        .law("waits_follow", waits_follow, inner(), seed())
        .law("exponent_laws", exponent_laws, levies(), levies(), reals(-5.0, 5.0), scale())
        .law("levy_is_known", levy_is_known, reals(-2.0, 2.0), scale(), scale(), inner())
        .law("every_path", every_path, scale(), seed(), levies())
        .law("draws_of_others", draws_of_others, offspring(), seed())
        .run();
}
