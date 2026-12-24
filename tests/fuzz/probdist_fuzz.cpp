// Fuzz tests for nimblecas.probdist (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every catalog entry at numbers against sums over the probabilities or integrals over the density:
// generating functions, moments, cumulants. Every tail bound against the tail it bounds.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.complex_expressions;
import nimblecas.evalnum;
import nimblecas.quadrature;
import nimblecas.probdist;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Doubles = std::vector<double>;
using Values = std::unordered_map<std::string, double>;

[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol * (1.0 + std::abs(b)); }
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto sym(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
[[nodiscard]] auto at(const Expr& e, const Values& v) -> double { return eval_double(e, v).value_or(std::numeric_limits<double>::quiet_NaN()); }

// A distribution as points with weights: its atoms, or the nodes of a rule for its density. With
// it the mean of any function is a sum.
struct Points {
    Doubles x;
    Doubles weight;
    [[nodiscard]] auto mean(const auto& f) const -> double {
        double sum = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            sum += weight.at(i) * f(x.at(i));
        }
        return sum;
    }
};
[[nodiscard]] auto atoms(std::int64_t first, std::int64_t last, const auto& log_probability) -> Points {
    Points p;
    for (std::int64_t k = first; k <= last; ++k) {
        p.x.push_back(static_cast<double>(k));
        p.weight.push_back(std::exp(log_probability(static_cast<double>(k))));
    }
    return p;
}
// x = to(u) for u in [lo, hi], `density` in terms of x and `slope` = dx/du.
[[nodiscard]] auto continuum(double lo, double hi, const auto& to, const auto& slope, const auto& density) -> Points {
    static const GaussRule rule = gauss_legendre(16).value_or(GaussRule{});
    Points p;
    const double h = (hi - lo) / 200.0;
    for (int piece = 0; piece < 200; ++piece) {
        for (std::size_t k = 0; k < rule.nodes.size(); ++k) {
            const double u = lo + h * (piece + 0.5 + 0.5 * rule.nodes.at(k));
            p.x.push_back(to(u));
            p.weight.push_back(0.5 * h * rule.weights.at(k) * density(p.x.back()) * slope(u));
        }
    }
    return p;
}
[[nodiscard]] auto plain(double lo, double hi, const auto& density) -> Points {
    return continuum(lo, hi, [](double u) { return u; }, [](double) { return 1.0; }, density);
}
// For densities with a power at 0 or a long tail: x = e^u.
[[nodiscard]] auto logarithmic(double lo, double hi, const auto& density) -> Points {
    return continuum(lo, hi, [](double u) { return std::exp(u); }, [](double u) { return std::exp(u); }, density);
}
[[nodiscard]] auto log_choose(double n, double k) -> double { return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0); }

struct Case {
    std::string name;
    DistInfo info;
    Values values;
    Points points;
    bool lattice{};
    double reach{};  // the generating function of moments is compared for |t| up to this
};
constexpr std::int64_t kFamilies = 17;

[[nodiscard]] auto family(std::int64_t which, double u, double v, double w) -> Case {
    const double p = 0.05 + 0.9 * u;
    const double a = 0.6 + 4.0 * u;
    const double b = 0.6 + 4.0 * v;
    const auto whole = [](double x, double lo, double hi) { return std::floor(lo + (hi - lo + 0.999) * x); };
    const Expr pe = sym("p");
    const Expr ae = sym("a");
    const Expr be = sym("b");
    const Expr ne = sym("n");
    constexpr double pi = std::numbers::pi;
    switch (which) {
        case 0: return {"bernoulli", bernoulli(pe), {{"p", p}}, atoms(0, 1, [p](double k) { return std::log(k == 0.0 ? 1.0 - p : p); }), true, 2.0};
        case 1: {
            const double n = whole(v, 1, 12);
            return {"binomial", binomial(ne, pe), {{"n", n}, {"p", p}}, atoms(0, static_cast<std::int64_t>(n), [=](double k) { return log_choose(n, k) + k * std::log(p) + (n - k) * std::log1p(-p); }), true, 1.0};
        }
        case 2: return {"poisson", poisson(ae), {{"a", a}}, atoms(0, 90, [a](double k) { return k * std::log(a) - a - std::lgamma(k + 1.0); }), true, 0.8};
        case 3: return {"geometric", geometric(pe), {{"p", 0.3 + 0.6 * u}}, atoms(1, 400, [q = 0.7 - 0.6 * u](double k) { return std::log1p(-q) + (k - 1.0) * std::log(q); }), true, 0.2};
        case 4: return {"exponential", exponential(ae), {{"a", a}}, plain(0.0, 60.0 / a, [a](double x) { return a * std::exp(-a * x); }), false, 0.3 * a};
        case 5: return {"normal", normal(sym("m"), sym("s2")), {{"m", 4.0 * v - 2.0}, {"s2", a * a}}, plain(4.0 * v - 2.0 - 14.0 * a, 4.0 * v - 2.0 + 14.0 * a, [a, m = 4.0 * v - 2.0](double x) { return std::exp(-0.5 * (x - m) * (x - m) / (a * a)) / (a * std::sqrt(2.0 * pi)); }), false, 1.0 / a};
        case 6: return {"gamma", gamma(ae, be), {{"a", a}, {"b", b}}, logarithmic(-60.0, std::log(90.0 * b), [=](double x) { return std::exp((a - 1.0) * std::log(x) - x / b - std::lgamma(a) - a * std::log(b)); }), false, 0.3 / b};
        case 7: {
            const double low = whole(v, -5, 5);
            const double high = low + whole(w, 0, 9);
            return {"discrete_uniform", discrete_uniform(ae, be), {{"a", low}, {"b", high}}, atoms(static_cast<std::int64_t>(low), static_cast<std::int64_t>(high), [=](double) { return -std::log(high - low + 1.0); }), true, 0.7};
        }
        case 8: {
            const double q = 0.7 - 0.6 * u;
            return {"negative_binomial", negative_binomial(ae, pe), {{"a", b}, {"p", 1.0 - q}}, atoms(0, 500, [=](double k) { return std::lgamma(k + b) - std::lgamma(b) - std::lgamma(k + 1.0) + b * std::log1p(-q) + k * std::log(q); }), true, 0.2};
        }
        case 9: {
            const double total = whole(u, 2, 20);
            const double good = whole(v, 0, total);
            const double drawn = whole(w, 0, total);
            const auto first = static_cast<std::int64_t>(std::max(0.0, drawn + good - total));
            return {"hypergeometric", hypergeometric(sym("N"), sym("K"), ne), {{"N", total}, {"K", good}, {"n", drawn}},
                    atoms(first, static_cast<std::int64_t>(std::min(good, drawn)), [=](double k) { return log_choose(good, k) + log_choose(total - good, drawn - k) - log_choose(total, drawn); }), true, 0.0};
        }
        case 10: return {"continuous_uniform", continuous_uniform(ae, be), {{"a", -b}, {"b", a}}, plain(-b, a, [=](double) { return 1.0 / (a + b); }), false, 1.0};
        case 11: return {"chi_squared", chi_squared(sym("k")), {{"k", 2.0 * a}}, logarithmic(-60.0, std::log(200.0), [a](double x) { return std::exp((a - 1.0) * std::log(x) - x / 2.0 - std::lgamma(a) - a * std::numbers::ln2); }), false, 0.15};
        case 12: {
            const double nu = 4.0 + 5.0 * u;
            const auto density = [nu](double x) { return std::exp(std::lgamma((nu + 1.0) / 2.0) - std::lgamma(nu / 2.0) - 0.5 * std::log(nu * std::numbers::pi) - 0.5 * (nu + 1.0) * std::log1p(x * x / nu)); };
            return {"student_t", student_t(sym("k")), {{"k", nu}}, continuum(-18.0, 18.0, [](double s) { return std::sinh(s); }, [](double s) { return std::cosh(s); }, density), false, 0.0};
        }
        case 13: return {"beta", beta(ae, be), {{"a", a}, {"b", b}}, [=] {
            // x = 1 / (1 + e^-s), with both logarithms from s: x itself rounds to 1.
            Points p = plain(-60.0, 60.0, [=](double s) { return std::exp(-a * std::log1p(std::exp(-s)) - b * std::log1p(std::exp(s)) + std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b)); });
            std::ranges::transform(p.x, p.x.begin(), [](double s) { return 1.0 / (1.0 + std::exp(-s)); });
            return p;
        }(), false, 0.0};
        case 14: return {"weibull", weibull(ae, be), {{"a", a}, {"b", b}}, logarithmic(-45.0 / a - 5.0, std::log(b) + 5.0 / a, [=](double x) { return a / b * std::pow(x / b, a - 1.0) * std::exp(-std::pow(x / b, a)); }), false, 0.0};
        case 15: {
            const double shape = 2.6 + 4.0 * u;
            return {"pareto", pareto(ae, be), {{"a", b}, {"b", shape}}, logarithmic(std::log(b), std::log(b) + 65.0, [=](double x) { return shape / x * std::pow(b / x, shape); }), false, 0.0};
        }
        default: {
            const double s = 0.2 + 0.8 * u;
            const double m = 2.0 * v - 1.0;
            return {"lognormal", lognormal(sym("m"), sym("s2")), {{"m", m}, {"s2", s * s}}, logarithmic(m - 14.0 * s, m + 14.0 * s + 2.0 * s * s, [=](double x) { const double z = (std::log(x) - m) / s; return std::exp(-0.5 * z * z) / (x * s * std::sqrt(2.0 * pi)); }), false, 0.0};
        }
    }
}

// The moments of order 0 to 4, and the cumulants from them.
auto catalog_law(std::int64_t which, double u, double v, double w, double part) -> Verdict {
    const Case c = family(which, u, v, w);
    const double total = c.points.mean([](double) { return 1.0; });
    if (!near(total, 1.0, 1e-9)) {
        return broken(c.name + ": the probabilities of the test itself", total, 1.0);
    }
    const double mean = c.points.mean([](double x) { return x; });
    const double variance = c.points.mean([mean](double x) { return (x - mean) * (x - mean); });
    if (!near(at(c.info.mean, c.values), mean, 1e-8)) {
        return broken(c.name + ": mean", at(c.info.mean, c.values), mean);
    }
    if (!near(at(c.info.variance, c.values), variance, 1e-7)) {
        return broken(c.name + ": variance", at(c.info.variance, c.values), variance);
    }
    if (c.info.mgf.has_value() != (c.reach > 0.0) || c.info.pgf.has_value() != (c.lattice && c.reach > 0.0)) {
        return c.name + ": a generating function that should not be there, or none";
    }
    if (c.reach == 0.0) {
        return fuzz::pass();
    }
    // Near t = 0 the forms of the uniform laws are differences of nearly equal numbers.
    const double t = c.reach * (std::abs(part) < 0.01 ? 0.5 : part);
    Values with = c.values;
    with.emplace("t", t);
    with.emplace("s", -t);
    const Expr mgf = c.info.mgf.value_or(Expr::integer(0));
    const double of_t = c.points.mean([t](double x) { return std::exp(t * x); });
    if (!near(at(mgf, with), of_t, 1e-9)) {
        return broken(c.name + ": moment generating function", at(mgf, with), of_t);
    }
    if (!near(at(laplace_stieltjes(mgf), with), of_t, 1e-9)) {
        return broken(c.name + ": Laplace transform", at(laplace_stieltjes(mgf), with), of_t);
    }
    ComplexBindings bindings;
    for (const auto& [name, value] : with) {
        bindings.emplace(name, value);
    }
    const std::complex<double> wave{c.points.mean([t](double x) { return std::cos(t * x); }), c.points.mean([t](double x) { return std::sin(t * x); })};
    const std::complex<double> phi = eval_complex(characteristic_function(mgf), bindings).value_or(99.0);
    if (std::abs(phi - wave) > 1e-9) {
        return broken(c.name + ": characteristic function", phi.real(), wave.real());
    }
    if (c.info.pgf) {
        const double z = std::exp(t);
        const double got = at(*c.info.pgf, [&] { Values g = c.values; g.emplace("z", z); return g; }());
        if (!near(got, of_t, 1e-9)) {
            return broken(c.name + ": probability generating function", got, of_t);
        }
    }
    return fuzz::pass();
}
auto moments_law(std::int64_t which, double u, double v, double w, std::int64_t order) -> Verdict {
    const Case c = family(which, u, v, w);
    if (!c.info.mgf) {
        return fuzz::skip();
    }
    const auto raw = [&](int k) { return c.points.mean([k](double x) { return std::pow(x, k); }); };
    // Cumulants from the moments: k_n = m_n - sum C(n-1, j-1) k_j m_(n-j).
    Doubles cumulants{0.0};
    for (int n = 1; n <= order; ++n) {
        double k = raw(n);
        double choose = 1.0;
        for (int j = 1; j < n; ++j) {
            k -= choose * cumulants.at(static_cast<std::size_t>(j)) * raw(n - j);
            choose *= static_cast<double>(n - j) / j;
        }
        cumulants.push_back(k);
    }
    const auto n = static_cast<std::size_t>(order);
    const double size = c.points.mean([&](double x) { return std::pow(std::abs(x) + 1.0, static_cast<double>(order)); });
    const Expr mgf = *c.info.mgf;
    const auto value = [&](const Result<Expr>& e) { return e.and_then([&](const Expr& x) { return eval_double(x, c.values); }); };
    const auto moment = value(raw_moment(mgf, n));
    const auto check = [&](std::string_view what, const Result<double>& got, double want) -> Verdict {
        return got.transform([&](double g) { return std::abs(g - want) <= 1e-8 * size ? fuzz::pass() : broken(std::format("{}: {} {}", c.name, what, order), g, want); })
            .value_or(std::format("{}: {} {} refused", c.name, what, order));
    };
    if (const Verdict bad = check("moment", moment, raw(static_cast<int>(order)))) {
        return bad;
    }
    if (const Verdict bad = check("cumulant", value(cumulant(mgf, n)), n == 0 ? 0.0 : cumulants.back())) {
        return bad;
    }
    return c.info.pgf ? check("factorial moment", value(factorial_moment(*c.info.pgf, n)), c.points.mean([&](double x) {
        double product = 1.0;
        for (int j = 0; j < order; ++j) {
            product *= x - j;
        }
        return product;
    })) : fuzz::pass();
}

// --- Bounds ------------------------------------------------------------------

// Each bound is at least the tail, and is the number of its formula.
auto tail_law(std::int64_t which, double u, double v, double w, double far, double part) -> Verdict {
    const Case c = family(which, u, v, w);
    const double mean = at(c.info.mean, c.values);
    const double variance = at(c.info.variance, c.values);
    const double k = far * std::sqrt(variance) + 1e-6;
    const Values values{{"m", mean}, {"v", variance}, {"k", k}, {"a", std::abs(mean) + k}};
    const auto chance = [&](const auto& event) { return c.points.mean([&](double x) { return event(x) ? 1.0 : 0.0; }); };
    const auto check = [&](std::string_view what, double bound, double want, double tail) -> Verdict {
        return near(bound, want, 1e-12) && tail <= bound + 2e-2 * (c.lattice ? 1e-9 : 1.0) ? fuzz::pass() : broken(std::format("{}: {} with tail {}", c.name, what, tail), bound, want);
    };
    const bool positive = std::ranges::min(c.points.x) >= 0.0;
    const Expr mk = sym("k");
    for (const Verdict& bad : {check("Chebyshev", at(chebyshev_bound(sym("v"), mk), values), variance / (k * k), chance([&](double x) { return std::abs(x - mean) >= k; })),
                               check("Cantelli", at(cantelli_bound(sym("v"), mk), values), variance / (variance + k * k), chance([&](double x) { return x - mean >= k; })),
                               positive ? check("Markov", at(markov_bound(sym("m"), sym("a")), values), mean / (mean + k), chance([&](double x) { return x >= mean + k; })) : fuzz::pass()}) {
        if (bad) {
            return bad;
        }
    }
    if (!c.info.mgf || c.reach == 0.0) {
        return fuzz::pass();
    }
    const double t = c.reach * std::max(part, 0.01);
    Values with = c.values;
    with.emplace("t", t);
    with.emplace("alpha", mean + k);
    const double bound = at(chernoff_bound(*c.info.mgf, sym("alpha")), with);
    return check("Chernoff", bound, std::exp(-t * (mean + k)) * at(*c.info.mgf, with), chance([&](double x) { return x >= mean + k; }));
}
// Sums of independent signs times c_i, for which every tail is a count of the 2^n outcomes.
auto sums_law(std::int64_t seed, std::int64_t count, double part) -> Verdict {
    std::mt19937_64 g(static_cast<std::uint64_t>(seed));
    Doubles sizes;
    std::vector<Expr> widths;  // of the range [-c, c]
    std::vector<Expr> steps;
    Values values;
    double squares = 0.0;
    double all = 0.0;
    double largest = 0.0;
    for (std::int64_t i = 0; i < count; ++i) {
        const double c = 0.1 + static_cast<double>(g() % 1000) / 500.0;
        sizes.push_back(c);
        values.emplace(std::format("c{}", i), c);
        steps.push_back(sym(std::format("c{}", i)));
        widths.push_back(Expr::product({Expr::integer(2), steps.back()}));
        squares += c * c;
        all += c;
        largest = std::max(largest, c);
    }
    const double t = std::max(part, 0.01) * all;
    values.insert({{"t", t}, {"v", squares}, {"M", largest}});
    double tail = 0.0;
    const std::uint64_t outcomes = std::uint64_t{1} << static_cast<unsigned>(count);
    for (std::uint64_t o = 0; o < outcomes; ++o) {
        double sum = 0.0;
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            sum += (o >> i & 1U) != 0 ? sizes.at(i) : -sizes.at(i);
        }
        tail += sum >= t - 1e-12 ? 1.0 / static_cast<double>(outcomes) : 0.0;
    }
    const Expr te = sym("t");
    const auto check = [&](std::string_view what, const Expr& bound, double want) -> Verdict {
        const double got = at(bound, values);
        return near(got, want, 1e-13) && tail <= got * (1.0 + 1e-12) ? fuzz::pass() : broken(std::format("{} with tail {}", what, tail), got, want);
    };
    // With ranges of 2c the three bounds without the variance are the same number.
    const double common = std::exp(-t * t / (2.0 * squares));
    for (const Verdict& bad : {check("Hoeffding", hoeffding_bound(te, widths), common), check("McDiarmid", mcdiarmid_bound(te, widths), common), check("Azuma", azuma_bound(te, steps), common),
                               check("Bernstein", bernstein_bound(te, sym("v"), sym("M")), std::exp(-t * t / (2.0 * (squares + largest * t / 3.0))))}) {
        if (bad) {
            return bad;
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto unit = fuzz::reals(0.0, 1.0);
    const auto both = fuzz::reals(-1.0, 1.0);
    const auto order = fuzz::integers(0, 4);
    fuzz::Suite suite("fuzz: nimblecas.probdist", 40);
    const auto one = [](std::int64_t which) { return fuzz::integers(which, which); };
    suite.function("bernoulli", catalog_law, one(0), unit, unit, unit, both)
        .function("binomial", catalog_law, one(1), unit, unit, unit, both)
        .function("poisson", catalog_law, one(2), unit, unit, unit, both)
        .function("geometric", catalog_law, one(3), unit, unit, unit, both)
        .function("exponential", catalog_law, one(4), unit, unit, unit, both)
        .function("normal", catalog_law, one(5), unit, unit, unit, both)
        .function("gamma", catalog_law, one(6), unit, unit, unit, both)
        .function("discrete_uniform", catalog_law, one(7), unit, unit, unit, both)
        .function("negative_binomial", catalog_law, one(8), unit, unit, unit, both)
        .function("hypergeometric", catalog_law, one(9), unit, unit, unit, both)
        .function("continuous_uniform", catalog_law, one(10), unit, unit, unit, both)
        .function("chi_squared", catalog_law, one(11), unit, unit, unit, both)
        .function("student_t", catalog_law, one(12), unit, unit, unit, both)
        .function("beta", catalog_law, one(13), unit, unit, unit, both)
        .function("weibull", catalog_law, one(14), unit, unit, unit, both)
        .function("pareto", catalog_law, one(15), unit, unit, unit, both)
        .function("lognormal", catalog_law, one(16), unit, unit, unit, both)
        .function("characteristic_function", catalog_law, fuzz::integers(0, 11), unit, unit, unit, both)
        .function("laplace_stieltjes", catalog_law, fuzz::integers(0, 11), unit, unit, unit, both)
        .function("raw_moment", moments_law, fuzz::integers(0, 11), unit, unit, unit, order)
        .function("cumulant", moments_law, fuzz::integers(0, 11), unit, unit, unit, order)
        .function("factorial_moment", moments_law, fuzz::one_of(std::vector<std::int64_t>{0, 1, 2, 3, 7, 8}), unit, unit, unit, order)
        .function("markov_bound", tail_law, fuzz::integers(0, kFamilies - 1), unit, unit, unit, fuzz::reals(0.0, 6.0), unit)
        .function("chebyshev_bound", tail_law, fuzz::integers(0, kFamilies - 1), unit, unit, unit, fuzz::reals(0.0, 6.0), unit)
        .function("cantelli_bound", tail_law, fuzz::integers(0, kFamilies - 1), unit, unit, unit, fuzz::reals(0.0, 6.0), unit)
        .function("chernoff_bound", tail_law, fuzz::integers(0, 8), unit, unit, unit, fuzz::reals(0.0, 6.0), unit)
        .function("hoeffding_bound", sums_law, fuzz::integers(1, 1'000'000), fuzz::integers(1, 10), unit)
        .function("bernstein_bound", sums_law, fuzz::integers(1, 1'000'000), fuzz::integers(1, 10), unit)
        .function("mcdiarmid_bound", sums_law, fuzz::integers(1, 1'000'000), fuzz::integers(1, 10), unit)
        .function("azuma_bound", sums_law, fuzz::integers(1, 1'000'000), fuzz::integers(1, 10), unit);
    return suite.run();
}
