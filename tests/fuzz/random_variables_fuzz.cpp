// Fuzz tests for nimblecas.random_variables (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.distributions;
import nimblecas.random_variables;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::agree;
using fuzz::integers;
using fuzz::magnitudes;
using fuzz::reals;
using fuzz::Source;
using fuzz::Verdict;

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto known(const Result<double>& r) -> double { return r.value_or(kNan); }
// One comparison of several: if it cannot be made, the others still count.
auto compared(std::string_view what, Verdict v) -> Verdict {
    return v && v != fuzz::skip() ? Verdict{std::format("{}: {}", what, *v)} : fuzz::pass();
}
auto when(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string{what}}; }

// The first complaint.
auto all_of(std::initializer_list<Verdict> verdicts) -> Verdict {
    const auto bad = std::ranges::find_if(verdicts, [](const Verdict& v) { return v.has_value(); });
    return bad == verdicts.end() ? fuzz::pass() : *bad;
}

auto ratio(std::int64_t a, std::int64_t b) -> BigRational {
    return BigRational::from_int(a).divide(BigRational::from_int(b)).value_or(BigRational{});
}
const BigRational kZero = BigRational::from_int(0);
const BigRational kOne = BigRational::from_int(1);
auto plus(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }

// --- Exact variables ---

auto draw_weights(Source& s, std::size_t n) -> std::vector<BigRational> {
    std::vector<std::int64_t> w(n);
    std::ranges::generate(w, [&] { return s.chance(0.2) ? 0 : integers(1, 9).draw(s); });
    w.front() += 1;
    const std::int64_t total = std::ranges::fold_left(w, std::int64_t{0}, std::plus<>{});
    return w | std::views::transform([&](std::int64_t v) { return ratio(v, total); }) | std::ranges::to<std::vector>();
}
auto draw_values(Source& s, std::size_t n) -> std::vector<BigRational> {
    std::set<BigRational> values;
    while (values.size() < n) {
        values.insert(ratio(integers(-12, 12).draw(s), integers(1, 4).draw(s)));
    }
    return {values.begin(), values.end()};
}

struct Exact {
    ExactVariable value;
    [[nodiscard]] auto to_string() const -> std::string {
        std::string text = "Exact{";
        for (const auto& [x, p] : std::views::zip(value.values(), value.probabilities())) {
            text += std::format(" {}: {}", x.to_string(), p.to_string());
        }
        return text + " }";
    }
};
auto draw_exact(Source& s) -> Exact {
    while (true) {
        const std::size_t n = 1 + s.below(5);
        if (auto v = ExactVariable::make(draw_values(s, n), draw_weights(s, n))) {
            return {std::move(*v)};
        }
    }
}
auto exacts() -> fuzz::Domain<Exact> { return {.draw = draw_exact}; }

struct Table {
    std::vector<BigRational> xs;
    std::vector<BigRational> ys;
    std::vector<std::vector<BigRational>> p;
    [[nodiscard]] auto make() const -> Result<ExactJoint> { return ExactJoint::make(xs, ys, p); }
    [[nodiscard]] auto to_string() const -> std::string {
        std::string text = "Table{";
        for (const auto& [x, row] : std::views::zip(xs, p)) {
            for (const auto& [y, v] : std::views::zip(ys, row)) {
                text += std::format(" ({}, {}): {}", x.to_string(), y.to_string(), v.to_string());
            }
        }
        return text + " }";
    }
};
auto tables() -> fuzz::Domain<Table> {
    return {.draw = [](Source& s) {
        const std::size_t rows = 1 + s.below(4);
        const std::size_t columns = 1 + s.below(4);
        Table t{.xs = draw_values(s, rows), .ys = draw_values(s, columns), .p = {}};
        const auto weights = draw_weights(s, rows * columns);
        auto rest = std::span{weights};
        for (std::size_t i = 0; i < rows; ++i) {
            const auto row = rest.first(columns);
            t.p.emplace_back(row.begin(), row.end());
            rest = rest.subspan(columns);
        }
        return t;
    }};
}

auto split_mean(const Exact& x, std::int64_t cut) -> Verdict {
    const auto& v = x.value;
    const auto low = [&](const BigRational& at) { return at <= BigRational::from_int(cut); };
    const auto high = [&](const BigRational& at) { return !low(at); };
    BigRational sum = kZero;
    for (const auto& event : {RationalEvent{low}, RationalEvent{high}}) {
        const auto part = v.given(event).transform([](const ExactVariable& u) { return u.mean(); });
        sum = sum.add(v.probability(event).multiply(part.value_or(kZero)));
    }
    return when(sum == v.mean() && v.cdf(BigRational::from_int(cut)) == v.probability(low), "total expectation fails");
}

auto exact_moments(const Exact& x) -> Verdict {
    const auto& v = x.value;
    const BigRational m = v.mean();
    const auto square = v.image([](const BigRational& a) { return a.multiply(a); });
    const auto numeric = v.to_distribution();
    return all_of({when(v.variance() == v.raw_moment(2).subtract(m.multiply(m)), "variance"),
                   when(square.mean() == v.raw_moment(2) &&
                            v.expectation([](const BigRational& a) { return a.multiply(a); }) == square.mean(), "image"),
                   when(v.central_moment(1).is_zero() && v.central_moment(0) == kOne, "central moments"),
                   compared("mean", agree(numeric.and_then([](const auto& d) { return d.mean(); }), m.to_double(), 1e-13, 13.0)),
                   compared("moment 3", agree(numeric.and_then([](const auto& d) { return d.raw_moment(3); }),
                                              v.raw_moment(3).to_double(), 1e-11, 2000.0))});
}

auto copies_add(const Exact& x, int n) -> Verdict {
    const auto& v = x.value;
    const auto sum = sum_of_copies(v, static_cast<std::size_t>(n));
    if (!sum) {
        return "refused";
    }
    std::optional<ExactVariable> slow;
    for (int i = 0; i < n; ++i) {
        slow = slow ? combine_independent(*slow, v, plus) : v;
    }
    const auto times = BigRational::from_int(n);
    return when(sum->values() == slow->values() && sum->probabilities() == slow->probabilities() &&
                    sum->mean() == v.mean().multiply(times) && sum->variance() == v.variance().multiply(times) &&
                    sum->central_moment(3) == v.central_moment(3).multiply(times), "a sum of copies is wrong");
}

auto joint_laws(const Table& table) -> Verdict {
    const auto joint = table.make();
    if (!joint) {
        return "refused";
    }
    const auto x = joint->marginal_x();
    const auto y = joint->marginal_y();
    const BigRational cross = joint->expectation([](const BigRational& a, const BigRational& b) { return a.multiply(b); });
    const BigRational covariance = joint->covariance();
    // Var(X + Y) = Var X + Var Y + 2 Cov(X, Y).
    const BigRational both = x.variance().add(y.variance()).add(covariance).add(covariance);
    const auto squared = joint->squared_correlation();
    const double information = joint->mutual_information();
    return all_of({when(covariance == cross.subtract(x.mean().multiply(y.mean())), "covariance"),
                   when(joint->image(plus).variance() == both, "the variance of a sum"),
                   when(joint->explained_variance_y().add(joint->residual_variance_y()) == y.variance(), "total variance"),
                   when(!squared || *squared <= kOne, "a correlation above 1"),
                   when(!squared || std::abs(std::pow(known(joint->correlation()), 2) - squared->to_double()) < 1e-14, "correlation"),
                   when(joint->is_independent() ? information < 1e-14 && covariance.is_zero() : information > 0.0,
                        "mutual information")});
}

// P(Y = y | X = x) P(X = x) = P(X = x | Y = y) P(Y = y) = P(X = x, Y = y).
auto bayes(const Table& table) -> Verdict {
    const auto joint = table.make();
    if (!joint) {
        return "refused";
    }
    const auto at = [](const ExactVariable& v, const BigRational& value) {
        return v.probability([&](const BigRational& u) { return u == value; });
    };
    for (const BigRational& x : table.xs) {
        for (const BigRational& y : table.ys) {
            const BigRational p = joint->probability([&](const BigRational& a, const BigRational& b) { return a == x && b == y; });
            const auto one = joint->y_given_x(x).transform([&](const auto& v) { return at(v, y).multiply(at(joint->marginal_x(), x)); });
            const auto two = joint->x_given_y(y).transform([&](const auto& v) { return at(v, x).multiply(at(joint->marginal_y(), y)); });
            if (one.value_or(kZero) != p || two.value_or(kZero) != p) {
                return "Bayes' theorem fails";
            }
        }
    }
    const auto free = ExactJoint::independent(joint->marginal_x(), joint->marginal_y());
    return when(free.is_independent() && free.mutual_information() == 0.0, "a product table is dependent");
}

// --- Symbolic moments ---

struct Family {
    MomentFamily family;
    std::vector<double> p;
    Distribution law;
    [[nodiscard]] auto to_string() const -> std::string { return law.to_string(); }
};
auto families() -> fuzz::Domain<Family> {
    return {.draw = [](Source& s) {
        while (true) {
            using enum MomentFamily;
            const double a = reals(0.5, 6.0).draw(s);
            const double b = reals(0.5, 3.0).draw(s);
            const double p = reals(0.05, 0.95).draw(s);
            const auto n = static_cast<double>(integers(0, 9).draw(s));
            const auto build = [&]() -> std::tuple<MomentFamily, std::vector<double>, Result<Distribution>> {
                switch (s.below(15)) {
                    case 0: return {bernoulli, {p}, bernoulli_distribution(p)};
                    case 1: return {binomial, {n, p}, binomial_distribution(static_cast<std::int64_t>(n), p)};
                    case 2: return {poisson, {a}, poisson_distribution(a)};
                    case 3: return {geometric, {p}, geometric_distribution(p)};
                    case 4: return {exponential, {b}, exponential_distribution(b)};
                    case 5: return {normal, {a, b * b}, normal_distribution(a, b)};
                    case 6: return {gamma, {a, b}, gamma_distribution(a, b)};
                    case 7: return {discrete_uniform, {-3.0, n}, discrete_uniform_distribution(-3, static_cast<std::int64_t>(n))};
                    case 8: return {negative_binomial, {a, p}, negative_binomial_distribution(a, p)};
                    case 9: return {continuous_uniform, {-b, a}, uniform_distribution(-b, a)};
                    case 10: return {chi_squared, {a}, chi_squared_distribution(a)};
                    case 11: return {beta, {a, b}, beta_distribution(a, b)};
                    case 12: return {weibull, {b, a}, weibull_distribution(b, a)};
                    case 13: return {student_t, {a + 4.5}, student_t_distribution(a + 4.5)};
                    default: return {pareto, {b, a + 4.5}, pareto_distribution(b, a + 4.5)};
                }
            };
            auto [family, values, law] = build();
            if (law) {
                return Family{family, std::move(values), *law};
            }
        }
    }};
}

auto symbolic_is_numeric(const Family& f, double a, double b, double c) -> Verdict {
    const Expr x = Expr::symbol("x");
    std::vector<Expr> symbols;
    std::unordered_map<std::string, double> values{{"a", a}, {"b", b}, {"c", c}};
    for (const double v : f.p) {
        const std::string name = std::format("p{}", symbols.size());
        symbols.push_back(Expr::symbol(name));
        values.emplace(name, v);
    }
    // (a + b x)^2 (c + x^2)
    const Expr linear = Expr::symbol("a").add(Expr::symbol("b").mul(x));
    const Expr polynomial = linear.pow(Expr::integer(2)).mul(Expr::symbol("c").add(x.pow(Expr::integer(2))));
    const auto value = symbolic_expectation(polynomial, x, f.family, symbols).and_then([&](const Expr& e) {
        return eval_double(e, values);
    });
    std::vector<double> m;
    for (std::size_t n = 0; n <= 4; ++n) {
        const auto r = f.law.raw_moment(n);
        if (!r) {
            return fuzz::skip();
        }
        m.push_back(*r);
    }
    const double wanted = a * a * (c + m.at(2)) + 2.0 * a * b * (c * m.at(1) + m.at(3)) + b * b * (c * m.at(2) + m.at(4));
    const double size = a * a * (std::abs(c) + m.at(2)) + 2.0 * std::abs(a * b) * (std::abs(c * m.at(1)) + std::abs(m.at(3))) +
                        b * b * (std::abs(c) * m.at(2) + m.at(4));
    return value ? agree(value, wanted, 1e-10, size) : Verdict{"refused"};
}

// --- Numeric variables ---

auto draw_scale(Source& s) -> double { return magnitudes(-2.0, 2.0).draw(s); }

auto draw_continuous(Source& s) -> Result<Distribution> {
    const double m = reals(-5.0, 5.0).draw(s);
    const double c = draw_scale(s);
    const double a = reals(1.0, 12.0).draw(s);
    switch (s.below(12)) {
        case 0: return normal_distribution(m, c);
        case 1: return uniform_distribution(m, m + c);
        case 2: return exponential_distribution(c);
        case 3: return gamma_distribution(a, c);
        case 4: return beta_distribution(a, reals(1.0, 9.0).draw(s));
        case 5: return cauchy_distribution(m, c);
        case 6: return laplace_distribution(m, c);
        case 7: return logistic_distribution(m, c);
        case 8: return student_t_distribution(a);
        case 9: return weibull_distribution(a, c);
        case 10: return triangular_distribution(m, m + 0.3 * c, m + c);
        default: return lognormal_distribution(m, reals(0.1, 1.5).draw(s));
    }
}
auto draw_discrete(Source& s) -> Result<Distribution> {
    const double p = reals(0.05, 0.95).draw(s);
    switch (s.below(5)) {
        case 0: return binomial_distribution(integers(1, 40).draw(s), p);
        case 1: return poisson_distribution(reals(0.1, 30.0).draw(s));
        case 2: return geometric_distribution(p);
        case 3: return discrete_uniform_distribution(-4, integers(-4, 20).draw(s));
        default: return negative_binomial_distribution(reals(0.5, 9.0).draw(s), p);
    }
}
auto variables(double share_of_discrete) -> fuzz::Domain<Distribution> {
    return {.draw = [share_of_discrete](Source& s) {
        while (true) {
            if (const auto d = s.chance(share_of_discrete) ? draw_discrete(s) : draw_continuous(s)) {
                return *d;
            }
        }
    }};
}

struct Operation {
    Combination op;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("op {}", static_cast<int>(op)); }
    operator Combination() const { return op; }
};
auto operations() -> fuzz::Domain<Operation> {
    return {.draw = [](Source& s) { return Operation{static_cast<Combination>(s.below(6))}; }};
}

// A pair whose combination closes, and the operation.
struct ClosedPair {
    Combination op;
    Distribution x;
    Distribution y;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("op {}: {}, {}", static_cast<int>(op), x.to_string(), y.to_string());
    }
};
auto closed_pairs() -> fuzz::Domain<ClosedPair> {
    return {.draw = [](Source& s) {
        using enum Combination;
        while (true) {
            const double m = reals(-5.0, 5.0).draw(s);
            const double n = reals(-5.0, 5.0).draw(s);
            const double c = magnitudes(-3.0, 3.0).draw(s);
            const double d = magnitudes(-3.0, 3.0).draw(s);
            const double a = reals(1.0, 9.0).draw(s);
            const double b = reals(1.0, 9.0).draw(s);
            const double p = reals(0.05, 0.95).draw(s);
            const auto pair = [&]() -> std::tuple<Combination, Result<Distribution>, Result<Distribution>> {
                switch (s.below(22)) {
                    case 0: return {sum, normal_distribution(m, c), normal_distribution(n, d)};
                    case 1: return {difference, normal_distribution(m, c), normal_distribution(n, d)};
                    case 2: return {sum, gamma_distribution(a, c), gamma_distribution(b, c)};
                    case 3: return {sum, cauchy_distribution(m, c), cauchy_distribution(n, d)};
                    case 4: return {sum, levy_distribution(m, a), levy_distribution(n, b)};
                    case 5: return {sum, poisson_distribution(a), poisson_distribution(b)};
                    case 6: return {difference, poisson_distribution(a), poisson_distribution(b)};
                    case 7: return {sum, binomial_distribution(integers(1, 30).draw(s), p), bernoulli_distribution(p)};
                    case 8: return {sum, negative_binomial_distribution(a, p), negative_binomial_distribution(b, p)};
                    case 9: return {sum, inverse_gaussian_distribution(a, a * a), inverse_gaussian_distribution(b, b * b)};
                    case 10: return {sum, noncentral_chi_squared_distribution(a, b), noncentral_chi_squared_distribution(b, a)};
                    case 11: return {difference, exponential_distribution(c), exponential_distribution(c)};
                    case 12: return {difference, gumbel_distribution(m, c), gumbel_distribution(n, c)};
                    case 13: return {ratio, gamma_distribution(a, c), gamma_distribution(b, d)};
                    case 14: return {ratio, normal_distribution(0.0, c), normal_distribution(0.0, d)};
                    case 15: return {ratio, lognormal_distribution(m, 0.7), lognormal_distribution(n, 0.2)};
                    case 16: return {product, lognormal_distribution(m, 0.7), lognormal_distribution(n, 0.02)};
                    case 17: return {minimum, exponential_distribution(c), exponential_distribution(d)};
                    case 18: return {minimum, geometric_distribution(p), geometric_distribution(a / 10.0)};
                    case 19: return {minimum, weibull_distribution(a, b), weibull_distribution(a, 2.0)};
                    case 20: return {maximum, gumbel_distribution(m, c), gumbel_distribution(n, c)};
                    default: return {maximum, frechet_distribution(a, b), frechet_distribution(a, 2.0)};
                }
            };
            const auto [op, x, y] = pair();
            if (x && y) {
                return ClosedPair{op, *x, *y};
            }
        }
    }};
}

auto closed_is_numeric(const ClosedPair& pair, double p) -> Verdict {
    const auto closed = closed_combination(pair.op, pair.x, pair.y);
    const auto z = closed.and_then([p](const Distribution& d) { return d.quantile(p); });
    if (!closed || !z) {
        return "the closed form was refused";
    }
    const auto spread = closed->quantile(0.75).and_then([&](double u) {
        return closed->quantile(0.25).transform([u](double v) { return u - v; });
    });
    const double height = closed->is_discrete() ? 1.0 : 1.0 / known(spread);
    const auto cdf = combination_cdf(pair.op, pair.x, pair.y, *z);
    return all_of({when(cdf.has_value(), "the cdf was refused"),
                   compared("cdf", agree(cdf, closed->cdf(*z), 1e-9, 1.0)),
                   compared("survival", agree(combination_survival(pair.op, pair.x, pair.y, *z), closed->survival(*z), 1e-9, 1.0)),
                   compared("density", agree(combination_density(pair.op, pair.x, pair.y, *z), closed->density(*z), 1e-8, height))});
}

auto combination_tails(Combination op, const Distribution& x, const Distribution& y, double z) -> Verdict {
    const auto sum = combination_cdf(op, x, y, z).and_then([&](double a) {
        return combination_survival(op, x, y, z).transform([a](double b) { return a + b; });
    });
    if (auto v = compared("cdf + survival", agree(sum, 1.0, 1e-9))) {
        return v;
    }
    const bool symmetric = op != Combination::difference && op != Combination::ratio;
    return symmetric ? agree(combination_cdf(op, x, y, z), combination_cdf(op, y, x, z), 1e-9, 1.0) : fuzz::pass();
}

// Two exact variables on the integers against the same with doubles.
auto exact_is_numeric(Combination op, std::int64_t a, std::int64_t b, std::int64_t n, std::int64_t z) -> Verdict {
    const auto face = [](std::int64_t low, std::int64_t count) {
        std::vector<BigRational> v;
        for (std::int64_t i = 0; i < count; ++i) {
            v.push_back(BigRational::from_int(low + i));
        }
        return ExactVariable::uniform(std::move(v));
    };
    const auto x = face(a, n);
    const auto y = face(b, n + 2);
    const auto dx = discrete_uniform_distribution(a, a + n - 1);
    const auto dy = discrete_uniform_distribution(b, b + n + 1);
    if (!x || !y || !dx || !dy || (op == Combination::ratio && b <= 0)) {
        return fuzz::skip();
    }
    const auto g = [op](const BigRational& u, const BigRational& v) {
        switch (op) {
            case Combination::sum: return u.add(v);
            case Combination::difference: return u.subtract(v);
            case Combination::product: return u.multiply(v);
            case Combination::ratio: return u.divide(v).value_or(kZero);
            case Combination::maximum: return std::max(u, v);
            default: return std::min(u, v);
        }
    };
    const auto exact = combine_independent(*x, *y, g);
    const auto at = BigRational::from_int(z);
    const auto numeric = static_cast<double>(z);
    return all_of({compared("cdf", agree(combination_cdf(op, *dx, *dy, numeric), exact.cdf(at).to_double(), 1e-12, 1.0)),
                   compared("mass", agree(combination_density(op, *dx, *dy, numeric),
                                          exact.probability([&](const BigRational& v) { return v == at; }).to_double(), 1e-12, 1.0))});
}

auto events_add_up(const Distribution& x, double a, double b, double c, double d) -> Verdict {
    const std::vector<ProbabilityInterval> first{{std::min(a, b), std::max(a, b)}};
    const std::vector<ProbabilityInterval> second{{std::min(c, d), std::max(c, d)}};
    const std::vector<ProbabilityInterval> either{first.front(), second.front()};
    const auto p = event_probability(x, first);
    const auto q = event_probability(x, second);
    const auto u = event_probability(x, either);
    if (!p || !q || !u) {
        return "refused";
    }
    const auto both = conditional_probability(x, first, second).transform([&](double r) { return r * *q; });
    return agree(*p + *q - *u, both, 1e-10, *p + *q);
}

auto conditioning_averages(const Distribution& x, double p) -> Verdict {
    const auto cut = x.quantile(p);
    if (!cut) {
        return fuzz::skip();
    }
    const auto g = [](double v) { return 1.0 / (1.0 + v * v); };
    const std::vector<ProbabilityInterval> low{{-kInf, *cut}};
    const std::vector<ProbabilityInterval> high{{std::nextafter(*cut, kInf), kInf}};
    const auto weighted = [&](const std::vector<ProbabilityInterval>& c) {
        const auto weight = event_probability(x, c);
        return weight == 0.0 ? Result<double>{0.0} : conditional_expectation(x, g, c).and_then([&](double e) {
            return weight.transform([e](double w) { return e * w; });
        });
    };
    return agree(weighted(low).and_then([&](double u) { return weighted(high).transform([u](double v) { return u + v; }); }),
                 x.expectation(g), 1e-9);
}

// A gamma mean makes a Poisson count negative binomial.
auto mixed_counts(double shape, double scale) -> Verdict {
    const auto same = [](double m) { return m; };
    const auto total = gamma_distribution(shape, scale).and_then([&](const Distribution& y) {
        return total_mean_and_variance(y, same, same);
    });
    const auto direct = negative_binomial_distribution(shape, 1.0 / (1.0 + scale));
    if (!total || !direct) {
        return fuzz::skip();
    }
    return all_of({compared("mean", agree(total->mean, direct->mean(), 1e-9)),
                   compared("variance", agree(total->variance, direct->variance(), 1e-9))});
}

// 1 / X for a gamma variable is inverse gamma.
auto reciprocal_image(double a, double c, double p) -> Verdict {
    const MonotoneMap reciprocal{.forward = [](double x) { return 1.0 / x; },
                                 .inverse = [](double y) { return 1.0 / y; },
                                 .inverse_derivative = [](double y) { return -1.0 / (y * y); }};
    const auto x = gamma_distribution(a, 1.0 / c);
    const auto y = inverse_gamma_distribution(a, c);
    const auto at = y.and_then([p](const Distribution& d) { return d.quantile(p); });
    if (!x || !at) {
        return fuzz::skip();
    }
    return all_of({compared("cdf", agree(image_cdf(*x, reciprocal, *at), p, 1e-10)),
                   compared("density", agree(image_density(*x, reciprocal, *at), y->density(*at), 1e-10)),
                   compared("quantile", agree(image_quantile(*x, reciprocal, p), *at, 1e-10))});
}

// The copula density 1 + c (2 x - 1)(2 y - 1) has correlation c / 3 and uniform marginals.
auto copula(double c, double x, double y) -> Verdict {
    const auto joint = JointDensity::make([c](double u, double v) { return 1.0 + c * (2.0 * u - 1.0) * (2.0 * v - 1.0); },
                                          {0.0, 1.0}, {0.0, 1.0});
    if (!joint) {
        return "refused";
    }
    const auto g = [](double v) { return v; };
    return all_of({compared("correlation", agree(joint->correlation(), c / 3.0, 1e-9, 1.0)),
                   compared("covariance", agree(joint->covariance(), c / 36.0, 1e-10, 1.0)),
                   compared("marginal x", agree(joint->marginal_x(x), 1.0, 1e-11)),
                   compared("marginal y", agree(joint->marginal_y(y), 1.0, 1e-11)),
                   compared("conditional", agree(joint->conditional_y(y, x), 1.0 + c * (2.0 * x - 1.0) * (2.0 * y - 1.0), 1e-11, 1.0)),
                   compared("regression", agree(joint->conditional_expectation_y(g, x), 0.5 + c * (2.0 * x - 1.0) / 6.0, 1e-10)),
                   compared("box", agree(joint->probability({0.0, x}, {0.0, y}), x * y * (1.0 + c * (1.0 - x) * (1.0 - y)), 1e-10, 1.0)),
                   compared("E XY", agree(joint->expectation([](double u, double v) { return u * v; }), 0.25 + c / 36.0, 1e-10)),
                   when(known(joint->mutual_information()) <= 0.12 * c * c + 1e-9, "mutual information")});
}

// An exponential variable has no memory, however long it has waited.
auto no_memory(double rate, double waited, double more) -> Verdict {
    const auto x = exponential_distribution(rate);
    const std::vector<ProbabilityInterval> event{{(waited + more) / rate, kInf}};
    const std::vector<ProbabilityInterval> condition{{waited / rate, kInf}};
    const double tolerance = 1e-12 + 1e-15 * waited;
    return all_of({compared("probability", agree(x.and_then([&](const Distribution& d) { return conditional_probability(d, event, condition); }),
                                                 std::exp(-more), tolerance)),
                   compared("mean", agree(x.and_then([&](const Distribution& d) {
                                return conditional_expectation(d, [](double v) { return v; }, condition);
                            }), (waited + 1.0) / rate, 1e-10))});
}

// For a normal pair of correlation r and deviation s the mean of Y at X = x is r x, and its density there does not depend on x.
auto normal_regression(double r, double z, double s) -> Verdict {
    const double rest = 1.0 - r * r;
    const auto joint = JointDensity::make([=](double x, double y) {
        const double u = x / s;
        const double v = y / s;
        return std::exp(-(u * u - 2.0 * r * u * v + v * v) / (2.0 * rest)) / (2.0 * std::numbers::pi * std::sqrt(rest)) / s / s;
    }, {-12.0 * s, 12.0 * s}, {-12.0 * s, 12.0 * s});
    if (!joint) {
        return "refused";
    }
    return all_of({compared("mean", agree(joint->conditional_expectation_y([](double y) { return y; }, z * s), r * z * s, 1e-8, s)),
                   compared("density", agree(joint->conditional_y(r * z * s, z * s), 1.0 / std::sqrt(2.0 * std::numbers::pi * rest) / s, 1e-8))});
}

// The information of the table (1 +- e) / 4 is e^2 / 2 + e^4 / 12 + e^6 / 30 + ...
auto weak_dependence(int k) -> Verdict {
    const BigRational e = BigRational::from_int(std::int64_t{1} << k).reciprocal().value_or(BigRational{});
    const BigRational quarter = BigRational::from_int(4).reciprocal().value_or(BigRational{});
    const BigRational more = quarter.add(quarter.multiply(e));
    const BigRational less = quarter.subtract(quarter.multiply(e));
    const std::vector sides{BigRational::from_int(0), BigRational::from_int(1)};
    const double x = std::ldexp(1.0, -2 * k);
    return agree(ExactJoint::make(sides, sides, {{more, less}, {less, more}}).transform([](const ExactJoint& j) { return j.mutual_information(); }),
                 x * (1.0 / 2.0 + x * (1.0 / 12.0 + x * (1.0 / 30.0 + x * (1.0 / 56.0 + x * (1.0 / 90.0))))), 1e-13);
}

// --- Transforms ---

auto closed_characteristic(const Distribution& x, double t) -> Verdict {
    // The numeric path, through a distribution that has no closed form.
    const auto numeric = affine_distribution(x, 1.0, 0.0).and_then([t](const Distribution& d) { return characteristic_value(d, t); });
    const auto direct = characteristic_value(x, t);
    if (!numeric || !direct) {
        return fuzz::skip();
    }
    return std::abs(*numeric - *direct) < 1e-9 && std::abs(*direct) <= 1.0 + 1e-12
               ? fuzz::pass()
               : Verdict{std::format("({}, {}) by quadrature and ({}, {}) directly", numeric->real(), numeric->imag(),
                                     direct->real(), direct->imag())};
}

auto inversion(const ClosedPair& pair, double p) -> Verdict {
    // The product of two characteristic functions belongs to the sum.
    const auto closed = closed_combination(Combination::sum, pair.x, pair.y);
    const auto z = closed.and_then([p](const Distribution& d) { return d.quantile(p); });
    if (pair.op != Combination::sum || !closed || !z) {
        return fuzz::skip();
    }
    const auto phi = [&](double t) {
        const std::complex bad{kNan, kNan};
        return characteristic_value(pair.x, t).value_or(bad) * characteristic_value(pair.y, t).value_or(bad);
    };
    if (closed->is_discrete()) {
        return agree(mass_from_characteristic(phi, static_cast<std::int64_t>(*z)), closed->density(*z), 1e-10, 1.0);
    }
    const auto iqr = closed->quantile(0.75).and_then([&](double u) {
        return closed->quantile(0.25).transform([u](double v) { return u - v; });
    });
    return all_of({compared("cdf", agree(cdf_from_characteristic(phi, *z), closed->cdf(*z), 1e-8, 1.0)),
                   compared("density", agree(density_from_characteristic(phi, *z), closed->density(*z), 1e-7, 1.0 / known(iqr)))});
}

auto closed_generating(const Distribution& x, double s) -> Verdict {
    const auto scale = x.standard_deviation();
    if (!scale || *scale == 0.0) {
        return fuzz::skip();
    }
    const double theta = s / *scale;
    const auto k = cumulant_generating(x, theta);
    const double mean = known(x.mean());
    return agree(k.transform([&](double v) { return v - theta * mean; }),
                 x.expectation([&](double v) { return std::exp(theta * (v - mean)); }).transform([](double m) { return std::log(m); }),
                 1e-9, 1.0 + std::abs(theta * mean));
}

auto rate_is_a_supremum(const Distribution& x, double p, double s) -> Verdict {
    const auto a = x.quantile(p);
    const auto sd = x.standard_deviation();
    if (!a || !sd || *sd == 0.0) {
        return fuzz::skip();
    }
    const auto rate = cramer_rate(x, *a);
    const auto line = cumulant_generating(x, s / *sd).transform([&](double k) { return s / *sd * *a - k; });
    if (!rate || !line) {
        return fuzz::skip();
    }
    const auto bound = chernoff_mean_bound(x, 1, *a);
    const auto tail = *a > known(x.mean()) ? x.survival(std::nextafter(*a, -kInf)) : x.cdf(*a);
    return all_of({when(*rate >= *line - 1e-10 * (1.0 + std::abs(s / *sd * *a)), "a line above the supremum"),
                   when(known(tail) <= known(bound) * (1.0 + 1e-9), "Chernoff's bound fails")});
}

// The rate of a sum of n copies at n a is n times the rate at a.
auto rate_scales(double p, int n, double share) -> Verdict {
    const double a = share;
    const auto one = bernoulli_distribution(p).and_then([a](const Distribution& d) { return cramer_rate(d, a); });
    const auto many = binomial_distribution(n, p).and_then([&](const Distribution& d) { return cramer_rate(d, n * a); });
    const double wanted = a * std::log(a / p) + (1.0 - a) * std::log((1.0 - a) / (1.0 - p));
    return all_of({compared("closed form", agree(one, wanted, 1e-11, 1.0)),
                   compared("n copies", agree(many, one.transform([n](double r) { return n * r; }), 1e-10, 1.0 * n))});
}

auto berry_esseen_holds(double shape, int n, double p) -> Verdict {
    const auto one = gamma_distribution(shape, 1.0);
    const auto sum = gamma_distribution(shape * n, 1.0);
    const auto s = sum.and_then([p](const Distribution& d) { return d.quantile(p); });
    const auto approximation = one.and_then([&](const Distribution& d) { return s.and_then([&](double v) { return central_limit_cdf(d, n, v); }); });
    if (!approximation) {
        return "refused";
    }
    return when(std::abs(approximation->value - p) <= approximation->error_bound, "outside the bound");
}

auto small(int lo, int hi) -> fuzz::Domain<int> {
    return fuzz::mapped(integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}
template <class T>
auto or_any(fuzz::Domain<T> domain) -> fuzz::Domain<T> {
    return fuzz::mixed(std::move(domain), fuzz::Arbitrary<T>::make(), 0.15);
}
auto point() -> fuzz::Domain<double> { return or_any(reals(-10.0, 10.0)); }
auto inner() -> fuzz::Domain<double> { return reals(0.01, 0.99); }

const std::vector<ProbabilityInterval> kEvent{{-1.0, 2.0}, {5.0, kInf}};
auto gaussian(double t) -> std::complex<double> { return std::exp(std::complex{-0.5 * t * t, 0.5 * t}); }

}  // namespace

auto main() -> int {
    const auto identity = MonotoneMap{.forward = [](double v) { return v; },
                                      .inverse = [](double v) { return v; },
                                      .inverse_derivative = [](double) { return 1.0; }};
    return fuzz::Suite("fuzz: nimblecas.random_variables", 60)
        .function("ExactVariable", [](std::int64_t a, std::int64_t b) {
            return ExactVariable::make({ratio(a, 7), ratio(b, 7)}, {ratio(1, 2), ratio(1, 2)}).transform([](const auto& v) {
                return v.mean().to_string();
            });
        }, integers(-1000, 1000), integers(-1000, 1000))
        .function("combine_independent", [](const Exact& x, const Exact& y) {
            return combine_independent(x.value, y.value, plus).mean().to_string();
        }, exacts(), exacts())
        .function("sum_of_copies", [](const Exact& x, int n) {
            return sum_of_copies(x.value, static_cast<std::size_t>(n)).transform([](const auto& v) { return v.mean().to_string(); });
        }, exacts(), small(0, 8))
        .function("ExactJoint", [](const Table& t) {
            return t.make().transform([](const auto& j) { return j.covariance().to_string(); });
        }, tables())
        .function("symbolic_moment", [](int family, int n) {
            const std::vector p{Expr::symbol("a"), Expr::symbol("b")};
            return symbolic_moment(static_cast<MomentFamily>(family), p, static_cast<std::size_t>(n)).transform([](const Expr& e) {
                return e.to_string();
            });
        }, small(0, 16), small(0, 22))
        .function("symbolic_expectation", [](int family, int n) {
            const std::vector p{Expr::symbol("a")};
            const Expr x = Expr::symbol("x");
            return symbolic_expectation(x.pow(Expr::integer(n)).add(x), x, static_cast<MomentFamily>(family), p)
                .transform([](const Expr& e) { return e.to_string(); });
        }, small(0, 16), small(-2, 9))
        .function("event_probability", [](const Distribution& x, double a, double b) {
            return event_probability(x, std::vector<ProbabilityInterval>{{a, b}, {0.0, 1.0}});
        }, variables(0.3), point(), point())
        .function("conditional_probability", [](const Distribution& x, double a, double b) {
            return conditional_probability(x, std::vector<ProbabilityInterval>{{a, b}}, kEvent);
        }, variables(0.3), point(), point())
        .function("conditional_expectation", [](const Distribution& x, double a) {
            return conditional_expectation(x, [a](double v) { return std::cos(a * v); }, kEvent);
        }, variables(0.3), reals(-1.0, 1.0))
        .function("total_mean_and_variance", [](const Distribution& x, double a) {
            return total_mean_and_variance(x, [a](double v) { return std::atan(v - a); }, [](double v) { return std::exp(-v * v); })
                .transform([](const MeanAndVariance& m) { return std::vector{m.mean, m.variance}; });
        }, variables(0.3), point())
        .function("JointDensity", [](double c) {
            return JointDensity::make([c](double u, double v) { return 1.0 + c * (u - 0.5) * (v - 0.5); }, {0.0, 1.0}, {0.0, 1.0})
                .and_then([](const auto& j) { return j.covariance(); });
        }, point())
        .function("image_density", [&](const Distribution& x, double y) { return image_density(x, identity, y); }, variables(0.2), point())
        .function("image_cdf", [&](const Distribution& x, double y) { return image_cdf(x, identity, y); }, variables(0.2), point())
        .function("image_quantile", [&](const Distribution& x, double p) { return image_quantile(x, identity, p); }, variables(0.2),
                  or_any(reals(0.0, 1.0)))
        .function("closed_combination", [](const ClosedPair& pair, Combination op) {
            // Half the time with another operation, which may not close.
            return closed_combination(static_cast<int>(op) % 2 == 0 ? pair.op : op, pair.x, pair.y)
                .transform([](const Distribution& d) { return d.parameters(); });
        }, closed_pairs(), operations())
        .function("combination_cdf", combination_cdf, operations(), variables(0.3), variables(0.3), point())
        .function("combination_survival", combination_survival, operations(), variables(0.3), variables(0.3), point())
        .function("combination_density", combination_density, operations(), variables(0.3), variables(0.3), point())
        .function("characteristic_value", [](const Distribution& x, double t) {
            return characteristic_value(x, t).transform([](std::complex<double> z) { return std::vector{z.real(), z.imag()}; });
        }, variables(0.3), or_any(reals(-3.0, 3.0)))
        .function("density_from_characteristic", [](double x) { return density_from_characteristic(gaussian, x); }, point())
        .function("cdf_from_characteristic", [](double x) { return cdf_from_characteristic(gaussian, x); }, point())
        .function("mass_from_characteristic", [](double m, std::int64_t k) {
            return mass_from_characteristic([m](double t) { return std::exp(m * (std::exp(std::complex{0.0, t}) - 1.0)); }, k);
        }, or_any(magnitudes(-3.0, 2.0)), integers(-5, 200))
        .function("central_limit_cdf", [](const Distribution& x, std::int64_t n, double s) {
            return central_limit_cdf(x, n, s).transform([](const BoundedApproximation& a) { return std::vector{a.value, a.error_bound}; });
        }, variables(0.3), or_any(integers(1, 1000)), point())
        .function("cumulant_generating", cumulant_generating, variables(0.3), point())
        .function("cramer_rate", cramer_rate, variables(0.3), point())
        .function("chernoff_mean_bound", chernoff_mean_bound, variables(0.3), or_any(integers(0, 1000)), point())
        // Laws.
        .law("split_mean", split_mean, exacts(), integers(-5, 5))
        .law("exact_moments", exact_moments, exacts())
        .law("copies_add", copies_add, exacts(), small(1, 5))
        .law("joint_laws", joint_laws, tables())
        .law("bayes", bayes, tables())
        .law("symbolic_is_numeric", symbolic_is_numeric, families(), reals(-3.0, 3.0), reals(-3.0, 3.0), reals(-3.0, 3.0))
        .law("closed_is_numeric", closed_is_numeric, closed_pairs(), inner())
        .law("combination_tails", combination_tails, operations(), variables(0.3), variables(0.3), reals(-10.0, 10.0))
        .law("exact_is_numeric", exact_is_numeric, operations(), integers(-4, 4), integers(-4, 4), integers(1, 6), integers(-12, 24))
        .law("events_add_up", events_add_up, variables(0.3), reals(-9.0, 9.0), reals(-9.0, 9.0), reals(-9.0, 9.0), reals(-9.0, 9.0))
        .law("conditioning_averages", conditioning_averages, variables(0.3), inner())
        .law("mixed_counts", mixed_counts, reals(0.5, 9.0), magnitudes(-1.0, 1.0))
        .law("reciprocal_image", reciprocal_image, reals(0.3, 9.0), magnitudes(-2.0, 2.0), inner())
        .law("no_memory", no_memory, magnitudes(-6.0, 6.0), magnitudes(-1.0, 5.0), reals(0.01, 20.0))
        .law("normal_regression", normal_regression, reals(-0.9, 0.9), reals(-9.0, 9.0), magnitudes(-40.0, 40.0))
        .law("weak_dependence", weak_dependence, small(5, 60))
        .law("copula", copula, reals(-1.0, 1.0), inner(), inner())
        .law("closed_characteristic", closed_characteristic, variables(0.4), reals(-2.0, 2.0))
        .law("inversion", inversion, closed_pairs(), inner())
        .law("closed_generating", closed_generating, variables(0.4), reals(-0.7, 0.7))
        .law("rate_is_a_supremum", rate_is_a_supremum, variables(0.4), inner(), reals(-3.0, 3.0))
        .law("rate_scales", rate_scales, inner(), small(1, 50), inner())
        .law("berry_esseen_holds", berry_esseen_holds, reals(0.3, 9.0), small(1, 60), inner())
        .run();
}
