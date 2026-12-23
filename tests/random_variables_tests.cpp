// Tests for nimblecas.random_variables.
// @author Olumuyiwa Oluwasanmi
//
// Exact values are worked out by hand in the comments; decimal reference values were computed with
// mpmath 1.3 at 25 digits by quadrature of the defining integral.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
import nimblecas.evalnum;
import nimblecas.distributions;
import nimblecas.random_variables;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::ln2;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(TestContext& t, const Result<double>& r, double expected, double tolerance, std::string_view what) -> void {
    t.expect(r && std::abs(*r - expected) <= tolerance * std::max(std::abs(expected), 1e-3),
             r ? std::format("{}: got {}, expected {}", what, *r, expected)
               : std::format("{}: refused with '{}'", what, to_string_view(r.error())));
}
template <class T>
auto refused(TestContext& t, const Result<T>& r, MathError error, std::string_view what) -> void {
    t.expect(r == std::unexpected(error), std::format("{}: {}", what, r ? "accepted" : to_string_view(r.error())));
}

// Fractions from text. A typing error becomes 0 and fails the comparison.
auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational{}); }
auto qs(std::initializer_list<std::string_view> texts) -> std::vector<BigRational> {
    return texts | std::views::transform(q) | std::ranges::to<std::vector>();
}
auto same(TestContext& t, const Result<BigRational>& r, std::string_view expected, std::string_view what) -> void {
    t.expect(r && *r == q(expected),
             std::format("{}: {}, expected {}", what, r ? r->to_string() : to_string_view(r.error()), expected));
}

auto exact_variables(TestContext& t) -> void {
    const auto die = ExactVariable::uniform(qs({"1", "2", "3", "4", "5", "6"}));
    if (!die) {
        t.expect(false, "a die was refused");
        return;
    }
    const auto plus = [](const BigRational& a, const BigRational& b) { return a.add(b); };
    const auto even = [](const BigRational& x) { return x.multiply(q("1/2")).is_integer(); };
    same(t, die->mean(), "7/2", "mean of a die");
    same(t, die->variance(), "35/12", "variance of a die");
    same(t, die->raw_moment(3), "147/2", "441 / 6");
    same(t, die->central_moment(3), "0", "symmetry");
    same(t, die->raw_moment(0), "1", "moment 0");
    same(t, die->cdf(q("5/2")), "1/3", "P(X <= 5/2)");
    same(t, die->probability(even), "1/2", "even");
    same(t, die->given(even).transform([](const auto& v) { return v.mean(); }), "4", "mean of the even faces");
    same(t, die->expectation([](const BigRational& x) { return x.reciprocal().value_or(BigRational{}); }), "49/120",
         "E[1 / X] = H(6) / 6");
    const auto two = combine_independent(*die, *die, plus);
    same(t, two.probability([](const BigRational& x) { return x == q("7"); }), "1/6", "two dice show 7");
    same(t, two.variance(), "35/6", "variances add");
    // The number of ways to throw 35 with ten dice is 4395456 (OEIS A063260).
    same(t, sum_of_copies(*die, 10).transform([](const auto& s) {
        return s.probability([](const BigRational& x) { return x == q("35"); });
    }), "4395456/60466176", "ten dice show 35");
    const auto parity = die->image([&](const BigRational& x) { return q(even(x) ? "0" : "1"); });
    t.expect(parity.values() == qs({"0", "1"}) && parity.probabilities() == qs({"1/2", "1/2"}), "the image joins values");
    const auto numeric = die->to_distribution();
    close(t, numeric.and_then([](const Distribution& d) { return d.cdf(4.5); }), 2.0 / 3.0, 1e-15, "as a distribution");
    const auto joined = ExactVariable::make(qs({"2", "1", "2", "5"}), qs({"1/4", "1/2", "1/4", "0"}));
    t.expect(joined && joined->values() == qs({"1", "2"}), "values are sorted, joined and possible");

    refused(t, ExactVariable::make(qs({"1", "2"}), qs({"1/2", "1/3"})), MathError::domain_error, "a sum below 1");
    refused(t, ExactVariable::make(qs({"1", "2"}), qs({"3/2", "-1/2"})), MathError::domain_error, "a negative probability");
    refused(t, ExactVariable::make(qs({"1"}), qs({"1/2", "1/2"})), MathError::domain_error, "sizes");
    refused(t, ExactVariable::uniform({}), MathError::domain_error, "no values");
    refused(t, die->given([](const BigRational&) { return false; }), MathError::domain_error, "an impossible event");
    refused(t, sum_of_copies(*die, 0), MathError::domain_error, "no copies");
    refused(t, sum_of_copies(*die, 10'001), MathError::not_implemented, "too many copies");
}

auto exact_joint(TestContext& t) -> void {
    //        y = 0  y = 1
    // x = 0   1/2    1/4      E X = 1/4, E Y = 1/2, E XY = 1/4
    // x = 1    0     1/4
    const auto joint = ExactJoint::make(qs({"0", "1"}), qs({"0", "1"}), {qs({"1/2", "1/4"}), qs({"0", "1/4"})});
    if (!joint) {
        t.expect(false, "a table was refused");
        return;
    }
    const auto mean = [](const ExactVariable& v) { return v.mean(); };
    same(t, joint->marginal_x().mean(), "1/4", "E X");
    same(t, joint->marginal_y().mean(), "1/2", "E Y");
    same(t, joint->covariance(), "1/8", "covariance");
    same(t, joint->squared_correlation(), "1/3", "squared correlation");
    close(t, joint->correlation(), 1.0 / std::sqrt(3.0), 1e-15, "correlation");
    same(t, joint->y_given_x(q("0")).transform(mean), "1/3", "E[Y | X = 0]");
    same(t, joint->x_given_y(q("1")).transform(mean), "1/2", "E[X | Y = 1]");
    same(t, joint->explained_variance_y(), "1/12", "Var(E[Y | X]) = 3/4 (1/6)^2 + 1/4 (1/2)^2");
    same(t, joint->residual_variance_y(), "1/6", "E[Var(Y | X)] = 3/4 (2/9)");
    same(t, joint->probability([](const BigRational& x, const BigRational& y) { return x == y; }), "3/4", "P(X = Y)");
    same(t, joint->expectation([](const BigRational& x, const BigRational& y) { return x.add(y).multiply(x); }), "1/2",
         "E[X^2 + XY]");
    close(t, joint->mutual_information(), 0.5 * std::log(4.0 / 3.0) + 0.25 * std::log(2.0 / 3.0) + 0.25 * ln2, 1e-14,
          "mutual information");
    t.expect(!joint->is_independent(), "dependent");
    const auto free = ExactJoint::independent(joint->marginal_x(), joint->marginal_y());
    t.expect(free.is_independent() && free.mutual_information() == 0.0 && free.covariance().is_zero(), "independent");
    t.expect(free.image([](const BigRational& x, const BigRational& y) { return x.multiply(y); }).probabilities() ==
                 qs({"7/8", "1/8"}), "the law of a product");

    refused(t, joint->y_given_x(q("2")), MathError::domain_error, "a condition outside the table");
    refused(t, ExactJoint::make(qs({"0", "0"}), qs({"1"}), {qs({"1/2"}), qs({"1/2"})}), MathError::domain_error, "a value twice");
    refused(t, ExactJoint::make(qs({"0"}), qs({"1", "2"}), {qs({"1"})}), MathError::domain_error, "a short row");
    refused(t, ExactJoint::make(qs({"0"}), qs({"1", "2"}), {qs({"1", "0"})}).and_then([](const auto& j) {
        return j.correlation();
    }), MathError::domain_error, "the correlation with a constant");
}

auto symbolic_moments(TestContext& t) -> void {
    const Expr x = Expr::symbol("x");
    const Expr mu = Expr::symbol("mu");
    const Expr v = Expr::symbol("v");
    const Expr minus_one = Expr::integer(-1);
    const std::vector mean_and_variance{mu, v};
    const auto shifted = x.add(mu.mul(minus_one));
    // E[(x - mu)^4 / v^2 ] = 3 for every value of the parameters.
    const auto kurtosis = symbolic_expectation(shifted.pow(Expr::integer(4)).mul(v.pow(Expr::integer(-2))), x,
                                               MomentFamily::normal, mean_and_variance);
    close(t, kurtosis.and_then([](const Expr& e) { return eval_double(e, {{"mu", 1.7}, {"v", 0.3}}); }), 3.0, 1e-11,
          "normal kurtosis");
    const std::vector rate{Expr::symbol("L")};
    const auto pairs = symbolic_expectation(x.mul(x.add(minus_one)), x, MomentFamily::poisson, rate);
    close(t, pairs.and_then([](const Expr& e) { return eval_double(e, {{"L", 3.0}}); }), 9.0, 1e-14, "Poisson: E[X (X - 1)]");
    const auto constant = symbolic_expectation(mu, x, MomentFamily::poisson, rate);
    t.expect(constant && constant->is_equivalent_to(mu), "a constant is its own expectation");
    const auto first = symbolic_moment(MomentFamily::poisson, rate, 1);
    t.expect(first && first->is_equivalent_to(rate.front()), "the Poisson mean is the parameter itself");

    // Every family against the numeric moments.
    struct Case {
        MomentFamily family;
        std::vector<double> p;
        Result<Distribution> law;
    };
    using enum MomentFamily;
    const std::vector<Case> cases{
        {bernoulli, {0.3}, bernoulli_distribution(0.3)},
        {binomial, {7.0, 0.3}, binomial_distribution(7, 0.3)},
        {poisson, {2.5}, poisson_distribution(2.5)},
        {geometric, {0.4}, geometric_distribution(0.4)},
        {exponential, {1.5}, exponential_distribution(1.5)},
        {MomentFamily::normal, {0.5, 4.0}, normal_distribution(0.5, 2.0)},
        {gamma, {2.5, 1.5}, gamma_distribution(2.5, 1.5)},
        {discrete_uniform, {-2.0, 5.0}, discrete_uniform_distribution(-2, 5)},
        {negative_binomial, {2.5, 0.4}, negative_binomial_distribution(2.5, 0.4)},
        {hypergeometric, {20.0, 8.0, 5.0}, hypergeometric_distribution(20, 8, 5)},
        {continuous_uniform, {-1.0, 3.0}, uniform_distribution(-1.0, 3.0)},
        {chi_squared, {5.0}, chi_squared_distribution(5.0)},
        {beta, {2.0, 3.5}, beta_distribution(2.0, 3.5)},
        {weibull, {1.5, 2.0}, weibull_distribution(1.5, 2.0)},
        {lognormal, {0.2, 0.25}, lognormal_distribution(0.2, 0.5)},
        {student_t, {9.5}, student_t_distribution(9.5)},
        {pareto, {2.0, 9.5}, pareto_distribution(2.0, 9.5)}};
    for (const auto& [family, p, law] : cases) {
        std::vector<Expr> symbols;
        std::unordered_map<std::string, double> values;
        for (const double value : p) {
            const std::string name = std::format("p{}", symbols.size());
            symbols.push_back(Expr::symbol(name));
            values.emplace(name, value);
        }
        for (std::size_t n = 0; n <= 6; ++n) {
            const auto wanted = law.and_then([n](const Distribution& d) { return d.raw_moment(n); });
            const auto got = symbolic_moment(family, symbols, n).and_then([&](const Expr& e) { return eval_double(e, values); });
            close(t, got, wanted.value_or(kNan), 1e-10, std::format("{}: moment {}", law ? law->to_string() : "refused", n));
        }
    }
    refused(t, symbolic_moment(MomentFamily::normal, rate, 2), MathError::domain_error, "too few parameters");
    refused(t, symbolic_moment(MomentFamily::poisson, rate, 21), MathError::not_implemented, "order 21");
    refused(t, symbolic_expectation(Expr::apply("sin", {x}), x, MomentFamily::poisson, rate), MathError::domain_error,
            "not a polynomial");
    refused(t, symbolic_expectation(x.pow(minus_one), x, MomentFamily::poisson, rate), MathError::domain_error, "1 / x");
}

auto events(TestContext& t) -> void {
    const auto normal = normal_distribution(0.0, 1.0);
    const auto wait = exponential_distribution(0.5);
    const auto die = discrete_uniform_distribution(1, 6);
    if (!normal || !wait || !die) {
        t.expect(false, "families");
        return;
    }
    const std::vector<ProbabilityInterval> tails{{-kInf, -2.0}, {2.0, kInf}};
    close(t, event_probability(*normal, tails), 0.045500263896358417, 1e-14, "|Z| >= 2");
    const std::vector<ProbabilityInterval> overlapping{{1.0, 3.0}, {2.0, 4.0}, {4.0, 4.0}};
    close(t, event_probability(*die, overlapping), 2.0 / 3.0, 1e-14, "overlapping intervals count once");
    const std::vector<ProbabilityInterval> thin{{0.5, 0.5 + 0x1p-40}};
    close(t, event_probability(*normal, thin).transform([](double p) { return std::ldexp(p, 40); }), 0.35206532676429948,
          1e-10, "a thin interval");
    const std::vector<ProbabilityInterval> later{{5.0, kInf}};
    const std::vector<ProbabilityInterval> late{{3.0, kInf}};
    close(t, conditional_probability(*wait, later, late), std::exp(-1.0), 1e-14, "no memory");
    close(t, conditional_expectation(*wait, [](double x) { return x; }, late), 5.0, 1e-11, "expected end of a wait");
    const std::vector<ProbabilityInterval> ends{{1.0, 1.0}, {6.0, 6.0}};
    close(t, conditional_expectation(*die, [](double x) { return x * x; }, ends), 18.5, 1e-14, "a discrete condition");
    close(t, conditional_expectation(*normal, [](double x) { return x * x; }, tails),
          1.0 + 4.0 * 0.053990966513188063 / 0.045500263896358417, 1e-11, "E[Z^2 | |Z| >= 2]");
    const std::vector<ProbabilityInterval> never{{7.0, 8.0}};
    refused(t, conditional_probability(*die, ends, never), MathError::domain_error, "an impossible condition");
    const std::vector<ProbabilityInterval> reversed{{2.0, 1.0}};
    refused(t, event_probability(*die, reversed), MathError::domain_error, "a reversed interval");

    // A Poisson count with a gamma(3, 2) mean: mean 6 and variance 6 + 12.
    const auto mixed = gamma_distribution(3.0, 2.0).and_then([](const Distribution& y) {
        return total_mean_and_variance(y, [](double m) { return m; }, [](double m) { return m; });
    });
    t.expect(mixed && std::abs(mixed->mean - 6.0) < 1e-10 && std::abs(mixed->variance - 18.0) < 1e-9,
             "total expectation and variance");
}

auto joint_densities(TestContext& t) -> void {
    // f = x + y on the unit square: E X = 7/12, E XY = 1/3, Var X = 11/144, correlation -1/11.
    const auto flat = JointDensity::make([](double x, double y) { return x + y; }, {0.0, 1.0}, {0.0, 1.0});
    close(t, flat.and_then([](const auto& j) { return j.covariance(); }), -1.0 / 144.0, 1e-9, "covariance");
    close(t, flat.and_then([](const auto& j) { return j.correlation(); }), -1.0 / 11.0, 1e-9, "correlation");
    close(t, flat.and_then([](const auto& j) { return j.marginal_x(0.25); }), 0.75, 1e-12, "marginal");
    close(t, flat.and_then([](const auto& j) { return j.marginal_y(1.5); }), 0.0, 0.0, "marginal outside");
    close(t, flat.and_then([](const auto& j) { return j.conditional_y(0.5, 0.25); }), 1.0, 1e-12, "conditional density");
    close(t, flat.and_then([](const auto& j) { return j.conditional_expectation_y([](double y) { return y; }, 0.25); }),
          11.0 / 18.0, 1e-11, "E[Y | X = 1/4] = (1/8 + 1/3) / (3/4)");
    close(t, flat.and_then([](const auto& j) { return j.probability({0.0, 0.5}, {-1.0, 0.5}); }), 0.125, 1e-11, "a box");
    close(t, flat.and_then([](const auto& j) { return j.expectation([](double x, double y) { return x * y; }); }), 1.0 / 3.0,
          1e-11, "E XY");
    // A bivariate normal density with correlation 0.6: mutual information -log(1 - r^2) / 2.
    const auto normal = JointDensity::make([](double x, double y) {
        return std::exp(-(x * x - 1.2 * x * y + y * y) / 1.28) / (2.0 * pi * 0.8);
    }, {-kInf, kInf}, {-kInf, kInf});
    close(t, normal.and_then([](const auto& j) { return j.correlation(); }), 0.6, 1e-9, "normal: correlation");
    close(t, normal.and_then([](const auto& j) { return j.mutual_information(); }), 0.223143551314209756, 1e-8,
          "normal: mutual information");
    close(t, normal.and_then([](const auto& j) { return j.probability({0.0, kInf}, {0.0, kInf}); }),
          0.25 + std::asin(0.6) / (2.0 * pi), 1e-10, "normal: a quadrant");
    refused(t, JointDensity::make([](double, double) { return 2.0; }, {0.0, 1.0}, {0.0, 1.0}), MathError::domain_error,
            "a total of 2");
    refused(t, JointDensity::make([](double, double) { return 1.0; }, {1.0, 0.0}, {0.0, 1.0}), MathError::domain_error,
            "a reversed range");
    refused(t, flat.and_then([](const auto& j) { return j.conditional_y(0.5, 2.0); }), MathError::domain_error,
            "a condition with density 0");
}

// Like close, but relative to an expected value of any size.
auto near(TestContext& t, const Result<double>& r, double expected, double tolerance, std::string_view what) -> void {
    close(t, r.transform([expected](double v) { return v / expected; }), 1.0, tolerance, what);
}

// The probabilities of these conditions are far below the smallest double, or nearly so.
auto improbable_conditions(TestContext& t) -> void {
    const auto normal = normal_distribution(0.0, 1.0);
    const auto wait = exponential_distribution(1.0);
    const auto count = poisson_distribution(4.0);
    if (!normal || !wait || !count) {
        t.expect(false, "a parameter was refused");
        return;
    }
    const auto identity = [](double x) { return x; };
    using Event = std::vector<ProbabilityInterval>;
    // Ratios of mpmath.ncdf at 40 digits.
    near(t, conditional_probability(*normal, Event{{45.0, 46.0}}, Event{{44.0, kInf}}), 4.61472209634602917e-20, 1e-12, "a normal tail");
    near(t, conditional_probability(*normal, Event{{-46.0, -45.0}}, Event{{-kInf, -44.0}}), 4.61472209634602917e-20, 1e-12,
          "the lower tail");
    near(t, conditional_probability(*normal, Event{{45.0, 45.0000001}}, Event{{45.0, 46.0}}), 4.50220995546761829e-6, 1e-12,
          "a narrow part of a tail");
    near(t, conditional_expectation(*normal, identity, Event{{45.0, kInf}}), 45.0222003283436155, 1e-12, "the mean of a tail");
    near(t, conditional_probability(*wait, Event{{1000.0, 1001.0}}, Event{{999.0, kInf}}), std::exp(-1.0) - std::exp(-2.0), 1e-11,
          "no memory after 999");
    near(t, conditional_expectation(*wait, identity, Event{{1000.0, kInf}}), 1001.0, 1e-11, "the end of a long wait");
    near(t, conditional_probability(*count, Event{{5000.0, 5000.0}}, Event{{4999.0, kInf}}), 7.99360000102461e-4, 1e-10, "a Poisson tail");
    // Correlation 0.99: given X = x the mean of Y is 0.99 x and its deviation sqrt(1 - 0.99^2).
    const double r = 0.99;
    const auto joint = JointDensity::make([r](double x, double y) {
        return std::exp(-(x * x - 2.0 * r * x * y + y * y) / (2.0 * (1.0 - r * r))) / (2.0 * pi * std::sqrt(1.0 - r * r));
    }, {-kInf, kInf}, {-kInf, kInf});
    near(t, joint.and_then([&](const auto& j) { return j.conditional_y(7.5 * r, 7.5); }), 1.0 / std::sqrt(2.0 * pi * (1.0 - r * r)), 1e-9,
          "a density given an improbable value");
    near(t, joint.and_then([&](const auto& j) { return j.conditional_expectation_y(identity, 7.5); }), 7.5 * r, 1e-9,
          "a mean given an improbable value");
    near(t, joint.and_then([&](const auto& j) { return j.probability({5.0, kInf}, {5.0, kInf}); }), 2.0442515846701225e-7, 1e-9,
          "an improbable quadrant");
}

auto scales_of_a_density(TestContext& t) -> void {
    for (const double s : {1e-100, 1e-8, 1e8, 1e100}) {
        const auto normal = [s](double x, double y) {
            const double u = x / s;
            const double v = y / s;
            return std::exp(-(u * u - 1.2 * u * v + v * v) / 1.28) / (2.0 * pi * 0.8) / s / s;
        };
        const auto box = JointDensity::make(normal, {-9.0 * s, 9.0 * s}, {-9.0 * s, 9.0 * s});
        near(t, box.and_then([](const auto& j) { return j.correlation(); }), 0.6, 1e-9, std::format("correlation at the scale {}", s));
        if (std::abs(std::log10(s)) < 10.0) {
            const auto plane = JointDensity::make(normal, {-kInf, kInf}, {-kInf, kInf});
            near(t, plane.and_then([](const auto& j) { return j.covariance(); }), 0.6 * s * s, 1e-9, std::format("covariance at the scale {}", s));
        }
    }
    // Probabilities (1 +- 2^-40) / 4: the information is e^2 / 2 + e^4 / 12 + ... for e = 2^-40.
    const auto weak = ExactJoint::make(qs({"0", "1"}), qs({"0", "1"}),
                                       {qs({"1099511627777/4398046511104", "1099511627775/4398046511104"}),
                                        qs({"1099511627775/4398046511104", "1099511627777/4398046511104"})});
    t.expect(weak && std::abs(weak->mutual_information() / 0x1p-81 - 1.0) < 1e-14,
             std::format("weak dependence: {}", weak ? weak->mutual_information() : kNan));
}

auto images(TestContext& t) -> void {
    const MonotoneMap exponential{.forward = [](double x) { return std::exp(x); },
                                  .inverse = [](double y) { return y > 0.0 ? std::log(y) : -kInf; },
                                  .inverse_derivative = [](double y) { return 1.0 / y; }};
    const MonotoneMap mirror{.forward = [](double x) { return -std::log(x); },
                             .inverse = [](double y) { return std::exp(-y); },
                             .inverse_derivative = [](double y) { return -std::exp(-y); }};
    const auto normal = normal_distribution(0.3, 0.7);
    const auto uniform = uniform_distribution(0.0, 1.0);
    const auto target = lognormal_distribution(0.3, 0.7);
    if (!normal || !uniform || !target) {
        t.expect(false, "families");
        return;
    }
    close(t, image_density(*normal, exponential, 2.0), target->density(2.0).value_or(kNan), 1e-13, "exp of a normal: density");
    close(t, image_cdf(*normal, exponential, 2.0), target->cdf(2.0).value_or(kNan), 1e-13, "exp of a normal: cdf");
    close(t, image_cdf(*normal, exponential, -1.0), 0.0, 0.0, "exp of a normal: below 0");
    close(t, image_quantile(*normal, exponential, 0.2), target->quantile(0.2).value_or(kNan), 1e-13, "exp of a normal: quantile");
    close(t, image_density(*uniform, mirror, 1.5), std::exp(-1.5), 1e-14, "-log U: density");
    close(t, image_cdf(*uniform, mirror, 1.5), -std::expm1(-1.5), 1e-14, "-log U: cdf");
    close(t, image_quantile(*uniform, mirror, 0.75), std::log(4.0), 1e-14, "-log U: quantile");
    refused(t, poisson_distribution(2.0).and_then([&](const Distribution& d) { return image_density(d, exponential, 1.0); }),
            MathError::not_implemented, "a discrete variable");
}

auto combinations(TestContext& t) -> void {
    using enum Combination;
    const auto check = [&](Combination op, const Result<Distribution>& x, const Result<Distribution>& y, double z,
                           double cdf, double density, std::string_view what) {
        const auto with = [&](auto f) {
            return x.and_then([&](const Distribution& a) { return y.and_then([&](const Distribution& b) { return f(op, a, b, z); }); });
        };
        if (!std::isnan(cdf)) {
            close(t, with(combination_cdf), cdf, 1e-9, std::format("{}: cdf at {}", what, z));
            close(t, with(combination_survival), 1.0 - cdf, 1e-9, std::format("{}: survival at {}", what, z));
        }
        if (!std::isnan(density)) {
            close(t, with(combination_density), density, 1e-9, std::format("{}: density at {}", what, z));
        }
    };
    const auto unit = uniform_distribution(0.0, 1.0);
    const auto normal = normal_distribution(0.0, 1.0);
    const auto die = discrete_uniform_distribution(1, 6);
    check(sum, unit, unit, 0.5, 0.125, 0.5, "U + U");
    check(sum, unit, unit, 1.25, 1.0 - 0.28125, 0.75, "U + U");
    check(difference, unit, unit, -0.5, 0.125, 0.5, "U - U");
    check(product, unit, unit, 0.25, 0.25 * (1.0 + std::log(4.0)), std::log(4.0), "U V = z has density -log z");
    check(ratio, unit, unit, 0.5, 0.25, 0.5, "U / V");
    check(ratio, unit, unit, 2.0, 0.75, 0.125, "U / V");
    check(maximum, unit, unit, 0.5, 0.25, 1.0, "max(U, V)");
    check(minimum, unit, unit, 0.5, 0.75, 1.0, "min(U, V)");
    check(product, normal, normal, 1.0, kNan, 0.134016241016994274, "the product of normal variables has density K0(|z|) / pi");
    check(ratio, normal, normal, 1.0, 0.75, 0.5 / pi, "Cauchy");
    check(sum, die, die, 7.0, 21.0 / 36.0, 1.0 / 6.0, "two dice");
    check(product, die, die, 12.0, 23.0 / 36.0, 1.0 / 9.0, "the product of two dice");
    check(ratio, die, die, 0.5, 9.0 / 36.0, 1.0 / 12.0, "the ratio of two dice");
    check(maximum, die, die, 5.0, 25.0 / 36.0, 9.0 / 36.0, "the larger of two dice");
    check(minimum, die, die, 5.0, 35.0 / 36.0, 3.0 / 36.0, "the smaller of two dice");
    check(sum, die, unit, 3.25, 2.25 / 6.0, 1.0 / 6.0, "a die and a uniform variable");
    check(sum, unit, die, 3.25, 2.25 / 6.0, 1.0 / 6.0, "the same exchanged");
    check(product, gamma_distribution(2.5, 1.0), normal_distribution(1.0, 1.0), 2.0, 0.534040000073319737,
          0.154091176768740361, "gamma times normal");
    check(ratio, lognormal_distribution(0.0, 0.5), gamma_distribution(2.5, 1.0), 3.0, 1.0 - 0.026588459761446684, kNan,
          "lognormal over gamma");
    check(sum, student_t_distribution(3.0), laplace_distribution(0.0, 1.0), 1.5, 0.799988843277532506, 0.141206709586538024,
          "t and Laplace");
    check(sum, gamma_distribution(0.5, 1.0), unit, 1.25, kNan, 0.365653824180295412, "a density with a pole");
    const auto far = gamma_distribution(0.5, 1.0).and_then([&](const Distribution& a) {
        return exponential_distribution(1.0).and_then([&](const Distribution& b) { return combination_survival(sum, a, b, 30.0); });
    });
    t.expect(far && std::abs(*far / 5.87823072790691228e-13 - 1.0) < 1e-8, "a far tail");
    // Very different scales.
    const auto wide = normal_distribution(0.0, 1e4);
    const auto narrow = normal_distribution(3.0, 1e-4);
    check(sum, wide, narrow, 3.0, 0.5, 1.0 / (1e4 * std::sqrt(2.0 * pi)), "a wide and a narrow variable");
    check(sum, narrow, wide, 3.0, 0.5, 1.0 / (1e4 * std::sqrt(2.0 * pi)), "a narrow and a wide variable");

    const auto pole = gamma_distribution(0.5, 1.0);
    const auto zero = binomial_distribution(3, 0.5);
    const auto density = [&](Combination op, const Result<Distribution>& x, const Result<Distribution>& y, double z) {
        return x.and_then([&](const Distribution& a) {
            return y.and_then([&](const Distribution& b) { return combination_density(op, a, b, z); });
        });
    };
    refused(t, density(sum, pole, pole, 1.0), MathError::not_implemented, "two poles");
    refused(t, density(product, zero, normal, 1.0), MathError::not_implemented, "an atom at 0");
    refused(t, density(ratio, normal, zero, 1.0), MathError::domain_error, "a division by 0");
    refused(t, density(sum, normal, unit, kNan), MathError::domain_error, "NaN");
}

auto closed_families(TestContext& t) -> void {
    using enum Combination;
    const auto check = [&](Combination op, const Result<Distribution>& x, const Result<Distribution>& y, std::string_view expected) {
        const auto r = x.and_then([&](const Distribution& a) {
            return y.and_then([&](const Distribution& b) { return closed_combination(op, a, b); });
        });
        t.expect((r ? r->to_string() : std::string{to_string_view(r.error())}) == expected,
                 std::format("got {}, expected {}", r ? r->to_string() : to_string_view(r.error()), expected));
    };
    check(sum, normal_distribution(1.0, 3.0), normal_distribution(2.0, 4.0), "normal(3, 5)");
    check(difference, normal_distribution(1.0, 3.0), normal_distribution(2.0, 4.0), "normal(-1, 5)");
    check(sum, gamma_distribution(2.0, 0.5), exponential_distribution(2.0), "gamma(3, 0.5)");
    check(sum, chi_squared_distribution(2.0), chi_squared_distribution(3.0), "chi_squared(5)");
    check(sum, poisson_distribution(2.0), poisson_distribution(3.0), "poisson(5)");
    check(difference, poisson_distribution(2.0), poisson_distribution(3.0), "skellam(2, 3)");
    check(sum, binomial_distribution(4, 0.25), bernoulli_distribution(0.25), "binomial(5, 0.25)");
    check(sum, levy_distribution(0.0, 1.0), levy_distribution(1.0, 4.0), "levy(1, 9)");
    check(sum, inverse_gaussian_distribution(1.0, 2.0), inverse_gaussian_distribution(2.0, 8.0), "inverse_gaussian(3, 18)");
    check(difference, exponential_distribution(4.0), exponential_distribution(4.0), "laplace(0, 0.25)");
    check(ratio, normal_distribution(0.0, 3.0), normal_distribution(0.0, 2.0), "cauchy(0, 1.5)");
    check(ratio, chi_squared_distribution(4.0), chi_squared_distribution(4.0), "f(4, 4)");
    check(minimum, exponential_distribution(1.0), exponential_distribution(2.0), "exponential(3)");
    check(maximum, bernoulli_distribution(0.5), bernoulli_distribution(0.5), "bernoulli(0.75)");
    const std::string_view none = to_string_view(MathError::not_implemented);
    check(sum, gamma_distribution(2.0, 0.5), gamma_distribution(2.0, 0.75), none);
    check(sum, normal_distribution(0.0, 1.0), cauchy_distribution(0.0, 1.0), none);
    check(product, normal_distribution(0.0, 1.0), normal_distribution(0.0, 1.0), none);
    // Quadrature against the closed family where a part of the range contributes almost nothing.
    const auto agrees = [&](Combination op, const Result<Distribution>& x, const Result<Distribution>& y, double p) {
        const auto r = x.and_then([&](const Distribution& a) {
            return y.and_then([&](const Distribution& b) {
                return closed_combination(op, a, b).and_then([&](const Distribution& c) { return c.quantile(p); }).and_then([&](double z) {
                    return combination_cdf(op, a, b, z);
                });
            });
        });
        close(t, r, p, 1e-9, "quadrature against the closed family");
    };
    agrees(product, lognormal_distribution(0.0, 0.7), lognormal_distribution(-0.5, 0.02), 0.01);
    agrees(sum, inverse_gaussian_distribution(2.7, 2.7 * 2.7), inverse_gaussian_distribution(8.0, 64.0), 0.5);
    // Here the two images of the median differ in the last digit.
    agrees(sum, inverse_gaussian_distribution(1.0000132247281028, 1.000026449631099),
           inverse_gaussian_distribution(7.407692364518971, 54.87390616735267), 0.5);
}

auto characteristic_functions(TestContext& t) -> void {
    // E[exp(i X)] of beta(2, 3) is 1F1(2; 5; i), and there is no closed form in the module.
    const auto beta = beta_distribution(2.0, 3.0).and_then([](const Distribution& d) { return characteristic_value(d, 1.0); });
    t.expect(beta && std::abs(*beta - std::complex{0.90293034210442419, 0.38134443466680474}) < 1e-13, "beta(2, 3)");
    const auto phi = [](const Result<Distribution>& d) -> CharacteristicFunction {
        return [d](double s) {
            return d.and_then([s](const Distribution& v) { return characteristic_value(v, s); }).value_or(std::complex{kNan, kNan});
        };
    };
    // Close to 0 the modulus is 1 - (pi b t)^2 / 6.
    const auto logistic = logistic_distribution(4.0, 0.01).and_then([](const auto& d) { return characteristic_value(d, -4e-12); });
    t.expect(logistic && std::abs(*logistic - std::complex{1.0, -1.6e-11}) < 1e-15, "logistic at a tiny argument");
    for (const auto& d : {normal_distribution(1.0, 2.0), cauchy_distribution(-1.0, 0.5), logistic_distribution(0.5, 1.5),
                          levy_distribution(0.0, 1.0), inverse_gaussian_distribution(2.0, 3.0)}) {
        const auto name = d ? d->to_string() : "refused";
        close(t, cdf_from_characteristic(phi(d), 1.5), d.and_then([](const auto& v) { return v.cdf(1.5); }).value_or(kNan), 1e-10,
              "cdf of " + name);
        close(t, density_from_characteristic(phi(d), 1.5), d.and_then([](const auto& v) { return v.density(1.5); }).value_or(kNan),
              1e-9, "density of " + name);
    }
    for (const auto& d : {poisson_distribution(3.5), binomial_distribution(9, 0.3), geometric_distribution(0.4),
                          negative_binomial_distribution(2.5, 0.4), skellam_distribution(1.0, 2.0)}) {
        close(t, mass_from_characteristic(phi(d), 3), d.and_then([](const auto& v) { return v.density(3.0); }).value_or(kNan), 1e-10,
              "mass of " + (d ? d->to_string() : "refused"));
    }
    // A wide variable has a small density, which must keep its digits.
    const auto wide = gamma_distribution(12.0, 134.0);
    close(t, density_from_characteristic(phi(wide), 1500.0).transform([](double v) { return v * 134.0; }),
          wide.and_then([](const auto& v) { return v.density(1500.0); }).value_or(kNan) * 134.0, 1e-9, "a wide gamma variable");
    refused(t, laplace_distribution(-5.0, 0.5).and_then([](const Distribution& d) {
        return characteristic_value(d, -std::numeric_limits<double>::max());
    }), MathError::overflow, "a characteristic function at the largest double");
    refused(t, cdf_from_characteristic(phi(poisson_distribution(3.0)), 1.5), MathError::not_converged, "a lattice variable");
    refused(t, cdf_from_characteristic(phi(gamma_distribution(1.0, 1.0)), 1.5), MathError::not_converged, "a slow decay");
}

auto limits(TestContext& t) -> void {
    const auto wait = exponential_distribution(1.0);
    const auto fair = bernoulli_distribution(0.5);
    const auto unit = uniform_distribution(0.0, 1.0);
    if (!wait || !fair || !unit) {
        t.expect(false, "families");
        return;
    }
    // E|X - 1|^3 = 12 / e - 2 for an exponential variable.
    const auto sum = central_limit_cdf(*wait, 100, 110.0);
    t.expect(sum && std::abs(sum->value - 0.84134474606854293) < 1e-14 &&
                 std::abs(sum->error_bound - 0.4748 * 2.41455329405730786 / 10.0) < 1e-10, "100 exponential variables");
    const auto exact = gamma_distribution(100.0, 1.0).and_then([](const Distribution& d) { return d.cdf(110.0); });
    t.expect(sum && exact && std::abs(*exact - sum->value) <= sum->error_bound, "the bound holds");
    refused(t, student_t_distribution(2.5).and_then([](const Distribution& d) { return central_limit_cdf(d, 10, 0.0); }),
            MathError::undefined_value, "no third moment");
    refused(t, central_limit_cdf(*wait, 0, 1.0), MathError::domain_error, "no copies");

    const auto rate = [](const Result<Distribution>& d, double a) {
        return d.and_then([a](const Distribution& v) { return cramer_rate(v, a); });
    };
    close(t, rate(normal_distribution(1.0, 2.0), 4.0), 9.0 / 8.0, 1e-11, "normal: (a - mean)^2 / (2 variance)");
    close(t, rate(wait, 3.0), 2.0 - std::log(3.0), 1e-11, "exponential: a - 1 - log a");
    close(t, rate(wait, 0.25), -0.75 + std::log(4.0), 1e-11, "exponential, below the mean");
    close(t, rate(poisson_distribution(2.0), 5.0), 5.0 * std::log(2.5) - 3.0, 1e-11, "Poisson: a log(a / m) - a + m");
    close(t, rate(bernoulli_distribution(0.3), 0.6), 0.6 * ln2 + 0.4 * std::log(4.0 / 7.0), 1e-11, "Bernoulli: relative entropy");
    close(t, rate(fair, 1.0), ln2, 1e-14, "all heads");
    close(t, rate(fair, 0.5), 0.0, 0.0, "at the mean");
    close(t, rate(unit, 0.75), 0.408638820402771158, 1e-11, "uniform");
    close(t, rate(beta_distribution(2.0, 3.0), 0.6), 0.484260961592215557, 1e-10, "beta, by quadrature");
    refused(t, rate(normal_distribution(-5.0, 3.0), -std::numeric_limits<double>::max()), MathError::overflow, "a rate beyond double");
    close(t, rate(beta_distribution(2.0, 3.0), 0.01), 6.13188011766736178, 1e-11, "beta, by the series for a large argument");
    close(t, rate(beta_distribution(2.0, 3.0), 0.999), 17.8420495400112779, 1e-11, "beta, close to 1");
    close(t, rate(beta_distribution(6.387711397663611, 5.5), 1e-100), 1463.01165143354794, 1e-9, "beta, very close to 0");
    close(t, rate(beta_distribution(1.0556930288976658, 1.0), 1.2443798299361979e-188), 455.740903942662451, 1e-9, "beta, closer still");
    refused(t, rate(fair, 1.5), MathError::undefined_value, "outside the support");
    refused(t, rate(unit, 1.0), MathError::undefined_value, "an end without an atom");
    refused(t, rate(student_t_distribution(5.0), 1.0), MathError::not_implemented, "a heavy tail");
    refused(t, cumulant_generating(*wait, 1.0), MathError::undefined_value, "an infinite generating function");
    // P(at least 60 heads of 100) = 0.0284 is below its bound 0.1335.
    close(t, chernoff_mean_bound(*fair, 100, 0.6), std::exp(-100.0 * (0.6 * std::log(1.2) + 0.4 * std::log(0.8))), 1e-10,
          "60 heads of 100");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.random_variables")
        .test("exact_variables", exact_variables)
        .test("exact_joint", exact_joint)
        .test("symbolic_moments", symbolic_moments)
        .test("events", events)
        .test("joint_densities", joint_densities)
        .test("improbable_conditions", improbable_conditions)
        .test("scales_of_a_density", scales_of_a_density)
        .test("images", images)
        .test("combinations", combinations)
        .test("closed_families", closed_families)
        .test("characteristic_functions", characteristic_functions)
        .test("limits", limits)
        .run();
}
