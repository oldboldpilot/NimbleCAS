// Implementation of nimblecas.probdist.
// @author Olumuyiwa Oluwasanmi

module nimblecas.probdist;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

namespace nimblecas {
namespace {

// --- small exact builders (module linkage; not exported) ------------------
[[nodiscard]] auto int_(std::int64_t v) -> Expr { return Expr::integer(v); }

// -a  =  (-1) * a.
[[nodiscard]] auto neg(const Expr& a) -> Expr { return Expr::product({int_(-1), a}); }

// a^(-1)  — reciprocal, the engine's representation of division.
[[nodiscard]] auto recip(const Expr& a) -> Expr { return Expr::power(a, int_(-1)); }

// a - b  =  a + (-b).
[[nodiscard]] auto sub(const Expr& a, const Expr& b) -> Expr {
    return Expr::sum({a, neg(b)});
}

// a / b  =  a * b^(-1).
[[nodiscard]] auto ratio(const Expr& a, const Expr& b) -> Expr {
    return Expr::product({a, recip(b)});
}

[[nodiscard]] auto expf(const Expr& a) -> Expr { return Expr::apply("exp", {a}); }

// Natural log — the name the differentiation table recognises ("ln", not "log"),
// so d/dt of the cumulant generating function actually reduces via ln' = 1/u.
[[nodiscard]] auto lnf(const Expr& a) -> Expr { return Expr::apply("ln", {a}); }

// 1 - p.
[[nodiscard]] auto one_minus(const Expr& p) -> Expr { return sub(int_(1), p); }

// 1 - p + p*x  — the shared Bernoulli/Binomial affine core (x = e^t or x = z).
[[nodiscard]] auto affine_p(const Expr& p, const Expr& x) -> Expr {
    return Expr::sum({int_(1), neg(p), Expr::product({p, x})});
}

// 1 - (1-p)*x  — the shared Geometric denominator (x = z or x = e^t).
[[nodiscard]] auto geom_denom(const Expr& p, const Expr& x) -> Expr {
    return sub(int_(1), Expr::product({one_minus(p), x}));
}

[[nodiscard]] auto mgf_sym() -> Expr { return Expr::symbol(std::string(mgf_variable)); }
[[nodiscard]] auto pgf_sym() -> Expr { return Expr::symbol(std::string(pgf_variable)); }

// a + b.
[[nodiscard]] auto add(const Expr& a, const Expr& b) -> Expr { return Expr::sum({a, b}); }

// a^2.
[[nodiscard]] auto square(const Expr& a) -> Expr { return Expr::power(a, int_(2)); }

// The imaginary unit i, represented as (-1)^(1/2) with 1/2 written as 2^(-1),
// matching the module's reciprocal-power convention (no Expr::rational needed).
[[nodiscard]] auto imag_unit() -> Expr { return Expr::power(int_(-1), recip(int_(2))); }

// sum_i x_i^2 — the shared denominator core of the concentration bounds. The
// caller supplies a non-empty vector.
[[nodiscard]] auto sum_of_squares(const std::vector<Expr>& xs) -> Expr {
    std::vector<Expr> terms;
    terms.reserve(xs.size());
    for (const Expr& x : xs) {
        terms.push_back(square(x));
    }
    return Expr::sum(std::move(terms));
}

// The Gamma special function Gamma(u), the name the differentiation table uses.
[[nodiscard]] auto gammaf(const Expr& u) -> Expr { return Expr::apply("gamma", {u}); }

// e simplified from the inside out, with exp(0) = 1 and ln(1) = 0, which simplify leaves alone. The
// order matters: a division by 0 is found before a factor 0 beside it can hide it.
[[nodiscard]] auto folded(const Expr& e) -> Result<Expr> {
    const auto all = [](const std::vector<Expr>& parts) { return try_transform(parts, folded); };
    return std::visit([&]<typename Node>(const Node& node) -> Result<Expr> {
        if constexpr (std::same_as<Node, AddNode>) {
            return all(node.terms).and_then([](std::vector<Expr> t) { return simplify(Expr::sum(std::move(t))); });
        } else if constexpr (std::same_as<Node, MulNode>) {
            return all(node.factors).and_then([](std::vector<Expr> f) { return simplify(Expr::product(std::move(f))); });
        } else if constexpr (std::same_as<Node, PowerNode>) {
            return zip_results(folded(node.base), folded(node.exponent)).and_then(unpacked([](const Expr& b, const Expr& x) { return simplify(Expr::power(b, x)); }));
        } else if constexpr (std::same_as<Node, FunctionNode>) {
            return all(node.args).and_then([&](std::vector<Expr> args) -> Result<Expr> {
                const Expr whole = Expr::apply(node.name, std::move(args));
                return whole == expf(int_(0)) ? int_(1) : whole == lnf(int_(1)) ? int_(0) : simplify(whole);
            });
        } else {
            return e;
        }
    }, e.node().value);
}

// The coefficients c_0 .. c_count-1 of the series of f at `point`: c_j is the j-th derivative over j!.
[[nodiscard]] auto coefficients(const Expr& f, std::string_view variable, const Expr& point, std::size_t count) -> Result<std::vector<Expr>> {
    struct Partial {
        Expr derivative;
        std::vector<Expr> found;
        std::int64_t factorial = 1;
    };
    return try_fold(std::views::iota(0UZ, count), Partial{.derivative = f, .found = {}}, [&](Partial p, std::size_t j) {
        p.factorial *= std::max<std::int64_t>(static_cast<std::int64_t>(j), 1);
        const Expr at = substitute(p.derivative, Expr::symbol(std::string(variable)), point);
        return zip_results(folded(Expr::product({recip(int_(p.factorial)), at})), differentiate(p.derivative, variable)).transform(unpacked([&](Expr c, Expr next) {
            p.found.push_back(std::move(c));
            p.derivative = std::move(next);
            return std::move(p);
        }));
    }).transform([](Partial p) { return std::move(p.found); });
}

// The coefficient of order k at a point where f has the form 0/0: f is a product, and its factors of
// the form base^-n with a base that is 0 there make the denominator. division_by_zero for any other f
// and for a pole.
[[nodiscard]] auto quotient_coefficient(const Expr& f, std::string_view variable, const Expr& point, std::size_t k) -> Result<Expr> {
    constexpr std::size_t most = 4;  // zeros of the denominator at the point
    const Expr zero = int_(0);
    std::vector<Expr> above;
    std::vector<Expr> below;
    if (const auto product = as<MulNode>(f.node().value)) {
        for (const Expr& factor : (*product)->factors) {
            const auto power = as<PowerNode>(factor.node().value);
            const bool vanishes = power && folded(substitute((*power)->base, Expr::symbol(std::string(variable)), point)) == zero;
            const auto times = std::ranges::find_if(std::views::iota(1, static_cast<int>(most) + 1), [&](int n) { return vanishes && simplify((*power)->exponent) == int_(-n); });
            if (vanishes && *times <= static_cast<int>(most)) {
                // As factors: the derivative of base^1 would bring in base^0, which is 0^0 at the point.
                below.insert(below.end(), static_cast<std::size_t>(*times), (*power)->base);
            } else {
                above.push_back(factor);
            }
        }
    }
    if (below.empty() || k > 16) {
        return make_error<Expr>(MathError::division_by_zero);
    }
    return zip_results(coefficients(Expr::product(above), variable, point, k + most + 1), coefficients(Expr::product(below), variable, point, k + most + 1))
        .and_then(unpacked([&](const std::vector<Expr>& n, const std::vector<Expr>& d) -> Result<Expr> {
            const auto lead = std::ranges::find_if(d, [&](const Expr& c) { return c != zero; });
            const auto order = static_cast<std::size_t>(std::distance(d.begin(), lead));
            if (order > most || std::ranges::any_of(n | std::views::take(order), [&](const Expr& c) { return c != zero; })) {
                return make_error<Expr>(MathError::division_by_zero);
            }
            // n = c d, term by term.
            return try_fold(n | std::views::drop(order) | std::views::take(k + 1), std::vector<Expr>{}, [&](std::vector<Expr> c, const Expr& top) {
                std::vector<Expr> terms{top};
                for (const auto& [known, other] : std::views::zip(c | std::views::reverse, d | std::views::drop(order + 1))) {
                    terms.push_back(neg(Expr::product({known, other})));
                }
                return folded(ratio(Expr::sum(std::move(terms)), *lead)).transform([&](Expr next) {
                    c.push_back(std::move(next));
                    return std::move(c);
                });
            }).transform([](const std::vector<Expr>& c) { return c.back(); });
        }));
}

// The k-th derivative of f with respect to `variable` at `point`. Exact; it may not be
// maximally simplified.
[[nodiscard]] auto derivative_at(const Expr& f, std::string_view variable, const Expr& point, std::size_t k) -> Result<Expr> {
    return try_fold(std::views::iota(0UZ, k), f, [variable](const Expr& d, std::size_t) { return differentiate(d, variable); })
        .and_then([&](const Expr& d) { return folded(substitute(d, Expr::symbol(std::string(variable)), point)); })
        .or_else([&](MathError error) -> Result<Expr> {
            if (error != MathError::division_by_zero) {
                return make_error<Expr>(error);
            }
            const std::int64_t factorial = std::ranges::fold_left(std::views::iota(std::int64_t{1}, static_cast<std::int64_t>(k) + 1), std::int64_t{1}, std::multiplies{});
            return quotient_coefficient(f, variable, point, k).and_then([&](const Expr& c) { return folded(Expr::product({int_(factorial), c})); });
        });
}

}  // namespace

// --- catalog --------------------------------------------------------------

auto bernoulli(const Expr& p) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    return DistInfo{
        .mgf = affine_p(p, expf(t)),
        .pgf = affine_p(p, z),
        .mean = p,
        .variance = Expr::product({p, one_minus(p)}),
    };
}

auto binomial(const Expr& n, const Expr& p) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    return DistInfo{
        .mgf = Expr::power(affine_p(p, expf(t)), n),
        .pgf = Expr::power(affine_p(p, z), n),
        .mean = Expr::product({n, p}),
        .variance = Expr::product({n, p, one_minus(p)}),
    };
}

auto poisson(const Expr& lambda) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    return DistInfo{
        .mgf = expf(Expr::product({lambda, sub(expf(t), int_(1))})),
        .pgf = expf(Expr::product({lambda, sub(z, int_(1))})),
        .mean = lambda,
        .variance = lambda,
    };
}

auto geometric(const Expr& p) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    return DistInfo{
        .mgf = ratio(Expr::product({p, expf(t)}), geom_denom(p, expf(t))),
        .pgf = ratio(Expr::product({p, z}), geom_denom(p, z)),
        .mean = recip(p),                                              // 1/p
        .variance = Expr::product({one_minus(p), Expr::power(p, int_(-2))}),  // (1-p)/p^2
    };
}

auto exponential(const Expr& lambda) -> DistInfo {
    const Expr t = mgf_sym();
    return DistInfo{
        .mgf = ratio(lambda, sub(lambda, t)),   // lambda / (lambda - t)
        .pgf = std::nullopt,
        .mean = recip(lambda),                  // 1/lambda
        .variance = Expr::power(lambda, int_(-2)),  // 1/lambda^2
    };
}

auto normal(const Expr& mu, const Expr& sigma2) -> DistInfo {
    const Expr t = mgf_sym();
    // exp( mu*t + sigma2 * t^2 * (1/2) ), with 1/2 written as 2^(-1).
    const Expr exponent = Expr::sum({
        Expr::product({mu, t}),
        Expr::product({sigma2, Expr::power(t, int_(2)), Expr::power(int_(2), int_(-1))}),
    });
    return DistInfo{
        .mgf = expf(exponent),
        .pgf = std::nullopt,
        .mean = mu,
        .variance = sigma2,
    };
}

auto gamma(const Expr& alpha, const Expr& theta) -> DistInfo {
    const Expr t = mgf_sym();
    return DistInfo{
        .mgf = Expr::power(sub(int_(1), Expr::product({theta, t})), neg(alpha)),  // (1 - theta t)^(-alpha)
        .pgf = std::nullopt,
        .mean = Expr::product({alpha, theta}),                    // alpha theta
        .variance = Expr::product({alpha, Expr::power(theta, int_(2))}),  // alpha theta^2
    };
}

auto discrete_uniform(const Expr& a, const Expr& b) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    const Expr n = add(sub(b, a), int_(1));      // b - a + 1
    const Expr b1 = add(b, int_(1));             // b + 1
    return DistInfo{
        // (e^(a t) - e^((b+1) t)) / (n (1 - e^t))
        .mgf = ratio(sub(expf(Expr::product({a, t})), expf(Expr::product({b1, t}))),
                     Expr::product({n, sub(int_(1), expf(t))})),
        // (z^a - z^(b+1)) / (n (1 - z))
        .pgf = ratio(sub(Expr::power(z, a), Expr::power(z, b1)),
                     Expr::product({n, sub(int_(1), z)})),
        .mean = ratio(add(a, b), int_(2)),                       // (a + b)/2
        .variance = ratio(sub(square(n), int_(1)), int_(12)),    // (n^2 - 1)/12
    };
}

auto negative_binomial(const Expr& r, const Expr& p) -> DistInfo {
    const Expr t = mgf_sym();
    const Expr z = pgf_sym();
    // (p / (1 - (1-p) x))^r  with x = e^t (MGF) or x = z (PGF).
    return DistInfo{
        .mgf = Expr::power(ratio(p, geom_denom(p, expf(t))), r),
        .pgf = Expr::power(ratio(p, geom_denom(p, z)), r),
        .mean = Expr::product({r, one_minus(p), recip(p)}),               // r(1-p)/p
        .variance = Expr::product({r, one_minus(p), Expr::power(p, int_(-2))}),  // r(1-p)/p^2
    };
}

auto hypergeometric(const Expr& N, const Expr& K, const Expr& n) -> DistInfo {
    // MGF/PGF are Gauss-hypergeometric with no elementary closed form: omitted
    // honestly as std::nullopt rather than fabricated.
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        .mean = Expr::product({n, K, recip(N)}),                 // n K / N
        // n * K * (N-K) * (N-n) / ( N^2 (N-1) )
        .variance = Expr::product({n, K, sub(N, K), sub(N, n),
                                   recip(Expr::product({square(N), sub(N, int_(1))}))}),
    };
}

auto continuous_uniform(const Expr& a, const Expr& b) -> DistInfo {
    const Expr t = mgf_sym();
    return DistInfo{
        // (e^(t b) - e^(t a)) / (t (b - a))
        .mgf = ratio(sub(expf(Expr::product({t, b})), expf(Expr::product({t, a}))),
                     Expr::product({t, sub(b, a)})),
        .pgf = std::nullopt,
        .mean = ratio(add(a, b), int_(2)),                       // (a + b)/2
        .variance = ratio(square(sub(b, a)), int_(12)),          // (b - a)^2 / 12
    };
}

auto chi_squared(const Expr& k) -> DistInfo {
    const Expr t = mgf_sym();
    return DistInfo{
        // (1 - 2 t)^(-k/2)
        .mgf = Expr::power(sub(int_(1), Expr::product({int_(2), t})),
                           neg(ratio(k, int_(2)))),
        .pgf = std::nullopt,
        .mean = k,                                // k
        .variance = Expr::product({int_(2), k}),  // 2 k
    };
}

auto student_t(const Expr& nu) -> DistInfo {
    // The MGF does not exist (diverges for all t != 0): std::nullopt, not faked.
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        .mean = int_(0),                        // 0 (defined for nu > 1)
        .variance = ratio(nu, sub(nu, int_(2))),  // nu/(nu - 2) (defined for nu > 2)
    };
}

auto beta(const Expr& alpha, const Expr& beta) -> DistInfo {
    // MGF is a confluent hypergeometric function, no elementary closed form.
    const Expr apb = add(alpha, beta);  // alpha + beta
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        .mean = ratio(alpha, apb),      // alpha/(alpha+beta)
        // alpha beta / ( (alpha+beta)^2 (alpha+beta+1) )
        .variance = Expr::product({alpha, beta,
                                   recip(Expr::product({square(apb), add(apb, int_(1))}))}),
    };
}

auto weibull(const Expr& k, const Expr& lambda) -> DistInfo {
    // MGF has no elementary closed form (an infinite series of Gamma values).
    const Expr one_plus_1k = add(int_(1), recip(k));               // 1 + 1/k
    const Expr one_plus_2k = add(int_(1), Expr::product({int_(2), recip(k)}));  // 1 + 2/k
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        .mean = Expr::product({lambda, gammaf(one_plus_1k)}),  // lambda Gamma(1 + 1/k)
        // lambda^2 ( Gamma(1 + 2/k) - Gamma(1 + 1/k)^2 )
        .variance = Expr::product({square(lambda),
                                   sub(gammaf(one_plus_2k), square(gammaf(one_plus_1k)))}),
    };
}

auto pareto(const Expr& xm, const Expr& alpha) -> DistInfo {
    // MGF does not exist for any t > 0.
    const Expr am1 = sub(alpha, int_(1));  // alpha - 1
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        .mean = Expr::product({alpha, xm, recip(am1)}),  // alpha xm/(alpha - 1)
        // xm^2 alpha / ( (alpha-1)^2 (alpha-2) )
        .variance = Expr::product({square(xm), alpha,
                                   recip(Expr::product({square(am1), sub(alpha, int_(2))}))}),
    };
}

auto lognormal(const Expr& mu, const Expr& sigma2) -> DistInfo {
    // MGF does not exist (diverges for every t > 0); the moments are still closed.
    return DistInfo{
        .mgf = std::nullopt,
        .pgf = std::nullopt,
        // exp(mu + sigma2/2)
        .mean = expf(add(mu, ratio(sigma2, int_(2)))),
        // (exp(sigma2) - 1) exp(2 mu + sigma2)
        .variance = Expr::product({sub(expf(sigma2), int_(1)),
                                   expf(add(Expr::product({int_(2), mu}), sigma2))}),
    };
}

// --- moments / cumulants --------------------------------------------------

auto raw_moment(const Expr& mgf, std::size_t k) -> Result<Expr> {
    return derivative_at(mgf, mgf_variable, int_(0), k);
}

auto cumulant(const Expr& mgf, std::size_t k) -> Result<Expr> {
    return derivative_at(lnf(mgf), mgf_variable, int_(0), k).or_else([&](MathError error) -> Result<Expr> {
        if (error != MathError::division_by_zero || k > 20) {
            return make_error<Expr>(error);
        }
        // From the moments: m_n = sum over j of C(n-1, j-1) kappa_j m_(n-j).
        return try_transform(std::views::iota(0UZ, k + 1), [&](std::size_t j) { return raw_moment(mgf, j); }).and_then([&](const std::vector<Expr>& m) {
            return try_fold(std::views::iota(1UZ, k + 1), std::vector<Expr>{int_(0)}, [&](std::vector<Expr> kappa, std::size_t n) {
                std::vector<Expr> terms{m[n]};
                std::int64_t choose = 1;
                std::int64_t j = 1;
                for (const auto& [known, moment] : std::views::zip(kappa | std::views::drop(1), std::span{m}.first(n) | std::views::reverse)) {
                    terms.push_back(Expr::product({int_(-choose), known, moment}));
                    choose = choose * (static_cast<std::int64_t>(n) - j) / j;
                    ++j;
                }
                return folded(Expr::sum(std::move(terms))).transform([&](Expr next) {
                    kappa.push_back(std::move(next));
                    return std::move(kappa);
                });
            }).transform([](const std::vector<Expr>& kappa) { return kappa.back(); });
        });
    });
}

// --- integral transforms --------------------------------------------------

auto characteristic_function(const Expr& mgf) -> Expr {
    // phi_X(t) = M_X(i t): substitute t -> i*t.
    return substitute(mgf, mgf_sym(), Expr::product({imag_unit(), mgf_sym()}));
}

auto factorial_moment(const Expr& pgf, std::size_t k) -> Result<Expr> {
    return derivative_at(pgf, pgf_variable, int_(1), k);
}

auto laplace_stieltjes(const Expr& mgf) -> Expr {
    // LST_X(s) = M_X(-s): substitute t -> -s.
    const Expr s = Expr::symbol(std::string(laplace_variable));
    return substitute(mgf, mgf_sym(), neg(s));
}

// --- tail bounds ----------------------------------------------------------

auto markov_bound(const Expr& mean, const Expr& alpha) -> Expr {
    return ratio(mean, alpha);  // E[X] / alpha
}

auto chebyshev_bound(const Expr& variance, const Expr& k) -> Expr {
    return Expr::product({variance, Expr::power(k, int_(-2))});  // sigma^2 / k^2
}

auto cantelli_bound(const Expr& variance, const Expr& k) -> Expr {
    // sigma^2 / (sigma^2 + k^2)
    return ratio(variance, Expr::sum({variance, Expr::power(k, int_(2))}));
}

auto chernoff_bound(const Expr& mgf, const Expr& alpha) -> Expr {
    const Expr t = mgf_sym();
    // e^{-t alpha} * M_X(t)
    return Expr::product({expf(neg(Expr::product({t, alpha}))), mgf});
}

// --- concentration inequalities -------------------------------------------

auto hoeffding_bound(const Expr& t, const std::vector<Expr>& widths) -> Expr {
    // exp( -2 t^2 / sum_i (b_i - a_i)^2 )
    return expf(Expr::product({int_(-2), square(t), recip(sum_of_squares(widths))}));
}

auto bernstein_bound(const Expr& t, const Expr& variance, const Expr& bound) -> Expr {
    // exp( - t^2 / ( 2 (v + M t / 3) ) )
    const Expr mt3 = Expr::product({bound, t, recip(int_(3))});  // M t / 3
    const Expr denom = Expr::product({int_(2), add(variance, mt3)});
    return expf(Expr::product({int_(-1), square(t), recip(denom)}));
}

auto mcdiarmid_bound(const Expr& t, const std::vector<Expr>& diffs) -> Expr {
    // exp( -2 t^2 / sum_i c_i^2 )
    return expf(Expr::product({int_(-2), square(t), recip(sum_of_squares(diffs))}));
}

auto azuma_bound(const Expr& t, const std::vector<Expr>& diffs) -> Expr {
    // exp( - t^2 / ( 2 sum_i c_i^2 ) )
    const Expr denom = Expr::product({int_(2), sum_of_squares(diffs)});
    return expf(Expr::product({int_(-1), square(t), recip(denom)}));
}

}  // namespace nimblecas
