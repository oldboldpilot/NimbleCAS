// The implementation of nimblecas.gauge_scales.
// @author Olumuyiwa Oluwasanmi

module nimblecas.gauge_scales;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;

namespace nimblecas {
namespace {

using Q = BigRational;

constexpr std::size_t kMostTerms = 64;
constexpr std::size_t kMostNodes = 150;  // of a coefficient

auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto whole(std::int64_t n) -> Q { return Q::from_int(n); }

auto rational_of(const Expr& e) -> std::optional<Q> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(c->get().value)) {
        return whole(n->get());
    }
    if (const auto f = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value)) {
        const auto r = Q::make(BigInt::from_i64(f->get().first), BigInt::from_i64(f->get().second));
        return r ? std::optional{*r} : std::nullopt;
    }
    return std::nullopt;
}

// -1, 0 or 1: how the gauge compares with 1.
auto size_of(const Gauge& g) -> int {
    if (!g.rates.empty()) {
        return g.rates.front().coefficient.sign();
    }
    if (!g.power.is_zero()) {
        return -g.power.sign();
    }
    return g.log_power.is_zero() ? g.loglog_power.sign() : g.log_power.sign();
}
auto less(const Gauge& a, const Gauge& b) -> bool { return compare_gauges(a, b) < 0; }

// --- Series in gauges ------------------------------------------------------------------------

// not_converged stands for "more terms are needed" until the caller gives up.
constexpr MathError kMoreTerms = MathError::not_converged;

struct Series {
    std::vector<GaugeTerm> terms;
    std::optional<Gauge> error;
};

auto sign_of(const Expr& c) -> Result<int> {
    if (const auto q = rational_of(c)) {
        return q->sign();
    }
    if (const auto box = enclose(c, {}); box && std::abs(box->value) > box->radius) {
        return box->value > 0 ? 1 : -1;
    }
    return prove_zero(c).and_then([](Proof p) { return p == Proof::yes ? Result<int>{0} : make_error<int>(MathError::not_implemented); });
}

class Expander {
public:
    Expander(std::string_view epsilon, std::size_t most) : epsilon_(epsilon), most_(most) {}

    [[nodiscard]] auto of(const Expr& e) const -> Result<Series> {
        return std::visit(
            [&]<class T>(const T& node) -> Result<Series> {
                if constexpr (std::same_as<T, SymbolNode>) {
                    if (node.name == epsilon_) {
                        return single(num(1), Gauge{.rates = {}, .power = whole(1), .log_power = {}, .loglog_power = {}});
                    }
                    return node.name == "pi" || node.name == "e" ? constant(e) : make_error<Series>(MathError::domain_error);
                } else if constexpr (std::same_as<T, ConstantNode>) {
                    return constant(e);
                } else if constexpr (std::same_as<T, AddNode>) {
                    return try_fold(node.terms, Series{}, [&](const Series& a, const Expr& t) { return of(t).and_then([&](const Series& b) { return sum(a, b); }); });
                } else if constexpr (std::same_as<T, MulNode>) {
                    return try_fold(node.factors, single(num(1), {}), [&](const Series& a, const Expr& t) { return of(t).and_then([&](const Series& b) { return product(a, b); }); });
                } else if constexpr (std::same_as<T, PowerNode>) {
                    if (node.base == Expr::symbol("e")) {
                        return of(node.exponent).and_then([&](const Series& s) { return exponential(s); });
                    }
                    if (const auto q = rational_of(node.exponent)) {
                        return of(node.base).and_then([&](const Series& s) { return power(s, *q); });
                    }
                    return of(node.base).and_then([&](const Series& s) { return logarithm(s); }).and_then([&](const Series& l) {
                        return of(node.exponent).and_then([&](const Series& c) { return product(l, c); });
                    }).and_then([&](const Series& s) { return exponential(s); });
                } else {
                    return node.args.size() == 1 ? of(node.args.front()).and_then([&](const Series& s) { return function(node.name, s); })
                                                 : make_error<Series>(MathError::not_implemented);
                }
            },
            e.node().value);
    }

private:
    static auto single(const Expr& c, const Gauge& g) -> Series { return {.terms = {{c, g}}, .error = std::nullopt}; }
    static auto constant(const Expr& c) -> Result<Series> { return c == num(0) ? Series{} : single(c, {}); }

    // Terms with the same gauge added, zeros and what the error hides left out, and no more than the most.
    [[nodiscard]] auto settled(std::vector<GaugeTerm> terms, std::optional<Gauge> error) const -> Result<Series> {
        std::ranges::stable_sort(terms, [](const GaugeTerm& a, const GaugeTerm& b) { return less(b.gauge, a.gauge); });
        Series out{.terms = {}, .error = std::move(error)};
        auto t = terms.begin();
        bool done = false;
        return try_repeat([&] { return !done && t != terms.end(); }, [&]() -> Result<void> {
            const auto end = std::ranges::find_if(t, terms.end(), [&](const GaugeTerm& u) { return !(u.gauge == t->gauge); });
            if (out.error && !less(*out.error, t->gauge)) {
                done = true;
                return {};
            }
            if (out.terms.size() == most_) {
                out.error = t->gauge;
                done = true;
                return {};
            }
            const Expr whole_sum = Expr::sum(std::ranges::subrange(t, end) | std::views::transform(&GaugeTerm::coefficient) | std::ranges::to<std::vector<Expr>>());
            if (whole_sum.size() > kMostNodes) {
                return make_error<void>(MathError::not_implemented);
            }
            const auto c = real_form(whole_sum);
            return c.and_then(sign_of).transform([&](const auto& s) {
                if (s != 0) {
                    out.terms.push_back({*c, t->gauge});
                }
                t = end;
            });
        }).and_then([&]() -> Result<Series> { return std::move(out); });
    }
    [[nodiscard]] auto sum(const Series& a, const Series& b) const -> Result<Series> {
        auto terms = a.terms;
        terms.append_range(b.terms);
        return settled(std::move(terms), larger(a.error, b.error));
    }
    [[nodiscard]] auto product(const Series& a, const Series& b) const -> Result<Series> {
        std::vector<GaugeTerm> terms;
        for (const GaugeTerm& s : a.terms) {
            for (const GaugeTerm& t : b.terms) {
                terms.push_back({s.coefficient * t.coefficient, gauge_product(s.gauge, t.gauge)});
            }
        }
        const auto times = [](const std::optional<Gauge>& e, const Series& s) -> std::optional<Gauge> {
            const auto top = s.terms.empty() ? s.error : std::optional{s.terms.front().gauge};
            return e && top ? std::optional{gauge_product(*e, *top)} : std::nullopt;
        };
        return settled(std::move(terms), larger(times(a.error, b), times(b.error, a)));
    }
    static auto larger(const std::optional<Gauge>& a, const std::optional<Gauge>& b) -> std::optional<Gauge> {
        return !a ? b : !b ? a : less(*a, *b) ? b : a;
    }

    // The sum of coefficient(k) u^k for a small u.
    template <class F>
    [[nodiscard]] auto taylor(const Series& u, F coefficient) const -> Result<Series> {
        Series total;
        Series powers = single(num(1), {});
        const auto top = u.terms.empty() ? u.error : std::optional{u.terms.front().gauge};
        return try_find_first(std::views::iota(0UZ, most_ + 1), [&](std::size_t k) -> Result<std::optional<Series>> {
            const Result<Expr> c = coefficient(k);
            return c.and_then([&](const Expr& value) { return product(powers, constant(value).value_or(Series{})); }).and_then([&](const Series& t) { return sum(total, t); }).and_then([&](const auto& next) -> Result<std::optional<Series>> {
                total = next;
                if (!top) {
                    return std::move(total);
                }
                return product(powers, u).and_then([&](const auto& up) -> Result<std::optional<Series>> {
                    powers = up;
                    // The rest is hidden by an error that is there already.
                    const auto next_top = powers.terms.empty() ? powers.error : std::optional{powers.terms.front().gauge};
                    if (!next_top || (total.error && !less(*total.error, *next_top))) {
                        return std::move(total);
                    }
                    return {};
                });
            });
        }).and_then([&](auto decided) -> Result<Series> {
            if (decided) {
                return *std::move(decided);
            }
            return sum(total, Series{.terms = {}, .error = gauge_power(*top, whole(static_cast<std::int64_t>(most_) + 1))});
        });
    }

    // s = coefficient * gauge * (1 + small).
    struct Leading {
        Expr coefficient = num(1);
        int sign = 0;
        Gauge gauge;
        Series small;
    };
    [[nodiscard]] auto leading(const Series& s) const -> Result<Leading> {
        if (s.terms.empty()) {
            return make_error<Leading>(s.error ? kMoreTerms : MathError::division_by_zero);
        }
        const auto& [c, g] = s.terms.front();
        const Gauge down = gauge_power(g, whole(-1));
        Series rest{.terms = s.terms | std::views::drop(1) | std::ranges::to<std::vector<GaugeTerm>>(), .error = s.error};
        return zip_results(sign_of(c), product(rest, single(Expr::power(c, num(-1)), down))).transform([&](const auto& parts) {
            return Leading{c, std::get<0>(parts), g, std::get<1>(parts)};
        });
    }

    [[nodiscard]] auto power(const Series& s, const Q& q) const -> Result<Series> {
        if (q.is_zero()) {
            return single(num(1), {});
        }
        if (s.terms.empty() && !s.error) {
            return q.sign() > 0 ? Result<Series>{Series{}} : make_error<Series>(MathError::division_by_zero);
        }
        if (q.is_integer() && q.sign() > 0 && q <= whole(static_cast<std::int64_t>(kMostTerms))) {
            return try_fold(std::views::iota(0, static_cast<int>(q.to_double())), single(num(1), {}), [&](const Series& a, int) { return product(a, s); });
        }
        return zip_results(leading(s), exact_expr(q)).and_then([&](const auto& parts) -> Result<Series> {
            const auto& [lead, exponent] = parts;
            if (lead.sign < 0 && !q.is_integer()) {
                return make_error<Series>(MathError::domain_error);
            }
            Q binomial = whole(1);
            return taylor(lead.small, [&](std::size_t k) {
                       const Q now = binomial;
                       const auto n = static_cast<std::int64_t>(k);
                       binomial = binomial.multiply(q.subtract(whole(n))).multiply(Q::make(BigInt::from_i64(1), BigInt::from_i64(n + 1)).value_or(Q{}));
                       return exact_expr(now);
                   })
                .and_then([&](const Series& t) { return product(t, single(Expr::power(lead.coefficient, exponent), gauge_power(lead.gauge, q))); });
        });
    }
    [[nodiscard]] auto logarithm(const Series& s) const -> Result<Series> {
        return leading(s).and_then([&](const Leading& lead) -> Result<Series> {
            if (lead.sign < 0) {
                return make_error<Series>(MathError::domain_error);
            }
            if (!lead.gauge.loglog_power.is_zero()) {
                return make_error<Series>(MathError::not_implemented);
            }
            std::vector<std::pair<Q, Gauge>> parts{{lead.gauge.power.negate(), {.rates = {}, .power = {}, .log_power = whole(1), .loglog_power = {}}},
                                                   {lead.gauge.log_power, {.rates = {}, .power = {}, .log_power = {}, .loglog_power = whole(1)}}};
            for (const ExponentialRate& r : lead.gauge.rates) {
                parts.push_back({r.coefficient, {.rates = {}, .power = r.power.negate(), .log_power = {}, .loglog_power = {}}});
            }
            const auto of_gauge = try_fold(parts, Series{}, [&](const Series& so_far, const auto& part) {
                return exact_expr(part.first).and_then([&](const Expr& c) { return sum(so_far, part.first.is_zero() ? Series{} : single(c, part.second)); });
            });
            const auto of_constant = lead.coefficient == num(1) ? Result<Series>{Series{}} : constant(Expr::apply("ln", {lead.coefficient}));
            const auto of_rest = taylor(lead.small, [](std::size_t k) -> Result<Expr> {
                const auto n = static_cast<std::int64_t>(k);
                return n == 0 ? Result<Expr>{num(0)} : Expr::rational(n % 2 == 1 ? 1 : -1, n);
            });
            return zip_results(of_gauge, of_constant, of_rest).and_then([&](const auto& all) {
                const auto& [a, b, c] = all;
                return sum(a, b).and_then([&](const Series& ab) { return sum(ab, c); });
            });
        });
    }
    // The gauges that a large, constant and small part make.
    struct Split {
        std::vector<GaugeTerm> large;
        Expr constant = num(0);
        Series small;
    };
    [[nodiscard]] static auto split(const Series& s) -> Result<Split> {
        if (s.error && size_of(*s.error) >= 0) {
            return make_error<Split>(kMoreTerms);
        }
        Split out;
        out.small.error = s.error;
        for (const GaugeTerm& t : s.terms) {
            const int size = size_of(t.gauge);
            if (size == 0) {
                out.constant = t.coefficient;
            } else {
                (size > 0 ? out.large : out.small.terms).push_back(t);
            }
        }
        return out;
    }
    [[nodiscard]] static auto exponential_of(const GaugeTerm& t) -> Result<Gauge> {
        const auto c = rational_of(t.coefficient);
        const Gauge& g = t.gauge;
        if (!c || !g.rates.empty()) {
            return make_error<Gauge>(MathError::not_implemented);
        }
        const bool plain_log = g.loglog_power.is_zero();
        if (g.power.sign() < 0 && g.log_power.is_zero() && plain_log) {
            return Gauge{.rates = {{g.power.negate(), *c}}, .power = {}, .log_power = {}, .loglog_power = {}};
        }
        if (g.power.is_zero() && g.log_power == whole(1) && plain_log) {
            return Gauge{.rates = {}, .power = c->negate(), .log_power = {}, .loglog_power = {}};
        }
        if (g.power.is_zero() && g.log_power.is_zero() && g.loglog_power == whole(1)) {
            return Gauge{.rates = {}, .power = {}, .log_power = *c, .loglog_power = {}};
        }
        return make_error<Gauge>(MathError::not_implemented);
    }
    [[nodiscard]] static auto reciprocal_factorial(std::size_t k) -> Result<Expr> {
        Q f = whole(1);
        for (std::size_t j = 2; j <= k; ++j) {
            f = f.multiply(Q::make(BigInt::from_i64(1), BigInt::from_u64(j)).value_or(Q{}));
        }
        // Beyond 20! a coefficient does not fit an expression.
        return exact_expr(f).or_else([](MathError) { return make_error<Expr>(MathError::overflow); });
    }
    [[nodiscard]] auto exponential(const Series& s) const -> Result<Series> {
        return split(s).and_then([&](const Split& parts) {
            return try_fold(parts.large, Gauge{}, [](const Gauge& g, const GaugeTerm& t) { return exponential_of(t).transform([&](const Gauge& h) { return gauge_product(g, h); }); })
                .and_then([&](const Gauge& g) {
                    const Expr c = parts.constant == num(0) ? num(1) : Expr::apply("exp", {parts.constant});
                    return taylor(parts.small, reciprocal_factorial).and_then([&](const Series& t) { return product(t, single(c, g)); });
                });
        });
    }
    // sin(c + u) for turn = 0, cos(c + u) for turn = 1.
    [[nodiscard]] auto wave(const Series& s, std::size_t turn) const -> Result<Series> {
        return split(s).and_then([&](const Split& parts) -> Result<Series> {
            if (!parts.large.empty()) {
                return make_error<Series>(MathError::not_implemented);
            }
            // cartesian_form knows the values at simple fractions of pi.
            const auto at = [&](const std::string& name) { return cartesian_form(Expr::apply(name, {parts.constant})); };
            return zip_results(at("sin"), at("cos")).and_then([&](const auto& known) -> Result<Series> {
                const auto& [sine, cosine] = known;
                return taylor(parts.small, [&](std::size_t k) {
                    const std::size_t quarter = (k + turn) % 4;
                    const Expr d = quarter % 2 == 0 ? sine : cosine;
                    return reciprocal_factorial(k).and_then([&](const Expr& f) { return real_form((quarter >= 2 ? -d : d) * f); });
                });
            });
        });
    }
    [[nodiscard]] auto quotient(const Result<Series>& a, const Result<Series>& b) const -> Result<Series> {
        return zip_results(a, b).and_then([&](const auto& parts) {
            return power(std::get<1>(parts), whole(-1)).and_then([&](const Series& down) { return product(std::get<0>(parts), down); });
        });
    }
    // atan(c + u) = atan(c) + atan(u / (1 + c^2 + c u)), and atan(1/v) = +-pi/2 - atan(v).
    [[nodiscard]] auto arctangent(const Series& s) const -> Result<Series> {
        return split(s).and_then([&](const Split& parts) -> Result<Series> {
            if (!parts.large.empty()) {
                return zip_results(power(s, whole(-1)).and_then([&](const Series& v) { return arctangent(v); }), sign_of(parts.large.front().coefficient)).and_then([&](const auto& found) {
                    const auto& [small, sign] = found;
                    return product(small, single(num(-1), {})).and_then([&](const Series& t) { return sum(single(num(sign) * Expr::symbol("pi") * *Expr::rational(1, 2), {}), t); });
                });
            }
            const Expr& c = parts.constant;
            const auto down = product(parts.small, constant(c).value_or(Series{})).and_then([&](const Series& cu) { return sum(cu, single(num(1) + c * c, {})); });
            const auto start = c == num(0) ? Result<Series>{Series{}} : constant(Expr::apply("atan", {c}));
            return quotient(parts.small, down).and_then([&](const Series& v) {
                return taylor(v, [](std::size_t k) -> Result<Expr> {
                    const auto n = static_cast<std::int64_t>(k);
                    return n % 2 == 0 ? Result<Expr>{num(0)} : Expr::rational(n % 4 == 1 ? 1 : -1, n);
                });
            }).and_then([&](const Series& t) { return start.and_then([&](const Series& a) { return sum(a, t); }); });
        });
    }
    [[nodiscard]] auto function(const std::string& name, const Series& s) const -> Result<Series> {
        if (name == "exp") {
            return exponential(s);
        }
        if (name == "ln" || name == "log") {
            return logarithm(s);
        }
        if (name == "sqrt") {
            return power(s, Q::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(Q{}));
        }
        if (name == "sin" || name == "cos") {
            return wave(s, name == "sin" ? 0 : 1);
        }
        if (name == "tan") {
            return quotient(wave(s, 0), wave(s, 1));
        }
        if (name == "atan") {
            return arctangent(s);
        }
        if (name == "sinh" || name == "cosh" || name == "tanh") {
            const auto up = exponential(s);
            const auto down = product(s, single(num(-1), {})).and_then([&](const Series& m) { return exponential(m); });
            const auto combined = [&](std::int64_t sign, const Expr& factor) {
                return zip_results(up, down).and_then([&](const auto& parts) {
                    return zip_results(product(std::get<0>(parts), single(factor, {})), product(std::get<1>(parts), single(num(sign) * factor, {}))).and_then([&](const auto& both) {
                        return sum(std::get<0>(both), std::get<1>(both));
                    });
                });
            };
            const Expr half = *Expr::rational(1, 2);
            return name == "tanh" ? quotient(combined(-1, num(1)), combined(1, num(1))) : combined(name == "sinh" ? -1 : 1, half);
        }
        return make_error<Series>(MathError::not_implemented);
    }

    std::string epsilon_;
    std::size_t most_;
};

}  // namespace

auto compare_gauges(const Gauge& a, const Gauge& b) -> std::strong_ordering {
    const int s = size_of(gauge_product(a, gauge_power(b, whole(-1))));
    return s <=> 0;
}

auto gauge_product(const Gauge& a, const Gauge& b) -> Gauge {
    Gauge out{.rates = {}, .power = a.power.add(b.power), .log_power = a.log_power.add(b.log_power), .loglog_power = a.loglog_power.add(b.loglog_power)};
    auto all = a.rates;
    all.append_range(b.rates);
    std::ranges::stable_sort(all, [](const ExponentialRate& x, const ExponentialRate& y) { return y.power < x.power; });
    for (const ExponentialRate& r : all) {
        if (!out.rates.empty() && out.rates.back().power == r.power) {
            out.rates.back().coefficient = out.rates.back().coefficient.add(r.coefficient);
        } else {
            out.rates.push_back(r);
        }
        if (out.rates.back().coefficient.is_zero()) {
            out.rates.pop_back();
        }
    }
    return out;
}

auto gauge_power(const Gauge& g, const BigRational& exponent) -> Gauge {
    if (exponent.is_zero()) {
        return {};
    }
    Gauge out{.rates = g.rates, .power = g.power.multiply(exponent), .log_power = g.log_power.multiply(exponent), .loglog_power = g.loglog_power.multiply(exponent)};
    std::ranges::for_each(out.rates, [&](ExponentialRate& r) { r.coefficient = r.coefficient.multiply(exponent); });
    return out;
}

auto gauge_expression(const Gauge& g, std::string_view epsilon) -> Result<Expr> {
    const Expr e = Expr::symbol(std::string{epsilon});
    const Expr log = Expr::apply("ln", {Expr::power(e, num(-1))});
    const auto rates = try_fold(g.rates, num(0), [&](const Expr& sum, const ExponentialRate& r) {
        return zip_results(exact_expr(r.coefficient), exact_expr(r.power.negate())).transform([&](const auto& parts) { return sum + std::get<0>(parts) * Expr::power(e, std::get<1>(parts)); });
    });
    return zip_results(rates, exact_expr(g.power), exact_expr(g.log_power), exact_expr(g.loglog_power)).and_then([&](const auto& parts) {
        const auto& [exponent, a, b, c] = parts;
        const Expr first = g.rates.empty() ? num(1) : Expr::apply("exp", {exponent});
        return simplify(first * Expr::power(e, a) * Expr::power(log, b) * Expr::power(Expr::apply("ln", {log}), c));
    });
}

auto is_asymptotic_sequence(std::span<const Gauge> scale) -> bool {
    return std::ranges::adjacent_find(scale, [](const Gauge& a, const Gauge& b) { return !less(b, a); }) == scale.end();
}

auto gauge_expansion(const Expr& f, std::string_view epsilon, std::size_t count) -> Result<GaugeExpansion> {
    if (count == 0 || count > 32 || epsilon.empty() || epsilon == "e" || epsilon == "pi" || epsilon == "i") {
        return make_error<GaugeExpansion>(MathError::domain_error);
    }
    std::size_t most = count + 2;
    std::optional<Result<GaugeExpansion>> decided;
    return try_repeat([&] { return !decided && most <= kMostTerms; }, [&]() -> Result<void> {
        const auto s = Expander(epsilon, most).of(f);
        if (!s && s.error() != kMoreTerms) {
            return make_error<void>(s.error() == MathError::division_by_zero ? MathError::domain_error : s.error());
        }
        if (s && (s->terms.size() >= count || !s->error)) {
            GaugeExpansion out{.terms = s->terms, .remainder = s->error};
            if (out.terms.size() > count) {
                out.remainder = out.terms.at(count).gauge;
                out.terms.erase(std::next(out.terms.begin(), static_cast<std::ptrdiff_t>(count)), out.terms.end());
            }
            decided = out;
            return {};
        }
        most *= 2;
        return {};
    }).and_then([&]() -> Result<GaugeExpansion> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<GaugeExpansion>(kMoreTerms);
    });
}

auto scale_coefficients(const Expr& f, std::string_view epsilon, std::span<const Gauge> scale) -> Result<std::vector<Expr>> {
    using Coefficients = std::vector<Expr>;
    if (scale.empty() || !is_asymptotic_sequence(scale)) {
        return make_error<Coefficients>(MathError::domain_error);
    }
    for (std::size_t count = 2; count <= 32; count *= 2) {
        const auto all = gauge_expansion(f, epsilon, count);
        if (!all) {
            return make_error<Coefficients>(all.error());
        }
        if (all->remainder && !less(*all->remainder, scale.back())) {
            continue;
        }
        Coefficients out(scale.size(), num(0));
        for (const GaugeTerm& t : all->terms) {
            const auto place = std::ranges::find(scale, t.gauge);
            if (place != scale.end()) {
                out.at(static_cast<std::size_t>(place - scale.begin())) = t.coefficient;
            } else if (less(scale.back(), t.gauge)) {
                return make_error<Coefficients>(MathError::domain_error);
            }
        }
        return out;
    }
    return make_error<Coefficients>(MathError::not_converged);
}

auto compare_orders(const Expr& f, const Expr& g, std::string_view epsilon) -> Result<OrderComparison> {
    return zip_results(gauge_expansion(f, epsilon, 1), gauge_expansion(g, epsilon, 1)).and_then([](const auto& both) -> Result<OrderComparison> {
        const auto& [a, b] = both;
        if (a.terms.empty() || b.terms.empty()) {
            return make_error<OrderComparison>(MathError::domain_error);
        }
        const GaugeTerm& s = a.terms.front();
        const GaugeTerm& t = b.terms.front();
        const auto order = compare_gauges(s.gauge, t.gauge);
        if (order != 0) {
            return OrderComparison{order < 0 ? OrderRelation::smaller : OrderRelation::larger, num(0)};
        }
        return real_form(s.coefficient / t.coefficient).transform([](const Expr& r) { return OrderComparison{OrderRelation::same, r}; });
    });
}

auto dominant_balances(const Expr& p, std::string_view x, std::string_view epsilon) -> Result<std::vector<Balance>> {
    using Balances = std::vector<Balance>;
    struct Term {
        std::size_t power;
        GaugeTerm lead;
    };
    const std::array<std::string, 1> names{std::string{x}};
    if (x == epsilon) {
        return make_error<Balances>(MathError::domain_error);
    }
    return polynomial_terms(p, names).and_then([&](const PolynomialTerms& all) {
        return try_fold(all, std::vector<Term>{}, [&](std::vector<Term> terms, const auto& item) {
            return gauge_expansion(item.second, epsilon, 1).transform([&](const GaugeExpansion& e) {
                if (!e.terms.empty()) {
                    terms.push_back({item.first.front(), e.terms.front()});
                }
                return terms;
            });
        });
    }).and_then([](const std::vector<Term>& terms) -> Result<Balances> {
        if (terms.size() < 2) {
            return make_error<Balances>(MathError::domain_error);
        }
        // The upper edges of Newton's polygon, whose slopes are gauges: from the lowest power on, the next
        // corner is the one that balances for the smallest x.
        Balances out;
        for (auto at = terms.begin(); std::next(at) != terms.end();) {
            const auto size_to = [&](const Term& t) {
                const Q share = Q::make(BigInt::from_i64(1), BigInt::from_u64(t.power - at->power)).value_or(Q{});
                return gauge_power(gauge_product(at->lead.gauge, gauge_power(t.lead.gauge, whole(-1))), share);
            };
            auto best = std::next(at);
            Gauge size = size_to(*best);
            Balance balance{.size = {}, .powers = {at->power, best->power}, .coefficients = {at->lead.coefficient, best->lead.coefficient}};
            for (auto t = std::next(best); t != terms.end(); ++t) {
                const Gauge other = size_to(*t);
                const auto order = compare_gauges(other, size);
                if (order < 0) {
                    balance.powers = {at->power};
                    balance.coefficients = {at->lead.coefficient};
                    size = other;
                }
                if (order <= 0) {
                    balance.powers.push_back(t->power);
                    balance.coefficients.push_back(t->lead.coefficient);
                    best = t;
                }
            }
            balance.size = size;
            out.push_back(std::move(balance));
            at = best;
        }
        std::ranges::reverse(out);
        return out;
    });
}

}  // namespace nimblecas
