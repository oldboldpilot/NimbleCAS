// @author Olumuyiwa Oluwasanmi

module nimblecas.implicit;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

constexpr std::size_t max_series_order = 128;
constexpr std::size_t max_derivative_order = 8;
constexpr std::size_t max_nodes = 1500;
constexpr std::uint32_t max_total_degree = 64;
constexpr std::size_t max_terms = 4000;
constexpr std::size_t max_work = 12000;         // digits of the data * order^2
constexpr std::size_t max_system_factor = 6;    // two equations cost this much more

// ---- polynomials in several variables -------------------------------------------------------

using Monomial = std::vector<std::uint32_t>;  // one exponent for each variable
using MultiPoly = std::map<Monomial, BigRational>;

[[nodiscard]] auto degree_of(const Monomial& m) -> std::uint32_t {
    return std::reduce(m.begin(), m.end(), std::uint32_t{0});
}

auto accumulate_term(MultiPoly& p, const Monomial& m, const BigRational& c) -> void {
    const auto [it, inserted] = p.try_emplace(m, c);
    if (!inserted) {
        it->second = it->second.add(c);
    }
    if (it->second.is_zero()) {
        p.erase(it);
    }
}

[[nodiscard]] auto multiply(const MultiPoly& a, const MultiPoly& b) -> Result<MultiPoly> {
    if (a.size() * b.size() > max_terms * 16) {
        return make_error<MultiPoly>(MathError::not_implemented);
    }
    MultiPoly out;
    for (const auto& [ma, ca] : a) {
        for (const auto& [mb, cb] : b) {
            Monomial m(ma.size());
            std::ranges::transform(ma, mb, m.begin(), std::plus{});
            if (degree_of(m) > max_total_degree) {
                return make_error<MultiPoly>(MathError::not_implemented);
            }
            accumulate_term(out, m, ca.multiply(cb));
        }
    }
    if (out.size() > max_terms) {
        return make_error<MultiPoly>(MathError::not_implemented);
    }
    return out;
}

[[nodiscard]] auto constant_value(const ConstantNode& c) -> Result<BigRational> {
    if (std::holds_alternative<std::int64_t>(c.value)) {
        return BigRational::from_int(std::get<std::int64_t>(c.value));
    }
    if (std::holds_alternative<std::pair<std::int64_t, std::int64_t>>(c.value)) {
        const auto [num, den] = std::get<std::pair<std::int64_t, std::int64_t>>(c.value);
        return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den));
    }
    return make_error<BigRational>(MathError::not_implemented);  // a double is not exact
}

[[nodiscard]] auto integer_of(const Expr& e) -> std::optional<std::int64_t> {
    if (!std::holds_alternative<ConstantNode>(e.node().value)) {
        return std::nullopt;
    }
    const auto& value = std::get<ConstantNode>(e.node().value).value;
    if (!std::holds_alternative<std::int64_t>(value)) {
        return std::nullopt;
    }
    return std::get<std::int64_t>(value);
}

[[nodiscard]] auto to_poly(const Expr& e, std::span<const std::string> variables)
    -> Result<MultiPoly> {
    const auto refuse = make_error<MultiPoly>(MathError::not_implemented);
    return std::visit(
        [&]<typename T>(const T& node) -> Result<MultiPoly> {
            const Monomial one(variables.size(), 0);
            MultiPoly out;
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return constant_value(node).and_then([&](const auto& value) -> Result<MultiPoly> {
                    accumulate_term(out, one, value);
                    return std::move(out);
                });
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                const auto it = std::ranges::find(variables, node.name);
                if (it == variables.end()) {
                    return refuse;
                }
                auto m = one;
                m.at(static_cast<std::size_t>(it - variables.begin())) = 1;
                accumulate_term(out, m, BigRational::from_int(1));
                return out;
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return try_for_each(node.terms, [&](const auto& term) -> Result<void> {
                    return to_poly(term, variables).transform([&](const auto& p) {
                        for (const auto& [m, c] : p) {
                            accumulate_term(out, m, c);
                        }
                    });
                }).and_then([&]() -> Result<MultiPoly> { return std::move(out); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                accumulate_term(out, one, BigRational::from_int(1));
                return try_for_each(node.factors, [&](const auto& factor) -> Result<void> {
                    return to_poly(factor, variables).and_then([&](const auto& p) { return multiply(out, p); }).transform(assign_to(out));
                }).and_then([&]() -> Result<MultiPoly> { return std::move(out); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto n = integer_of(node.exponent);
                return to_poly(node.base, variables).and_then([&](const auto& base) -> Result<MultiPoly> {
                    if (!n || *n < -static_cast<std::int64_t>(max_total_degree) ||
                        *n > static_cast<std::int64_t>(max_total_degree)) {
                        return refuse;
                    }
                    if (*n < 0) {
                        // Only a nonzero constant can be divided by.
                        if (base.size() != 1 || degree_of(base.begin()->first) != 0) {
                            return refuse;
                        }
                        return base.begin()->second.pow(*n).and_then([&](const auto& value) -> Result<MultiPoly> {
                            accumulate_term(out, one, value);
                            return std::move(out);
                        });
                    }
                    accumulate_term(out, one, BigRational::from_int(1));
                    return try_for_each(std::views::iota(std::int64_t{0}, std::max<std::int64_t>(0, *n)), [&](std::int64_t i) -> Result<void> {
                        return multiply(out, base).transform(assign_to(out));
                    }).and_then([&]() -> Result<MultiPoly> { return std::move(out); });
                });
            } else {
                return refuse;
            }
        },
        e.node().value);
}

[[nodiscard]] auto partial(const MultiPoly& p, std::size_t variable) -> MultiPoly {
    MultiPoly out;
    for (const auto& [m, c] : p) {
        const auto e = m.at(variable);
        if (e != 0) {
            auto lower = m;
            lower.at(variable) = e - 1;
            accumulate_term(out, lower, c.multiply(BigRational::from_int(e)));
        }
    }
    return out;
}

// p with each variable replaced by a series; all series have the same order.
// BigPowerSeries::multiply, skipping zero coefficients: the series here are mostly sparse (x is
// x0 + t), and an exact zero times anything still costs a reduction.
[[nodiscard]] auto product(const BigPowerSeries& a, const BigPowerSeries& b)
    -> Result<BigPowerSeries> {
    const auto order = a.order();
    std::vector<BigRational> out(order);
    std::ptrdiff_t shift = 0;
    for (const auto& left : a.coefficients()) {
        if (!left.is_zero()) {
            auto target = std::next(out.begin(), shift);
            for (const auto& right : b.coefficients()) {
                if (target == out.end()) {
                    break;
                }
                if (!right.is_zero()) {
                    *target = target->add(left.multiply(right));
                }
                ++target;
            }
        }
        ++shift;
    }
    return BigPowerSeries::from_coeffs(std::move(out), order);
}

[[nodiscard]] auto at_series(const MultiPoly& p, std::span<const BigPowerSeries> values)
    -> Result<BigPowerSeries> {
    const auto order = values.front().order();
    auto total = BigPowerSeries::zero(order);
    const auto unit = BigPowerSeries::one(order);
    if (!total || !unit) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    std::vector<std::vector<BigPowerSeries>> powers(values.size(), {*unit});
    for (const auto& [m, c] : p) {
        auto term = unit->scale(c);
        auto value = values.begin();
        auto cache = powers.begin();
        for (const auto e : m) {
            while (cache->size() <= e) {
                auto next = product(cache->back(), *value);
                if (!next) {
                    return next;
                }
                cache->push_back(std::move(*next));
            }
            if (e != 0 && term) {
                term = product(*term, cache->at(e));
            }
            ++value;
            ++cache;
        }
        if (!term) {
            return term;
        }
        total = total->add(*term);
        if (!total) {
            return total;
        }
    }
    return total;
}

[[nodiscard]] auto resized(const BigPowerSeries& s, std::size_t order) -> Result<BigPowerSeries> {
    const auto c = s.coefficients();
    return BigPowerSeries::from_coeffs({c.begin(), c.end()}, order);
}

[[nodiscard]] auto is_zero_series(const BigPowerSeries& s) -> bool {
    return std::ranges::all_of(s.coefficients(), [](const BigRational& c) { return c.is_zero(); });
}

// x0 + t.
[[nodiscard]] auto independent(const BigRational& x0, std::size_t order) -> Result<BigPowerSeries> {
    return BigPowerSeries::from_coeffs({x0, BigRational::from_int(1)}, order);
}

// Newton's iteration for n = 1 or 2 equations in as many unknown series: each step doubles the
// number of correct coefficients.
[[nodiscard]] auto newton(std::span<const MultiPoly> equations, const BigRational& x0,
                          std::span<const BigRational> start, std::size_t order)
    -> Result<std::vector<BigPowerSeries>> {
    using Out = std::vector<BigPowerSeries>;
    const auto unknowns = start.size();
    Out values;
    return independent(x0, 1).and_then([&](const auto& x) -> Result<Out> {
        values.push_back(x);
        return try_for_each(start, [&](const auto& y0) -> Result<void> {
            return BigPowerSeries::constant(y0, 1).transform([&](const auto& s) { values.push_back(s); });
        }).and_then([&]() -> Result<Out> {
            std::vector<std::vector<MultiPoly>> jacobian;
            return try_for_each(equations, [&](const auto& f) -> Result<void> {
                return at_series(f, values).and_then([&](const auto& value) -> Result<void> {
                    if (!is_zero_series(value)) {
                        return make_error<void>(MathError::domain_error);  // not a point of the curve
                    }
                    auto& row = jacobian.emplace_back();
                    for (std::size_t j = 1; j <= unknowns; ++j) {
                        row.push_back(partial(f, j));
                    }
                    return {};
                });
            }).and_then([&]() -> Result<Out> {
                // J^{-1} F at the current series. A vanishing constant term of det J is a singular point.
                const auto correction = [&]() -> Result<Out> {
                    Out f;
                    std::vector<Out> j;
                    return try_for_each(equations, [&](const auto& equation) -> Result<void> {
                        return at_series(equation, values).transform([&](const auto& value) { f.push_back(value); });
                    }).and_then([&]() -> Result<Out> {
                        return try_for_each(jacobian, [&](const auto& row) -> Result<void> {
                            auto& out = j.emplace_back();
                            return try_for_each(row, [&](const auto& entry) -> Result<void> {
                                return at_series(entry, values).transform([&](const auto& value) { out.push_back(value); });
                            });
                        }).and_then([&]() -> Result<Out> {
                            if (unknowns == 1) {
                                const auto step = f.front().divide(j.front().front());
                                if (!step) {
                                    return make_error<Out>(MathError::domain_error);
                                }
                                return Out{*step};
                            }
                            const auto& a = j.front().front();
                            const auto& b = j.front().back();
                            const auto& c = j.back().front();
                            const auto& d = j.back().back();
                            const auto ad = a.multiply(d);
                            const auto bc = b.multiply(c);
                            const auto fd = f.front().multiply(d);
                            const auto gb = f.back().multiply(b);
                            const auto ga = f.back().multiply(a);
                            const auto fc = f.front().multiply(c);
                            if (!ad || !bc || !fd || !gb || !ga || !fc) {
                                return make_error<Out>(MathError::domain_error);
                            }
                            const auto det = ad->subtract(*bc);
                            const auto du = fd->subtract(*gb);
                            const auto dv = ga->subtract(*fc);
                            if (!det || !du || !dv) {
                                return make_error<Out>(MathError::domain_error);
                            }
                            const auto u = du->divide(*det);
                            const auto v = dv->divide(*det);
                            if (!u || !v) {
                                return make_error<Out>(MathError::domain_error);
                            }
                            return Out{*u, *v};
                        });
                    });
                };
                // The singular test must not depend on the requested order.
                std::size_t precision = 1;
                const auto doubled = [&]() -> Result<void> {
                    precision = std::min(2 * precision, order);
                    return independent(x0, precision).transform(assign_to(values.front())).and_then([&] {
                        return try_for_each(values | std::views::drop(1), [&](auto& v) { return resized(v, precision).transform(assign_to(v)); });
                    }).and_then(correction).and_then([&](const Out& step) {
                        return try_for_each(std::views::zip(values | std::views::drop(1), step), [](auto entry) {
                            auto& [v, delta] = entry;
                            return v.subtract(delta).transform(assign_to(v));
                        });
                    });
                };
                return correction().and_then([&](const auto&) { return try_repeat([&] { return precision < order; }, doubled); }).and_then([&]() -> Result<Out> {
                    for (const auto& f : equations) {
                        const auto residual = at_series(f, values);
                        if (!residual || !is_zero_series(*residual)) {
                            return make_error<Out>(MathError::undefined_value);
                        }
                    }
                    values.erase(values.begin());
                    return std::move(values);
                });
            });
        });
    });
}

// The coefficients of a series solution grow like (digits of the data) * order, and it takes
// about order^3 operations on them.
[[nodiscard]] auto affordable(std::span<const BigRational> data, std::size_t order,
                              std::size_t limit = max_work) -> bool {
    auto denominator = BigInt::from_i64(1);
    std::size_t numerator = 0;
    for (const auto& c : data) {
        const auto& d = c.denominator();
        denominator = denominator.multiply(d.divide(BigInt::gcd(denominator, d)).value_or(d));
        numerator = std::max(numerator, c.numerator().to_string().size());
        if (denominator.to_string().size() > limit) {
            return false;
        }
    }
    return (denominator.to_string().size() + numerator) * order * order <= limit;
}

[[nodiscard]] auto all_coefficients(std::span<const MultiPoly> equations,
                                    std::span<const BigRational> point)
    -> std::vector<BigRational> {
    std::vector<BigRational> out(point.begin(), point.end());
    for (const auto& p : equations) {
        for (const auto& [m, c] : p) {
            out.push_back(c);
        }
    }
    return out;
}

[[nodiscard]] auto check_order(std::size_t order) -> std::optional<MathError> {
    if (order == 0) {
        return MathError::domain_error;
    }
    if (order > max_series_order) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

}  // namespace

auto implicit_derivative(const Expr& f, std::string_view x, std::string_view y, std::size_t order)
    -> Result<Expr> {
    if (order == 0 || x == y) {
        return make_error<Expr>(MathError::domain_error);
    }
    if (order > max_derivative_order) {
        return make_error<Expr>(MathError::not_implemented);
    }
    // The first failure is kept, so that the formulas below read as formulas.
    std::optional<MathError> failure;
    const auto keep = [&failure](Result<Expr> r) -> Expr {
        if (r && r->size() <= max_nodes) {
            return *r;
        }
        if (!failure) {
            failure = r ? MathError::not_implemented : r.error();
        }
        return Expr::integer(0);
    };
    const auto d = [&](const Expr& e, std::string_view var) {
        const auto raw = keep(differentiate(e, var));
        return keep(simplify(raw));
    };
    const auto fx = d(f, x);
    const auto fy = d(f, y);
    if (!failure && fy == Expr::integer(0)) {
        return make_error<Expr>(MathError::domain_error);
    }
    const auto fxy = d(fy, x);
    const auto fyy = d(fy, y);
    const auto minus = Expr::integer(-1);
    // y^(n) = N / F_y^(2n-1), and
    // N' = (N_x F_y - N_y F_x) F_y - (2n-1) N (F_xy F_y - F_yy F_x).
    auto numerator = keep(simplify(minus.mul(fx)));
    const auto turn = keep(simplify(fxy.mul(fy).add(minus.mul(fyy).mul(fx))));
    std::int64_t power = 1;
    for (std::size_t n = 1; n < order && !failure; ++n, power += 2) {
        const auto along =
            d(numerator, x).mul(fy).add(minus.mul(d(numerator, y)).mul(fx)).mul(fy);
        const auto correction = Expr::integer(-power).mul(numerator).mul(turn);
        numerator = keep(simplify(along.add(correction)));
    }
    const auto result = keep(simplify(numerator.mul(fy.pow(Expr::integer(-power)))));
    if (failure) {
        return make_error<Expr>(*failure);
    }
    return result;
}

auto implicit_series(const Expr& f, std::string_view x, std::string_view y, const BigRational& x0,
                     const BigRational& y0, std::size_t order) -> Result<BigPowerSeries> {
    if (const auto error = check_order(order)) {
        return make_error<BigPowerSeries>(*error);
    }
    if (x == y) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    const std::vector<std::string> variables{std::string{x}, std::string{y}};
    return to_poly(f, variables).and_then([&](const auto& p) -> Result<BigPowerSeries> {
        const std::array equations{p};
        const std::array start{y0};
        if (!affordable(all_coefficients(equations, std::array{x0, y0}), order)) {
            return make_error<BigPowerSeries>(MathError::not_implemented);
        }
        return newton(equations, x0, start, order).and_then([&](const auto& solution) -> Result<BigPowerSeries> { return solution.front(); });
    });
}

auto implicit_series_system(const ImplicitSystem& system, const ImplicitPoint& at,
                            std::size_t order) -> Result<SeriesPair> {
    if (const auto error = check_order(order)) {
        return make_error<SeriesPair>(*error);
    }
    if (system.x == system.u || system.x == system.v || system.u == system.v) {
        return make_error<SeriesPair>(MathError::domain_error);
    }
    const std::vector<std::string> variables{system.x, system.u, system.v};
    return zip_results(to_poly(system.f, variables), to_poly(system.g, variables)).and_then(unpacked([&](const auto& f, const auto& g) -> Result<SeriesPair> {
        const std::array equations{f, g};
        const std::array start{at.u, at.v};
        if (!affordable(all_coefficients(equations, std::array{at.x, at.u, at.v}), order,
                        max_work / max_system_factor)) {
            return make_error<SeriesPair>(MathError::not_implemented);
        }
        return newton(equations, at.x, start, order).and_then([&](const auto& solution) -> Result<SeriesPair> { return SeriesPair{solution.front(), solution.back()}; });
    }));
}

auto lagrange_inversion(const BigPowerSeries& phi, const BigPowerSeries& h)
    -> Result<BigPowerSeries> {
    if (phi.coefficient(0).is_zero()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    const auto order = std::min(h.order(), phi.order() + 1);
    if (order > max_series_order) {
        return make_error<BigPowerSeries>(MathError::not_implemented);
    }
    const auto pc = phi.coefficients();
    const auto hc = h.coefficients();
    std::vector<BigRational> data(pc.begin(), pc.end());
    data.insert(data.end(), hc.begin(), hc.end());
    if (!affordable(data, order)) {
        return make_error<BigPowerSeries>(MathError::not_implemented);
    }
    std::vector<BigRational> out{h.coefficient(0)};
    if (order <= 1) {
        return BigPowerSeries::from_coeffs(std::move(out), order);
    }
    const auto base = resized(phi, order - 1);
    const auto derivative = h.derivative();
    if (!base || !derivative) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    // From H' phi^0 on, [x^n] H(w(x)) = [w^(n-1)] (H'(w) phi(w)^n) / n.
    return resized(*derivative, order - 1).and_then([&](BigPowerSeries product) {
        return try_for_each(std::views::iota(1UZ, order), [&](std::size_t n) {
            return product.multiply(*base).and_then([&](BigPowerSeries next) {
                product = std::move(next);
                return product.coefficient(n - 1).divide(BigRational::from_int(static_cast<std::int64_t>(n)));
            }).transform([&](const BigRational& c) { out.push_back(c); });
        });
    }).and_then([&] { return BigPowerSeries::from_coeffs(std::move(out), order); });
}

}  // namespace nimblecas
