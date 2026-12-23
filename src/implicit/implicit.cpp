// @author Olumuyiwa Oluwasanmi

module nimblecas.implicit;

import std;
import nimblecas.core;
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
constexpr std::size_t max_system_factor = 3;    // two equations cost this much more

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
                const auto value = constant_value(node);
                if (!value) {
                    return make_error<MultiPoly>(value.error());
                }
                accumulate_term(out, one, *value);
                return out;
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
                for (const auto& term : node.terms) {
                    const auto p = to_poly(term, variables);
                    if (!p) {
                        return p;
                    }
                    for (const auto& [m, c] : *p) {
                        accumulate_term(out, m, c);
                    }
                }
                return out;
            } else if constexpr (std::is_same_v<T, MulNode>) {
                accumulate_term(out, one, BigRational::from_int(1));
                for (const auto& factor : node.factors) {
                    const auto p = to_poly(factor, variables);
                    if (!p) {
                        return p;
                    }
                    auto product = multiply(out, *p);
                    if (!product) {
                        return product;
                    }
                    out = std::move(*product);
                }
                return out;
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                const auto n = integer_of(node.exponent);
                const auto base = to_poly(node.base, variables);
                if (!base) {
                    return base;
                }
                if (!n || *n < -static_cast<std::int64_t>(max_total_degree) ||
                    *n > static_cast<std::int64_t>(max_total_degree)) {
                    return refuse;
                }
                if (*n < 0) {
                    // Only a nonzero constant can be divided by.
                    if (base->size() != 1 || degree_of(base->begin()->first) != 0) {
                        return refuse;
                    }
                    const auto value = base->begin()->second.pow(*n);
                    if (!value) {
                        return make_error<MultiPoly>(value.error());
                    }
                    accumulate_term(out, one, *value);
                    return out;
                }
                accumulate_term(out, one, BigRational::from_int(1));
                for (std::int64_t i = 0; i < *n; ++i) {
                    auto product = multiply(out, *base);
                    if (!product) {
                        return product;
                    }
                    out = std::move(*product);
                }
                return out;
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
    const auto x = independent(x0, 1);
    if (!x) {
        return make_error<Out>(x.error());
    }
    values.push_back(*x);
    for (const auto& y0 : start) {
        const auto s = BigPowerSeries::constant(y0, 1);
        if (!s) {
            return make_error<Out>(s.error());
        }
        values.push_back(*s);
    }
    std::vector<std::vector<MultiPoly>> jacobian;
    for (const auto& f : equations) {
        const auto value = at_series(f, values);
        if (!value) {
            return make_error<Out>(value.error());
        }
        if (!is_zero_series(*value)) {
            return make_error<Out>(MathError::domain_error);  // not a point of the curve
        }
        auto& row = jacobian.emplace_back();
        for (std::size_t j = 1; j <= unknowns; ++j) {
            row.push_back(partial(f, j));
        }
    }
    // J^{-1} F at the current series. A vanishing constant term of det J is a singular point.
    const auto correction = [&]() -> Result<Out> {
        Out f;
        std::vector<Out> j;
        for (const auto& equation : equations) {
            const auto value = at_series(equation, values);
            if (!value) {
                return make_error<Out>(value.error());
            }
            f.push_back(*value);
        }
        for (const auto& row : jacobian) {
            auto& out = j.emplace_back();
            for (const auto& entry : row) {
                const auto value = at_series(entry, values);
                if (!value) {
                    return make_error<Out>(value.error());
                }
                out.push_back(*value);
            }
        }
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
    };
    // The singular test must not depend on the requested order.
    if (const auto probe = correction(); !probe) {
        return make_error<Out>(probe.error());
    }
    for (std::size_t precision = 1; precision < order;) {
        precision = std::min(2 * precision, order);
        const auto longer_x = independent(x0, precision);
        if (!longer_x) {
            return make_error<Out>(longer_x.error());
        }
        values.front() = *longer_x;
        for (auto& v : values | std::views::drop(1)) {
            const auto longer = resized(v, precision);
            if (!longer) {
                return make_error<Out>(longer.error());
            }
            v = *longer;
        }
        const auto step = correction();
        if (!step) {
            return step;
        }
        auto delta = step->begin();
        for (auto& v : values | std::views::drop(1)) {
            const auto next = v.subtract(*delta);
            if (!next) {
                return make_error<Out>(next.error());
            }
            v = *next;
            ++delta;
        }
    }
    for (const auto& f : equations) {
        const auto residual = at_series(f, values);
        if (!residual || !is_zero_series(*residual)) {
            return make_error<Out>(MathError::undefined_value);
        }
    }
    values.erase(values.begin());
    return values;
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
    const auto p = to_poly(f, variables);
    if (!p) {
        return make_error<BigPowerSeries>(p.error());
    }
    const std::array equations{*p};
    const std::array start{y0};
    if (!affordable(all_coefficients(equations, std::array{x0, y0}), order)) {
        return make_error<BigPowerSeries>(MathError::not_implemented);
    }
    const auto solution = newton(equations, x0, start, order);
    if (!solution) {
        return make_error<BigPowerSeries>(solution.error());
    }
    return solution->front();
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
    const auto f = to_poly(system.f, variables);
    const auto g = to_poly(system.g, variables);
    if (!f || !g) {
        return make_error<SeriesPair>(f ? g.error() : f.error());
    }
    const std::array equations{*f, *g};
    const std::array start{at.u, at.v};
    if (!affordable(all_coefficients(equations, std::array{at.x, at.u, at.v}), order,
                    max_work / max_system_factor)) {
        return make_error<SeriesPair>(MathError::not_implemented);
    }
    const auto solution = newton(equations, at.x, start, order);
    if (!solution) {
        return make_error<SeriesPair>(solution.error());
    }
    return SeriesPair{solution->front(), solution->back()};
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
    if (order > 1) {
        const auto base = resized(phi, order - 1);
        const auto derivative = h.derivative();
        if (!base || !derivative) {
            return make_error<BigPowerSeries>(MathError::domain_error);
        }
        auto product = resized(*derivative, order - 1);  // H' phi^0
        if (!product) {
            return product;
        }
        // [x^n] H(w(x)) = [w^(n-1)] (H'(w) phi(w)^n) / n.
        for (std::size_t n = 1; n < order; ++n) {
            product = product->multiply(*base);
            if (!product) {
                return product;
            }
            const auto c = product->coefficient(n - 1).divide(
                BigRational::from_int(static_cast<std::int64_t>(n)));
            if (!c) {
                return make_error<BigPowerSeries>(c.error());
            }
            out.push_back(*c);
        }
    }
    return BigPowerSeries::from_coeffs(std::move(out), order);
}

auto series_reversion(const BigPowerSeries& f) -> Result<BigPowerSeries> {
    const auto order = f.order();
    if (order < 2 || !f.coefficient(0).is_zero() || f.coefficient(1).is_zero()) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    if (order > max_series_order) {
        return make_error<BigPowerSeries>(MathError::not_implemented);
    }
    // g = x phi(g) with phi(w) = w / f(w).
    const auto coefficients = f.coefficients();
    if (!affordable(coefficients, order)) {
        return make_error<BigPowerSeries>(MathError::not_implemented);
    }
    const auto quotient =
        BigPowerSeries::from_coeffs({coefficients.begin() + 1, coefficients.end()}, order - 1);
    const auto identity = BigPowerSeries::variable(order);
    if (!quotient || !identity) {
        return make_error<BigPowerSeries>(MathError::domain_error);
    }
    const auto phi = quotient->inverse();
    if (!phi) {
        return phi;
    }
    auto g = lagrange_inversion(*phi, *identity);
    if (!g) {
        return g;
    }
    const auto composed = f.compose(*g);
    if (!composed || !composed->is_equal(*identity)) {
        return make_error<BigPowerSeries>(MathError::undefined_value);
    }
    return g;
}

}  // namespace nimblecas
