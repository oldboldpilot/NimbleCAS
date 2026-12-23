// Equations, derivatives, verification, classification and characteristics of nimblecas.pde_analysis.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_analysis;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.ratpoly;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.normal_forms;
import nimblecas.odesolve;
import nimblecas.tensor_algebra;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
template <class T>
auto unsupported() -> Result<T> { return make_error<T>(MathError::not_implemented); }

auto sum(Expr a, Expr b) -> Expr { return Expr::sum({std::move(a), std::move(b)}); }
auto product(Expr a, Expr b) -> Expr { return Expr::product({std::move(a), std::move(b)}); }
auto negative(const Expr& a) -> Expr { return product(Expr::integer(-1), a); }
auto over(const Expr& a, const Expr& b) -> Expr { return product(a, Expr::power(b, Expr::integer(-1))); }

auto total(const DerivativeOrders& orders) -> std::size_t { return std::ranges::fold_left(orders, std::size_t{0}, std::plus{}); }
// e is Euler's number to the zero test.
auto good_name(const std::string& v) -> bool { return v.size() == 1 && v != "e" && std::isalpha(static_cast<unsigned char>(v.front())) != 0; }
auto good(const Pde& pde) -> bool {
    std::set<std::string> names(pde.variables.begin(), pde.variables.end());
    return !pde.variables.empty() && pde.variables.size() <= kMaxPdeVariables && std::ranges::all_of(pde.variables, good_name) &&
           names.size() == pde.variables.size() && !pde.unknown.empty() && !names.contains(pde.unknown) && pde.unknown != "e" && pde.unknown != "pi" && !pde.unknown.contains('_');
}

auto symbols_of(const Expr& e, std::set<std::string>& out) -> void {
    std::visit(
        [&]<typename T>(const T& n) {
            if constexpr (std::is_same_v<T, SymbolNode>) {
                out.insert(n.name);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                std::ranges::for_each(n.terms, [&](const Expr& t) { symbols_of(t, out); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                std::ranges::for_each(n.factors, [&](const Expr& t) { symbols_of(t, out); });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                symbols_of(n.base, out);
                symbols_of(n.exponent, out);
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                std::ranges::for_each(n.args, [&](const Expr& t) { symbols_of(t, out); });
            }
        },
        e.node().value);
}
auto symbols_in(const Expr& e) -> std::set<std::string> {
    std::set<std::string> out;
    symbols_of(e, out);
    return out;
}

// The orders of u_.. with the letters in any order; nullopt also for a letter that is not a variable.
auto read_orders(const Pde& pde, std::string_view symbol) -> std::optional<DerivativeOrders> {
    DerivativeOrders out(pde.variables.size(), 0);
    if (symbol == pde.unknown) {
        return out;
    }
    if (symbol.size() < pde.unknown.size() + 2 || !symbol.starts_with(pde.unknown) || symbol.substr(pde.unknown.size(), 1) != "_") {
        return std::nullopt;
    }
    for (const char c : symbol.substr(pde.unknown.size() + 1)) {
        const auto at = std::ranges::find(pde.variables, std::string(1, c));
        if (at == pde.variables.end()) {
            return std::nullopt;
        }
        ++*std::next(out.begin(), std::distance(pde.variables.begin(), at));
    }
    return out;
}
auto name_of(const Pde& pde, const DerivativeOrders& orders) -> std::string {
    std::string out;
    for (const auto& [v, k] : std::views::zip(pde.variables, orders)) {
        out.append(k, v.front());
    }
    return out.empty() ? pde.unknown : pde.unknown + "_" + out;
}

auto constant_order(const Expr& e) -> std::optional<std::int64_t> {
    const auto plain = simplify(e);
    if (plain && std::holds_alternative<ConstantNode>(plain->node().value)) {
        const auto& c = std::get<ConstantNode>(plain->node().value).value;
        if (std::holds_alternative<std::int64_t>(c)) {
            return std::get<std::int64_t>(c);
        }
    }
    return std::nullopt;
}
// A Bessel function of integer order in terms of the orders 0 and 1, by its recurrence.
auto lower_bessel(const std::string& name, std::int64_t n, const Expr& u) -> Expr {
    const auto f = [&](std::int64_t k) { return Expr::apply(name, {Expr::integer(k), u}); };
    if (n < 0) {
        const bool odd = n % 2 != 0 && (name == "besselJ" || name == "besselY");
        return product(Expr::integer(odd ? -1 : 1), lower_bessel(name, -n, u));
    }
    if (n < 2) {
        return f(n);
    }
    const Expr first = product(over(Expr::integer(2 * (n - 1)), u), lower_bessel(name, n - 1, u));
    const Expr second = lower_bessel(name, n - 2, u);
    if (name == "besselK") {
        return sum(second, first);
    }
    return name == "besselI" ? sum(second, negative(first)) : sum(first, negative(second));
}
// Identities that the zero test does not know: Bessel recurrences, exp(ln q) = q, and sin(4 atan w).
auto rewrite(const Expr& e) -> Expr {
    const auto all = [](const std::vector<Expr>& v) {
        std::vector<Expr> out;
        std::ranges::transform(v, std::back_inserter(out), rewrite);
        return out;
    };
    return std::visit(
        [&]<typename T>(const T& n) -> Expr {
            if constexpr (std::is_same_v<T, AddNode>) {
                return Expr::sum(all(n.terms));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return Expr::product(all(n.factors));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return Expr::power(rewrite(n.base), rewrite(n.exponent));
            } else if constexpr (std::is_same_v<T, FunctionNode>) {
                if (n.args.size() == 2 && n.name.starts_with("bessel")) {
                    const auto order = constant_order(n.args.front());
                    return order && *order >= -16 && *order <= 16 ? lower_bessel(n.name, *order, tidy(rewrite(n.args.back())).value_or(n.args.back())) : e;
                }
                const auto inner = n.args.size() == 1 ? simplify(n.args.front()) : unsupported<Expr>();
                if (inner && n.name == "exp" && std::holds_alternative<FunctionNode>(inner->node().value)) {
                    const auto& f = std::get<FunctionNode>(inner->node().value);
                    if (f.args.size() == 1 && (f.name == "ln" || f.name == "log")) {
                        return rewrite(f.args.front());
                    }
                }
                if (inner && n.name == "sin" && std::holds_alternative<MulNode>(inner->node().value)) {
                    const auto& factors = std::get<MulNode>(inner->node().value).factors;
                    if (factors.size() == 2 && factors.front() == Expr::integer(4) && std::holds_alternative<FunctionNode>(factors.back().node().value)) {
                        const auto& f = std::get<FunctionNode>(factors.back().node().value);
                        if (f.name == "atan" && f.args.size() == 1) {
                            const Expr w = rewrite(f.args.front());
                            const Expr w2 = Expr::power(w, Expr::integer(2));
                            return Expr::product({Expr::integer(4), w, sum(Expr::integer(1), negative(w2)),
                                                  Expr::power(sum(Expr::integer(1), w2), Expr::integer(-2))});
                        }
                    }
                }
                return Expr::apply(n.name, all(n.args));
            } else {
                return e;
            }
        },
        e.node().value);
}

// F with each derivative replaced by what `value` gives for its orders.
auto replace_derivatives(const Pde& pde, const std::function<Result<Expr>(const DerivativeOrders&)>& value) -> Result<Expr> {
    std::vector<std::pair<std::string, Expr>> values;
    for (const DerivativeOrders& orders : derivatives_in(pde, pde.equation)) {
        auto v = value(orders);
        if (!v) {
            return v;
        }
        values.emplace_back(name_of(pde, orders), std::move(*v));
    }
    return rewrite(substitute_symbols(pde.equation, values));
}
// The derivatives of a function, each found once from one of lower order.
class DerivativeTable {
public:
    using Step = std::function<Result<Expr>(const Expr&, std::size_t)>;
    DerivativeTable(Expr start, std::size_t variables, Step step) : step_(std::move(step)) {
        known_.emplace(DerivativeOrders(variables, 0), std::move(start));
    }
    [[nodiscard]] auto of(const DerivativeOrders& orders) -> Result<Expr> {
        if (const auto it = known_.find(orders); it != known_.end()) {
            return it->second;
        }
        DerivativeOrders lower = orders;
        const auto at = std::ranges::find_if(lower, [](std::size_t k) { return k > 0; });
        --*at;
        auto value = of(lower).and_then(
            [&](const Expr& e) { return step_(e, static_cast<std::size_t>(std::distance(lower.begin(), at))); });
        if (value) {
            known_.emplace(orders, *value);
        }
        return value;
    }

private:
    Step step_;
    std::map<DerivativeOrders, Expr> known_;
};

auto rational_value(const Expr& e) -> Result<Rational> {
    return tidy(e).and_then([](const Expr& t) -> Result<Rational> {
        if (!std::holds_alternative<ConstantNode>(t.node().value)) {
            return unsupported<Rational>();
        }
        return std::visit(
            []<typename V>(const V& v) -> Result<Rational> {
                if constexpr (std::is_same_v<V, std::int64_t>) {
                    return Rational::from_int(v);
                } else if constexpr (std::is_same_v<V, double>) {
                    return unsupported<Rational>();
                } else {
                    return Rational::make(v.first, v.second);
                }
            },
            std::get<ConstantNode>(t.node().value).value);
    });
}
auto proved(const Expr& e) -> bool { return prove_zero(e) == Proof::yes; }

}  // namespace

// --- Equations and derivatives ---------------------------------------------------

auto make_pde(const Expr& equation, std::vector<std::string> variables, std::string unknown) -> Result<Pde> {
    Pde out{.equation = equation, .variables = std::move(variables), .unknown = std::move(unknown)};
    if (!good(out)) {
        return domain<Pde>();
    }
    std::vector<std::pair<std::string, Expr>> names;
    for (const std::string& s : symbols_in(equation)) {
        const auto orders = read_orders(out, s);
        if (!orders && s.starts_with(out.unknown + "_")) {
            return domain<Pde>();
        }
        if (orders) {
            if (total(*orders) > kMaxPdeOrder) {
                return domain<Pde>();
            }
            names.emplace_back(s, Expr::symbol(name_of(out, *orders)));
        }
    }
    out.equation = substitute_symbols(equation, names);
    return out;
}

auto derivative_symbol(const Pde& pde, const DerivativeOrders& orders) -> Result<Expr> {
    // Each order is tested alone first, so that the sum cannot wrap.
    if (!good(pde) || orders.size() != pde.variables.size() || std::ranges::any_of(orders, [](std::size_t k) { return k > kMaxPdeOrder; }) ||
        total(orders) > 2 * kMaxPdeOrder) {
        return domain<Expr>();
    }
    return Expr::symbol(name_of(pde, orders));
}

auto derivative_orders(const Pde& pde, std::string_view symbol) -> std::optional<DerivativeOrders> {
    return good(pde) ? read_orders(pde, symbol) : std::nullopt;
}

auto derivatives_in(const Pde& pde, const Expr& e) -> std::vector<DerivativeOrders> {
    std::set<DerivativeOrders> found;
    if (good(pde)) {
        for (const std::string& s : symbols_in(e)) {
            if (const auto orders = read_orders(pde, s)) {
                found.insert(*orders);
            }
        }
    }
    std::vector<DerivativeOrders> out(found.begin(), found.end());
    std::ranges::stable_sort(out, std::ranges::greater{}, total);
    return out;
}

auto jet_derivative(const Pde& pde, const Expr& e, std::size_t variable) -> Result<Expr> {
    if (!good(pde) || variable >= pde.variables.size()) {
        return domain<Expr>();
    }
    auto first = differentiate(e, pde.variables.at(variable));
    if (!first) {
        return first;
    }
    std::vector<Expr> terms{std::move(*first)};
    for (DerivativeOrders orders : derivatives_in(pde, e)) {
        const auto slope = differentiate(e, name_of(pde, orders));
        if (!slope) {
            return slope;
        }
        ++orders.at(variable);
        if (total(orders) > 2 * kMaxPdeOrder) {
            return unsupported<Expr>();
        }
        terms.push_back(product(*slope, Expr::symbol(name_of(pde, orders))));
    }
    return simplify(Expr::sum(std::move(terms)));
}

auto pde_residual(const Pde& pde, const Expr& solution) -> Result<Expr> {
    if (!good(pde) || !derivatives_in(pde, solution).empty()) {
        return domain<Expr>();
    }
    DerivativeTable table(solution, pde.variables.size(),
                          [&](const Expr& e, std::size_t i) { return differentiate(e, pde.variables.at(i)); });
    return replace_derivatives(pde, [&](const DerivativeOrders& o) { return table.of(o); });
}

auto verify_solution(const Pde& pde, const Expr& solution) -> Result<Proof> { return pde_residual(pde, solution).and_then(prove_zero); }

auto verify_implicit_solution(const Pde& pde, const Expr& relation) -> Result<Proof> {
    if (!good(pde)) {
        return domain<Proof>();
    }
    const auto slope = differentiate(relation, pde.unknown);
    if (!slope || proved(*slope)) {
        return slope ? domain<Proof>() : make_error<Proof>(slope.error());
    }
    // u_i = -R_i / R_u; then the derivative along x_i of an expression in x and u is e_i + e_u u_i.
    std::vector<Expr> first;
    for (const std::string& v : pde.variables) {
        const auto part = differentiate(relation, v);
        if (!part) {
            return make_error<Proof>(part.error());
        }
        first.push_back(negative(over(*part, *slope)));
    }
    DerivativeTable table(Expr::symbol(pde.unknown), pde.variables.size(), [&](const Expr& e, std::size_t i) {
        return differentiate(e, pde.variables.at(i)).and_then([&](const Expr& direct) {
            return differentiate(e, pde.unknown).transform([&](const Expr& through) { return sum(direct, product(through, first.at(i))); });
        });
    });
    return replace_derivatives(pde, [&](const DerivativeOrders& o) { return table.of(o); }).and_then(prove_zero).transform([](Proof p) {
        return p == Proof::yes ? p : Proof::undecided;
    });
}

// --- Second order --------------------------------------------------------------------

auto principal_part(const Pde& pde) -> Result<std::vector<std::vector<Expr>>> {
    using Rows = std::vector<std::vector<Expr>>;
    if (!good(pde)) {
        return domain<Rows>();
    }
    const auto present = derivatives_in(pde, pde.equation);
    if (present.empty() || total(present.front()) != 2) {
        return domain<Rows>();
    }
    const std::size_t n = pde.variables.size();
    Rows out(n, std::vector<Expr>(n, Expr::integer(0)));
    const Expr half = Expr::power(Expr::integer(2), Expr::integer(-1));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            DerivativeOrders orders(n, 0);
            ++orders.at(i);
            ++orders.at(j);
            auto entry = differentiate(pde.equation, name_of(pde, orders)).and_then([&](const Expr& e) {
                return simplify(i == j ? e : product(half, e));
            });
            if (!entry) {
                return make_error<Rows>(entry.error());
            }
            out.at(i).at(j) = std::move(*entry);
        }
    }
    return out;
}

auto classify_pde(const Pde& pde, std::span<const std::pair<std::string, Rational>> at) -> Result<SecondOrderType> {
    std::vector<std::pair<std::string, Expr>> values;
    for (const auto& [name, value] : at) {
        auto e = Expr::rational(value.numerator(), value.denominator());
        if (!e) {
            return make_error<SecondOrderType>(e.error());
        }
        values.emplace_back(name, std::move(*e));
    }
    const auto part = principal_part(pde);
    if (!part) {
        return make_error<SecondOrderType>(part.error());
    }
    std::vector<std::vector<BigRational>> rows;
    for (const auto& row : *part) {
        rows.emplace_back();
        for (const Expr& e : row) {
            const Expr here = substitute_symbols(e, values);
            auto names = symbols_in(here);
            names.erase("pi");
            names.erase("e");
            if (!names.empty()) {
                return domain<SecondOrderType>();
            }
            const auto v = rational_value(here);
            if (!v) {
                return make_error<SecondOrderType>(v.error());
            }
            auto big = BigRational::make(BigInt::from_i64(v->numerator()), BigInt::from_i64(v->denominator()));
            if (!big) {
                return make_error<SecondOrderType>(big.error());
            }
            rows.back().push_back(std::move(*big));
        }
    }
    return BigMatrix::from_rows(std::move(rows)).and_then(congruence_diagonalization).transform([](const CongruenceDiagonal& d) {
        SecondOrderType out{.positive = d.positive, .negative = d.negative, .zero = d.zero, .transform = d.transform};
        const std::size_t low = std::min(d.positive, d.negative);
        if (d.zero == 0) {
            out.type = low == 0 ? PdeType::elliptic : low == 1 ? PdeType::hyperbolic : PdeType::ultrahyperbolic;
        } else if (d.zero == 1 && low == 0 && d.positive + d.negative > 0) {
            out.type = PdeType::parabolic;
        }
        return out;
    });
}

auto characteristic_slopes(const Pde& pde) -> Result<CharacteristicSlopes> {
    if (pde.variables.size() != 2) {
        return domain<CharacteristicSlopes>();
    }
    return principal_part(pde).and_then([](const std::vector<std::vector<Expr>>& m) -> Result<CharacteristicSlopes> {
        const Expr& a = m.front().front();
        const Expr& b = m.front().back();
        const Expr& c = m.back().back();
        const auto disc = tidy(sum(Expr::power(b, Expr::integer(2)), negative(product(a, c))));
        if (!disc) {
            return make_error<CharacteristicSlopes>(disc.error());
        }
        CharacteristicSlopes out{.discriminant = *disc};
        if (proved(a)) {
            return out;
        }
        const Expr root = Expr::apply("sqrt", {*disc});
        const auto plus = tidy(over(sum(b, root), a));
        const auto minus = tidy(over(sum(b, negative(root)), a));
        if (!plus || !minus) {
            return make_error<CharacteristicSlopes>(plus ? minus.error() : plus.error());
        }
        out.slopes = std::pair{*plus, *minus};
        return out;
    });
}

// --- First order ------------------------------------------------------------------------

namespace {

auto first_symbol(const Pde& pde, std::size_t i) -> std::string {
    DerivativeOrders orders(pde.variables.size(), 0);
    ++orders.at(i);
    return name_of(pde, orders);
}
auto first_order(const Pde& pde) -> bool {
    if (!good(pde)) {
        return false;
    }
    const auto present = derivatives_in(pde, pde.equation);
    return !present.empty() && total(present.front()) == 1;
}

}  // namespace

auto characteristic_system(const Pde& pde) -> Result<CharacteristicSystem> {
    if (!first_order(pde)) {
        return domain<CharacteristicSystem>();
    }
    const auto by_unknown = differentiate(pde.equation, pde.unknown);
    if (!by_unknown) {
        return make_error<CharacteristicSystem>(by_unknown.error());
    }
    CharacteristicSystem out;
    std::vector<Expr> action;
    for (std::size_t i = 0; i < pde.variables.size(); ++i) {
        const Expr p = Expr::symbol(first_symbol(pde, i));
        auto speed = differentiate(pde.equation, first_symbol(pde, i));
        auto force = differentiate(pde.equation, pde.variables.at(i)).and_then([&](const Expr& e) {
            return simplify(negative(sum(e, product(p, *by_unknown))));
        });
        if (!speed || !force) {
            return make_error<CharacteristicSystem>(speed ? force.error() : speed.error());
        }
        action.push_back(product(p, *speed));
        out.variables.push_back(std::move(*speed));
        out.derivatives.push_back(std::move(*force));
    }
    return simplify(Expr::sum(std::move(action))).transform([&](Expr e) {
        out.unknown = std::move(e);
        return out;
    });
}

auto trace_characteristic(const Pde& pde, const CharacteristicPoint& start, double length, std::size_t count, const Bindings& constants)
    -> Result<CharacteristicStrip> {
    const std::size_t n = pde.variables.size();
    if (start.x.size() != n || start.p.size() != n || !std::isfinite(length) || count < 2 || count > 10'000) {
        return domain<CharacteristicStrip>();
    }
    const auto system = characteristic_system(pde);
    if (!system) {
        return make_error<CharacteristicStrip>(system.error());
    }
    // The state is x, then u, then p.
    std::vector<std::string> names = pde.variables;
    names.push_back(pde.unknown);
    std::vector<Expr> rates = system->variables;
    rates.push_back(system->unknown);
    rates.append_range(system->derivatives);
    for (std::size_t i = 0; i < n; ++i) {
        names.push_back(first_symbol(pde, i));
    }
    const auto bind = [&](std::span<const double> y) {
        Bindings b = constants;
        for (const auto& [name, v] : std::views::zip(names, y)) {
            b.insert_or_assign(name, v);
        }
        return b;
    };
    std::vector<double> y0 = start.x;
    y0.push_back(start.u);
    y0.append_range(start.p);
    const auto constraint = eval_double(pde.equation, bind(y0));
    if (!constraint || !(std::abs(*constraint) <= 1e-8)) {
        return domain<CharacteristicStrip>();
    }
    const OdeRhs rhs = [&](double, std::span<const double> y, std::span<double> dydt) -> Result<void> {
        const Bindings b = bind(y);
        for (const auto& [rate, slot] : std::views::zip(rates, dydt)) {
            const auto v = eval_double(rate, b);
            if (!v) {
                return std::unexpected{MathError::undefined_value};
            }
            slot = *v;
        }
        return {};
    };
    const auto unpack = [&](std::span<const double> y) {
        return CharacteristicPoint{.x = {y.begin(), std::next(y.begin(), static_cast<std::ptrdiff_t>(n))},
                                   .u = y[n],
                                   .p = {std::next(y.begin(), static_cast<std::ptrdiff_t>(n) + 1), y.end()}};
    };
    CharacteristicStrip out;
    if (length == 0) {
        out.points.assign(count, start);
        out.drift = std::abs(*constraint);
        return out;
    }
    return solve_ivp(rhs, 0, y0, length, {.method = OdeMethod::dop853, .relative = 1e-10, .absolute = 1e-12})
        .and_then([&](const OdeSolution& s) -> Result<CharacteristicStrip> {
            for (std::size_t k = 0; k < count; ++k) {
                const auto y = k + 1 == count ? Result<std::vector<double>>{s.final_state()}
                                              : s.at(length * static_cast<double>(k) / static_cast<double>(count - 1));
                const auto f = y.and_then([&](const std::vector<double>& v) { return eval_double(pde.equation, bind(v)); });
                if (!f) {
                    return make_error<CharacteristicStrip>(f.error());
                }
                out.drift = std::max(out.drift, std::abs(*f));
                out.points.push_back(unpack(*y));
            }
            return out;
        });
}

auto complete_integral(const Pde& pde) -> Result<Expr> {
    if (!first_order(pde)) {
        return domain<Expr>();
    }
    const std::size_t n = pde.variables.size();
    const auto names = symbols_in(pde.equation);
    const auto constant = [](std::size_t i) { return std::format("a{}", i + 1); };
    for (std::size_t i = 0; i < n; ++i) {
        if (names.contains(constant(i))) {
            return domain<Expr>();
        }
    }
    const auto slope = [](const Expr& e, const std::string& v) { return differentiate(e, v).value_or(Expr::symbol(v)); };
    const auto depends = [&](const Expr& e, const std::string& v) { return !proved(slope(e, v)); };
    std::vector<std::string> p;
    for (std::size_t i = 0; i < n; ++i) {
        p.push_back(first_symbol(pde, i));
    }
    // sum a_i x_i, the slopes given by `values`.
    const auto plane = [&](const std::vector<Expr>& values) {
        std::vector<Expr> terms;
        for (const auto& [v, a] : std::views::zip(pde.variables, values)) {
            terms.push_back(product(a, Expr::symbol(v)));
        }
        return Expr::sum(std::move(terms));
    };
    const auto checked = [&](const Expr& u) -> Result<Expr> {
        return simplify(u).and_then([&](const Expr& s) { return verify_solution(pde, s) == Proof::yes ? Result<Expr>{s} : unsupported<Expr>(); });
    };
    std::vector<Expr> free;
    std::vector<std::pair<std::string, Expr>> planar;
    for (std::size_t i = 0; i < n; ++i) {
        free.push_back(Expr::symbol(constant(i)));
        planar.emplace_back(p.at(i), free.back());
    }
    const bool homogeneous = !depends(pde.equation, pde.unknown) && std::ranges::none_of(pde.variables, [&](const std::string& v) { return depends(pde.equation, v); });
    if (homogeneous) {
        for (std::size_t k = 0; k < n; ++k) {
            const std::string& pk = p.at(k);
            const Expr first = slope(pde.equation, pk);
            const Expr second = slope(first, pk);
            const Expr zero = Expr::integer(0);
            const Expr rest = substitute(pde.equation, Expr::symbol(pk), zero);
            std::optional<Expr> value;
            if (!proved(first) && proved(second)) {
                value = negative(over(rest, first));
            } else if (!depends(second, pk) && proved(substitute(first, Expr::symbol(pk), zero))) {
                value = Expr::apply("sqrt", {negative(over(product(Expr::integer(2), rest), second))});
            }
            if (!value) {
                continue;
            }
            // The other slopes are a1 .. a(n-1), and an is added.
            std::vector<std::pair<std::string, Expr>> others;
            std::vector<Expr> slopes(n, zero);
            for (std::size_t i = 0, next = 0; i < n; ++i) {
                if (i != k) {
                    slopes.at(i) = Expr::symbol(constant(next++));
                    others.emplace_back(p.at(i), slopes.at(i));
                }
            }
            slopes.at(k) = substitute_symbols(*value, others);
            if (auto u = checked(sum(plane(slopes), Expr::symbol(constant(n - 1))))) {
                return u;
            }
        }
        return unsupported<Expr>();
    }
    // Clairaut: F = c (u - sum x_i p_i - g(p)).
    const Expr c = slope(pde.equation, pde.unknown);
    std::vector<Expr> terms{Expr::symbol(pde.unknown), negative(over(pde.equation, c))};
    for (const auto& [v, s] : std::views::zip(pde.variables, p)) {
        terms.push_back(negative(product(Expr::symbol(v), Expr::symbol(s))));
    }
    const Expr g = Expr::sum(std::move(terms));
    if (proved(c) || depends(g, pde.unknown) || std::ranges::any_of(pde.variables, [&](const std::string& v) { return depends(g, v); })) {
        return unsupported<Expr>();
    }
    return tidy(g).and_then([&](const Expr& t) { return checked(sum(plane(free), substitute_symbols(t, planar))); });
}

auto solve_transport(const TransportProblem& problem) -> Result<Expr> {
    if (problem.variables.size() < 2 || problem.speeds.size() + 1 != problem.variables.size()) {
        return domain<Expr>();
    }
    std::vector<Expr> constants = problem.speeds;
    constants.push_back(problem.growth);
    constants.push_back(problem.source);
    // The unknown needs a name that is used nowhere.
    std::string unknown = "u";
    std::set<std::string> used(problem.variables.begin(), problem.variables.end());
    for (const Expr& e : constants) {
        used.merge(symbols_in(e));
    }
    used.merge(symbols_in(problem.initial));
    while (used.contains(unknown)) {
        unknown += "u";
    }
    for (const Expr& e : constants) {
        for (const std::string& v : problem.variables) {
            if (!free_of(e, Expr::symbol(v))) {
                return domain<Expr>();
            }
        }
    }
    const std::string& time = problem.variables.back();
    if (!free_of(problem.initial, Expr::symbol(time))) {
        return domain<Expr>();
    }
    const Expr t = Expr::symbol(time);
    std::vector<Expr> terms{Expr::symbol(unknown + "_" + time)};
    std::vector<std::pair<std::string, Expr>> back;
    for (const auto& [v, a] : std::views::zip(problem.variables, problem.speeds)) {
        terms.push_back(product(a, Expr::symbol(unknown + "_" + v)));
        back.emplace_back(v, sum(Expr::symbol(v), negative(product(a, t))));
    }
    terms.push_back(negative(product(problem.growth, Expr::symbol(unknown))));
    terms.push_back(negative(problem.source));
    const Expr growing = Expr::apply("exp", {product(problem.growth, t)});
    const Expr forced = proved(problem.growth) ? product(problem.source, t)
                                               : product(over(problem.source, problem.growth), sum(growing, Expr::integer(-1)));
    const auto solution = simplify(sum(product(substitute_symbols(problem.initial, back), growing), forced));
    const auto pde = make_pde(Expr::sum(std::move(terms)), problem.variables, unknown);
    if (!solution || !pde) {
        return make_error<Expr>(pde ? solution.error() : pde.error());
    }
    const Expr start = sum(substitute(*solution, t, Expr::integer(0)), negative(problem.initial));
    return verify_solution(*pde, *solution) == Proof::yes && proved(start) ? solution : unsupported<Expr>();
}

auto conservation_law_solution(const Expr& speed, const Expr& initial) -> Result<Expr> {
    const Expr x = Expr::symbol("x");
    const Expr t = Expr::symbol("t");
    const Expr u = Expr::symbol("u");
    if (!free_of(speed, x) || !free_of(speed, t) || !free_of(initial, t) || !free_of(initial, u)) {
        return domain<Expr>();
    }
    const Expr relation = sum(u, negative(substitute(initial, x, sum(x, negative(product(speed, t))))));
    return make_pde(sum(Expr::symbol("u_t"), product(speed, Expr::symbol("u_x"))), {"x", "t"})
        .and_then([&](const Pde& pde) { return verify_implicit_solution(pde, relation); })
        .and_then([&](Proof p) { return p == Proof::yes ? Result<Expr>{relation} : unsupported<Expr>(); });
}

auto breaking_time(const Expr& speed, const Expr& initial, double lower, double upper, const Bindings& constants)
    -> Result<std::optional<double>> {
    using Time = std::optional<double>;
    if (!std::isfinite(lower) || !std::isfinite(upper) || !(lower < upper) || !std::isfinite(upper - lower)) {
        return domain<Time>();
    }
    const auto slope = differentiate(substitute(speed, Expr::symbol("u"), initial), "x");
    if (!slope) {
        return make_error<Time>(slope.error());
    }
    std::optional<MathError> failed;
    Bindings at = constants;
    const auto value = [&](double x) {
        at.insert_or_assign("x", x);
        const auto v = eval_double(*slope, at);
        failed = v ? failed : std::optional{v.error()};
        return v.value_or(0.0);
    };
    constexpr int points = 4096;
    const double step = (upper - lower) / points;
    double best = lower;
    double least = value(lower);
    for (int k = 1; k <= points; ++k) {
        const double x = std::min(upper, lower + step * k);
        if (const double v = value(x); v < least) {
            least = v;
            best = x;
        }
    }
    double a = std::max(lower, best - step);
    double b = std::min(upper, best + step);
    for (int k = 0; k < 80; ++k) {
        const double third = (b - a) / 3;
        (value(a + third) < value(b - third) ? b : a) = value(a + third) < value(b - third) ? b - third : a + third;
    }
    least = std::min(least, value(std::midpoint(a, b)));
    if (failed) {
        return make_error<Time>(*failed);
    }
    const double time = -1 / least;
    return least < 0 && std::isfinite(time) ? Time{time} : Time{};
}

// --- Linear algebra ------------------------------------------------------------------------

auto rational_null_space(std::vector<SparseRow> rows, std::size_t columns) -> Result<std::vector<std::vector<BigRational>>> {
    using Basis = std::vector<std::vector<BigRational>>;
    if (columns > 5000) {
        return domain<Basis>();
    }
    // The reduced rows by their leading column, each with the leading value 1.
    std::map<std::size_t, SparseRow> reduced;
    const auto subtract = [](SparseRow& row, const SparseRow& other, const BigRational& factor) {
        for (const auto& [c, v] : other) {
            const BigRational next = row[c].subtract(factor.multiply(v));
            if (next.is_zero()) {
                row.erase(c);
            } else {
                row[c] = next;
            }
        }
    };
    for (SparseRow& row : rows) {
        std::erase_if(row, [](const auto& entry) { return entry.second.is_zero(); });
        if (!row.empty() && row.rbegin()->first >= columns) {
            return domain<Basis>();
        }
        // Known leading columns are removed everywhere, not only in front, so one pass is enough.
        std::vector<std::pair<std::size_t, BigRational>> hits;
        for (const auto& [c, v] : row) {
            if (reduced.contains(c)) {
                hits.emplace_back(c, v);
            }
        }
        for (const auto& [c, v] : hits) {
            subtract(row, reduced.at(c), v);
        }
        if (row.empty()) {
            continue;
        }
        const std::size_t lead = row.begin()->first;
        const auto scale = row.begin()->second.reciprocal();
        if (!scale) {
            return make_error<Basis>(scale.error());
        }
        for (auto& [c, v] : row) {
            v = v.multiply(*scale);
        }
        for (auto& [c, other] : reduced) {
            if (const auto it = other.find(lead); it != other.end()) {
                const BigRational factor = it->second;
                subtract(other, row, factor);
            }
        }
        reduced.emplace(lead, std::move(row));
    }
    Basis out;
    for (std::size_t c = 0; c < columns; ++c) {
        if (reduced.contains(c)) {
            continue;
        }
        std::vector<BigRational> v(columns, BigRational::from_int(0));
        v.at(c) = BigRational::from_int(1);
        for (const auto& [lead, row] : reduced) {
            if (const auto it = row.find(c); it != row.end()) {
                v.at(lead) = it->second.negate();
            }
        }
        out.push_back(std::move(v));
    }
    return out;
}

}  // namespace nimblecas
