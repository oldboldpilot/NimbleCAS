// Implementation of nimblecas.pde_symmetry.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_symmetry;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.pde_analysis;
import nimblecas.rational_null_space;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
template <class T>
auto unsupported() -> Result<T> { return make_error<T>(MathError::not_implemented); }

auto product(Expr a, Expr b) -> Expr { return Expr::product({std::move(a), std::move(b)}); }
auto negative(const Expr& a) -> Expr { return product(Expr::integer(-1), a); }
auto total(const DerivativeOrders& orders) -> std::size_t { return std::ranges::fold_left(orders, std::size_t{0}, std::plus{}); }

// --- Polynomials in the jet symbols ---

auto to_poly(const Expr& e) -> Result<MvPoly> {
    return std::visit(
        [&]<typename T>(const T& n) -> Result<MvPoly> {
            if constexpr (std::is_same_v<T, ConstantNode>) {
                return std::visit(
                    []<typename V>(const V& v) -> Result<MvPoly> {
                        if constexpr (std::is_same_v<V, std::int64_t>) {
                            return MvPoly::constant(BigRational::from_int(v));
                        } else if constexpr (std::is_same_v<V, double>) {
                            return unsupported<MvPoly>();
                        } else {
                            return BigRational::make(BigInt::from_i64(v.first), BigInt::from_i64(v.second)).transform([](BigRational r) {
                                return MvPoly::constant(std::move(r));
                            });
                        }
                    },
                    n.value);
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                return n.name == "pi" || n.name == "e" ? unsupported<MvPoly>() : Result<MvPoly>{MvPoly::variable(n.name)};
            } else if constexpr (std::is_same_v<T, AddNode>) {
                MvPoly out;
                return try_for_each(n.terms, [&](const Expr& t) -> Result<void> {
                    return to_poly(t).transform([&](const auto& p) { out = out + p; });
                }).and_then([&]() -> Result<MvPoly> { return std::move(out); });
            } else if constexpr (std::is_same_v<T, MulNode>) {
                MvPoly out = MvPoly::one();
                return try_find_first(n.factors, [&](const Expr& f) -> Result<std::optional<MvPoly>> {
                    return to_poly(f).and_then([&](const auto& p) -> Result<std::optional<MvPoly>> {
                        if (p.terms().size() * out.terms().size() > 200'000) {
                            return unsupported<MvPoly>();
                        }
                        out = out * p;
                        return {};
                    });
                }).and_then([&](auto decided) -> Result<MvPoly> {
                    if (decided) {
                        return *std::move(decided);
                    }
                    return std::move(out);
                });
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return simplify(n.exponent).and_then([&](const Expr& k) -> Result<MvPoly> {
                    if (!std::holds_alternative<ConstantNode>(k.node().value) ||
                        !std::holds_alternative<std::int64_t>(std::get<ConstantNode>(k.node().value).value)) {
                        return unsupported<MvPoly>();
                    }
                    const auto power = std::get<std::int64_t>(std::get<ConstantNode>(k.node().value).value);
                    return to_poly(n.base).and_then([&](const MvPoly& base) -> Result<MvPoly> {
                        if (power < -64 || power > 64 || (base.terms().size() > 1 && power > 16)) {
                            return unsupported<MvPoly>();
                        }
                        if (power < 0) {  // only a number has an inverse here
                            return !base.is_constant() ? unsupported<MvPoly>()
                                                       : base.constant_value().pow(power).transform([](BigRational r) { return MvPoly::constant(std::move(r)); });
                        }
                        return base.pow(static_cast<std::size_t>(power));
                    });
                });
            } else {
                return unsupported<MvPoly>();
            }
        },
        e.node().value);
}
auto to_i64(const BigInt& b) -> std::optional<std::int64_t> {
    const std::string s = b.to_string();
    std::int64_t v = 0;
    return parse_number(s, v).ec == std::errc{} ? std::optional{v} : std::nullopt;
}
auto to_rational(const BigRational& r) -> Result<Rational> {
    const auto a = to_i64(r.numerator());
    const auto b = to_i64(r.denominator());
    return a && b ? Rational::make(*a, *b) : make_error<Rational>(MathError::overflow);
}
auto to_expr(const MvPoly& p) -> Result<Expr> {
    std::vector<Expr> terms;
    return try_for_each(p.terms(), [&](const MvTerm& t) -> Result<void> {
        return to_rational(t.coeff).and_then([](const Rational& r) { return Expr::rational(r.numerator(), r.denominator()); }).transform([&](const auto& c) {
            std::vector<Expr> factors{c};
            for (const auto& [name, k] : t.mon.powers) {
                factors.push_back(k == 1 ? Expr::symbol(name) : Expr::power(Expr::symbol(name), Expr::integer(static_cast<std::int64_t>(k))));
            }
            terms.push_back(Expr::product(std::move(factors)));
        });
    }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
}
auto symbol_name(const Pde& pde, const DerivativeOrders& orders) -> std::string {
    std::string out;
    for (const auto& [v, k] : std::views::zip(pde.variables, orders)) {
        out.append(k, v.front());
    }
    return out.empty() ? pde.unknown : pde.unknown + "_" + out;
}
auto single(std::size_t n, std::size_t i) -> DerivativeOrders {
    DerivativeOrders out(n, 0);
    out.at(i) = 1;
    return out;
}
// The orders of a derivative of the unknown, however high; derivative_orders for names that are valid.
auto orders_of(const Pde& pde, const std::string& name) -> std::optional<DerivativeOrders> { return derivative_orders(pde, name); }

// The coefficients of a field as unknown functions of the variables and u: xi1, .., phi with derivatives
// phi_xu, the letters in the order of the variables and then u.
struct Unknowns {
    std::vector<std::string> names;
    std::vector<std::string> letters;
    [[nodiscard]] auto owns(const std::string& s) const -> bool { return std::ranges::contains(names, s.substr(0, s.find('_'))); }
    [[nodiscard]] auto derivative(const std::string& s, const std::string& letter) const -> std::string {
        const auto cut = s.find('_');
        std::string tail = (cut == std::string::npos ? std::string{} : s.substr(cut + 1)) + letter;
        std::ranges::stable_sort(tail, {}, [&](char c) { return std::ranges::find(letters, std::string(1, c)) - letters.begin(); });
        return s.substr(0, cut) + "_" + tail;
    }
};
// D_i of a polynomial.
auto along(const Pde& pde, const MvPoly& p, std::size_t i, const Unknowns& functions = {}) -> MvPoly {
    const std::string& letter = pde.variables.at(i);
    MvPoly out = p.partial_derivative(letter);
    const MvPoly slope = MvPoly::variable(symbol_name(pde, single(pde.variables.size(), i)));
    for (const std::string& name : p.variables()) {
        if (functions.owns(name)) {
            const MvPoly inner = MvPoly::variable(functions.derivative(name, letter)) + MvPoly::variable(functions.derivative(name, pde.unknown)) * slope;
            out = out + p.partial_derivative(name) * inner;
        } else if (auto orders = orders_of(pde, name)) {
            ++orders->at(i);
            out = out + p.partial_derivative(name) * MvPoly::variable(symbol_name(pde, *orders));
        }
    }
    return out;
}
auto along_all(const Pde& pde, MvPoly p, const DerivativeOrders& orders, const Unknowns& functions = {}) -> MvPoly {
    for (std::size_t i = 0; i < orders.size(); ++i) {
        for (std::size_t k = 0; k < orders.at(i); ++k) {
            p = along(pde, p, i, functions);
        }
    }
    return p;
}
auto derivatives_of(const Pde& pde, const MvPoly& p) -> std::vector<DerivativeOrders> {
    std::vector<DerivativeOrders> out;
    for (const std::string& name : p.variables()) {
        if (auto orders = orders_of(pde, name)) {
            out.push_back(std::move(*orders));
        }
    }
    return out;
}

struct PolyField {
    std::vector<MvPoly> variables;
    MvPoly unknown;
};
auto characteristic(const Pde& pde, const PolyField& x) -> MvPoly {
    MvPoly out = x.unknown;
    for (std::size_t i = 0; i < pde.variables.size(); ++i) {
        out = out - x.variables.at(i) * MvPoly::variable(symbol_name(pde, single(pde.variables.size(), i)));
    }
    return out;
}
// pr X (F) = sum_J D_J(Q) dF/du_J + sum xi_i D_i F.
auto prolonged(const Pde& pde, const MvPoly& f, const PolyField& x, const Unknowns& functions = {}) -> MvPoly {
    const MvPoly q = characteristic(pde, x);
    MvPoly out;
    for (const DerivativeOrders& orders : derivatives_of(pde, f)) {
        out = out + along_all(pde, q, orders, functions) * f.partial_derivative(symbol_name(pde, orders));
    }
    for (std::size_t i = 0; i < pde.variables.size(); ++i) {
        out = out + x.variables.at(i) * along(pde, f, i, functions);
    }
    return out;
}
// The derivative that F = 0 determines, and its value.
struct Solved {
    std::string name;
    MvPoly value;
};
auto solve_leading(const Pde& pde, const MvPoly& f) -> Result<Solved> {
    auto candidates = derivatives_of(pde, f);
    std::ranges::stable_sort(candidates, std::ranges::greater{}, total);
    for (const DerivativeOrders& orders : candidates) {
        const std::string name = symbol_name(pde, orders);
        const MvPoly c = f.partial_derivative(name);
        if (total(orders) > 0 && c.is_constant()) {
            if (const auto inverse = c.constant_value().reciprocal()) {
                return Solved{.name = name, .value = MvPoly::variable(name) - f.scalar_mul(*inverse)};
            }
        }
    }
    return unsupported<Solved>();
}
auto on_solutions(const MvPoly& p, const Solved& s) -> MvPoly {
    MvPoly power = MvPoly::one();
    MvPoly out;
    for (std::size_t k = 0; k <= p.degree_in(s.name); ++k) {
        std::vector<MvTerm> slice;
        for (const MvTerm& t : p.terms()) {
            if (t.mon.degree_in(s.name) == k) {
                slice.push_back({t.mon.without_var(s.name), t.coeff});
            }
        }
        out = out + MvPoly::from_terms(std::move(slice)) * power;
        power = power * s.value;
    }
    return out;
}

// All monomials of total degree <= degree; more of them than the limit are an error.
auto monomials(const std::vector<std::string>& names, std::size_t degree, std::size_t limit) -> Result<std::vector<MvPoly>> {
    std::vector<MvPoly> out{MvPoly::one()};
    for (const std::string& name : names) {
        const std::vector<MvPoly> before = out;
        for (std::size_t k = 1; k <= degree; ++k) {
            for (const MvPoly& m : before) {
                if (m.total_degree() + k <= degree) {
                    out.push_back(m * MvPoly::variable(name, k));
                }
            }
            if (out.size() > limit) {
                return domain<std::vector<MvPoly>>();
            }
        }
    }
    return out;
}
using Key = std::vector<std::pair<std::string, std::size_t>>;
// The combinations sum c_k values_k = 0.
auto relations(const std::vector<MvPoly>& values) -> Result<std::vector<std::vector<BigRational>>> {
    std::map<Key, SparseRow> rows;
    for (std::size_t k = 0; const MvPoly& p : values) {
        for (const MvTerm& t : p.terms()) {
            rows[Key(t.mon.powers.begin(), t.mon.powers.end())].emplace(k, t.coeff);
        }
        ++k;
    }
    std::vector<SparseRow> list;
    std::ranges::transform(rows, std::back_inserter(list), [](const auto& entry) { return entry.second; });
    return rational_null_space(std::move(list), values.size());
}
auto combine(std::span<const BigRational> c, const std::vector<MvPoly>& basis) -> MvPoly {
    MvPoly out;
    for (const auto& [a, m] : std::views::zip(c, basis)) {
        if (!a.is_zero()) {
            out = out + m.scalar_mul(a);
        }
    }
    return out;
}
auto valid(const Pde& pde) -> bool { return make_pde(Expr::integer(0), pde.variables, pde.unknown).has_value(); }
auto only_jets(const Pde& pde, const MvPoly& p) -> bool {
    return std::ranges::all_of(p.variables(), [&](const std::string& s) { return std::ranges::contains(pde.variables, s) || orders_of(pde, s); });
}
auto bounded_order(const Pde& pde, const MvPoly& p) -> bool {
    return std::ranges::all_of(derivatives_of(pde, p), [](const DerivativeOrders& o) { return total(o) <= kMaxPdeOrder; });
}
auto valid(const Pde& pde, const PointSymmetry& x) -> bool {
    const auto of_point = [&](const Expr& e) { return std::ranges::all_of(derivatives_in(pde, e), [](const DerivativeOrders& o) { return total(o) == 0; }); };
    return valid(pde) && x.variables.size() == pde.variables.size() && of_point(x.unknown) && std::ranges::all_of(x.variables, of_point);
}
auto to_field(const PointSymmetry& x) -> Result<PolyField> {
    PolyField out;
    return try_for_each(x.variables, [&](const Expr& e) -> Result<void> {
        return to_poly(e).transform([&](auto p) { out.variables.push_back(std::move(p)); });
    }).and_then([&]() -> Result<PolyField> {
        return to_poly(x.unknown).transform([&](MvPoly p) {
            out.unknown = std::move(p);
            return std::move(out);
        });
    });
}
auto to_exprs(const std::vector<MvPoly>& ps) -> Result<std::vector<Expr>> {
    std::vector<Expr> out;
    return try_for_each(ps, [&](const MvPoly& p) -> Result<void> {
        return to_expr(p).transform([&](auto e) { out.push_back(std::move(e)); });
    }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
}

auto euler(const Pde& pde, const MvPoly& l) -> MvPoly {
    MvPoly out;
    for (const DerivativeOrders& orders : derivatives_of(pde, l)) {
        const MvPoly term = along_all(pde, l.partial_derivative(symbol_name(pde, orders)), orders);
        out = total(orders) % 2 == 0 ? out + term : out - term;
    }
    return out;
}

// G of degree m > 0 in the jets satisfies m G = sum u_J dG/du_J, and u_J W is integrated by parts until u stands
// without derivatives; what is left is u E(G) = 0. The part free of the jets is integrated in the first variable.
auto potential(const Pde& pde, const MvPoly& g) -> Result<std::vector<MvPoly>> {
    using Out = std::vector<MvPoly>;
    if (!euler(pde, g).is_zero()) {
        return domain<Out>();
    }
    Out out(pde.variables.size());
    std::map<std::size_t, std::vector<MvTerm>> by_degree;
    for (const MvTerm& t : g.terms()) {
        std::size_t m = 0;
        for (const auto& [name, k] : t.mon.powers) {
            m += orders_of(pde, name) ? k : 0;
        }
        by_degree[m].push_back(t);
    }
    return try_for_each(by_degree, [&](const auto& entry) -> Result<void> {
        const auto& [m, terms] = entry;
        if (m == 0) {
            const std::string& x = pde.variables.front();
            return try_for_each(terms, [&](const MvTerm& t) -> Result<void> {
                return BigRational::from_int(static_cast<std::int64_t>(t.mon.degree_in(x)) + 1).reciprocal().transform([&](const auto& scale) { out.front() = out.front() + MvPoly::from_terms({t}).scalar_mul(scale) * MvPoly::variable(x); });
            });
        }
        return BigRational::from_int(static_cast<std::int64_t>(m)).reciprocal().transform([&](const auto& scale) {
            const MvPoly part = MvPoly::from_terms(terms).scalar_mul(scale);
            for (DerivativeOrders orders : derivatives_of(pde, part)) {
                MvPoly weight = part.partial_derivative(symbol_name(pde, orders));
                for (std::size_t i = 0; i < orders.size(); ++i) {
                    while (orders.at(i) > 0) {
                        --orders.at(i);
                        out.at(i) = out.at(i) + MvPoly::variable(symbol_name(pde, orders)) * weight;
                        weight = -along(pde, weight, i);
                    }
                }
            }
        });
    }).and_then([&]() -> Result<Out> {
        MvPoly check = g;
        for (std::size_t i = 0; i < out.size(); ++i) {
            check = check - along(pde, out.at(i), i);
        }
        return check.is_zero() ? Result<Out>{std::move(out)} : unsupported<Out>();
    });
}
auto law(const Pde& pde, const MvPoly& multiplier, const MvPoly& f) -> Result<ConservationLaw> {
    return potential(pde, multiplier * f).and_then(to_exprs).and_then([&](const std::vector<Expr>& fluxes) {
        return to_expr(multiplier).transform([&](const Expr& m) { return ConservationLaw{.multiplier = m, .fluxes = fluxes}; });
    });
}
// F for the searches: a polynomial in the variables and jets only.
auto search_poly(const Pde& pde) -> Result<MvPoly> {
    return to_poly(pde.equation).and_then([&](const MvPoly& f) {
        return only_jets(pde, f) && bounded_order(pde, f) ? Result<MvPoly>{f} : domain<MvPoly>();
    });
}

}  // namespace

// --- Symmetries --------------------------------------------------------------------

auto prolongation_coefficient(const Pde& pde, const PointSymmetry& field, const DerivativeOrders& orders) -> Result<Expr> {
    // Each order is tested alone first, so that the sum cannot wrap.
    if (!valid(pde, field) || orders.size() != pde.variables.size() || std::ranges::any_of(orders, [](std::size_t k) { return k > kMaxPdeOrder; }) ||
        total(orders) > kMaxPdeOrder) {
        return domain<Expr>();
    }
    std::vector<Expr> q{field.unknown};
    std::vector<Expr> transported;
    for (std::size_t i = 0; i < orders.size(); ++i) {
        q.push_back(negative(product(field.variables.at(i), Expr::symbol(symbol_name(pde, single(orders.size(), i))))));
        DerivativeOrders next = orders;
        ++next.at(i);
        transported.push_back(product(field.variables.at(i), Expr::symbol(symbol_name(pde, next))));
    }
    Result<Expr> d = Expr::sum(std::move(q));
    for (std::size_t i = 0; i < orders.size(); ++i) {
        for (std::size_t k = 0; k < orders.at(i); ++k) {
            d = d.and_then([&](const Expr& e) { return jet_derivative(pde, e, i); });
        }
    }
    return d.and_then([&](const Expr& e) {
        transported.push_back(e);
        return simplify(Expr::sum(std::move(transported)));
    });
}

auto apply_prolongation(const Pde& pde, const PointSymmetry& field) -> Result<Expr> {
    if (!valid(pde, field)) {
        return domain<Expr>();
    }
    std::vector<Expr> terms;
    const auto add = [&](const Expr& coefficient, const std::string& by) -> Result<void> {
        return differentiate(pde.equation, by).transform([&](const Expr& slope) { terms.push_back(product(coefficient, slope)); });
    };
    return try_for_each(derivatives_in(pde, pde.equation), [&](const DerivativeOrders& orders) -> Result<void> {
        return prolongation_coefficient(pde, field, orders).and_then([&](const Expr& c) { return add(c, symbol_name(pde, orders)); });
    }).and_then([&]() -> Result<Expr> {
        return try_for_each(std::views::zip(pde.variables, field.variables), [&](const auto& entry) -> Result<void> {
            const auto& [v, xi] = entry;
            return add(xi, v);
        }).and_then([&]() -> Result<Expr> { return simplify(Expr::sum(std::move(terms))); });
    });
}

auto is_lie_symmetry(const Pde& pde, const PointSymmetry& field) -> Result<Proof> {
    return apply_prolongation(pde, field).and_then([&](const auto& applied) -> Result<Proof> {
        for (const DerivativeOrders& orders : derivatives_in(pde, pde.equation)) {
            const Expr s = Expr::symbol(symbol_name(pde, orders));
            const auto c = differentiate(pde.equation, symbol_name(pde, orders)).and_then(tidy);
            if (total(orders) == 0 || !c || !free_of(*c, s) || prove_zero(*c) == Proof::yes) {
                continue;
            }
            const Expr rest = substitute(pde.equation, s, Expr::integer(0));
            return prove_zero(substitute(applied, s, negative(product(rest, Expr::power(*c, Expr::integer(-1))))));
        }
        return unsupported<Proof>();
    });
}

auto determining_equations(const Pde& pde) -> Result<std::vector<Expr>> {
    using Out = std::vector<Expr>;
    if (!valid(pde) || pde.unknown.size() != 1) {
        return domain<Out>();
    }
    return to_poly(pde.equation).and_then([&](const auto& f) -> Result<Out> {
        if (!bounded_order(pde, f) || std::ranges::any_of(f.variables(), [](const std::string& s) { return s.starts_with("xi") || s.starts_with("phi"); })) {
            return domain<Out>();
        }
        Unknowns functions{.letters = pde.variables};
        functions.letters.push_back(pde.unknown);
        PolyField x;
        for (std::size_t i = 0; i < pde.variables.size(); ++i) {
            functions.names.push_back(std::format("xi{}", i + 1));
            x.variables.push_back(MvPoly::variable(functions.names.back()));
        }
        functions.names.emplace_back("phi");
        x.unknown = MvPoly::variable("phi");
        return solve_leading(pde, f).and_then([&](const Solved& s) {
            // The derivatives of u are independent, so each of their coefficients vanishes.
            std::map<Key, std::vector<MvTerm>> parts;
            const MvPoly condition = on_solutions(prolonged(pde, f, x, functions), s);
            for (const MvTerm& t : condition.terms()) {
                Key key;
                Monomial rest = t.mon;
                for (const auto& [name, k] : t.mon.powers) {
                    if (const auto o = orders_of(pde, name); o && total(*o) > 0) {
                        key.emplace_back(name, k);
                        rest = rest.without_var(name);
                    }
                }
                parts[key].push_back({rest, t.coeff});
            }
            std::vector<MvPoly> list;
            for (const auto& [key, terms] : parts) {
                const MvPoly p = MvPoly::from_terms(terms).monic();
                if (!std::ranges::contains(list, p)) {
                    list.push_back(p);
                }
            }
            std::ranges::stable_sort(list, {}, [](const MvPoly& p) { return p.terms().size(); });
            return to_exprs(list);
        });
    });
}

namespace {

// What a field has to satisfy, for each field with one component that is one of the monomials.
auto symmetry_conditions(const Pde& pde, const MvPoly& f, const Solved& s, const std::vector<MvPoly>& powers) -> std::vector<MvPoly> {
    const std::size_t n = pde.variables.size();
    std::vector<MvPoly> out;
    for (std::size_t i = 0; i <= n; ++i) {
        for (const MvPoly& m : powers) {
            PolyField x{.variables = std::vector<MvPoly>(n)};
            (i < n ? x.variables.at(i) : x.unknown) = m;
            out.push_back(on_solutions(prolonged(pde, f, x), s));
        }
    }
    return out;
}
// The field whose components have the coefficients c, one block after the other.
auto symmetry_of(std::span<const BigRational> c, const std::vector<MvPoly>& powers) -> Result<PointSymmetry> {
    std::vector<MvPoly> parts;
    for (; !c.empty(); c = c.subspan(powers.size())) {
        parts.push_back(combine(c.first(powers.size()), powers));
    }
    return to_exprs(parts).transform([](std::vector<Expr> components) {
        PointSymmetry x{.variables = std::move(components)};
        x.unknown = x.variables.back();
        x.variables.pop_back();
        return x;
    });
}
// The variables and the derivatives up to an order, without the one that the equation determines.
auto jet_names(const Pde& pde, std::size_t order, const std::string& without) -> std::vector<std::string> {
    std::vector<DerivativeOrders> jets{DerivativeOrders(pde.variables.size(), 0)};
    for (std::size_t i = 0; i < pde.variables.size(); ++i) {
        const auto before = jets;
        for (const DerivativeOrders& o : before) {
            for (std::size_t k = 1; k + total(o) <= order; ++k) {
                jets.push_back(o);
                jets.back().at(i) = k;
            }
        }
    }
    std::vector<std::string> names = pde.variables;
    for (const DerivativeOrders& o : jets) {
        if (auto name = symbol_name(pde, o); name != without) {
            names.push_back(std::move(name));
        }
    }
    return names;
}

}  // namespace

auto lie_point_symmetries(const Pde& pde, std::size_t degree) -> Result<std::vector<PointSymmetry>> {
    using Out = std::vector<PointSymmetry>;
    if (!valid(pde) || degree > 4) {
        return domain<Out>();
    }
    std::vector<std::string> names = pde.variables;
    names.push_back(pde.unknown);
    return search_poly(pde).and_then([&](const MvPoly& f) {
        return solve_leading(pde, f).and_then([&](const Solved& s) {
            return monomials(names, degree, 2000).and_then([&](const std::vector<MvPoly>& powers) {
                return relations(symmetry_conditions(pde, f, s, powers)).and_then([&](const auto& basis) {
                    return try_transform(basis, [&](const auto& c) { return symmetry_of(c, powers); });
                });
            });
        });
    });
}

auto lie_bracket(const Pde& pde, const PointSymmetry& x, const PointSymmetry& y) -> Result<PointSymmetry> {
    if (!valid(pde, x) || !valid(pde, y)) {
        return domain<PointSymmetry>();
    }
    std::vector<std::string> names = pde.variables;
    names.push_back(pde.unknown);
    const auto entries = [](const PointSymmetry& p) {
        std::vector<Expr> v = p.variables;
        v.push_back(p.unknown);
        return v;
    };
    const auto a = entries(x);
    const auto b = entries(y);
    return try_transform(std::views::zip(a, b), [&](const auto& components) {
        const auto& [ai, bi] = components;
        std::vector<Expr> terms;
        return try_for_each(std::views::zip(names, a, b), [&](const auto& field) {
            const auto& [name, aj, bj] = field;
            return zip_results(differentiate(ai, name), differentiate(bi, name)).transform(unpacked([&](const Expr& da, const Expr& db) {
                terms.push_back(product(aj, db));
                terms.push_back(negative(product(bj, da)));
            }));
        }).and_then([&] { return tidy(Expr::sum(std::move(terms))); });
    }).transform([](std::vector<Expr> made) {
        PointSymmetry out;
        out.unknown = std::move(made.back());
        made.pop_back();
        out.variables = std::move(made);
        return out;
    });
}

namespace {

// One polynomial for a field, its components marked by powers of a symbol that no expression can hold.
auto pack(const Pde& pde, const PointSymmetry& x) -> Result<MvPoly> {
    if (!valid(pde, x)) {
        return domain<MvPoly>();
    }
    return to_field(x).transform([](const PolyField& p) {
        MvPoly out = p.unknown;
        for (std::size_t i = 1; const MvPoly& xi : p.variables) {
            out = out + xi * MvPoly::variable("#", i++);
        }
        return out;
    });
}
// The coefficients of p in the independent basis, which is changed for a moment only.
auto coordinates(std::vector<MvPoly>& basis, const MvPoly& p) -> Result<std::vector<Rational>> {
    // p is the only free column, so its coefficient in the relation is 1.
    basis.push_back(-p);
    const auto found = relations(basis);
    basis.pop_back();
    return found.and_then([](const auto& list) -> Result<std::vector<Rational>> {
        if (list.empty()) {
            return domain<std::vector<Rational>>();
        }
        return try_transform(list.front() | std::views::take(list.front().size() - 1), [](const BigRational& c) { return to_rational(c); });
    });
}
auto negated(std::span<const Rational> v) -> Result<std::vector<Rational>> {
    return try_transform(v, [](const Rational& r) { return r.negate(); });
}

}  // namespace

auto symmetry_algebra(const Pde& pde, std::span<const PointSymmetry> basis) -> Result<StructureTable> {
    if (basis.size() > 200) {
        return domain<StructureTable>();
    }
    const auto packed_field = [&](const PointSymmetry& x) { return pack(pde, x); };
    const std::size_t n = basis.size();
    return try_transform(basis, packed_field).and_then([&](std::vector<MvPoly> packed) {
        StructureTable out(n, std::vector<std::vector<Rational>>(n, std::vector<Rational>(n)));
        const auto fill = [&](std::size_t i, std::size_t j) {
            return lie_bracket(pde, basis[i], basis[j])
                .and_then(packed_field)
                .and_then([&](const MvPoly& bracket) { return coordinates(packed, bracket).transform(assign_to(out.at(i).at(j))); })
                .and_then([&] { return negated(out.at(i).at(j)).transform(assign_to(out.at(j).at(i))); });
        };
        return relations(packed)
            .and_then([](const auto& dependent) { return dependent.empty() ? Result<void>{} : domain<void>(); })
            .and_then([&] {
                return try_for_each(std::views::iota(std::size_t{0}, n), [&](std::size_t i) {
                    return try_for_each(std::views::iota(std::size_t{0}, i), [&](std::size_t j) { return fill(i, j); });
                });
            })
            .transform([&] { return std::move(out); });
    });
}

// --- Conservation laws ---------------------------------------------------------------------

auto euler_operator(const Pde& space, const Expr& lagrangian) -> Result<Expr> {
    if (!valid(space)) {
        return domain<Expr>();
    }
    std::vector<Expr> terms;
    return try_find_first(derivatives_in(space, lagrangian), [&](const DerivativeOrders& orders) -> Result<std::optional<Expr>> {
        if (total(orders) > kMaxPdeOrder) {
            return domain<Expr>();
        }
        auto d = differentiate(lagrangian, symbol_name(space, orders));
        for (std::size_t i = 0; i < orders.size(); ++i) {
            for (std::size_t k = 0; k < orders.at(i); ++k) {
                d = d.and_then([&](const Expr& e) { return jet_derivative(space, e, i); });
            }
        }
        return d.and_then([&](const auto& d) -> Result<std::optional<Expr>> {
            terms.push_back(total(orders) % 2 == 0 ? d : negative(d));
            return {};
        });
    }).and_then([&](auto decided) -> Result<Expr> {
        if (decided) {
            return *std::move(decided);
        }
        return simplify(Expr::sum(std::move(terms)));
    });
}

auto divergence_potential(const Pde& space, const Expr& g) -> Result<std::vector<Expr>> {
    if (!valid(space)) {
        return domain<std::vector<Expr>>();
    }
    return to_poly(g).and_then([&](const MvPoly& p) {
        return bounded_order(space, p) ? potential(space, p).and_then(to_exprs) : domain<std::vector<Expr>>();
    });
}

auto conservation_laws(const Pde& pde, std::size_t degree, std::size_t order) -> Result<std::vector<ConservationLaw>> {
    using Out = std::vector<ConservationLaw>;
    if (!valid(pde) || degree > 4 || order > 4) {
        return domain<Out>();
    }
    return search_poly(pde).and_then([&](const MvPoly& f) {
        return solve_leading(pde, f).and_then([&](const Solved& leading) {
            return monomials(jet_names(pde, order, leading.name), degree, 2000).and_then([&](const std::vector<MvPoly>& powers) {
                std::vector<MvPoly> conditions;
                std::ranges::transform(powers, std::back_inserter(conditions), [&](const MvPoly& m) { return euler(pde, m * f); });
                return relations(conditions).and_then([&](const auto& basis) {
                    return try_transform(basis, [&](const auto& c) { return law(pde, combine(c, powers), f); });
                });
            });
        });
    });
}

auto noether_law(const Pde& space, const Expr& lagrangian, const PointSymmetry& field) -> Result<ConservationLaw> {
    if (!valid(space, field)) {
        return domain<ConservationLaw>();
    }
    return to_poly(lagrangian).and_then([&](const MvPoly& l) {
        return to_field(field).and_then([&](const PolyField& x) {
            // The Euler-Lagrange equation has at most twice the order, which has to stay in range.
            const bool low = std::ranges::all_of(derivatives_of(space, l), [](const DerivativeOrders& o) { return 2 * total(o) <= kMaxPdeOrder; });
            return low ? law(space, characteristic(space, x), euler(space, l)) : domain<ConservationLaw>();
        });
    });
}

}  // namespace nimblecas
