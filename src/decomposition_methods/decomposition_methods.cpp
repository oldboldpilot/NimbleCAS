// The implementation of nimblecas.decomposition_methods.
// @author Olumuyiwa Oluwasanmi

module nimblecas.decomposition_methods;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expand;
import nimblecas.expr_operators;
import nimblecas.integers;
import nimblecas.simplify;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

using Q = BigRational;
using Poly = BigRationalPoly;
// The coefficients of p^0, p^1, .. of a series in the bookkeeping parameter p, each a polynomial in x.
using Graded = std::vector<Poly>;

constexpr std::size_t kMostTerms = 24;
constexpr std::int64_t kMostDegree = 400;
constexpr std::size_t kMostBits = 20'000;
constexpr std::size_t kMostNodes = 2000;

auto whole(std::int64_t n) -> Q { return Q::from_int(n); }
auto as_int(std::size_t n) -> std::int64_t { return static_cast<std::int64_t>(n); }

// --- Series in p -----------------------------------------------------------------------------------

auto constant_part(const Graded& a) -> std::optional<Q> {
    return a.front().degree() <= 0 ? std::optional{a.front().coefficient(0)} : std::nullopt;
}
auto single(const Poly& p, std::size_t grades) -> Graded {
    Graded out(grades);
    out.front() = p;
    return out;
}
auto sum_of(const Graded& a, const Graded& b) -> Graded {
    return std::views::zip_transform([](const Poly& p, const Poly& q) { return p.add(q); }, a, b) | std::ranges::to<Graded>();
}
// The coefficient of p^n of a b with a weight for each pair of grades (i of a, n - i of b), i from `from` on.
template <class Weight>
auto convolution(const Graded& a, const Graded& b, std::size_t n, std::size_t from, Weight weight) -> Poly {
    Poly sum;
    for (const auto& [i, p] : std::views::enumerate(a) | std::views::take(n + 1) | std::views::drop(from)) {
        const std::size_t other = n - static_cast<std::size_t>(i);
        if (!p.is_zero() && !b.at(other).is_zero()) {
            sum = sum.add(p.multiply(b.at(other)).scale(weight(i)));
        }
    }
    return sum;
}
auto too_large(const Poly& p) -> bool {
    return p.degree() > kMostDegree || std::ranges::any_of(p.coefficients(), [](const Q& c) { return 32 * std::max(c.numerator().limbs().size(), c.denominator().limbs().size()) > kMostBits; });
}
auto product_of(const Graded& a, const Graded& b) -> Result<Graded> {
    Graded out;
    for (std::size_t n = 0; n < a.size(); ++n) {
        out.push_back(convolution(a, b, n, 0, [](auto) { return whole(1); }));
        if (too_large(out.back())) {
            return make_error<Graded>(MathError::not_implemented);
        }
    }
    return out;
}
auto reciprocal_of(std::size_t n) -> Q { return whole(as_int(n)).reciprocal().value_or(Q{}); }

// y with y' = a' z in p and y_0 given, grade by grade: n y_n = the sum of k a_k z_(n-k), k from 1 on. `sign` is that of a'.
struct Pair {
    Graded first;
    Graded second;
};
// first' = a' second, second' = sign a' first: exp for equal ones, sin and cos, sinh and cosh.
auto rotation(const Graded& a, const Q& first, const Q& second, std::int64_t sign) -> Result<Pair> {
    if (constant_part(a) != Q{}) {
        return make_error<Pair>(MathError::not_implemented);
    }
    Pair out{{Poly::constant(first)}, {Poly::constant(second)}};
    for (std::size_t n = 1; n < a.size(); ++n) {
        const auto weight = [](auto k) { return whole(static_cast<std::int64_t>(k)); };
        const Poly up = convolution(a, out.second, n, 1, weight).scale(reciprocal_of(n));
        const Poly down = convolution(a, out.first, n, 1, weight).scale(whole(sign).multiply(reciprocal_of(n)));
        if (too_large(up) || too_large(down)) {
            return make_error<Pair>(MathError::not_implemented);
        }
        out.first.push_back(up);
        out.second.push_back(down);
    }
    return out;
}

auto exact_root(const Q& c, const BigInt& index) -> std::optional<Q> {
    const auto k = index.to_i64();
    if (!k || *k > 64 || c.sign() <= 0) {
        return std::nullopt;
    }
    const auto up = integers::integer_root(c.numerator(), static_cast<std::uint32_t>(*k));
    const auto down = integers::integer_root(c.denominator(), static_cast<std::uint32_t>(*k));
    return up && down && up->exact && down->exact ? Q::make(up->root, down->root).transform([](const Q& q) { return std::optional{q}; }).value_or(std::nullopt) : std::nullopt;
}

// a^q for a constant a_0 that is not 0, from a y' = q a' y.
auto fractional_power(const Graded& a, const Q& q) -> Result<Graded> {
    const auto start = constant_part(a);
    if (!start || start->is_zero()) {
        return make_error<Graded>(start && q.sign() < 0 && std::ranges::all_of(a, &Poly::is_zero) ? MathError::division_by_zero : MathError::not_implemented);
    }
    const auto root = q.is_integer() ? start : exact_root(*start, q.denominator());
    const auto exponent = q.numerator().to_i64();
    if (!root || !exponent || std::abs(*exponent) > 1000) {
        return make_error<Graded>(start->sign() < 0 ? MathError::domain_error : MathError::not_implemented);
    }
    return zip_results(root->pow(*exponent), start->reciprocal()).and_then([&](const auto& parts) -> Result<Graded> {
        const auto& [first, down] = parts;
        Graded y{Poly::constant(first)};
        for (std::size_t n = 1; n < a.size(); ++n) {
            y.push_back(Poly{});
            // n a_0 y_n = the sum of (q k - (n - k)) a_k y_(n-k).
            const auto weight = [&](auto k) { return q.multiply(whole(static_cast<std::int64_t>(k))).subtract(whole(as_int(n) - static_cast<std::int64_t>(k))); };
            y.back() = convolution(a, y, n, 1, weight).scale(down.multiply(reciprocal_of(n)));
            if (too_large(y.back())) {
                return make_error<Graded>(MathError::not_implemented);
            }
        }
        return y;
    });
}
auto logarithm(const Graded& a) -> Result<Graded> {
    if (constant_part(a) != whole(1)) {
        return make_error<Graded>(MathError::not_implemented);
    }
    Graded y{Poly{}};
    for (std::size_t n = 1; n < a.size(); ++n) {
        y.push_back(Poly{});
        // n a_n = the sum of (n - k) y_(n-k) a_k.
        const Poly known = convolution(a, y, n, 1, [&](auto k) { return whole(as_int(n) - static_cast<std::int64_t>(k)); }).scale(reciprocal_of(n));
        y.back() = a.at(n).subtract(known);
        if (too_large(y.back())) {
            return make_error<Graded>(MathError::not_implemented);
        }
    }
    return y;
}

// --- Right sides ----------------------------------------------------------------------------------

auto rational_of(const Expr& e) -> std::optional<Q> {
    const auto c = get_ref<ConstantNode>(e.node().value);
    if (!c) {
        return std::nullopt;
    }
    if (const auto n = get_ref<std::int64_t>(c->get().value)) {
        return whole(n->get());
    }
    const auto f = get_ref<std::pair<std::int64_t, std::int64_t>>(c->get().value);
    const auto q = f ? Q::make(BigInt::from_i64(f->get().first), BigInt::from_i64(f->get().second)) : make_error<Q>(MathError::not_implemented);
    return q ? std::optional{*q} : std::nullopt;
}

using Values = std::map<std::string, Graded, std::less<>>;

class Evaluator {
public:
    Evaluator(const Values& values, std::size_t grades) : values_(values), grades_(grades) {}

    [[nodiscard]] auto of(const Expr& e) const -> Result<Graded> {
        return std::visit(
            [&]<class T>(const T& node) -> Result<Graded> {
                if constexpr (std::same_as<T, ConstantNode>) {
                    const auto q = rational_of(e);
                    return q ? Result<Graded>{single(Poly::constant(*q), grades_)} : make_error<Graded>(MathError::not_implemented);
                } else if constexpr (std::same_as<T, SymbolNode>) {
                    const auto found = values_.find(node.name);
                    if (found != values_.end()) {
                        return found->second;
                    }
                    return make_error<Graded>(node.name == "pi" || node.name == "e" ? MathError::not_implemented : MathError::domain_error);
                } else if constexpr (std::same_as<T, AddNode>) {
                    return try_fold(node.terms, Graded(grades_), [&](const Graded& a, const Expr& t) { return of(t).transform([&](const Graded& b) { return sum_of(a, b); }); });
                } else if constexpr (std::same_as<T, MulNode>) {
                    return try_fold(node.factors, single(Poly::constant(whole(1)), grades_), [&](const Graded& a, const Expr& t) { return of(t).and_then([&](const Graded& b) { return product_of(a, b); }); });
                } else if constexpr (std::same_as<T, PowerNode>) {
                    const auto q = rational_of(node.exponent);
                    if (node.base == Expr::symbol("e") && !values_.contains("e")) {
                        return function("exp", node.exponent);
                    }
                    return q ? of(node.base).and_then([&](const Graded& a) { return power(a, *q); }) : make_error<Graded>(MathError::not_implemented);
                } else {
                    return node.args.size() == 1 ? function(node.name, node.args.front()) : make_error<Graded>(MathError::not_implemented);
                }
            },
            e.node().value);
    }

private:
    [[nodiscard]] auto power(const Graded& a, const Q& q) const -> Result<Graded> {
        const auto n = q.is_integer() ? q.numerator().to_i64() : std::nullopt;
        if (!n || *n < 0) {
            return fractional_power(a, q);
        }
        if (*n > kMostDegree) {
            return make_error<Graded>(MathError::not_implemented);
        }
        return try_fold(std::views::iota(std::int64_t{0}, *n), single(Poly::constant(whole(1)), grades_), [&](const Graded& so_far, std::int64_t) { return product_of(so_far, a); });
    }
    [[nodiscard]] auto function(std::string_view name, const Expr& argument) const -> Result<Graded> {
        const Q one = whole(1);
        const auto first = [](Pair p) { return std::move(p.first); };
        const auto second = [](Pair p) { return std::move(p.second); };
        return of(argument).and_then([&](const Graded& a) -> Result<Graded> {
            if (name == "exp") {
                return rotation(a, one, one, 1).transform(first);
            }
            if (name == "sin" || name == "sinh") {
                return rotation(a, Q{}, one, name == "sin" ? -1 : 1).transform(first);
            }
            if (name == "cos" || name == "cosh") {
                return rotation(a, Q{}, one, name == "cos" ? -1 : 1).transform(second);
            }
            if (name == "ln" || name == "log") {
                return logarithm(a);
            }
            return name == "sqrt" ? fractional_power(a, Q::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(Q{})) : make_error<Graded>(MathError::not_implemented);
        });
    }

    const Values& values_;
    std::size_t grades_;
};

// --- The linear operator ----------------------------------------------------------------------------

auto derivative_of(const Poly& p, std::size_t k) -> Poly {
    return std::ranges::fold_left(std::views::iota(0UZ, k), p, [](const Poly& q, std::size_t) { return q.derivative(); });
}
// L u; nothing when it has a pole at 0.
auto left_side(const DecomposedEquation& e, const Poly& u) -> std::optional<Poly> {
    const Poly below = derivative_of(u, e.order - 1);
    const Poly top = below.derivative();
    if (e.singular.is_zero()) {
        return top;
    }
    if (!below.coefficient(0).is_zero()) {
        return std::nullopt;
    }
    const auto over_x = Poly::from_coeffs(below.coefficients() | std::views::drop(1) | std::ranges::to<std::vector<Q>>());
    return top.add(over_x.scale(e.singular));
}
auto condition_value(const PointCondition& c, const Poly& u) -> Result<Q> {
    return try_fold(c.terms, Q{}, [&](const Q& sum, const PointTerm& t) {
        return derivative_of(u, t.derivative).evaluate(t.point).transform([&](const Q& v) { return sum.add(v.multiply(t.coefficient)); });
    });
}

// Solves L u = f with the conditions, or with their homogeneous form.
class Inverse {
public:
    explicit Inverse(const DecomposedEquation& e) : e_(e), kernel_(e.order - (e.singular.is_zero() ? 0 : 1)) {}

    [[nodiscard]] auto apply(const Poly& f, bool homogeneous) const -> Result<Poly> {
        // L x^(j + k) = (j + k) .. (j + 2) (j + 1 + singular) x^j.
        std::vector<Q> coefficients(e_.order, Q{});
        for (const auto& [j, c] : std::views::enumerate(f.coefficients())) {
            Q scale = whole(static_cast<std::int64_t>(j) + 1).add(e_.singular);
            for (std::int64_t i = 2; i <= as_int(e_.order); ++i) {
                scale = scale.multiply(whole(static_cast<std::int64_t>(j) + i));
            }
            coefficients.push_back(c.divide(scale).value_or(Q{}));
        }
        const Poly particular = Poly::from_coeffs(std::move(coefficients));
        if (kernel_ == 0) {
            return particular;
        }
        // u = particular + the sum of a_i x^i with the conditions as equations for the a_i.
        const auto rows = try_transform(e_.conditions, [&](const PointCondition& c) {
            return try_transform(std::views::iota(0UZ, kernel_), [&](std::size_t i) { return condition_value(c, Poly::monomial(whole(1), i)); });
        });
        const auto right = try_transform(e_.conditions, [&](const PointCondition& c) {
            return condition_value(c, particular).transform([&](const Q& v) { return std::vector{(homogeneous ? Q{} : c.value).subtract(v)}; });
        });
        return zip_results(rows.and_then([](const auto& r) { return BigMatrix::from_rows(r); }), right.and_then([](const auto& r) { return BigMatrix::from_rows(r); }))
            .and_then([](const auto& parts) { return std::get<0>(parts).solve(std::get<1>(parts)); })
            .transform_error([](MathError why) { return why == MathError::division_by_zero ? MathError::domain_error : why; })
            .transform([&](const BigMatrix& a) {
                const auto added = std::views::iota(0UZ, kernel_) | std::views::transform([&](std::size_t i) { return a.at(i, 0); }) | std::ranges::to<std::vector<Q>>();
                return particular.add(Poly::from_coeffs(added));
            });
    }

private:
    const DecomposedEquation& e_;
    std::size_t kernel_;
};

// --- The problem ------------------------------------------------------------------------------------

auto is_proper(const DecompositionProblem& p) -> bool {
    const auto good_name = [](const std::string& s) { return !s.empty() && s != "pi" && s != "e"; };
    std::set<std::string> names{p.variable};
    std::size_t count = 1;
    for (const DecomposedEquation& e : p.equations) {
        const std::size_t kernel = e.order - (e.singular.is_zero() || e.order == 0 ? 0 : 1);
        const auto good_condition = [&](const PointCondition& c) { return !c.terms.empty() && std::ranges::all_of(c.terms, [&](const PointTerm& t) { return t.derivative < e.order; }); };
        if (e.order < 1 || e.order > 8 || e.singular.sign() < 0 || e.names.empty() || e.names.size() > e.order || e.conditions.size() != kernel || !std::ranges::all_of(e.names, good_name) ||
            !std::ranges::all_of(e.conditions, good_condition)) {
            return false;
        }
        names.insert_range(e.names);
        count += e.names.size();
    }
    return good_name(p.variable) && !p.equations.empty() && p.equations.size() <= 8 && names.size() == count;
}

// rhs = source + rest, the source free of every unknown.
struct SplitSide {
    Expr source;
    Expr rest;
};
auto split_side(const DecompositionProblem& p, const Expr& rhs) -> SplitSide {
    const auto is_source = [&](const Expr& t) {
        return std::ranges::all_of(p.equations, [&](const DecomposedEquation& e) { return std::ranges::all_of(e.names, [&](const std::string& n) { return free_of(t, Expr::symbol(n)); }); });
    };
    const Expr open = expand(rhs).value_or(rhs);
    const auto sum = get_ref<AddNode>(open.node().value);
    const std::vector<Expr> terms = sum ? sum->get().terms : std::vector{open};
    std::vector<Expr> source{Expr::integer(0)};
    std::vector<Expr> rest{Expr::integer(0)};
    for (const Expr& t : terms) {
        (is_source(t) ? source : rest).push_back(t);
    }
    return {Expr::sum(source), Expr::sum(rest)};
}

class Iteration {
public:
    Iteration(const DecompositionProblem& p, const DecompositionOptions& o) : p_(p), o_(o) {
        for (const DecomposedEquation& e : p_.equations) {
            sides_.push_back(split_side(p_, e.rhs));
            inverses_.emplace_back(e);
        }
    }

    [[nodiscard]] auto run() -> Result<DecompositionSolution> {
        const bool adomian = o_.method == DecompositionMethod::adomian;
        const Q hbar = o_.method == DecompositionMethod::homotopy_analysis ? o_.hbar : whole(-1);
        const auto sources = try_transform(sides_, [&](const SplitSide& s) { return Evaluator(values(1), 1).of(s.source).transform([](const Graded& g) { return g.front(); }); });
        return sources.and_then([&](const std::vector<Poly>& g) { return try_transform(indices(), [&](std::size_t i) { return first(i, adomian ? g.at(i) : Poly{}, !adomian); }); }).and_then([&](const auto& start) -> Result<DecompositionSolution> {
            components_.push_back(start);
            return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, o_.terms)), [&](std::size_t n) -> Result<void> {
                const Values now = values(n);
                return try_transform(indices(), [&](std::size_t i) {
                    return Evaluator(now, n).of(sides_.at(i).rest).and_then([&](const Graded& a) {
                        return adomian ? inverses_.at(i).apply(a.back(), true) : deformed(i, n, a.back(), sources->at(i), hbar);
                    });
                }).and_then([&](const auto& next) -> Result<void> {
                    if (std::ranges::any_of(next, too_large)) {
                        return make_error<void>(MathError::not_implemented);
                    }
                    components_.push_back(next);
                    return {};
                });
            }).and_then([&]() -> Result<DecompositionSolution> {
                DecompositionSolution out{components_, std::vector<Poly>(p_.equations.size())};
                for (const auto& component : components_) {
                    for (auto&& [sum, u] : std::views::zip(out.sums, component)) {
                        sum = sum.add(u);
                    }
                }
                return std::move(out);
            });
        });
    }

private:
    [[nodiscard]] auto indices() const -> std::ranges::iota_view<std::size_t, std::size_t> { return std::views::iota(0UZ, p_.equations.size()); }

    [[nodiscard]] auto first(std::size_t i, const Poly& source, bool guessed) const -> Result<Poly> {
        const DecomposedEquation& e = p_.equations.at(i);
        if (!guessed || !e.guess) {
            return inverses_.at(i).apply(source, false);
        }
        return try_transform(e.conditions, [&](const PointCondition& c) { return condition_value(c, *e.guess).transform([&](const Q& v) { return v == c.value; }); }).and_then([&](const std::vector<bool>& met) {
            const bool good = std::ranges::all_of(met, std::identity{}) && left_side(e, *e.guess) && !too_large(*e.guess);
            return good ? Result<Poly>{*e.guess} : make_error<Poly>(MathError::domain_error);
        });
    }
    // The deformation of order n.
    [[nodiscard]] auto deformed(std::size_t i, std::size_t n, const Poly& a, const Poly& source, const Q& hbar) const -> Result<Poly> {
        const Poly& before = components_.back().at(i);
        // Every component has a left side: the guess was tested, and what Inverse gives has one.
        const Poly left = left_side(p_.equations.at(i), before).value_or(Poly{});
        const Poly residual = left.subtract(a).subtract(n == 1 ? source : Poly{});
        return inverses_.at(i).apply(residual.scale(hbar), true).transform([&](const Poly& u) { return n == 1 ? u : u.add(before); });
    }
    // The variable and the unknowns with their derivatives, to the first `grades` powers of p.
    [[nodiscard]] auto values(std::size_t grades) const -> Values {
        Values out{{p_.variable, single(Poly::monomial(whole(1), 1), grades)}};
        for (const auto& [i, e] : std::views::zip(indices(), p_.equations)) {
            for (const auto& [k, name] : std::views::zip(std::views::iota(0UZ), e.names)) {
                Graded u(grades);
                for (auto&& [target, component] : std::views::zip(u, components_)) {
                    target = derivative_of(component.at(i), k);
                }
                out.emplace(name, std::move(u));
            }
        }
        return out;
    }

    const DecompositionProblem& p_;
    const DecompositionOptions& o_;
    std::vector<SplitSide> sides_;
    std::vector<Inverse> inverses_;
    std::vector<std::vector<Poly>> components_;
};

auto ratio(std::int64_t n, std::int64_t d) -> Q { return Q::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(Q{}); }

}  // namespace

auto solve_by_decomposition(const DecompositionProblem& problem, const DecompositionOptions& options) -> Result<DecompositionSolution> {
    if (!is_proper(problem) || options.terms == 0 || options.terms > kMostTerms || (options.method == DecompositionMethod::homotopy_analysis && options.hbar.is_zero())) {
        return make_error<DecompositionSolution>(MathError::domain_error);
    }
    if (std::ranges::any_of(problem.equations, [](const DecomposedEquation& e) { return e.rhs.size() > kMostNodes; })) {
        return make_error<DecompositionSolution>(MathError::not_implemented);
    }
    return Iteration(problem, options).run();
}

auto decomposition_residual(const DecompositionProblem& problem, std::span<const BigRationalPoly> sums, const BigRational& x) -> Result<std::vector<double>> {
    using Values = std::vector<double>;
    if (!is_proper(problem) || sums.size() != problem.equations.size()) {
        return make_error<Values>(MathError::domain_error);
    }
    std::unordered_map<std::string, double> at{{problem.variable, x.to_double()}};
    return try_for_each(std::views::zip(problem.equations, sums), [&](const auto& entry) -> Result<void> {
        const auto& [e, u] = entry;
        return try_for_each(std::views::zip(std::views::iota(0UZ), e.names), [&](const auto& entry) -> Result<void> {
            const auto& [k, name] = entry;
            return derivative_of(u, k).evaluate(x).transform([&](const auto& v) { at.emplace(name, v.to_double()); });
        });
    }).and_then([&]() -> Result<std::vector<double>> {
        return try_transform(std::views::zip(problem.equations, sums), [&](const auto& item) -> Result<double> {
            const auto& [e, u] = item;
            // Away from 0 a pole there does no harm.
            const Poly below = derivative_of(u, e.order - 1);
            const auto top = below.derivative().evaluate(x);
            const auto weight = e.singular.is_zero() ? Result<Q>{Q{}} : x.is_zero() ? Result<Q>{below.coefficient(1).multiply(e.singular)} : below.evaluate(x).and_then([&](const Q& v) { return v.multiply(e.singular).divide(x); });
            if (!e.singular.is_zero() && x.is_zero() && !below.coefficient(0).is_zero()) {
                return make_error<double>(MathError::domain_error);
            }
            return zip_results(top, weight, eval_double(e.rhs, at)).transform([](const auto& parts) { return std::get<0>(parts).add(std::get<1>(parts)).to_double() - std::get<2>(parts); });
        });
    });
}

auto choose_hbar(const DecompositionProblem& problem, std::size_t terms, const BigRational& lower, const BigRational& upper) -> Result<HbarChoice> {
    if (!(lower < upper)) {
        return make_error<HbarChoice>(MathError::domain_error);
    }
    const auto measured = [&](std::int64_t hundredths) {
        const Q hbar = ratio(hundredths, 100);
        return solve_by_decomposition(problem, {.method = DecompositionMethod::homotopy_analysis, .terms = terms, .hbar = hbar}).and_then([&](const DecompositionSolution& s) {
            return try_fold(std::views::iota(1, 13), 0.0, [&](double sum, int k) {
                const Q x = lower.add(upper.subtract(lower).multiply(ratio(k, 13)));
                return decomposition_residual(problem, s.sums, x).transform([&](const std::vector<double>& r) {
                    return std::ranges::fold_left(r, sum, [](double a, double v) { return a + v * v; });
                });
            });
        }).and_then([&](double sum) {
            const double size = std::sqrt(sum / (12.0 * static_cast<double>(problem.equations.size())));
            return std::isfinite(size) ? Result<HbarChoice>{{hbar, size}} : make_error<HbarChoice>(MathError::overflow);
        });
    };
    const auto best_of = [&](const std::vector<std::int64_t>& places) {
        std::vector<HbarChoice> all;
        MathError why = MathError::not_converged;
        for (const std::int64_t place : places) {
            const auto r = measured(place);
            if (r) {
                all.push_back(*r);
            } else {
                why = r.error();
            }
        }
        return all.empty() ? make_error<HbarChoice>(why) : Result<HbarChoice>{std::ranges::min(all, {}, &HbarChoice::residual)};
    };
    const auto coarse = std::views::iota(1, 21) | std::views::transform([](int k) { return std::int64_t{-10} * k; }) | std::ranges::to<std::vector<std::int64_t>>();
    return best_of(coarse).and_then([&](const HbarChoice& c) {
        const auto centre = static_cast<std::int64_t>(std::llround(100.0 * c.hbar.to_double()));
        const auto near = std::views::iota(-9, 10) | std::views::transform([&](int k) { return centre + k; }) | std::views::filter([](std::int64_t p) { return p >= -200 && p <= -1; }) |
                          std::ranges::to<std::vector<std::int64_t>>();
        return best_of(near);
    });
}

auto adomian_expressions(const Expr& nonlinearity, std::span<const std::string> names, std::size_t count) -> Result<std::vector<Expr>> {
    using Polynomials = std::vector<Expr>;
    if (names.empty() || std::ranges::any_of(names, &std::string::empty)) {
        return make_error<Polynomials>(MathError::domain_error);
    }
    if (count == 0 || count > 10) {
        return make_error<Polynomials>(MathError::not_implemented);
    }
    const auto component = [](const std::string& name, std::size_t k) { return std::format("{}{}", name, k); };
    Expr start = nonlinearity;
    for (const std::string& name : names) {
        for (std::size_t k = 0; k < count; ++k) {
            if (!free_of(nonlinearity, Expr::symbol(component(name, k)))) {
                return make_error<Polynomials>(MathError::domain_error);
            }
        }
        start = substitute(start, Expr::symbol(name), Expr::symbol(component(name, 0)));
    }
    // n A_n = D A_(n-1), where the derivation D takes u_k to (k + 1) u_(k+1).
    return simplify(start).and_then([&](const Expr& first) {
        return try_fold(std::views::iota(1UZ, count), Polynomials{first}, [&](Polynomials all, std::size_t n) {
            const auto derived = try_transform(names, [&](const std::string& name) {
                return try_transform(std::views::iota(0UZ, n), [&](std::size_t k) {
                           return differentiate(all.back(), component(name, k)).transform([&](const Expr& d) { return d * Expr::integer(as_int(k) + 1) * Expr::symbol(component(name, k + 1)); });
                       })
                    .transform([](const std::vector<Expr>& parts) { return Expr::sum(parts); });
            });
            return derived.and_then([&](const std::vector<Expr>& parts) { return expand(Expr::sum(parts) / Expr::integer(as_int(n))); }).transform([&](const Expr& next) {
                all.push_back(next);
                return all;
            });
        });
    });
}

}  // namespace nimblecas
