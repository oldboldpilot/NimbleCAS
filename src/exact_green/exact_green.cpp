// NimbleCAS exact Green functions: operators, conditions, kernels and their proofs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.exact_green;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.matrix;
import nimblecas.matrix_functions;
import nimblecas.matrix_functions.symbolic;
import nimblecas.operator_method;
import nimblecas.pde_separation;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.expr_operators.exact;
import nimblecas.tensor_algebra.zero;

namespace nimblecas::green {
namespace {

auto whole(std::int64_t v) -> Expr { return Expr::integer(v); }
auto symbol(const std::string& name) -> Expr { return Expr::symbol(name); }
auto indices(std::size_t n) { return std::views::iota(std::size_t{0}, n); }
auto total(Exprs terms) -> Expr {
    terms.push_back(whole(0));
    return Expr::sum(std::move(terms));
}
// The sum of products of two lists.
auto dot(const Exprs& a, const Exprs& b) -> Expr {
    return total(std::views::zip_transform([](const Expr& x, const Expr& y) { return x * y; }, a, b) | std::ranges::to<Exprs>());
}
auto require_proof(const Exprs& zeros) -> Result<void> {
    return proved_zero(zeros).and_then([](Proof p) { return require(p == Proof::yes, MathError::not_implemented); });
}
auto known_zero(const Expr& e) -> Result<bool> { return proved_zero({e}).transform([](Proof p) { return p == Proof::yes; }); }

auto check(const LinearOperator& op) -> Result<void> {
    const std::size_t n = op.coefficients.size();
    return require(n >= 2 && n <= kMostOrder + 1 && !op.variable.empty()).and_then([&] { return known_zero(op.coefficients.back()); }).and_then([](bool zero) { return require(!zero); });
}
auto check(const BoundaryProblem& p, const std::string& source) -> Result<void> {
    const std::size_t n = p.op.coefficients.size() - 1;
    return check(p.op).and_then([&] {
        const bool forms = std::ranges::all_of(p.conditions, [&](const BoundaryForm& f) { return f.weights.size() == p.points.size() && std::ranges::all_of(f.weights, [&](const Exprs& w) { return w.size() <= n; }); });
        const auto fresh = [&](const Expr& e) { return free_of(e, symbol(source)); };
        return require(!p.points.empty() && p.points.size() <= 10 && p.conditions.size() == n && forms && !source.empty() && source != p.op.variable && std::ranges::all_of(p.op.coefficients, fresh) && std::ranges::all_of(p.points, fresh) &&
                       std::ranges::all_of(p.points, [&](const Expr& point) { return free_of(point, symbol(p.op.variable)); }));
    });
}

auto wronski(const std::vector<Exprs>& of_functions) -> ExprMatrix {
    ExprMatrix m(of_functions.size());
    for (const Exprs& d : of_functions) {
        for (const auto& [row, value] : std::views::zip(m, d)) {
            row.push_back(value);
        }
    }
    return m;
}
auto derivative_table(const Exprs& functions, const std::string& variable, std::size_t count) -> Result<std::vector<Exprs>> {
    return try_transform(functions, [&](const Expr& u) { return derivatives(u, variable, count); });
}

// The square root of a number that is not negative for real parameters, and the sign that was taken out.
struct SignedRoot {
    std::int64_t sign = 1;
    Expr root = Expr::integer(1);
};
auto signed_root(const Expr& e) -> SignedRoot {
    const Expr half = Expr::power(whole(2), whole(-1));
    return std::visit([&]<class N>(const N& n) -> SignedRoot {
        if constexpr (std::is_same_v<N, ConstantNode>) {
            const auto root = [&](std::int64_t v) {
                const auto r = static_cast<std::int64_t>(std::llround(std::sqrt(static_cast<double>(v))));
                return r * r == v ? whole(r) : Expr::power(whole(v), half);
            };
            return std::visit([&]<class V>(const V& v) -> SignedRoot {
                if constexpr (std::is_same_v<V, std::int64_t>) {
                    return {.sign = v < 0 ? -1 : 1, .root = root(v < 0 ? -v : v)};
                } else if constexpr (std::is_same_v<V, double>) {
                    return {.sign = v < 0 ? -1 : 1, .root = Expr::real(std::sqrt(std::abs(v)))};
                } else {
                    return {.sign = v.first < 0 ? -1 : 1, .root = root(v.first < 0 ? -v.first : v.first) / root(v.second)};
                }
            }, n.value);
        } else if constexpr (std::is_same_v<N, MulNode>) {
            return std::ranges::fold_left(n.factors, SignedRoot{}, [](const SignedRoot& all, const Expr& f) {
                const SignedRoot r = signed_root(f);
                return SignedRoot{.sign = all.sign * r.sign, .root = all.root * r.root};
            });
        } else if constexpr (std::is_same_v<N, PowerNode>) {
            return {.root = Expr::power(n.base, half * n.exponent)};
        } else {
            return {.root = Expr::power(e, half)};
        }
    }, e.node().value);
}

auto rational_of(const Expr& e) -> std::optional<BigRational> {
    return get_ref<ConstantNode>(e.node().value).transform([](const auto& c) {
        return std::visit([]<class V>(const V& v) -> std::optional<BigRational> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return BigRational::from_int(v);
            } else if constexpr (std::is_same_v<V, double>) {
                return std::nullopt;
            } else {
                return BigRational::make(BigInt::from_i64(v.first), BigInt::from_i64(v.second)).value_or(BigRational{});
            }
        }, c.get().value);
    }).value_or(std::nullopt);
}
// All of them, or nothing.
auto rationals_of(const Exprs& all) -> std::optional<std::vector<BigRational>> {
    std::vector<BigRational> out;
    for (const Expr& e : all) {
        if (const auto q = rational_of(e)) {
            out.push_back(*q);
        }
    }
    return out.size() == all.size() ? std::optional{out} : std::nullopt;
}

// Two solutions of u'' + slope u' + value u = 0.
auto second_order(const Expr& slope, const Expr& value, const std::string& name) -> Result<Exprs> {
    const Expr x = symbol(name);
    const auto constant = [&](const Expr& e) { return free_of(e, x); };
    if (constant(slope) && constant(value)) {
        // exp(-b x / 2) takes out the first derivative.
        return neat(value - slope * slope / whole(4)).transform([&](const Expr& rest) {
            const Expr factor = exp_of(-(slope * x) / whole(2));
            const auto [sign, root] = signed_root(rest);
            if (vanishes(rest)) {
                return Exprs{factor, x * factor};
            }
            return sign > 0 ? Exprs{factor * Expr::apply("cos", {root * x}), factor * Expr::apply("sin", {root * x})} : Exprs{factor * exp_of(-(root * x)), factor * exp_of(root * x)};
        });
    }
    if (vanishes(slope)) {  // u'' = a^3 x u
        return neat(-value / x).and_then([&](const Expr& cube) {
            const auto a = rational_of(cube).value_or(BigRational{});
            const double root = std::cbrt(a.to_double());
            const Expr scale = whole(std::llround(root));
            return require(constant(cube) && a == BigRational::from_int(std::llround(root)).pow(3).value_or(BigRational{}) && std::llround(root) != 0, MathError::not_implemented).transform([&] {
                return Exprs{Expr::apply("airyAi", {scale * x}), Expr::apply("airyBi", {scale * x})};
            });
        });
    }
    if (vanishes(slope * x - whole(1))) {  // u'' + u' / x + (k^2 - m^2 / x^2) u = 0
        return zip_results(neat(-value * x * x).transform([&](const Expr& all) { return at_point(all, name, whole(0)); }), neat(value)).and_then(unpacked([&](const Expr& order, const Expr& v) {
            return zip_results(neat(order), neat(v + order / (x * x)));
        })).and_then(unpacked([&](const Expr& order, const Expr& number) {
            const auto [sign, k] = signed_root(number);
            const auto [positive, m] = signed_root(order);
            return require(constant(number) && positive > 0 && !vanishes(number), MathError::not_implemented).transform([&] {
                const Expr nu = vanishes(order) ? whole(0) : m;
                return Exprs{Expr::apply(sign > 0 ? "besselJ" : "besselI", {nu, k * x}), Expr::apply(sign > 0 ? "besselY" : "besselK", {nu, k * x})};
            });
        }));
    }
    if (vanishes(value)) {
        return antiderivative(slope, name).and_then([](const Expr& p) { return elementary_form(exp_of(-p)); }).and_then([&](const Expr& e) { return antiderivative(e, name); }).transform([](const Expr& u) { return Exprs{whole(1), u}; });
    }
    return std::unexpected(MathError::not_implemented);
}

auto found_solutions(const LinearOperator& op) -> Result<Exprs> {
    const Expr x = symbol(op.variable);
    const Expr& leading = op.coefficients.back();
    if (const auto q = rationals_of(op.coefficients)) {
        return complementary_basis(BigRationalPoly::from_coeffs(*q), op.variable);
    }
    // c_k = q_k x^k.
    return try_transform(std::views::enumerate(op.coefficients), [&](const auto& entry) {
               const auto& [k, c] = entry;
               return neat(c * Expr::power(x, whole(-static_cast<std::int64_t>(k))));
           })
        .and_then([&](const Exprs& scaled) -> Result<Exprs> {
            const auto q = rationals_of(scaled);
            return require(q.has_value(), MathError::not_implemented).and_then([&] { return solve_cauchy_euler(*q, whole(0), op.variable); }).transform([](const LinearOdeSolution& s) { return s.basis; });
        })
        .or_else([&](MathError) {
            return try_transform(op.coefficients | std::views::take(op.coefficients.size() - 1), [&](const Expr& c) { return neat(c / leading); }).and_then([&](const Exprs& c) -> Result<Exprs> {
                if (c.size() == 1) {
                    return antiderivative(c.front(), op.variable).and_then([](const Expr& p) { return elementary_form(exp_of(-p)); }).transform([](const Expr& u) { return Exprs{u}; });
                }
                return require(c.size() == 2, MathError::not_implemented).and_then([&] { return second_order(c.back(), c.front(), op.variable); });
            });
        });
}

// The weights w_i(s) with sum of u_i(x) w_i(s) = the causal kernel for x > s.
auto causal_weights(const LinearOperator& op, const FundamentalSet& set, const std::vector<Exprs>& table, const std::string& source) -> Result<Exprs> {
    Exprs jump(set.functions.size(), whole(0));
    jump.back() = whole(1) / op.coefficients.back();
    return cramer(wronski(table), set.wronskian, jump).transform([&](const Exprs& w) { return w | std::views::transform([&](const Expr& e) { return at_point(e, op.variable, symbol(source)); }) | std::ranges::to<Exprs>(); });
}

// A form on a function given by its derivatives, over the points from `first` on.
auto form_value(const BoundaryProblem& p, const BoundaryForm& form, const Exprs& of_function, std::size_t first = 0) -> Expr {
    Exprs terms;
    for (const auto& [point, weights] : std::views::zip(p.points, form.weights) | std::views::drop(first)) {
        for (const auto& [w, d] : std::views::zip(weights, of_function)) {
            terms.push_back(w * at_point(d, p.op.variable, point));
        }
    }
    return total(std::move(terms));
}
auto form_matrix(const BoundaryProblem& p, const std::vector<Exprs>& table, std::size_t first) -> ExprMatrix {
    return p.conditions | std::views::transform([&](const BoundaryForm& f) { return table | std::views::transform([&](const Exprs& d) { return form_value(p, f, d, first); }) | std::ranges::to<Exprs>(); }) |
           std::ranges::to<ExprMatrix>();
}
auto times(const ExprMatrix& m, const Exprs& v) -> Exprs {
    return m | std::views::transform([&](const Exprs& row) { return dot(row, v); }) | std::ranges::to<Exprs>();
}
auto negated(const Exprs& v) -> Exprs { return v | std::views::transform([](const Expr& e) { return -e; }) | std::ranges::to<Exprs>(); }

struct Setting {
    FundamentalSet set;
    std::vector<Exprs> table;  // derivatives of the solutions
    Exprs weights;
};
auto setting_of(const BoundaryProblem& p, const std::optional<FundamentalSet>& solutions, const std::string& source) -> Result<Setting> {
    return check(p, source).and_then([&] { return solutions ? Result<FundamentalSet>{*solutions} : homogeneous_solutions(p.op); }).and_then([&](const FundamentalSet& set) {
        const std::size_t n = p.op.coefficients.size() - 1;
        return require(set.functions.size() == n).and_then([&] { return derivative_table(set.functions, p.op.variable, n); }).and_then([&](const std::vector<Exprs>& table) {
            return causal_weights(p.op, set, table, source).transform([&](const Exprs& w) { return Setting{.set = set, .table = table, .weights = w}; });
        });
    });
}

// The integral of the product over the interval.
auto inner(const Expr& f, const Expr& g, const std::string& variable, const Expr& a, const Expr& b) -> Result<Expr> {
    return antiderivative(f * g, variable).and_then([&](const Expr& F) { return neat(at_point(F, variable, b) - at_point(F, variable, a)); });
}
auto orthogonal(const Exprs& functions, const std::string& variable, const Expr& a, const Expr& b) -> Result<Exprs> {
    return try_fold(functions, Exprs{}, [&](Exprs done, const Expr& f) {
        return try_fold(done, f, [&](const Expr& rest, const Expr& e) {
                   return zip_results(inner(f, e, variable, a, b), inner(e, e, variable, a, b)).transform(unpacked([&](const Expr& part, const Expr& size) { return rest - part / size * e; }));
               })
            .and_then(neat)
            .and_then([&](const Expr& e) {
                return known_zero(e).and_then([](bool zero) { return require(!zero); }).transform([&] {
                    done.push_back(e);
                    return done;
                });
            });
    });
}

// Row operations t with t m = r in reduced form. Every pivot is proved not to be 0 for generic parameters.
struct Elimination {
    ExprMatrix r;
    ExprMatrix t;
    std::vector<std::size_t> pivots;  // the columns, by rows
};
auto eliminate(const ExprMatrix& m) -> Result<Elimination> {
    Elimination start{.r = m};
    for (const std::size_t i : indices(m.size())) {
        Exprs row(m.size(), whole(0));
        row[i] = whole(1);
        start.t.push_back(std::move(row));
    }
    const auto combined = [](const Exprs& a, const Expr& factor, const Exprs& b) {
        return try_transform(std::views::zip(a, b), [&](const auto& pair) { return neat(std::get<0>(pair) - factor * std::get<1>(pair)); });
    };
    return try_fold(indices(m.size()), std::move(start), [&](Elimination e, std::size_t column) {
        const std::size_t rank = e.pivots.size();
        const auto pivot = try_find_first(indices(m.size()) | std::views::drop(rank), [&](std::size_t row) -> Result<std::optional<std::size_t>> {
            return proved_zero({e.r[row][column]}).and_then([&](Proof p) { return require(p != Proof::undecided, MathError::not_implemented).transform([&] { return p == Proof::no ? std::optional{row} : std::nullopt; }); });
        });
        return pivot.and_then([&](const std::optional<std::size_t>& found) -> Result<Elimination> {
            if (!found) {
                return e;
            }
            std::swap(e.r[rank], e.r[*found]);
            std::swap(e.t[rank], e.t[*found]);
            const Expr scale = whole(1) - whole(1) / e.r[rank][column];
            return zip_results(combined(e.r[rank], scale, e.r[rank]), combined(e.t[rank], scale, e.t[rank]))
                .and_then(unpacked([&](Exprs r, Exprs t) {
                    e.r[rank] = std::move(r);
                    e.t[rank] = std::move(t);
                    return try_for_each(indices(m.size()), [&](std::size_t row) -> Result<void> {
                        const Expr factor = e.r[row][column];
                        if (row == rank) {
                            return {};
                        }
                        return zip_results(combined(e.r[row], factor, e.r[rank]), combined(e.t[row], factor, e.t[rank])).transform(unpacked([&](Exprs a, Exprs b) {
                            e.r[row] = std::move(a);
                            e.t[row] = std::move(b);
                        }));
                    });
                }))
                .transform([&] {
                    e.pivots.push_back(column);
                    return e;
                });
        });
    });
}
// The coefficients of the functions that all conditions send to 0.
auto null_vectors(const Elimination& e) -> std::vector<Exprs> {
    std::vector<Exprs> out;
    for (const std::size_t free : indices(e.r.size())) {
        if (!std::ranges::contains(e.pivots, free)) {
            Exprs v(e.r.size(), whole(0));
            v[free] = whole(1);
            for (const auto& [row, column] : std::views::zip(e.r, e.pivots)) {
                v[column] = -row[free];
            }
            out.push_back(std::move(v));
        }
    }
    return out;
}

// The place in `points` of the first point above the sources of a piece.
auto first_above(const OdeGreen& g, std::size_t piece) -> std::size_t { return g.problem.points.size() == 1 ? piece : piece + 1; }

auto evaluated(const Expr& e, const Bindings& at) -> Result<double> { return eval_double(e, at); }

}  // namespace

// ---- Operators ------------------------------------------------------------------------------------------------------------

auto apply_linear(const LinearOperator& op, const Expr& u) -> Result<Expr> {
    return check(op).and_then([&] { return derivatives(u, op.variable, op.coefficients.size()); }).transform([&](const Exprs& d) { return dot(op.coefficients, d); }).and_then(neat);
}
auto adjoint_linear(const LinearOperator& op) -> Result<LinearOperator> {
    const std::size_t n = op.coefficients.size();
    return check(op).and_then([&] { return try_transform(op.coefficients, [&](const Expr& c) { return derivatives(c, op.variable, n); }); }).and_then([&](const std::vector<Exprs>& d) {
        return try_transform(indices(n), [&](std::size_t m) {
            Exprs terms;
            std::int64_t choose = 1;  // k over m
            for (std::size_t k = m; k < n; ++k) {
                const Exprs& of_c = d[k];
                const std::size_t order = k - m;
                terms.push_back(whole(k % 2 == 0 ? choose : -choose) * of_c[order]);
                choose = choose * static_cast<std::int64_t>(k + 1) / static_cast<std::int64_t>(order + 1);
            }
            return neat(total(std::move(terms)));
        });
    }).transform([&](Exprs c) { return LinearOperator{.coefficients = std::move(c), .variable = op.variable}; });
}
auto is_formally_self_adjoint(const LinearOperator& op) -> Result<Proof> {
    return adjoint_linear(op).and_then([&](const LinearOperator& a) {
        return proved_zero(std::views::zip_transform([](const Expr& x, const Expr& y) { return x - y; }, op.coefficients, a.coefficients) | std::ranges::to<Exprs>());
    });
}
auto sturm_liouville_form(const LinearOperator& op) -> Result<SturmLiouville> {
    return check(op).and_then([&] { return require(op.coefficients.size() == 3); }).and_then([&] {
        const Expr& leading = op.coefficients.back();
        const Expr& slope = *std::next(op.coefficients.begin());
        return neat(slope / leading).and_then([&](const Expr& r) { return antiderivative(r, op.variable); }).and_then([](const Expr& a) { return elementary_form(exp_of(a)); }).and_then([&](const Expr& p) {
            return zip_results(neat(-p / leading), neat(-(op.coefficients.front() * p) / leading)).transform(unpacked([&](const Expr& w, const Expr& q) { return SturmLiouville{.p = p, .q = q, .w = w, .variable = op.variable}; }));
        });
    });
}

auto fundamental_set(const LinearOperator& op, std::vector<Expr> functions) -> Result<FundamentalSet> {
    return check(op)
        .and_then([&] { return require(functions.size() + 1 == op.coefficients.size()); })
        .and_then([&] { return try_transform(functions, [&](const Expr& u) { return apply_linear(op, u); }); })
        .and_then([](const Exprs& residuals) { return proved_zero(residuals); })
        .and_then([](Proof p) { return require(p == Proof::yes, p == Proof::no ? MathError::domain_error : MathError::not_implemented); })
        .and_then([&] { return derivative_table(functions, op.variable, functions.size()); })
        .and_then([](const std::vector<Exprs>& table) { return neat(determinant_of(wronski(table))); })
        .and_then([&](const Expr& w) { return known_zero(w).and_then([&](bool zero) { return require(!zero); }).transform([&] { return FundamentalSet{.functions = std::move(functions), .wronskian = w}; }); });
}
auto homogeneous_solutions(const LinearOperator& op) -> Result<FundamentalSet> {
    return check(op).and_then([&] { return found_solutions(op); }).and_then([&](Exprs u) { return fundamental_set(op, std::move(u)); });
}

// ---- Conditions --------------------------------------------------------------------------------------------------------------

auto initial_problem(LinearOperator op, Expr point) -> BoundaryProblem {
    BoundaryProblem p{.op = std::move(op), .points = {std::move(point)}, .conditions = {}};
    for (std::size_t k = 0; k + 1 < p.op.coefficients.size(); ++k) {
        Exprs w(k, whole(0));
        w.push_back(whole(1));
        p.conditions.push_back({.weights = {std::move(w)}});
    }
    return p;
}
auto periodic_problem(LinearOperator op, Expr a, Expr b) -> BoundaryProblem {
    BoundaryProblem p = initial_problem(std::move(op), std::move(a));
    p.points.push_back(std::move(b));
    for (BoundaryForm& f : p.conditions) {
        f.weights.push_back(negated(f.weights.front()));
    }
    return p;
}
auto separated_problem(LinearOperator op, Expr a, Expr b, std::array<Expr, 2> left, std::array<Expr, 2> right) -> BoundaryProblem {
    return {.op = std::move(op), .points = {std::move(a), std::move(b)}, .conditions = {{.weights = {Exprs(std::from_range, left), {}}}, {.weights = {{}, Exprs(std::from_range, right)}}}};
}

// ---- Green functions ---------------------------------------------------------------------------------------------------------------

auto ode_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions, std::string source) -> Result<OdeGreen> {
    return setting_of(problem, solutions, source).and_then([&](const Setting& at) {
        const ExprMatrix m = form_matrix(problem, at.table, 0);
        const Expr causal = dot(at.set.functions, at.weights);
        return neat(determinant_of(m)).and_then([&](const Expr& d) { return known_zero(d).and_then([](bool zero) { return require(!zero); }).transform([&] { return d; }); }).and_then([&](const Expr& d) {
            OdeGreen g{.problem = problem, .source = source, .pieces = {}, .responses = {}, .determinant = d, .null_functions = {}, .adjoint_null_functions = {}};
            const std::size_t points = problem.points.size();
            const auto piece = [&](std::size_t above) {
                const auto found = above == 0 ? Result<Exprs>{negated(at.weights)} : above == points ? Result<Exprs>{Exprs(m.size(), whole(0))} : cramer(m, d, negated(times(form_matrix(problem, at.table, above), at.weights)));
                return found.and_then([&](const Exprs& c) { return zip_results(presented(dot(at.set.functions, c)), presented(dot(at.set.functions, c) + causal)); }).transform(unpacked([&](Expr below, Expr over) {
                    GreenPiece p{.from = std::nullopt, .to = std::nullopt, .below = std::move(below), .above = std::move(over)};
                    if (above > 0) {
                        p.from = *std::next(problem.points.begin(), static_cast<std::ptrdiff_t>(above - 1));
                    }
                    if (above < points) {
                        p.to = *std::next(problem.points.begin(), static_cast<std::ptrdiff_t>(above));
                    }
                    g.pieces.push_back(std::move(p));
                }));
            };
            const auto range = points == 1 ? std::views::iota(std::size_t{0}, std::size_t{2}) : std::views::iota(std::size_t{1}, points);
            return try_for_each(range, piece)
                .and_then([&] {
                    return try_transform(indices(m.size()), [&](std::size_t c) {
                        Exprs unit(m.size(), whole(0));
                        unit[c] = whole(1);
                        return cramer(m, d, unit).and_then([&](const Exprs& x) { return presented(dot(at.set.functions, x)); });
                    });
                })
                .and_then([&](const Exprs& r) {
                    g.responses = r;
                    return verify_ode_green(g);
                })
                .and_then([](Proof p) { return require(p == Proof::yes, MathError::not_implemented); })
                .transform([&] { return g; });
        });
    });
}

auto generalized_green(const BoundaryProblem& problem, const std::optional<FundamentalSet>& solutions, std::string source) -> Result<OdeGreen> {
    const std::string x = problem.op.variable;
    return require(problem.points.size() == 2).and_then([&] { return setting_of(problem, solutions, source); }).and_then([&](const Setting& at) {
        const Expr& a = problem.points.front();
        const Expr& b = problem.points.back();
        const Expr s = symbol(source);
        const Exprs& u = at.set.functions;
        const Expr causal = dot(u, at.weights);
        // r(s): the conditions on the causal kernel.
        const Exprs right = times(form_matrix(problem, at.table, 1), at.weights);
        const auto as_x = [&](const Expr& e) { return at_point(e, source, symbol(x)); };
        const auto as_s = [&](const Expr& e) { return at_point(e, x, s); };
        return try_transform(form_matrix(problem, at.table, 0), [](const Exprs& row) { return try_transform(row, neat); }).and_then(eliminate).and_then([&](const Elimination& e) {
            return require(e.pivots.size() < u.size())
                .and_then([&] {
                    return zip_results(orthogonal(null_vectors(e) | std::views::transform([&](const Exprs& v) { return dot(u, v); }) | std::ranges::to<Exprs>(), x, a, b),
                                       orthogonal(e.t | std::views::drop(e.pivots.size()) | std::views::transform([&](const Exprs& row) { return as_x(dot(row, right)); }) | std::ranges::to<Exprs>(), x, a, b));
                })
                .and_then(unpacked([&](const Exprs& v, const Exprs& w) {
                    // The kernel without the solutions u: causal less the sum of V_j(x) w_j(s) / |w_j|^2, V_j = the causal solution for w_j.
                    const auto part = [&](const Expr& f) {
                        return zip_results(inner(f, f, x, a, b), try_transform(at.weights, [&](const Expr& c) {
                                               return antiderivative(as_x(c) * f, x).transform([&](const Expr& F) { return F - at_point(F, x, a); });
                                           })).and_then(unpacked([&](const Expr& size, const Exprs& c) { return presented(dot(u, c) / size); }));
                    };
                    return try_transform(w, part).and_then([&](const Exprs& parts) {
                        const Exprs at_source = w | std::views::transform(as_s) | std::ranges::to<Exprs>();
                        const Expr base = -dot(parts, at_source);
                        return derivatives(base, x, u.size())
                            .and_then([&](const Exprs& d) {
                                Exprs load;
                                for (const auto& [form, r] : std::views::zip(problem.conditions, right)) {
                                    load.push_back(-(r + form_value(problem, form, d)));
                                }
                                Exprs c(u.size(), whole(0));
                                for (const auto& [row, column] : std::views::zip(e.t, e.pivots)) {
                                    c[column] = dot(row, load);
                                }
                                return presented(base + dot(u, c));
                            })
                            .and_then([&](const Expr& below) {
                                return try_transform(v, [&](const Expr& f) {
                                           return zip_results(inner(f, below, x, a, b), inner(f, causal, x, s, b), inner(f, f, x, a, b)).transform(unpacked([&](const Expr& first, const Expr& second, const Expr& size) { return (first + second) / size * f; }));
                                       })
                                    .and_then([&](Exprs along) {
                                        const Expr rest = below - total(std::move(along));
                                        return zip_results(presented(rest), presented(rest + causal));
                                    });
                            })
                            .transform(unpacked([&](Expr below, Expr above) {
                                return OdeGreen{.problem = problem, .source = source, .pieces = {{.from = a, .to = b, .below = std::move(below), .above = std::move(above)}}, .responses = {}, .determinant = whole(0), .null_functions = v, .adjoint_null_functions = w};
                            }));
                    });
                }));
        });
    }).and_then([](OdeGreen g) {
        return verify_ode_green(g).and_then([](Proof p) { return require(p == Proof::yes, MathError::not_implemented); }).transform([&] { return g; });
    });
}

auto split_green(const LinearOperator& op, const std::vector<Expr>& left, const std::vector<Expr>& right, std::string source) -> Result<SplitGreen> {
    Exprs all = left;
    all.append_range(right);
    return check(op)
        .and_then([&] { return require(source != op.variable && !source.empty() && std::ranges::all_of(op.coefficients, [&](const Expr& c) { return free_of(c, symbol(source)); })); })
        .and_then([&] { return fundamental_set(op, all); })
        .and_then([&](const FundamentalSet& set) { return derivative_table(all, op.variable, all.size()).and_then([&](const std::vector<Exprs>& table) { return causal_weights(op, set, table, source); }); })
        .and_then([&](const Exprs& w) {
            const auto border = static_cast<std::ptrdiff_t>(left.size());
            return zip_results(presented(-dot(left, w)), presented(dot(right, Exprs(std::next(w.begin(), border), w.end()))));
        })
        .transform(unpacked([&](Expr below, Expr above) { return SplitGreen{.op = op, .source = source, .below = std::move(below), .above = std::move(above)}; }))
        .and_then([](SplitGreen g) { return verify_split_green(g).and_then([](Proof p) { return require(p == Proof::yes, MathError::not_implemented); }).transform([&] { return g; }); });
}
auto causal_green(const LinearOperator& op, std::string source) -> Result<SplitGreen> {
    return homogeneous_solutions(op).and_then([&](const FundamentalSet& s) { return split_green(op, {}, s.functions, std::move(source)); });
}
auto anticausal_green(const LinearOperator& op, std::string source) -> Result<SplitGreen> {
    return homogeneous_solutions(op).and_then([&](const FundamentalSet& s) { return split_green(op, s.functions, {}, std::move(source)); });
}

// ---- Proofs -------------------------------------------------------------------------------------------------------------------

auto verify_split_green(const SplitGreen& g) -> Result<Proof> {
    const std::size_t n = g.op.coefficients.size() - 1;
    return check(g.op).and_then([&] { return zip_results(apply_linear(g.op, g.below), apply_linear(g.op, g.above), derivatives(g.above - g.below, g.op.variable, n)); }).and_then(unpacked([&](const Expr& first, const Expr& second, Exprs jump) {
        jump.back() = jump.back() - whole(1) / g.op.coefficients.back();
        Exprs zeros{first, second};
        for (const Expr& e : jump) {
            zeros.push_back(at_point(e, g.op.variable, symbol(g.source)));
        }
        return proved_zero(zeros);
    }));
}

auto verify_ode_green(const OdeGreen& g) -> Result<Proof> {
    const BoundaryProblem& p = g.problem;
    const std::string& x = p.op.variable;
    const std::size_t n = p.op.coefficients.size() - 1;
    const Expr s = symbol(g.source);
    const auto piece_zeros = [&](std::size_t index) -> Result<Exprs> {
        const GreenPiece& piece = g.pieces[index];
        // L G = -(sum of w(x) w(s) / |w|^2) on both sides.
        return try_transform(g.adjoint_null_functions, [&](const Expr& w) { return inner(w, w, x, p.points.front(), p.points.back()).transform([&](const Expr& size) { return w * at_point(w, x, s) / size; }); }).and_then([&](Exprs parts) {
            const Expr taken = total(std::move(parts));
            return zip_results(apply_linear(p.op, piece.below), apply_linear(p.op, piece.above), derivatives(piece.below, x, n), derivatives(piece.above, x, n)).and_then(unpacked([&](const Expr& first, const Expr& second, const Exprs& below, const Exprs& above) -> Result<Exprs> {
                Exprs zeros{first + taken, second + taken};
                for (const auto& [k, pair] : std::views::enumerate(std::views::zip(below, above))) {
                    const auto& [lower, upper] = pair;
                    const Expr jump = static_cast<std::size_t>(k) + 1 == n ? whole(1) / p.op.coefficients.back() : whole(0);
                    zeros.push_back(at_point(upper - lower - jump, x, s));
                }
                const std::size_t above_from = first_above(g, index);
                for (const BoundaryForm& f : p.conditions) {
                    zeros.push_back(form_value(p, f, below) - form_value(p, f, below, above_from) + form_value(p, f, above, above_from));
                }
                return try_transform(g.null_functions, [&](const Expr& v) {
                           return zip_results(inner(v, piece.below, x, p.points.front(), s), inner(v, piece.above, x, s, p.points.back())).transform(unpacked([](const Expr& a, const Expr& b) { return a + b; }));
                       })
                    .transform([&](const Exprs& orthogonal) {
                        zeros.append_range(orthogonal);
                        return zeros;
                    });
            }));
        });
    };
    // Solutions with given values of the conditions.
    const auto function_zeros = [&](const Expr& u, std::optional<std::size_t> one) {
        return zip_results(apply_linear(p.op, u), derivatives(u, x, n)).transform(unpacked([&](const Expr& residual, const Exprs& d) {
            Exprs zeros{residual};
            for (const auto& [c, f] : std::views::enumerate(p.conditions)) {
                zeros.push_back(form_value(p, f, d) - whole(one == static_cast<std::size_t>(c) ? 1 : 0));
            }
            return zeros;
        }));
    };
    return check(p, g.source)
        .and_then([&] { return require(g.pieces.size() == (p.points.size() == 1 ? 2 : p.points.size() - 1) && (g.responses.empty() || g.responses.size() == n)); })
        .and_then([&] {
            return zip_results(try_transform(indices(g.pieces.size()), piece_zeros), try_transform(indices(g.responses.size()), [&](std::size_t c) { return function_zeros(g.responses[c], c); }),
                               try_transform(g.null_functions, [&](const Expr& v) { return function_zeros(v, std::nullopt); }));
        })
        .and_then(unpacked([](const std::vector<Exprs>& a, const std::vector<Exprs>& b, const std::vector<Exprs>& c) {
            std::vector<Exprs> all = a;
            all.append_range(b);
            all.append_range(c);
            return proved_zero(all | std::views::join | std::ranges::to<Exprs>());
        }));
}

auto is_symmetric_green(const OdeGreen& g) -> Result<Proof> {
    return require(g.pieces.size() == 1).and_then([&] {
        const Expr between = symbol("between_names");
        const std::string& x = g.problem.op.variable;
        const Expr swapped = at_point(at_point(at_point(g.pieces.front().above, x, between), g.source, symbol(x)), "between_names", symbol(g.source));
        return proved_zero({g.pieces.front().below - swapped});
    });
}

auto ode_green_value(const OdeGreen& g, const Bindings& at) -> Result<double> {
    const auto x = at.find(g.problem.op.variable);
    const auto s = at.find(g.source);
    return require(x != at.end() && s != at.end())
        .and_then([&] {
            return try_find_first(g.pieces, [&](const GreenPiece& p) -> Result<std::optional<double>> {
                const auto end = [&](const std::optional<Expr>& e, double infinite) { return e ? evaluated(*e, at) : Result<double>{infinite}; };
                constexpr double kInfinity = std::numeric_limits<double>::infinity();
                return zip_results(end(p.from, -kInfinity), end(p.to, kInfinity)).and_then(unpacked([&](double from, double to) -> Result<std::optional<double>> {
                    if (s->second < from || s->second > to) {
                        return std::optional<double>{};
                    }
                    return evaluated(x->second < s->second ? p.below : p.above, at).transform([](double v) { return std::optional{v}; });
                }));
            });
        })
        .and_then([](const std::optional<double>& v) { return require(v.has_value()).transform([&] { return v.value_or(0.0); }); });
}

// ---- Solutions -------------------------------------------------------------------------------------------------------------------------------

auto solve_with_green(const OdeGreen& g, const Expr& f) -> Result<Expr> {
    const BoundaryProblem& p = g.problem;
    const std::string& x = p.op.variable;
    const Expr load = at_point(f, x, symbol(g.source));
    const auto integral = [&](const Expr& kernel, const Expr& from, const Expr& to) {
        return antiderivative(kernel * load, g.source).transform([&](const Expr& F) { return at_point(F, g.source, to) - at_point(F, g.source, from); });
    };
    const bool values = std::ranges::any_of(p.conditions, [](const BoundaryForm& c) { return !vanishes(c.value); });
    return check(p, g.source)
        .and_then([&] { return require(!g.pieces.empty() && (!values || g.responses.size() == p.conditions.size()), MathError::not_implemented); })
        .and_then([&] { return try_transform(g.adjoint_null_functions, [&](const Expr& w) { return inner(w, f, x, p.points.front(), p.points.back()); }); })
        .and_then([](const Exprs& parts) { return proved_zero(parts); })
        .and_then([&](Proof orthogonal) { return require(g.adjoint_null_functions.empty() || orthogonal == Proof::yes, orthogonal == Proof::no ? MathError::domain_error : MathError::not_implemented); })
        .and_then([&] {
            // The part below over all sources, and the causal part up to x.
            const GreenPiece& last = g.pieces.back();
            Exprs terms;
            for (const auto& [value, r] : std::views::zip(p.conditions | std::views::transform(&BoundaryForm::value), g.responses)) {
                terms.push_back(value * r);
            }
            return try_fold(g.pieces | std::views::filter([](const GreenPiece& q) { return q.from && q.to; }), total(std::move(terms)), [&](const Expr& sum, const GreenPiece& q) {
                       return integral(q.below, q.from.value_or(whole(0)), q.to.value_or(whole(0))).transform([&](const Expr& e) { return sum + e; });
                   })
                .and_then([&](const Expr& sum) {
                    return neat(last.above - last.below).and_then([&](const Expr& causal) { return integral(causal, p.points.front(), symbol(x)); }).transform([&](const Expr& e) { return sum + e; });
                });
        })
        .and_then(neat)
        .and_then([&](const Expr& u) { return verify_ode_solution(p, f, u).and_then([](Proof proof) { return require(proof == Proof::yes, MathError::not_implemented); }).transform([&] { return u; }); });
}

auto verify_ode_solution(const BoundaryProblem& problem, const Expr& f, const Expr& u) -> Result<Proof> {
    return check(problem, "source of the kernel").and_then([&] { return zip_results(apply_linear(problem.op, u), derivatives(u, problem.op.variable, problem.op.coefficients.size() - 1)); }).and_then(unpacked([&](const Expr& left, const Exprs& d) {
        Exprs zeros{left - f};
        for (const BoundaryForm& c : problem.conditions) {
            zeros.push_back(form_value(problem, c, d) - c.value);
        }
        return proved_zero(zeros);
    }));
}

// ---- Systems of first order ----------------------------------------------------------------------------------------------------------------

namespace {

auto expressions_of(const Matrix& m) -> Result<ExprMatrix> {
    return try_transform(indices(m.rows()), [&](std::size_t i) { return try_transform(indices(m.cols()), [&](std::size_t j) { return exact_expr(m.at(i, j)); }); });
}
auto column_of(const ExprMatrix& m, std::size_t j) -> Exprs {
    return m | std::views::transform([&](const Exprs& row) { return row[j]; }) | std::ranges::to<Exprs>();
}
auto product(const ExprMatrix& a, const ExprMatrix& b) -> ExprMatrix {
    return a | std::views::transform([&](const Exprs& row) { return indices(b.size()) | std::views::transform([&](std::size_t j) { return dot(row, column_of(b, j)); }) | std::ranges::to<Exprs>(); }) | std::ranges::to<ExprMatrix>();
}
auto combined(const ExprMatrix& a, std::int64_t factor, const ExprMatrix& b) -> ExprMatrix {
    return std::views::zip_transform([&](const Exprs& x, const Exprs& y) { return std::views::zip_transform([&](const Expr& p, const Expr& q) { return p + whole(factor) * q; }, x, y) | std::ranges::to<Exprs>(); }, a, b) | std::ranges::to<ExprMatrix>();
}
template <class F>
auto entrywise(const ExprMatrix& m, const F& f) -> Result<ExprMatrix> {
    return try_transform(m, [&](const Exprs& row) { return try_transform(row, f); });
}
auto at_x(const ExprMatrix& m, const Expr& point) -> ExprMatrix {
    return m | std::views::transform([&](const Exprs& row) { return row | std::views::transform([&](const Expr& e) { return at_point(e, "x", point); }) | std::ranges::to<Exprs>(); }) | std::ranges::to<ExprMatrix>();
}
auto unit_matrix(std::size_t n) -> ExprMatrix {
    ExprMatrix m(n, Exprs(n, whole(0)));
    for (const std::size_t i : indices(n)) {
        m[i][i] = whole(1);
    }
    return m;
}
auto check_system(const Matrix& a, const Matrix& first, const Matrix& last, const Expr& length) -> Result<void> {
    const auto square = [&](const Matrix& m) { return m.rows() == a.rows() && m.cols() == a.rows(); };
    return require(a.rows() >= 1 && a.rows() <= 4 && square(a) && square(first) && square(last) && free_of(length, symbol("x")) && free_of(length, symbol("s")));
}

}  // namespace

auto system_green(const Matrix& a, const Matrix& first, const Matrix& last, const Expr& length) -> Result<SystemGreen> {
    return check_system(a, first, last, length)
        .and_then([&] { return zip_results(exponential_form(a).and_then([](const ExponentialForm& f) { return form_to_expr(f, "x"); }).and_then([](const ExprMatrix& m) { return entrywise(m, neat); }), expressions_of(first), expressions_of(last)); })
        .and_then(unpacked([&](const ExprMatrix& flow, const ExprMatrix& m, const ExprMatrix& n) {
            const ExprMatrix end = product(n, at_x(flow, length));
            const ExprMatrix d = combined(m, 1, end);
            return neat(determinant_of(d)).and_then([&](const Expr& det) {
                return known_zero(det)
                    .and_then([](bool zero) { return require(!zero); })
                    // By columns: the rows of the transposed inverse.
                    .and_then([&] { return try_transform(unit_matrix(a.rows()), [&](const Exprs& unit) { return cramer(d, det, unit); }); })
                    .and_then([&](const ExprMatrix& columns) {
                        const ExprMatrix inverse = indices(a.rows()) | std::views::transform([&](std::size_t i) { return column_of(columns, i); }) | std::ranges::to<ExprMatrix>();
                        const ExprMatrix back = at_x(flow, -symbol("s"));
                        const ExprMatrix front = product(flow, inverse);
                        return zip_results(entrywise(product(product(front, end), back), [](const Expr& e) { return presented(-e); }), entrywise(product(product(front, m), back), presented), entrywise(front, presented));
                    })
                    .transform(unpacked([&](ExprMatrix below, ExprMatrix above, ExprMatrix responses) {
                        return SystemGreen{.a = a, .first = first, .last = last, .length = length, .below = std::move(below), .above = std::move(above), .responses = std::move(responses), .determinant = det};
                    }));
            });
        }))
        .and_then([](SystemGreen g) { return verify_system_green(g).and_then([](Proof p) { return require(p == Proof::yes, MathError::not_implemented); }).transform([&] { return g; }); });
}

auto verify_system_green(const SystemGreen& g) -> Result<Proof> {
    const auto slope = [](const ExprMatrix& m) { return entrywise(m, [](const Expr& e) { return differentiate(e, "x"); }); };
    const auto shape = [&](const ExprMatrix& m) { return m.size() == g.a.rows() && std::ranges::all_of(m, [&](const Exprs& row) { return row.size() == m.size(); }); };
    return check_system(g.a, g.first, g.last, g.length)
        .and_then([&] { return require(shape(g.below) && shape(g.above) && shape(g.responses)); })
        .and_then([&] { return zip_results(expressions_of(g.a), expressions_of(g.first), expressions_of(g.last), slope(g.below), slope(g.above), slope(g.responses)); })
        .and_then(unpacked([&](const ExprMatrix& a, const ExprMatrix& m, const ExprMatrix& n, const ExprMatrix& below, const ExprMatrix& above, const ExprMatrix& responses) {
            const Expr start = whole(0);
            const ExprMatrix unit = unit_matrix(a.size());
            Exprs zeros;
            for (const ExprMatrix& zero : {combined(below, -1, product(a, g.below)), combined(above, -1, product(a, g.above)), combined(responses, -1, product(a, g.responses)),
                                           at_x(combined(combined(g.above, -1, g.below), -1, unit), symbol("s")), combined(product(m, at_x(g.below, start)), 1, product(n, at_x(g.above, g.length))),
                                           combined(combined(product(m, at_x(g.responses, start)), 1, product(n, at_x(g.responses, g.length))), -1, unit)}) {
                for (const Exprs& row : zero) {
                    zeros.append_range(row);
                }
            }
            return proved_zero(zeros);
        }));
}

}  // namespace nimblecas::green
