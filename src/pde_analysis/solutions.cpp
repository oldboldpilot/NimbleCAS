// Reductions, fundamental solutions, Green's functions and named solutions of nimblecas.pde_analysis.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pde_analysis;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.diff;
import nimblecas.symint;
import nimblecas.reader;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.rational_null_space;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;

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
auto proved(const Expr& e) -> bool { return prove_zero(e) == Proof::yes; }
auto total(const DerivativeOrders& orders) -> std::size_t { return std::ranges::fold_left(orders, std::size_t{0}, std::plus{}); }
auto from_rational(const Rational& r) -> Expr { return Expr::rational(r.numerator(), r.denominator()).value_or(Expr::integer(0)); }

auto constant_of(const Expr& e) -> std::optional<Rational> {
    if (!std::holds_alternative<ConstantNode>(e.node().value)) {
        return std::nullopt;
    }
    return std::visit(
        []<typename V>(const V& v) -> std::optional<Rational> {
            if constexpr (std::is_same_v<V, std::int64_t>) {
                return Rational::from_int(v);
            } else if constexpr (std::is_same_v<V, double>) {
                return std::nullopt;
            } else {
                const auto r = Rational::make(v.first, v.second);
                return r ? std::optional{*r} : std::nullopt;
            }
        },
        std::get<ConstantNode>(e.node().value).value);
}

// Replaces the derivatives of the unknown, and then other symbols, in F.
auto reduced_text(const Pde& pde, const std::function<Expr(const DerivativeOrders&)>& value, std::vector<std::pair<std::string, Expr>> also)
    -> Result<Expr> {
    return try_for_each(derivatives_in(pde, pde.equation), [&](const DerivativeOrders& orders) -> Result<void> {
        return derivative_symbol(pde, orders).transform([&](const auto& name) { also.emplace_back(name.to_string(), value(orders)); });
    }).and_then([&]() -> Result<Expr> { return simplify(substitute_symbols(pde.equation, also)); });
}
auto ordinary(const Expr& equation) -> Result<Pde> { return make_pde(equation, {"z"}, "f"); }
auto function_derivative(std::size_t k) -> Expr { return Expr::symbol(k == 0 ? "f" : "f_" + std::string(k, 'z')); }

}  // namespace

// --- Evolution and waves -------------------------------------------------------------

auto evolution_operator(const Pde& pde) -> Result<std::vector<Rational>> {
    if (pde.variables.size() != 2) {
        return domain<std::vector<Rational>>();
    }
    const auto present = derivatives_in(pde, pde.equation);
    std::vector<Rational> coefficients;
    std::optional<Rational> time;
    std::vector<Expr> rest{pde.equation};
    const auto add_term = [&](const DerivativeOrders& orders, const Expr& name, const Expr& slope) -> Result<void> {
        const auto c = constant_of(slope);
        const std::size_t in_time = orders.back();
        if (!c || in_time > 1 || (in_time == 1 && orders.front() > 0)) {
            return unsupported<void>();
        }
        rest.push_back(negative(product(slope, name)));
        if (in_time == 1) {
            time = *c;
        } else {
            coefficients.resize(std::max(coefficients.size(), orders.front() + 1), Rational{});
            coefficients.at(orders.front()) = *c;
        }
        return {};
    };
    return try_for_each(present, [&](const DerivativeOrders& orders) {
        return derivative_symbol(pde, orders).and_then([&](const Expr& name) {
            return differentiate(pde.equation, name.to_string()).and_then(tidy).and_then([&](const Expr& slope) { return add_term(orders, name, slope); });
        });
    }).and_then([&]() -> Result<std::vector<Rational>> {
        if (!time || time->is_zero() || !proved(Expr::sum(std::move(rest)))) {
            return unsupported<std::vector<Rational>>();
        }
        return time->negate()
            .and_then([](const Rational& m) { return Rational::from_int(1).divide(m); })
            .and_then([&](const Rational& factor) { return try_transform(coefficients, [&](const Rational& c) { return c.multiply(factor); }); });
    });
}

auto dalembert_solution(const Expr& displacement, const Expr& velocity, const Expr& c) -> Result<Expr> {
    const Expr x = Expr::symbol("x");
    const Expr t = Expr::symbol("t");
    for (const Expr& e : {displacement, velocity, c}) {
        if (!free_of(e, t) || !free_of(e, Expr::symbol("u"))) {
            return domain<Expr>();
        }
    }
    if (!free_of(c, x) || proved(c)) {
        return domain<Expr>();
    }
    const Expr right = sum(x, product(c, t));
    const Expr left = sum(x, negative(product(c, t)));
    const auto speed = proved(velocity) ? Result<Expr>{Expr::integer(0)} : integrate(velocity, "x");
    if (!speed) {
        return unsupported<Expr>();
    }
    const Expr half = Expr::power(Expr::integer(2), Expr::integer(-1));
    const std::array waves{product(half, substitute(displacement, x, right)), product(half, substitute(displacement, x, left)),
                           over(product(half, substitute(*speed, x, right)), c), negative(over(product(half, substitute(*speed, x, left)), c))};
    return zip_results(simplify(Expr::sum({waves.begin(), waves.end()})), make_pde(sum(Expr::symbol("u_tt"), negative(product(Expr::power(c, Expr::integer(2)), Expr::symbol("u_xx")))), {"x", "t"})).and_then(unpacked([&](auto u, const auto& pde) -> Result<Expr> {
        const auto at_start = [&](const Expr& e) { return substitute(e, t, Expr::integer(0)); };
        const auto rate = differentiate(u, "t");
        // The equation is linear: each wave alone is a solution, which is far cheaper to prove than for their sum.
        const bool good = rate && std::ranges::all_of(waves, [&](const Expr& wave) { return verify_solution(pde, wave) == Proof::yes; }) && proved(sum(at_start(u), negative(displacement))) &&
                          proved(sum(at_start(*rate), negative(velocity)));
        return good ? u : unsupported<Expr>();
    }));
}

// --- Reduction --------------------------------------------------------------------------

auto travelling_wave_reduction(const Pde& pde, std::span<const Expr> wave_vector) -> Result<ReducedEquation> {
    if (wave_vector.size() != pde.variables.size() || !free_of(pde.equation, Expr::symbol("z")) || (pde.unknown != "f" && !free_of(pde.equation, Expr::symbol("f")))) {
        return domain<ReducedEquation>();
    }
    std::vector<Expr> phase;
    for (const auto& [v, k] : std::views::zip(pde.variables, wave_vector)) {
        if (!free_of(pde.equation, Expr::symbol(v)) || std::ranges::any_of(pde.variables, [&](const std::string& w) { return !free_of(k, Expr::symbol(w)); })) {
            return domain<ReducedEquation>();
        }
        phase.push_back(product(k, Expr::symbol(v)));
    }
    const auto value = [&](const DerivativeOrders& orders) {
        std::vector<Expr> factors{function_derivative(total(orders))};
        for (const auto& [k, n] : std::views::zip(wave_vector, orders)) {
            if (n > 0) {  // 0^0 would be refused later
                factors.push_back(Expr::power(k, Expr::integer(static_cast<std::int64_t>(n))));
            }
        }
        return Expr::product(std::move(factors));
    };
    return reduced_text(pde, value, {}).and_then(ordinary).and_then([&](const Pde& ode) {
        return simplify(Expr::sum(std::move(phase))).transform([&](const Expr& argument) { return ReducedEquation{.equation = ode, .argument = argument}; });
    });
}

namespace {

// The exponents of the variables, the unknown and its derivatives in each term of F, as the weight of the
// term: a row (one entry for each variable, then the unknown).
auto term_weights(const Pde& pde) -> Result<std::vector<std::vector<Rational>>> {
    using Rows = std::vector<std::vector<Rational>>;
    return expand(pde.equation).and_then([&](const auto& flat) -> Result<Rows> {
        const std::size_t n = pde.variables.size();
        const auto add = [](Rational& to, const Rational& what) -> bool {
            const auto s = to.add(what);
            to = s.value_or(to);
            return s.has_value();
        };
        // Adds the weight of factor^exponent to the row; false when it is not a product of powers.
        const auto weigh = [&](auto&& self, const Expr& factor, const Rational& exponent, std::vector<Rational>& row) -> bool {
            return std::visit(
                [&]<typename T>(const T& node) -> bool {
                    if constexpr (std::is_same_v<T, ConstantNode>) {
                        return true;
                    } else if constexpr (std::is_same_v<T, SymbolNode>) {
                        if (const auto at = std::ranges::find(pde.variables, node.name); at != pde.variables.end()) {
                            return add(*std::next(row.begin(), std::distance(pde.variables.begin(), at)), exponent);
                        }
                        const auto orders = derivative_orders(pde, node.name);
                        if (!orders) {
                            return true;
                        }
                        for (const auto& [slot, k] : std::views::zip(row, *orders)) {
                            const auto lost = exponent.multiply(Rational::from_int(-static_cast<std::int64_t>(k)));
                            if (!lost || !add(slot, *lost)) {
                                return false;
                            }
                        }
                        return add(row.back(), exponent);
                    } else if constexpr (std::is_same_v<T, MulNode>) {
                        return std::ranges::all_of(node.factors, [&](const Expr& f) { return self(self, f, exponent, row); });
                    } else if constexpr (std::is_same_v<T, PowerNode>) {
                        const auto k = constant_of(node.exponent);
                        const auto both = k ? k->multiply(exponent) : unsupported<Rational>();
                        return both && self(self, node.base, *both, row);
                    } else if constexpr (std::is_same_v<T, FunctionNode>) {
                        if (node.name == "sqrt" && node.args.size() == 1) {
                            const auto half = exponent.divide(Rational::from_int(2));
                            return half && self(self, node.args.front(), *half, row);
                        }
                        return derivatives_in(pde, factor).empty() &&
                               std::ranges::all_of(pde.variables, [&](const std::string& v) { return free_of(factor, Expr::symbol(v)); });
                    } else {
                        // A sum counts only if it is a constant.
                        return derivatives_in(pde, factor).empty() &&
                               std::ranges::all_of(pde.variables, [&](const std::string& v) { return free_of(factor, Expr::symbol(v)); });
                    }
                },
                factor.node().value);
        };
        std::vector<Expr> terms{flat};
        if (std::holds_alternative<AddNode>(flat.node().value)) {
            terms = std::get<AddNode>(flat.node().value).terms;
        }
        Rows out;
        for (const Expr& term : terms) {
            std::vector<Rational> row(n + 1, Rational{});
            if (!weigh(weigh, term, Rational::from_int(1), row)) {
                return unsupported<Rows>();
            }
            out.push_back(std::move(row));
        }
        return std::move(out);
    });
}
auto to_big(const Rational& r) -> BigRational { return to_bigratpoly(RationalPoly::constant(r)).coefficient(0); }
auto to_small(const BigRational& r) -> Result<Rational> {
    return to_ratpoly(BigRationalPoly::constant(r)).transform([](const RationalPoly& p) { return p.coefficient(0); });
}

}  // namespace

auto scaling_symmetries(const Pde& pde) -> Result<std::vector<ScalingSymmetry>> {
    using Out = std::vector<ScalingSymmetry>;
    if (derivatives_in(pde, pde.equation).empty()) {
        return domain<Out>();
    }
    return term_weights(pde).and_then([&](const auto& rows) -> Result<Out> {
        std::vector<SparseRow> differences;
        for (const auto& row : rows) {
            SparseRow d;
            for (std::size_t i = 0; const auto& [a, b] : std::views::zip(row, rows.front())) {
                d.emplace(i++, to_big(a).subtract(to_big(b)));
            }
            differences.push_back(std::move(d));
        }
        return rational_null_space(std::move(differences), pde.variables.size() + 1).and_then([&](const auto& basis) -> Result<Out> {
            Out out;
            return try_for_each(basis, [&](const auto& v) -> Result<void> {
                ScalingSymmetry s;
                return try_for_each(v, [&](const BigRational& e) -> Result<void> {
                    return to_small(e).transform([&](const auto& small) { s.variables.push_back(small); });
                }).transform([&] {
                    s.unknown = s.variables.back();
                    s.variables.pop_back();
                    out.push_back(std::move(s));
                });
            }).and_then([&]() -> Result<Out> { return std::move(out); });
        });
    });
}

auto similarity_reduction(const Pde& pde, const ScalingSymmetry& scaling) -> Result<ReducedEquation> {
    if (pde.variables.size() != 2 || scaling.variables.size() != 2 || scaling.variables.back().is_zero() || derivatives_in(pde, pde.equation).empty() ||
        (pde.unknown != "f" && !free_of(pde.equation, Expr::symbol("f"))) ||
        (!std::ranges::contains(pde.variables, "z") && !free_of(pde.equation, Expr::symbol("z")))) {
        return domain<ReducedEquation>();
    }
    return term_weights(pde).and_then([&](const auto& rows) -> Result<ReducedEquation> {
        std::optional<BigRational> common;
        for (const auto& row : rows) {
            BigRational w = to_big(row.back()).multiply(to_big(scaling.unknown));
            for (const auto& [e, a] : std::views::zip(row, scaling.variables)) {
                w = w.add(to_big(e).multiply(to_big(a)));
            }
            if (common && *common != w) {
                return domain<ReducedEquation>();
            }
            common = w;
        }
        // By the symmetry F vanishes for all t when it vanishes at t = 1. There, with u = t^w g(x t^-a),
        // D_x g has the exponent w - a, and D_t gives w g - a z g'.
        const Expr z = Expr::symbol("z");
        const auto a_over_b = scaling.variables.front().divide(scaling.variables.back());
        return zip_results(scaling.unknown.divide(scaling.variables.back()), a_over_b, a_over_b.and_then([](const Rational& r) { return r.negate(); }), ordinary(Expr::integer(0)))
            .and_then(unpacked([&](const Rational& c, const Rational& a, const Rational& minus_a, const Pde& ode) -> Result<ReducedEquation> {
                std::optional<MathError> failed;
                const auto value = [&](const DerivativeOrders& orders) -> Expr {
                    Expr weight = from_rational(c);
                    const Expr rate = from_rational(a);
                    Expr g = function_derivative(orders.front());
                    weight = sum(weight, product(Expr::integer(-static_cast<std::int64_t>(orders.front())), rate));
                    for (std::size_t k = 0; k < orders.back(); ++k) {
                        const auto slope = jet_derivative(ode, g, 0);
                        if (!slope) {
                            failed = slope.error();
                            return g;
                        }
                        g = sum(product(weight, g), negative(Expr::product({rate, z, *slope})));
                        weight = sum(weight, Expr::integer(-1));
                    }
                    return g;
                };
                const Expr t = Expr::symbol(pde.variables.back());
                return reduced_text(pde, value, {{pde.variables.front(), z}, {pde.variables.back(), Expr::integer(1)}})
                    .and_then(tidy)
                    .and_then(ordinary)
                    .and_then([&](const Pde& reduced) -> Result<ReducedEquation> {
                        if (failed) {
                            return make_error<ReducedEquation>(*failed);
                        }
                        return ReducedEquation{.equation = reduced,
                                               .argument = product(Expr::symbol(pde.variables.front()), Expr::power(t, from_rational(minus_a))),
                                               .amplitude = Expr::power(t, from_rational(c))};
                    });
            }));
    });
}

auto lift_reduction(const ReducedEquation& reduced, const Expr& f) -> Expr {
    return product(reduced.amplitude, substitute(f, Expr::symbol("z"), reduced.argument));
}

// --- Fundamental solutions -----------------------------------------------------------------

namespace {

constexpr std::array<std::string_view, 3> kAxes{"x", "y", "z"};
constexpr std::array<std::string_view, 3> kSource{"a", "b", "c"};

auto axes(std::size_t dimension) -> std::vector<std::string> {
    std::vector<std::string> out;
    std::ranges::transform(kAxes | std::views::take(dimension), std::back_inserter(out), [](std::string_view s) { return std::string{s}; });
    return out;
}
// "u_xx + u_yy" and so on.
auto laplacian_text(std::size_t dimension) -> std::string {
    std::string out;
    for (const std::string& v : axes(dimension)) {
        out += (out.empty() ? "u_" : " + u_") + v + v;
    }
    return out;
}
auto biharmonic_text(std::size_t dimension) -> std::string {
    std::string out;
    for (const std::string& v : axes(dimension)) {
        for (const std::string& w : axes(dimension)) {
            out += (out.empty() ? "u_" : " + u_") + v + v + w + w;
        }
    }
    return out;
}
auto squares(std::size_t dimension, std::string_view shift) -> std::string {
    std::string out;
    for (const std::string& v : axes(dimension)) {
        out += out.empty() ? std::format("({}{})^2", v, shift) : std::format(" + {}^2", v);
    }
    return out;
}
auto choose(std::size_t dimension, std::string_view one, std::string_view two, std::string_view three) -> std::string {
    return std::string{dimension == 1 ? one : dimension == 2 ? two : three};
}
auto pde_from(const std::string& text, std::vector<std::string> variables) -> Result<Pde> {
    return parse(text).and_then([&](const Expr& e) { return make_pde(e, std::move(variables)); });
}

}  // namespace

auto fundamental_solution(FundamentalOperator which, std::size_t dimension) -> Result<FundamentalSolution> {
    if (dimension < 1 || dimension > 3) {
        return domain<FundamentalSolution>();
    }
    std::string equation;
    std::string radial;
    std::string shift;
    switch (which) {
        case FundamentalOperator::laplace:
            equation = std::format("-({})", laplacian_text(dimension));
            radial = choose(dimension, "-r/2", "-ln(r)/(2*pi)", "1/(4*pi*r)");
            break;
        case FundamentalOperator::screened_laplace:
            equation = std::format("k^2*u - ({})", laplacian_text(dimension));
            radial = choose(dimension, "exp(-k*r)/(2*k)", "besselK(0, k*r)/(2*pi)", "exp(-k*r)/(4*pi*r)");
            break;
        case FundamentalOperator::biharmonic:
            equation = biharmonic_text(dimension);
            radial = choose(dimension, "r^3/12", "r^2*ln(r)/(8*pi)", "-r/(8*pi)");
            break;
        case FundamentalOperator::heat:
            equation = std::format("u_t - D*({})", laplacian_text(dimension));
            break;
        case FundamentalOperator::advection_diffusion:
            equation = std::format("u_t - D*({}) + v*u_x", laplacian_text(dimension));
            shift = " - v*t";
            break;
        default: return domain<FundamentalSolution>();
    }
    auto variables = axes(dimension);
    const bool steady = !radial.empty();
    if (!steady) {
        variables.emplace_back("t");
    }
    const std::string kernel = std::format("exp(-({})/(4*D*t))*(4*D*t)^(-{}/2)*pi^(-{}/2)", squares(dimension, shift), dimension, dimension);
    const auto value = parse(steady ? radial : kernel);
    return pde_from(equation, variables).and_then([&](const Pde& pde) -> Result<FundamentalSolution> {
        const auto r = parse(std::format("({})^(1/2)", squares(dimension, "")));
        return zip_results(value, r).and_then(unpacked([&](const auto& value, const auto& r) -> Result<FundamentalSolution> {
            FundamentalSolution out{.pde = pde, .value = value};
            if (steady) {
                out.radial = value;
                out.value = substitute(value, Expr::symbol("r"), r);
            }
            return std::move(out);
        }));
    });
}

auto verify_fundamental_solution(FundamentalOperator which, std::size_t dimension) -> Result<Proof> {
    return fundamental_solution(which, dimension).and_then([&](const auto& g) -> Result<Proof> {
        const auto equation = verify_solution(g.pde, g.value);
        if (equation != Proof::yes) {
            return equation;
        }
        const Expr r = Expr::symbol("r");
        if (!g.radial) {
            // With x_i = s_i sqrt(4 D t) (+ v t) the kernel times the Jacobian is the product of the derivatives of
            // erf(s_i)/2, which rise from -1/2 to 1/2.
            const std::string shift = which == FundamentalOperator::heat ? "" : " + v*t";
            std::vector<std::pair<std::string, Expr>> scaled;
            const auto jacobian = parse(std::format("(4*D*t)^({}/2)", dimension));
            std::vector<Expr> factors;
            for (const std::string& v : axes(dimension)) {
                auto x = parse(std::format("{}*(4*D*t)^(1/2){}", v, factors.empty() ? shift : ""));
                auto factor = parse(std::format("erf({})/2", v)).and_then([&](const Expr& e) { return differentiate(e, v); });
                if (!x || !factor || !jacobian) {
                    return make_error<Proof>(MathError::not_implemented);
                }
                scaled.emplace_back(v, std::move(*x));
                factors.push_back(std::move(*factor));
            }
            return prove_zero(sum(Expr::product(std::move(factors)), negative(product(*jacobian, substitute_symbols(g.value, scaled)))));
        }
        // The flux of -grad G, or of grad Delta G for the biharmonic operator, through the sphere of radius r.
        const std::string area = choose(dimension, "2", "2*pi*r", "4*pi*r^2");
        const std::string flux = which == FundamentalOperator::biharmonic
                                     ? std::format("{}*(u_rrr + {}*(u_rr/r - u_r/r^2))", area, dimension - 1)
                                     : std::format("-{}*u_r", area);
        return pde_from(flux, {"r"}).and_then([&](const Pde& weight) { return pde_residual(weight, *g.radial); }).and_then([&](const Expr& w) {
            if (which == FundamentalOperator::screened_laplace && dimension == 2) {  // q K_1(q) tends to 1 at q = 0
                return parse("k*r*besselK(1, k*r)").and_then([&](const Expr& known) { return prove_zero(sum(w, negative(known))); });
            }
            return tidy(w).and_then([&](const Expr& t) { return prove_zero(sum(substitute(t, r, Expr::integer(0)), Expr::integer(-1))); });
        });
    });
}

// --- Green's functions ------------------------------------------------------------------------

auto laplace_green_function(GreenDomain where, std::size_t dimension) -> Result<GreenFunction> {
    const bool ball = where == GreenDomain::ball_dirichlet;
    if (dimension < 2 || dimension > 3 || (!ball && where != GreenDomain::half_space_dirichlet && where != GreenDomain::half_space_neumann)) {
        return domain<GreenFunction>();
    }
    std::string direct;
    std::string image;
    std::string inner;  // x . s
    std::string source;
    std::string position;
    for (std::size_t i = 0; i < dimension; ++i) {
        const std::string_view v = kAxes.at(i);
        const std::string_view s = kSource.at(i);
        const std::string_view join = i == 0 ? "" : " + ";
        direct += std::format("{}({} - {})^2", join, v, s);
        image += std::format("{}({} {} {})^2", join, v, i + 1 == dimension ? "+" : "-", s);
        inner += std::format("{}{}*{}", join, v, s);
        source += std::format("{}{}^2", join, s);
        position += std::format("{}{}^2", join, v);
    }
    if (ball) {
        // |s|^2 |x - R^2 s/|s|^2|^2 / R^2, written without the division by |s|.
        image = std::format("({})*({})/R^2 - 2*({}) + R^2", position, source, inner);
    }
    const auto distance = parse(direct);
    const auto mirrored = parse(image);
    const auto shape = parse(dimension == 2 ? "-ln(q)/(4*pi)" : "1/(4*pi*q^(1/2))");
    if (!distance || !mirrored || !shape) {
        return make_error<GreenFunction>(MathError::syntax_error);
    }
    const auto of = [&](const Expr& q) { return substitute(*shape, Expr::symbol("q"), q); };
    const Expr sign = Expr::integer(where == GreenDomain::half_space_neumann ? 1 : -1);
    return GreenFunction{.variables = axes(dimension), .value = sum(of(*distance), product(sign, of(*mirrored))), .distance_squared = *distance,
                         .image_squared = *mirrored};
}

auto verify_green_function(GreenDomain where, std::size_t dimension) -> Result<Proof> {
    return laplace_green_function(where, dimension).and_then([&](const GreenFunction& g) -> Result<Proof> {
        // The two terms are harmonic one by one.
        const auto harmonic = pde_from(laplacian_text(dimension), g.variables).and_then([&](const Pde& pde) -> Result<Proof> {
            for (const Expr& term : std::get<AddNode>(g.value.node().value).terms) {
                if (const auto p = verify_solution(pde, term); p != Proof::yes) {
                    return p;
                }
            }
            return Proof::yes;
        });
        if (harmonic != Proof::yes) {
            return harmonic;
        }
        // Both terms are the same function of a squared distance, so the condition is one about the squares.
        const Expr gap = sum(g.distance_squared, negative(g.image_squared));
        std::vector<std::pair<std::string, Expr>> boundary;
        std::vector<Expr> conditions;
        const auto branch = [&]() -> Result<void> {
            if (where == GreenDomain::ball_dirichlet) {  // the rational parametrization, which misses one point
                const auto read = [](std::string_view s) { return parse(s).value_or(Expr::symbol("x")); };
                const std::string norm = dimension == 2 ? "(1 + p^2)" : "(1 + p^2 + q^2)";
                boundary.emplace_back("x", read("2*R*p/" + norm));
                if (dimension == 3) {
                    boundary.emplace_back("y", read("2*R*q/" + norm));
                }
                boundary.emplace_back(g.variables.back(), read(dimension == 2 ? "R*(1 - p^2)/" + norm : "R*(1 - p^2 - q^2)/" + norm));
                conditions.push_back(substitute_symbols(gap, boundary));
            } else {
                boundary.emplace_back(g.variables.back(), Expr::integer(0));
                conditions.push_back(substitute_symbols(gap, boundary));
                if (where == GreenDomain::half_space_neumann) {  // equal distances, opposite normal slopes
                    return differentiate(sum(g.distance_squared, g.image_squared), g.variables.back()).transform([&](const auto& slope) { conditions.push_back(substitute_symbols(slope, boundary)); });
                }
                return {};
            }
            return {};
        };
        return branch().and_then([&]() -> Result<Proof> { return prove_all_zero(conditions); });
    });
}

// --- Named solutions -------------------------------------------------------------------------------

auto exact_solution(ExactSolution which) -> Result<NamedSolution> {
    struct Text {
        std::string_view equation;
        std::string_view solution;
    };
    const auto text = [&] -> std::optional<Text> {
        using enum ExactSolution;
        switch (which) {
            case heat_gaussian: return Text{"u_t - D*u_xx", "exp(-x^2/(2*w^2 + 4*D*t))*(2*pi*(w^2 + 2*D*t))^(-1/2)"};
            case heat_step: return Text{"u_t - D*u_xx", "1/2 + erf(x/sqrt(4*D*t))/2"};
            case heat_half_line: return Text{"u_t - D*u_xx", "erfc(x/sqrt(4*D*t))"};
            case burgers_shock: return Text{"u_t + u*u_x - v*u_xx", "c - 2*v*k*tanh(k*(x - c*t))"};
            case kdv_soliton: return Text{"u_t + 6*u*u_x + u_xxx", "2*k^2*cosh(k*x - 4*k^3*t)^(-2)"};
            case kdv_two_solitons: return Text{"u_t + 6*u*u_x + u_xxx", ""};
            case mkdv_soliton: return Text{"u_t + 6*u^2*u_x + u_xxx", "k*cosh(k*x - k^3*t)^(-1)"};
            case fisher_front: return Text{"u_t - u_xx - u*(1 - u)", "(1 + exp(x/sqrt(6) - 5*t/6))^(-2)"};
            case sine_gordon_kink: return Text{"u_tt - u_xx + sin(u)", "4*atan(exp((x - v*t)/sqrt(1 - v^2)))"};
            case liouville: return Text{"u_xt - exp(u)", "ln(2*(x + t)^(-2))"};
            case porous_medium: return Text{"u_t - 2*u*u_xx - 2*u_x^2", "t^(-1/3)*(C - (x*t^(-1/3))^2/12)"};
        }
        return std::nullopt;
    }();
    if (!text) {
        return domain<NamedSolution>();
    }
    const auto pde = pde_from(std::string{text->equation}, {"x", "t"});
    auto solution = which != ExactSolution::kdv_two_solitons ? parse(text->solution)
                                                             : parse("1 + exp(2*x - 8*t) + exp(4*x - 64*t) + exp(2*x - 8*t)*exp(4*x - 64*t)/9").and_then([](const Expr& tau) {
        // Hirota: u = 2 (ln tau)_xx.
        return differentiate(tau, "x").and_then([&](const Expr& d) {
            return differentiate(d, "x").and_then([&](const Expr& dd) {
                return simplify(product(Expr::integer(2), over(sum(product(tau, dd), negative(Expr::power(d, Expr::integer(2)))), Expr::power(tau, Expr::integer(2)))));
            });
        });
    });
    return zip_results(pde, solution).and_then(unpacked([&](const auto& pde, const auto& solution) -> Result<NamedSolution> {
        auto proof = verify_solution(pde, solution);
        if (which == ExactSolution::porous_medium) {
            // The zero test does not handle cube roots; the equation for u = t^(-1/3) f(x t^(-1/3)) has none.
            proof = parse("C - z^2/12").and_then([&](const Expr& f) {
                const Rational one = Rational::from_int(1);
                const Rational three = Rational::from_int(3);
                return similarity_reduction(pde, {.variables = {one, three}, .unknown = Rational::from_int(-1)}).and_then([&](const ReducedEquation& r) {
                    return verify_solution(r.equation, f);
                });
            });
        }
        return proof == Proof::yes ? Result<NamedSolution>{{.pde = pde, .solution = solution}} : unsupported<NamedSolution>();
    }));
}

}  // namespace nimblecas
