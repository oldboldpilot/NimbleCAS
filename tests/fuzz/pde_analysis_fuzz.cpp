// Fuzz tests for nimblecas.pde_analysis (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Equations are random polynomials in the variables, the unknown and its derivatives. The laws compare a
// symbolic result with the definition: a reduction with substitution into the original equation, the
// equations of Charpit with the constancy of F, a type with the signs of the diagonal form.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.pde_analysis;
import nimblecas.pde_analysis.type;
import nimblecas.pde_analysis.evolution;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto e(const std::string& s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }
auto number(fuzz::Source& s, std::int64_t bound) -> Expr {
    return Expr::integer(static_cast<std::int64_t>(s.below(2 * static_cast<std::uint64_t>(bound) + 1)) - bound);
}
template <class T>
auto pick(fuzz::Source& s, const std::vector<T>& v) -> const T& { return v.at(s.below(v.size())); }
// A sum of a few products of at most `degree` of the given symbols.
auto polynomial(fuzz::Source& s, const std::vector<std::string>& symbols, std::size_t terms, std::size_t degree) -> Expr {
    std::vector<Expr> out;
    for (std::size_t k = 0; k < terms; ++k) {
        std::vector<Expr> factors{number(s, 4)};
        for (auto n = s.below(degree + 1); n > 0; --n) {
            factors.push_back(Expr::symbol(pick(s, symbols)));
        }
        out.push_back(Expr::product(std::move(factors)));
    }
    return Expr::sum(std::move(out));
}
const std::vector<std::string> kPlane{"x", "y"};

auto jets(std::uint64_t seed, std::int64_t a, std::int64_t b) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto pde = make_pde(polynomial(s, {"x", "y", "u", "u_x", "u_yx", "u_yy"}, 3, 3), kPlane);
    if (!pde) {
        return "refused";
    }
    const DerivativeOrders orders{static_cast<std::size_t>(a), static_cast<std::size_t>(b)};
    const auto symbol = derivative_symbol(*pde, orders);
    if (symbol.has_value() != (a <= 8 && b <= 8) || (symbol && derivative_orders(*pde, symbol->to_string()) != orders)) {
        return "the symbol of a derivative";
    }
    for (const auto& o : derivatives_in(*pde, pde->equation)) {
        const auto derivative_symbol_result = derivative_symbol(*pde, o);
        if (!derivative_symbol_result) { return "derivative_symbol gives an error"; }
        if (free_of(pde->equation, *derivative_symbol_result)) {
            return "a derivative that does not occur";
        }
    }
    const auto dx = jet_derivative(*pde, pde->equation, 0);
    const auto dy = jet_derivative(*pde, pde->equation, 1);
    const auto xy = dx.and_then([&](const Expr& f) { return jet_derivative(*pde, f, 1); });
    const auto yx = dy.and_then([&](const Expr& f) { return jet_derivative(*pde, f, 0); });
    if (!xy || !yx || prove_zero(minus(*xy, *yx)) != Proof::yes) {
        return "total derivatives do not commute";
    }
    // D_x F on u is the derivative of F on u.
    const Expr u = polynomial(s, kPlane, 3, 4);
    const auto plain = make_pde(e("v_x"), kPlane, "v");
    const auto inner = pde_residual(*pde, u);
    const auto outer = make_pde(*dx, kPlane).and_then([&](const Pde& p) { return pde_residual(p, u); });
    const auto want = inner.and_then([&](const Expr& r) { return pde_residual(*plain, r); });
    return holds(outer && want && prove_zero(minus(*outer, *want)) == Proof::yes, "the chain rule");
}
// The residual of u is subtracted from the equation, which u then solves and u + x does not in general.
auto solutions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Expr f = polynomial(s, {"x", "u", "u_x", "u_xy", "u_yy"}, 3, 2);
    const Expr u = polynomial(s, kPlane, 3, 3);
    const auto pde = make_pde(f, kPlane);
    const auto residual = pde_residual(*pde, u);
    const auto solved = residual.and_then([&](const Expr& r) { return make_pde(minus(f, r), kPlane); });
    if (!solved || verify_solution(*solved, u) != Proof::yes) {
        return "a solution";
    }
    const auto other = pde_residual(*pde, u.add(e("x^5")));
    const auto differs = prove_zero(minus(*other, *residual));
    if (verify_solution(*solved, u.add(e("x^5"))) != differs) {
        return "another function";
    }
    // The relation u - g(x, y) = 0 defines g.
    const auto implicit = verify_implicit_solution(*solved, minus(e("u"), u));
    return holds(implicit && *implicit != Proof::no, "the implicit form is refuted");
}
auto types(std::uint64_t seed, std::int64_t size) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::vector<std::string> variables{"x", "y", "z", "t"};
    const std::vector<std::string> used(variables.begin(), std::next(variables.begin(), size));
    std::vector<Expr> terms{e("u_x")};
    for (const std::string& v : used) {
        for (const std::string& w : used) {
            if (v <= w) {
                terms.push_back(number(s, 3).mul(e("u_" + v + w)));
            }
        }
    }
    const auto pde = make_pde(Expr::sum(terms), used);
    const auto part = principal_part(*pde);
    const auto type = classify_pde(*pde);
    if (!part || !type) {
        return !type && !part ? fuzz::Verdict{"refused"} : fuzz::Verdict{"one of two"};
    }
    // transform^T A transform is diagonal with these signs.
    std::vector<std::vector<BigRational>> rows;
    for (const auto& row : *part) {
        rows.emplace_back();
        for (const Expr& entry : row) {
            rows.back().push_back(exact_number(entry.to_string()));
        }
    }
    const auto exact = principal_part_at(*pde, {});
    const auto as_text = [](const auto& all) {
        return all | std::views::join | std::views::transform([](const auto& x) { return x.to_string(); }) | std::ranges::to<std::vector>();
    };
    if (!exact || as_text(*exact) != as_text(rows)) {
        return "the exact principal part";
    }
    const auto a = BigMatrix::from_rows(rows);
    const auto d = type->transform.transpose().and_then([&](const BigMatrix& t) { return t.multiply(*a); }).and_then([&](const BigMatrix& m) { return m.multiply(type->transform); });
    std::array<std::size_t, 3> counts{};
    for (std::size_t i = 0; i < used.size(); ++i) {
        for (std::size_t j = 0; j < used.size(); ++j) {
            if (i != j && !d->at(i, j).is_zero()) {
                return "not diagonal";
            }
        }
        ++counts.at(static_cast<std::size_t>(d->at(i, i).sign() + 1));
    }
    const auto& [negative, zero, positive] = counts;
    const bool hyperbolic = zero == 0 && std::min(negative, positive) == 1;
    const bool elliptic = zero == 0 && std::min(negative, positive) == 0;
    const bool parabolic = zero == 1 && std::min(negative, positive) == 0 && used.size() > 1;
    if (positive != type->positive || negative != type->negative || zero != type->zero || (type->type == PdeType::hyperbolic) != hyperbolic ||
        (type->type == PdeType::elliptic) != elliptic || (type->type == PdeType::parabolic) != parabolic || type->transform.determinant()->is_zero()) {
        return "the signs";
    }
    if (used.size() != 2) {
        return fuzz::pass();
    }
    const auto c = characteristic_slopes(*pde);
    if (!c || c->slopes.has_value() == part->front().front().is_equivalent_to(Expr::integer(0))) {
        return "the characteristics";
    }
    if (c->slopes) {
        for (const Expr& m : {c->slopes->first, c->slopes->second}) {
            const auto& q = *part;
            const Expr left = Expr::sum({q.front().front().mul(m).mul(m), Expr::integer(-2).mul(q.front().back()).mul(m), q.back().back()});
            if (prove_zero(left) != Proof::yes) {
                return "a slope that is not characteristic";
            }
        }
    }
    return fuzz::pass();
}
auto characteristics(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Expr f = polynomial(s, {"x", "y", "u", "u_x", "u_y"}, 4, 3).add(e("u_x"));
    const auto pde = make_pde(f, kPlane);
    const auto system = characteristic_system(*pde);
    if (!system) {
        return derivatives_in(*pde, f).empty() ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    // F is constant along them.
    std::vector<Expr> change;
    const auto slope = [&](std::string_view v) {
        const auto p = make_pde(Expr::symbol("w_" + std::string(1, 'q')), {"q"}, "w");
        const std::array swap{std::pair{std::string{v}, Expr::symbol("q")}};
        const auto d = pde_residual(*p, substitute_symbols(f, swap));
        const std::array back{std::pair{std::string{"q"}, Expr::symbol(std::string{v})}};
        return substitute_symbols(*d, back);
    };
    change.push_back(slope("x").mul(system->variables.front()));
    change.push_back(slope("y").mul(system->variables.back()));
    change.push_back(slope("u").mul(system->unknown));
    change.push_back(slope("u_x").mul(system->derivatives.front()));
    change.push_back(slope("u_y").mul(system->derivatives.back()));
    if (prove_zero(Expr::sum(change)) != Proof::yes) {
        return "F changes along the characteristics";
    }
    // From (x, y, u) = (0.3, 0.2, 0.1) with the slope in x solved from an equation u_x + g(..) = 0.
    const auto solved = make_pde(e("u_x").add(polynomial(s, {"x", "y", "u", "u_y"}, 3, 2)), kPlane);
    const std::unordered_map<std::string, double> at{{"x", 0.3}, {"y", 0.2}, {"u", 0.1}, {"u_x", 0.0}, {"u_y", 0.4}};
    const auto eval_double_result = eval_double(solved->equation, at);
    if (!eval_double_result) { return "eval_double gives an error"; }
    const double p = -*eval_double_result;
    const auto strip = trace_characteristic(*solved, {.x = {0.3, 0.2}, .u = 0.1, .p = {p, 0.4}}, 0.05, 5);
    return holds(strip && strip->points.size() == 5 && strip->drift < 1e-6, "the traced strip");
}
auto first_order(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Expr a = number(s, 5);
    const Expr b = number(s, 5);
    const Expr c = number(s, 2);
    const Expr d = number(s, 5);
    const auto plane = make_pde(Expr::sum({a.mul(e("u_x")), b.mul(e("u_y")), c.mul(e("u_x*u_y")), d}), kPlane);
    if (const auto u = complete_integral(*plane); u ? verify_solution(*plane, *u) != Proof::yes : !derivatives_in(*plane, plane->equation).empty() && (a != Expr::integer(0) || b != Expr::integer(0))) {
        return "a complete integral";
    }
    const Expr g = polynomial(s, {"u_x", "u_y"}, 2, 2);
    const auto clairaut = make_pde(Expr::sum({e("x*u_x + y*u_y - u"), g}), kPlane);
    const auto envelope = complete_integral(*clairaut);
    if (!envelope || verify_solution(*clairaut, *envelope) != Proof::yes) {
        return "Clairaut";
    }
    const Expr start = polynomial(s, kPlane, 3, 3).add(e("exp(x)"));
    const auto u = solve_transport({.variables = {"x", "y", "t"}, .speeds = {a, b}, .growth = c, .source = d, .initial = start});
    if (!u) {
        return "a transport equation";
    }
    // Independently: along the characteristic v' = c v + d, by small steps of Heun's method.
    const auto value = [](const Expr& f, double x, double y, double t) { return eval_double(f, {{"x", x}, {"y", y}, {"t", t}}).value_or(std::nan("")); };
    const auto rate = eval_double(c, "x", 0);
    const auto force = eval_double(d, "x", 0);
    if (!rate || !force) { return "eval_double gives an error"; }
    double v = value(start, 0.2, 0.3, 0);
    constexpr int steps = 2000;
    for (int k = 0; k < steps; ++k) {
        const double k1 = *rate * v + *force;
        const double k2 = *rate * (v + 0.5 / steps * k1) + *force;
        v += 0.25 / steps * (k1 + k2);
    }
    const double got = value(*u, 0.2 + 0.5 * value(a, 0, 0, 0), 0.3 + 0.5 * value(b, 0, 0, 0), 0.5);
    return holds(std::abs(got - v) <= 1e-5 * (1 + std::abs(v)), std::format("transport: {} and {}", got, v));
}
auto shocks(std::int64_t speed, std::int64_t wave) -> fuzz::Verdict {
    const Expr a = Expr::integer(speed).mul(e("u"));
    const Expr start = e(std::format("sin({}*x)", wave));
    const auto relation = conservation_law_solution(a, start);
    const auto time = breaking_time(a, start, -5, 5);
    if (!relation || !time) {
        return "refused";
    }
    const auto steepest = static_cast<double>(std::abs(speed * wave));
    if (steepest == 0) {
        return holds(!*time, "no shock");
    }
    // The relation, solved on the characteristic from x0 before the shock.
    const double x0 = 0.37;
    const double u = std::sin(static_cast<double>(wave) * x0);
    const double t = 0.5 / steepest;
    const double x = x0 + static_cast<double>(speed) * u * t;
    return eval_double(*relation, {{"x", x}, {"t", t}, {"u", u}}).transform([&](const auto& value) -> fuzz::Verdict { return holds(*time && std::abs(**time * steepest - 1) < 1e-9 && std::abs(value) < 1e-13,
                 "the first shock"); }).value_or(fuzz::Verdict{"eval_double gives an error"});
}
auto evolution(const RationalPoly& p, double k) -> fuzz::Verdict {
    std::vector<Expr> terms{e("-u_t")};
    double re = 0;
    double im = 0;
    std::complex<double> power = 1;
    std::string name = "u_";
    for (const Rational& c : p.coefficients()) {
        terms.push_back(Expr::rational(c.numerator(), c.denominator())->mul(Expr::symbol(name == "u_" ? "u" : name)));
        const double v = static_cast<double>(c.numerator()) / static_cast<double>(c.denominator());
        re += v * power.real();
        im += v * power.imag();
        power *= std::complex<double>{0, k};
        name += "x";
    }
    const auto s = make_pde(Expr::sum(terms), {"x", "t"}).and_then(evolution_symbol);
    const auto at = [&](const RationalPoly& r) {
        double out = 0;
        for (const Rational& c : r.coefficients() | std::views::reverse) {
            out = out * k + static_cast<double>(c.numerator()) / static_cast<double>(c.denominator());
        }
        return out;
    };
    const double scale = 1e-11 * (1 + std::pow(std::abs(k), 5)) * 10;
    const auto back = make_pde(Expr::sum(terms), {"x", "t"}).and_then(evolution_operator).transform(RationalPoly::from_coeffs);
    if (!back || !back->is_equal(p)) {
        return "the operator";
    }
    return holds(s && std::abs(at(s->re) - re) <= scale && std::abs(at(s->im) - im) <= scale, "the symbol");
}
auto waves(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Expr displacement = polynomial(s, {"x"}, 3, 4).add(number(s, 2).mul(e("sin(x)")));
    const Expr velocity = polynomial(s, {"x"}, 3, 3).add(number(s, 2).mul(e("exp(x)")));
    const Expr c = Expr::integer(1 + static_cast<std::int64_t>(s.below(4)));
    const auto u = dalembert_solution(displacement, velocity, c);
    if (!u) {
        return "refused";
    }
    const auto value = [&](double x, double t) { return eval_double(*u, {{"x", x}, {"t", t}}).value_or(std::nan("")); };
    constexpr double h = 1e-4;
    const double rate = (value(0.3, h) - value(0.3, -h)) / (2 * h);
    return zip_results(eval_double(displacement, "x", 0.3), eval_double(velocity, "x", 0.3)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(std::abs(value(0.3, 0) - first) < 1e-12 && std::abs(rate - second) < 1e-4,
                 "the initial values"); })).value_or(fuzz::Verdict{"eval_double gives an error"});
}
// A reduction and the original equation give the same residual for any f.
auto reductions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::vector<std::string> variables{"x", "t"};
    const auto pde = make_pde(polynomial(s, {"u", "u_x", "u_t", "u_xx", "u_xt", "u_xxx"}, 3, 2).add(e("u_t")), variables);
    const Expr f = polynomial(s, {"z"}, 3, 3);
    const std::array wave{number(s, 3), number(s, 3)};
    const auto r = travelling_wave_reduction(*pde, wave);
    if (!r) {
        return "no travelling waves";
    }
    const auto lifted = [&](const ReducedEquation& reduced, const Pde& p, double x, double t) {
        const Bindings at{{"x", x}, {"t", t}};
        const double z = eval_double(reduced.argument, at).value_or(std::nan(""));
        const auto left = pde_residual(p, lift_reduction(reduced, f)).and_then([&](const Expr& v) { return eval_double(v, at); });
        const auto right = pde_residual(reduced.equation, f).and_then([&](const Expr& v) { return eval_double(v, "z", z); });
        return std::pair{left.value_or(std::nan("")), right.value_or(std::nan(""))};
    };
    const auto [left, right] = lifted(*r, *pde, 0.3, 0.4);
    if (!(std::abs(left - right) <= 1e-10 * (1 + std::abs(left)))) {
        return std::format("a travelling wave: {} and {}", left, right);
    }
    // u_t or u_tt = u^m u_xx + c x^j u_x: a family with scalings.
    const auto m = s.below(3);
    const auto j = s.below(3);
    const auto family = make_pde(e(std::format("{} - u^{}*u_xx - {}*x^{}*u_x", s.chance(0.5) ? "u_t" : "u_tt", m, 1 + s.below(3), j)), variables);
    const auto scalings = scaling_symmetries(*family);
    if (!scalings || scalings->empty()) {
        return scalings && j == 0 && m == 0 ? fuzz::pass() : scalings ? fuzz::skip() : fuzz::Verdict{"no scalings"};
    }
    for (const ScalingSymmetry& scaling : *scalings) {
        if (scaling.variables.back().is_zero()) {
            continue;
        }
        const auto similar = similarity_reduction(*family, scaling);
        if (!similar) {
            return "no similarity reduction";
        }
        // F is a multiple of the reduced equation by a power of t: compare two values of f through the ratio
        // at the same z, which has to be the same for t and for every f.
        const auto [a, b] = lifted(*similar, *family, 1.0, 1.0);
        if (!(std::abs(a - b) <= 1e-9 * (1 + std::abs(a)))) {
            return std::format("a similarity solution at t = 1: {} and {}", a, b);
        }
        const auto eval_double_result = eval_double(minus(similar->argument, e("0")), {{"x", 1.0}, {"t", 2.0}});
        if (!eval_double_result) { return "eval_double gives an error"; }
        const double shrink = -*eval_double_result;
        const auto [c, d] = lifted(*similar, *family, -1 / shrink, 2.0);  // z = 1 again
        const auto one = lifted(*similar, *family, 1.0, 1.0).first;
        if (!(std::isfinite(c) && std::abs(d - b) <= 1e-9 * (1 + std::abs(b))) || (std::abs(one) > 1e-6) != (std::abs(c) > 1e-9)) {
            return "a similarity solution at t = 2";
        }
    }
    return fuzz::pass();
}
auto sources(std::int64_t which, std::int64_t dimension) -> fuzz::Verdict {
    const auto op = static_cast<FundamentalOperator>(which);
    const auto n = static_cast<std::size_t>(dimension);
    const bool exists = which < 5 && n >= 1 && n <= 3;
    const auto g = fundamental_solution(op, n);
    const auto domain = static_cast<GreenDomain>(which);
    const bool green = which < 3 && (n == 2 || n == 3);
    return holds(g.has_value() == exists && (verify_fundamental_solution(op, n) == Proof::yes) == exists &&
                     laplace_green_function(domain, n).has_value() == green && (verify_green_function(domain, n) == Proof::yes) == green,
                 "a source");
}
auto named(std::int64_t k) -> fuzz::Verdict {
    const auto r = exact_solution(static_cast<ExactSolution>(k));
    return holds(r.has_value() == (k <= 10) && (!r || derivatives_in(r->pde, r->solution).empty()), "a named solution");
}
// Any expression at all: errors, but no exception and no false proof.
// Each function by itself, so that a slow one is named, then malformed arguments for all.
constexpr std::array<std::string_view, 13> kFunctions{"make_pde", "derivative_orders", "verify_solution", "verify_implicit_solution", "complete_integral", "characteristic_system", "scaling_symmetries", "evolution_symbol", "conservation_law_solution", "breaking_time", "dalembert_solution", "solve_transport", "travelling_wave_reduction"};
auto hostile(std::size_t which, const Expr& f, const Expr& u, const std::string& name) -> fuzz::Verdict {
    const Pde odd{.equation = f, .variables = {"x", "y"}, .unknown = "y"};
    const Pde plain{.equation = f.add(e("u_x")), .variables = {"x", "y"}};
    switch (which) {
        case 0:
            (void)make_pde(f, {name}, name);
            break;
        case 1:
            (void)derivative_orders(plain, name);
            break;
        case 2:
            (void)verify_solution(plain, u);
            break;
        case 3:
            (void)verify_implicit_solution(plain, u);
            break;
        case 4:
            (void)complete_integral(plain);
            break;
        case 5:
            (void)characteristic_system(plain);
            break;
        case 6:
            (void)scaling_symmetries(plain);
            break;
        case 7:
            (void)evolution_symbol(plain);
            break;
        case 8:
            (void)conservation_law_solution(f, u);
            break;
        case 9:
            (void)breaking_time(f, u, 0, 1);
            break;
        case 10:
            (void)dalembert_solution(f, u, e("2"));
            break;
        case 11:
            (void)solve_transport({.variables = {"x", "y"}, .speeds = {f}, .initial = u});
            break;
        case 12:
            (void)travelling_wave_reduction(plain, std::array{f, u});
            break;
        default:
            break;
    }
    if (which < kFunctions.size()) {
        return fuzz::pass();
    }
    return holds(!pde_residual(odd, u) && !principal_part(odd) && !classify_pde(odd) && derivatives_in(odd, f).empty() && !jet_derivative(odd, f, 0) &&
                     !characteristic_system(odd) && !trace_characteristic(odd, {}, 1, 5) && !characteristic_slopes(odd) &&
                     !similarity_reduction(odd, {}) && !jet_derivative(plain, f, 2),
                 "a malformed equation");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    fuzz::Suite suite("fuzz: nimblecas.pde_analysis", 60);
    suite.function("make_pde", jets, seeds, integers(0, 9), integers(0, 9))
        .function("derivative_symbol", jets, seeds, integers(0, 9), integers(0, 9))
        .function("derivative_orders", jets, seeds, integers(0, 9), integers(0, 9))
        .function("derivatives_in", jets, seeds, integers(0, 9), integers(0, 9))
        .function("jet_derivative", jets, seeds, integers(0, 9), integers(0, 9))
        .function("pde_residual", solutions, seeds)
        .function("verify_solution", solutions, seeds)
        .function("verify_implicit_solution", solutions, seeds)
        .function("principal_part", types, seeds, integers(1, 4))
        .function("principal_part_at", types, seeds, integers(1, 4))
        .function("classify_pde", types, seeds, integers(1, 4))
        .function("characteristic_slopes", types, seeds, integers(2, 2))
        .function("characteristic_system", characteristics, seeds)
        .function("trace_characteristic", characteristics, seeds)
        .function("complete_integral", first_order, seeds)
        .function("solve_transport", first_order, seeds)
        .function("evolution_operator", evolution, fuzz::rational_polys(5, fuzz::small_rationals()), fuzz::reals(-3, 3))
        .function("conservation_law_solution", shocks, integers(-4, 4), integers(-4, 4))
        .function("breaking_time", shocks, integers(-4, 4), integers(-4, 4))
        .function("evolution_symbol", evolution, fuzz::rational_polys(5, fuzz::small_rationals()), fuzz::reals(-3, 3))
        .function("dalembert_solution", waves, seeds)
        .function("travelling_wave_reduction", reductions, seeds)
        .function("scaling_symmetries", reductions, seeds)
        .function("similarity_reduction", reductions, seeds)
        .function("lift_reduction", reductions, seeds)
        .function("fundamental_solution", sources, integers(0, 6), integers(0, 4))
        .function("verify_fundamental_solution", sources, integers(0, 6), integers(0, 4))
        .function("laplace_green_function", sources, integers(0, 6), integers(0, 4))
        .function("verify_green_function", sources, integers(0, 6), integers(0, 4))
        .function("exact_solution", named, integers(0, 12));
    for (std::size_t which = 0; which <= kFunctions.size(); ++which) {
        suite.law(which < kFunctions.size() ? std::format("any expression: {}", kFunctions.at(which)) : "malformed arguments", [which](const Expr& f, const Expr& u, const std::string& name) { return hostile(which, f, u, name); }, fuzz::expressions(3), fuzz::expressions(3), fuzz::any_string(6));
    }
    return suite.run();
}
