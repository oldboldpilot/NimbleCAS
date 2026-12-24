// Fuzz tests for nimblecas.pde_symmetry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are the identities of the theory: prolongation is a homomorphism of Lie algebras, the determining
// equations hold exactly for the symmetries, the Euler operator annihilates exactly the divergences.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.ratpoly;
import nimblecas.reader;
import nimblecas.tensor_algebra;
import nimblecas.pde_analysis;
import nimblecas.pde_symmetry;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto zero(const Expr& a) -> bool { return prove_zero(a) == Proof::yes; }
auto polynomial(fuzz::Source& s, const std::vector<std::string>& symbols, std::size_t terms, std::size_t degree) -> Expr {
    std::vector<Expr> out;
    for (std::size_t k = 0; k < terms; ++k) {
        std::vector<Expr> factors{Expr::integer(static_cast<std::int64_t>(s.below(9)) - 4)};
        for (auto n = s.below(degree + 1); n > 0; --n) {
            factors.push_back(Expr::symbol(symbols.at(s.below(symbols.size()))));
        }
        out.push_back(Expr::product(std::move(factors)));
    }
    return Expr::sum(std::move(out));
}
const std::vector<std::string> kPlane{"x", "t"};
const std::vector<std::string> kPoint{"x", "t", "u"};
auto field(fuzz::Source& s, std::size_t degree) -> PointSymmetry {
    PointSymmetry out;
    out.variables.push_back(polynomial(s, kPoint, 2, degree));
    out.variables.push_back(polynomial(s, kPoint, 2, degree));
    out.unknown = polynomial(s, kPoint, 2, degree);
    return out;
}
auto equation(fuzz::Source& s) -> Pde {
    // Mostly autonomous, so that there are symmetries.
    const std::vector<std::string> jets = s.chance(0.7) ? std::vector<std::string>{"u", "u_x", "u_xx"} : std::vector<std::string>{"x", "t", "u", "u_x", "u_xx"};
    return make_pde(e("u_t").add(polynomial(s, jets, 2, 2)), kPlane).value_or(Pde{});
}
auto with(const Pde& p, const Expr& f) -> Pde { return {.equation = f, .variables = p.variables, .unknown = p.unknown}; }

// pr [X, Y] = [pr X, pr Y], and the brackets satisfy Jacobi's identity.
auto homomorphism(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto p = make_pde(polynomial(s, {"x", "u", "u_x", "u_t", "u_xx", "u_xt"}, 1, 2), kPlane);
    if (!p) { return "make_pde gives an error"; }
    const auto x = field(s, 2);
    const auto y = field(s, 1);
    const auto z = field(s, 1);
    const auto xy = apply_prolongation(*p, y).and_then([&](const Expr& f) { return apply_prolongation(with(*p, f), x); });
    const auto yx = apply_prolongation(*p, x).and_then([&](const Expr& f) { return apply_prolongation(with(*p, f), y); });
    const auto bracket = lie_bracket(*p, x, y);
    const auto direct = bracket.and_then([&](const PointSymmetry& b) { return apply_prolongation(*p, b); });
    if (!xy || !yx || !direct || !zero(minus(minus(*xy, *yx), *direct))) {
        return "the prolongation of a bracket";
    }
    const auto a = lie_bracket(*p, *bracket, z);
    const auto b = lie_bracket(*p, y, z).and_then([&](const PointSymmetry& w) { return lie_bracket(*p, w, x); });
    const auto c = lie_bracket(*p, z, x).and_then([&](const PointSymmetry& w) { return lie_bracket(*p, w, y); });
    if (!a || !b || !c || !zero(Expr::sum({a->unknown, b->unknown, c->unknown})) ||
        !zero(Expr::sum({a->variables.front(), b->variables.front(), c->variables.front()}))) {
        return "Jacobi";
    }
    const DerivativeOrders orders{s.below(3), s.below(3)};
    const auto name = derivative_symbol(*p, orders);
    if (!name) { return "derivative_symbol gives an error"; }
    const auto coefficient = prolongation_coefficient(*p, x, orders);
    const auto applied = apply_prolongation(with(*p, *name), x);
    return holds(coefficient && applied && zero(minus(*coefficient, *applied)), "one coefficient");
}
auto symmetries(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Pde p = equation(s);
    const auto basis = lie_point_symmetries(p, 1);
    const auto equations = determining_equations(p);
    if (!basis || !equations) {
        return "refused";
    }
    const bool autonomous = free_of(p.equation, e("x")) && free_of(p.equation, e("t"));
    if (autonomous && basis->size() < 2) {
        return "the translations are missing";
    }
    // The determining equations with the coefficients put in.
    const auto satisfied = [&](const PointSymmetry& x) -> Result<bool> {
        std::vector<std::pair<std::string, Expr>> values;
        for (const auto& [name, value] : std::array{std::pair{"xi1", x.variables.front()}, std::pair{"xi2", x.variables.back()}, std::pair{"phi", x.unknown}}) {
            // Derivatives of up to second order in (x, t, u), by a Pde in these three letters.
            const std::vector<std::string> letters{"x", "t", "u"};
            for (std::size_t i = 0; i < 27; ++i) {
                const DerivativeOrders o{i % 3, i / 3 % 3, i / 9};
                std::string tail;
                for (const auto& [l, k] : std::views::zip(letters, o)) {
                    tail.append(k, l.front());
                }
                if (tail.size() > 2) {
                    continue;
                }
                const auto w = make_pde(Expr::symbol(tail.empty() ? "w" : "w_" + tail), letters, "w").and_then([&](const Pde& q) { return pde_residual(q, value); });
                if (!w) {
                    return w.transform([](const Expr&) { return false; });
                }
                values.emplace_back(tail.empty() ? name : std::string{name} + "_" + tail, *w);
            }
        }
        for (const Expr& f : *equations) {
            if (!zero(substitute_symbols(f, values))) {
                return false;
            }
        }
        return true;
    };
    for (const PointSymmetry& x : *basis | std::views::take(2)) {
        if (is_lie_symmetry(p, x) != Proof::yes || satisfied(x) != true) {
            return "a field of the basis is not a symmetry";
        }
    }
    const auto other = field(s, 1);
    if ((is_lie_symmetry(p, other) == Proof::yes) != satisfied(other)) {
        return "the determining equations and the condition disagree";
    }
    // Affine fields are closed under brackets, and brackets of symmetries are symmetries.
    const auto c = symmetry_algebra(p, *basis);
    if (!c) {
        return "not an algebra";
    }
    for (std::size_t i = 0; i < std::min<std::size_t>(basis->size(), 3); ++i) {
        const auto b = lie_bracket(p, basis->at(i), basis->back());
        std::vector<Expr> terms;
        for (const auto& [k, x] : std::views::zip(c->at(i).back(), *basis)) {
            terms.push_back(Expr::rational(k.numerator(), k.denominator())->mul(x.unknown));
        }
        if (!b || !zero(minus(b->unknown, Expr::sum(terms)))) {
            return "the structure constants";
        }
    }
    return holds(!lie_point_symmetries(p, 5), "degree 5");
}
auto divergences(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto p = make_pde(Expr::integer(0), kPlane);
    if (!p) { return "make_pde gives an error"; }
    const std::vector<std::string> jets{"x", "t", "u", "u_x", "u_t", "u_xx"};
    const Expr first = polynomial(s, jets, 3, 3);
    const Expr second = polynomial(s, jets, 3, 3);
    const auto divergence = [&](const Expr& a, const Expr& b) { return jet_derivative(*p, a, 0).value_or(Expr::symbol("missing")).add(jet_derivative(*p, b, 1).value_or(Expr::symbol("missing"))); };
    const Expr g = divergence(first, second);
    const auto euler = euler_operator(*p, g);
    const auto back = divergence_potential(*p, g);
    if (!euler || !zero(*euler) || !back || !zero(minus(divergence(back->front(), back->back()), g))) {
        return "a divergence";
    }
    const Expr h = polynomial(s, jets, 2, 3);
    const auto obstruction = euler_operator(*p, h);
    const auto potential = divergence_potential(*p, h);
    return holds(obstruction && zero(*obstruction) == potential.has_value(), "the Euler operator decides");
}
auto conserved(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    // u_t + D_x P has the multiplier 1.
    const auto p = make_pde(Expr::integer(0), kPlane);
    if (!p) { return "make_pde gives an error"; }
    const auto flux = jet_derivative(*p, polynomial(s, {"u", "u_x"}, 2, 2), 0);
    const Pde q = with(*p, e("u_t").add(*flux));
    const auto laws = conservation_laws(q, 1, 1);
    if (!laws || laws->empty()) {
        return "the integral of u is conserved";
    }
    for (const auto& l : *laws) {
        const auto jet_derivative_result = jet_derivative(q, l.fluxes.front(), 0);
        const auto jet_derivative_result_2 = jet_derivative(q, l.fluxes.back(), 1);
        if (!jet_derivative_result || !jet_derivative_result_2) { return "jet_derivative gives an error"; }
        if (!zero(minus(jet_derivative_result->add(*jet_derivative_result_2), l.multiplier.mul(q.equation)))) {
            return "a law";
        }
    }
    return fuzz::pass();
}
auto noether(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto p = make_pde(Expr::integer(0), kPlane);
    if (!p) { return "make_pde gives an error"; }
    const Expr l = polynomial(s, {"u", "u_x", "u_t"}, 3, 3);
    const auto shift = PointSymmetry{.variables = {Expr::integer(1), Expr::integer(static_cast<std::int64_t>(s.below(3)))}};
    const auto law = noether_law(*p, l, shift);
    const auto equation = euler_operator(*p, l);
    if (!law || !equation) {
        return "translations";
    }
    const auto jet_derivative_result = jet_derivative(*p, law->fluxes.front(), 0);
    const auto jet_derivative_result_2 = jet_derivative(*p, law->fluxes.back(), 1);
    if (!jet_derivative_result || !jet_derivative_result_2) { return "jet_derivative gives an error"; }
    if (!zero(minus(jet_derivative_result->add(*jet_derivative_result_2), law->multiplier.mul(*equation)))) {
        return "translations";
    }
    // A variational symmetry is a symmetry of the equation.
    const auto x = field(s, 1);
    const bool usable = !zero(*equation) && !derivatives_in(*p, *equation).empty();
    const auto symmetric = usable ? is_lie_symmetry(with(*p, *equation), x) : Result<Proof>{Proof::yes};
    return holds(!noether_law(*p, l, x) || !symmetric || *symmetric != Proof::no, "not a symmetry of the equation");
}
// Each function by itself, so that a slow one is named, then malformed arguments for all.
constexpr std::array<std::string_view, 10> kFunctions{"is_lie_symmetry", "prolongation_coefficient", "determining_equations", "lie_point_symmetries", "lie_bracket", "symmetry_algebra", "divergence_potential", "euler_operator", "conservation_laws", "noether_law"};
auto hostile(std::size_t which, const Expr& f, const Expr& a, std::int64_t k) -> fuzz::Verdict {
    const Pde p{.equation = f.add(e("u_x")), .variables = {"x", "y"}};
    const Pde odd{.equation = f, .variables = {"x", "x"}};
    const PointSymmetry x{.variables = {a, f}, .unknown = f};
    const PointSymmetry small{.variables = {a}};
    const auto n = static_cast<std::size_t>(k);
    switch (which) {
        case 0:
            (void)is_lie_symmetry(p, x);
            break;
        case 1:
            // The seventh derivative of a tower of powers takes seconds, so the orders are 0 to 3 or refused.
            (void)prolongation_coefficient(p, x, {k > 3 && k < 9 ? n % 4 : n, 1});
            break;
        case 2:
            (void)determining_equations(p);
            break;
        case 3:
            (void)lie_point_symmetries(p, 1);
            break;
        case 4:
            (void)lie_bracket(p, x, x);
            break;
        case 5:
            (void)symmetry_algebra(p, std::array{x});
            break;
        case 6:
            (void)divergence_potential(p, f);
            break;
        case 7:
            (void)euler_operator(p, f);
            break;
        case 8:
            (void)conservation_laws(p, 1, 1);
            break;
        case 9:
            (void)noether_law(p, f, x);
            break;
        default:
            break;
    }
    if (which < kFunctions.size()) {
        return fuzz::pass();
    }
    return holds(!apply_prolongation(p, small) && !apply_prolongation(odd, x) && !determining_equations(odd) && !lie_point_symmetries(odd, 1) &&
                     !lie_bracket(p, x, small) && !symmetry_algebra(p, std::array{small}) && !euler_operator(odd, f) && !divergence_potential(odd, f) &&
                     !conservation_laws(odd, 1, 1) && !conservation_laws(p, 5, 0) && !noether_law(p, f, small),
                 "a malformed argument");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    fuzz::Suite suite("fuzz: nimblecas.pde_symmetry", 60);
    suite.function("prolongation_coefficient", homomorphism, seeds)
        .function("apply_prolongation", homomorphism, seeds)
        .function("lie_bracket", homomorphism, seeds)
        .function("is_lie_symmetry", symmetries, seeds)
        .function("determining_equations", symmetries, seeds)
        .function("lie_point_symmetries", symmetries, seeds)
        .function("symmetry_algebra", symmetries, seeds)
        .function("euler_operator", divergences, seeds)
        .function("divergence_potential", divergences, seeds)
        .function("conservation_laws", conserved, seeds)
        .function("noether_law", noether, seeds);
    for (std::size_t which = 0; which <= kFunctions.size(); ++which) {
        suite.law(which < kFunctions.size() ? std::format("any expression: {}", kFunctions.at(which)) : "malformed arguments", [which](const Expr& f, const Expr& a, std::int64_t k) { return hostile(which, f, a, k); }, fuzz::expressions(3), fuzz::expressions(3), fuzz::integers(-3, 9));
    }
    return suite.run();
}
