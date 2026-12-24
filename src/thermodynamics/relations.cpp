// The symbolic relations of nimblecas.thermodynamics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.thermodynamics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.tensor_algebra.zero;

namespace nimblecas {
namespace {

auto symbol(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }
auto times(std::vector<Expr> factors) -> Expr { return Expr::product(std::move(factors)); }
auto plus(std::vector<Expr> terms) -> Expr { return Expr::sum(std::move(terms)); }
auto negative(const Expr& e) -> Expr { return times({Expr::integer(-1), e}); }
auto over(const Expr& a, const Expr& b) -> Expr { return times({a, Expr::power(b, Expr::integer(-1))}); }
auto vanishes(const Expr& e) -> bool { return prove_zero(e).value_or(Proof::undecided) == Proof::yes; }

// The derivatives with respect to T at constant P, and to P at constant T.
struct Slopes {
    Expr by_temperature = Expr::integer(0);
    Expr by_pressure = Expr::integer(0);
};
auto slopes(StateVariable x) -> Result<Slopes> {
    const Expr p = symbol("P");
    const Expr v = symbol("V");
    const Expr t = symbol("T");
    const Expr s = symbol("S");
    const Expr cp = symbol("C_P");
    const Slopes volume{times({symbol("alpha"), v}), negative(times({symbol("kappa"), v}))};
    const Slopes entropy{over(cp, t), negative(times({symbol("alpha"), v}))};
    // a dS + b dV + c dT + e dP
    const auto along = [&](const Expr& a, const Expr& b, const Expr& c, const Expr& e) {
        return Slopes{plus({times({a, entropy.by_temperature}), times({b, volume.by_temperature}), c}), plus({times({a, entropy.by_pressure}), times({b, volume.by_pressure}), e})};
    };
    const Expr zero = Expr::integer(0);
    const Expr one = Expr::integer(1);
    switch (x) {
        case StateVariable::pressure:
            return along(zero, zero, zero, one);
        case StateVariable::volume:
            return volume;
        case StateVariable::temperature:
            return along(zero, zero, one, zero);
        case StateVariable::entropy:
            return entropy;
        case StateVariable::internal_energy:
            return along(t, negative(p), zero, zero);
        case StateVariable::enthalpy:
            return along(t, zero, zero, v);
        case StateVariable::helmholtz:
            return along(zero, negative(p), negative(s), zero);
        case StateVariable::gibbs:
            return along(zero, zero, negative(s), v);
    }
    return make_error<Slopes>(MathError::domain_error);
}

auto good_pairs(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> bool {
    std::set<std::string> names{"U"};
    const bool distinct = std::ranges::all_of(pairs, [&](const ConjugatePair& p) {
        return !p.displacement.empty() && !p.force.empty() && names.insert(p.displacement).second && names.insert(p.force).second;
    });
    std::set<std::size_t> seen;
    return !pairs.empty() && distinct && std::ranges::all_of(exchanged, [&](std::size_t i) { return i < pairs.size() && seen.insert(i).second; });
}
// One natural variable of a potential with its conjugate: d(potential) has the term sign * conjugate d(natural).
struct NaturalPair {
    std::string natural;
    std::string conjugate;
    int sign = 1;
};
auto natural_pairs(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> std::vector<NaturalPair> {
    std::vector<NaturalPair> out;
    for (std::size_t i = 0; const auto& [displacement, force, negated] : pairs) {
        const int sign = negated ? -1 : 1;
        const bool turned = std::ranges::contains(exchanged, i++);
        out.push_back(turned ? NaturalPair{force, displacement, -sign} : NaturalPair{displacement, force, sign});
    }
    return out;
}

auto slope(const Expr& e, std::string_view x) -> Result<Expr> { return differentiate(e, x).and_then([](const Expr& d) { return simplify(d); }); }
// The pressure and the entropy of a Helmholtz energy, with their derivatives.
struct EquationsOfState {
    Expr p = Expr::integer(0);
    Expr s = Expr::integer(0);
    Expr p_v = Expr::integer(0);
    Expr p_t = Expr::integer(0);
    Expr s_t = Expr::integer(0);
};
auto equations_of_state(const Expr& f) -> Result<EquationsOfState> {
    EquationsOfState out;
    const auto fall = [&](std::string_view x, Expr& to) { return slope(f, x).and_then([](const Expr& d) { return simplify(negative(d)); }).transform(assign_to(to)); };
    return fall("V", out.p)
        .and_then([&] { return fall("T", out.s); })
        .and_then([&] { return slope(out.p, "V").transform(assign_to(out.p_v)); })
        .and_then([&] { return slope(out.p, "T").transform(assign_to(out.p_t)); })
        .and_then([&] { return slope(out.s, "T").transform(assign_to(out.s_t)); })
        .transform([&] { return std::move(out); })
        .transform_error([](MathError) { return MathError::not_implemented; });
}

}  // namespace

auto thermodynamic_derivative(StateVariable of, StateVariable by, StateVariable fixed) -> Result<Expr> {
    if (by == fixed) {
        return make_error<Expr>(MathError::domain_error);
    }
    return zip_results(slopes(of), slopes(by), slopes(fixed)).and_then(unpacked([&](const Slopes& a, const Slopes& b, const Slopes& c) -> Result<Expr> {
        const auto jacobian = [&](const Slopes& x) { return plus({times({x.by_temperature, c.by_pressure}), negative(times({x.by_pressure, c.by_temperature}))}); };
        const Expr above = jacobian(a);
        if (vanishes(above)) {
            return Expr::integer(0);
        }
        return of == by ? Result<Expr>{Expr::integer(1)} : simplify(over(above, jacobian(b)));
    }));
}

auto legendre_potential(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> Result<ThermodynamicPotential> {
    if (!good_pairs(pairs, exchanged)) {
        return make_error<ThermodynamicPotential>(MathError::domain_error);
    }
    std::vector<Expr> terms{symbol("U")};
    for (std::size_t i = 0; const auto& [displacement, force, negated] : pairs) {
        if (std::ranges::contains(exchanged, i++)) {
            const Expr product = times({symbol(force), symbol(displacement)});
            terms.push_back(negated ? product : negative(product));
        }
    }
    ThermodynamicPotential out{.definition = plus(std::move(terms))};
    for (const auto& [natural, conjugate, sign] : natural_pairs(pairs, exchanged)) {
        out.natural.push_back(natural);
        out.slopes.push_back(sign > 0 ? symbol(conjugate) : negative(symbol(conjugate)));
    }
    return out;
}

auto maxwell_relations(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> Result<std::vector<MaxwellRelation>> {
    using Out = std::vector<MaxwellRelation>;
    if (!good_pairs(pairs, exchanged)) {
        return make_error<Out>(MathError::domain_error);
    }
    Out out;
    const auto natural = natural_pairs(pairs, exchanged);
    for (std::size_t i = 0; const NaturalPair& a : natural) {
        for (const NaturalPair& b : natural | std::views::drop(++i)) {
            out.push_back({.first = a.conjugate, .second = b.natural, .sign = a.sign * b.sign, .third = b.conjugate, .fourth = a.natural});
        }
    }
    return out;
}

auto helmholtz_properties(const Expr& f) -> Result<HelmholtzProperties> {
    using Out = HelmholtzProperties;
    const Expr t = symbol("T");
    const Expr v = symbol("V");
    return equations_of_state(f).and_then([&](const EquationsOfState& e) -> Result<Out> {
        if (vanishes(e.p_v)) {
            return make_error<Out>(MathError::domain_error);
        }
        const Expr energy = plus({f, times({t, e.s})});
        const Expr work = times({e.p, v});
        const Expr cv = times({t, e.s_t});
        const Expr cp = plus({cv, negative(over(times({t, Expr::power(e.p_t, Expr::integer(2))}), e.p_v))});
        const Expr growth = negative(over(e.p_t, e.p_v));  // (dV/dT)_P
        Out out{.pressure = e.p, .entropy = e.s};
        const std::initializer_list<std::pair<std::reference_wrapper<Expr>, Expr>> rest{
            {out.internal_energy, energy},
            {out.enthalpy, plus({energy, work})},
            {out.gibbs, plus({f, work})},
            {out.heat_capacity_volume, cv},
            {out.heat_capacity_pressure, cp},
            {out.expansion, over(growth, v)},
            {out.compressibility, negative(over(Expr::integer(1), times({v, e.p_v})))},
            {out.joule_thomson, over(plus({times({t, growth}), negative(v)}), cp)}};
        return try_for_each(rest, [](const auto& entry) { return simplify(entry.second).transform(assign_to(entry.first.get())); }).and_then([&]() -> Result<Out> {
            // A heat capacity C_P of zero leaves no Joule-Thomson coefficient.
            return vanishes(out.heat_capacity_pressure) ? make_error<Out>(MathError::domain_error) : Result<Out>{std::move(out)};
        });
    });
}

}  // namespace nimblecas
