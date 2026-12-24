// Fuzz tests for nimblecas.moment_equations (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.stochastic_calculus;
import nimblecas.moment_equations;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;
using testing::same_values;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

auto holds(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto s(std::string_view name) -> Expr { return Expr::symbol(std::string{name}); }

// The moments of the linear equation, known in closed form, satisfy the equations.
auto linear(std::int64_t a, std::int64_t c, std::int64_t b, std::int64_t d, std::int64_t x0) -> fuzz::Verdict {
    const Expr rate = expr_ratio(2 * a + 1, 3);  // keeps the exponents apart
    const Sde sde{.variables = {"x"}, .drift = {rate * s("x") + n(c)}, .noise = {{n(b) * s("x") + n(d)}}};
    const auto known = linear_sde_moments(rate, n(c), n(b), n(d), n(x0));
    const auto system = moment_equations(sde, 2);
    if (!known || !system || !system->closed) {
        return "refused";
    }
    const std::vector<Expr> values{known->mean, known->variance + known->mean * known->mean};
    for (const auto& [value, derivative] : std::views::zip(values, system->derivatives)) {
        Expr right = derivative;
        for (const auto& [name, m] : std::views::zip(system->names, values)) {
            right = substitute(right, s(name), m);
        }
        if (!same_values(differentiate(value, "t"), right)) {
            return "the known moments do not satisfy " + derivative.to_string();
        }
    }
    const auto matrix = linear_moments(*system);
    if (!matrix) {
        return "not linear";
    }
    Expr last = matrix->constant.back();
    for (const auto& [entry, name] : std::views::zip(matrix->matrix.back(), system->names)) {
        last = last + entry * s(name);
    }
    return holds(same_values(last, system->derivatives.back()), "the matrix");
}

// d/dt E x^p only depends on E of the generator: a drift x^2 y and noise need moments of a normal pair,
// for which E f is found here by integration by parts, E (x - m) f = sum of covariances times E f_i.
auto normal_moment(std::size_t p, std::size_t r, const std::array<Expr, 5>& law) -> Expr {
    const auto& [mx, my, xx, xy, yy] = law;
    if (p == 0 && r == 0) {
        return n(1);
    }
    const auto k = [](std::size_t v) { return n(static_cast<std::int64_t>(v)); };
    if (p > 0) {
        Expr out = mx * normal_moment(p - 1, r, law);
        out = p > 1 ? out + k(p - 1) * xx * normal_moment(p - 2, r, law) : out;
        return r > 0 ? out + k(r) * xy * normal_moment(p - 1, r - 1, law) : out;
    }
    const Expr out = my * normal_moment(0, r - 1, law);
    return r > 1 ? out + k(r - 1) * yy * normal_moment(0, r - 2, law) : out;
}
auto gaussian_closure(std::int64_t p, std::int64_t r, const std::vector<std::int64_t>& v) -> fuzz::Verdict {
    const std::array<Expr, 5> law{n(v.at(0)), n(v.at(1)), n(v.at(2)), n(v.at(3)), n(v.at(4))};
    const auto power = [](std::string_view name, std::int64_t k) { return Expr::power(s(name), n(k)); };
    const Sde sde{.variables = {"x", "y"}, .drift = {power("x", p) * power("y", r), n(0)}, .noise = {{n(0)}, {n(1)}}};
    const auto system = moment_equations(sde, 2, MomentClosure::zero_cumulants);
    if (!system) {
        return "refused";
    }
    Expr rate = system->derivatives.front();  // d/dt E x
    for (const auto& [name, i, j] : std::vector<std::tuple<std::string, std::size_t, std::size_t>>{
             {"m_1_0", 1, 0}, {"m_0_1", 0, 1}, {"m_2_0", 2, 0}, {"m_1_1", 1, 1}, {"m_0_2", 0, 2}}) {
        rate = substitute(rate, s(name), normal_moment(i, j, law));
    }
    const auto powers = std::pair{static_cast<std::size_t>(p), static_cast<std::size_t>(r)};
    return holds(system->closed == (p + r <= 1) && same_values(rate, normal_moment(powers.first, powers.second, law)),
                 "the moment of a normal law");
}
// The two relations are inverse to each other.
auto relations(const std::vector<std::int64_t>& index) -> fuzz::Verdict {
    MomentIndex p;
    std::ranges::transform(index, std::back_inserter(p), [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto total = std::ranges::fold_left(p, std::size_t{0}, std::plus{});
    const auto k = cumulant_from_moments(p);
    if (total == 0 || total > 12) {
        return holds(!k && !moment_from_cumulants(p), "a value for a bad index");
    }
    if (!k) {
        return "refused";
    }
    // Every moment in the cumulant computed from numbers for the cumulants gives the number of this cumulant.
    const auto number_of = [](const std::string& cumulant) {
        std::int64_t v = 7;
        std::ranges::for_each(cumulant, [&](char c) { v = (31 * v + c) % 11; });
        return std::optional{BigRational::from_int(v - 5)};
    };
    bool names_agree = true;
    std::map<std::string, std::optional<BigRational>> moments;  // each is asked for by many terms
    const auto back = fuzz::exact_value(*k, [&](const std::string& name) {
        const auto [place, fresh] = moments.try_emplace(name);
        if (fresh) {
            MomentIndex q;
            for (const auto part : name | std::views::drop(2) | std::views::split('_')) {
                q.push_back(static_cast<std::size_t>(std::stoul(std::string{part.begin(), part.end()})));
            }
            names_agree = names_agree && moment_name(q) == name;
            if (const auto moment = moment_from_cumulants(q)) {
                place->second = fuzz::exact_value(*moment, number_of);
            }
        }
        return place->second;
    });
    return holds(names_agree && back && back == number_of("k" + moment_name(p).substr(1)), "not the inverse");
}
auto closure_of(std::int64_t order, std::int64_t which) -> fuzz::Verdict {
    const Sde sde{.variables = {"x"}, .drift = {s("x") - Expr::power(s("x"), n(3))}, .noise = {{n(1)}}};
    const auto closure = std::array{MomentClosure::none, MomentClosure::zero_moments, MomentClosure::zero_cumulants,
                                    MomentClosure::lognormal}.at(static_cast<std::size_t>(which));
    const auto system = moment_equations(sde, static_cast<std::size_t>(order), closure);
    const bool good = order >= 1 && order <= 12 && (which == 1 || which == 2 || (which == 3 && order == 2));
    return holds(system.has_value() == good && (!system || (!system->closed && system->names.size() == static_cast<std::size_t>(order))),
                 "which closures exist");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-3, 3);
    const auto indices = fuzz::Arbitrary<std::vector<std::size_t>>::make();
    return fuzz::Suite("fuzz: nimblecas.moment_equations", 60)
        .function("moment_equations", closure_of, fuzz::integers(0, 14), fuzz::integers(0, 3))
        .function("moment_name", [](const std::vector<std::size_t>& p) { return moment_name(p); }, indices)
        .function("cumulant_from_moments", [](const std::vector<std::size_t>& p) { return cumulant_from_moments(p); }, indices)
        .function("moment_from_cumulants", [](const std::vector<std::size_t>& p) { return moment_from_cumulants(p); }, indices)
        .function("linear_moments",
                  [](const Expr& a, const Expr& b) { return linear_moments({.moments = {}, .names = {"x", "y"}, .derivatives = {a, b}}); },
                  fuzz::Arbitrary<Expr>::make(), fuzz::Arbitrary<Expr>::make())
        .law("moment_equations, linear_moments: known solutions", linear, small, small, small, small, small)
        .law("moment_equations: the Gaussian closure", gaussian_closure, fuzz::integers(0, 3), fuzz::integers(0, 3),
             fuzz::vectors_of(small, 5, 5))
        .law("cumulant_from_moments, moment_from_cumulants, moment_name", relations, fuzz::vectors_of(fuzz::integers(0, 3), 1, 3))
        .run();
}
