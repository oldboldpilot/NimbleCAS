// Fuzz tests for nimblecas.clifford_blades (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Blades are drawn as outer products of random vectors. The dimensions of join and meet add up, their spaces contain what
// they should, and projections are checked with the form.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_blades;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using E = CliffordElement<BigRational>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

struct Case {
    E a;  // blades
    E b;
    E v;  // a vector
    E x;  // any element
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[form {}: {} | {} | {} | {}]", fuzz::show(a.algebra().form()), a.to_string(), b.to_string(), v.to_string(), x.to_string());
    }
};
auto cases(std::size_t most) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = s.below(most) + 1;
        const std::uint64_t kind = s.below(3);
        std::vector<std::vector<BigRational>> g(n, std::vector<BigRational>(n));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                const auto v = static_cast<std::int64_t>(s.below(5)) - 2;
                g[i][j] = g[j][i] = whole(i == j ? (kind == 0 ? 1 : v) : (kind == 2 ? v : 0));
            }
        }
        const CliffordAlgebra algebra = CliffordAlgebra::from_form(std::move(g)).value_or(CliffordAlgebra{});
        const auto vector = [&] {
            std::vector<BigRational> c(n);
            std::ranges::generate(c, [&] { return whole(static_cast<std::int64_t>(s.below(5)) - 2); });
            return E::vector(algebra, c).value_or(E{});
        };
        const E shared = vector();
        const auto blade = [&](bool share) {
            Result<E> out = E::scalar(algebra, whole(static_cast<std::int64_t>(s.below(3)) + 1));
            const std::uint64_t count = s.below(n + 1);
            for (std::uint64_t k = 0; k < count; ++k) {
                const E next = share && k == 0 ? shared : vector();
                const auto product = out.and_then([&](const E& e) { return e.outer(next); });
                out = product.transform(&E::is_zero) == false ? product : out;
            }
            return out.value_or(E{});
        };
        const bool share = s.chance(0.5);
        E a = blade(share);
        E b = blade(share);
        E v = vector();
        std::vector<BigRational> c(algebra.dimension());
        std::ranges::generate(c, [&] { return whole(static_cast<std::int64_t>(s.below(5)) - 2); });
        E x = E::make(algebra, std::move(c)).value_or(E{});
        return Case{std::move(a), std::move(b), std::move(v), std::move(x)};
    }};
}
auto grade(const Result<E>& e) -> std::size_t {
    return e.transform([](const E& v) { return v.grades().size() == 1 ? v.grades().front() : 99; }).value_or(98);
}
auto wedge(const Result<E>& a, const Result<E>& b) -> Result<E> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); });
}
// Whether the space of a lies in that of b.
auto inside(const Result<E>& a, const Result<E>& b) -> bool {
    return a.and_then(blade_space).transform([&](const auto& vectors) {
        return std::ranges::all_of(vectors, [&](const auto& v) {
            return b.and_then([&](const E& e) { return wedge(E::vector(e.algebra(), v), e); }).transform(&E::is_zero) == true;
        });
    }) == true;
}

auto factors(const Case& c) -> fuzz::Verdict {
    if (!is_blade(c.a)) {
        return "an outer product of vectors is a blade";
    }
    const auto f = blade_factors(c.a);
    const auto o = orthogonal_blade_factors(c.a);
    const auto space = blade_space(c.a);
    const auto back = space.and_then([&](const auto& v) { return blade_of_space(c.a.algebra(), v); });
    if (!inside(back, c.a) || !inside(c.a, back)) {
        return "the space";
    }
    if (grade(c.a) == 0) {
        return holds(!f.has_value() && !o.has_value(), "factors of a number");
    }
    const auto product = [&](const Result<std::vector<E>>& all, bool outer) {
        return all.and_then([&](const std::vector<E>& v) {
            return try_fold(v | std::views::drop(1), v.front(), [&](const E& p, const E& e) { return outer ? p.outer(e) : p.multiply(e); });
        });
    };
    return holds(product(f, true) == c.a && product(o, true) == c.a && product(o, false) == c.a, "the product of the factors");
}

// For bivectors B ^ B = 0 says the same.
auto bivectors(const Case& c) -> fuzz::Verdict {
    const auto b = c.x.grade(2);
    const bool simple = wedge(b, b).transform(&E::is_zero) == true && b.transform(&E::is_zero) == false;
    return holds(b.transform(is_blade) == simple, "is_blade of a bivector");
}

auto lattice(const Case& c) -> fuzz::Verdict {
    const auto join = blade_join(c.a, c.b);
    const auto meet = blade_meet(c.a, c.b);
    if (grade(join) + grade(meet) != grade(c.a) + grade(c.b)) {
        return "the dimensions";
    }
    if (!inside(c.a, join) || !inside(c.b, join) || !inside(meet, c.a) || !inside(meet, c.b)) {
        return "the spaces";
    }
    if (join != blade_join(c.b, c.a) || meet != blade_meet(c.b, c.a)) {
        return "not symmetric";
    }
    const auto starts_with_one = [](const E& e) {
        const auto first = std::ranges::find_if(e.coefficients(), [](const BigRational& v) { return !v.is_zero(); });
        return first != e.coefficients().end() && *first == whole(1);
    };
    if (join.transform(starts_with_one) != true || meet.transform(starts_with_one) != true) {
        return "the first coefficient is not 1";
    }
    // Where the two span the space, the regressive product is a multiple of the meet.
    const auto r = c.a.regressive(c.b);
    return holds(grade(join) != c.a.algebra().generators() || (inside(r, meet) && grade(r) == grade(meet)), "the regressive product");
}

auto projections(const Case& c) -> fuzz::Verdict {
    const auto p = project_onto_blade(c.v, c.a);
    if (c.a.multiply(c.a).transform(&E::is_zero) == true) {
        return holds(p == std::unexpected(MathError::division_by_zero), "a projection onto a null blade");
    }
    if (wedge(p, c.a).transform(&E::is_zero) != true) {
        return "the projection is not in the space";
    }
    // The rest is orthogonal: its contraction with the blade is 0.
    const auto rest = reject_from_blade(c.v, c.a);
    if (rest.and_then([&](const E& e) { return e.left_contraction(c.a); }).transform(&E::is_zero) != true) {
        return "the rejection is not orthogonal";
    }
    if (p.and_then([&](const E& e) { return project_onto_blade(e, c.a); }) != p) {
        return "projected twice";
    }
    const auto mirrored = [&](const Result<E>& e) { return e.and_then([&](const E& x) { return reflect_in_blade(x, c.a); }); };
    if (mirrored(mirrored(c.x)) != c.x || mirrored(c.x.multiply(c.x)) != mirrored(c.x).and_then([](const E& e) { return e.multiply(e); })) {
        return "the reflection is no automorphism of order 2";
    }
    return holds(mirrored(c.v) == zip_results(p, rest).and_then([](const auto& s) { return std::get<0>(s).subtract(std::get<1>(s)); }),
                 "the reflection of a vector");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.clifford_blades", 100)
        .law("is_blade", bivectors, cases(6))
        .law("blade_factors", factors, cases(6))
        .law("orthogonal_blade_factors", factors, cases(5))
        .law("blade_space", factors, cases(5))
        .law("blade_of_space", factors, cases(5))
        .law("blade_join", lattice, cases(6))
        .law("blade_meet", lattice, cases(6))
        .law("project_onto_blade", projections, cases(5))
        .law("reject_from_blade", projections, cases(5))
        .law("reflect_in_blade", projections, cases(4))
        .run();
}
