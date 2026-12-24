// Fuzz tests for nimblecas.weyl_algebra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Operators are pinned by their action on polynomials, computed here term by term: a product acts as one after the other. The
// maps are checked by what they do to products and generators.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.weyl_algebra;

using namespace nimblecas;

namespace {

using W = WeylOperator;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Case {
    W p;
    W q;
    PolynomialTerms f;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[{} | {} | {}]", p.to_string(), q.to_string(), fuzz::show(f)); }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        const std::size_t n = s.below(3) + 1;
        const auto exponents = [&] {
            std::vector<std::uint32_t> e(n);
            std::ranges::generate(e, [&] { return static_cast<std::uint32_t>(s.below(4)); });
            return e;
        };
        const auto number = [&] {
            const auto a = static_cast<std::int64_t>(s.below(9)) - 4;
            const auto b = static_cast<std::int64_t>(s.below(3)) + 1;
            return BigRational::make(BigInt::from_i64(a), BigInt::from_i64(b)).value_or(BigRational{});
        };
        const auto draw = [&] {
            W::Terms terms;
            const std::uint64_t count = s.below(4);
            for (std::uint64_t k = 0; k < count; ++k) {
                auto x = exponents();
                auto d = exponents();
                terms.insert_or_assign(W::Monomial{std::move(x), std::move(d)}, number());
            }
            return W::make(n, std::move(terms)).value_or(W{});
        };
        W p = draw();
        W q = draw();
        PolynomialTerms f;
        for (int k = 0; k < 3; ++k) {
            auto e = exponents();
            f.insert_or_assign(std::move(e), number());
        }
        std::erase_if(f, [](const auto& t) { return t.second.is_zero(); });
        return Case{std::move(p), std::move(q), std::move(f)};
    }};
}

// c x^a d^b on x^e: the falling factorials.
auto action(const W& p, const PolynomialTerms& f) -> PolynomialTerms {
    PolynomialTerms out;
    for (const auto& [m, c] : p.terms()) {
        for (const auto& [e, v] : f) {
            BigRational value = c.multiply(v);
            std::vector<std::uint32_t> to = e;
            for (std::size_t i = 0; i < e.size(); ++i) {
                for (std::uint32_t k = 0; k < m.d[i]; ++k) {
                    value = value.multiply(BigRational::from_int(std::int64_t{to[i]}));
                    to[i] -= to[i] == 0 ? 0 : 1;
                }
                to[i] += m.x[i];
            }
            out[to] = out[to].add(value);
        }
    }
    std::erase_if(out, [](const auto& t) { return t.second.is_zero(); });
    return out;
}
auto times(const Result<W>& a, const Result<W>& b) -> Result<W> { return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }); }

auto products(const Case& c) -> fuzz::Verdict {
    if (c.p.apply_to(c.f) != action(c.p, c.f)) {
        return "the action";
    }
    const auto pq = c.p.multiply(c.q);
    if (pq.transform([&](const W& w) { return action(w, c.f); }) != action(c.p, action(c.q, c.f))) {
        return "a product acts as one after the other";
    }
    if (c.p.add(c.q).transform([&](const W& w) { return action(w, c.f); }) != c.p.add(c.q).and_then([&](const W& w) { return w.apply_to(c.f); }) || c.p.add(c.q).and_then([&](const W& w) { return w.subtract(c.q); }) != c.p) {
        return "a sum";
    }
    if (times(pq, c.p) != times(c.p, c.q.multiply(c.p))) {
        return "not associative";
    }
    if (c.p.commutator(c.q) != zip_results(pq, c.q.multiply(c.p)).and_then([](const auto& f) { return std::get<0>(f).subtract(std::get<1>(f)); }) || c.p.pow(3) != times(times(c.p, c.p), c.p)) {
        return "the commutator or a power";
    }
    // No zero divisors: degrees add up.
    const auto sum = [](std::optional<std::uint32_t> a, std::optional<std::uint32_t> b) { return a && b ? std::optional{*a + *b} : std::nullopt; };
    return holds(pq.transform([&](const W& w) { return w.order() == sum(c.p.order(), c.q.order()) && w.bernstein_degree() == sum(c.p.bernstein_degree(), c.q.bernstein_degree()); }) == true, "the degree of a product");
}

auto maps(const Case& c) -> fuzz::Verdict {
    const auto adjoint = [](const Result<W>& w) { return w.and_then([](const W& p) { return p.adjoint(); }); };
    const auto fourier = [](const Result<W>& w) { return w.and_then([](const W& p) { return p.fourier(); }); };
    const auto pq = c.p.multiply(c.q);
    if (adjoint(pq) != times(c.q.adjoint(), c.p.adjoint()) || adjoint(c.p.adjoint()) != c.p) {
        return "the adjoint reverses products and is its own inverse";
    }
    if (fourier(pq) != times(c.p.fourier(), c.q.fourier()) || fourier(fourier(fourier(c.p.fourier()))) != c.p) {
        return "the transform keeps products and has the order 4";
    }
    const std::size_t n = c.p.variables();
    const auto minus = [](const Result<W>& w) { return w.transform([](const W& p) { return p.scale(BigRational::from_int(-1)); }); };
    for (std::size_t k = 1; k <= n; ++k) {
        const auto x = W::position(n, k);
        const auto d = W::derivative(n, k);
        if (adjoint(x) != x || adjoint(d) != minus(d) || fourier(x) != d || fourier(d) != minus(x)) {
            return "the maps on generators";
        }
        if (zip_results(d, x).and_then([](const auto& p) { return std::get<0>(p).commutator(std::get<1>(p)); }) != W::constant(n, BigRational::from_int(1))) {
            return "d x - x d != 1";
        }
    }
    return holds(!W::position(n, n + 1).has_value() && !W::derivative(n, 0).has_value() && c.p.is_zero() == (c.p.to_string() == "0"), "generators that are not there");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("nimblecas.weyl_algebra", 100)
        .law("products_and_action", products, cases())
        .law("adjoint_and_fourier", maps, cases())
        .run();
}
