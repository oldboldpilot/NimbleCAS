// Fuzz tests for nimblecas.gamma_matrices (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The matrices are checked with the products of nimblecas.cmatrix: the relations of the algebra, the equations that define
// A, B, C and the chirality, traces against the diagonal of the product and the sum over pairings, and the Fierz identities
// entry by entry.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.fuzz;
import nimblecas.gamma_matrices;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

using E = CliffordElement<BigRational>;
using C = ComplexMatrix;
using Indices = std::vector<std::size_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto number(std::int64_t re, std::int64_t im = 0) -> Complex { return Complex::make(Rational::from_int(re), Rational::from_int(im)); }

struct Case {
    Signature s;
    Indices indices;
    [[nodiscard]] auto to_string() const -> std::string { return std::format("[p {}, q {}: {}]", s.p, s.q, fuzz::show(indices)); }
};
auto cases(std::size_t most, std::size_t length) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t n = s.below(most) + 1;
        const std::size_t p = s.below(n + 1);
        Case c{{p, n - p, 0}, {}};
        const std::size_t count = s.below(length + 1);
        for (std::size_t k = 0; k < count; ++k) {
            c.indices.push_back(s.below(n) + 1);
        }
        return c;
    }};
}

auto times(const Result<C>& a, const Result<C>& b) -> Result<C> {
    return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
}
auto scaled(const Result<C>& a, const Complex& f) -> Result<C> { return a.and_then([&](const C& m) { return m.scale(f); }); }
auto transposed(const Result<C>& a) -> Result<C> { return a.and_then([](const C& m) { return m.transpose(); }); }
auto adjoint(const Result<C>& a) -> Result<C> { return a.and_then([](const C& m) { return m.adjoint(); }); }
auto conjugated(const Result<C>& a) -> Result<C> { return a.and_then([](const C& m) { return m.conjugate(); }); }
auto trace(const Result<C>& a) -> Result<Complex> {
    return a.and_then([](const C& m) {
        return try_fold(std::views::iota(0UZ, m.rows()), Complex{}, [&](const Complex& sum, std::size_t j) { return sum.add(m.at(j, j)); });
    });
}
auto metric(Signature s, std::size_t a, std::size_t b) -> std::int64_t { return a != b ? 0 : (a <= s.p ? 1 : -1); }

auto relations(const Case& c) -> fuzz::Verdict {
    return GammaMatrices::make(c.s).transform([&](const GammaMatrices& g) -> fuzz::Verdict {
        const auto one = C::identity(g.order());
        for (std::size_t a = 1; a <= g.dimension(); ++a) {
            for (std::size_t b = 1; b <= a; ++b) {
                const auto sum = zip_results(times(g.gamma(a), g.gamma(b)), times(g.gamma(b), g.gamma(a))).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
                if (sum != one.scale(number(2 * metric(c.s, a, b)))) {
                    return "g_a g_b + g_b g_a != 2 g_ab";
                }
            }
            if (adjoint(g.gamma(a)) != scaled(g.gamma(a), number(metric(c.s, a, a)))) {
                return "hermitian or anti-hermitian";
            }
        }
        // The product, one after the other.
        Result<C> product = one;
        for (const std::size_t a : c.indices) {
            product = times(product, g.gamma(a));
        }
        if (g.product(c.indices) != product) {
            return "product";
        }
        if (gamma_trace(c.s, c.indices) != trace(product)) {
            return "gamma_trace";
        }
        if (g.dimension() % 2 == 1) {
            return holds(!chiral_gamma_trace(c.s, c.indices).has_value() && !g.chirality().has_value(), "chirality in odd dimensions");
        }
        const auto chirality = g.chirality();
        if (times(chirality, chirality) != one || adjoint(chirality) != chirality || times(chirality, g.gamma(1)) != scaled(times(g.gamma(1), chirality), number(-1)) ||
            times(chirality, g.gamma(g.dimension())) != scaled(times(g.gamma(g.dimension()), chirality), number(-1))) {
            return "chirality";
        }
        return holds(chiral_gamma_trace(c.s, c.indices) == trace(times(chirality, product)), "chiral_gamma_trace");
    }).value_or("no matrices");
}

auto conjugations(const Case& c) -> fuzz::Verdict {
    return zip_results(GammaMatrices::make(c.s), spinor_kinds(c.s)).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [g, kinds] = parts;
        const auto one = C::identity(g.order());
        const std::int64_t time_sign = c.s.q % 2 == 0 ? 1 : -1;
        const auto a_matrix = g.adjoint_matrix();
        std::size_t found = 0;
        for (const int eta : {1, -1}) {
            const auto conjugation = g.charge_conjugation(eta);
            const auto matrix = conjugation.transform([](const ChargeConjugation& x) { return x.matrix; });
            if (!matrix) {
                if (g.dimension() % 2 == 0 || g.conjugation_matrix(eta).has_value()) {
                    return "no charge conjugation";
                }
                continue;
            }
            ++found;
            const auto epsilon = conjugation.transform([](const ChargeConjugation& x) { return x.epsilon; }).value_or(0);
            const auto b = g.conjugation_matrix(eta);
            if (times(adjoint(matrix), matrix) != one || times(adjoint(b), b) != one || transposed(matrix) != scaled(matrix, number(-epsilon))) {
                return "C or B is not unitary, or C' != -epsilon C";
            }
            if (times(transposed(b), a_matrix) != matrix) {
                return "B' A != C";
            }
            for (std::size_t k = 1; k <= g.dimension(); ++k) {
                const auto gamma = g.gamma(k);
                if (times(transposed(gamma), matrix) != scaled(times(matrix, gamma), number(-eta))) {
                    return "g' C != -eta C g";
                }
                if (times(adjoint(gamma), a_matrix) != scaled(times(a_matrix, gamma), number(time_sign))) {
                    return "g+ A != (-1)^q A g";
                }
                if (times(conjugated(gamma), b) != scaled(times(b, gamma), number(-eta * time_sign))) {
                    return "g* B != -eta (-1)^q B g";
                }
            }
            // Van Proeyen (3.20): B* B = -epsilon eta^q (-1)^(q (q+1) / 2).
            const std::int64_t sign = -epsilon * (c.s.q % 2 == 0 ? 1 : eta) * (c.s.q * (c.s.q + 1) / 2 % 2 == 0 ? 1 : -1);
            if (times(conjugated(b), b) != one.scale(number(sign)) || std::ranges::contains(kinds.majorana, eta) != (sign == 1)) {
                return "B* B";
            }
        }
        // (3.25) and (3.28): p - q modulo 8 and 4.
        const std::size_t period = (c.s.p + 8 - c.s.q % 8) % 8;
        const bool majorana = period == 0 || period == 1 || period == 2 || period == 6 || period == 7;
        return holds(g.signature() == c.s && found == (g.dimension() % 2 == 0 ? 2 : 1) && kinds.majorana.empty() != majorana && kinds.majorana_weyl == (period == 0) &&
                         kinds.symplectic_majorana_weyl == (period == 4),
                     "the kinds of spinors");
    }).value_or("no matrices");
}

auto traces_by_pairings(const Case& c) -> fuzz::Verdict {
    if (c.indices.size() % 2 == 1 || (c.s.p + c.s.q) % 2 == 1) {
        return fuzz::skip();
    }
    return signed_pairings(c.indices.size() / 2).transform([&](const std::vector<SignedPairing>& all) {
        std::int64_t sum = 0;
        for (const SignedPairing& p : all) {
            sum += std::ranges::fold_left(p.pairs, std::int64_t{p.sign}, [&](std::int64_t m, const auto& pair) { return m * metric(c.s, c.indices[pair.first], c.indices[pair.second]); });
        }
        const std::int64_t order = std::int64_t{1} << (c.s.p + c.s.q) / 2;
        return holds(gamma_trace(c.s, c.indices) == number(order * sum), "the trace is not the sum over the pairings");
    }).value_or("no pairings");
}

auto element_of(const CliffordAlgebra& a, const std::vector<std::int64_t>& v, std::size_t shift) -> E {
    std::vector<BigRational> c(a.dimension());
    for (std::size_t m = 0; m < c.size(); ++m) {
        const std::size_t place = (m + shift) % v.size();
        c[m] = whole(v[place]);
    }
    return E::make(a, std::move(c)).value_or(E{});
}

auto isomorphism(const Case& c, const std::vector<std::int64_t>& v) -> fuzz::Verdict {
    return zip_results(GammaMatrices::make(c.s), CliffordAlgebra::make(c.s)).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [g, algebra] = parts;
        const E a = element_of(algebra, v, 0);
        const E b = element_of(algebra, v, 1);
        if (a.multiply(b).and_then([&](const E& p) { return g.to_matrix(p); }) != times(g.to_matrix(a), g.to_matrix(b))) {
            return "the matrix of a product";
        }
        if (g.dimension() % 2 == 1) {
            return holds(!g.from_matrix(C::identity(g.order())).has_value(), "from_matrix in odd dimensions");
        }
        // M = a + i b.
        const auto m = zip_results(g.to_matrix(a), scaled(g.to_matrix(b), number(0, 1))).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
        if (m.and_then([&](const C& x) { return g.from_matrix(x); }) != std::pair{a, b}) {
            return "from_matrix";
        }
        const auto expected = trace(times(g.to_matrix(a), g.to_matrix(b)));
        return holds(slashed_trace(std::vector{a, b}) == expected.and_then([](const Complex& x) {
            return BigRational::make(BigInt::from_i64(x.real().numerator()), BigInt::from_i64(x.real().denominator()));
        }), "slashed_trace");
    }).value_or("no matrices");
}

// The identities themselves, for all entries of small matrices.
auto fierz(std::int64_t dimension, std::int64_t which) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(dimension);
    return zip_results(fierz_matrix(n), GammaMatrices::make({n - n / 2, n / 2, 0})).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [f, g] = parts;
        const std::size_t r = static_cast<std::size_t>(which) % f.size();
        std::vector<std::vector<std::pair<C, C>>> classes(f.size());
        for (std::uint32_t mask = 0; mask < 1U << n; ++mask) {
            const auto size = static_cast<std::size_t>(std::popcount(mask));
            if (size >= f.size()) {
                continue;
            }
            Indices indices;
            for (std::size_t a = 1; a <= n; ++a) {
                if ((mask >> (a - 1) & 1U) != 0) {
                    indices.push_back(a);
                }
            }
            std::ignore = g.product(indices).and_then([](const C& m) { return m.adjoint().transform([&](const C& i) { return std::pair{m, i}; }); }).transform([&](const auto& pair) {
                classes[size].push_back(pair);
                return true;
            });
        }
        const std::size_t order = g.order();
        const auto sum = [&](std::size_t s, std::size_t a, std::size_t b, std::size_t c, std::size_t d) {
            return try_fold(classes[s], Complex{}, [&](const Complex& total, const auto& pair) { return pair.first.at(a, b).multiply(pair.second.at(c, d)).and_then([&](const Complex& t) { return total.add(t); }); });
        };
        for (std::size_t code = 0; code < order * order * order * order; ++code) {
            const std::size_t a = code % order;
            const std::size_t b = code / order % order;
            const std::size_t c = code / order / order % order;
            const std::size_t d = code / order / order / order;
            const auto right = try_fold(std::views::iota(0UZ, f.size()), Complex{}, [&](const Complex& total, std::size_t s) {
                const auto weight = Rational::make(f[r][s].numerator().to_i64().value_or(0), f[r][s].denominator().to_i64().value_or(1));
                return zip_results(sum(s, a, d, c, b), weight).and_then([](const auto& p) { return std::get<0>(p).multiply(Complex::from_real(std::get<1>(p))); }).and_then([&](const Complex& t) { return total.add(t); });
            });
            if (sum(r, a, b, c, d) != right) {
                return "the identity";
            }
        }
        // F F = 1.
        for (std::size_t s = 0; s < f.size(); ++s) {
            BigRational entry;
            for (std::size_t k = 0; k < f.size(); ++k) {
                entry = entry.add(f[r][k].multiply(f[k][s]));
            }
            if (entry != whole(r == s ? 1 : 0)) {
                return "F F != 1";
            }
        }
        return fuzz::pass();
    }).value_or("no answer");
}

auto contractions(const Case& c, std::int64_t r, std::int64_t mask_seed) -> fuzz::Verdict {
    const std::size_t n = c.s.p + c.s.q;
    const std::size_t size = static_cast<std::size_t>(r) % (n + 1);
    const std::uint32_t fixed = static_cast<std::uint32_t>(mask_seed) & ((1U << n) - 1);
    return CliffordAlgebra::make(c.s).transform([&](const CliffordAlgebra& a) -> fuzz::Verdict {
        const E b = E::from_terms(a, {{fixed, whole(1)}}).value_or(E{});
        Result<E> sum = b.scale({});
        for (std::uint32_t m = 0; m < 1U << n; ++m) {
            if (static_cast<std::size_t>(std::popcount(m)) == size) {
                const auto blade = E::from_terms(a, {{m, whole(1)}});
                const auto term = zip_results(blade, blade.and_then([](const E& e) { return e.inverse(); })).and_then([&](const auto& p) {
                    return std::get<0>(p).multiply(b).and_then([&](const E& x) { return x.multiply(std::get<1>(p)); });
                });
                sum = zip_results(sum, term).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
            }
        }
        return holds(contraction_number(n, size, static_cast<std::size_t>(std::popcount(fixed))).and_then([&](std::int64_t k) { return b.scale(whole(k)); }) == sum, "the sum of G_A G_B G_A^-1");
    }).value_or("no algebra");
}

auto space_time(std::int64_t which) -> fuzz::Verdict {
    const auto g = space_time_gammas(static_cast<SpinorBasis>(which));
    if (which > 2) {
        return holds(!g.has_value(), "no basis");
    }
    return g.transform([&](const std::array<C, 5>& m) -> fuzz::Verdict {
        const auto one = C::identity(4);
        for (std::size_t a = 0; a < 4; ++a) {
            for (std::size_t b = 0; b < 4; ++b) {
                const auto sum = zip_results(m[a].multiply(m[b]), m[b].multiply(m[a])).and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
                if (sum != one.scale(number(2 * metric({1, 3, 0}, a + 1, b + 1)))) {
                    return "g_a g_b + g_b g_a";
                }
            }
            if (which == 2 && m[a].conjugate() != m[a].scale(number(-1))) {
                return "a Majorana matrix is not imaginary";
            }
        }
        const auto product = times(times(m[0], m[1]), times(m[2], m[3]));
        return holds(scaled(product, number(0, 1)) == m[4] && m[4].multiply(m[4]) == one, "gamma^5");
    }).value_or("no matrices");
}

}  // namespace

auto main() -> int {
    const auto entries = fuzz::vectors_of(fuzz::integers(-3, 3), 3, 20);
    return fuzz::Suite("nimblecas.gamma_matrices", 60)
        .law("relations", relations, cases(8, 8))
        .law("gamma_trace", relations, cases(6, 8))
        .law("chiral_gamma_trace", relations, cases(6, 8))
        .law("conjugations", conjugations, cases(8, 0))
        .law("spinor_kinds", conjugations, cases(9, 0))
        .law("signed_pairings", traces_by_pairings, cases(4, 8))
        .law("matrices_of_elements", isomorphism, cases(6, 0), entries)
        .law("slashed_trace", isomorphism, cases(5, 0), entries)
        .law("fierz_matrix", fierz, fuzz::integers(1, 5), fuzz::integers(0, 5))
        .law("contraction_number", contractions, cases(7, 0), fuzz::integers(0, 8), fuzz::integers(0, 200))
        .law("space_time_gammas", space_time, fuzz::integers(0, 4))
        .function("contraction_number", contraction_number)
        .function("fierz_matrix", fierz_matrix)
        .function("signed_pairings", signed_pairings)
        .run();
}
