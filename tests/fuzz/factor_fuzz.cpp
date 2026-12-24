// Fuzz tests for nimblecas.factor (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is construction: a product of polynomials irreducible by Eisenstein's criterion,
// a cyclotomic argument or a negative discriminant must be factored back into exactly those.

import std;
import nimblecas.core;
import nimblecas.factor;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto poly(std::initializer_list<std::int64_t> c) -> RationalPoly {
    std::vector<Rational> out;
    for (const std::int64_t v : c) {
        out.push_back(Rational::from_int(v));
    }
    return RationalPoly::from_coeffs(std::move(out));
}

// Irreducible over Q, primitive, with a positive leading coefficient.
auto irreducibles() -> const std::vector<RationalPoly>& {
    static const std::vector<RationalPoly> list{
        poly({0, 1}),            poly({-1, 1}),           poly({3, 2}),
        poly({-5, 3}),           poly({-2, 0, 1}),        poly({1, 1, 1}),
        poly({1, 0, 1}),         poly({5, -3, 7}),        poly({-2, 0, 0, 1}),
        poly({3, 3, 0, 1}),      poly({1, 0, 0, 0, 1}),   poly({1, 1, 1, 1, 1}),
        poly({2, 2, 0, 0, 0, 1}), poly({1000003, 0, 1}), poly({-999983, 1000003})};
    return list;
}

using Factors = std::vector<std::pair<RationalPoly, std::int64_t>>;

auto counted(const Factors& f) -> std::map<std::string, std::int64_t> {
    std::map<std::string, std::int64_t> out;
    for (const auto& [g, m] : f) {
        out[g.to_string()] += m;
    }
    return out;
}

auto planted(const std::vector<std::int64_t>& picks, const Rational& lead) -> fuzz::Verdict {
    if (lead.is_zero()) {
        return fuzz::skip();
    }
    Result<RationalPoly> product = RationalPoly::constant(lead);
    std::map<std::string, std::int64_t> expected;
    for (const std::int64_t i : picks) {
        const RationalPoly& g = irreducibles().at(static_cast<std::size_t>(i));
        product = product->multiply(g);
        if (!product) {
            return fuzz::skip();
        }
        ++expected[g.to_string()];
    }
    const auto found = factor_over_Q_int64(*product);
    if (!found) {
        // Only a factor outside int64 may be refused, and every planted one is inside.
        return found == std::unexpected(MathError::not_implemented) && product->degree() > 64
                   ? fuzz::skip()
                   : fuzz::Verdict{std::format("refused {}: {}", product->to_string(),
                                               to_string_view(found.error()))};
    }
    return holds(counted(*found) == expected && found->size() == expected.size(),
                 std::format("wrong factors of {}", product->to_string()));
}

// The factors multiply back to p, up to the constant.
auto reassembles(const RationalPoly& p) -> fuzz::Verdict {
    const auto found = factor_over_Q_int64(p);
    if (!found) {
        return p.is_zero() ? holds(found == std::unexpected(MathError::domain_error), "zero")
                           : fuzz::skip();
    }
    Result<RationalPoly> product = RationalPoly::from_coeffs({Rational::from_int(1)});
    for (const auto& [g, m] : *found) {
        if (g.degree() < 1 || m < 1 || g.leading_coefficient().numerator() < 0) {
            return "a factor out of form";
        }
        for (std::int64_t i = 0; i < m && product; ++i) {
            product = product->multiply(g);
        }
    }
    if (!product) {
        return fuzz::skip();
    }
    if (p.degree() < 1) {
        return holds(found->empty(), "factors of a constant");
    }
    const auto a = product->monic();
    const auto b = p.monic();
    if (!a || !b) {
        return fuzz::skip();
    }
    return holds(a->is_equal(*b), std::format("the factors of {} do not multiply back",
                                              p.to_string()));
}

// The result as text, so that two calls can be compared.
auto factor_text(const RationalPoly& p) -> Result<std::map<std::string, std::int64_t>> {
    return factor_over_Q_int64(p).transform(counted);
}

}  // namespace

auto main() -> int {
    const auto picks = fuzz::vectors_of(fuzz::integers(0, 14), 0, 4);
    const auto polys = fuzz::Arbitrary<RationalPoly>::make();
    const auto small = fuzz::rational_polys(6, fuzz::small_rationals(9));
    const auto any = fuzz::mixed(small, polys, 0.4);
    // Coefficients whose divisors take billions of trial divisions, or number in the thousands.
    const auto huge = fuzz::mapped(
        fuzz::vectors_of(fuzz::one_of(std::vector<std::int64_t>{
                             1, -1, 0, 2, 720720, 963761198400, 9223372036854775783,
                             std::numeric_limits<std::int64_t>::max(),
                             std::numeric_limits<std::int64_t>::min()}),
                         3, 7),
        [](const std::vector<std::int64_t>& c) {
            std::vector<Rational> out;
            for (const std::int64_t v : c) {
                out.push_back(Rational::from_int(v));
            }
            return RationalPoly::from_coeffs(std::move(out));
        });
    return fuzz::Suite("fuzz: nimblecas.factor", 150)
        .function("factor_over_Q_int64", factor_text, any)
        .law("planted", planted, picks, fuzz::small_rationals(5))
        .law("reassembles", reassembles, any)
        .law("huge_coefficients", reassembles, huge)
        .run();
}
