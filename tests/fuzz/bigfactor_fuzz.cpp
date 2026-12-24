// Fuzz tests for nimblecas.bigfactor (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference is construction: a product of polynomials irreducible by Eisenstein's criterion,
// a cyclotomic argument or a negative discriminant must be factored back into exactly those.

import std;
import nimblecas.core;
import nimblecas.bigfactor;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const std::int64_t v : c) {
        out.push_back(BigRational::from_int(v));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

// Irreducible over Q, primitive, with a positive leading coefficient. The last two are
// Eisenstein at 2 and have coefficients near 10^18 and 10^40.
auto irreducibles() -> const std::vector<BigRationalPoly>& {
    static const std::vector<BigRationalPoly> list{
        poly({0, 1}),
        poly({-1, 1}),
        poly({3, 2}),
        poly({-5, 3}),
        poly({-2, 0, 1}),
        poly({1, 1, 1}),
        poly({1, 0, 1}),
        poly({5, -3, 7}),
        poly({-2, 0, 0, 1}),
        poly({3, 3, 0, 1}),
        poly({1, 0, 0, 0, 1}),
        poly({1, 1, 1, 1, 1}),
        poly({2, 2, 0, 0, 0, 1}),
        poly({-999983, 1000003}),
        poly({1000000000000000006, 2, 0, 1}),
        BigRationalPoly::from_coeffs(
            {BigRational::from_bigint(BigInt::from_u64(10).pow(40).add(BigInt::from_u64(2))),
             BigRational::from_int(1)})};
    return list;
}

using Factors = std::vector<std::pair<BigRationalPoly, std::int64_t>>;
using Text = std::map<std::string, std::int64_t>;

auto counted(const Factors& f) -> Text {
    Text out;
    for (const auto& [g, m] : f) {
        out[g.to_string()] += m;
    }
    return out;
}

auto factor_text(const BigRationalPoly& p) -> Result<Text> {
    return factor_over_Q(p).transform(counted);
}

auto planted(const std::vector<std::int64_t>& picks, const BigRational& lead) -> fuzz::Verdict {
    if (lead.is_zero()) {
        return fuzz::skip();
    }
    BigRationalPoly product = BigRationalPoly::constant(lead);
    Text expected;
    for (const std::int64_t i : picks) {
        const BigRationalPoly& g = irreducibles().at(static_cast<std::size_t>(i));
        product = product.multiply(g);
        ++expected[g.to_string()];
    }
    const auto found = factor_over_Q(product);
    if (!found) {
        return std::format("refused {}: {}", product.to_string(), to_string_view(found.error()));
    }
    return holds(counted(*found) == expected && found->size() == expected.size(),
                 std::format("wrong factors of {}", product.to_string()));
}

// The factors multiply back to p, up to the constant.
auto reassembles(const BigRationalPoly& p) -> fuzz::Verdict {
    const auto found = factor_over_Q(p);
    if (!found) {
        if (p.is_zero()) {
            return holds(found == std::unexpected(MathError::domain_error), "zero");
        }
        return holds(found == std::unexpected(MathError::not_implemented), "an unexpected error");
    }
    BigRationalPoly product = poly({1});
    for (const auto& [g, m] : *found) {
        if (g.degree() < 1 || m < 1 || g.leading_coefficient().sign() < 0) {
            return "a factor out of form";
        }
        for (std::int64_t i = 0; i < m; ++i) {
            product = product.multiply(g);
        }
    }
    if (p.degree() < 1) {
        return holds(found->empty(), "factors of a constant");
    }
    return holds(product.monic()->is_equal(*p.monic()),
                 std::format("the factors of {} do not multiply back", p.to_string()));
}

// Degrees and coefficient sizes beyond the budgets are refused at once.
auto budget(std::int64_t degree) -> fuzz::Verdict {
    const auto p = BigRationalPoly::monomial(BigRational::from_int(1),
                                             static_cast<std::size_t>(degree))
                       .add(poly({1}));
    const auto found = factor_over_Q(p);
    return holds(!found && found == std::unexpected(MathError::not_implemented), "not refused");
}

}  // namespace

auto main() -> int {
    const auto picks = fuzz::vectors_of(fuzz::integers(0, 15), 0, 6);
    const auto any = fuzz::Arbitrary<BigRationalPoly>::make();
    const auto small = fuzz::mapped(
        fuzz::rational_polys(6, fuzz::small_rationals(9)),
        [](const RationalPoly& p) { return to_bigratpoly(p); });
    const auto both = fuzz::mixed(small, any, 0.4);
    return fuzz::Suite("fuzz: nimblecas.bigfactor", 100)
        .function("factor_over_Q", factor_text, both)
        .law("planted", planted, picks, fuzz::big_rationals(6))
        .law("reassembles", reassembles, both)
        .law("budget", budget, fuzz::integers(65, 100000))
        .run();
}
