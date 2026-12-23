// Fuzz tests for nimblecas.malliavin (Code Policy Rule 76): the identities of the calculus, exactly.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.malliavin;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t p, std::int64_t d = 1) -> BigRational { return BigRational::from_int(p).divide(BigRational::from_int(d)).value(); }

auto small(fuzz::Source& source, std::int64_t lo, std::int64_t hi) -> std::int64_t { return fuzz::integers(lo, hi).draw(source); }
auto lengths(fuzz::Source& source) -> std::vector<BigRational> {
    std::vector<BigRational> out(static_cast<std::size_t>(small(source, 1, 3)));
    std::ranges::generate(out, [&] {
        const auto p = small(source, 1, 5);
        return q(p, small(source, 1, 4));
    });
    return out;
}
auto monomials(fuzz::Source& source, std::size_t intervals, std::int64_t top = 3) -> ChaosTerms {
    ChaosTerms out;
    const auto count = small(source, 0, 4);
    for (std::int64_t i = 0; i < count; ++i) {
        ChaosIndex index(intervals, 0);
        std::ranges::generate(index, [&] { return static_cast<std::size_t>(small(source, 0, top)); });
        const auto c = small(source, -4, 4);
        if (c != 0) {
            out.insert_or_assign(index, q(c, small(source, 1, 3)));
        }
    }
    return out;
}
auto functional(fuzz::Source& source, const std::vector<BigRational>& d, std::int64_t top = 3) -> WienerFunctional {
    return WienerFunctional::from_monomials(d, monomials(source, d.size(), top)).value();
}
auto heights(fuzz::Source& source, std::size_t n) -> std::vector<BigRational> {
    std::vector<BigRational> out(n);
    std::ranges::generate(out, [&] { return q(small(source, -3, 3), 2); });
    return out;
}
auto total(const WienerFunctional& a, const WienerFunctional& b) -> WienerFunctional { return a.add(b).value(); }

// E of a monomial: prod (p - 1)!! d^(p / 2) for even powers.
auto moment(const ChaosTerms& terms, const std::vector<BigRational>& d) -> BigRational {
    BigRational sum;
    for (const auto& [index, c] : terms) {
        BigRational term = c;
        for (const auto& [p, length] : std::views::zip(index, d)) {
            for (std::size_t k = p; k > 0; k = k > 1 ? k - 2 : 0) {
                term = k % 2 == 1 ? BigRational{} : term.multiply(q(static_cast<std::int64_t>(k) - 1)).multiply(length);
            }
        }
        sum = sum.add(term);
    }
    return sum;
}

// The product and the mean against the arithmetic of polynomials.
auto products(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto a = monomials(source, d.size());
    const auto b = monomials(source, d.size());
    ChaosTerms c;
    for (const auto& [p, u] : a) {
        for (const auto& [r, v] : b) {
            ChaosIndex sum;
            std::ranges::transform(p, r, std::back_inserter(sum), std::plus{});
            c[sum] = c[sum].add(u.multiply(v));
        }
    }
    const auto f = WienerFunctional::from_monomials(d, a).value();
    const auto g = WienerFunctional::from_monomials(d, b).value();
    const auto fg = f.multiply(g).value();
    if (f.monomials() != a || fg != WienerFunctional::from_monomials(d, c).value()) {
        return "the product or the expansion";
    }
    if (fg.mean() != moment(c, d) || f.inner_product(g).value() != fg.mean() ||
        f.variance() != f.multiply(f)->mean().subtract(f.mean().multiply(f.mean()))) {
        return "a moment";
    }
    WienerFunctional parts = f.scale(q(0));
    for (std::size_t n = 0; n <= f.degree(); ++n) {
        const auto kernel = chaos_kernel(f, n).value();
        const auto part = multiple_wiener_integral(d, kernel).value();
        if (part != f.chaos_part(n)) {
            return "the kernels";
        }
        parts = total(parts, part);
    }
    return holds(parts == f && f.subtract(g).value() == total(f, g.scale(q(-1))), "the sum of the parts");
}
// I_n(f) I_m(g) = sum r! C(n, r) C(m, r) I_(n + m - 2 r)(f contracted with g).
auto product_formula(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto n = static_cast<std::size_t>(small(source, 0, 3));
    const auto m = static_cast<std::size_t>(small(source, 0, 3));
    const auto f = chaos_kernel(functional(source, d), n).value();
    const auto g = chaos_kernel(functional(source, d), m).value();
    const auto fi = multiple_wiener_integral(d, f).value();
    const auto gi = multiple_wiener_integral(d, g).value();
    WienerFunctional sum = fi.scale(q(0));
    BigRational weight = q(1);
    for (std::size_t r = 0; r <= std::min(n, m); ++r) {
        sum = total(sum, multiple_wiener_integral(d, contract_kernels(d, f, g, r).value()).value().scale(weight));
        weight = weight.multiply(q(static_cast<std::int64_t>((n - r) * (m - r)), static_cast<std::int64_t>(r + 1)));
    }
    return holds(sum == fi.multiply(gi).value() && !contract_kernels(d, f, g, std::min(n, m) + 1), "the product formula");
}
auto calculus(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto f = functional(source, d);
    const auto g = functional(source, d, 2);
    const auto df = malliavin_derivative(f).value();
    const auto dg = malliavin_derivative(g).value();
    const auto dfg = malliavin_derivative(f.multiply(g).value()).value();
    StepProcess u;
    for (std::size_t i = 0; i < d.size(); ++i) {
        if (dfg.at(i) != total(f.multiply(dg.at(i)).value(), g.multiply(df.at(i)).value())) {
            return "the product rule";
        }
        u.push_back(functional(source, d, 2));
    }
    // Integration by parts, and delta(F u) = F delta(u) - <DF, u>.
    const auto delta = skorokhod_integral(u).value();
    WienerFunctional pairing = f.scale(q(0));
    StepProcess fu;
    for (const auto& [v, slope, length] : std::views::zip(u, df, d)) {
        pairing = total(pairing, v.multiply(slope).value().scale(length));
        fu.push_back(f.multiply(v).value());
    }
    if (f.inner_product(delta).value() != pairing.mean() || skorokhod_integral(fu).value() != f.multiply(delta).value().subtract(pairing).value()) {
        return "integration by parts";
    }
    // L = -delta D, and <DF, DG> = (L(FG) - F LG - G LF) / 2.
    const auto l = [](const WienerFunctional& v) { return ornstein_uhlenbeck_operator(v); };
    const auto bracket = malliavin_bracket(f, g).value();
    const auto fg = f.multiply(g).value();
    if (l(f) != skorokhod_integral(df).value().scale(q(-1)) ||
        bracket.scale(q(2)) != l(fg).subtract(f.multiply(l(g)).value()).value().subtract(g.multiply(l(f)).value()).value()) {
        return "the Ornstein-Uhlenbeck operator";
    }
    const auto constant = f.chaos_part(0);
    if (total(l(ornstein_uhlenbeck_inverse(f)), constant) != f ||
        ornstein_uhlenbeck_semigroup(ornstein_uhlenbeck_semigroup(f, q(1, 2)), q(2, 3)) != ornstein_uhlenbeck_semigroup(f, q(1, 3))) {
        return "the inverse or the semigroup";
    }
    // Clark and Ocone.
    const auto integrand = clark_ocone_integrand(f).value();
    return holds(total(running_ito_integral(integrand).value(), constant) == f, "the representation");
}
// Within one chaos n, Var <DF, -D L^-1 F> <= (n - 1) / (3 n) (E F^4 - 3 (E F^2)^2), and 0 for n = 1.
auto fourth_moment(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto n = small(source, 1, 3);
    const auto f = functional(source, lengths(source), 2).chaos_part(static_cast<std::size_t>(n));
    const auto square = f.multiply(f).value();
    const auto excess = square.inner_product(square).value().subtract(q(3).multiply(square.mean()).multiply(square.mean()));
    const auto distance = stein_discrepancy(f).value();
    return holds(distance.sign() >= 0 && distance <= excess.multiply(q(n - 1, 3 * n)), "the inequality of the fourth moment");
}
auto white_noise(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto f = functional(source, d);
    const auto g = functional(source, d);
    const auto h = heights(source, d.size());
    const auto s = [&](const WienerFunctional& v) { return s_transform(v, h).value(); };
    if (s(f.wick_multiply(g).value()) != s(f).multiply(s(g))) {
        return "the Wick product";
    }
    // The definition, E[F exp(W(h) - |h|^2 / 2)]: the part of the exponential above the degree of F is orthogonal to it.
    const auto exponential = wick_exponential(d, h, f.degree()).value();
    if (s(f) != f.inner_product(exponential).value()) {
        return "the S-transform";
    }
    // delta(u) has the transform integral of (S u_t)(h) h(t) dt.
    StepProcess u;
    BigRational sum;
    for (const auto& [length, height] : std::views::zip(d, h)) {
        u.push_back(functional(source, d, 2));
        sum = sum.add(s(u.back()).multiply(length).multiply(height));
    }
    return holds(s(skorokhod_integral(u).value()) == sum, "the Skorokhod integral as a Wick integral");
}
// E[. | F_k] is a projection that commutes with multiplication by what is known.
auto conditioning(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto f = functional(source, d);
    const auto g = functional(source, d);
    const auto k = static_cast<std::size_t>(small(source, 0, static_cast<std::int64_t>(d.size())));
    const auto known = g.conditional_mean(k).value();
    return holds(known.conditional_mean(k).value() == known && f.conditional_mean(0).value() == f.chaos_part(0) && !f.conditional_mean(d.size() + 1) &&
                     f.multiply(known).value().conditional_mean(k).value() == f.conditional_mean(k).value().multiply(known).value(),
                 "conditional means");
}
auto construction(std::int64_t length, std::int64_t power, std::int64_t size) -> fuzz::Verdict {
    const std::vector<BigRational> d(static_cast<std::size_t>(size), q(length));
    const ChaosTerms terms{{ChaosIndex(1, static_cast<std::size_t>(power)), q(1)}};
    const auto f = WienerFunctional::from_chaos(d, terms);
    const auto g = WienerFunctional::from_monomials(d, terms);
    const auto w = WienerFunctional::wiener_integral(d, std::vector<BigRational>(1, q(2)));
    const bool good = length > 0 && size == 1;
    return holds(f.has_value() == (good && power <= 40) && g.has_value() == f.has_value() && w.has_value() == good && (!f || f->lengths() == d) &&
                     (!f || (f->chaos() == terms && f->degree() == static_cast<std::size_t>(power))),
                 "which arguments are accepted");
}
auto refusals(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto d = lengths(source);
    const auto f = functional(source, d);
    auto longer = d;
    longer.push_back(q(1));
    const auto g = functional(source, longer);
    const auto bad = std::unexpected(MathError::domain_error);
    return holds(f.add(g) == bad && f.subtract(g) == bad && f.multiply(g) == bad && f.wick_multiply(g) == bad && f.inner_product(g) == bad &&
                     malliavin_bracket(f, g) == bad && s_transform(f, longer) == bad && wick_exponential(d, longer, 2) == bad &&
                     skorokhod_integral({}) == bad && running_ito_integral(StepProcess(d.size() + 1, f)) == bad &&
                     !wick_exponential(d, d, 41) && !multiple_wiener_integral(d, {.order = 2, .values = {{{0}, q(1)}}}),
                 "operands that do not fit");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto sizes = fuzz::integers(0, 2);
    return fuzz::Suite("fuzz: nimblecas.malliavin", 60)
        .function("from_chaos", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("from_monomials", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("wiener_integral", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("lengths", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("chaos", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("degree", construction, fuzz::integers(-1, 3), fuzz::integers(0, 45), sizes)
        .function("monomials", products, seeds)
        .function("multiply", products, seeds)
        .function("chaos_part", products, seeds)
        .function("scale", products, seeds)
        .function("mean", products, seeds)
        .function("inner_product", products, seeds)
        .function("variance", products, seeds)
        .function("multiple_wiener_integral", products, seeds)
        .function("chaos_kernel", products, seeds)
        .function("contract_kernels", product_formula, seeds)
        .function("malliavin_derivative", calculus, seeds)
        .function("skorokhod_integral", calculus, seeds)
        .function("malliavin_bracket", calculus, seeds)
        .function("ornstein_uhlenbeck_operator", calculus, seeds)
        .function("ornstein_uhlenbeck_inverse", calculus, seeds)
        .function("ornstein_uhlenbeck_semigroup", calculus, seeds)
        .function("clark_ocone_integrand", calculus, seeds)
        .function("running_ito_integral", calculus, seeds)
        .function("stein_discrepancy", fourth_moment, seeds)
        .function("wick_multiply", white_noise, seeds)
        .function("s_transform", white_noise, seeds)
        .function("wick_exponential", white_noise, seeds)
        .function("conditional_mean", conditioning, seeds)
        .function("add", refusals, seeds)
        .function("subtract", refusals, seeds)
        .run();
}
