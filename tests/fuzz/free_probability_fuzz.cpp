// Fuzz tests for nimblecas.free_probability (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigpowerseries;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.free_probability;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(std::int64_t p, std::int64_t d = 1) -> BigRational { return BigRational::from_int(p).divide(BigRational::from_int(d)).value_or(BigRational::from_int(-987654321)); }
auto draw(fuzz::Source& source, std::int64_t lo, std::int64_t hi) -> std::int64_t { return fuzz::integers(lo, hi).draw(source); }
auto numbers(fuzz::Source& source, std::size_t n, bool with_mean = false) -> MomentList {
    MomentList out(n);
    std::ranges::generate(out, [&] { return q(draw(source, -4, 4), 2); });
    if (with_mean && !out.empty() && out.front().is_zero()) {
        out.front() = q(1);
    }
    return out;
}
auto over(const SetPartition& p, const MomentList& values) -> BigRational {
    BigRational out = q(1);
    std::ranges::for_each(p, [&](const auto& block) { out = out.multiply(values.at(block.size() - 1)); });
    return out;
}

// The definition: a moment is the sum over the noncrossing partitions.
auto definition(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(draw(source, 1, 7));
    const auto m = numbers(source, n);
    const auto k = free_cumulants(m);
    if (!k) { return "free_cumulants gives an error"; }
    for (std::size_t i = 1; i <= n; ++i) {
        BigRational sum;
        const auto partitions = noncrossing_partitions(i);
        if (!partitions) { return "noncrossing_partitions gives an error"; }
        std::ranges::for_each(*partitions, [&](const auto& p) { sum = sum.add(over(p, *k)); });
        if (sum != m.at(i - 1)) {
            return std::format("moment {}", i);
        }
    }
    const auto r = r_transform(m);
    return holds(moments_from_free_cumulants(*k) == m && r.has_value() == (n > 1) && (!r || std::ranges::equal(r->coefficients(), *k)), "back or R");
}
auto lattice(std::int64_t count) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(count);
    const auto all = noncrossing_partitions(n);
    if (n > 12) {
        return holds(!all, "too many");
    }
    std::set<SetPartition> images;
    for (const auto& p : *all) {
        const auto c = kreweras_complement(p);
        if (!c) { return "kreweras_complement gives an error"; }
        images.insert(*c);
        std::size_t points = 0;
        std::ranges::for_each(*c, [&](const auto& block) { points += block.size(); });
        // The complement of the complement is p turned by one place.
        SetPartition turned = p;
        for (auto& block : turned) {
            std::ranges::for_each(block, [&](std::size_t& i) { i = (i + n - 1) % n; });
            std::ranges::sort(block);
        }
        std::ranges::sort(turned);
        if (points != n || p.size() + c->size() != (n == 0 ? 0 : n + 1) || kreweras_complement(*c) != turned) {
            return "a complement";
        }
    }
    return holds(n == 0 || images.size() == all->size(), "the complement is a bijection");
}
auto convolutions(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(draw(source, 1, 7));
    const auto a = numbers(source, n, true);
    const auto b = numbers(source, n, true);
    const auto c = numbers(source, n);
    const auto sum = free_additive_convolution(a, b);
    if (!sum) { return "free_additive_convolution gives an error"; }
    // The cumulants add, and the first two moments of a sum of independent or free variables are the same.
    if (*sum != free_additive_convolution(b, a) || sum->front() != a.front().add(b.front())) {
        return "the sum";
    }
    const auto free_additive_convolution_result = free_additive_convolution(b, c);
    if (!free_additive_convolution_result) { return "free_additive_convolution gives an error"; }
    if (free_additive_convolution(*sum, c) != free_additive_convolution(a, *free_additive_convolution_result) ||
        free_convolution_power(a, q(2)) != free_additive_convolution(a, a)) {
        return "the sum";
    }
    // Against the sum over partitions, which is the definition of freeness.
    const auto k = free_cumulants(a);
    const auto product = free_multiplicative_convolution(a, b);
    if (!k || !product) { return "free_cumulants or free_multiplicative_convolution gives an error"; }
    for (std::size_t i = 1; i <= n; ++i) {
        BigRational direct;
        const auto partitions = noncrossing_partitions(i);
        if (!partitions) { return "noncrossing_partitions gives an error"; }
        for (const auto& p : *partitions) {
            const auto complement = kreweras_complement(p);
            if (!complement) { return "kreweras_complement gives an error"; }
            direct = direct.add(over(p, *k).multiply(over(*complement, b)));
        }
        if (direct != product->at(i - 1)) {
            return std::format("moment {} of the product", i);
        }
    }
    const MomentList unit(n, q(1));
    const auto mixed = free_multiplicative_convolution(a, c);
    if (!mixed) { return "free_multiplicative_convolution gives an error"; }
    return free_s_transform(a).transform([&](const auto& value) -> fuzz::Verdict { return holds(free_multiplicative_convolution(c, a) == *mixed && free_multiplicative_convolution(c, unit) == c &&
                     moments_from_free_s_transform(value) == a,
                 "the product"); }).value_or(fuzz::Verdict{"free_s_transform gives an error"});
}
auto laws(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(draw(source, 1, 12));
    const auto mean = q(draw(source, -3, 3), 2);
    const auto v = q(draw(source, 0, 4), 3);
    const auto w = q(draw(source, 0, 4), 3);
    const auto zero = q(0);
    const auto rate = q(draw(source, 0, 4), 3);
    const auto jump = q(draw(source, -2, 2));
    // Both are semigroups; the first moments; a shift is a sum with a constant.
    return zip_results(semicircle_moments(mean, v, n), semicircle_moments(zero, w, n), free_poisson_moments(rate, jump, n), free_poisson_moments(w, jump, n)).transform(unpacked([&](const auto& first, const auto& second, const auto& third, const auto& fourth) -> fuzz::Verdict { return holds(free_additive_convolution(first, second) == semicircle_moments(mean, v.add(w), n) &&
                     free_additive_convolution(third, fourth) == free_poisson_moments(rate.add(w), jump, n) &&
                     first.front() == mean && third.front() == rate.multiply(jump) &&
                     !semicircle_moments(mean, q(-1), n) && !free_poisson_moments(q(-1), jump, n),
                 "semigroups"); })).value_or(fuzz::Verdict{"semicircle_moments or free_poisson_moments gives an error"});
}
// d/dt of the trace of p(X_0 + S_t) is the trace of the drift.
auto ito(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const std::size_t n = 8;
    const auto start = numbers(source, n);
    const auto p = BigRationalPoly::from_coeffs(numbers(source, static_cast<std::size_t>(draw(source, 0, 9))));
    const auto at = [&](const BigRational& t) { return semicircle_moments(q(0), t, n).and_then([&](const auto& value) { return free_additive_convolution(start, value); }); };
    const auto trace = [](const BigRationalPoly& f, const MomentList& m) {
        BigRational sum = f.coefficient(0);
        for (std::size_t i = 1; i <= m.size(); ++i) {
            sum = sum.add(f.coefficient(i).multiply(m.at(i - 1)));
        }
        return sum;
    };
    // The trace is a polynomial of degree 4 in t, for which the derivative by five points is exact.
    BigRational slope;
    for (const auto& [t, weight] : std::vector<std::pair<std::int64_t, BigRational>>{{1, q(1, 12)}, {2, q(-2, 3)}, {4, q(2, 3)}, {5, q(-1, 12)}}) {
        const auto at_result = at(q(t));
        if (!at_result) { return "at gives an error"; }
        slope = slope.add(weight.multiply(trace(p, *at_result)));
    }
    const auto now = at(q(3));
    if (!now) { return "at gives an error"; }
    const auto f = free_ito_formula(p, *now);
    if (!f) { return "free_ito_formula gives an error"; }
    if (trace(f->drift, *now) != slope) {
        return "the drift";
    }
    // The noise applied to dS = 1 is the derivative.
    BigRationalPoly sum;
    for (const auto& [powers, c] : f->noise) {
        sum = sum.add(BigRationalPoly::monomial(c, powers.first + powers.second));
    }
    return holds(sum.is_equal(p.derivative()), "the noise");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.free_probability", 30)
        .function("noncrossing_partitions", lattice, fuzz::integers(0, 9))
        .function("kreweras_complement", lattice, fuzz::integers(0, 9))
        .function("free_cumulants", definition, seeds)
        .function("moments_from_free_cumulants", definition, seeds)
        .function("r_transform", definition, seeds)
        .function("free_s_transform", convolutions, seeds)
        .function("moments_from_free_s_transform", convolutions, seeds)
        .function("semicircle_moments", laws, seeds)
        .function("free_poisson_moments", laws, seeds)
        .function("free_additive_convolution", convolutions, seeds)
        .function("free_multiplicative_convolution", convolutions, seeds)
        .function("free_convolution_power", convolutions, seeds)
        .function("free_ito_formula", ito, seeds)
        .run();
}
