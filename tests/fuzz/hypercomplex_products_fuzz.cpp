// Fuzz tests for nimblecas.hypercomplex_products (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Products are compared with sums over all pairs of units, written out here with rational arithmetic. The signs come from
// their definitions: the doubling formula on units, and the sorting of a list of generators.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.hypercomplex_products;

using namespace nimblecas;

namespace {

using V = std::vector<BigRational>;
auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto draw_number(fuzz::Source& s, bool simple) -> BigRational {
    const auto n = static_cast<std::int64_t>(s.below(13)) - 6;
    const auto d = static_cast<std::int64_t>(s.below(5)) + 1;
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(simple ? 1 : d)).value_or(BigRational{});
}
auto draw_squares(fuzz::Source& s, std::size_t most, bool zero) -> V {
    V out(s.below(most + 1));
    const bool general = s.chance(0.4);
    std::ranges::generate(out, [&] {
        const auto unit = static_cast<std::int64_t>(s.below(zero ? 3 : 2)) * 2 - 1;  // -1, 1 or 3 for 0
        const BigRational v = draw_number(s, false);
        return general && !v.is_zero() ? v : BigRational::from_int(unit == 3 ? 0 : unit);
    });
    return out;
}

// e_i e_j by the doubling formula: the sign, for gammas 1.
auto sign_by_formula(std::size_t i, std::size_t j) -> int {
    if (i == 0 || j == 0) {
        return 1;
    }
    const std::size_t half = std::bit_floor(std::max(i, j));
    const std::size_t a = i % half;
    const std::size_t b = j % half;
    const int conjugate = b == 0 ? 1 : -1;
    if (i < half) {
        return sign_by_formula(b, a);  // (a, 0)(0, d) = (0, d a)
    }
    return conjugate * (j < half ? sign_by_formula(a, b) : sign_by_formula(b, a));  // (0, b conj(c)), gamma conj(d) b
}

auto doubling(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const V gammas = draw_squares(s, 6, false);
    const std::size_t n = std::size_t{1} << gammas.size();
    const bool simple = s.chance(0.5);
    V x(n);
    V y(n);
    std::ranges::generate(x, [&] { return draw_number(s, simple); });
    std::ranges::generate(y, [&] { return draw_number(s, simple); });
    V expected(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            BigRational term = x[i].multiply(y[j]);
            for (std::size_t k = 0; k < gammas.size(); ++k) {
                term = (i & j) >> k & 1 ? term.multiply(gammas[k]) : term;
            }
            expected[i ^ j] = sign_by_formula(i, j) > 0 ? expected[i ^ j].add(term) : expected[i ^ j].subtract(term);
            if (negative_doubling_product(i, j) != (sign_by_formula(i, j) < 0)) {
                return "negative_doubling_product";
            }
        }
    }
    if (doubling_product(gammas, x, y) != expected) {
        return "doubling_product";
    }
    const auto numeric = [](const V& v) {
        std::vector<double> out;
        std::ranges::transform(v, std::back_inserter(out), [](const BigRational& a) { return a.to_double(); });
        return out;
    };
    return doubling_product(gammas, numeric(x), numeric(y)).transform([&](const std::vector<double>& z) {
        return holds(std::ranges::equal(z, expected, [](double a, const BigRational& b) { return std::abs(a - b.to_double()) < 1e-6; }), "in double");
    }).value_or("no product in double");
}

auto blades(std::uint64_t seed, std::int64_t kind) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const V squares = draw_squares(s, 8, true);
    const auto pairs = static_cast<BladePairs>(kind);
    const auto draw = [&] {
        BladeTerms t;
        const std::uint64_t count = s.below(12);
        for (std::uint64_t k = 0; k < count; ++k) {
            const auto mask = static_cast<std::uint32_t>(s.below(std::uint64_t{1} << squares.size()));
            t.insert_or_assign(mask, draw_number(s, false));
        }
        return t;
    };
    const BladeTerms a = draw();
    const BladeTerms b = draw();
    BladeTerms expected;
    for (const auto& [i, u] : a) {
        for (const auto& [j, v] : b) {
            // Generators of i, then of j, sorted by exchanges of neighbours; equal neighbours give their square.
            std::vector<std::size_t> list;
            for (const std::uint32_t mask : {i, j}) {
                for (std::size_t k = 0; k < squares.size(); ++k) {
                    if ((mask >> k & 1U) != 0) {
                        list.push_back(k);
                    }
                }
            }
            BigRational term = u.multiply(v);
            bool odd = false;
            for (bool sorted = false; !sorted;) {
                sorted = true;
                for (std::size_t k = 1; k < list.size(); ++k) {
                    const std::size_t before = k - 1;
                    if (list[before] > list[k]) {
                        std::swap(list[before], list[k]);
                        term = term.negate();
                        odd = !odd;
                        sorted = false;
                    }
                }
            }
            if (odd_blade_order(i, j) != odd) {
                return "odd_blade_order";
            }
            for (std::size_t k = 0; k < squares.size(); ++k) {
                term = (i & j) >> k & 1U ? term.multiply(squares[k]) : term;
            }
            const bool taken = pairs == BladePairs::all || (pairs == BladePairs::disjoint ? (i & j) == 0 : (i & j) == i);
            if (takes_blades(pairs, i, j) != taken) {
                return "takes_blades";
            }
            if (taken) {
                expected[i ^ j] = expected[i ^ j].add(term);
            }
        }
    }
    std::erase_if(expected, [](const auto& t) { return t.second.is_zero(); });
    return holds(blade_product(squares, a, b, pairs) == expected, "blade_product");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("nimblecas.hypercomplex_products", 300)
        .function("doubling_product", doubling, seeds)
        .function("negative_doubling_product", doubling, seeds)
        .function("blade_product", blades, seeds, fuzz::integers(0, 2))
        .function("odd_blade_order", blades, seeds, fuzz::integers(0, 2))
        .function("takes_blades", blades, seeds, fuzz::integers(0, 2))
        .law("subset_products", [](std::int64_t p, std::int64_t q) {
            const auto products = subset_products(std::vector{p, q}, std::int64_t{1}, [](std::int64_t a, std::int64_t b) { return a * b; });
            return holds(products == std::vector{std::int64_t{1}, p, q, p * q}, "the products of the subsets");
        }, fuzz::integers(-50, 50), fuzz::integers(-50, 50))
        .run();
}
