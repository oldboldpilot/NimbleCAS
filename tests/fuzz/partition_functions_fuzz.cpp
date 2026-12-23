// Fuzz tests for nimblecas.partition_functions (Code Policy Rule 76).
// The laws are recurrences that the module does not use, the partition theorems of DLMF 26.10(iv), bijections, and
// the coefficients of the Gaussian polynomials.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigcombinatorics;
import nimblecas.q_polynomials;
import nimblecas.partition_functions;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
// A value that makes every law false.
auto get(const Result<BigInt>& v) -> BigInt { return v.value_or(big(-987654321)); }
auto holds(bool ok, std::string_view what) -> fuzz::Verdict { return ok ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}

auto theorems(std::int64_t n) -> fuzz::Verdict {
    using enum PartitionRule;
    const auto p = [&](PartitionRule r) { return get(restricted_partitions(r, n)); };
    // Partitions that are their own conjugate: p(n) - p(DO, n) is even.
    const BigInt rest = (p(any) - p(distinct_odd)).mod(big(2)).value_or(big(1));
    return both(both(holds(p(distinct) == p(odd), "Euler"), holds(p(differ_by_two) == p(one_or_four_mod_5), "Rogers and Ramanujan")), both(holds(p(differ_by_three) == p(one_or_five_mod_6), "Schur"), holds(rest.is_zero(), "conjugates")));
}
auto parts(std::int64_t k, std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto most = [](std::int64_t a, std::int64_t b) { return b < 0 ? BigInt{} : get(partitions_at_most(a, b)); };
    const auto box = [](std::int64_t a, std::int64_t b, std::int64_t c) { return c < 0 ? BigInt{} : get(partitions_in_box(a, b, c)); };
    const auto first = holds(most(k, n) == most(k - 1, n) + most(k, n - k), "p_k(n)");
    const auto second = holds(box(k, m, n) == box(k, m - 1, n) + box(k - 1, m, n - m) && box(k, m, n) == box(m, k, n), "p_k(<= m, n)");
    const auto gauss = gaussian_polynomial(k + m, m).transform([&](const BigRationalPoly& g) { return g.coefficient(static_cast<std::size_t>(n)) == BigRational::from_bigint(box(k, m, n)); });
    return both(both(first, second), holds(gauss.value_or(false) && box(n, n, n) == get(partition_count(n)), "the Gaussian polynomial"));
}
auto compositions(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    BigInt sum;
    for (std::int64_t j = 0; j <= n; ++j) {
        sum = sum + get(composition_count(n, j));
    }
    // The first part is j.
    BigInt first;
    for (std::int64_t j = 1; j <= n; ++j) {
        first = first + get(composition_count(n - j, k - 1));
    }
    return holds(sum == get(composition_count(n)) && first == get(composition_count(n, k)), "compositions");
}
auto boxes(std::int64_t r, std::int64_t s, std::int64_t t) -> fuzz::Verdict {
    const auto box = [](std::int64_t a, std::int64_t b, std::int64_t c) { return get(boxed_plane_partitions(a, b, c)); };
    // One layer is a lattice path; two layers are det of binomials: PP(r, s, 2) = C C' - .. by Lindstroem.
    const auto c = [](std::int64_t a, std::int64_t b) { return b < 0 || b > a ? BigInt{} : get(binomial(a, b)); };
    const bool one = box(r, s, 1) == c(r + s, r);
    const bool two = box(r, s, 2) == c(r + s, r) * c(r + s, r) - c(r + s, r + 1) * c(r + s, r - 1);
    const bool order = box(r, s, t) == box(t, r, s) && box(r, s, t) == box(s, r, t);
    // Symmetric ones: one layer has 2^r.
    return both(holds(one && two && order, "boxes"), holds(get(symmetric_plane_partitions(r, 1)) == big(2).pow(static_cast<std::uint64_t>(r)), "one symmetric layer"));
}
// The sizes of the classes under a group agree modulo its order: cyclic 3, and reflection 2.
auto symmetries(std::int64_t r, std::int64_t t) -> fuzz::Verdict {
    const auto even = [](const BigInt& v, std::int64_t m) { return v.mod(big(m)).value_or(big(1)).is_zero(); };
    const BigInt all = get(boxed_plane_partitions(r, r, r));
    const BigInt cyclic = get(cyclic_plane_partitions(r));
    const BigInt total = get(totally_symmetric_plane_partitions(r));
    const bool classes = even(all - cyclic, 3) && even(cyclic - total, 2) && even(get(boxed_plane_partitions(r, r, t)) - get(symmetric_plane_partitions(r, t)), 2);
    // A(n + 1) / A(n) = (3 n + 1)! n! / ((2 n)! (2 n + 1)!).
    const BigInt left = get(descending_plane_partitions(r + 1)) * get(factorial(2 * r)) * get(factorial(2 * r + 1));
    return both(holds(classes, "the classes"), holds(left == get(descending_plane_partitions(r)) * get(factorial(3 * r + 1)) * get(factorial(r)), "the ratio"));
}
// The series prod (1 - x^k)^-k one factor at a time.
auto plane(std::int64_t n) -> fuzz::Verdict {
    std::vector<BigInt> series(static_cast<std::size_t>(n) + 1);
    series.front() = big(1);
    for (std::int64_t k = 1; k <= n; ++k) {
        for (std::int64_t times = 0; times < k; ++times) {
            for (auto&& [low, high] : std::views::zip(series, series | std::views::drop(k))) {
                high = high + low;
            }
        }
    }
    return holds(get(plane_partitions(n)) == series.back(), "MacMahon's product");
}
auto paths(std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const auto d = [](std::int64_t a, std::int64_t b) { return get(delannoy_number(a, b)); };
    const auto first = holds(d(m, n) == d(m - 1, n) + d(m, n - 1) + d(m - 1, n - 1) && d(m, n) == d(n, m), "Delannoy");
    BigInt narayana;
    BigInt weighted;
    BigInt motzkin;
    for (std::int64_t k = 0; k <= n; ++k) {
        const BigInt v = get(narayana_number(n, k));
        narayana = narayana + v;
        weighted = weighted + v * big(2).pow(static_cast<std::uint64_t>(k));
        motzkin = 2 * k > n ? motzkin : motzkin + get(binomial(n, 2 * k)) * get(catalan(k));
    }
    return both(first, holds(narayana == get(catalan(n)) && weighted == get(schroeder_number(n)) && motzkin == get(motzkin_number(n)), "Narayana, Schroeder, Motzkin"));
}

}  // namespace

auto main() -> int {
    const auto side = fuzz::integers(1, 12);
    const auto any = fuzz::mixed(fuzz::integers(-3, 40), fuzz::integers(std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max()), 0.3);
    return fuzz::Suite("fuzz: nimblecas.partition_functions", 100)
        .function("restricted_partitions", theorems, fuzz::integers(0, 120))
        .function("partitions_at_most", parts, side, side, fuzz::integers(0, 60))
        .function("partitions_in_box", parts, side, side, fuzz::integers(0, 60))
        .function("composition_count", compositions, fuzz::integers(1, 20), fuzz::integers(1, 21))
        .function("plane_partitions", plane, fuzz::integers(0, 40))
        .function("boxed_plane_partitions", boxes, side, side, side)
        .function("symmetric_plane_partitions", symmetries, side, side)
        .function("cyclic_plane_partitions", symmetries, side, side)
        .function("totally_symmetric_plane_partitions", symmetries, side, side)
        .function("descending_plane_partitions", symmetries, side, side)
        .function("delannoy_number", paths, side, fuzz::integers(1, 40))
        .function("motzkin_number", paths, side, fuzz::integers(1, 40))
        .function("narayana_number", paths, side, fuzz::integers(1, 40))
        .function("schroeder_number", paths, side, fuzz::integers(1, 40))
        .function("restricted_partitions", [](std::int64_t rule, std::int64_t n) { return restricted_partitions(static_cast<PartitionRule>(rule), n); }, fuzz::integers(-1, 9), any)
        .function("partitions_at_most", partitions_at_most, any, any)
        .function("partitions_in_box", partitions_in_box, any, any, any)
        .function("composition_count", [](std::int64_t n, std::int64_t k) { return composition_count(n, k); }, any, any)
        .function("plane_partitions", plane_partitions, any)
        .function("boxed_plane_partitions", boxed_plane_partitions, any, any, any)
        .function("symmetric_plane_partitions", symmetric_plane_partitions, any, any)
        .function("descending_plane_partitions", descending_plane_partitions, any)
        .function("delannoy_number", delannoy_number, any, any)
        .function("narayana_number", narayana_number, any, any)
        .function("motzkin_number", motzkin_number, any)
        .run();
}
