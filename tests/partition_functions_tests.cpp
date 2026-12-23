// Tests for nimblecas.partition_functions. The restricted partitions of 24 were counted in a list of all of them;
// the sequences are those of the OEIS that are named.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.partition_functions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto is(const Result<BigInt>& v, std::int64_t want) -> bool { return v == BigInt::from_i64(want); }
// f(0), f(1), ..
template <class F>
auto sequence(TestContext& t, F f, std::initializer_list<std::int64_t> want, std::string_view what) -> void {
    for (const auto& [n, v] : want | std::views::enumerate) {
        const auto got = f(static_cast<std::int64_t>(n));
        t.expect(is(got, v), std::format("{} at {}: {}, not {}", what, n, got.value_or(BigInt::from_i64(-1)).to_string(), v));
    }
}

auto restricted(TestContext& t) -> void {
    using enum PartitionRule;
    for (const auto& [rule, want] : {std::pair{any, 1575}, {distinct, 122}, {odd, 122}, {distinct_odd, 11}, {differ_by_two, 54}, {differ_by_three, 30}, {one_or_four_mod_5, 54}, {one_or_five_mod_6, 30}}) {
        t.expect(is(restricted_partitions(rule, 24), want) && is(restricted_partitions(rule, 0), 1) && is(restricted_partitions(rule, 1), 1), std::format("rule {}", std::to_underlying(rule)));
    }
    t.expect(is(partitions_at_most(5, 24), 333) && is(partitions_at_most(0, 0), 1) && is(partitions_at_most(0, 3), 0) && is(partitions_at_most(99, 24), 1575), "at most k parts");
    t.expect(is(partitions_in_box(5, 9, 24), 101) && is(partitions_in_box(3, 4, 12), 1) && is(partitions_in_box(3, 4, 13), 0) && is(partitions_in_box(0, 4, 0), 1), "in a box");
    t.expect(is(composition_count(0), 1) && is(composition_count(5), 16) && is(composition_count(5, 3), 6) && is(composition_count(0, 0), 1) && is(composition_count(3, 4), 0), "compositions");
}
auto plane(TestContext& t) -> void {
    sequence(t, plane_partitions, {1, 1, 3, 6, 13, 24, 48, 86, 160, 282, 500}, "A000219");
    sequence(t, [](std::int64_t r) { return boxed_plane_partitions(r, r, r); }, {1, 2, 20, 980, 232848}, "A008793");
    sequence(t, [](std::int64_t r) { return symmetric_plane_partitions(r, r); }, {1, 2, 10, 112, 2772}, "symmetric");
    sequence(t, cyclic_plane_partitions, {1, 2, 5, 20, 132, 1452}, "cyclically symmetric");
    sequence(t, totally_symmetric_plane_partitions, {1, 2, 5, 16, 66, 352}, "totally symmetric");
    sequence(t, descending_plane_partitions, {1, 1, 2, 7, 42, 429}, "A005130");
}
auto paths(TestContext& t) -> void {
    sequence(t, [](std::int64_t n) { return delannoy_number(n, n); }, {1, 3, 13, 63, 321, 1683}, "A001850");
    sequence(t, motzkin_number, {1, 1, 2, 4, 9, 21, 51, 127, 323}, "A001006");
    sequence(t, [](std::int64_t k) { return narayana_number(5, k); }, {0, 1, 10, 20, 10, 1, 0}, "A001263");
    sequence(t, schroeder_number, {1, 2, 6, 22, 90, 394, 1806}, "A006318");
    t.expect(is(delannoy_number(2, 5), 61) && is(delannoy_number(0, 7), 1), "Delannoy off the diagonal");
}
auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    t.expect(restricted_partitions(PartitionRule::any, -1) == domain && restricted_partitions(static_cast<PartitionRule>(77), 1) == domain && partitions_at_most(-1, 2) == domain && partitions_in_box(1, -1, 2) == domain && composition_count(2, -1) == domain, "partitions");
    t.expect(plane_partitions(-1) == domain && boxed_plane_partitions(1, -1, 1) == domain && cyclic_plane_partitions(-1) == domain && delannoy_number(-1, 3) == domain && narayana_number(3, -1) == domain && motzkin_number(-1) == domain, "negative arguments");
    t.expect(restricted_partitions(PartitionRule::distinct, 10001) == large && plane_partitions(2001) == large && boxed_plane_partitions(1, 1, 201) == large && delannoy_number(1, 2001) == large && schroeder_number(2001) == large, "large arguments");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.partition_functions").test("restricted partitions", restricted).test("plane partitions", plane).test("lattice paths", paths).test("refusals", refusals).run(); }
