// Tests for nimblecas.arithmetic_functions. Reference values were counted from the definitions by a separate program.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.arithmetic_functions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto r(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational{}); }

auto factored(TestContext& t) -> void {
    t.expect(jordan_totient(2, big(360)) == big(82944) && jordan_totient(0, big(1)) == big(1) && jordan_totient(0, big(6)) == BigInt{} && jordan_totient(3, big(1)) == big(1), "J_k");
    t.expect(coprime_power_sum(3, big(360)) == big(1119484800) && coprime_power_sum(0, big(360)) == big(96) && coprime_power_sum(2, big(1)) == big(1), "phi_k");
    t.expect(ordered_factor_count(3, big(360)) == big(180) && ordered_factor_count(0, big(1)) == big(1) && ordered_factor_count(0, big(2)) == BigInt{}, "d_k");
    t.expect(mangoldt_base(big(243)) == big(3) && mangoldt_base(big(12)) == big(1) && mangoldt_base(big(1)) == big(1), "Lambda");
    t.expect(prime_factor_count(big(360)) == PrimeFactorCount{3, 6} && prime_factor_count(big(1)) == PrimeFactorCount{0, 0}, "nu");
}
auto coefficients(TestContext& t) -> void {
    t.expect(squares_representation_count(5, 20) == big(752) && squares_representation_count(0, 0) == big(1) && squares_representation_count(0, 4) == BigInt{} && squares_representation_count(3, 7) == BigInt{}, "r_k(n)");
    for (const auto& [n, v] : {std::pair<std::int64_t, std::int64_t>{1, 1}, {2, -24}, {3, 252}, {4, -1472}, {7, -16744}, {30, -29211840}, {97, 75013568546}, {1000, -30328412970240000}}) {
        t.expect(ramanujan_tau(n) == big(v), std::format("tau({})", n));
    }
}
auto dedekind(TestContext& t) -> void {
    t.expect(dedekind_sum(big(5), big(17)) == r("1/17") && dedekind_sum(big(-14), big(60)) == r("-1/18") && dedekind_sum(big(7), big(1)) == r("0") && dedekind_sum(big(1), big(1000)) == r("166167/2000"), "s(h, k)");
}
auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto large = std::unexpected(MathError::not_implemented);
    t.expect(jordan_totient(1, big(0)) == domain && jordan_totient(-1, big(3)) == domain && coprime_power_sum(1, big(-2)) == domain && ordered_factor_count(-1, big(3)) == domain && mangoldt_base(big(0)) == domain && prime_factor_count(big(-1)) == domain, "n < 1");
    t.expect(squares_representation_count(-1, 3) == domain && squares_representation_count(2, -3) == domain && ramanujan_tau(0) == domain && dedekind_sum(big(1), big(0)) == domain, "the others");
    t.expect(jordan_totient(1001, big(3)) == large && coprime_power_sum(101, big(3)) == large && squares_representation_count(2, 10001) == large && ramanujan_tau(1000001) == large, "large arguments");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.arithmetic_functions").test("factored", factored).test("coefficients", coefficients).test("Dedekind sums", dedekind).test("refusals", refusals).run(); }
