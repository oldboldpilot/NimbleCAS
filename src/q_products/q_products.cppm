// NimbleCAS: infinite products as power series in q with whole coefficients: products of (a; q^m) symbols, the product
// of a given series, theta series, and the identities of Jacobi, Watson and of Rogers, Ramanujan, Andrews and Gordon.
// @author Olumuyiwa Oluwasanmi
//
// A series is the vector of its coefficients of q^0, q^1, ..., up to the number of terms asked for; all of them are exact. domain_error for
// 0 terms, not_implemented for more than 10000 (500 in two variables).

export module nimblecas.q_products;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

using QSeries = std::vector<BigInt>;

// The product of (1 - sign q^(start + n step))^exponent for n = 0, 1, ...: the power of (sign q^start; q^step).
struct QFactor {
    int sign = 1;  // 1 or -1
    std::int64_t start = 1;
    std::int64_t step = 1;
    std::int64_t exponent = 1;
    auto operator==(const QFactor&) const -> bool = default;
};
// domain_error for another sign, start < 0 and step < 1. With start = 0 the first factor is the number 1 - sign: domain_error for a
// negative exponent then, not_implemented for one above a million.
[[nodiscard]] auto product_series(std::span<const QFactor> factors, std::size_t terms) -> Result<QSeries>;
// The product of (1 - q^n)^a_n for the given a_1, a_2, ...; those that are not given are 0.
[[nodiscard]] auto power_product_series(std::span<const BigInt> exponents, std::size_t terms) -> Result<QSeries>;
// The a_1, a_2, ... of a series that starts with 1: every such series is one product of this kind. domain_error for another first coefficient.
[[nodiscard]] auto product_exponents(const QSeries& series) -> Result<std::vector<BigInt>>;
// The least p for which the given numbers repeat with the period p, when they hold at least two periods: a guess from what is given, not a proof.
[[nodiscard]] auto product_period(std::span<const BigInt> exponents) -> std::optional<std::size_t>;
// The coefficients of q^(step n + offset) for n = 0, 1, ...; domain_error for step = 0 and offset >= step.
[[nodiscard]] auto series_dissection(const QSeries& series, std::size_t step, std::size_t offset) -> Result<QSeries>;

// --- Theta series --------------------------------------------------------------------------------------

// The sum of sign^n q^((a n^2 + b n) / 2) over all whole n, for 0 < a <= 2^40, |b| <= a and a + b even; else domain_error. a = 3, b = 1 and
// sign = -1 is the pentagonal number series of Euler.
[[nodiscard]] auto theta_series(std::int64_t a, std::int64_t b, int sign, std::size_t terms) -> Result<QSeries>;
// The three factors of the same function, by the triple product of Jacobi.
[[nodiscard]] auto theta_product(std::int64_t a, std::int64_t b, int sign) -> Result<std::vector<QFactor>>;

// --- Products in two variables ------------------------------------------------------------------------

// A Laurent series in z: for each power of z its series in q. Powers with the series 0 are left out.
using LaurentQSeries = std::map<std::int64_t, QSeries>;
// The product of 1 - sign z^z_power q^(start + n step) for n = 0, 1, ...
struct LaurentQFactor {
    int sign = 1;
    std::int64_t z_power = 1;
    std::int64_t start = 0;
    std::int64_t step = 1;
};
// domain_error as above, for |z_power| > 1000 and for more than 64 factors.
[[nodiscard]] auto laurent_product_series(std::span<const LaurentQFactor> factors, std::size_t terms) -> Result<LaurentQSeries>;
// (q; q) (z; q) (q/z; q) = sum of (-1)^n q^(n(n-1)/2) z^n, by the sum: the identity of Jacobi.
[[nodiscard]] auto jacobi_triple_series(std::size_t terms) -> Result<LaurentQSeries>;
// (q; q) (z; q) (q/z; q) (q z^2; q^2) (q/z^2; q^2) = sum of q^((3n^2 - n)/2) z^(3n) (1 - z q^n), by the sum: the identity of Watson, in
// the form of Chen, Chu and Gu (arXiv:math/0504277).
[[nodiscard]] auto quintuple_series(std::size_t terms) -> Result<LaurentQSeries>;

// --- Rogers, Ramanujan, Andrews, Gordon -----------------------------------------------------------------

// The sum of q^(N_1^2 + .. + N_(k-1)^2 + N_i + .. + N_(k-1)) / ((q)_(N_1 - N_2) .. (q)_(N_(k-1))) over N_1 >= .. >= N_(k-1) >= 0, where (q)_n is
// (1 - q) .. (1 - q^n), for 1 <= i <= k and 2 <= k <= 50, else domain_error. k = 2 are the series of Rogers and Ramanujan: i = 2 the first
// one, i = 1 the second. The coefficients count the partitions in which parts at the distance k - 1 differ by at least 2, with
// fewer than i ones.
[[nodiscard]] auto andrews_gordon_series(std::int64_t k, std::int64_t i, std::size_t terms) -> Result<QSeries>;
// Its product: 1 / (1 - q^n) for all n that are not 0, i or -i modulo 2k + 1.
[[nodiscard]] auto andrews_gordon_product(std::int64_t k, std::int64_t i) -> Result<std::vector<QFactor>>;

}  // namespace nimblecas
