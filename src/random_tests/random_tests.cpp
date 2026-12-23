// Generators, the spectral test and the empirical tests.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_tests;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.diophantine;
import nimblecas.special;

namespace nimblecas::random_tests {

namespace {

constexpr std::uint64_t kMostRange = std::uint64_t{1} << 63;

// Sums of two numbers below m <= 2^63 fit.
auto add_mod(std::uint64_t a, std::uint64_t b, std::uint64_t m) -> std::uint64_t { return (a + b) % m; }
auto multiply_mod(std::uint64_t a, std::uint64_t b, std::uint64_t m) -> std::uint64_t {
    if (std::bit_width(a) + std::bit_width(b) <= 64) {
        return a * b % m;
    }
    std::uint64_t product = 0;
    for (; b != 0; b >>= 1) {
        product = (b & 1) != 0 ? add_mod(product, a, m) : product;
        a = add_mod(a, a, m);
    }
    return product;
}
auto step_round(std::size_t& place, std::size_t size) -> std::size_t {
    return std::exchange(place, place + 1 == size ? 0 : place + 1);
}
auto as_double(const BigInt& x) -> double {
    const std::string digits = x.to_string();
    double value = 0;
    std::from_chars(std::to_address(digits.begin()), std::to_address(digits.end()), value);
    return value;
}
auto refuse() -> Result<TestResult> { return make_error<TestResult>(MathError::domain_error); }
auto are_digits(std::span<const std::uint64_t> digits, std::uint64_t d) -> bool {
    return std::ranges::all_of(digits, [&](std::uint64_t x) { return x < d; });
}
auto are_units(std::span<const double> units) -> bool {
    return std::ranges::all_of(units, [](double u) { return u >= 0 && u < 1; });
}
auto chi_squared_tail(double statistic, double degrees) -> Result<double> {
    return gammainc_q(degrees / 2, statistic / 2);
}

}  // namespace

// ---- Generators --------------------------------------------------------------------------------

auto LinearCongruential::make(std::uint64_t m, std::uint64_t a, std::uint64_t c, std::uint64_t x)
    -> Result<LinearCongruential> {
    return m < 2 || m > kMostRange || std::max({a, c, x}) >= m
               ? make_error<LinearCongruential>(MathError::domain_error)
               : Result<LinearCongruential>{LinearCongruential{m, a, c, x}};
}
auto LinearCongruential::next() -> std::uint64_t {
    return x_ = add_mod(multiply_mod(a_, x_, m_), c_, m_);
}
auto LinearCongruential::skip(std::uint64_t steps) -> void {
    // The map of 1, 2, 4, ... steps is a linear one too.
    for (auto [a, c] = std::pair{a_, c_}; steps != 0; steps >>= 1) {
        if ((steps & 1) != 0) {
            x_ = add_mod(multiply_mod(a, x_, m_), c, m_);
        }
        c = add_mod(multiply_mod(a, c, m_), c, m_);
        a = multiply_mod(a, a, m_);
    }
}

auto LaggedFibonacci::make(LaggedOperation op, std::size_t short_lag, unsigned bits,
                           std::vector<std::uint64_t> first) -> Result<LaggedFibonacci> {
    const auto odd = [](std::uint64_t x) { return x % 2 == 1; };
    if (short_lag == 0 || short_lag >= first.size() || bits < 1 || bits > 63 ||
        !are_digits(first, std::uint64_t{1} << bits) || std::ranges::none_of(first, odd) ||
        (op == LaggedOperation::multiply && !std::ranges::all_of(first, odd))) {
        return make_error<LaggedFibonacci>(MathError::domain_error);
    }
    return LaggedFibonacci{op, short_lag, bits, std::move(first)};
}
auto LaggedFibonacci::next() -> std::uint64_t {
    std::uint64_t& far = last_.at(step_round(oldest_, last_.size()));
    const std::uint64_t near = last_.at(step_round(near_, last_.size()));
    switch (op_) {
        case LaggedOperation::add: far += near; break;
        case LaggedOperation::subtract: far -= near; break;
        case LaggedOperation::multiply: far *= near; break;
        case LaggedOperation::exclusive_or: far ^= near; break;
    }
    return far &= range() - 1;
}

auto SubtractWithBorrow::make(std::uint64_t b, std::size_t short_lag, std::vector<std::uint64_t> first,
                              bool borrow) -> Result<SubtractWithBorrow> {
    if (short_lag == 0 || short_lag >= first.size() || b < 2 || b > kMostRange || !are_digits(first, b)) {
        return make_error<SubtractWithBorrow>(MathError::domain_error);
    }
    return SubtractWithBorrow{b, short_lag, std::move(first), borrow};
}
auto SubtractWithBorrow::next() -> std::uint64_t {
    std::uint64_t& far = last_.at(step_round(oldest_, last_.size()));
    const std::uint64_t near = last_.at(step_round(near_, last_.size()));
    const std::uint64_t taken = far + (borrow_ ? 1 : 0);
    borrow_ = near < taken;
    return far = borrow_ ? near + b_ - taken : near - taken;
}

CombinedCongruential::CombinedCongruential(LinearCongruential first, LinearCongruential second)
    : first_(first.range() >= second.range() ? first : second),
      second_(first.range() >= second.range() ? second : first) {}
auto CombinedCongruential::next() -> std::uint64_t {
    const std::uint64_t x = first_.next();
    return add_mod(x, range() - second_.next(), range());
}

// ---- Theory ------------------------------------------------------------------------------------

auto has_full_period(const BigInt& m, const BigInt& a, const BigInt& c) -> Result<bool> {
    if (m.sign() <= 0) {
        return make_error<bool>(MathError::domain_error);
    }
    const BigInt one = BigInt::from_i64(1);
    if (BigInt::gcd(m, c) != one) {
        return false;
    }
    const auto divides = [&](const BigInt& d, const BigInt& x) {
        return x.mod(d).transform([](const BigInt& r) { return r.is_zero(); });
    };
    const BigInt four = BigInt::from_i64(4);
    // Every prime factor of m divides a - 1, and 4 does if it divides m.
    return integers::radical(m).and_then([&](const BigInt& primes) {
        return divides(primes, a.subtract(one)).and_then([&](bool all) {
            return divides(four, m).and_then([&](bool even_twice) {
                return divides(four, a.subtract(one)).transform([&](bool fits) { return all && (!even_twice || fits); });
            });
        });
    });
}

auto potency(const BigInt& m, const BigInt& a) -> Result<std::optional<std::size_t>> {
    using Answer = std::optional<std::size_t>;
    if (m.sign() <= 0) {
        return make_error<Answer>(MathError::domain_error);
    }
    // Each prime factor of m has an exponent below the number of bits of m.
    const BigInt b = a.subtract(BigInt::from_i64(1));
    Result<BigInt> power = BigInt::from_i64(1).mod(m);
    const std::size_t bits = m.to_string().size() * 4;
    for (std::size_t s = 0; power && s <= bits; ++s) {
        if (power->is_zero()) {
            return Answer{s};
        }
        power = std::move(power).and_then([&](const BigInt& p) { return p.multiply(b).mod(m); });
    }
    return power.transform([](const BigInt&) { return Answer{}; });
}

auto spectral_test(const BigInt& m, const BigInt& a, std::size_t most) -> Result<std::vector<SpectralValue>> {
    using Values = std::vector<SpectralValue>;
    if (most < 2 || most > 10 || m <= BigInt::from_i64(1)) {
        return make_error<Values>(MathError::domain_error);
    }
    // The vectors u with u1 + a u2 + ... + a^(t-1) u_t = 0 modulo m are a lattice: (m, 0, ...), and
    // -a^i in front of the i-th unit vector.
    diophantine::IntegerMatrix basis{{m}};
    Result<BigInt> power = a.mod(m);
    Result<Values> values = Values{};
    for (std::size_t t = 2; t <= most && values; ++t) {
        values = std::move(values).and_then([&](Values so_far) {
            return power.and_then([&](const BigInt& p) {
                std::ranges::for_each(basis, [](auto& row) { row.emplace_back(); });
                std::vector<BigInt> row(t);
                row.front() = p.negate();
                row.back() = BigInt::from_i64(1);
                basis.push_back(std::move(row));
                return diophantine::shortest_vector(basis);
            }).transform([&](std::vector<BigInt> u) {
                const BigInt square = std::ranges::fold_left(u, BigInt{}, [](const BigInt& sum, const BigInt& x) { return sum.add(x.multiply(x)); });
                const double half = static_cast<double>(t) / 2;
                const double log_merit = half * std::log(std::numbers::pi * as_double(square)) - std::lgamma(half + 1) - std::log(as_double(m));
                so_far.push_back({.dimension = t, .nu_squared = square, .shortest = std::move(u), .merit = std::exp(log_merit)});
                return std::move(so_far);
            });
        });
        power = std::move(power).and_then([&](const BigInt& p) { return p.multiply(a).mod(m); });
    }
    return values;
}

// ---- Chi-squared tests ---------------------------------------------------------------------------

auto pearson_test(std::span<const std::size_t> counts, std::span<const double> probabilities) -> Result<TestResult> {
    const double n = std::ranges::fold_left(counts, 0.0, [](double sum, std::size_t c) { return sum + static_cast<double>(c); });
    const double sum = std::ranges::fold_left(probabilities, 0.0, std::plus{});
    if (counts.size() != probabilities.size() || counts.size() < 2 || !(std::abs(sum - 1) < 1e-9) ||
        !std::ranges::all_of(probabilities, [&](double p) { return n * p >= 5 * (1 - 1e-12); })) {
        return refuse();
    }
    double statistic = 0;
    for (const auto& [count, p] : std::views::zip(counts, probabilities)) {
        const double deviation = static_cast<double>(count) - n * p;
        statistic += deviation * deviation / (n * p);
    }
    const auto degrees = static_cast<double>(counts.size() - 1);
    return chi_squared_tail(statistic, degrees).transform([&](double p) {
        return TestResult{.statistic = statistic, .degrees = degrees, .p_value = p};
    });
}

namespace {

auto uniform_test(const std::vector<std::size_t>& counts) -> Result<TestResult> {
    return pearson_test(counts, std::vector<double>(counts.size(), 1 / static_cast<double>(counts.size())));
}
// Puts neighbouring cells together until each has an expected number of 5 or more.
auto pooled_test(const std::vector<std::size_t>& counts, const std::vector<double>& probabilities) -> Result<TestResult> {
    const auto n = static_cast<double>(std::ranges::fold_left(counts, std::size_t{0}, std::plus{}));
    std::vector<std::size_t> cells;
    std::vector<double> shares;
    bool open = true;  // whether a new cell begins
    for (const auto& [count, p] : std::views::zip(counts, probabilities)) {
        if (open) {
            cells.push_back(0);
            shares.push_back(0);
        }
        cells.back() += count;
        shares.back() += p;
        open = n * shares.back() >= 5;
    }
    if (!open && cells.size() > 1) {
        const std::size_t count = cells.back();
        const double share = shares.back();
        cells.pop_back();
        shares.pop_back();
        cells.back() += count;
        shares.back() += share;
    }
    return pearson_test(cells, shares);
}

}  // namespace

auto frequency_test(std::span<const std::uint64_t> digits, std::uint64_t d) -> Result<TestResult> {
    return serial_test(digits, d, 1);
}

auto serial_test(std::span<const std::uint64_t> digits, std::uint64_t d, std::size_t k) -> Result<TestResult> {
    if (d == 0 || k == 0 || !are_digits(digits, d)) {
        return refuse();
    }
    const std::size_t groups = digits.size() / k;
    std::size_t cells = 1;
    for (std::size_t i = 0; i < k; ++i) {
        if (d > groups / cells) {  // then no cell can expect 5
            return refuse();
        }
        cells *= static_cast<std::size_t>(d);
    }
    std::vector<std::size_t> counts(cells);
    for (std::size_t g = 0; g < groups; ++g) {
        ++counts.at(std::ranges::fold_left(digits.subspan(g * k, k), std::size_t{0}, [&](std::size_t at, std::uint64_t x) {
            return at * static_cast<std::size_t>(d) + static_cast<std::size_t>(x);
        }));
    }
    return uniform_test(counts);
}

auto gap_test(std::span<const double> units, double low, double high, std::size_t most) -> Result<TestResult> {
    if (!(low >= 0 && low < high && high <= 1) || most == 0 || most > units.size() || !are_units(units)) {
        return refuse();
    }
    std::vector<std::size_t> counts(most + 1);
    std::size_t gap = 0;
    for (const double u : units) {
        if (u >= low && u < high) {
            ++counts.at(std::min(gap, most));
            gap = 0;
        } else {
            ++gap;
        }
    }
    const double p = high - low;
    std::vector<double> probabilities;
    double longer = 1;  // that a gap is at least so long
    for (std::size_t r = 0; r < most; ++r) {
        probabilities.push_back(longer * p);
        longer *= 1 - p;
    }
    probabilities.push_back(longer);
    return pearson_test(counts, probabilities);
}

namespace {

constexpr std::size_t kMostSteps = std::size_t{1} << 28;

}  // namespace

auto poker_probabilities(std::uint64_t d, std::size_t k) -> Result<std::vector<double>> {
    if (d == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    // Digit by digit: r different ones so far, and the next is one of them or not.
    const auto most = static_cast<std::size_t>(std::min<std::uint64_t>(d, k));
    if (most > 0 && k > kMostSteps / most) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    std::vector<double> chance(most + 1);
    chance.front() = 1;
    const auto all = static_cast<double>(d);
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t r = most; r > 0; --r) {
            chance[r] = chance[r] * static_cast<double>(r) / all + chance.at(r - 1) * (all - static_cast<double>(r - 1)) / all;
        }
        chance.front() = 0;
    }
    return chance;
}

auto poker_test(std::span<const std::uint64_t> digits, std::uint64_t d, std::size_t k) -> Result<TestResult> {
    if (d == 0 || k == 0 || k > digits.size() || !are_digits(digits, d)) {
        return refuse();
    }
    return poker_probabilities(d, k).and_then([&](const std::vector<double>& chance) {
        std::vector<std::size_t> counts(chance.size());
        for (std::size_t g = 0; g < digits.size() / k; ++g) {
            std::vector<std::uint64_t> hand(digits.subspan(g * k, k).begin(), digits.subspan(g * k, k).end());
            std::ranges::sort(hand);
            ++counts.at(static_cast<std::size_t>(std::ranges::unique(hand).begin() - hand.begin()));
        }
        return pooled_test(counts, chance);
    });
}

auto coupon_probabilities(std::uint64_t d, std::size_t most) -> Result<std::vector<double>> {
    if (d == 0 || d >= most) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (most > kMostSteps / d) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    const auto all = static_cast<double>(d);
    std::vector<double> chance;
    std::vector<double> have(static_cast<std::size_t>(d) + 1);  // the number of different digits
    have.front() = 1;
    for (std::size_t length = 1; length < most; ++length) {
        const double done = have.at(have.size() - 2) / all;  // the last one comes now
        for (std::size_t r = have.size() - 2; r > 0; --r) {
            have[r] = have[r] * static_cast<double>(r) / all + have.at(r - 1) * (all - static_cast<double>(r - 1)) / all;
        }
        have.front() = 0;
        if (length >= d) {
            chance.push_back(done);
        }
    }
    chance.push_back(std::ranges::fold_left(have | std::views::take(have.size() - 1), 0.0, std::plus{}));
    return chance;
}

auto coupon_collector_test(std::span<const std::uint64_t> digits, std::uint64_t d, std::size_t most) -> Result<TestResult> {
    if (most > digits.size() || !are_digits(digits, d)) {
        return refuse();
    }
    return coupon_probabilities(d, most).and_then([&](const std::vector<double>& chance) {
        std::vector<std::size_t> counts(chance.size());
        std::vector<bool> seen(static_cast<std::size_t>(d));
        std::size_t missing = seen.size();
        std::size_t length = 0;
        for (const std::uint64_t x : digits) {
            ++length;
            missing -= seen.at(static_cast<std::size_t>(x)) ? 0 : 1;
            seen.at(static_cast<std::size_t>(x)) = true;
            if (missing == 0) {
                ++counts.at(std::min(length, most) - seen.size());
                std::ranges::fill(seen, false);
                missing = seen.size();
                length = 0;
            }
        }
        return pearson_test(counts, chance);
    });
}

auto permutation_test(std::span<const double> units, std::size_t t) -> Result<TestResult> {
    if (t < 2 || t > 8 || !are_units(units)) {
        return refuse();
    }
    std::size_t cells = 1;
    for (std::size_t i = 2; i <= t; ++i) {
        cells *= i;
    }
    std::vector<std::size_t> counts(cells);
    for (std::size_t g = 0; g < units.size() / t; ++g) {
        const auto group = units.subspan(g * t, t);
        std::size_t at = 0;  // the inversions of each place are a number in factorial digits
        for (std::size_t i = 1; i < t; ++i) {
            if (std::ranges::contains(group.first(i), group[i])) {
                return refuse();
            }
            at = at * (i + 1) + static_cast<std::size_t>(std::ranges::count_if(group.first(i), [&](double u) { return u > group[i]; }));
        }
        ++counts.at(at);
    }
    return uniform_test(counts);
}

auto separate_runs_test(std::span<const double> units, std::size_t most) -> Result<TestResult> {
    if (most < 2 || most > 20 || !are_units(units)) {
        return refuse();
    }
    std::vector<std::size_t> counts(most);
    for (std::size_t start = 0; start < units.size();) {
        std::size_t end = start + 1;
        while (end < units.size() && units[end] > units.subspan(end - 1).front()) {
            ++end;
        }
        if (end < units.size()) {  // the run is over
            ++counts.at(std::min(end - start, most) - 1);
        }
        start = end + 1;
    }
    std::vector<double> chance;
    double at_least = 1;  // 1 / r!
    for (std::size_t r = 1; r < most; ++r) {
        const double longer = at_least / static_cast<double>(r + 1);
        chance.push_back(at_least - longer);
        at_least = longer;
    }
    chance.push_back(at_least);
    return pearson_test(counts, chance);
}

auto runs_test(std::span<const double> units) -> Result<TestResult> {
    if (units.size() < 4000 || !are_units(units)) {
        return refuse();
    }
    std::array<double, 6> counts{};
    std::size_t length = 1;
    for (const auto& [u, v] : units | std::views::pairwise) {
        if (v > u) {
            ++length;
        } else {
            ++counts.at(std::min<std::size_t>(length, 6) - 1);
            length = 1;
        }
    }
    ++counts.at(std::min<std::size_t>(length, 6) - 1);
    // The expected share of runs of each length, and the inverse of the matrix of covariances.
    constexpr std::array<double, 6> kShare{1.0 / 6, 5.0 / 24, 11.0 / 120, 19.0 / 720, 29.0 / 5040, 1.0 / 840};
    constexpr std::array<std::array<double, 6>, 6> kInverse{{{4529.4, 9044.9, 13568, 18091, 22615, 27892},
                                                             {9044.9, 18097, 27139, 36187, 45234, 55789},
                                                             {13568, 27139, 40721, 54281, 67852, 83685},
                                                             {18091, 36187, 54281, 72414, 90470, 111580},
                                                             {22615, 45234, 67852, 90470, 113262, 139476},
                                                             {27892, 55789, 83685, 111580, 139476, 172860}}};
    const auto n = static_cast<double>(units.size());
    double statistic = 0;
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            statistic += (counts.at(i) - n * kShare.at(i)) * (counts.at(j) - n * kShare.at(j)) * kInverse.at(i).at(j);
        }
    }
    statistic = std::max(statistic / (n - 6), 0.0);
    return chi_squared_tail(statistic, 6).transform([&](double p) {
        return TestResult{.statistic = statistic, .degrees = 6, .p_value = p};
    });
}

auto maximum_test(std::span<const double> units, std::size_t t, std::size_t cells) -> Result<TestResult> {
    if (t == 0 || cells < 2 || cells > units.size() || !are_units(units)) {
        return refuse();
    }
    std::vector<std::size_t> counts(cells);
    for (std::size_t g = 0; g < units.size() / t; ++g) {
        const double top = std::ranges::max(units.subspan(g * t, t));
        const auto at = static_cast<std::size_t>(std::pow(top, static_cast<double>(t)) * static_cast<double>(cells));
        ++counts.at(std::min(at, cells - 1));
    }
    return uniform_test(counts);
}

// ---- Collisions, birthdays, correlation ----------------------------------------------------------

auto collision_probabilities(std::uint64_t m, std::size_t n) -> Result<std::vector<double>> {
    if (m == 0) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (n > std::size_t{1} << 22) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    // Entry c after i values: i - c cells are taken. Far from the middle the chances are too small
    // to matter, and only a window is worked on.
    std::vector<double> chance(std::max<std::size_t>(n, 1));
    chance.front() = 1;
    const auto all = static_cast<double>(m);
    std::size_t low = 0;
    std::size_t high = 1;  // [low, high) has everything above 1e-20
    for (std::size_t i = 1; i < n; ++i) {
        high = std::min(high + 1, chance.size());
        for (std::size_t c = high; c-- > low;) {
            const double taken = std::min(static_cast<double>(i - std::min(c, i)), all);
            const double before = c > low ? chance.at(c - 1) * std::min((static_cast<double>(i - c) + 1) / all, 1.0) : 0;
            chance[c] = chance[c] * (1 - taken / all) + before;
        }
        while (low + 1 < high && chance[low] < 1e-20) {
            chance[low++] = 0;
        }
        while (low + 1 < high && chance.at(high - 1) < 1e-20) {
            chance.at(--high) = 0;
        }
    }
    return chance;
}

auto collision_test(std::span<const std::uint64_t> cells, std::uint64_t m) -> Result<CollisionResult> {
    if (cells.empty() || !are_digits(cells, m)) {
        return make_error<CollisionResult>(MathError::domain_error);
    }
    std::vector<std::uint64_t> sorted(cells.begin(), cells.end());
    std::ranges::sort(sorted);
    const auto different = static_cast<std::size_t>(std::ranges::unique(sorted).begin() - sorted.begin());
    const std::size_t collisions = cells.size() - different;
    return collision_probabilities(m, cells.size()).transform([&](const std::vector<double>& chance) {
        const auto sum = [](auto part) { return std::min(1.0, std::ranges::fold_left(part, 0.0, std::plus{})); };
        return CollisionResult{.collisions = collisions,
                               .at_most = sum(chance | std::views::take(collisions + 1)),
                               .at_least = sum(chance | std::views::drop(collisions))};
    });
}

auto birthday_spacings_test(std::span<const std::uint64_t> days, std::uint64_t m) -> Result<TestResult> {
    if (days.size() < 2 || !are_digits(days, m)) {
        return refuse();
    }
    std::vector<std::uint64_t> sorted(days.begin(), days.end());
    std::ranges::sort(sorted);
    std::vector<std::uint64_t> spacings{sorted.front() + (m - sorted.back())};
    for (const auto& [a, b] : sorted | std::views::pairwise) {
        spacings.push_back(b - a);
    }
    std::ranges::sort(spacings);
    const auto different = std::ranges::unique(spacings).begin() - spacings.begin();
    const auto equal = static_cast<double>(std::ssize(days) - different);
    const auto n = static_cast<double>(days.size());
    const double mean = n * n * n / (4 * static_cast<double>(m));
    // A Poisson variable reaches r with the chance that a gamma variable stays below the mean.
    return (equal == 0 ? Result<double>{1.0} : gammainc_p(equal, mean)).transform([&](double p) {
        return TestResult{.statistic = equal, .degrees = 0, .p_value = p};
    });
}

auto serial_correlation(std::span<const double> values, std::size_t lag) -> Result<CorrelationResult> {
    const std::size_t size = values.size();
    if (size < 3 || lag == 0 || lag >= size || lag >= size - lag || !std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
        return make_error<CorrelationResult>(MathError::domain_error);
    }
    const auto n = static_cast<double>(size);
    double mean = 0;
    for (const double v : values) {
        mean += v / n;
    }
    const double scale = std::ranges::max(values | std::views::transform([&](double v) { return std::abs(v - mean); }));
    if (!std::isfinite(scale)) {
        return make_error<CorrelationResult>(MathError::overflow);
    }
    if (scale == 0 || std::ranges::min(values) == std::ranges::max(values)) {
        return make_error<CorrelationResult>(MathError::undefined_value);
    }
    double products = 0;
    double squares = 0;
    for (std::size_t i = 0; i < size; ++i) {
        const double u = (values[i] - mean) / scale;
        products += u * ((values.subspan((i + lag) % size).front() - mean) / scale);
        squares += u * u;
    }
    const double c = std::clamp(products / squares, -1.0, 1.0);
    const double z = (c + 1 / (n - 1)) * (n - 1) * std::sqrt(n - 2) / n;
    return CorrelationResult{.coefficient = c, .z = z, .p_value = std::erfc(std::abs(z) / std::numbers::sqrt2)};
}

}  // namespace nimblecas::random_tests
