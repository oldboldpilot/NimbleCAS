// Fuzz tests for nimblecas.random_tests (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Generators are run beside their recurrences and beside those of the standard library; the theory
// is checked by brute force for small moduli; every statistic is counted again in the simplest way,
// and every distribution against the enumeration of all outcomes.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.random_tests;

using namespace nimblecas;
using namespace nimblecas::random_tests;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;
using Counts = std::vector<std::size_t>;
using Digits = std::vector<u64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto index(i64 n) -> std::size_t { return static_cast<std::size_t>(n); }
auto close(double a, double b) -> bool { return std::abs(a - b) <= 1e-9 * (1 + std::abs(a) + std::abs(b)); }
auto same(const Result<TestResult>& a, const Result<TestResult>& b) -> bool {
    return a.has_value() == b.has_value() && (!a || (close(a->statistic, b->statistic) && a->degrees == b->degrees && close(a->p_value, b->p_value)));
}
auto random_digits(i64 seed, i64 count, i64 d) -> Digits {
    std::mt19937_64 engine(static_cast<u64>(seed));
    Digits out(index(count));
    std::ranges::generate(out, [&] { return engine() % static_cast<u64>(d); });
    return out;
}
auto random_units(i64 seed, i64 count) -> std::vector<double> {
    std::mt19937_64 engine(static_cast<u64>(seed));
    std::vector<double> out(index(count));
    std::ranges::generate(out, [&] { return std::ldexp(static_cast<double>(engine() >> 11), -53); });
    return out;
}

// ---- Generators --------------------------------------------------------------------------------

auto congruential(u64 m, u64 a, u64 c, u64 x) -> fuzz::Verdict {
    const auto made = LinearCongruential::make(m, a, c, x);
    if (made.has_value() != (m >= 2 && m <= 1ULL << 63 && a < m && c < m && x < m)) {
        return "arguments misjudged";
    }
    if (!made) {
        m = m >> 1 | 2;
        a %= m;
        c %= m;
        x %= m;
    }
    auto g = LinearCongruential::make(m, a, c, x);
    if (!g) { return "make gives an error"; }
    auto far = *g;
    BigInt want = BigInt::from_u64(x);
    for (int i = 0; i < 20; ++i) {
        const auto mod_result = want.multiply(BigInt::from_u64(a)).add(BigInt::from_u64(c)).mod(BigInt::from_u64(m));
        if (!mod_result) { return "mod gives an error"; }
        want = *mod_result;
        if (BigInt::from_u64(g->next()) != want) {
            return "not a x + c";
        }
    }
    far.skip(20);
    if (far.state() != g->state() || g->range() != m) {
        return "skip";
    }
    // Skipping in two parts.
    auto once = *g;
    g->skip(a);
    g->skip(c);
    once.skip(a + c);
    return holds(g->state() == once.state(), "skip is not additive");
}
auto standard_engines(i64 seed) -> fuzz::Verdict {
    std::minstd_rand engine(static_cast<std::uint_fast32_t>(seed));
    auto g = LinearCongruential::make(2147483647, 48271, 0, static_cast<u64>(seed));
    if (!g) { return "make gives an error"; }
    for (int i = 0; i < 50; ++i) {
        if (g->next() != engine()) {
            return "minstd_rand";
        }
    }
    return fuzz::pass();
}
auto lagged(const std::vector<u64>& raw, i64 short_lag, i64 op_code, i64 bits) -> fuzz::Verdict {
    const auto op = static_cast<LaggedOperation>(op_code);
    const u64 range = u64{1} << bits;
    Digits x;
    std::ranges::transform(raw, std::back_inserter(x), [&](u64 v) { return (v | (op == LaggedOperation::multiply ? 1 : 0)) % range; });
    auto g = LaggedFibonacci::make(op, index(short_lag), static_cast<unsigned>(bits), x);
    const bool good = short_lag > 0 && index(short_lag) < x.size() && std::ranges::any_of(x, [](u64 v) { return v % 2 == 1; });
    if (g.has_value() != good) {
        return "arguments misjudged";
    }
    for (int i = 0; good && i < 60; ++i) {
        const u64 far = x.at(x.size() - raw.size());
        const u64 near = x.at(x.size() - index(short_lag));
        const std::array<u64, 4> values{far + near, far - near, far * near, far ^ near};
        x.push_back(values.at(index(op_code)) % range);
        if (g->next() != x.back()) {
            return "not the recurrence";
        }
    }
    return holds(!good || g->range() == range, "range");
}
auto borrowing(const std::vector<u64>& raw, i64 short_lag, u64 b, bool borrow) -> fuzz::Verdict {
    b = b % (u64{1} << 62) + 2;
    Digits x;
    std::ranges::transform(raw, std::back_inserter(x), [&](u64 v) { return v % b; });
    auto g = SubtractWithBorrow::make(b, index(short_lag), x, borrow);
    if (g.has_value() != (short_lag > 0 && index(short_lag) < x.size())) {
        return "arguments misjudged";
    }
    for (int i = 0; g && i < 60; ++i) {
        const auto value = static_cast<i64>(x.at(x.size() - index(short_lag))) - static_cast<i64>(x.at(x.size() - raw.size())) - (borrow ? 1 : 0);
        borrow = value < 0;
        x.push_back(borrow ? static_cast<u64>(value) + b : static_cast<u64>(value));
        if (g->next() != x.back() || g->range() != b) {
            return "not the recurrence";
        }
    }
    return fuzz::pass();
}
auto combined(i64 m1, i64 m2, i64 a1, i64 a2, i64 entries) -> fuzz::Verdict {
    const auto make = [](i64 m, i64 a) { return LinearCongruential::make(static_cast<u64>(m), static_cast<u64>(a % m), 1, 1); };
    auto first = make(m1, a1);
    auto second = make(m2, a2);
    if (!first || !second) { return "make gives an error"; }
    CombinedCongruential g(*first, *second);
    const i64 range = std::max(m1, m2);
    for (int i = 0; i < 30; ++i) {
        const auto x = static_cast<i64>(first->next());
        const auto y = static_cast<i64>(second->next());
        const i64 difference = m1 >= m2 ? x - y : y - x;
        if (g.next() != static_cast<u64>((difference + range) % range) || g.range() != static_cast<u64>(range)) {
            return "not the difference";
        }
    }
    // A shuffled sequence is made of the same values: all but the last ones, which are in the table.
    auto source = make(m1, a1);
    if (!source) { return "make gives an error"; }
    auto made = Shuffled<LinearCongruential>::make(*source, index(entries));
    if (!made) {
        return holds(entries == 0, "refused a table");
    }
    auto shuffled = *made;
    auto got = take(shuffled, 100);
    auto all = take(*source, 101 + index(entries));
    if (!got || !all) { return "take gives an error"; }
    std::ranges::sort(*got);
    std::ranges::sort(*all);
    return holds(std::ranges::includes(*all, *got) && shuffled.range() == source->range(), "shuffling makes up values");
}
auto units(i64 m, i64 x) -> fuzz::Verdict {
    auto g = LinearCongruential::make((1ULL << 63) - static_cast<u64>(m), 1, 0, static_cast<u64>(x));
    auto top = LinearCongruential::make(1ULL << 63, 1, (1ULL << 63) - 1, 0);
    if (!g || !top) { return "make gives an error"; }
    return zip_results(take_units(*g, 3), take_units(*top, 1)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(std::ranges::all_of(first, [](double u) { return u >= 0 && u < 1; }) && second.front() < 1 && take(*g, 0)->empty(), "outside [0, 1)"); })).value_or(fuzz::Verdict{"take_units gives an error"});
}

// ---- Theory ------------------------------------------------------------------------------------

auto full_period(i64 m, i64 a, i64 c) -> fuzz::Verdict {
    const auto big = [](i64 x) { return BigInt::from_i64(x); };
    std::set<i64> seen;
    i64 x = 0;
    while (seen.insert(x).second) {
        x = (a * x + c) % m;
    }
    // All values, and back to the first one.
    if (has_full_period(big(m), big(a), big(c)) != (std::ssize(seen) == m && x == 0)) {
        return "full period";
    }
    std::optional<std::size_t> want;
    i64 power = 1 % m;
    for (std::size_t s = 0; s < 12 && !want; ++s) {
        want = power == 0 ? std::optional{s} : want;
        power = power * ((a + m - 1) % m) % m;
    }
    return potency(big(m), big(a)).transform([&](const auto& value) -> fuzz::Verdict { return holds(value == want && !has_full_period(big(0), big(a), big(c)) && !potency(big(-m), big(a)), "potency"); }).value_or(fuzz::Verdict{"potency gives an error"});
}
auto spectral(i64 m, i64 a) -> fuzz::Verdict {
    const auto values = spectral_test(BigInt::from_i64(m), BigInt::from_i64(a), 4);
    if (!values) { return "spectral_test gives an error"; }
    // The least norm over a box that must hold the shortest vectors, by Hermite's bound for m below
    // 1000: 1.08 m^(1/2), 1.13 m^(1/3) and 1.19 m^(1/4).
    for (const auto& value : *values) {
        i64 best = m * m;
        const i64 side = value.dimension == 2 ? 36 : 12;
        const auto search = [&](const auto& self, std::size_t left, i64 sum, i64 norm, i64 power) -> void {
            if (left == 0) {
                // The first coordinate is the least residue of -sum.
                const i64 r = ((-sum % m) + m) % m;
                const i64 u = std::min(r, m - r);
                if (norm + u * u > 0) {
                    best = std::min(best, norm + u * u);
                }
                return;
            }
            for (i64 u = -side; u <= side; ++u) {
                self(self, left - 1, (sum + u * power) % m, norm + u * u, power * a % m);
            }
        };
        search(search, value.dimension - 1, 0, 0, a % m);
        if (value.nu_squared != BigInt::from_i64(best)) {
            return "a shorter vector exists, or none so short";
        }
        i64 power = 1;
        i64 sum = 0;
        BigInt norm;
        for (const BigInt& u : value.shortest) {
            sum = (sum + std::stoll(u.to_string()) * power) % m;
            norm = norm.add(u.multiply(u));
            power = power * a % m;
        }
        if (sum != 0 || norm != value.nu_squared) {
            return "not a vector of the lattice";
        }
        const double t = static_cast<double>(value.dimension);
        if (!close(value.merit, std::pow(std::numbers::pi * static_cast<double>(best), t / 2) / std::tgamma(t / 2 + 1) / static_cast<double>(m))) {
            return "merit";
        }
    }
    return holds(values->size() == 3, "dimensions");
}

// ---- Distributions -----------------------------------------------------------------------------

auto distributions(i64 d, i64 k) -> fuzz::Verdict {
    // All d^k sequences.
    const auto size = index(k);
    std::vector<double> different(std::min(index(d), size) + 1);
    std::size_t outcomes = 0;
    std::vector<double> lengths(size + 2);  // the length at which all digits have come, or more
    Digits word(size);
    while (true) {
        ++outcomes;
        std::set<u64> seen;
        std::size_t complete = size + 1;
        for (std::size_t i = 0; i < size; ++i) {
            seen.insert(word[i]);
            if (seen.size() == index(d)) {
                complete = std::min(complete, i + 1);
            }
        }
        different.at(seen.size()) += 1;
        lengths.at(complete) += 1;
        std::size_t i = 0;
        while (i < size && ++word[i] == static_cast<u64>(d)) {
            word[i++] = 0;
        }
        if (i == size) {
            break;
        }
    }
    const auto n = static_cast<double>(outcomes);
    const auto poker = poker_probabilities(static_cast<u64>(d), size);
    if (!poker) { return "poker_probabilities gives an error"; }
    if (!std::ranges::equal(*poker, different, [&](double p, double c) { return close(p, c / n); })) {
        return "poker";
    }
    const auto collisions = collision_probabilities(static_cast<u64>(d), size);
    if (!collisions) { return "collision_probabilities gives an error"; }
    for (std::size_t r = 0; r < different.size(); ++r) {
        if (r <= size && size - r < collisions->size() && !close(collisions->at(size - r), different[r] / n)) {
            return "collisions";
        }
    }
    if (!close(std::ranges::fold_left(*collisions, 0.0, std::plus{}), 1)) {
        return "collisions do not add up";
    }
    const auto coupons = coupon_probabilities(static_cast<u64>(d), size + 1);
    if (d > k) {
        return holds(!coupons, "accepted too short a length");
    }
    return holds(std::ranges::equal(*coupons, lengths | std::views::drop(d), [&](double p, double c) { return close(p, c / n); }), "coupons");
}
auto pearson(const std::vector<i64>& raw, i64 skew) -> fuzz::Verdict {
    Counts counts;
    std::ranges::transform(raw, std::back_inserter(counts), index);
    std::vector<double> chance;
    double sum = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        chance.push_back(static_cast<double>(1 + static_cast<i64>(i) % skew));
        sum += chance.back();
    }
    std::ranges::for_each(chance, [&](double& p) { p /= sum; });
    const auto n = static_cast<double>(std::accumulate(counts.begin(), counts.end(), std::size_t{0}));
    const auto got = pearson_test(counts, chance);
    if (counts.size() < 2 || std::ranges::min(chance) * n < 5) {
        return holds(!got || std::ranges::min(chance) * n > 4.99, "accepted too few");
    }
    double v = -n;
    for (std::size_t i = 0; i < counts.size(); ++i) {
        v += static_cast<double>(counts[i]) * static_cast<double>(counts[i]) / (n * chance.at(i));
    }
    const double k = static_cast<double>(counts.size() - 1);
    // With two degrees the tail is exp(-v / 2), with one it is erfc.
    const double tail = k == 2 ? std::exp(-v / 2) : k == 1 ? std::erfc(std::sqrt(std::max(v, 0.0) / 2)) : got->p_value;
    chance.front() *= 2;
    return holds(std::abs(got->statistic - v) < 1e-8 * (1 + n) && got->degrees == k && std::abs(got->p_value - tail) < 1e-6 && !pearson_test(counts, chance), "statistic");
}

// ---- Empirical tests -----------------------------------------------------------------------------

auto even(std::size_t cells) -> std::vector<double> { return std::vector<double>(cells, 1 / static_cast<double>(cells)); }

auto digit_tests(i64 seed, i64 count, i64 d) -> fuzz::Verdict {
    const Digits x = random_digits(seed, count, d);
    const auto base = static_cast<u64>(d);
    Counts single(index(d));
    Counts pairs(index(d * d));
    Counts triples(index(d * d * d));
    Counts hands(std::min<std::size_t>(index(d), 4) + 1);
    for (std::size_t i = 0; i < x.size(); ++i) {
        ++single.at(x[i]);
        if (i % 2 == 1) {
            ++pairs.at(x.at(i - 1) * base + x[i]);
        }
        if (i % 3 == 2) {
            ++triples.at((x.at(i - 2) * base + x.at(i - 1)) * base + x[i]);
        }
        if (i % 4 == 3) {
            ++hands.at(std::set<u64>{x[i], x.at(i - 1), x.at(i - 2), x.at(i - 3)}.size());
        }
    }
    if (!same(frequency_test(x, base), pearson_test(single, even(single.size()))) || !same(serial_test(x, base), pearson_test(pairs, even(pairs.size()))) ||
        !same(serial_test(x, base, 3), pearson_test(triples, even(triples.size())))) {
        return "frequency or serial";
    }
    // Hands of the least probable kinds are put together until five are expected.
    const auto chance = poker_probabilities(base, 4);
    if (!chance) { return "poker_probabilities gives an error"; }
    Counts cells;
    std::vector<double> shares;
    std::size_t c = 0;
    double p = 0;
    for (std::size_t r = 0; r < chance->size(); ++r) {
        c += hands.at(r);
        p += chance->at(r);
        if (p * static_cast<double>(x.size() / 4) >= 5) {
            cells.push_back(std::exchange(c, 0));
            shares.push_back(std::exchange(p, 0.0));
        }
    }
    if (p > 0 && !cells.empty()) {
        cells.back() += c;
        shares.back() += p;
    }
    if (!same(poker_test(x, base, 4), pearson_test(cells, shares))) {
        return "poker";
    }
    const std::size_t most = index(2 * d + 1);
    Counts lengths(most - index(d) + 1);
    std::set<u64> seen;
    std::size_t length = 0;
    for (const u64 v : x) {
        seen.insert(v);
        ++length;
        if (seen.size() == index(d)) {
            ++lengths.at(std::min(length, most) - index(d));
            seen.clear();
            length = 0;
        }
    }
    const auto coupon_probabilities_result = coupon_probabilities(base, most);
    if (!coupon_probabilities_result) { return "coupon_probabilities gives an error"; }
    if (!same(coupon_collector_test(x, base, most), pearson_test(lengths, *coupon_probabilities_result))) {
        return "coupon collector";
    }
    return holds(!frequency_test(x, base - 1) || !std::ranges::contains(x, base - 1), "accepted a digit too large");
}
auto unit_tests(i64 seed, i64 count, i64 low, i64 width) -> fuzz::Verdict {
    const auto u = random_units(seed, count);
    const double a = static_cast<double>(low) / 10;
    const double b = std::min(1.0, a + static_cast<double>(width) / 10);
    Counts gaps(5);
    std::optional<std::size_t> before;
    for (std::size_t i = 0; i < u.size(); ++i) {
        if (u[i] >= a && u[i] < b) {
            ++gaps.at(std::min<std::size_t>(before ? i - *before - 1 : i, 4));
            before = i;
        }
    }
    const double p = b - a;
    const double q = 1 - p;
    if (!same(gap_test(u, a, b, 4), pearson_test(gaps, std::vector<double>{p, p * q, p * q * q, p * q * q * q, q * q * q * q}))) {
        return "gap";
    }
    std::map<std::vector<std::size_t>, std::size_t> orders;
    Counts tops(6);
    for (std::size_t i = 0; i + 3 <= u.size(); i += 3) {
        const auto group = std::span(u).subspan(i, 3);
        std::vector<std::size_t> order{0, 1, 2};
        std::ranges::sort(order, {}, [&](std::size_t k) { return group[k]; });
        ++orders[order];
        const double top = std::max({group[0], group[1], group[2]});
        ++tops.at(std::min<std::size_t>(5, static_cast<std::size_t>(6 * top * top * top)));
    }
    Counts by_order = orders | std::views::values | std::ranges::to<Counts>();
    by_order.resize(6);
    if (!same(permutation_test(u, 3), pearson_test(by_order, even(6))) || !same(maximum_test(u, 3, 6), pearson_test(tops, even(6)))) {
        return "permutation or maximum";
    }
    Counts runs(3);
    std::size_t length = 1;
    for (std::size_t i = 1; i < u.size(); ++i) {
        if (u[i] > u.at(i - 1)) {
            ++length;
        } else {
            ++runs.at(std::min<std::size_t>(length, 3) - 1);
            length = 1;
            ++i;  // the value behind the run
        }
    }
    return holds(same(separate_runs_test(u, 3), pearson_test(runs, std::vector<double>{0.5, 1.0 / 3, 1.0 / 6})), "separate runs");
}
auto long_runs(i64 seed, i64 extra) -> fuzz::Verdict {
    const auto u = random_units(seed, 4000 + extra);
    const auto r = runs_test(u);
    // Complement and reversal keep ascending runs; a sorted piece is noticed.
    auto mirrored = u | std::views::reverse | std::views::transform([](double x) { return 1 - x; }) | std::ranges::to<std::vector<double>>();
    std::ranges::replace(mirrored, 1.0, 0.5);
    auto sorted = u;
    std::ranges::sort(sorted.begin(), sorted.begin() + 400);
    return zip_results(runs_test(mirrored), runs_test(sorted)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(r && r->degrees == 6 && std::abs(r->statistic - first.statistic) < 1e-6 && r->p_value > 1e-7 && r->p_value <= 1 &&
                     second.p_value < 1e-4 && !runs_test(std::span(u).first(3999)), "runs"); })).value_or(fuzz::Verdict{"runs_test gives an error"});
}
auto collisions(i64 seed, i64 count, i64 m) -> fuzz::Verdict {
    const Digits x = random_digits(seed, count, m);
    const auto got = collision_test(x, static_cast<u64>(m));
    const std::size_t want = x.size() - std::set<u64>(x.begin(), x.end()).size();
    if (!got || got->collisions != want) {
        return "collisions";
    }
    const auto chance = collision_probabilities(static_cast<u64>(m), x.size());
    if (!chance) { return "collision_probabilities gives an error"; }
    if (!close(got->at_most + got->at_least, 1 + chance->at(want)) || got->at_most < 0 || got->at_least > 1 + 1e-12) {
        return "tails";
    }
    // Spacings: the number of pairs of equal neighbours in sorted order.
    Digits days = x;
    std::ranges::sort(days);
    std::multiset<u64> spacings;
    for (std::size_t i = 0; i < days.size(); ++i) {
        spacings.insert(i == 0 ? days.front() + static_cast<u64>(m) - days.back() : days[i] - days.at(i - 1));
    }
    const auto equal = spacings.size() - std::set<u64>(spacings.begin(), spacings.end()).size();
    const auto birthday = birthday_spacings_test(x, static_cast<u64>(m));
    if (x.size() < 2) {
        return holds(!birthday, "accepted one birthday");
    }
    // The Poisson tail by its series.
    const double n = static_cast<double>(x.size());
    const double mean = n * n * n / (4 * static_cast<double>(m));
    double below = 0;
    for (std::size_t r = 0; r < equal; ++r) {
        below += std::exp(static_cast<double>(r) * std::log(mean) - mean - std::lgamma(static_cast<double>(r) + 1));
    }
    return holds(birthday->statistic == static_cast<double>(equal) && std::abs(birthday->p_value - (1 - below)) < 1e-6, "birthday spacings");
}
auto correlation(const std::vector<double>& v, i64 lag, double scale) -> fuzz::Verdict {
    const auto got = serial_correlation(v, index(lag));
    if (v.size() < 3 || lag < 1 || 2 * index(lag) >= v.size()) {
        return holds(got.error_or(MathError::overflow) == MathError::domain_error, "arguments misjudged");
    }
    if (std::ranges::min(v) == std::ranges::max(v)) {
        return holds(got.error_or(MathError::overflow) == MathError::undefined_value, "equal values");
    }
    const double n = static_cast<double>(v.size());
    double sum = 0;
    double squares = 0;
    double products = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
        sum += v[i];
        squares += v[i] * v[i];
        products += v[i] * v.at((i + index(lag)) % v.size());
    }
    const double want = (n * products - sum * sum) / (n * squares - sum * sum);
    auto moved = v;
    std::ranges::for_each(moved, [&](double& x) { x = x * scale + 1; });
    const double noise = 1e-9 * n * squares / (n * squares - sum * sum);
    return serial_correlation(moved, index(lag)).transform([&](const auto& value) -> fuzz::Verdict { return holds(std::abs(got->coefficient - want) < noise && std::abs(value.coefficient - want) < noise * (1 + 1 / scale) &&
                     std::abs(got->z - (want + 1 / (n - 1)) * (n - 1) / n * std::sqrt(n - 2)) < noise * n && got->p_value >= 0 && got->p_value <= 1, "coefficient"); }).value_or(fuzz::Verdict{"serial_correlation gives an error"});
}

// ---- Arguments of any size -----------------------------------------------------------------------

// A generator that does not keep its promise: it gives what it likes, and has the range 0.
struct Liar {
    u64 x = 0;
    auto next() -> u64 { return x += 0x9E3779B97F4A7C15; }
    [[nodiscard]] auto range() const -> u64 { return x & 1; }
};
auto any_size(u64 a, u64 b, u64 x) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    Liar liar{x};
    auto shuffled = Shuffled<Liar>::make(liar, n % 100 + (n > kMostNumbers ? n / 2 : 0));
    if (shuffled) {
        static_cast<void>(take(*shuffled, 5));
    }
    if (const auto u = take_units(liar, n > 1000 ? n | kMostNumbers << 1 : n); u.has_value() != (n <= 1000) || (u && !std::ranges::all_of(*u, [](double v) { return v < 1; }))) {
        return "take_units";
    }
    const auto quick = [](std::size_t steps) { return steps > 5000 ? steps | std::size_t{1} << 40 : steps; };
    const auto sums_to_one = [](const auto& p) { return !p || close(std::ranges::fold_left(*p, 0.0, std::plus{}), 1); };
    if (!sums_to_one(poker_probabilities(a, quick(k))) || !sums_to_one(coupon_probabilities(a, quick(k))) || !sums_to_one(collision_probabilities(a, quick(k)))) {
        return "probabilities";
    }
    const Digits digits{x, x / 2, x / 3, 0, 1};
    const std::vector<double> units{0.5, 0.25, 0.125, 0.75};
    static_cast<void>(frequency_test(digits, a));
    static_cast<void>(birthday_spacings_test(digits, a));
    static_cast<void>(collision_test(digits, a));
    static_cast<void>(pearson_test(Counts{n, k}, std::vector<double>{0.5, 0.5}));
    const bool inside = std::ranges::max(digits) < a;
    return holds((inside || (!serial_test(digits, a, k) && !poker_test(digits, a, k) && !coupon_collector_test(digits, a, k))) && (k < 5 || (!poker_test(digits, a, k | 8) && !coupon_collector_test(digits, a, k | 8))) &&
                     (k < 5 || (!gap_test(units, 0, 0.5, k) && !permutation_test(units, k | 8) && !maximum_test(units, k, k) && !serial_correlation(units, k))) &&
                     (k <= 20 || !separate_runs_test(units, k)) && (n <= 10 || !spectral_test(BigInt::from_i64(9), BigInt::from_i64(2), n)) &&
                     (a <= 1ULL << 63 || !LinearCongruential::make(a, 1, 1, 1)) && !LaggedFibonacci::make(LaggedOperation::add, n | 8, 8, {1, 3}) &&
                     (k == 0 || k > 63 ? !LaggedFibonacci::make(LaggedOperation::add, 1, static_cast<unsigned>(std::min<std::size_t>(k, 1U << 31)), {1, 1}) : true) &&
                     !SubtractWithBorrow::make(100, n | 8, {1, 3}), "accepted what does not fit");
}

}  // namespace

auto main() -> int {
    const auto word = fuzz::Arbitrary<u64>::make();
    const auto seeds = fuzz::integers(1, 1000000);
    const auto below = fuzz::mixed(fuzz::mapped(fuzz::integers(0, 9), [](i64 x) { return static_cast<u64>(x); }), word, 0.3);
    const auto small = fuzz::mapped(fuzz::integers(0, 40), [](i64 x) { return static_cast<u64>(x); });
    return fuzz::Suite("fuzz: nimblecas.random_tests", 200)
        .law("LinearCongruential", congruential, below, below, below, below)
        .law("standard_engines", standard_engines, seeds)
        .law("LaggedFibonacci", lagged, fuzz::vectors_of(word, 0, 9), fuzz::integers(0, 9), fuzz::integers(0, 3), fuzz::integers(1, 63))
        .law("SubtractWithBorrow", borrowing, fuzz::vectors_of(word, 0, 9), fuzz::integers(0, 9), word, fuzz::Arbitrary<bool>::make())
        .law("CombinedCongruential", combined, fuzz::integers(2, 500), fuzz::integers(2, 500), fuzz::integers(0, 499), fuzz::integers(0, 499), fuzz::integers(0, 20))
        .function("take", units, fuzz::integers(0, 5000), fuzz::integers(0, std::numeric_limits<i64>::max() - 5001))
        .function("take_units", units, fuzz::integers(0, 5000), fuzz::integers(0, std::numeric_limits<i64>::max() - 5001))
        .function("has_full_period", full_period, fuzz::integers(1, 200), fuzz::integers(0, 199), fuzz::integers(0, 199))
        .function("potency", full_period, fuzz::one_of(std::vector<i64>{4, 8, 9, 16, 27, 36, 64, 81, 100, 128, 144}), fuzz::integers(0, 99), fuzz::integers(0, 99))
        .function("spectral_test", spectral, fuzz::integers(2, 1000), fuzz::integers(1, 999))
        .function("poker_probabilities", distributions, fuzz::integers(1, 5), fuzz::integers(1, 6))
        .function("coupon_probabilities", distributions, fuzz::integers(1, 4), fuzz::integers(1, 7))
        .function("collision_probabilities", distributions, fuzz::integers(1, 5), fuzz::integers(1, 6))
        .function("pearson_test", pearson, fuzz::vectors_of(fuzz::integers(0, 60), 0, 6), fuzz::integers(1, 4))
        .function("frequency_test", digit_tests, seeds, fuzz::integers(1, 800), fuzz::integers(1, 7))
        .function("serial_test", digit_tests, seeds, fuzz::integers(1, 800), fuzz::integers(1, 5))
        .function("poker_test", digit_tests, seeds, fuzz::integers(1, 800), fuzz::integers(1, 9))
        .function("coupon_collector_test", digit_tests, seeds, fuzz::integers(1, 2000), fuzz::integers(1, 4))
        .function("gap_test", unit_tests, seeds, fuzz::integers(1, 600), fuzz::integers(0, 9), fuzz::integers(1, 10))
        .function("permutation_test", unit_tests, seeds, fuzz::integers(1, 600), fuzz::integers(0, 9), fuzz::integers(1, 10))
        .function("separate_runs_test", unit_tests, seeds, fuzz::integers(1, 600), fuzz::integers(0, 9), fuzz::integers(1, 10))
        .function("maximum_test", unit_tests, seeds, fuzz::integers(1, 600), fuzz::integers(0, 9), fuzz::integers(1, 10))
        .function("runs_test", long_runs, seeds, fuzz::integers(0, 500))
        .function("collision_test", collisions, seeds, fuzz::integers(1, 80), fuzz::integers(1, 3000))
        .function("birthday_spacings_test", collisions, seeds, fuzz::integers(1, 40), fuzz::integers(1000, 100000))
        .function("serial_correlation", correlation, fuzz::vectors_of(fuzz::reals(-3, 3), 0, 20), fuzz::integers(0, 10), fuzz::reals(0.1, 5))
        .law("any_size", any_size, below, below, word)
        .law("any_size_small", any_size, small, small, small)
        .run();
}
