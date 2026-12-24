// Eta quotients: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eta_quotients;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigmatrix;
import nimblecas.modular_functions;
import nimblecas.q_products;

namespace nimblecas {
namespace {

using Exponents = std::map<std::int64_t, std::int64_t>;

constexpr std::int64_t kMaxCuspLevel = 1'000'000'000;
constexpr std::int64_t kMaxCoefficients = 10'000;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto quotient(const BigRational& a, const BigRational& b) -> BigRational { return a.divide(b).value_or(BigRational{}); }  // b is not 0
auto floor_of(const BigRational& v) -> BigInt {
    const BigInt cut = v.numerator().divide(v.denominator()).value_or(BigInt{});
    return v.sign() < 0 && !v.is_integer() ? cut - BigInt::from_i64(1) : cut;
}

// The primes of n >= 1 with their exponents.
auto prime_powers(std::int64_t n) -> std::vector<std::pair<std::int64_t, int>> {
    std::vector<std::pair<std::int64_t, int>> out;
    for (std::int64_t p = 2; p * p <= n; ++p) {
        int count = 0;
        for (; n % p == 0; n /= p) {
            ++count;
        }
        if (count > 0) {
            out.emplace_back(p, count);
        }
    }
    if (n > 1) {
        out.emplace_back(n, 1);
    }
    return out;
}
auto divisors_of(std::int64_t n) -> std::vector<std::int64_t> {
    std::vector<std::int64_t> out;
    for (std::int64_t d = 1; d * d <= n; ++d) {
        if (n % d == 0) {
            out.push_back(d);
            if (d * d != n) {
                out.push_back(n / d);
            }
        }
    }
    std::ranges::sort(out);
    return out;
}
auto units_modulo(std::int64_t n) -> std::int64_t {
    return std::ranges::fold_left(prime_powers(n), n, [](std::int64_t v, const auto& p) { return v / p.first * (p.first - 1); });
}

auto common_multiple(const Exponents& exponents) -> std::int64_t {
    return std::ranges::fold_left(exponents | std::views::keys, std::int64_t{1}, [](std::int64_t a, std::int64_t d) { return std::lcm(a, d); });
}

// The product of d^r_d without square factors.
auto square_class(const EtaQuotient& f) -> BigInt {
    std::set<std::int64_t> odd;
    for (const auto& [d, r] : f.exponents()) {
        for (const auto& [p, count] : prime_powers(d)) {
            if (count * (r % 2) % 2 != 0 && !odd.insert(p).second) {
                odd.erase(p);
            }
        }
    }
    return std::ranges::fold_left(odd, BigInt::from_i64(1), [](const BigInt& v, std::int64_t p) { return v * BigInt::from_i64(p); });
}

// N / (24 gcd(d, N/d) d) times the sum of gcd(d, t)^2 r_t / t.
auto order_at(const EtaQuotient& f, std::int64_t level, std::int64_t d) -> BigRational {
    BigRational sum;
    for (const auto& [t, r] : f.exponents()) {
        const BigRational g = whole(std::gcd(d, t));
        sum = sum.add(quotient(g.multiply(g).multiply(whole(r)), whole(t)));
    }
    return quotient(sum.multiply(whole(level / d / std::gcd(d, level / d))), whole(24));
}

auto all_orders(const EtaQuotient& f, const std::function<bool(const BigRational&)>& holds) -> bool {
    const std::int64_t level = common_multiple(f.exponents());
    return std::ranges::all_of(divisors_of(level), [&](std::int64_t d) { return holds(order_at(f, level, d)); });
}

// The least level for the congruences of Gordon, Hughes and Newman; the powers of q have to be whole.
auto least_level(const EtaQuotient& f) -> std::int64_t {
    const std::int64_t common = common_multiple(f.exponents());
    std::int64_t sum = 0;
    for (const auto& [d, r] : f.exponents()) {
        sum = (sum + common / d % 24 * (r % 24)) % 24;
    }
    return common * (24 / std::gcd(std::int64_t{24}, sum));
}

// Whether the sum of c_i f_i is 0 for quotients f_i / f_1 of weight 0 that are functions on X_0(level).
auto class_vanishes(const std::vector<std::pair<EtaQuotient, BigRational>>& members) -> Result<EtaRelation> {
    if (members.size() == 1) {
        return EtaRelation{false, 1};
    }
    return members.front().first.pow(-1).and_then([&](const EtaQuotient& inverse) -> Result<EtaRelation> {
        std::vector<EtaQuotient> ratios;
        std::int64_t level = 1;
        for (const EtaQuotient& f : members | std::views::keys) {
            const auto ratio = f.multiply(inverse);
            if (!ratio.transform([&](const EtaQuotient& g) {
                    level = std::lcm(level, least_level(g));
                    ratios.push_back(g);
                }) || level > kMaxCuspLevel) {
                return make_error<EtaRelation>(MathError::not_implemented);
            }
        }
        // A function that is not 0 has the sum of orders 0, and at a cusp not less than the least of those of its terms.
        BigRational bound;
        for (const std::int64_t d : divisors_of(level)) {
            if (d != level) {
                const auto least = std::ranges::min(ratios | std::views::transform([&](const EtaQuotient& g) { return order_at(g, level, d); }));
                bound = bound.subtract(least.multiply(whole(units_modulo(std::gcd(d, level / d)))));
            }
        }
        const auto start = std::ranges::min(ratios | std::views::transform(&EtaQuotient::leading_power));
        const auto count = (floor_of(bound.subtract(start)) + BigInt::from_i64(1)).to_i64().value_or(kMaxCoefficients + 1);
        if (count > kMaxCoefficients) {
            return make_error<EtaRelation>(MathError::not_implemented);
        }
        std::vector<BigRational> sum(static_cast<std::size_t>(count));
        for (const auto& [g, member] : std::views::zip(ratios, members)) {
            const std::int64_t skip = floor_of(g.leading_power().subtract(start)).to_i64().value_or(count);
            if (skip >= count) {
                continue;
            }
            const auto added = g.series(static_cast<std::size_t>(count - skip)).transform([&](const QSeries& series) {
                for (const auto& [to, c] : std::views::zip(sum | std::views::drop(skip), series)) {
                    to = to.add(member.second.multiply(BigRational::from_bigint(c)));
                }
            });
            if (!added) {
                return make_error<EtaRelation>(MathError::not_implemented);
            }
        }
        return EtaRelation{std::ranges::all_of(sum, &BigRational::is_zero), count};
    });
}

// The solutions of the sum of counts_j x_j = total in whole x_j >= 0, the last count being 1; how many there are, at most the limit.
auto solution_count(const std::vector<std::int64_t>& counts, std::int64_t total, double limit) -> double {
    std::vector<double> ways(static_cast<std::size_t>(total) + 1, 0.0);
    ways.front() = 1.0;
    for (const std::int64_t c : counts) {
        for (const auto& [to, from] : std::views::zip(ways | std::views::drop(c), ways)) {
            to = std::min(limit, to + from);
        }
    }
    return ways.back();
}

// The exponents r = matrix x / denominator, for x the doubled orders at the cusps.
struct OrderInverse {
    std::vector<std::vector<std::int64_t>> columns;
    std::int64_t denominator = 1;
};
auto order_inverse(std::int64_t level, const std::vector<std::int64_t>& divisors) -> Result<OrderInverse> {
    std::vector<std::vector<BigRational>> rows;
    for (const std::int64_t d : divisors) {
        std::vector<BigRational> row;
        for (const std::int64_t t : divisors) {
            row.push_back(EtaQuotient::make({{t, 1}}).transform([&](const EtaQuotient& f) { return order_at(f, level, d).multiply(whole(2)); }).value_or(BigRational{}));
        }
        rows.push_back(std::move(row));
    }
    return BigMatrix::from_rows(rows).and_then([&](const BigMatrix& m) { return m.solve(BigMatrix::identity(divisors.size())); }).and_then([&](const BigMatrix& inverse) -> Result<OrderInverse> {
        BigInt common = BigInt::from_i64(1);
        for (std::size_t i = 0; i < divisors.size(); ++i) {
            for (std::size_t j = 0; j < divisors.size(); ++j) {
                const BigInt den = inverse.at(i, j).denominator();
                common = common * den.divide(BigInt::gcd(common, den)).value_or(den);
            }
        }
        OrderInverse out;
        out.denominator = common.to_i64().value_or(0);
        for (std::size_t j = 0; j < divisors.size(); ++j) {
            std::vector<std::int64_t> column;
            for (std::size_t i = 0; i < divisors.size(); ++i) {
                column.push_back(inverse.at(i, j).multiply(BigRational::from_bigint(common)).numerator().to_i64().value_or(0));
            }
            out.columns.push_back(std::move(column));
        }
        return out.denominator == 0 ? make_error<OrderInverse>(MathError::not_implemented) : Result<OrderInverse>{std::move(out)};
    });
}

}  // namespace

// --- The class ----------------------------------------------------------------------------------------

auto EtaQuotient::make(std::map<std::int64_t, std::int64_t> exponents) -> Result<EtaQuotient> {
    std::erase_if(exponents, [](const auto& e) { return e.second == 0; });
    std::int64_t common = 1;
    for (const auto& [d, r] : exponents) {
        if (d < 1 || d > kMaxLevel || r > kMaxExponent || r < -kMaxExponent) {
            return make_error<EtaQuotient>(MathError::domain_error);
        }
        common = std::lcm(common, d);
        if (common > kMaxLevel) {
            return make_error<EtaQuotient>(MathError::domain_error);
        }
    }
    EtaQuotient out;
    out.exponents_ = std::move(exponents);
    return out;
}

auto EtaQuotient::to_string() const -> std::string {
    std::string out;
    for (const auto& [d, r] : exponents_) {
        out += std::format("{}eta({}z){}", out.empty() ? "" : " ", d == 1 ? std::string{} : std::to_string(d), r == 1 ? std::string{} : std::format("^{}", r));
    }
    return out.empty() ? "1" : out;
}

auto EtaQuotient::weight() const -> BigRational {
    return quotient(whole(std::ranges::fold_left(exponents_ | std::views::values, std::int64_t{0}, std::plus{})), whole(2));
}

auto EtaQuotient::leading_power() const -> BigRational {
    return quotient(std::ranges::fold_left(exponents_, BigRational{}, [](const BigRational& sum, const auto& e) { return sum.add(whole(e.first).multiply(whole(e.second))); }), whole(24));
}

auto EtaQuotient::series(std::size_t terms) const -> Result<QSeries> {
    std::vector<QFactor> factors;
    for (const auto& [d, r] : exponents_) {
        factors.push_back({1, d, d, r});
    }
    return product_series(factors, terms);
}

auto EtaQuotient::multiply(const EtaQuotient& o) const -> Result<EtaQuotient> {
    Exponents sum = exponents_;
    for (const auto& [d, r] : o.exponents_) {
        sum[d] += r;
    }
    return make(std::move(sum));
}

auto EtaQuotient::pow(std::int64_t exponent) const -> Result<EtaQuotient> {
    if (exponent > kMaxExponent || exponent < -kMaxExponent) {
        return exponents_.empty() ? Result<EtaQuotient>{*this} : make_error<EtaQuotient>(MathError::domain_error);
    }
    Exponents out;
    for (const auto& [d, r] : exponents_) {
        out.emplace(d, r * exponent);
    }
    return make(std::move(out));
}

auto EtaQuotient::rescaled(std::int64_t m) const -> Result<EtaQuotient> {
    if (m < 1 || m > kMaxLevel) {
        return make_error<EtaQuotient>(MathError::domain_error);
    }
    Exponents out;
    for (const auto& [d, r] : exponents_) {
        out.emplace(d * m, r);
    }
    return make(std::move(out));
}

// --- Modular forms ------------------------------------------------------------------------------------

auto eta_level(const EtaQuotient& f) -> Result<EtaLevel> {
    const BigRational weight = f.weight();
    if (!weight.is_integer() || !f.leading_power().is_integer()) {
        return make_error<EtaLevel>(MathError::domain_error);
    }
    const bool odd = !quotient(weight, whole(2)).is_integer();
    const BigInt s = square_class(f);
    return EtaLevel{least_level(f), odd ? s.negate() : s};
}

auto eta_cusps(const EtaQuotient& f, std::int64_t level) -> Result<std::vector<EtaCusps>> {
    if (level < 1 || level > kMaxCuspLevel || level % common_multiple(f.exponents()) != 0) {
        return make_error<std::vector<EtaCusps>>(MathError::domain_error);
    }
    std::vector<EtaCusps> out;
    for (const std::int64_t d : divisors_of(level)) {
        const std::int64_t common = std::gcd(d, level / d);
        out.push_back({d, units_modulo(common), level / d / common, order_at(f, level, d)});
    }
    return out;
}

auto is_holomorphic(const EtaQuotient& f) -> bool {
    return all_orders(f, [](const BigRational& v) { return v.sign() >= 0; });
}
auto is_cuspidal(const EtaQuotient& f) -> bool {
    return all_orders(f, [](const BigRational& v) { return v.sign() > 0; });
}

auto gamma0_index(std::int64_t level) -> Result<BigInt> {
    if (level < 1 || level > kMaxCuspLevel) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return BigInt::from_i64(std::ranges::fold_left(prime_powers(level), level, [](std::int64_t v, const auto& p) { return v / p.first * (p.first + 1); }));
}

auto fricke_image(const EtaQuotient& f, std::int64_t level) -> Result<EtaFricke> {
    if (level < 1 || level > EtaQuotient::kMaxLevel || level % common_multiple(f.exponents()) != 0) {
        return make_error<EtaFricke>(MathError::domain_error);
    }
    Exponents image;
    BigRational square = whole(1);
    for (const auto& [d, r] : f.exponents()) {
        if (r > 10'000 || r < -10'000) {
            return make_error<EtaFricke>(MathError::not_implemented);
        }
        image.emplace(level / d, r);
        square = square.multiply(whole(level / d).pow(r).value_or(BigRational{}));
    }
    return EtaQuotient::make(std::move(image)).transform([&](const EtaQuotient& g) { return EtaFricke{g, square}; });
}

auto eta_relation(std::span<const EtaTerm> terms) -> Result<EtaRelation> {
    std::map<EtaQuotient, BigRational> sum;
    for (const EtaTerm& t : terms) {
        BigRational& c = sum[t.quotient];
        c = c.add(t.coefficient);
    }
    std::map<std::tuple<BigRational, BigRational, BigInt>, std::vector<std::pair<EtaQuotient, BigRational>>> classes;
    for (const auto& [f, c] : sum) {
        if (!c.is_zero()) {
            const BigRational power = f.leading_power();
            classes[{f.weight(), power.subtract(BigRational::from_bigint(floor_of(power))), square_class(f)}].emplace_back(f, c);
        }
    }
    Result<EtaRelation> out = EtaRelation{};
    for (const auto& members : classes | std::views::values) {
        out = out.and_then([&](const EtaRelation& before) {
            return before.holds ? class_vanishes(members).transform([&](const EtaRelation& now) { return EtaRelation{now.holds, before.coefficients + now.coefficients}; })
                                : Result<EtaRelation>{before};
        });
    }
    return out;
}

auto holomorphic_eta_quotients(std::int64_t level, std::int64_t weight, bool trivial_character) -> Result<std::vector<EtaQuotient>> {
    using Quotients = std::vector<EtaQuotient>;
    if (level < 1 || weight < 1) {
        return make_error<Quotients>(MathError::domain_error);
    }
    if (level > 1000 || weight > 1000) {
        return make_error<Quotients>(MathError::not_implemented);
    }
    // The orders are halves of whole numbers, and whole for the trivial character; their sum is k index / 12.
    const std::int64_t index = gamma0_index(level).transform([](const BigInt& v) { return v.to_i64().value_or(0); }).value_or(0);
    const std::int64_t unit = trivial_character ? 12 : 6;
    if (weight * index % unit != 0 || (trivial_character && weight % 2 != 0)) {
        return Quotients{};
    }
    const std::int64_t total = weight * index / unit;
    const std::vector<std::int64_t> divisors = divisors_of(level);
    std::vector<std::int64_t> counts;
    for (const std::int64_t d : divisors) {
        counts.push_back(units_modulo(std::gcd(d, level / d)));
    }
    constexpr double kLimit = 5e6;
    if (solution_count(counts, total, 2.0 * kLimit) > kLimit) {
        return make_error<Quotients>(MathError::not_implemented);
    }
    return order_inverse(level, divisors).transform([&](const OrderInverse& inverse) {
        Quotients out;
        const auto finish = [&](const std::vector<std::int64_t>& sums) {
            Exponents exponents;
            for (const auto& [d, v] : std::views::zip(divisors, sums)) {
                if (v % inverse.denominator != 0) {
                    return;
                }
                exponents.emplace(d, v / inverse.denominator);
            }
            const auto fits = [&](const EtaQuotient& f) {
                return eta_level(f).transform([&](const EtaLevel& l) { return level % l.level == 0 && (!trivial_character || l.discriminant == BigInt::from_i64(1)); }).value_or(false);
            };
            static_cast<void>(EtaQuotient::make(std::move(exponents)).transform([&](const EtaQuotient& f) {
                if (fits(f)) {
                    out.push_back(f);
                }
            }));
        };
        const auto search = [&](this const auto& self, std::size_t at, std::int64_t rest, const std::vector<std::int64_t>& sums) -> void {
            const bool last = at + 1 == counts.size();
            std::vector<std::int64_t> now = sums;
            const auto add = [&](std::int64_t times) {
                for (const auto& [to, c] : std::views::zip(now, inverse.columns[at])) {
                    to += times * c;
                }
            };
            const std::int64_t step = trivial_character ? 2 : 1;
            if (last) {
                add(rest * step);
                finish(now);
                return;
            }
            for (std::int64_t left = rest; left >= 0; left -= counts[at]) {
                self(at + 1, left, now);
                add(step);
            }
        };
        search(0, total, std::vector<std::int64_t>(divisors.size(), 0));
        std::ranges::sort(out);
        return out;
    });
}

auto eta_quotient_value(const EtaQuotient& f, std::complex<double> z) -> Result<std::complex<double>> {
    using C = std::complex<double>;
    Result<C> logarithm = C{0.0, 0.0};
    for (const auto& [d, r] : f.exponents()) {
        logarithm = zip_results(logarithm, dedekind_eta(static_cast<double>(d) * z)).and_then([&](const auto& p) {
            const auto& [sum, eta] = p;
            return eta == C{} ? make_error<C>(MathError::not_implemented) : Result<C>{sum + static_cast<double>(r) * std::log(eta)};
        });
    }
    return logarithm.and_then([](const C& v) {
        const C value = std::exp(v);
        return std::isfinite(value.real()) && std::isfinite(value.imag()) ? Result<C>{value} : make_error<C>(MathError::overflow);
    });
}

}  // namespace nimblecas
