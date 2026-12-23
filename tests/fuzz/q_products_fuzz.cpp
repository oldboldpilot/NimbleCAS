// Fuzz tests for nimblecas.q_products (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Products are pinned by multiplying factor after factor here; the sums of the identities against their products.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.q_products;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto product(const QSeries& x, const QSeries& y) -> QSeries {
    QSeries out(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (const auto& [to, from] : std::views::zip(std::span{out}.subspan(i), y)) {
            to = to + x[i] * from;
        }
    }
    return out;
}
// 1 - sign q^n, n below the number of terms or not.
auto binomial_of(int sign, std::size_t n, std::size_t terms) -> QSeries {
    QSeries out(terms);
    out.front() = whole(1);
    if (n < terms) {
        out[n] = out[n] - whole(sign);
    }
    return out;
}

struct Case {
    std::vector<QFactor> factors;
    std::size_t terms = 1;
    [[nodiscard]] auto to_string() const -> std::string {
        std::string out = std::format("{} terms", terms);
        for (const QFactor& f : factors) {
            out += std::format(" ({} q^{}; q^{})^{}", f.sign, f.start, f.step, f.exponent);
        }
        return out;
    }
};
auto cases() -> fuzz::Domain<Case> {
    return {.draw = [](fuzz::Source& s) {
        Case out;
        out.terms = s.below(30) + 1;
        const std::uint64_t count = s.below(4);
        for (std::uint64_t k = 0; k < count; ++k) {
            QFactor f;
            f.sign = s.below(2) == 0 ? 1 : -1;
            f.start = static_cast<std::int64_t>(s.below(6));
            f.step = static_cast<std::int64_t>(s.below(5)) + 1;
            f.exponent = static_cast<std::int64_t>(s.below(9)) - 4;
            if (f.start == 0) {
                f.exponent = std::abs(f.exponent);
            }
            out.factors.push_back(f);
        }
        return out;
    }};
}

// The factors with positive exponents make the product, those with negative ones bring it back.
auto products(const Case& c) -> fuzz::Verdict {
    QSeries above(c.terms);
    above.front() = whole(1);
    QSeries below = above;
    for (const QFactor& f : c.factors) {
        for (std::int64_t n = f.start; n < static_cast<std::int64_t>(c.terms); n += f.step) {
            for (std::int64_t k = 0; k < std::abs(f.exponent); ++k) {
                QSeries& side = f.exponent > 0 ? above : below;
                side = product(side, binomial_of(f.sign, static_cast<std::size_t>(n), c.terms));
            }
        }
    }
    const auto series = product_series(c.factors, c.terms);
    if (series.transform([&](const QSeries& v) { return product(v, below); }) != above) {
        return "not the product";
    }
    const auto again = series.and_then([](const QSeries& v) { return product_exponents(v); });
    if (series.transform([](const QSeries& v) { return v.front() == whole(1); }) != true) {
        return holds(!again.has_value(), "exponents of a series that does not start with 1");
    }
    return holds(again.and_then([&](const std::vector<BigInt>& a) { return power_product_series(a, c.terms); }) == series, "the exponents do not give the series back");
}

auto random_series(const std::vector<std::int64_t>& v, std::int64_t step, std::int64_t offset) -> fuzz::Verdict {
    QSeries x{whole(1)};
    std::ranges::transform(v, std::back_inserter(x), whole);
    const auto a = product_exponents(x);
    if (a.and_then([&](const std::vector<BigInt>& e) { return power_product_series(e, x.size()); }) != x) {
        return "a series is the product of its exponents";
    }
    // Put together again, the parts give the series.
    QSeries sum(x.size());
    const auto m = static_cast<std::size_t>(step);
    for (std::size_t r = 0; r < m; ++r) {
        const auto part = series_dissection(x, m, r);
        if (!part.transform([&](const QSeries& p) {
                std::size_t at = r;
                for (const BigInt& c : p) {
                    sum[at] = c;
                    at += m;
                }
            })) {
            return "a part";
        }
    }
    const auto periodic = [&] {
        std::vector<BigInt> out;
        for (int k = 0; k < 3; ++k) {
            std::ranges::copy(x, std::back_inserter(out));
        }
        return out;
    }();
    const auto period = product_period(periodic);
    return holds(sum == x && series_dissection(x, m, m + static_cast<std::size_t>(offset)) == std::unexpected(MathError::domain_error) && period.has_value() && x.size() % *period == 0, "the parts or the period");
}

auto thetas(std::int64_t a, std::int64_t b, std::int64_t terms) -> fuzz::Verdict {
    const auto count = static_cast<std::size_t>(terms);
    for (const int sign : {1, -1}) {
        const auto sum = theta_series(a, b, sign, count);
        if (sum.has_value() != (std::abs(b) <= a && (a + b) % 2 == 0)) {
            return "which theta series there are";
        }
        if (sum != theta_product(a, b, sign).and_then([&](const std::vector<QFactor>& f) { return product_series(f, count); })) {
            return "the triple product";
        }
    }
    return fuzz::pass();
}

auto two_variables(std::int64_t terms, std::int64_t z_power, std::int64_t start) -> fuzz::Verdict {
    const auto count = static_cast<std::size_t>(terms);
    const std::array factors{LaurentQFactor{1, 0, 1, 1}, LaurentQFactor{1, 1, 0, 1}, LaurentQFactor{1, -1, 1, 1}, LaurentQFactor{1, 2, 1, 2}, LaurentQFactor{1, -2, 1, 2}};
    if (laurent_product_series(std::span{factors}.first(3), count) != jacobi_triple_series(count)) {
        return "the identity of Jacobi";
    }
    if (laurent_product_series(factors, count) != quintuple_series(count)) {
        return "the identity of Watson";
    }
    // At z = 1 a product in two variables is one in one.
    const std::array pair{LaurentQFactor{-1, z_power, start, 2}, LaurentQFactor{1, -z_power, start + 1, 3}};
    const std::array single{QFactor{-1, start, 2, 1}, QFactor{1, start + 1, 3, 1}};
    const auto at_one = laurent_product_series(pair, count).transform([&](const LaurentQSeries& f) {
        QSeries sum(count);
        for (const QSeries& s : f | std::views::values) {
            std::ranges::transform(sum, s, sum.begin(), std::plus{});
        }
        return sum;
    });
    return holds(at_one == product_series(single, count), "at z = 1");
}

auto gordon(std::int64_t k, std::int64_t i, std::int64_t terms) -> fuzz::Verdict {
    const auto count = static_cast<std::size_t>(terms);
    const auto sum = andrews_gordon_series(k, i, count);
    if (sum.has_value() != (k >= 2 && i >= 1 && i <= k)) {
        return "which there are";
    }
    return holds(sum == andrews_gordon_product(k, i).and_then([&](const std::vector<QFactor>& f) { return product_series(f, count); }), "the sum is not the product");
}

}  // namespace

auto main() -> int {
    const auto list = fuzz::vectors_of(fuzz::integers(-5, 5), 0, 20);
    return fuzz::Suite("nimblecas.q_products", 100)
        .law("product_series", products, cases())
        .law("power_product_series", products, cases())
        .law("product_exponents", random_series, list, fuzz::integers(1, 6), fuzz::integers(0, 3))
        .law("product_period", random_series, list, fuzz::integers(1, 6), fuzz::integers(0, 3))
        .law("series_dissection", random_series, list, fuzz::integers(1, 6), fuzz::integers(0, 3))
        .law("theta_series", thetas, fuzz::integers(1, 12), fuzz::integers(-13, 13), fuzz::integers(1, 80))
        .law("theta_product", thetas, fuzz::integers(1, 12), fuzz::integers(-13, 13), fuzz::integers(1, 80))
        .law("laurent_product_series", two_variables, fuzz::integers(1, 25), fuzz::integers(-4, 4), fuzz::integers(0, 4))
        .law("jacobi_triple_series", two_variables, fuzz::integers(1, 25), fuzz::integers(-4, 4), fuzz::integers(0, 4))
        .law("quintuple_series", two_variables, fuzz::integers(1, 25), fuzz::integers(-4, 4), fuzz::integers(0, 4))
        .law("andrews_gordon_series", gordon, fuzz::integers(1, 7), fuzz::integers(0, 7), fuzz::integers(1, 60))
        .law("andrews_gordon_product", gordon, fuzz::integers(1, 7), fuzz::integers(0, 7), fuzz::integers(1, 60))
        .run();
}
