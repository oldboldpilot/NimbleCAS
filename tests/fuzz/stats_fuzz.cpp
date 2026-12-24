// Fuzz tests for nimblecas.stats.
// @author Olumuyiwa Oluwasanmi
//
// Small integer data, so every statistic has a closed form in exact integers: n^2 times the
// variance is n sum x^2 - (sum x)^2, and so on.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.stats;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Ints = std::vector<std::int64_t>;
using Rats = std::vector<Rational>;

[[nodiscard]] auto rats(const Ints& v) -> Rats {
    Rats out;
    for (const std::int64_t x : v) {
        out.push_back(Rational::from_int(x));
    }
    return out;
}

[[nodiscard]] auto is(const Result<Rational>& got, std::int64_t num, std::int64_t den) -> bool {
    const auto want = Rational::make(num, den);
    return got && want && *got == *want;
}

[[nodiscard]] auto dot(const Ints& x, const Ints& y) -> std::int64_t {
    std::int64_t acc = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        acc += x.at(i) * y.at(i);
    }
    return acc;
}

auto moments(const Ints& x, std::int64_t k, const Ints& w) -> fuzz::Verdict {
    if (x.size() < 2) {
        return fuzz::skip();
    }
    const Rats d = rats(x);
    const auto n = static_cast<std::int64_t>(x.size());
    const Ints ones(x.size(), 1);
    const std::int64_t total = dot(x, ones);
    const std::int64_t spread = n * dot(x, x) - total * total;  // n^2 times the variance
    if (!is(mean(d), total, n) || !is(variance(d, false), spread, n * n) ||
        !is(variance(d, true), spread, n * (n - 1))) {
        return "mean or variance";
    }
    Ints powers;
    Ints central;
    for (const std::int64_t v : x) {
        std::int64_t p = 1;
        std::int64_t q = 1;
        for (std::int64_t i = 0; i < k; ++i) {
            p *= v;
            q *= n * v - total;
        }
        powers.push_back(p);
        central.push_back(q);
    }
    std::int64_t scale = n;
    for (std::int64_t i = 0; i < k; ++i) {
        scale *= n;
    }
    const auto order = static_cast<unsigned>(k);
    if (!is(raw_moment(d, order), dot(powers, ones), n) ||
        !is(central_moment(d, order), dot(central, ones), scale)) {
        return "raw or central moment";
    }
    if (w.size() >= x.size()) {
        Ints used(w.begin(), w.begin() + static_cast<std::ptrdiff_t>(x.size()));
        const std::int64_t weight = dot(used, ones);
        if (weight != 0 && !is(weighted_mean(d, rats(used)), dot(x, used), weight)) {
            return "weighted mean";
        }
    }
    if (spread != 0 && total != 0) {
        if (!is(coefficient_of_variation_squared(d, false), spread, total * total)) {
            return "coefficient of variation";
        }
    }
    if (spread != 0) {
        const auto m2 = central_moment(d, 2);
        const auto m3 = central_moment(d, 3);
        const auto m4 = central_moment(d, 4);
        const auto skew = m2 && m3 ? m3->multiply(*m3).and_then([&](const Rational& top) {
            return m2->multiply(*m2)
                .and_then([&](const Rational& s) { return s.multiply(*m2); })
                .and_then([&](const Rational& bottom) { return top.divide(bottom); });
        })
                                   : Result<Rational>{std::unexpected(MathError::overflow)};
        const auto excess = m2 && m4 ? m2->multiply(*m2)
                                           .and_then([&](const Rational& s) {
                                               return m4->divide(s);
                                           })
                                           .and_then([](const Rational& r) {
                                               return r.subtract(Rational::from_int(3));
                                           })
                                     : Result<Rational>{std::unexpected(MathError::overflow)};
        const auto got_skew = skewness_squared(d);
        const auto got_excess = excess_kurtosis(d);
        if ((skew && got_skew && *skew != *got_skew) ||
            (excess && got_excess && *excess != *got_excess)) {
            return "skewness or kurtosis";
        }
    }
    return fuzz::pass();
}

auto pairs(const Ints& a, const Ints& b) -> fuzz::Verdict {
    const std::size_t size = std::min(a.size(), b.size());
    if (size < 2) {
        return fuzz::skip();
    }
    const Ints x(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(size));
    const Ints y(b.begin(), b.begin() + static_cast<std::ptrdiff_t>(size));
    const Ints ones(size, 1);
    const auto n = static_cast<std::int64_t>(size);
    const std::int64_t sx = dot(x, ones);
    const std::int64_t sy = dot(y, ones);
    const std::int64_t cross = n * dot(x, y) - sx * sy;
    const std::int64_t vx = n * dot(x, x) - sx * sx;
    const std::int64_t vy = n * dot(y, y) - sy * sy;
    const Rats rx = rats(x);
    const Rats ry = rats(y);
    if (!is(covariance(rx, ry, false), cross, n * n) ||
        !is(covariance(rx, ry, true), cross, n * (n - 1))) {
        return "covariance";
    }
    const auto matrix = covariance_matrix({rx, ry}, false);
    if (!matrix || matrix->at(0, 1) != *Rational::make(cross, n * n) ||
        matrix->at(1, 0) != matrix->at(0, 1) || matrix->at(0, 0) != *Rational::make(vx, n * n) ||
        matrix->at(1, 1) != *Rational::make(vy, n * n)) {
        return "covariance matrix";
    }
    if (vx != 0 && vy != 0) {
        const auto r2 = correlation_squared_matrix({rx, ry});
        if (!is(pearson_correlation_squared(rx, ry), cross * cross, vx * vy) || !r2 ||
            r2->at(0, 1) != *Rational::make(cross * cross, vx * vy) ||
            r2->at(0, 0) != Rational::from_int(1)) {
            return "correlation";
        }
    }
    return fuzz::pass();
}

// Order statistics against a sorted copy, with the linear interpolation at p (n - 1).
auto order_law(const Ints& x, std::int64_t num, std::int64_t den) -> fuzz::Verdict {
    if (x.empty()) {
        return fuzz::skip();
    }
    Ints s = x;
    std::ranges::sort(s);
    const Rats d = rats(x);
    const auto last = static_cast<std::int64_t>(s.size()) - 1;
    const auto at = [&](std::int64_t i) { return s.at(static_cast<std::size_t>(i)); };
    // q times the value of the quantile p / q.
    const auto scaled = [&](std::int64_t p, std::int64_t q) {
        const std::int64_t i = p * last / q;
        const std::int64_t rest = p * last - i * q;
        return at(i) * q + (rest == 0 ? 0 : rest * (at(i + 1) - at(i)));
    };
    if (num <= den) {
        const auto p = Rational::make(num, den);
        if (!p || !is(quantile(d, *p), scaled(num, den), den)) {
            return "quantile";
        }
    }
    if (!is(median(d), scaled(1, 2), 2) || !is(range(d), at(last) - at(0), 1) ||
        !is(iqr(d), scaled(3, 4) - scaled(1, 4), 4)) {
        return "median, range or iqr";
    }
    Ints best;
    std::ptrdiff_t most = 0;
    for (const std::int64_t v : s) {
        const auto count = std::ranges::count(s, v);
        if (count > most) {
            most = count;
            best.clear();
        }
        if (count == most && (best.empty() || best.back() != v)) {
            best.push_back(v);
        }
    }
    const auto all = modes(d);
    return all && *all == rats(best) && is(mode(d), best.front(), 1)
               ? fuzz::pass()
               : fuzz::Verdict{"modes"};
}

}  // namespace

auto main() -> int {
    constexpr std::int64_t least = std::numeric_limits<std::int64_t>::min();
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    const auto entry = fuzz::mixed(fuzz::integers(-20, 20),
                                   fuzz::one_of(Ints{least, most, -most, 3'037'000'500}), 0.2);
    const auto data = fuzz::mapped(fuzz::vectors_of(entry, 0, 8), rats);
    const auto orders = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 2, 7, 1000, std::numeric_limits<unsigned>::max()});
    const auto flags = fuzz::one_of(std::vector<std::int64_t>{0, 1});
    const auto text = [](const Result<Rational>& r) {
        return r.transform([](const Rational& v) { return v.numerator(); });
    };
    const auto one = [text](auto f) {
        return [f, text](const Rats& d) { return text(f(d)); };
    };
    const auto size_of = [](const Result<Matrix>& m) {
        return m.transform([](const Matrix& v) { return v.rows(); });
    };
    const auto small = fuzz::vectors_of(fuzz::integers(-9, 9), 0, 7);

    return fuzz::Suite("fuzz: nimblecas.stats", 500)
        .function("mean", one(mean), data)
        .function("variance",
                  [text](const Rats& d, std::int64_t s) { return text(variance(d, s != 0)); }, data,
                  flags)
        .function("covariance",
                  [text](const Rats& x, const Rats& y, std::int64_t s) {
                      return text(covariance(x, y, s != 0));
                  },
                  data, data, flags)
        .function("covariance_matrix",
                  [size_of](const Rats& x, const Rats& y, std::int64_t s) {
                      return size_of(covariance_matrix({x, y}, s != 0));
                  },
                  data, data, flags)
        .function("weighted_mean",
                  [text](const Rats& x, const Rats& w) { return text(weighted_mean(x, w)); }, data,
                  data)
        .function("raw_moment",
                  [text](const Rats& d, std::uint64_t k) {
                      return text(raw_moment(d, static_cast<unsigned>(k)));
                  },
                  data, orders)
        .function("central_moment",
                  [text](const Rats& d, std::uint64_t k) {
                      return text(central_moment(d, static_cast<unsigned>(k)));
                  },
                  data, orders)
        .function("skewness_squared", one(skewness_squared), data)
        .function("excess_kurtosis", one(excess_kurtosis), data)
        .function("median", one(median), data)
        .function("quantile",
                  [text](const Rats& d, std::int64_t p, std::int64_t q) {
                      return text(Rational::make(p, q).and_then(
                          [&](const Rational& r) { return quantile(d, r); }));
                  },
                  data, entry, entry)
        .function("range", one(range), data)
        .function("iqr", one(iqr), data)
        .function("mode", one(mode), data)
        .function("modes",
                  [](const Rats& d) {
                      return modes(d).transform([](const Rats& v) { return v.size(); });
                  },
                  data)
        .function("pearson_correlation_squared",
                  [text](const Rats& x, const Rats& y) {
                      return text(pearson_correlation_squared(x, y));
                  },
                  data, data)
        .function("correlation_squared_matrix",
                  [size_of](const Rats& x, const Rats& y) {
                      return size_of(correlation_squared_matrix({x, y}));
                  },
                  data, data)
        .function("coefficient_of_variation_squared",
                  [text](const Rats& d, std::int64_t s) {
                      return text(coefficient_of_variation_squared(d, s != 0));
                  },
                  data, flags)
        .law("moments", moments, small, fuzz::integers(0, 4), small)
        .law("pairs", pairs, small, small)
        .law("order", order_law, small, fuzz::integers(0, 12), fuzz::integers(1, 12))
        .run();
}
