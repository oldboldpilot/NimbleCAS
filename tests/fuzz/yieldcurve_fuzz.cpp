// Fuzz tests for nimblecas.yieldcurve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Rates and discount factors against 512 bits, bootstrapped curves against the bonds they came
// from, fits against the curve that gave the data, and the Hull-White tree against the curve, a
// tree without volatility and Black's formula for an option on a bond.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.widefloat;
import nimblecas.yieldcurve;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::yieldcurve;
using fuzz::Verdict;

namespace {

using Doubles = std::vector<double>;
constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol; }
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto same(const Doubles& a, const Doubles& b, double tol) -> bool {
    return std::ranges::equal(a, b, [tol](double x, double y) { return near(x, y, tol); });
}

// What f makes of the values of all results, or the error of the first that failed.
[[nodiscard]] auto joined(const auto& f, const auto&... results) {
    return zip_results(results...).transform(unpacked(f));
}

// Uniform numbers from a drawn seed.
class Uniform {
public:
    explicit Uniform(std::int64_t seed) : engine_(static_cast<std::uint64_t>(seed)) {}
    [[nodiscard]] auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(engine_() >> 11U) * 0x1p-53; }
    [[nodiscard]] auto below(std::size_t n) -> std::size_t { return engine_() % n; }

private:
    std::mt19937_64 engine_;
};

struct Quote {
    Compounding comp;
    int freq;
};
[[nodiscard]] auto quote_of(std::int64_t k) -> Quote {
    switch (k) {
        case 0: return {Compounding::continuous, 1};
        case 1: return {Compounding::annual, 1};
        case 2: return {Compounding::semiannual, 1};
        default: return {Compounding::k_per_year, static_cast<int>(k - 2)};
    }
}
[[nodiscard]] auto periods_of(std::int64_t k) -> double { return static_cast<double>(k < 3 ? k : k - 2); }

[[nodiscard]] auto exact_discount(double z, double t, double m) -> WideReal {
    return m == 0.0 ? wide_exp(-(WideReal{z} * WideReal{t}))
                    : wide_exp(-(WideReal{m} * WideReal{t} * wide_log(WideReal{1.0} + WideReal{z} / WideReal{m})));
}
[[nodiscard]] auto exact_zero(double df, double t, double m) -> WideReal {
    const WideReal l = -wide_log(WideReal{df}) / WideReal{t};
    return m == 0.0 ? l : WideReal{m} * (wide_exp(l / WideReal{m}) - WideReal{1.0});
}
[[nodiscard]] auto relative(double got, const WideReal& want) -> double {
    return want.is_zero() ? std::abs(got) : std::abs(((WideReal{got} - want) / want).to_double());
}

auto discount_law(double z, double t, std::int64_t k) -> Verdict {
    const auto [comp, freq] = quote_of(k);
    const double m = periods_of(k);
    if (m > 0.0 && 1.0 + z / m <= 0.0) {
        return t == 0.0 || discount_from_zero(z, t, comp, freq) == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"accepted"};
    }
    const WideReal want = exact_discount(z, t, m);
    return discount_from_zero(z, t, comp, freq)
        .transform([&](double got) {
            // The exponent is rounded a few times, which counts as often as the exponent is large.
            const double allowed = kEps * (2.0 + 3.0 * std::abs(wide_log(want).to_double()));
            const double error = relative(got, want);
            return error <= allowed ? fuzz::pass() : Verdict{std::format("relative error {} with {} allowed", error, allowed)};
        })
        .value_or(want.to_double() < 1e-300 || want.to_double() > 1e300 ? fuzz::skip() : Verdict{"refused"});
}
auto zero_law(double df, double t, std::int64_t k) -> Verdict {
    const auto [comp, freq] = quote_of(k);
    const double m = periods_of(k);
    const WideReal want = exact_zero(df, t, m);
    return zero_from_discount(df, t, comp, freq)
        .transform([&](double got) {
            const double size = m == 0.0 ? 0.0 : std::abs((wide_log(WideReal{df}) / WideReal{m * t}).to_double());
            const double error = relative(got, want);
            return error <= kEps * (4.0 + 4.0 * size) ? fuzz::pass() : Verdict{std::format("relative error {}", error)};
        })
        .value_or(std::abs(want.to_double()) > 1e300 ? fuzz::skip() : Verdict{"refused"});
}

// --- Curves ------------------------------------------------------------------

struct Points {
    Doubles times;
    Doubles zeros;
};
[[nodiscard]] auto points(std::int64_t seed, std::size_t least = 1) -> Points {
    Uniform u(seed);
    Points p;
    double t = 0.0;
    for (std::size_t n = least + u.below(8); n > 0; --n) {
        t += u.between(0.05, 3.05);
        p.times.push_back(t);
        p.zeros.push_back(u.between(-0.02, 0.12));
    }
    return p;
}

// The curve by the definition of its interpolation, at two places u and v of its range.
auto curve_law(std::int64_t seed, std::int64_t k, std::int64_t which, double u, double v) -> Verdict {
    const Points p = points(seed);
    const auto [comp, freq] = quote_of(k);
    const double m = periods_of(k);
    const Interp interp = which == 0 ? Interp::linear_zero : Interp::loglinear_df;
    const double first = p.times.front();
    const double last = p.times.back();
    const double t = std::min(first + u * (last - first), last);
    const double s = std::min(first + v * (last - first), last);
    const auto at = [&](double x) {
        const auto i = static_cast<std::size_t>(std::distance(p.times.begin(), std::ranges::lower_bound(p.times, x)));
        if (i == 0) {
            return exact_discount(p.zeros.front(), first, m);
        }
        const WideReal w = (WideReal{x} - WideReal{p.times.at(i - 1)}) / (WideReal{p.times.at(i)} - WideReal{p.times.at(i - 1)});
        const auto between = [&](const WideReal& a, const WideReal& b) { return a + (b - a) * w; };
        if (interp == Interp::loglinear_df) {
            return wide_exp(between(wide_log(exact_discount(p.zeros.at(i - 1), p.times.at(i - 1), m)),
                                    wide_log(exact_discount(p.zeros.at(i), p.times.at(i), m))));
        }
        return exact_discount(between(WideReal{p.zeros.at(i - 1)}, WideReal{p.zeros.at(i)}).to_double(), x, m);
    };
    const auto check = [&](const Curve& c, double dt, double zt) -> Verdict {
        if (c.interpolation() != interp || c.compounding() != comp || c.frequency() != freq ||
            !std::ranges::equal(c.pillar_times(), p.times) || !std::ranges::equal(c.zero_rates(), p.zeros)) {
            return "the curve does not give back what it was made of";
        }
        if (relative(dt, at(t)) > 1e-14) {
            return broken("discount factor", dt, at(t).to_double());
        }
        if (!near(zt, exact_zero(dt, t, m).to_double(), 1e-15)) {
            return broken("zero rate", zt, exact_zero(dt, t, m).to_double());
        }
        if (c.discount_factor(first * 0.99) != std::unexpected(MathError::domain_error) ||
            c.discount_factor(last * 1.01) != std::unexpected(MathError::domain_error)) {
            return "a value outside the pillars";
        }
        if (s <= t) {
            return c.forward_rate(t, s) == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"a forward rate backwards"};
        }
        // What one unit is worth from t to s, by the forward rate and by the two factors.
        return c.forward_rate(t, s)
            .and_then([&](double f) { return discount_from_zero(f, s - t, comp, freq); })
            .transform([&](double over) {
                const double want = (at(s) / at(t)).to_double();
                return near(over, want, 1e-14) ? fuzz::pass() : broken("forward", over, want);
            })
            .value_or("no forward rate");
    };
    return Curve::create(p.times, p.zeros, interp, comp, freq)
        .and_then([&](const Curve& c) {
            return joined([&](double dt, double zt) { return check(c, dt, zt); }, c.discount_factor(t), c.zero_rate(t));
        })
        .value_or("no curve");
}

// The conversions of whole arrays against the ones of a point, and their inverses.
auto arrays_law(std::int64_t seed, std::int64_t k) -> Verdict {
    const Points p = points(seed);
    const auto [comp, freq] = quote_of(k);
    const auto check = [&](const Doubles& d, const Doubles& back, const Doubles& f, const Doubles& again) -> Verdict {
        double product = 1.0;
        double from = 0.0;
        double loose = 1e-13;
        for (std::size_t i = 0; i < d.size(); ++i) {
            const double t = p.times.at(i);
            if (const double m = periods_of(k); m > 0.0) {
                // A forward rate near -m keeps few digits of 1 + f/m.
                loose += 4.0 * kEps * m * (t - from) / (1.0 + f.at(i) / m);
            }
            if (discount_from_zero(p.zeros.at(i), t, comp, freq) != d.at(i)) {
                return "zero2disc differs from discount_from_zero";
            }
            product *= exact_discount(f.at(i), t - from, periods_of(k)).to_double();
            from = t;
            if (!near(product, d.at(i), loose)) {
                return broken("the product of the forwards", product, d.at(i));
            }
        }
        return same(back, p.zeros, 1e-13) && same(again, p.zeros, loose / p.times.front()) ? fuzz::pass() : Verdict{"not an inverse"};
    };
    const auto discs = zero2disc(p.times, p.zeros, comp, freq);
    const auto forwards = zero2fwd(p.times, p.zeros, comp, freq);
    return joined(check, discs, discs.and_then([&](const Doubles& d) { return disc2zero(p.times, d, comp, freq); }), forwards,
                       forwards.and_then([&](const Doubles& f) { return fwd2zero(p.times, f, comp, freq); }))
        .value_or("refused");
}

// A bond at its par yield costs 1.
auto par_law(std::int64_t seed, std::int64_t k, std::int64_t coupons) -> Verdict {
    const auto f = static_cast<int>(coupons);
    Points p = points(seed);
    for (std::size_t i = 0; i < p.times.size(); ++i) {
        p.times.at(i) = static_cast<double>(i + 1) / f;
    }
    const auto [comp, freq] = quote_of(k);
    const auto check = [&](const Doubles& par, const Doubles& d, const Doubles& back) -> Verdict {
        double annuity = 0.0;
        for (std::size_t i = 0; i < par.size(); ++i) {
            annuity += d.at(i);
            const double price = par.at(i) / f * annuity + d.at(i);
            if (!near(price, 1.0, 1e-14)) {
                return broken("the price at par", price, 1.0);
            }
        }
        return same(back, p.zeros, 1e-12) ? fuzz::pass() : Verdict{"par2zero is not the inverse"};
    };
    const auto par = zero2par(p.times, p.zeros, comp, freq, f);
    return joined(check, par, zero2disc(p.times, p.zeros, comp, freq),
                       par.and_then([&](const Doubles& y) { return par2zero(p.times, y, comp, freq, f); }))
        .value_or("refused");
}

// --- Bonds -------------------------------------------------------------------

// The price of a bond when `df` discounts: every coupon still to come and the face value.
[[nodiscard]] auto priced(const CouponBond& b, const auto& df) -> double {
    double sum = b.face * df(b.maturity);
    if (b.coupon_rate != 0.0) {
        for (int j = 0; b.maturity - static_cast<double>(j) / b.frequency > 1e-7; ++j) {
            sum += b.face * b.coupon_rate / b.frequency * df(b.maturity - static_cast<double>(j) / b.frequency);
        }
    }
    return sum;
}

struct Market {
    std::vector<CouponBond> bonds;
    Doubles rates;  // the zero rate at the maturity of each
};
// Maturities a coupon period apart, after a first piece of at most a period.
[[nodiscard]] auto market(std::int64_t seed) -> Market {
    Uniform u(seed);
    Market out;
    const int f = std::array{1, 2, 4}.at(u.below(3));
    const double stub = (u.below(2) == 0 ? 1.0 : u.between(0.1, 0.9)) / f;
    const std::size_t n = 1 + u.below(10);
    for (std::size_t i = 0; i < n; ++i) {
        out.bonds.push_back({.maturity = stub + static_cast<double>(i) / f,
                             .coupon_rate = u.below(4) == 0 ? 0.0 : u.between(0.001, 0.1),
                             .frequency = f,
                             .face = u.between(50.0, 150.0)});
        out.rates.push_back(u.between(-0.01, 0.11));
    }
    return out;
}

auto bootstrap_law(std::int64_t seed, std::int64_t k, std::int64_t which) -> Verdict {
    const Market m = market(seed);
    const auto [comp, freq] = quote_of(k);
    Doubles prices;
    for (const CouponBond& b : m.bonds) {
        prices.push_back(priced(b, [&](double t) {
            const auto i = static_cast<std::size_t>(std::distance(
                m.bonds.begin(), std::ranges::lower_bound(m.bonds, t - 1e-7, {}, &CouponBond::maturity)));
            return exact_discount(m.rates.at(i), m.bonds.at(i).maturity, periods_of(k)).to_double();
        }));
    }
    return zbtprice(m.bonds, prices, comp, freq, which == 0 ? Interp::linear_zero : Interp::loglinear_df)
        .transform([&](const Curve& c) {
            return same(Doubles(std::from_range, c.zero_rates()), m.rates, 1e-11)
                       ? fuzz::pass() : Verdict{"other rates than those the prices came from"};
        })
        .value_or("refused");
}

// The curve from the yields prices every bond as its yield does.
auto yields_law(std::int64_t seed, std::int64_t k) -> Verdict {
    const Market m = market(seed);
    const auto [comp, freq] = quote_of(k);
    return zbtyield(m.bonds, m.rates, comp, freq)
        .transform([&](const Curve& c) -> Verdict {
            for (std::size_t i = 0; i < m.bonds.size(); ++i) {
                const CouponBond& b = m.bonds.at(i);
                const double per = b.coupon_rate == 0.0 ? 1.0 : b.frequency;
                const double by_yield = priced(b, [&](double t) { return std::pow(1.0 + m.rates.at(i) / per, -t * per); });
                const double by_curve = priced(b, [&](double t) { return c.discount_factor(t).value_or(1e9); });
                if (!near(by_yield, by_curve, 1e-11 * b.face)) {
                    return broken("bond", by_curve, by_yield);
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}
// Coupons between the pillars are discounted on the line of ln DF; one after the last known
// pillar is refused.
auto between_law(std::int64_t seed, double early, double late) -> Verdict {
    Uniform u(seed);
    const std::vector<CouponBond> bonds{{.maturity = early, .coupon_rate = 0.0, .frequency = 2, .face = 100.0},
                                        {.maturity = 2.0, .coupon_rate = 0.0, .frequency = 2, .face = 100.0},
                                        {.maturity = late, .coupon_rate = 0.05, .frequency = 2, .face = 100.0}};
    const Doubles prices{100.0 - u.between(0.0, 2.0), u.between(88.0, 99.0), u.between(90.0, 110.0)};
    const auto curve = zbtprice(bonds, prices, Compounding::continuous);
    const double first = late - 0.5 * std::floor(late * 2.0 - 1e-9);  // the first coupon still to come
    if (late - 0.5 > 2.0 + 1e-6 || first < early - 1e-6) {
        return curve == std::unexpected(MathError::domain_error) ? fuzz::pass() : Verdict{"a coupon without a pillar was accepted"};
    }
    return curve
        .transform([&](const Curve& c) {
            const double got = priced(bonds.back(), [&](double t) { return c.discount_factor(t).value_or(1e9); });
            return near(got, prices.back(), 1e-10) ? fuzz::pass() : broken("price", got, prices.back());
        })
        .value_or(near(late - 0.5, 2.0, 2e-6) || near(first, early, 2e-6) ? fuzz::skip() : Verdict{"refused"});
}

// --- Fits --------------------------------------------------------------------

[[nodiscard]] auto loadings(double t, double tau) -> std::pair<WideReal, WideReal> {
    const WideReal u = WideReal{t} / WideReal{tau};
    const WideReal e = wide_exp(-u);
    const WideReal slope = (WideReal{1.0} - e) / u;
    return {slope, slope - e};
}
auto rate_law(std::int64_t seed, double t, double tau1, double tau2, std::int64_t k) -> Verdict {
    Uniform u(seed);
    const NelsonSiegel n{.beta0 = u.between(-1, 1), .beta1 = u.between(-1, 1), .beta2 = u.between(-1, 1), .tau = tau1};
    const Svensson s{.beta0 = n.beta0, .beta1 = n.beta1, .beta2 = n.beta2, .beta3 = u.between(-1, 1), .tau1 = tau1, .tau2 = tau2};
    const auto [slope, hump] = loadings(t, tau1);
    const WideReal three = WideReal{s.beta0} + WideReal{s.beta1} * slope + WideReal{s.beta2} * hump;
    const WideReal four = three + WideReal{s.beta3} * loadings(t, tau2).second;
    const auto [comp, freq] = quote_of(k);
    return joined([&](double a, double b) -> Verdict {
        if (!near(a, three.to_double(), 8 * kEps) || !near(b, four.to_double(), 10 * kEps)) {
            return std::format("{} and {} instead of {} and {}", a, b, three.to_double(), four.to_double());
        }
        return n.discount_factor(t, comp, freq) == discount_from_zero(a, t, comp, freq) &&
                       s.discount_factor(t, comp, freq) == discount_from_zero(b, t, comp, freq)
                   ? fuzz::pass() : Verdict{"the discount factor is not that of the rate"};
    }, n.zero_rate(t), s.zero_rate(t)).value_or("refused");
}

[[nodiscard]] auto misfit(const auto& model, const Points& p) -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < p.times.size(); ++i) {
        const double r = model.zero_rate(p.times.at(i)).value_or(1e9) - p.zeros.at(i);
        sum += r * r;
    }
    return sum;
}
// A fit leaves no more than the curve that made the data, with noise or without.
auto fit_law(std::int64_t seed, double tau, double noise) -> Verdict {
    Uniform u(seed);
    Points p = points(seed, 6);
    Points q = p;
    const NelsonSiegel n{.beta0 = u.between(0.03, 0.07), .beta1 = u.between(-0.03, 0.03), .beta2 = u.between(-0.03, 0.03), .tau = tau};
    const Svensson s{.beta0 = n.beta0, .beta1 = n.beta1, .beta2 = n.beta2, .beta3 = u.between(-0.02, 0.02), .tau1 = tau, .tau2 = tau * u.between(1.2, 2.5)};
    for (std::size_t i = 0; i < p.times.size(); ++i) {
        const double e = noise * u.between(-1, 1);
        p.zeros.at(i) = n.zero_rate(p.times.at(i)).value_or(0.0) + e;
        q.zeros.at(i) = s.zero_rate(p.times.at(i)).value_or(0.0) + e;
    }
    // Exact data leave nothing but rounding: about 1e-17 of a rate each, times the size of the betas.
    const double floor = 1e-24 * static_cast<double>(p.times.size());
    const auto within = [floor](double left, double of) { return left <= of * (1.0 + 1e-6) + floor; };
    return joined([&](const NelsonSiegel& a, const Svensson& b, const Svensson& c) -> Verdict {
        if (!within(misfit(a, p), misfit(n, p))) {
            return broken("Nelson-Siegel, squares left", misfit(a, p), misfit(n, p));
        }
        if (!within(misfit(b, q), misfit(s, q))) {
            return broken("Svensson, squares left", misfit(b, q), misfit(s, q));
        }
        // The larger family contains the smaller one.
        return within(misfit(c, p), misfit(a, p)) ? fuzz::pass() : broken("Svensson after Nelson-Siegel", misfit(c, p), misfit(a, p));
    }, fit_nelson_siegel(p.times, p.zeros), fit_svensson(q.times, q.zeros), fit_svensson(p.times, p.zeros)).value_or("no fit");
}

// --- Hull-White --------------------------------------------------------------

// A curve that covers 0.01 to 12 years.
[[nodiscard]] auto rates(std::int64_t seed) -> Result<Curve> {
    Uniform u(seed);
    Points p{.times = {0.01}, .zeros = {u.between(0.01, 0.06)}};
    for (int i = 1; i <= 6; ++i) {
        p.times.push_back(2.0 * i);
        p.zeros.push_back(u.between(0.01, 0.08));
    }
    return Curve::create(p.times, p.zeros, Interp::loglinear_df, Compounding::continuous);
}

struct Bond {
    Doubles times;
    Doubles flows;
    Doubles call_times;
    Doubles call_prices;
};
[[nodiscard]] auto callable(std::int64_t seed, double dt, int steps) -> Bond {
    Uniform u(seed + 5);
    Bond b;
    for (int i = 1; i <= steps; ++i) {
        if (i == steps || u.below(3) == 0) {
            b.times.push_back(i * dt);
            b.flows.push_back((i == steps ? 100.0 : 0.0) + u.between(0.0, 5.0));
        }
        if (u.below(4) == 0) {
            b.call_times.push_back(i * dt);
            b.call_prices.push_back(u.between(90.0, 110.0));
        }
    }
    return b;
}

auto tree_law(std::int64_t seed, double a, double sigma, double dt, std::int64_t steps, double spread) -> Verdict {
    const auto n = static_cast<int>(steps);
    const Bond b = callable(seed, dt, n);
    const auto check = [&](const Curve& c, const HullWhiteLattice& tree) -> Verdict {
        double straight = 0.0;
        double spreaded = 0.0;
        for (std::size_t i = 0; i < b.times.size(); ++i) {
            const double df = c.discount_factor(b.times.at(i)).value_or(-1.0);
            if (!near(tree.discount(b.times.at(i)).value_or(-2.0), df, 1e-12)) {
                return "the tree does not give the curve";
            }
            straight += b.flows.at(i) * df;
            spreaded += b.flows.at(i) * df * std::exp(-spread * b.times.at(i));
        }
        if (tree.steps() != n || tree.dt() != dt || tree.j_max() * a * dt < 0.184 - 1e-12 || (tree.j_max() - 1) * a * dt >= 0.184) {
            return "the shape of the tree";
        }
        return joined([&](double whole, double plain, double wide, double called) -> Verdict {
            if (!near(whole, straight, 1e-10) || !near(plain, straight, 1e-10) || !near(wide, spreaded, 1e-12 * (100.0 + spreaded))) {
                return std::format("{}, {} and {} instead of {} and {}", whole, plain, wide, straight, spreaded);
            }
            if (called > spreaded + 1e-9) {
                return broken("the right to call adds value", called, spreaded);
            }
            // The spread that explains the price gives the price again.
            return callable_bond_oas(tree, b.times, b.flows, b.call_times, b.call_prices, called)
                .and_then([&](double s) { return tree.callable_bond_price(b.times, b.flows, b.call_times, b.call_prices, s); })
                .transform([&](double again) { return near(again, called, 1e-8) ? fuzz::pass() : broken("price at the spread", again, called); })
                .value_or("no spread");
        }, tree.bond_price(b.times, b.flows), tree.callable_bond_price(b.times, b.flows, {}, {}),
           tree.callable_bond_price(b.times, b.flows, {}, {}, spread),
           tree.callable_bond_price(b.times, b.flows, b.call_times, b.call_prices, spread)).value_or("no price");
    };
    return rates(seed)
        .and_then([&](const Curve& c) { return build_hull_white(c, a, sigma, dt, n).transform([&](const HullWhiteLattice& tree) { return check(c, tree); }); })
        .value_or("no tree");
}

// Without volatility every rate is known: the issuer calls where the call price is less than
// what is left, and the value is found backwards along one path.
auto certain_law(std::int64_t seed, double dt, std::int64_t steps) -> Verdict {
    const auto n = static_cast<int>(steps);
    const Bond b = callable(seed, dt, n);
    const auto along = [&](const Curve& c) {
        double value = 0.0;
        double next = 1.0;
        for (int i = n; i >= 1; --i) {
            const double df = c.discount_factor(i * dt).value_or(-1.0);
            value *= next / df;
            for (std::size_t j = 0; j < b.call_times.size(); ++j) {
                value = i < n && near(b.call_times.at(j), i * dt, 1e-9) ? std::min(value, b.call_prices.at(j)) : value;
            }
            for (std::size_t j = 0; j < b.times.size(); ++j) {
                value += near(b.times.at(j), i * dt, 1e-9) ? b.flows.at(j) : 0.0;
            }
            next = df;
        }
        return value * next;
    };
    return rates(seed)
        .and_then([&](const Curve& c) {
            return build_hull_white(c, 0.5, 1e-9, dt, n)
                .and_then([&](const HullWhiteLattice& tree) { return tree.callable_bond_price(b.times, b.flows, b.call_times, b.call_prices); })
                .transform([&](double got) { return near(got, along(c), 1e-5) ? fuzz::pass() : broken("callable bond", got, along(c)); });
        })
        .value_or("no price");
}

// One call date on a zero-coupon bond is a European call that the holder has sold, for which the
// Hull-White model has Black's formula.
auto option_law(std::int64_t seed, double a, double sigma, double moneyness) -> Verdict {
    constexpr double expiry = 2.0;
    constexpr double maturity = 5.0;
    const auto check = [&](double ps, double pt, const HullWhiteLattice& tree) -> Verdict {
        const double strike = 100.0 * pt / ps * moneyness;
        const double vol = sigma * -std::expm1(-a * (maturity - expiry)) / a * std::sqrt(-std::expm1(-2.0 * a * expiry) / (2.0 * a));
        const double h = std::log(100.0 * pt / (strike * ps)) / vol + vol / 2.0;
        const auto normal = [](double x) { return 0.5 * std::erfc(-x / std::numbers::sqrt2); };
        const double call = 100.0 * pt * normal(h) - strike * ps * normal(h - vol);
        return tree.callable_bond_price(Doubles{maturity}, Doubles{100.0}, Doubles{expiry}, Doubles{strike})
            .transform([&](double price) {
                // The step leaves an error of a few percent of the value at the money.
                const double got = 100.0 * pt - price;
                return near(got, call, 0.03 * 40.0 * pt * vol + 1e-9) ? fuzz::pass() : broken("option", got, call);
            })
            .value_or("no price");
    };
    return rates(seed)
        .and_then([&](const Curve& c) {
            return joined(check, c.discount_factor(expiry), c.discount_factor(maturity), build_hull_white(c, a, sigma, 0.02, 250));
        })
        .value_or("no tree");
}

auto dates_law(std::int64_t start, std::int64_t seed, std::int64_t basis) -> Verdict {
    constexpr std::array all{finance::DayCount::thirty_360, finance::DayCount::actual_actual_isda, finance::DayCount::actual_360,
                             finance::DayCount::actual_365, finance::DayCount::thirty_360e};
    const finance::DayCount rule = all.at(static_cast<std::size_t>(basis));
    Uniform u(seed);
    const finance::Date settle{start};
    std::vector<finance::Date> pillars;
    std::int64_t day = start;
    for (std::size_t n = 1 + u.below(6); n > 0; --n) {
        day += 1 + static_cast<std::int64_t>(u.below(900));
        pillars.push_back(finance::Date{day});
    }
    std::vector<finance::Date> unordered = pillars;
    unordered.push_back(pillars.back());
    return times_from_dates(settle, pillars, rule)
        .transform([&](const Doubles& t) -> Verdict {
            for (std::size_t i = 0; i < t.size(); ++i) {
                if (finance::year_fraction(settle, pillars.at(i), rule).transform([](const BigRational& r) { return r.to_double(); }) != t.at(i)) {
                    return "another year fraction";
                }
                const double days = static_cast<double>(pillars.at(i).serial - start);
                if (basis == 3 && !near(t.at(i), days / 365.0, 1e-12)) {
                    return broken("days of 365", t.at(i), days / 365.0);
                }
            }
            return times_from_dates(settle, unordered, rule) == std::unexpected(MathError::domain_error) &&
                           times_from_dates(pillars.front(), pillars, rule) == std::unexpected(MathError::domain_error)
                       ? fuzz::pass() : Verdict{"accepted dates out of order"};
        })
        .value_or("refused");
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(1, 1'000'000'000);
    const auto quote = fuzz::integers(0, 14);
    const auto unit = fuzz::reals(0.0, 1.0);
    const auto rate = fuzz::mixed(fuzz::reals(-0.3, 1.0), fuzz::magnitudes(-15.0, 1.0, true), 0.3);
    const auto time = fuzz::magnitudes(-6.0, 2.0);
    const auto step = fuzz::one_of(Doubles{0.05, 0.1, 0.25, 0.5});
    const auto steps = fuzz::integers(1, 20);
    const auto reversion = fuzz::reals(0.05, 1.0);
    const auto near_one = fuzz::mapped(fuzz::magnitudes(-15.0, -1.0, true), [](double e) { return 1.0 + e; });
    return fuzz::Suite("fuzz: nimblecas.yieldcurve", 300)
        .function("discount_from_zero", discount_law, rate, fuzz::mixed(time, fuzz::one_of(Doubles{0.0}), 0.02), quote)
        .function("discount_from_zero, any argument", [](double z, double t, std::int64_t k) { return discount_from_zero(z, t, quote_of(k).comp, quote_of(k).freq); },
                  fuzz::any_real(), fuzz::any_real(), fuzz::integers(0, 500))
        .function("zero_from_discount", zero_law, fuzz::mixed(fuzz::reals(0.01, 1.5), near_one, 0.3), fuzz::magnitudes(-2.0, 2.0), quote)
        .function("zero_from_discount, any argument", [](double z, double t, std::int64_t k) { return zero_from_discount(z, t, quote_of(k).comp, quote_of(k).freq); },
                  fuzz::any_real(), fuzz::any_real(), fuzz::integers(0, 500))
        .function("Curve::create", curve_law, seed, quote, fuzz::integers(0, 1), unit, unit)
        .function("zero2disc", arrays_law, seed, quote)
        .function("disc2zero", arrays_law, seed, quote)
        .function("zero2fwd", arrays_law, seed, quote)
        .function("fwd2zero", arrays_law, seed, quote)
        .function("zero2par", par_law, seed, quote, fuzz::integers(1, 12))
        .function("par2zero", par_law, seed, quote, fuzz::integers(1, 12))
        .function("zbtprice", bootstrap_law, seed, quote, fuzz::integers(0, 1))
        .function("zbtprice, coupons between pillars", between_law, seed, fuzz::reals(0.05, 0.6), fuzz::reals(2.01, 2.7))
        .function("zbtyield", yields_law, seed, quote)
        .function("zero_rate", rate_law, seed, fuzz::magnitudes(-9.0, 2.0), fuzz::magnitudes(-1.0, 2.0), fuzz::magnitudes(-1.0, 2.0), quote)
        .function("fit_nelson_siegel", fit_law, seed, fuzz::reals(0.3, 8.0), fuzz::one_of(Doubles{0.0, 1e-5, 1e-3}))
        .function("fit_svensson", fit_law, seed, fuzz::reals(0.3, 8.0), fuzz::one_of(Doubles{0.0, 1e-4}))
        .function("build_hull_white", tree_law, seed, reversion, fuzz::magnitudes(-4.0, -1.5), step, steps, fuzz::reals(-0.1, 0.3))
        .function("callable_bond_price", certain_law, seed, step, steps)
        .function("callable_bond_oas", option_law, seed, reversion, fuzz::magnitudes(-3.0, -1.7), fuzz::reals(0.97, 1.03))
        .function("times_from_dates", dates_law, fuzz::integers(1000, 80'000), seed, fuzz::integers(0, 4))
        .run();
}
