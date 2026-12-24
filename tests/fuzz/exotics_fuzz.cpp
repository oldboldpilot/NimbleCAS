// Fuzz tests for nimblecas.exotics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every closed form against the integral it stands for: the payoff times the density of the price,
// with the reflection principle for barriers and extrema. The lattice, the finite differences and
// the simulation against the closed forms they converge to.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.exotics;
import nimblecas.pricing;
import nimblecas.quadrature;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::exotics;
using fuzz::Verdict;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto near(double a, double b, double tol) -> bool { return std::abs(a - b) <= tol; }
[[nodiscard]] auto broken(std::string_view what, double got, double want) -> Verdict {
    return std::format("{}: {:.17g} instead of {:.17g}", what, got, want);
}
[[nodiscard]] auto normal_cdf_of(double x) -> double { return 0.5 * std::erfc(-x / std::numbers::sqrt2); }
[[nodiscard]] auto density(double z) -> double { return std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi); }

// The integral of f from a to b with 40 pieces between any two of the breaks.
[[nodiscard]] auto integral(const auto& f, double a, double b, Doubles breaks = {}) -> double {
    static const GaussRule rule = gauss_legendre(16).value_or(GaussRule{});
    if (!(b > a)) {
        return 0.0;
    }
    std::erase_if(breaks, [&](double x) { return !(x > a && x < b); });
    breaks.push_back(a);
    breaks.push_back(b);
    std::ranges::sort(breaks);
    double sum = 0.0;
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
        const double h = (breaks.at(i + 1) - breaks.at(i)) / 40.0;
        for (int piece = 0; piece < 40; ++piece) {
            const double middle = breaks.at(i) + (piece + 0.5) * h;
            for (std::size_t k = 0; k < rule.nodes.size(); ++k) {
                sum += 0.5 * h * rule.weights.at(k) * f(middle + 0.5 * h * rule.nodes.at(k));
            }
        }
    }
    return sum;
}

struct Market {
    double rate;
    double yield;
    double vol;
    double time;
    [[nodiscard]] auto drift() const -> double { return rate - yield - 0.5 * vol * vol; }
    [[nodiscard]] auto spread() const -> double { return vol * std::sqrt(time); }
    [[nodiscard]] auto spec(double spot, double strike, OptionType type) const -> OptionSpec {
        return OptionSpec{}.with_spot(spot).with_strike(strike).with_rate(rate).with_dividend(yield).with_volatility(vol).with_expiry(time).with_type(type);
    }
};
[[nodiscard]] auto markets() -> fuzz::Domain<Market> {
    return {.draw = [](fuzz::Source& s) {
        const bool same = s.chance(0.15);  // no cost of carry
        const double rate = s.chance(0.1) ? -0.3 * s.unit() : -0.02 + 0.12 * s.unit();
        return Market{.rate = rate, .yield = same ? rate : 0.08 * s.unit(), .vol = 0.08 + 0.5 * s.unit(), .time = 0.1 + 2.9 * s.unit()};
    }};
}
[[nodiscard]] auto type_of(bool call) -> OptionType { return call ? OptionType::call : OptionType::put; }
[[nodiscard]] auto pays(bool call, double price, double strike) -> double { return std::max(call ? price - strike : strike - price, 0.0); }

// --- Lattices and differences ------------------------------------------------

auto lattice_law(const Market& m, double strike, bool call) -> Verdict {
    const OptionSpec spec = m.spec(100.0, strike, type_of(call));
    // The value of a lattice swings around the limit; the mean of two neighbours is much closer.
    const auto smooth = [&](Exercise how) {
        return zip_results(crr_binomial(spec, 400, how), crr_binomial(spec, 401, how)).transform([](const auto& two) {
            return 0.5 * (std::get<0>(two) + std::get<1>(two));
        });
    };
    return zip_results(smooth(Exercise::european), smooth(Exercise::american), pricing::black_scholes_price(spec),
                       fd_pde_price(spec, 400, 100, Exercise::european), fd_pde_price(spec, 400, 100, Exercise::american))
        .transform(unpacked([&](double european, double american, double exact, double grid, double grid_american) -> Verdict {
            const double wide = std::exp(5.0 * m.spread());  // of the grid, whose step grows with it
            if (!near(european, exact, 0.05)) {
                return broken("lattice", european, exact);
            }
            if (!near(grid, exact, 0.01 * wide)) {
                return broken("differences", grid, exact);
            }
            if (american < std::max(european, pays(call, 100.0, strike)) - 1e-9 || grid_american < grid - 1e-6) {
                return broken("the right to exercise costs", american, european);
            }
            if (call && m.yield <= 0.0 && m.rate >= 0.0 && !near(american, european, 1e-9)) {
                return broken("early exercise without a dividend", american, european);
            }
            return near(american, grid_american, 0.05 + 0.012 * wide) ? fuzz::pass() : broken("American by differences", grid_american, american);
        }))
        .value_or("refused");
}
// Two steps worked out by hand.
auto two_steps_law(const Market& m, double strike, bool call, bool american) -> Verdict {
    const OptionSpec spec = m.spec(100.0, strike, type_of(call));
    const double dt = m.time / 2.0;
    const double u = std::exp(m.vol * std::sqrt(dt));
    const double p = (std::exp((m.rate - m.yield) * dt) - 1.0 / u) / (u - 1.0 / u);
    const double disc = std::exp(-m.rate * dt);
    const auto exercise = [&](double value, double price) { return american ? std::max(value, pays(call, price, strike)) : value; };
    const double up = exercise(disc * (p * pays(call, 100.0 * u * u, strike) + (1.0 - p) * pays(call, 100.0, strike)), 100.0 * u);
    const double down = exercise(disc * (p * pays(call, 100.0, strike) + (1.0 - p) * pays(call, 100.0 / (u * u), strike)), 100.0 / u);
    const double want = exercise(disc * (p * up + (1.0 - p) * down), 100.0);
    return crr_binomial(spec, 2, american ? Exercise::american : Exercise::european)
        .transform([&](double got) { return near(got, want, 1e-11 * u * u * 100.0) ? fuzz::pass() : broken("two steps", got, want); })
        .value_or(p < 0.0 || p > 1.0 ? fuzz::skip() : Verdict{"refused"});
}
auto dividends_law(const Market& m, double strike, bool call, double when, double amount) -> Verdict {
    const OptionSpec spec = m.spec(100.0, strike, type_of(call));
    const std::array paid{CashDividend{.time = when * m.time, .amount = amount}, CashDividend{.time = 0.0, .amount = 7.0},
                          CashDividend{.time = 1.5 * m.time, .amount = 9.0}};  // the last two do not count
    const double worth = amount * std::exp(-m.rate * paid.front().time);
    const OptionSpec reduced = spec.with_spot(100.0 - worth).with_dividend(0.0);
    const auto expected = pricing::black_scholes_price(reduced);
    // Exercise just before the dividend: an option to that date, with the dividend in the price.
    const auto before = pricing::black_scholes_price(reduced.with_expiry(paid.front().time).with_strike(strike - amount));
    return zip_results(crr_binomial_discrete_div(spec, 400, Exercise::european, paid), crr_binomial_discrete_div(spec, 400, Exercise::american, paid), expected, before)
        .transform(unpacked([&](double european, double american, double exact, double early) -> Verdict {
            if (!near(european, exact, 0.15)) {
                return broken("European", european, exact);
            }
            if (american < std::max({european - 1e-9, pays(call, 100.0, strike) - 1e-9, early - 0.35})) {
                return broken("American", american, std::max(european, early));
            }
            return crr_binomial_discrete_div(spec, 50, Exercise::european, std::array{CashDividend{.time = 0.5 * m.time, .amount = 300.0}}) ==
                           std::unexpected(MathError::domain_error)
                       ? fuzz::pass() : Verdict{"dividends above the price"};
        }))
        .value_or("refused");
}

// --- Barriers and extrema ----------------------------------------------------

auto barrier_law(const Market& m, double strike, double distance, bool call, bool down, double rebate) -> Verdict {
    const double level = 100.0 * std::exp(down ? -distance : distance);
    const OptionSpec spec = m.spec(100.0, strike, type_of(call));
    const double h = std::log(level / 100.0);
    const double nu = m.drift();
    const double s = m.spread();
    // The density of the logarithm of the price at expiry on paths that never met the barrier.
    const auto alive = [&](double x) {
        return (density((x - nu * m.time) / s) - std::exp(2.0 * nu * h / (m.vol * m.vol)) * density((x - 2.0 * h - nu * m.time) / s)) / s;
    };
    const double centre = nu * m.time;
    const double from = down ? h : std::min(centre, h) - 12.0 * s;
    const double to = down ? std::max(centre, h) + 12.0 * s : h;
    const double k = std::log(strike / 100.0);
    const double disc = std::exp(-m.rate * m.time);
    const double kept = disc * integral([&](double x) { return pays(call, 100.0 * std::exp(x), strike) * alive(x); }, from, to, {k, centre});
    const double survival = integral(alive, from, to, {centre});
    // Cash at the first time t of a hit; in v = 1/sqrt(t) the density is smooth.
    const double hit = integral([&](double v) {
        const double t = 1.0 / (v * v);
        const double z = (h - nu * t) / (m.vol * std::sqrt(t));
        return std::exp(-m.rate * t) * std::abs(h) / m.vol * density(z) * 2.0;
    }, 1.0 / std::sqrt(m.time), 1.0 / std::sqrt(m.time) + 14.0 * m.vol / std::abs(h) + std::abs(nu) / m.vol + 1.0);
    const Barrier side = down ? Barrier::down : Barrier::up;
    return zip_results(barrier_analytic(spec, level, side, false), barrier_analytic(spec, level, side, true), barrier_analytic(spec, level, side, false, rebate),
                       barrier_analytic(spec, level, side, true, rebate), pricing::black_scholes_price(spec))
        .transform(unpacked([&](double out, double in, double out_cash, double in_cash, double plain) -> Verdict {
            const double tol = 1e-9 * (100.0 + strike) * (1.0 + std::exp(2.0 * nu * h / (m.vol * m.vol)));
            if (!near(out, kept, tol)) {
                return broken("knock-out", out, kept);
            }
            if (!near(in, plain - kept, tol)) {
                return broken("knock-in", in, plain - kept);
            }
            if (!near(in_cash - in, rebate * disc * survival, tol)) {
                return broken("cash of a knock-in", in_cash - in, rebate * disc * survival);
            }
            if (!near(out_cash - out, rebate * hit, tol)) {
                return broken("cash of a knock-out", out_cash - out, rebate * hit);
            }
            return barrier_analytic(spec, 100.0, side, false) == std::unexpected(MathError::domain_error) &&
                           barrier_analytic(spec, 100.0, side, true, rebate) == std::unexpected(MathError::domain_error)
                       ? fuzz::pass() : Verdict{"a barrier at the price"};
        }))
        .value_or("refused");
}

auto lookback_law(const Market& m, double past, bool call, bool fresh) -> Verdict {
    const double extremum = fresh ? 100.0 : 100.0 * std::exp(call ? -past : past);
    const double nu = m.drift();
    const double s = m.spread();
    // The chance that the price gets beyond 100 exp(h), above for a put and below for a call.
    const auto beyond = [&](double h) {
        const double sign = call ? -1.0 : 1.0;
        return normal_cdf_of(sign * (nu * m.time - h) / s) + std::exp(2.0 * nu * h / (m.vol * m.vol)) * normal_cdf_of(sign * (-h - nu * m.time) / s);
    };
    const double start = std::log(extremum / 100.0);
    const double reach = 12.0 * s + std::abs(nu) * m.time;
    const double moved = call ? -integral([&](double h) { return beyond(h) * 100.0 * std::exp(h); }, start - reach, start)
                              : integral([&](double h) { return beyond(h) * 100.0 * std::exp(h); }, start, start + reach);
    const double disc = std::exp(-m.rate * m.time);
    const double forward = 100.0 * std::exp((m.rate - m.yield) * m.time);
    const double want = disc * (call ? forward - extremum - moved : extremum + moved - forward);
    return lookback_price(m.spec(100.0, 1.0, type_of(call)), fresh ? 0.0 : extremum)
        .transform([&](double got) { return near(got, want, 2e-8) ? fuzz::pass() : broken("lookback", got, want); })
        .value_or("refused");
}
// A cost of carry that goes to 0 through every size.
auto flat_law(const Market& m, double past, bool call, double carry) -> Verdict {
    Market at = m;
    at.yield = at.rate - carry;
    return lookback_law(at, past, call, false);
}

// --- Several assets and options on options -----------------------------------

struct Pair {
    double spot1;
    double spot2;
    double vol1;
    double vol2;
    double yield1;
    double yield2;
    double rho;
};
[[nodiscard]] auto pairs() -> fuzz::Domain<Pair> {
    return {.draw = [](fuzz::Source& s) {
        const std::array ends{-1.0, 0.0, 1.0};
        return Pair{.spot1 = 50.0 + 100.0 * s.unit(), .spot2 = 50.0 + 100.0 * s.unit(), .vol1 = 0.1 + 0.4 * s.unit(), .vol2 = s.chance(0.1) ? 0.0 : 0.4 * s.unit(),
                    .yield1 = 0.06 * s.unit(), .yield2 = 0.06 * s.unit(), .rho = s.chance(0.2) ? ends.at(s.below(3)) : 1.98 * s.unit() - 0.99};
    }};
}
struct Exchange {
    double mean;
    double square;  // the mean of the square
    double chance;  // that it pays at all
};
// max(S1 - S2 - K, 0), discounted: for each value of the second price the first is lognormal.
[[nodiscard]] auto exchange_moments(const Pair& p, double strike, double rate, double time) -> Exchange {
    const double root = std::sqrt(time);
    const double rest = p.vol1 * std::sqrt(std::max(1.0 - p.rho * p.rho, 0.0)) * root;
    const auto given = [&](double z) -> std::array<double, 3> {
        const double second = p.spot2 * std::exp((rate - p.yield2 - 0.5 * p.vol2 * p.vol2) * time + p.vol2 * root * z) + strike;
        const double middle = p.spot1 * std::exp((rate - p.yield1 - 0.5 * p.vol1 * p.vol1 * p.rho * p.rho) * time + p.vol1 * p.rho * root * z);
        if (rest < 1e-9 || second <= 0.0) {
            const double pay = std::max(middle - second, 0.0);
            return {pay * density(z), pay * pay * density(z), pay > 0.0 ? density(z) : 0.0};
        }
        const double d = std::log(middle / second) / rest + 0.5 * rest;
        const double above = normal_cdf_of(d);
        const double paid = normal_cdf_of(d - rest);
        return {(middle * above - second * paid) * density(z),
                (middle * middle * std::exp(rest * rest) * normal_cdf_of(d + rest) - 2.0 * middle * second * above + second * second * paid) * density(z), paid * density(z)};
    };
    // With no rest there is a kink where the two prices cross; many pieces make its error small.
    Doubles breaks;
    for (int i = -100; i <= 100; ++i) {
        breaks.push_back(0.1 * i);
    }
    const double disc = std::exp(-rate * time);
    const auto part = [&](std::size_t k) { return integral([&](double z) { return given(z).at(k); }, -12.0, 12.0, breaks); };
    return {disc * part(0), disc * disc * part(1), part(2)};
}
[[nodiscard]] auto exchange_value(const Pair& p, double strike, double rate, double time) -> double { return exchange_moments(p, strike, rate, time).mean; }
auto exchange_law(const Pair& p, double rate, double time, double strike) -> Verdict {
    return zip_results(margrabe_exchange(p.spot1, p.spot2, p.yield1, p.yield2, p.vol1, p.vol2, p.rho, time),
                       kirk_spread(p.spot1, p.spot2, 0.0, rate, p.yield1, p.yield2, p.vol1, p.vol2, p.rho, time),
                       kirk_spread(p.spot1, p.spot2, strike, rate, p.yield1, p.yield2, p.vol1, p.vol2, p.rho, time))
        .transform(unpacked([&](double exchange, double kirk, double spread) -> Verdict {
            const double want = exchange_value(p, 0.0, rate, time);
            if (!near(exchange, want, 1e-6) || !near(kirk, exchange, 1e-11)) {
                return broken("exchange", exchange, want);
            }
            // Kirk's is an approximation: good to some parts in a thousand of the prices.
            const double wide = exchange_value(p, strike, rate, time);
            return near(spread, wide, 0.004 * (p.spot1 + p.spot2)) ? fuzz::pass() : broken("spread", spread, wide);
        }))
        .value_or("refused");
}
auto basket_law(const Pair& p, double rate, double time, std::int64_t seed) -> Verdict {
    const std::array assets{BasketAsset{.spot = p.spot1, .volatility = p.vol1, .dividend_yield = p.yield1, .weight = 1.0},
                            BasketAsset{.spot = p.spot2, .volatility = p.vol2, .dividend_yield = p.yield2, .weight = -1.0}};
    const double rho = 0.98 * p.rho;
    const Doubles correlation{1.0, rho, rho, 1.0};
    Pair drawn = p;
    drawn.rho = rho;
    const Exchange want = exchange_moments(drawn, 0.0, rate, time);
    const auto run = [&](OptionType type, const Doubles& c) { return basket_mc(assets, c, 0.0, rate, time, type, 4000, static_cast<std::uint64_t>(seed)); };
    const double parity = p.spot1 * std::exp(-p.yield1 * time) - p.spot2 * std::exp(-p.yield2 * time);
    return zip_results(run(OptionType::call, correlation), run(OptionType::put, correlation), run(OptionType::call, correlation))
        .transform(unpacked([&](const McResult& call, const McResult& put, const McResult& again) -> Verdict {
            if (again.price != call.price || again.std_error != call.std_error || call.paths != 4000) {
                return "another result for the same seed";
            }
            // The mean of 8000 paths, of which 100 or more pay: then it is close to normal.
            if (want.chance > 0.0125 && !near(call.price, want.mean, 7.0 * std::sqrt(want.square / 4000.0) + 1e-3)) {
                return broken("basket", call.price, want.mean);
            }
            if (!near(call.price - put.price, parity, 6.0 * (call.std_error + put.std_error) + 1e-9)) {
                return broken("call less put", call.price - put.price, parity);
            }
            return run(OptionType::call, {1.0, 0.5, 0.4, 1.0}) == std::unexpected(MathError::domain_error) &&
                           run(OptionType::call, {2.0, 0.5, 0.5, 1.0}) == std::unexpected(MathError::domain_error) &&
                           run(OptionType::call, {1.0, 1.1, 1.1, 1.0}) == std::unexpected(MathError::domain_error)
                       ? fuzz::pass() : Verdict{"accepted a matrix that is no correlation"};
        }))
        .value_or("refused");
}
auto bivariate_law(double a, double b, double rho) -> Verdict {
    const double rest = std::sqrt((1.0 - rho) * (1.0 + rho));
    const auto f = [&](double x) { return density(x) * normal_cdf_of((b - rho * x) / rest); };
    // The second factor goes from 0 to 1 within a few `rest` of b/rho.
    Doubles breaks{0.0};
    if (rho != 0.0) {
        for (const double k : {-8.0, -2.0, 0.0, 2.0, 8.0}) {
            breaks.push_back((b + k * rest) / rho);
        }
    }
    const double want = integral(f, -13.0, std::min(a, 13.0), breaks);
    const double got = bivariate_normal_cdf(a, b, rho);
    const double other = bivariate_normal_cdf(b, a, rho);
    // The sum of some thousand terms of the integral is itself only good to about 1e-14.
    return near(got, want, 2e-14) && near(got, other, 1e-15) ? fuzz::pass() : broken("bivariate normal", got, want);
}
auto bivariate_ends_law(double a, double b) -> Verdict {
    const double inf = std::numeric_limits<double>::infinity();
    const double pa = normal_cdf_of(a);
    const double pb = normal_cdf_of(b);
    const bool right = near(bivariate_normal_cdf(a, b, 1.0), std::min(pa, pb), 1e-15) && near(bivariate_normal_cdf(a, b, -1.0), std::max(pa - normal_cdf_of(-b), 0.0), 2e-16) &&
                       near(bivariate_normal_cdf(a, b, 0.0), pa * pb, 1e-15) && near(bivariate_normal_cdf(a, inf, 0.3), pa, 1e-15) && bivariate_normal_cdf(-inf, b, 0.3) == 0.0 &&
                       near(bivariate_normal_cdf(a, b, 0.4) + bivariate_normal_cdf(a, -b, -0.4), pa, 3e-15);
    return right ? fuzz::pass() : Verdict{"an end of the range"};
}
// What a choice at time t1 is worth: the mean over the price there.
[[nodiscard]] auto at_first_date(const Market& m, double t1, const auto& value) -> double {
    Doubles breaks;
    for (int i = -30; i <= 30; ++i) {
        breaks.push_back(0.3 * i);
    }
    return std::exp(-m.rate * t1) * integral([&](double z) {
        return density(z) * value(100.0 * std::exp(m.drift() * t1 + m.vol * std::sqrt(t1) * z));
    }, -12.0, 12.0, breaks);
}
auto compound_law(const Market& m, double strike, double first, double part) -> Verdict {
    const double t1 = part * m.time;
    Market rest = m;
    rest.time = m.time - t1;
    const auto call = [&](double s) { return pricing::black_scholes_price(rest.spec(s, strike, OptionType::call)).value_or(1e9); };
    const auto put = [&](double s) { return pricing::black_scholes_price(rest.spec(s, strike, OptionType::put)).value_or(1e9); };
    const OptionSpec spec = m.spec(100.0, strike, OptionType::call);
    return zip_results(geske_compound(spec, first, strike, t1), geske_compound(spec, 0.0, strike, t1), chooser_price(spec, t1), pricing::black_scholes_price(spec))
        .transform(unpacked([&](double compound, double free, double choice, double whole) -> Verdict {
            const double want = at_first_date(m, t1, [&](double s) { return std::max(call(s) - first, 0.0); });
            const double chosen = at_first_date(m, t1, [&](double s) { return std::max(call(s), put(s)); });
            if (!near(compound, want, 1e-5)) {
                return broken("compound", compound, want);
            }
            if (!near(free, whole, 1e-12)) {
                return broken("without a premium", free, whole);
            }
            return near(choice, chosen, 1e-5) ? fuzz::pass() : broken("chooser", choice, chosen);
        }))
        .value_or("refused");
}

[[nodiscard]] auto any_spec() -> fuzz::Domain<OptionSpec> {
    return {.draw = [value = fuzz::mixed(fuzz::reals(-1.0, 120.0), fuzz::any_real(), 0.2)](fuzz::Source& s) {
        const std::array v{value.draw(s), value.draw(s), value.draw(s), value.draw(s), value.draw(s), value.draw(s)};
        return OptionSpec{}.with_spot(v[0]).with_strike(v[1]).with_rate(v[2] * 0.01).with_dividend(v[3] * 0.01).with_volatility(v[4] * 0.01).with_expiry(v[5] * 0.05).with_type(type_of(s.chance(0.5)));
    }};
}

}  // namespace

auto main() -> int {
    const auto market = markets();
    const auto strike = fuzz::reals(70.0, 140.0);
    const auto coin = fuzz::one_of(std::vector<bool>{false, true});
    const auto distance = fuzz::reals(0.02, 0.5);
    const auto past = fuzz::reals(0.0, 0.4);
    const auto time = fuzz::reals(0.1, 3.0);
    const auto rate = fuzz::reals(-0.02, 0.1);
    const auto limits = fuzz::mixed(fuzz::reals(-4.0, 4.0), fuzz::magnitudes(-6.0, 0.8, true), 0.2);
    const auto rho = fuzz::mixed(fuzz::reals(-0.95, 0.95), fuzz::mapped(fuzz::magnitudes(-9.0, -1.0, true), [](double e) { return e > 0.0 ? 1.0 - e : -1.0 - e; }), 0.4);
    const auto any = fuzz::any_real();
    return fuzz::Suite("fuzz: nimblecas.exotics", 200)
        .function("crr_binomial", lattice_law, market, strike, coin)
        .function("crr_binomial, two steps", two_steps_law, market, strike, coin, coin)
        .function("crr_binomial, any argument", [](const OptionSpec& s, bool a) { return crr_binomial(s, 6, a ? Exercise::american : Exercise::european); }, any_spec(), coin)
        .function("crr_binomial_discrete_div", dividends_law, market, strike, coin, fuzz::reals(0.1, 0.95), fuzz::reals(0.0, 20.0))
        .function("barrier_analytic", barrier_law, market, strike, distance, coin, coin, fuzz::reals(0.0, 10.0))
        .function("barrier_analytic, any argument", [](const OptionSpec& s, double h, bool d, bool i) { return barrier_analytic(s, h, d ? Barrier::down : Barrier::up, i, 1.0); },
                  any_spec(), fuzz::reals(0.0, 200.0), coin, coin)
        .function("lookback_price", lookback_law, market, past, coin, coin)
        .function("lookback_price, small carry", flat_law, market, past, coin, fuzz::magnitudes(-12.0, -1.0, true))
        .function("lookback_price, any argument", [](const OptionSpec& s, double e) { return lookback_price(s, e); }, any_spec(), any)
        .function("fd_pde_price", lattice_law, market, strike, coin)
        .function("fd_pde_price, any argument", [](const OptionSpec& s, bool a) { return fd_pde_price(s, 12, 6, a ? Exercise::american : Exercise::european); }, any_spec(), coin)
        .function("margrabe_exchange", exchange_law, pairs(), rate, time, fuzz::reals(0.0, 15.0))
        .function("margrabe_exchange, any argument", [](double a, double b, double c, double d, double t) { return margrabe_exchange(a, b, 0.0, c, d, 0.2, 0.5, t); }, any, any, any, any, any)
        .function("kirk_spread", exchange_law, pairs(), rate, time, fuzz::reals(0.0, 15.0))
        .function("kirk_spread, any argument", [](double a, double b, double c, double d, double t) { return kirk_spread(a, b, c, d, 0.0, 0.0, 0.2, 0.3, 0.5, t); }, any, any, any, any, any)
        .function("bivariate_normal_cdf", bivariate_law, limits, limits, rho)
        .function("bivariate_normal_cdf, ends", bivariate_ends_law, limits, limits)
        .function("geske_compound", compound_law, market, strike, fuzz::reals(0.5, 25.0), fuzz::reals(0.1, 0.9))
        .function("geske_compound, any argument", [](const OptionSpec& s, double k1, double k2, double t) { return geske_compound(s, k1, k2, t); }, any_spec(), any, any, any)
        .function("chooser_price", compound_law, market, strike, fuzz::reals(0.5, 25.0), fuzz::reals(0.1, 0.9))
        .function("basket_mc", basket_law, pairs(), rate, time, fuzz::integers(1, 1'000'000))
        .run();
}
