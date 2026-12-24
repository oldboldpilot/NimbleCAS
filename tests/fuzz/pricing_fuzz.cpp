// Fuzz tests for nimblecas.pricing.
// @author Olumuyiwa Oluwasanmi
//
// Closed forms against quadrature of the payoff, parities, differences of the price,
// lattices and simulations against the closed forms within their stated errors.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.svgplot;
import nimblecas.pricing;
import nimblecas.pricing.plots;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::pricing;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto market(double s, double k, double r, double q, double v, double t,
                          std::int64_t type) -> OptionSpec {
    return OptionSpec{}
        .with_spot(s)
        .with_strike(k)
        .with_rate(r / 1000.0)
        .with_dividend(q / 1000.0)
        .with_volatility(0.05 + v / 200.0)
        .with_expiry(t / 40.0)
        .with_type(type == 0 ? OptionType::call : OptionType::put);
}

// The discounted expectation of f(S_T) over normals in [from, 12], by Simpson's rule.
[[nodiscard]] auto expectation(const OptionSpec& o, const std::function<double(double)>& f,
                               double from, double to) -> double {
    const double vol = o.volatility;
    const double t = o.time_to_expiry;
    const double drift = std::log(o.spot) + (o.rate - o.dividend_yield - 0.5 * vol * vol) * t;
    const double spread = vol * std::sqrt(t);
    constexpr int steps = 4000;
    const double h = (to - from) / steps;
    double sum = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double z = from + h * i;
        const double w = i == 0 || i == steps ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0);
        sum += w * f(std::exp(drift + spread * z)) * std::exp(-0.5 * z * z);
    }
    return std::exp(-o.rate * t) * sum * h / 3.0 / std::sqrt(2.0 * std::numbers::pi);
}

// The expectation over the side of the strike where the option pays.
[[nodiscard]] auto paid(const OptionSpec& o, const std::function<double(double)>& f) -> double {
    const double vol = o.volatility;
    const double t = o.time_to_expiry;
    const double drift = std::log(o.spot) + (o.rate - o.dividend_yield - 0.5 * vol * vol) * t;
    const double edge =
        std::clamp((std::log(o.strike) - drift) / (vol * std::sqrt(t)), -14.0, 14.0);
    return o.type == OptionType::call ? expectation(o, f, edge, 14.0)
                                      : expectation(o, f, -14.0, edge);
}

auto closed_forms(double s, double k, double r, double q, double v, double t, std::int64_t type)
    -> fuzz::Verdict {
    const OptionSpec o = market(s, k, r, q, v, t, type);
    const double tol = 1e-8 * (s + k);
    const auto price = black_scholes_price(o);
    const auto cash = digital_cash_or_nothing(o, 5.0);
    const auto asset = digital_asset_or_nothing(o);
    if (!price || !cash || !asset) {
        return "refused";
    }
    const double want = paid(o, [&](double x) { return o.payoff(x); });
    if (std::abs(*price - want) > tol) {
        return std::format("price {} integral {}", *price, want);
    }
    if (std::abs(*cash - paid(o, [](double) { return 5.0; })) > 1e-7 ||
        std::abs(*asset - paid(o, [](double x) { return x; })) > tol) {
        return "digitals";
    }
    const double forward = s * std::exp((o.rate - o.dividend_yield) * o.time_to_expiry);
    const auto on_forward = black76_price(type == 0, forward, k, o.rate, o.volatility,
                                          o.time_to_expiry);
    const auto one_date = geometric_asian_price(o, 1);
    const auto other = black_scholes_price(
        o.with_type(type == 0 ? OptionType::put : OptionType::call));
    const double sign = type == 0 ? 1.0 : -1.0;
    const double parity = s * std::exp(-o.dividend_yield * o.time_to_expiry) -
                          k * std::exp(-o.rate * o.time_to_expiry);
    if (!on_forward || std::abs(*on_forward - *price) > tol || !one_date ||
        std::abs(*one_date - *price) > tol || !other ||
        std::abs(sign * (*price - *other) - parity) > tol) {
        return "black76, one-date average or parity";
    }
    return fuzz::pass();
}

auto sensitivities(double s, double k, double r, double q, double v, double t,
                   std::int64_t type) -> fuzz::Verdict {
    const OptionSpec o = market(s, k, r, q, v, t + 4.0, type);
    const auto g = black_scholes_greeks(o);
    const auto x = black_scholes_extended_greeks(o);
    if (!g || !x) {
        return "refused";
    }
    const auto at = [](const OptionSpec& spec) {
        return black_scholes_greeks(spec).value_or(Greeks{});
    };
    const auto d = [&](auto set, double value, double h, auto field) {
        return (field(at((o.*set)(value + h))) - field(at((o.*set)(value - h)))) / (2.0 * h);
    };
    const auto price = [](const Greeks& a) { return a.price; };
    const auto delta = [](const Greeks& a) { return a.delta; };
    const auto gamma = [](const Greeks& a) { return a.gamma; };
    const auto vega = [](const Greeks& a) { return a.vega; };
    const auto rho = [](const Greeks& a) { return a.rho; };
    const double hs = 1e-4 * s;
    const double sig = o.volatility;
    const double T = o.time_to_expiry;
    const auto spot = &OptionSpec::with_spot;
    const auto vol = &OptionSpec::with_volatility;
    const auto time = &OptionSpec::with_expiry;
    const auto rate = &OptionSpec::with_rate;
    const auto yield = &OptionSpec::with_dividend;
    const auto strike = &OptionSpec::with_strike;
    const std::array<std::pair<double, double>, 14> pairs{{
        {g->delta, d(spot, s, hs, price)},
        {g->gamma, d(spot, s, hs, delta)},
        {g->vega, d(vol, sig, 1e-5, price)},
        {g->theta, -d(time, T, 1e-5, price)},
        {g->rho, d(rate, o.rate, 1e-5, price)},
        {x->vanna, d(vol, sig, 1e-5, delta)},
        {x->vomma, d(vol, sig, 1e-5, vega)},
        {x->speed, d(spot, s, hs, gamma)},
        {x->zomma, d(vol, sig, 1e-5, gamma)},
        {x->dual_delta, d(strike, k, 1e-4 * k, price)},
        {x->epsilon, d(yield, o.dividend_yield, 1e-5, price)},
        {x->vera, d(vol, sig, 1e-5, rho)},
        {x->charm, d(time, T, 1e-5, delta)},
        {x->veta, -d(time, T, 1e-5, vega)},
    }};
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        const auto [got, want] = pairs.at(i);
        const double scale = std::max({std::abs(got), std::abs(want), 1e-2 * (s + k) / 100.0});
        if (std::abs(got - want) > 2e-2 * scale) {
            return std::format("sensitivity {}: {} against {}", i, got, want);
        }
    }
    return fuzz::pass();
}

auto inverted(double s, double k, double r, double v, double t, std::int64_t type)
    -> fuzz::Verdict {
    const OptionSpec o = market(s, k, r, 0.0, v, t, type);
    const auto price = black_scholes_price(o);
    if (!price || !(*price > 0.0)) {
        return fuzz::skip();
    }
    const auto vol = implied_volatility(o, *price);
    if (!vol) {
        // Refused only where the price does not name a volatility.
        const auto g = black_scholes_greeks(o);
        return g && g->vega > 1e-3 * (s + k) / 100.0 ? fuzz::Verdict{"refused a clear price"}
                                                     : fuzz::pass();
    }
    return std::abs(*vol - o.volatility) <= 1e-5 ? fuzz::pass()
                                                  : fuzz::Verdict{std::format(
                                                        "{} for {}", *vol, o.volatility)};
}

auto lattice(double s, double k, double r, double q, double v, double t, std::int64_t type)
    -> fuzz::Verdict {
    const OptionSpec o = market(s, k, r, q, v + 20.0, t, type);
    const auto exact = black_scholes_price(o);
    const auto euro = trinomial_price(o, 400, Exercise::european);
    const auto american = trinomial_price(o, 400, Exercise::american);
    const Doubles dates{o.time_to_expiry / 2.0};
    const auto bermudan = trinomial_price(o, 400, Exercise::bermudan, dates);
    if (!exact || !euro || !american || !bermudan) {
        return "refused";
    }
    const double tol = 2e-3 * (s + k) * o.volatility * std::sqrt(o.time_to_expiry);
    if (std::abs(*euro - *exact) > tol) {
        return std::format("lattice {} formula {}", *euro, *exact);
    }
    return *american >= *bermudan - 1e-9 && *bermudan >= *euro - 1e-9 &&
                   *american >= o.payoff(s) - 1e-9
               ? fuzz::pass()
               : fuzz::Verdict{"more rights, less value"};
}

auto simulation(double s, double k, double r, double v, double t, std::int64_t type,
                std::int64_t seed) -> fuzz::Verdict {
    const OptionSpec o = market(s, k, r, 10.0, v, t, type);
    const auto key = static_cast<std::uint64_t>(seed);
    constexpr std::uint64_t paths = 20'000;
    const auto exact = black_scholes_price(o);
    const auto mc = monte_carlo_european(o, paths, key);
    const auto both = monte_carlo_european_parallel(o, paths, key);
    const auto in = barrier_option_mc(o, 0.9 * s, true, paths, 8, key);
    const auto out = barrier_option_mc(o, 0.9 * s, false, paths, 8, key);
    const auto through = barrier_option_mc(o, 1e-9, false, paths, 8, key);
    const auto at_once = barrier_option_mc(o, s, false, 100, 4, key);
    if (!exact || !mc || !both || !in || !out || !through || !at_once) {
        return "refused";
    }
    // Where almost no path pays, the sample says nothing about its own error.
    if (*exact < 0.1) {
        return fuzz::skip();
    }
    const double slack = 1e-3 * (s + k) / 100.0;
    if (std::abs(mc->price - *exact) > 5.0 * mc->std_error + slack ||
        mc->price != both->price) {
        return std::format("simulation {} +- {} formula {}", mc->price, mc->std_error, *exact);
    }
    if (std::abs(in->price + out->price - through->price) > 1e-9 * (s + k) ||
        at_once->price != 0.0) {
        return "in plus out is not the option";
    }
    const auto asian =
        zip_results(monte_carlo_asian(o, paths, 8, key, true), monte_carlo_asian(o, paths, 8, key, false), geometric_asian_price(o, 8))
            .transform(unpacked([&](const McResult& average, const McResult& raw, double geometric) -> std::string {
                // These hold for every sample, whatever its errors are worth.
                if (average.price < 0.0 || average.std_error > raw.std_error * (1.0 + 1e-9)) {
                    return std::format("the control variate gives {} +- {} for {} +- {}", average.price, average.std_error, raw.price,
                                       raw.std_error);
                }
                // Where few paths pay, the sample says nothing about its own error. The price of the European
                // option does not tell: the average seldom goes so far.
                if (std::min(raw.price, geometric) < 0.1) {
                    return {};
                }
                const double room = 5.0 * average.std_error + slack;
                const bool ordered = type == 0 ? average.price >= geometric - room : average.price <= geometric + room;
                return ordered && std::abs(average.price - raw.price) <= 5.0 * raw.std_error + slack
                           ? std::string{}
                           : std::format("average {} +- {}, without control variate {} +- {}, geometric {}", average.price,
                                         average.std_error, raw.price, raw.std_error, geometric);
            }))
            .value_or("refused");
    if (!asian.empty()) {
        return asian;
    }
    const auto early = longstaff_schwartz_american(o, paths, 25, key);
    const auto american = trinomial_price(o, 200, Exercise::american);
    if (!early || !american || early->price > *american + 5.0 * early->std_error + slack ||
        early->price < *american - 0.03 * *american - 6.0 * early->std_error - slack) {
        return std::format("least squares {} lattice {}", early ? early->price : -1.0,
                           american.value_or(-1.0));
    }
    return std::abs(mc->confidence_half_width() - 1.96 * mc->std_error) < 1e-15
               ? fuzz::pass()
               : fuzz::Verdict{"half width"};
}

auto books(double a, double b, double qa, double qb, double at) -> fuzz::Verdict {
    const OptionSpec x = market(100.0, a, 20.0, 0.0, 30.0, 40.0, 0);
    const OptionSpec y = market(100.0, b, 20.0, 0.0, 30.0, 40.0, 1);  // the builder adds to itself
    Portfolio book = Portfolio::create();
    std::ignore = book.add(x, qa).with(Position{y, qb});  // both add to the book
    const auto value = book.value();
    const auto greeks = book.greeks();
    const auto p = black_scholes_greeks(x);
    const auto q = black_scholes_greeks(y);
    if (!value || !greeks || !p || !q) {
        return "refused";
    }
    const double want = qa * p->price + qb * q->price;
    const double pay = qa * x.payoff(at) + qb * y.payoff(at);
    const auto marked = option_mark_to_market_pnl(x, at);
    return book.legs().size() == 2 && std::abs(*value - want) <= 1e-9 * (1.0 + std::abs(want)) &&
                   std::abs(greeks->delta - (qa * p->delta + qb * q->delta)) <= 1e-9 * (qa + qb) &&
                   std::abs(book.payoff_at(at) - pay) <= 1e-9 * (1.0 + std::abs(pay)) &&
                   marked && std::abs(*marked - (p->price - at)) <= 1e-9 * (100.0 + at) &&
                   option_pnl_at_expiry(x, 3.0, at) == x.payoff(at) - 3.0
               ? fuzz::pass()
               : fuzz::Verdict{"book"};
}

auto normal(double p) -> fuzz::Verdict {
    const double u = p / 1001.0;
    const auto x = inverse_norm_cdf(u);
    if (!x || std::abs(norm_cdf(*x) - u) > 1e-12) {
        return "quantile";
    }
    const double h = 1e-5;
    return std::abs((norm_cdf(*x + h) - norm_cdf(*x - h)) / (2.0 * h) - norm_pdf(*x)) < 1e-6
               ? fuzz::pass()
               : fuzz::Verdict{"density"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto any = fuzz::one_of(Doubles{-inf, inf, nan, -1e300, -1.0, 0.0, 1e-300, 0.05, 0.2,
                                          1.0, 5.0, 100.0, 1000.0, 1e300});
    const auto specs = fuzz::mapped(
        fuzz::vectors_of(fuzz::one_of(Doubles{-inf, nan, -1.0, 0.0, 1e-300, 0.05, 0.2, 1.0, 1.0,
                                              100.0, 100.0, 1e300}),
                         6, 6),
        [](const Doubles& v) {
            return std::tuple{v.at(0), v.at(1), v.at(2), v.at(3), v.at(4), v.at(5)};
        });
    const auto from = [](const std::tuple<double, double, double, double, double, double>& t) {
        const auto [s, k, r, q, v, time] = t;
        return OptionSpec{}
            .with_spot(s)
            .with_strike(k)
            .with_rate(r)
            .with_dividend(q)
            .with_volatility(v)
            .with_expiry(time);
    };
    const auto plain = fuzz::mapped(fuzz::integers(1, 400),
                                    [](std::int64_t v) { return static_cast<double>(v) / 4.0; });
    const auto level = fuzz::mapped(fuzz::integers(20, 400),
                                    [](std::int64_t v) { return static_cast<double>(v) / 2.0; });
    const auto types = fuzz::integers(0, 1);
    const auto counts = fuzz::one_of(std::vector<std::int64_t>{
        -1, 0, 1, 4, 50, 20'001, 100'001, 2'000'000'000});
    const auto paths = fuzz::one_of(std::vector<std::uint64_t>{
        0, 1, 4, 100, 2'000'000'000, std::numeric_limits<std::uint64_t>::max()});
    const auto steps = fuzz::one_of(std::vector<std::int64_t>{-1, 0, 1, 7, 100'001});
    const auto mc = [](const McResult& r) {
        return std::tuple{r.price, r.std_error, r.paths};
    };
    const auto greeks = [](const Greeks& g) {
        return Doubles{g.price, g.delta, g.gamma, g.vega, g.theta, g.rho};
    };

    return fuzz::Suite("fuzz: nimblecas.pricing", 150)
        .function("norm_pdf", [](double x) { return norm_pdf(x); }, plain)
        .function("norm_cdf", [](double x) { return norm_cdf(x); }, plain)
        .function("inverse_norm_cdf", [](double p) { return inverse_norm_cdf(p); }, any)
        .function("black_scholes_price",
                  [from](const auto& t) { return black_scholes_price(from(t)); }, specs)
        .function("black_scholes_greeks",
                  [from, greeks](const auto& t) {
                      return black_scholes_greeks(from(t)).transform(greeks);
                  },
                  specs)
        .function("implied_volatility",
                  [from](const auto& t, double p) { return implied_volatility(from(t), p); },
                  specs, fuzz::one_of(Doubles{nan, -1.0, 0.0, 1e-300, 0.4, 7.96, 50.0, 1e300}))
        .function("black_scholes_extended_greeks",
                  [from](const auto& t) {
                      return black_scholes_extended_greeks(from(t)).transform(
                          [](const ExtendedGreeks& g) {
                              return Doubles{g.vanna,      g.charm,      g.vomma,   g.veta,
                                             g.speed,      g.zomma,      g.color,   g.lambda,
                                             g.dual_delta, g.dual_gamma, g.epsilon, g.vera,
                                             g.ultima};
                          });
                  },
                  specs)
        .function("option_pnl_at_expiry",
                  [](double a, double b) {
                      return option_pnl_at_expiry(OptionSpec{}, a, b);
                  },
                  plain, plain)
        .function("option_mark_to_market_pnl",
                  [from](const auto& t, double p) {
                      return option_mark_to_market_pnl(from(t), p);
                  },
                  specs, any)
        .function("black76_price",
                  [](double f, double k, double r, double v, double t) {
                      return black76_price(true, f, k, r, v, t);
                  },
                  any, any, any, any, any)
        .function("digital_cash_or_nothing",
                  [from](const auto& t, double c) { return digital_cash_or_nothing(from(t), c); },
                  specs, any)
        .function("digital_asset_or_nothing",
                  [from](const auto& t) { return digital_asset_or_nothing(from(t)); }, specs)
        .function("barrier_option_mc",
                  [from, mc](const auto& t, double b, std::uint64_t p, std::int64_t n) {
                      return barrier_option_mc(from(t), b, true, p, static_cast<int>(n), 7)
                          .transform(mc);
                  },
                  specs, any, paths, steps)
        .function("trinomial_price",
                  [from](const auto& t, std::int64_t n, const Doubles& when) {
                      return trinomial_price(from(t), static_cast<int>(n), Exercise::bermudan,
                                             when);
                  },
                  specs, counts, fuzz::vectors_of(any, 0, 2))
        .function("monte_carlo_european",
                  [from, mc](const auto& t, std::uint64_t p) {
                      return monte_carlo_european(from(t), p, 7).transform(mc);
                  },
                  specs, paths)
        .function("monte_carlo_european_parallel",
                  [from, mc](const auto& t, std::uint64_t p) {
                      return monte_carlo_european_parallel(from(t), p, 7).transform(mc);
                  },
                  specs, paths)
        .function("monte_carlo_asian",
                  [from, mc](const auto& t, std::uint64_t p, std::int64_t n) {
                      return monte_carlo_asian(from(t), p, static_cast<int>(n), 7).transform(mc);
                  },
                  specs, paths, steps)
        .function("geometric_asian_price",
                  [from](const auto& t, std::int64_t n) {
                      return geometric_asian_price(from(t), static_cast<int>(n));
                  },
                  specs, counts)
        .function("longstaff_schwartz_american",
                  [from, mc](const auto& t, std::uint64_t p, std::int64_t n) {
                      return longstaff_schwartz_american(from(t), p, static_cast<int>(n), 7)
                          .transform(mc);
                  },
                  specs, paths, steps)
        .function("terminal_density_svg",
                  [from](const auto& t, double a, double b, std::int64_t n) {
                      return terminal_density_svg(from(t), a, b, static_cast<int>(n),
                                                  PlotOptions{});
                  },
                  specs, any, any, counts)
        .function("payoff_diagram_svg",
                  [from](const auto& t, double a, double b, std::int64_t n) {
                      return payoff_diagram_svg(from(t), a, b, static_cast<int>(n),
                                                PlotOptions{});
                  },
                  specs, any, any, counts)
        .function("portfolio_pnl_svg",
                  [from](const auto& t, double a, double b, std::int64_t n) {
                      Portfolio book = Portfolio::create();
                      std::ignore = book.add(from(t), 1.0);  // the builder adds to itself
                      return portfolio_pnl_svg(book, a, b, static_cast<int>(n), PlotOptions{});
                  },
                  specs, any, any, counts)
        .function("price_vs_spot_svg",
                  [from](const auto& t, double a, double b, std::int64_t n) {
                      return price_vs_spot_svg(from(t), a, b, static_cast<int>(n),
                                               PlotOptions{});
                  },
                  specs, any, any, counts)
        .function("OptionSpec::with_spot",
                  [](double a) { return OptionSpec{}.with_spot(a).spot; }, plain)
        .function("OptionSpec::with_strike",
                  [](double a) { return OptionSpec{}.with_strike(a).strike; }, plain)
        .function("OptionSpec::with_rate",
                  [](double a) { return OptionSpec{}.with_rate(a).rate; }, plain)
        .function("OptionSpec::with_dividend",
                  [](double a) { return OptionSpec{}.with_dividend(a).dividend_yield; }, plain)
        .function("OptionSpec::with_volatility",
                  [](double a) { return OptionSpec{}.with_volatility(a).volatility; }, plain)
        .function("OptionSpec::with_expiry",
                  [](double a) { return OptionSpec{}.with_expiry(a).time_to_expiry; }, plain)
        .function("OptionSpec::with_type",
                  [](std::int64_t a) {
                      return OptionSpec{}
                                 .with_type(a == 0 ? OptionType::call : OptionType::put)
                                 .type == OptionType::put;
                  },
                  types)
        .function("OptionSpec::payoff", [](double a) { return OptionSpec{}.payoff(a); }, plain)
        .function("McResult::confidence_half_width",
                  [](double a) { return McResult{1.0, a, 4}.confidence_half_width(); }, plain)
        .function("Portfolio::create",
                  [](double) { return Portfolio::create().legs().size(); }, plain)
        .function("Portfolio::add",
                  [](double a) {
                      Portfolio p = Portfolio::create();
                      return p.add(OptionSpec{}, a).legs().size();
                  },
                  plain)
        .function("Portfolio::with",
                  [](double a) {
                      Portfolio p = Portfolio::create();
                      return p.with(Position{OptionSpec{}, a}).legs().size();
                  },
                  plain)
        .function("Portfolio::legs",
                  [](double a) {
                      Portfolio p = Portfolio::create();
                      return p.add(OptionSpec{}, a).legs().front().quantity;
                  },
                  plain)
        .function("Portfolio::value",
                  [from](const auto& t, double a) {
                      Portfolio p = Portfolio::create();
                      return p.add(from(t), a).value();
                  },
                  specs, any)
        .function("Portfolio::greeks",
                  [from, greeks](const auto& t, double a) {
                      Portfolio p = Portfolio::create();
                      return p.add(from(t), a).greeks().transform(greeks);
                  },
                  specs, any)
        .function("Portfolio::payoff_at",
                  [](double a) {
                      Portfolio p = Portfolio::create();
                      return p.add(OptionSpec{}, 2.0).payoff_at(a);
                  },
                  plain)
        .law("closed_forms", closed_forms, level, level, plain, plain, plain, plain, types)
        .law("sensitivities", sensitivities, level, level, plain, plain, plain, plain, types)
        .law("inverted", inverted, level, level, plain, plain, plain, types)
        .law("lattice", lattice, level, level, plain, plain, plain, plain, types)
        .law("simulation", simulation, level, level, plain, plain, plain, types,
             fuzz::integers(0, 1000))
        .law("books", books, level, level, plain, plain, level)
        .law("normal", normal,
             fuzz::mapped(fuzz::integers(1, 1000),
                          [](std::int64_t v) { return static_cast<double>(v); }))
        .run();
}
