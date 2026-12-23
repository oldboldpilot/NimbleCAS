// Fuzz tests for nimblecas.marketdata.
// @author Olumuyiwa Oluwasanmi
//
// Payloads are written from known numbers and read back, times against std::chrono, and
// every parser is fed damaged text.

import std;
import nimblecas.core;
import nimblecas.marketdata;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::marketdata;

namespace {

using Words = std::vector<std::string>;

[[nodiscard]] auto digest(const Quote& q) -> std::string {
    return std::format("{} {} {} {} {} {} {}", q.symbol, q.last, q.bid, q.ask, q.high, q.volume,
                       q.timestamp);
}

[[nodiscard]] auto digest(const BarSeries& s) -> std::string {
    std::string out = s.symbol;
    for (const Bar& b : s.bars) {
        out += std::format(" {}:{},{},{},{},{}", b.timestamp, b.open, b.high, b.low, b.close,
                           b.volume);
    }
    return out;
}

[[nodiscard]] auto digest(const OptionChain& c) -> std::string {
    std::string out = std::format("{} {} {}", c.underlying, c.underlying_price, c.expiration);
    const auto add = [&out](const std::vector<OptionQuote>& side) {
        for (const OptionQuote& q : side) {
            out += std::format(" {},{},{}", q.strike, q.bid, q.ask);
        }
    };
    add(c.calls);
    add(c.puts);
    return out;
}

template <typename T>
[[nodiscard]] auto shown(const Result<T>& r) -> Result<std::string> {
    return r.transform([](const T& x) { return digest(x); });
}

// A payload for one provider and one shape, glued from pieces that are sometimes wrong.
[[nodiscard]] auto payload(const Words& v, std::int64_t shape) -> std::string {
    std::size_t k = 0;
    const auto next = [&]() -> std::string { return v.empty() ? "1" : v.at(k++ % v.size()); };
    switch (shape) {
        case 0:
            return std::format(R"j({{"chart":{{"result":[{{"meta":{{"symbol":"A","regularMarketPrice":{},"previousClose":{},"regularMarketTime":{}}}}}]}}}})j",
                               next(), next(), next());
        case 1:
            return std::format(R"j({{"chart":{{"result":[{{"meta":{{"symbol":"A"}},"timestamp":[{},{}],"indicators":{{"quote":[{{"open":[{},{}],"high":[{},{}],"low":[{},{}],"close":[{},{}],"volume":[{},{}]}}]}}}}]}}}})j",
                               next(), next(), next(), next(), next(), next(), next(), next(),
                               next(), next(), next(), next());
        case 2:
            return std::format(R"j({{"optionChain":{{"result":[{{"underlyingSymbol":"A","quote":{{"regularMarketPrice":{}}},"options":[{{"expirationDate":{},"calls":[{{"strike":{},"bid":{}}}],"puts":[{{"strike":{},"ask":{}}}]}}]}}]}}}})j",
                               next(), next(), next(), next(), next(), next());
        case 3:
            return std::format(R"j({{"Global Quote":{{"01. symbol":"A","05. price":{},"07. latest trading day":"2024-07-{}"}}}})j",
                               next(), next());
        case 4:
            return std::format(R"j({{"Time Series (Daily)":{{"2024-07-{}":{{"1. open":{},"2. high":{},"3. low":{},"4. close":{}}}}}}})j",
                               next(), next(), next(), next(), next());
        case 5:
            return std::format(R"j({{"symbol":"A","quote":{{"bp":{},"ap":{},"t":{}}}}})j", next(),
                               next(), next());
        default:
            return std::format(R"j({{"symbol":"A","bars":[{{"t":"2024-07-17T00:00:00Z","o":{},"h":{},"l":{},"c":{},"v":{}}}]}})j",
                               next(), next(), next(), next(), next());
    }
}

[[nodiscard]] auto finite(const Result<Quote>& q) -> bool {
    return !q || (std::isfinite(q->last) && std::isfinite(q->bid) && std::isfinite(q->ask) &&
                  std::isfinite(q->mid()) && std::isfinite(q->open) && std::isfinite(q->volume));
}

[[nodiscard]] auto finite(const Result<BarSeries>& s) -> bool {
    return !s || std::ranges::all_of(s->bars, [](const Bar& b) {
        return std::isfinite(b.open) && std::isfinite(b.high) && std::isfinite(b.low) &&
               std::isfinite(b.close) && std::isfinite(b.volume);
    });
}

auto damaged(const Words& v, std::int64_t shape, std::int64_t cut, std::int64_t provider)
    -> fuzz::Verdict {
    std::string text = payload(v, shape);
    if (cut >= 0) {
        text.resize(text.size() * static_cast<std::size_t>(cut) / 100);
    }
    const auto from = provider == 0   ? DataProvider::yahoo
                      : provider == 1 ? DataProvider::alpha_vantage
                                      : DataProvider::alpaca;
    const auto q = parse_quote(from, text);
    const auto b = parse_bars(from, text);
    return finite(q) && finite(b) ? fuzz::pass() : fuzz::Verdict{"a number that is not one"};
}

auto read_back(std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) -> fuzz::Verdict {
    const auto n = [](std::int64_t x) { return static_cast<double>(x) / 16.0; };
    const std::string bars = std::format(
        R"j({{"symbol":"Z","bars":[{{"t":"2024-07-17T00:00:00Z","o":{},"h":{},"l":{},"c":{},"v":7}},{{"t":"2024-07-18T00:00:00Z","o":1,"h":1,"l":1,"c":{}}}]}})j",
        n(a), n(b), n(c), n(d), n(a));
    const auto s = Feed::from(DataProvider::alpaca).as_asset_class(AssetClass::fx).bars(bars);
    if (!s || s->size() != 2 || s->symbol != "Z" || s->asset_class != AssetClass::fx) {
        return "not read";
    }
    const Bar& first = s->bars.front();
    if (first.open != n(a) || first.high != n(b) || first.low != n(c) || first.close != n(d) ||
        first.volume != 7.0 || s->bars.back().timestamp - first.timestamp != 86400) {
        return "another number";
    }
    const std::vector<double> r = s->close_returns();
    if (r.size() != 1 ||
        (d == 0 ? !std::isnan(r.front()) : r.front() != n(a) / n(d) - 1.0)) {
        return "close_returns";
    }
    const auto quote = parse_quote(
        DataProvider::alpaca,
        std::format(R"j({{"symbol":"Z","quote":{{"bp":{},"ap":{}}}}})j", n(a), n(b)));
    return quote && quote->mid() == (a > 0 && b > 0 ? (n(a) + n(b)) / 2.0 : quote->last) &&
                   quote->spread() == (a > 0 && b > 0 ? n(b) - n(a) : 0.0)
               ? fuzz::pass()
               : fuzz::Verdict{"mid or spread"};
}

auto instants(std::int64_t days, std::int64_t second, std::int64_t zone) -> fuzz::Verdict {
    const std::chrono::sys_days at{std::chrono::days{days}};
    const std::chrono::year_month_day date{at};
    const int y = static_cast<int>(date.year());
    const auto m = static_cast<unsigned>(date.month());
    const auto d = static_cast<unsigned>(date.day());
    if (days_from_civil(y, m, d) != days) {
        return "days_from_civil";
    }
    const std::int64_t offset = zone * 1800;
    const std::string text = std::format(
        "{:04}-{:02}-{:02}T{:02}:{:02}:{:02}.25{}{:02}:{:02}", y, m, d, second / 3600,
        second / 60 % 60, second % 60, offset < 0 ? '-' : '+', std::abs(offset) / 3600,
        std::abs(offset) / 60 % 60);
    const auto got = epoch_seconds_from_iso(text);
    return got && *got == days * 86400 + second - offset
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} read as {}", text, got.value_or(-1))};
}

}  // namespace

auto main() -> int {
    const auto words = fuzz::vectors_of(
        fuzz::one_of(Words{"1", "2.5", "0", "-1", "null", "\"3\"", "\"nan\"", "\"inf\"", "1e999",
                           "\"x\"", "1e300", "true", "[]", "{}", "18", "\"17\"", "31"}),
        1, 12);
    const auto shapes = fuzz::integers(0, 6);
    const auto times = fuzz::one_of(Words{
        "2024-07-18", "2024-02-29", "2023-02-29", "2024-13-01", "2024-07-18T20:00:00Z",
        "2024-07-18T20:00:00+05:30", "2024-07-18T20:00:00.5Z", "2024-07-18T-1:00:00Z",
        "2024-07-18T20:00:00junk", "2024-07-18junk", "9999-12-31T23:59:60Z", "0000-01-01",
        "-001-01-01", "", "2024", "2024-07-18T20:00", "2024-07-18T20:00:00."});
    const auto providers = fuzz::integers(0, 2);
    const auto parse = [](auto f) {
        return [f](const Words& v, std::int64_t shape) { return shown(f(payload(v, shape))); };
    };
    const auto own = [](auto f, std::int64_t shape) {
        return [f, shape](const Words& v) { return shown(f(payload(v, shape))); };
    };

    return fuzz::Suite("fuzz: nimblecas.marketdata", 500)
        .function("days_from_civil",
                  [](std::int64_t y, std::int64_t m, std::int64_t d) {
                      return days_from_civil(y, static_cast<unsigned>(m),
                                             static_cast<unsigned>(d));
                  },
                  fuzz::integers(-100'000, 100'000), fuzz::integers(1, 12),
                  fuzz::integers(1, 28))
        .function("epoch_seconds_from_iso",
                  [](const std::string& s) { return epoch_seconds_from_iso(s); }, times)
        .function("yahoo::parse_quote",
                  own([](const std::string& s) { return yahoo::parse_quote(s); }, 0), words)
        .function("yahoo::parse_chart",
                  own([](const std::string& s) { return yahoo::parse_chart(s); }, 1), words)
        .function("yahoo::parse_option_chain",
                  own([](const std::string& s) { return yahoo::parse_option_chain(s); }, 2), words)
        .function("alpha_vantage::parse_global_quote",
                  own([](const std::string& s) { return alpha_vantage::parse_global_quote(s); },
                      3),
                  words)
        .function("alpha_vantage::parse_time_series_daily",
                  own([](const std::string& s) {
                          return alpha_vantage::parse_time_series_daily(s);
                      },
                      4),
                  words)
        .function("alpaca::parse_latest_quote",
                  own([](const std::string& s) { return alpaca::parse_latest_quote(s); }, 5),
                  words)
        .function("alpaca::parse_bars",
                  own([](const std::string& s) { return alpaca::parse_bars(s); }, 6), words)
        .function("parse_quote",
                  parse([](const std::string& s) { return parse_quote(DataProvider::yahoo, s); }),
                  words, shapes)
        .function("parse_bars",
                  parse([](const std::string& s) { return parse_bars(DataProvider::yahoo, s); }),
                  words, shapes)
        .function("Quote::mid",
                  [](std::int64_t a) { return Quote{}.with_last(static_cast<double>(a)).mid(); },
                  providers)
        .function("Quote::spread", [](std::int64_t) { return Quote{}.spread(); }, providers)
        .function("Quote::with_symbol",
                  [](const std::string& s) { return Quote{}.with_symbol(s).symbol; }, times)
        .function("Quote::with_last",
                  [](std::int64_t a) { return Quote{}.with_last(static_cast<double>(a)).last; },
                  providers)
        .function("Quote::with_asset_class",
                  [](std::int64_t a) {
                      return static_cast<int>(
                          Quote{}.with_asset_class(static_cast<AssetClass>(a)).asset_class);
                  },
                  providers)
        .function("BarSeries::size", [](std::int64_t) { return BarSeries{}.size(); }, providers)
        .function("BarSeries::empty", [](std::int64_t) { return BarSeries{}.empty(); }, providers)
        .function("BarSeries::close_returns",
                  [](std::int64_t n) {
                      BarSeries s;
                      for (std::int64_t i = 0; i < n; ++i) {
                          Bar b;
                          b.close = static_cast<double>(i + 1);
                          s.bars.push_back(b);
                      }
                      return s.close_returns();
                  },
                  providers)
        .function("Feed::from",
                  [](std::int64_t p) {
                      return static_cast<int>(
                          Feed::from(static_cast<DataProvider>(p)).provider());
                  },
                  providers)
        .function("Feed::as_asset_class",
                  [](std::int64_t a) {
                      return static_cast<int>(Feed::from(DataProvider::yahoo)
                                                  .as_asset_class(static_cast<AssetClass>(a))
                                                  .asset_class());
                  },
                  providers)
        .function("Feed::provider",
                  [](std::int64_t p) {
                      return static_cast<int>(
                          Feed::from(static_cast<DataProvider>(p)).provider());
                  },
                  providers)
        .function("Feed::asset_class",
                  [](std::int64_t) {
                      return static_cast<int>(Feed::from(DataProvider::yahoo).asset_class());
                  },
                  providers)
        .function("Feed::quote",
                  [](const Words& v, std::int64_t shape) {
                      return shown(Feed::from(DataProvider::yahoo).quote(payload(v, shape)));
                  },
                  words, shapes)
        .function("Feed::bars",
                  [](const Words& v) {
                      return shown(Feed::from(DataProvider::alpaca).bars(payload(v, 6)));
                  },
                  words)
        .function("Feed::option_chain",
                  [](const Words& v, std::int64_t p) {
                      return shown(Feed::from(static_cast<DataProvider>(p))
                                       .option_chain(payload(v, 2)));
                  },
                  words, providers)
        .law("damaged", damaged, words, shapes, fuzz::integers(-20, 100), providers)
        .law("read_back", read_back, fuzz::integers(0, 100000), fuzz::integers(0, 100000),
             fuzz::integers(0, 100000), fuzz::integers(0, 100000))
        .law("instants", instants, fuzz::integers(-700'000, 2'900'000),
             fuzz::integers(0, 86399), fuzz::integers(-28, 28))
        .run();
}
