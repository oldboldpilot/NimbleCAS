// The implementation of nimblecas.marketdata.
// @author Olumuyiwa Oluwasanmi

module nimblecas.marketdata;

import std;
import nimblecas.core;
import nimblecas.railway;
import fastjson;

namespace nimblecas::marketdata {
namespace {

using fastjson::json_value;
using JsonRef = std::reference_wrapper<const json_value>;

// --- Safe, exception-free navigation over a fastjson tree --------------------
// fastjson's operator[] on a missing key/out-of-range index is not a railway op, so we
// never call it blind: these helpers check shape first and return a reference or an error.

// Descend into an object member by key.
[[nodiscard]] auto child(const json_value& v, std::string_view key) -> Result<JsonRef> {
    if (!v.is_object()) { return make_error<JsonRef>(MathError::domain_error); }
    const std::string k{key};
    if (!v.contains(k)) { return make_error<JsonRef>(MathError::domain_error); }
    return std::cref(v[k]);
}

// Descend into an array element by index.
[[nodiscard]] auto elem(const json_value& v, std::size_t i) -> Result<JsonRef> {
    if (!v.is_array() || i >= v.size()) { return make_error<JsonRef>(MathError::domain_error); }
    return std::cref(v[i]);
}

// Scalar extractors — each fails (domain_error) on the wrong JSON type rather than
// coercing, so a string where a number was expected is caught, not silently zeroed.
[[nodiscard]] auto finite(double v) -> Result<double> {
    if (!std::isfinite(v)) { return make_error<double>(MathError::domain_error); }
    return v;
}

[[nodiscard]] auto as_num(const json_value& v) -> Result<double> {
    if (!v.is_number()) { return make_error<double>(MathError::domain_error); }
    return finite(v.as_float64());
}
[[nodiscard]] auto as_str(const json_value& v) -> Result<std::string> {
    if (!v.is_string()) { return make_error<std::string>(MathError::domain_error); }
    return std::string{v.as_string()};
}
// Epoch seconds. The library's own integer conversion throws on a number out of range.
[[nodiscard]] auto as_i64(const json_value& v) -> Result<std::int64_t> {
    if (!v.is_number()) { return make_error<std::int64_t>(MathError::domain_error); }
    const double d = v.as_float64();
    if (!(d > -9.2e18 && d < 9.2e18)) { return make_error<std::int64_t>(MathError::domain_error); }
    return static_cast<std::int64_t>(d);
}

// Parse a decimal string (Alpha Vantage quotes numbers as JSON strings) to double via
// std::from_chars — no locale, no throw. Trailing spaces tolerated; junk -> domain_error.
[[nodiscard]] auto num_from_str(std::string_view s) -> Result<double> {
    while (!s.empty() && (s.front() == ' ' || s.front() == '\t')) { s.remove_prefix(1); }
    while (!s.empty() && (s.back() == ' ' || s.back() == '\t' || s.back() == '%')) { s.remove_suffix(1); }
    double out{};
    const auto [ec, used] = parse_number(s, out);
    if (ec != std::errc{} || used != s.size()) { return make_error<double>(MathError::domain_error); }
    return finite(out);
}

// A JSON field that may be a number OR a numeric string (providers are inconsistent).
[[nodiscard]] auto as_num_flex(const json_value& v) -> Result<double> {
    if (v.is_number()) { return finite(v.as_float64()); }
    if (v.is_string()) { return num_from_str(v.as_string()); }
    return make_error<double>(MathError::domain_error);
}

// Optional object member -> double, defaulting when absent but FAILING when present-but-
// wrong-typed (so a corrupt field is still caught; only true absence uses the default).
[[nodiscard]] auto opt_num(const json_value& obj, std::string_view key, double dflt) -> Result<double> {
    auto c = child(obj, key);
    if (!c) { return dflt;
    }
    if (c->get().is_null()) { return dflt; }
    return as_num_flex(*c);
}

}  // namespace

auto days_from_civil(std::int64_t y, unsigned m, unsigned d) noexcept -> std::int64_t {
    // Hinnant's algorithm: days since 1970-01-01, exact over the proleptic Gregorian
    // calendar. y is the actual year (offset so March is month 0 of the year's "era").
    y -= (m <= 2);
    const std::int64_t era = (y >= 0 ? y : y - 399) / 400;
    const auto yoe = (y - era * 400);            // [0, 399]
    const auto doy = static_cast<std::int64_t>((153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1);  // [0,365]
    const std::int64_t doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;       // [0, 146096]
    return era * 146097 + doe - 719468;
}

auto epoch_seconds_from_iso(std::string_view s) -> Result<std::int64_t> {
    const auto bad = [] { return make_error<std::int64_t>(MathError::domain_error); };
    // Digits only: a sign is a number to a parser but not a field of a date.
    const auto field = [&s](std::size_t from, std::size_t count) -> std::optional<std::int64_t> {
        if (from + count > s.size()) { return std::nullopt; }
        std::int64_t out = 0;
        for (const char c : s.substr(from, count)) {
            if (c < '0' || c > '9') { return std::nullopt; }
            out = out * 10 + (c - '0');
        }
        return out;
    };
    const auto is = [&s](std::size_t at, char c) { return at < s.size() && s.substr(at, 1).front() == c; };

    const auto y = field(0, 4);
    const auto mo = field(5, 2);
    const auto da = field(8, 2);
    if (!y || !mo || !da || !is(4, '-') || !is(7, '-') || *mo < 1 || *mo > 12) { return bad(); }
    const std::chrono::year_month_day date{std::chrono::year{static_cast<int>(*y)},
                                           std::chrono::month{static_cast<unsigned>(*mo)},
                                           std::chrono::day{static_cast<unsigned>(*da)}};
    if (!date.ok()) { return bad(); }  // there is no 30 February
    std::int64_t secs = days_from_civil(*y, static_cast<unsigned>(*mo), static_cast<unsigned>(*da)) * 86400;
    if (s.size() == 10) { return secs; }

    const auto hh = field(11, 2);
    const auto mm = field(14, 2);
    const auto ss = field(17, 2);
    if (!(is(10, 'T') || is(10, ' ')) || !hh || !mm || !ss || !is(13, ':') || !is(16, ':') ||
        *hh > 23 || *mm > 59 || *ss > 60) {
        return bad();
    }
    secs += *hh * 3600 + *mm * 60 + *ss;
    std::size_t at = 19;
    if (is(at, '.')) {  // a fraction of a second, which whole seconds drop
        ++at;
        if (!field(at, 1)) { return bad(); }
        while (field(at, 1)) { ++at; }
    }
    if (at == s.size() || (is(at, 'Z') && at + 1 == s.size())) { return secs; }
    // A zone offset is how far the written time is ahead of UTC.
    const auto oh = field(at + 1, 2);
    const auto om = field(at + 4, 2);
    if (!(is(at, '+') || is(at, '-')) || !oh || !om || !is(at + 3, ':') || at + 6 != s.size() ||
        *oh > 23 || *om > 59) {
        return bad();
    }
    const std::int64_t offset = *oh * 3600 + *om * 60;
    return is(at, '+') ? secs - offset : secs + offset;
}

auto BarSeries::close_returns() const -> std::vector<double> {
    std::vector<double> r;
    if (bars.size() < 2) { return r; }
    r.reserve(bars.size() - 1);
    for (std::size_t i = 1; i < bars.size(); ++i) {
        const double prev = bars[i - 1].close;
        // There is no return from a price of zero, and zero would say the price did not move.
        r.push_back(prev != 0.0 ? bars[i].close / prev - 1.0
                                : std::numeric_limits<double>::quiet_NaN());
    }
    return r;
}

// --- Yahoo Finance ----------------------------------------------------------

auto yahoo::parse_quote(std::string_view json) -> Result<Quote> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<Quote>(MathError::syntax_error); }
    // chart.result[0].meta
    return child(*doc, "chart").and_then([&](const auto& chart) { return child(chart, "result"); }).and_then([&](const auto& result) { return elem(result, 0); }).and_then([&](const auto& r0) { return child(r0, "meta"); }).and_then([&](const auto& meta) -> Result<Quote> {
        const json_value& m = meta;

        auto sym = child(m, "symbol").and_then([](const json_value& v) { return as_str(v); });
        auto px = child(m, "regularMarketPrice").and_then([](const json_value& v) { return as_num(v); });
        if (!sym || !px) { return make_error<Quote>(MathError::domain_error); }
        Quote q{};
        q.symbol = *sym;
        q.last = *px;
        q.previous_close = opt_num(m, "previousClose", opt_num(m, "chartPreviousClose", 0.0).value_or(0.0)).value_or(0.0);
        q.high = opt_num(m, "regularMarketDayHigh", 0.0).value_or(0.0);
        q.low = opt_num(m, "regularMarketDayLow", 0.0).value_or(0.0);
        q.volume = opt_num(m, "regularMarketVolume", 0.0).value_or(0.0);
        if (auto c = child(m, "currency"); c && c->get().is_string()) { q.currency = std::string{c->get().as_string()}; }
        const auto branch = [&]() -> Result<void> {
            if (auto t = child(m, "regularMarketTime"); t && t->get().is_number()) {
                return as_i64(*t).transform(assign_to(q.timestamp));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<Quote> { return std::move(q); });
    });
}

auto yahoo::parse_chart(std::string_view json) -> Result<BarSeries> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<BarSeries>(MathError::syntax_error); }
    return child(*doc, "chart").and_then([&](const auto& chart) { return child(chart, "result"); }).and_then([&](const auto& result) { return elem(result, 0); }).and_then([&](const auto& r0) -> Result<BarSeries> {

        BarSeries out{};
        if (auto meta = child(r0, "meta"); meta) {
            if (auto s = child(*meta, "symbol"); s && s->get().is_string()) { out.symbol = std::string{s->get().as_string()}; }
        }
        auto ts = child(r0, "timestamp");
        auto quote = child(r0, "indicators").and_then([](const json_value& v) { return child(v, "quote"); })
                         .and_then([](const json_value& v) { return elem(v, 0); });
        if (!ts || !quote) { return make_error<BarSeries>(MathError::domain_error); }
        if (!ts->get().is_array()) { return make_error<BarSeries>(MathError::domain_error); }
        const json_value& q = *quote;
        auto opens = child(q, "open"), highs = child(q, "high"), lows = child(q, "low"),
             closes = child(q, "close"), vols = child(q, "volume");
        if (!opens || !highs || !lows || !closes) { return make_error<BarSeries>(MathError::domain_error); }
        const std::size_t n = ts->get().size();
        // Every present OHLC array must be parallel to timestamp[]; a mismatch is corrupt.
        for (const JsonRef arr : {*opens, *highs, *lows, *closes}) {
            if (!arr.get().is_array() || arr.get().size() != n) { return make_error<BarSeries>(MathError::domain_error); }
        }
        const bool have_vol = vols && vols->get().is_array() && vols->get().size() == n;
        out.bars.reserve(n);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
            const json_value& te = ts->get()[i];
            // Yahoo pads gaps with null OHLC at a valid timestamp; treat a null OR any
            // non-numeric open as a gap and skip it, so a wrong-typed open never becomes a
            // garbage bar (honesty — never coerce a non-number through as_float64).
            const json_value& oe = opens->get()[i];
            if (te.is_null() || !oe.is_number() || !highs->get()[i].is_number() ||
                !lows->get()[i].is_number() || !closes->get()[i].is_number()) {
                return {};  // a bar with a price missing is a gap, not a price of zero
            }
            Bar b{};
            return as_i64(te).and_then([&](const auto& at) -> Result<void> {
                b.timestamp = at;
                b.open = oe.as_float64();
                b.high = highs->get()[i].as_float64();
                b.low = lows->get()[i].as_float64();
                b.close = closes->get()[i].as_float64();
                if (!std::isfinite(b.open) || !std::isfinite(b.high) || !std::isfinite(b.low) ||
                    !std::isfinite(b.close)) {
                    return make_error<void>(MathError::domain_error);
                }
                b.volume = (have_vol && vols->get()[i].is_number()) ? vols->get()[i].as_float64() : 0.0;
                out.bars.push_back(b);
                return {};
            });
        }).and_then([&]() -> Result<BarSeries> { return std::move(out); });
    });
}

namespace {
// Shared decoder for one Yahoo option leg object.
[[nodiscard]] auto yahoo_option(const json_value& o, OptionRight right) -> Result<OptionQuote> {
    auto strike = child(o, "strike").and_then([](const json_value& v) { return as_num(v); });
    if (!strike) { return make_error<OptionQuote>(MathError::domain_error); }
    OptionQuote q{};
    q.right = right;
    q.strike = *strike;
    if (auto c = child(o, "contractSymbol"); c && c->get().is_string()) { q.contract_symbol = std::string{c->get().as_string()}; }
    q.last = opt_num(o, "lastPrice", 0.0).value_or(0.0);
    q.bid = opt_num(o, "bid", 0.0).value_or(0.0);
    q.ask = opt_num(o, "ask", 0.0).value_or(0.0);
    q.implied_volatility = opt_num(o, "impliedVolatility", 0.0).value_or(0.0);
    q.volume = opt_num(o, "volume", 0.0).value_or(0.0);
    q.open_interest = opt_num(o, "openInterest", 0.0).value_or(0.0);
    const auto branch = [&]() -> Result<void> {
        if (auto e = child(o, "expiration"); e && e->get().is_number()) {
            return as_i64(*e).transform(assign_to(q.expiration));
        }
        return {};
    };
    return branch().and_then([&]() -> Result<OptionQuote> { return std::move(q); });
}
}  // namespace

auto yahoo::parse_option_chain(std::string_view json) -> Result<OptionChain> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<OptionChain>(MathError::syntax_error); }
    return child(*doc, "optionChain")
                    .and_then([](const json_value& v) { return child(v, "result"); })
                    .and_then([](const json_value& v) { return elem(v, 0); }).and_then([&](const auto& res0) -> Result<OptionChain> {
        const json_value& r = res0;
        OptionChain chain{};
        if (auto u = child(r, "underlyingSymbol"); u && u->get().is_string()) { chain.underlying = std::string{u->get().as_string()}; }
        const auto choice = [&]() -> Result<void> {
            if (auto qp = child(r, "quote").and_then([](const json_value& v) { return child(v, "regularMarketPrice"); });
                qp && qp->get().is_number()) {
                return as_num(*qp).transform(assign_to(chain.underlying_price));
            }
            return {};
        };
        return choice().and_then([&]() -> Result<OptionChain> {
            return child(r, "options").and_then([](const json_value& v) { return elem(v, 0); }).and_then([&](const auto& opts0) -> Result<OptionChain> {
                const json_value& o0 = opts0;
                const auto branch = [&]() -> Result<void> {
                    if (auto e = child(o0, "expirationDate"); e && e->get().is_number()) {
                        return as_i64(*e).transform(assign_to(chain.expiration));
                    }
                    return {};
                };
                return branch().and_then([&]() -> Result<OptionChain> {
                    const auto decode_leg = [&](std::string_view key, OptionRight right, std::vector<OptionQuote>& into) -> Result<void> {
                        auto arr = child(o0, key);
                        if (!arr) { return {}; }  // a side may legitimately be absent
                        if (!arr->get().is_array()) { return make_error<void>(MathError::domain_error); }
                        into.reserve(arr->get().size());
                        return try_for_each(std::views::iota(0UZ, arr->get().size()), [&](std::size_t i) -> Result<void> {
                            return yahoo_option(arr->get()[i], right).transform([&](const auto& oq) { into.push_back(oq); });
                        });
                    };
                    return decode_leg("calls", OptionRight::call, chain.calls).and_then([&] { return decode_leg("puts", OptionRight::put, chain.puts); }).and_then([&]() -> Result<OptionChain> { return std::move(chain); });
                });
            });
        });
    });
}

// --- Alpha Vantage ----------------------------------------------------------

auto alpha_vantage::parse_global_quote(std::string_view json) -> Result<Quote> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<Quote>(MathError::syntax_error); }
    return child(*doc, "Global Quote").and_then([&](const auto& gq) -> Result<Quote> {
        const json_value& g = gq;
        // Alpha Vantage numbers every field as a STRING under numbered keys.
        auto sym = child(g, "01. symbol").and_then([](const json_value& v) { return as_str(v); });
        auto price = child(g, "05. price").and_then([](const json_value& v) { return as_num_flex(v); });
        if (!sym || !price) { return make_error<Quote>(MathError::domain_error); }
        Quote q{};
        q.symbol = *sym;
        q.last = *price;
        q.open = child(g, "02. open").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
        q.high = child(g, "03. high").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
        q.low = child(g, "04. low").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
        q.volume = child(g, "06. volume").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
        q.previous_close = child(g, "08. previous close").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
        if (auto d = child(g, "07. latest trading day"); d && d->get().is_string()) {
            if (auto ts = epoch_seconds_from_iso(d->get().as_string())) { q.timestamp = *ts; }
        }
        return std::move(q);
    });
}

auto alpha_vantage::parse_time_series_daily(std::string_view json) -> Result<BarSeries> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<BarSeries>(MathError::syntax_error); }
    return child(*doc, "Time Series (Daily)").and_then([&](const auto& series) -> Result<BarSeries> {
        const json_value& s = series;
        if (!s.is_object()) { return make_error<BarSeries>(MathError::domain_error); }
        BarSeries out{};
        if (auto meta = child(*doc, "Meta Data").and_then([](const json_value& v) { return child(v, "2. Symbol"); });
            meta && meta->get().is_string()) {
            out.symbol = std::string{meta->get().as_string()};
        }
        // The date-keyed object: iterate its members, one bar per date.
        const auto& obj = s.as_object();
        out.bars.reserve(obj.size());
        for (const auto& [date, fields] : obj) {
            auto ts = epoch_seconds_from_iso(date);
            auto o = child(fields, "1. open").and_then([](const json_value& v) { return as_num_flex(v); });
            auto h = child(fields, "2. high").and_then([](const json_value& v) { return as_num_flex(v); });
            auto l = child(fields, "3. low").and_then([](const json_value& v) { return as_num_flex(v); });
            auto c = child(fields, "4. close").and_then([](const json_value& v) { return as_num_flex(v); });
            if (!ts || !o || !h || !l || !c) { return make_error<BarSeries>(MathError::domain_error); }
            Bar b{};
            b.timestamp = *ts;
            b.open = *o; b.high = *h; b.low = *l; b.close = *c;
            b.volume = child(fields, "5. volume").and_then([](const json_value& v) { return as_num_flex(v); }).value_or(0.0);
            out.bars.push_back(b);
        }
        // Alpha Vantage emits newest-first; normalise to chronological (ascending time).
        std::ranges::sort(out.bars, {}, &Bar::timestamp);
        return std::move(out);
    });
}

// --- Alpaca -----------------------------------------------------------------

auto alpaca::parse_latest_quote(std::string_view json) -> Result<Quote> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<Quote>(MathError::syntax_error); }
    auto sym = child(*doc, "symbol").and_then([](const json_value& v) { return as_str(v); });
    auto quote = child(*doc, "quote");
    if (!sym || !quote) { return make_error<Quote>(MathError::domain_error); }
    const json_value& qv = *quote;
    auto bp = child(qv, "bp").and_then([](const json_value& v) { return as_num(v); });
    auto ap = child(qv, "ap").and_then([](const json_value& v) { return as_num(v); });
    if (!bp || !ap) { return make_error<Quote>(MathError::domain_error); }
    Quote q{};
    q.symbol = *sym;
    q.bid = *bp;
    q.ask = *ap;
    q.last = q.mid();  // Alpaca's latest-quote has no trade; last := two-sided mid.
    if (auto t = child(qv, "t"); t && t->get().is_string()) {
        if (auto ts = epoch_seconds_from_iso(t->get().as_string())) { q.timestamp = *ts; }
    }
    return q;
}

auto alpaca::parse_bars(std::string_view json) -> Result<BarSeries> {
    fastjson::parser p{json};
    auto doc = p.parse();
    if (!doc) { return make_error<BarSeries>(MathError::syntax_error); }
    BarSeries out{};
    if (auto s = child(*doc, "symbol"); s && s->get().is_string()) { out.symbol = std::string{s->get().as_string()}; }
    return child(*doc, "bars").and_then([&](const auto& bars) -> Result<BarSeries> {
        if (!bars.get().is_array()) { return make_error<BarSeries>(MathError::domain_error); }
        out.bars.reserve(bars.get().size());
        for (std::size_t i = 0; i < bars.get().size(); ++i) {
            const json_value& e = bars.get()[i];
            auto o = child(e, "o").and_then([](const json_value& v) { return as_num(v); });
            auto h = child(e, "h").and_then([](const json_value& v) { return as_num(v); });
            auto l = child(e, "l").and_then([](const json_value& v) { return as_num(v); });
            auto c = child(e, "c").and_then([](const json_value& v) { return as_num(v); });
            if (!o || !h || !l || !c) { return make_error<BarSeries>(MathError::domain_error); }
            Bar b{};
            b.open = *o; b.high = *h; b.low = *l; b.close = *c;
            b.volume = child(e, "v").and_then([](const json_value& v) { return as_num(v); }).value_or(0.0);
            if (auto t = child(e, "t"); t && t->get().is_string()) {
                if (auto ts = epoch_seconds_from_iso(t->get().as_string())) { b.timestamp = *ts; }
            }
            out.bars.push_back(b);
        }
        return std::move(out);
    });
}

// --- Provider dispatch ------------------------------------------------------

auto parse_quote(DataProvider provider, std::string_view json) -> Result<Quote> {
    switch (provider) {
        case DataProvider::yahoo:         return yahoo::parse_quote(json);
        case DataProvider::alpha_vantage: return alpha_vantage::parse_global_quote(json);
        case DataProvider::alpaca:        return alpaca::parse_latest_quote(json);
    }
    return make_error<Quote>(MathError::not_implemented);
}

auto parse_bars(DataProvider provider, std::string_view json) -> Result<BarSeries> {
    switch (provider) {
        case DataProvider::yahoo:         return yahoo::parse_chart(json);
        case DataProvider::alpha_vantage: return alpha_vantage::parse_time_series_daily(json);
        case DataProvider::alpaca:        return alpaca::parse_bars(json);
    }
    return make_error<BarSeries>(MathError::not_implemented);
}

// --- Fluent Feed façade -----------------------------------------------------

auto Feed::quote(std::string_view json) const -> Result<Quote> {
    return parse_quote(provider_, json).transform([this](Quote q) {
        q.asset_class = default_class_;
        return q;
    });
}

auto Feed::bars(std::string_view json) const -> Result<BarSeries> {
    return parse_bars(provider_, json).transform([this](BarSeries s) {
        s.asset_class = default_class_;
        return s;
    });
}

auto Feed::option_chain(std::string_view json) const -> Result<OptionChain> {
    if (provider_ != DataProvider::yahoo) { return make_error<OptionChain>(MathError::not_implemented); }
    return yahoo::parse_option_chain(json);
}

}  // namespace nimblecas::marketdata
