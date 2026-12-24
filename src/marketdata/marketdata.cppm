// NimbleCAS market-data feed — provider-agnostic quote ingestion.
// @author Olumuyiwa Oluwasanmi
//
// SCOPE. A single NORMALISED market-data model (`Quote`, `Bar`/`BarSeries`,
// `OptionQuote`/`OptionChain`, `RateQuote`) plus a thin ADAPTER per external provider
// (Yahoo Finance, Alpha Vantage, Alpaca) that maps that provider's JSON response into
// the normalised shape. Everything downstream — pricing, the option/futures strategy
// modules, portfolio analytics — consumes the normalised model and never sees a
// provider's wire format. Adding a provider is one enum value + one adapter function;
// no downstream code changes. JSON is parsed by the vendored `fastjson`
// (fastestjsoninthewest, Code Policy Rule 37); this module never hand-rolls a parser.
//
// HONESTY (config/cpp_details.txt Rule 32, AGENTS.md). This is a pure DATA-INGESTION
// boundary — it performs NO pricing math and invents NO values. It faithfully copies
// provider fields into the typed model; a MISSING or WRONG-TYPED field is an honest
// `MathError`, never a silent zero dressed up as a real quote. The failure map is:
//   * malformed JSON that `fastjson` rejects           -> MathError::syntax_error
//   * a required field absent, or present but the wrong JSON type, or a numeric string
//     that does not parse                               -> MathError::domain_error
//   * a provider/response shape no adapter handles      -> MathError::not_implemented
// Numeric quotes are IEEE `double` (provider values are already decimal). Timestamps
// are epoch SECONDS; providers that quote calendar/RFC-3339 strings are converted via
// the exact proleptic-Gregorian day count below, and a field we cannot interpret as a
// time is left 0 (== unknown), never guessed. All failure rides the railway; nothing
// throws — provider JSON is untrusted input and is treated as such.

export module nimblecas.marketdata;

import std;
import nimblecas.core;
import fastjson;

export namespace nimblecas::marketdata {

// The asset class a normalised quote describes. Drives which downstream valuation /
// strategy engine consumes it (equity/index/option -> pricing; fx -> currency/fxstrat;
// future -> futures; bond/money_market -> finance/bondstrat/mmstrat).
enum class AssetClass : std::uint8_t {
    equity, index, fx, future, option, bond, money_market, crypto, commodity, unknown
};

// The external data source a payload came from. Extensible: a new provider is a new
// enumerator plus a matching adapter in its namespace below.
enum class DataProvider : std::uint8_t { yahoo, alpha_vantage, alpaca };

// Option side, mirroring nimblecas::pricing::OptionType but kept local so the data
// layer does not depend on the pricing module (pricing depends the other way is fine).
enum class OptionRight : std::uint8_t { call, put };

// ---------------------------------------------------------------------------
// Normalised model — the single shape every provider maps into.
// ---------------------------------------------------------------------------

// A point-in-time quote for one instrument. `last` is the field pricing treats as the
// spot. Any field a provider does not supply stays at its zero default and the adapter
// only fails when a REQUIRED field (symbol + a usable price) is missing.
struct Quote {
    std::string symbol;
    AssetClass asset_class{AssetClass::equity};
    double last{0.0};            // last / regular-market price (the pricing spot)
    double bid{0.0};
    double ask{0.0};
    double open{0.0};
    double high{0.0};
    double low{0.0};
    double previous_close{0.0};
    double volume{0.0};
    std::string currency;
    std::int64_t timestamp{0};   // epoch seconds; 0 == unknown

    // Mid price when a two-sided market is present, else the last trade. Never invents
    // a side: if only one of bid/ask is positive it falls back to `last`.
    [[nodiscard]] auto mid() const noexcept -> double {
        return (bid > 0.0 && ask > 0.0) ? 0.5 * bid + 0.5 * ask : last;
    }
    // Bid/ask spread when two-sided, else 0.
    [[nodiscard]] auto spread() const noexcept -> double {
        return (bid > 0.0 && ask > 0.0) ? (ask - bid) : 0.0;
    }
    [[nodiscard]] auto with_symbol(std::string s) const -> Quote { auto c = *this; c.symbol = std::move(s); return c; }
    [[nodiscard]] auto with_last(double v) const -> Quote { auto c = *this; c.last = v; return c; }
    [[nodiscard]] auto with_asset_class(AssetClass a) const -> Quote { auto c = *this; c.asset_class = a; return c; }
};

// One OHLCV bar. `timestamp` is the bar's open time in epoch seconds.
struct Bar {
    std::int64_t timestamp{0};
    double open{0.0};
    double high{0.0};
    double low{0.0};
    double close{0.0};
    double volume{0.0};
};

// A time-ordered series of bars for one instrument (a chart / candles response).
struct BarSeries {
    std::string symbol;
    AssetClass asset_class{AssetClass::equity};
    std::vector<Bar> bars;

    [[nodiscard]] auto size() const noexcept -> std::size_t { return bars.size(); }
    [[nodiscard]] auto empty() const noexcept -> bool { return bars.empty(); }
    // Close-to-close simple returns of consecutive bars (size == bars-1; empty if <2). The
    // return from a close of zero is NaN.
    [[nodiscard]] auto close_returns() const -> std::vector<double>;
};

// A single listed option contract quote.
struct OptionQuote {
    std::string contract_symbol;
    OptionRight right{OptionRight::call};
    double strike{0.0};
    std::int64_t expiration{0};      // epoch seconds
    double last{0.0};
    double bid{0.0};
    double ask{0.0};
    double implied_volatility{0.0};
    double volume{0.0};
    double open_interest{0.0};
};

// The calls + puts for one underlying/expiry, plus the underlying's spot.
struct OptionChain {
    std::string underlying;
    double underlying_price{0.0};
    std::int64_t expiration{0};      // epoch seconds of this chain's expiry
    std::vector<OptionQuote> calls;
    std::vector<OptionQuote> puts;
};

// A yield/price quote for a rate instrument (bond, bill, note) — the bridge into the
// fixed-income / money-market strategy engines.
struct RateQuote {
    std::string symbol;
    AssetClass asset_class{AssetClass::bond};
    double yield{0.0};               // decimal (0.045 == 4.5%)
    double price{0.0};               // clean price per 100 face, when supplied
    std::int64_t maturity{0};        // epoch seconds
    std::int64_t timestamp{0};
};

// ---------------------------------------------------------------------------
// Calendar helper (exact, exposed — useful to callers pinning fixture epochs).
// ---------------------------------------------------------------------------
// Days from the Unix epoch (1970-01-01) to the given proleptic-Gregorian date, by
// Howard Hinnant's exact integer algorithm. `days_from_civil(1970,1,1) == 0`. No
// validation; for a month of 1..12, a day of that month and a year within a few million of 0.
[[nodiscard]] auto days_from_civil(std::int64_t y, unsigned m, unsigned d) noexcept -> std::int64_t;

// Parse an ISO-8601 / RFC-3339 instant into epoch seconds: "YYYY-MM-DD" (00:00:00 UTC) or
// "YYYY-MM-DDThh:mm:ss[.frac]" followed by nothing, Z or an offset +hh:mm / -hh:mm, which
// is applied. Anything else, and a date that does not exist, is domain_error.
[[nodiscard]] auto epoch_seconds_from_iso(std::string_view s) -> Result<std::int64_t>;

// ---------------------------------------------------------------------------
// Provider adapters. Each takes the raw JSON body of a documented endpoint and returns
// the normalised model. Selecting the endpoint (URL) is the caller's concern; this
// layer only decodes a body once you have it (keeping the module free of any network
// dependency and fully deterministic under test).
// ---------------------------------------------------------------------------

namespace yahoo {
// Body of `/v8/finance/chart/{symbol}`: reads `chart.result[0].meta` into a Quote.
[[nodiscard]] auto parse_quote(std::string_view json) -> Result<Quote>;
// Same endpoint with `timestamp[]` + `indicators.quote[0]` OHLCV arrays -> BarSeries.
[[nodiscard]] auto parse_chart(std::string_view json) -> Result<BarSeries>;
// Body of `/v7/finance/options/{symbol}`: first expiry's calls/puts -> OptionChain.
[[nodiscard]] auto parse_option_chain(std::string_view json) -> Result<OptionChain>;
}  // namespace yahoo

namespace alpha_vantage {
// Body of `function=GLOBAL_QUOTE`: the "Global Quote" object (string-valued fields).
[[nodiscard]] auto parse_global_quote(std::string_view json) -> Result<Quote>;
// Body of `function=TIME_SERIES_DAILY`: the "Time Series (Daily)" date-keyed map.
[[nodiscard]] auto parse_time_series_daily(std::string_view json) -> Result<BarSeries>;
}  // namespace alpha_vantage

namespace alpaca {
// Body of `/v2/stocks/{symbol}/quotes/latest`: the `quote` object (bp/ap two-sided).
[[nodiscard]] auto parse_latest_quote(std::string_view json) -> Result<Quote>;
// Body of `/v2/stocks/{symbol}/bars`: the `bars[]` array (o/h/l/c/v + RFC-3339 t).
[[nodiscard]] auto parse_bars(std::string_view json) -> Result<BarSeries>;
}  // namespace alpaca

// Provider-dispatched single-quote parse — the extensible front door. A provider whose
// quote adapter is not wired here yields not_implemented (never a wrong parse).
[[nodiscard]] auto parse_quote(DataProvider provider, std::string_view json) -> Result<Quote>;
// Provider-dispatched bar-series parse (Yahoo chart / Alpha Vantage daily / Alpaca bars).
[[nodiscard]] auto parse_bars(DataProvider provider, std::string_view json) -> Result<BarSeries>;

// ---------------------------------------------------------------------------
// Fluent, composable, reusable feed façade (Code Policy Rules 15/47).
// ---------------------------------------------------------------------------
// `Feed` binds a provider (and an optional default asset class) once, then decodes any
// number of payloads through a uniform, chainable surface — the same instance is reused
// across many responses and composes with the pricing/strategy layers downstream:
//
//     const auto feed = Feed::from(DataProvider::yahoo).as_asset_class(AssetClass::equity);
//     auto spot  = feed.quote(quote_json).transform([](const Quote& q){ return q.last; });
//     auto chain = feed.option_chain(chain_json);        // reused, no re-binding
//
// It holds no mutable parse state, so a single const Feed is safe to share across threads.
class Feed {
public:
    [[nodiscard]] static auto from(DataProvider provider) -> Feed { return Feed{provider}; }
    // Stamp decoded quotes/series with this asset class. Immutable builder (Rules 15/47,
    // matching the with_* idiom): returns a modified COPY, so a Feed carries no shared
    // mutable state and a single instance is trivially safe to share and reuse.
    [[nodiscard]] auto as_asset_class(AssetClass a) const -> Feed { auto c = *this; c.default_class_ = a; return c; }

    [[nodiscard]] auto provider() const noexcept -> DataProvider { return provider_; }
    [[nodiscard]] auto asset_class() const noexcept -> AssetClass { return default_class_; }

    // Decode a single quote, a bar series, or (Yahoo) an option chain for this provider,
    // tagging the asset class. option_chain is Yahoo-only today -> not_implemented else.
    [[nodiscard]] auto quote(std::string_view json) const -> Result<Quote>;
    [[nodiscard]] auto bars(std::string_view json) const -> Result<BarSeries>;
    [[nodiscard]] auto option_chain(std::string_view json) const -> Result<OptionChain>;

private:
    explicit Feed(DataProvider provider) : provider_(provider) {}
    DataProvider provider_{DataProvider::yahoo};
    AssetClass default_class_{AssetClass::equity};
};

}  // namespace nimblecas::marketdata
