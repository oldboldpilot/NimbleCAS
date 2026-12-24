// Ticks, colour maps and the statistics behind the statistical charts.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plot;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graphics;

namespace nimblecas::plot {

namespace {

// 10^k as the nearest double, the same everywhere: it is read, not computed.
auto power_of_ten(int k) -> double {
    double out = 0.0;
    const std::string text = std::format("1e{}", std::clamp(k, -320, 308));
    static_cast<void>(parse_number(text, out));
    return out;
}

auto exponent_of(double positive) -> int {
    int k = static_cast<int>(std::floor(std::log10(positive)));
    while (k < 308 && power_of_ten(k + 1) <= positive) {
        ++k;
    }
    while (k > -320 && power_of_ten(k) > positive) {
        --k;
    }
    return k;
}

// n * 10^k in decimals, or as d.ddde5 when `scientific`.
auto exact_label(std::int64_t n, int k, bool scientific) -> std::string {
    if (n == 0) {
        return "0";
    }
    std::string digits = std::format("{}", std::abs(n));
    const std::string sign = n < 0 ? "-" : "";
    while (digits.size() > 1 && digits.back() == '0') {
        digits.pop_back();
        ++k;
    }
    const int count = static_cast<int>(digits.size());
    if (scientific) {
        const std::string mantissa =
            count == 1 ? digits : digits.substr(0, 1) + "." + digits.substr(1);
        return std::format("{}{}e{}", sign, mantissa, k + count - 1);
    }
    if (k >= 0) {
        return sign + digits + std::string(static_cast<std::size_t>(k), '0');
    }
    const int before = count + k;
    if (before > 0) {
        return sign + digits.substr(0, static_cast<std::size_t>(before)) + "." +
               digits.substr(static_cast<std::size_t>(before));
    }
    return sign + "0." + std::string(static_cast<std::size_t>(-before), '0') + digits;
}

auto value_of(std::string_view label) -> double {
    double out = 0.0;
    static_cast<void>(parse_number(label, out));
    return out;
}

constexpr std::array<std::uint32_t, 10> kViridis{0x440154, 0x482878, 0x3e4989, 0x31688e, 0x26828e,
                                                 0x1f9e89, 0x35b779, 0x6ece58, 0xb5de2b, 0xfde725};
constexpr std::array<std::uint32_t, 10> kMagma{0x000004, 0x180f3d, 0x440f76, 0x721f81, 0x9e2f7f,
                                               0xcd4071, 0xf1605d, 0xfd9668, 0xfeca8d, 0xfcfdbf};
constexpr std::array<std::uint32_t, 10> kInferno{0x000004, 0x1b0c41, 0x4a0c6b, 0x781c6d, 0xa52c60,
                                                 0xcf4446, 0xed6925, 0xfb9b06, 0xf7d13d, 0xfcffa4};
constexpr std::array<std::uint32_t, 10> kPlasma{0x0d0887, 0x46039f, 0x7201a8, 0x9c179e, 0xbd3786,
                                                0xd8576b, 0xed7953, 0xfb9f3a, 0xfdca26, 0xf0f921};
constexpr std::array<std::uint32_t, 11> kRedBlue{0x053061, 0x2166ac, 0x4393c3, 0x92c5de, 0xd1e5f0, 0xf7f7f7,
                                                 0xfddbc7, 0xf4a582, 0xd6604d, 0xb2182b, 0x67001f};
constexpr std::array<std::uint32_t, 2> kGray{0x000000, 0xffffff};
constexpr std::array<std::uint32_t, 7> kHue{0xff0000, 0xffff00, 0x00ff00, 0x00ffff, 0x0000ff, 0xff00ff, 0xff0000};

auto rgb(std::uint32_t v) -> graphics::Color {
    return {static_cast<std::uint8_t>(v >> 16U), static_cast<std::uint8_t>(v >> 8U), static_cast<std::uint8_t>(v), 255};
}

auto between(std::span<const std::uint32_t> points, double t) -> graphics::Color {
    const double at = t * static_cast<double>(points.size() - 1);
    const std::size_t i = std::min(static_cast<std::size_t>(at), points.size() - 2);
    const double part = at - static_cast<double>(i);
    const graphics::Color a = rgb(points.subspan(i).front());
    const graphics::Color b = rgb(points.subspan(i + 1).front());
    const auto mix = [part](std::uint8_t u, std::uint8_t v) {
        return static_cast<std::uint8_t>(u + (v - u) * part + 0.50003);
    };
    return {mix(a.r, b.r), mix(a.g, b.g), mix(a.b, b.b), 255};
}

auto finite_sorted(std::span<const double> values) -> std::vector<double> {
    std::vector<double> out;
    std::ranges::copy_if(values, std::back_inserter(out), usable);
    std::ranges::sort(out);
    return out;
}

// The quantile q of sorted values, linear between order statistics.
auto quantile(const std::vector<double>& sorted, double q) -> double {
    const double at = q * static_cast<double>(sorted.size() - 1);
    const std::size_t i = static_cast<std::size_t>(at);
    const std::size_t j = std::min(i + 1, sorted.size() - 1);
    return std::lerp(sorted[i], sorted[j], at - static_cast<double>(i));
}

}  // namespace

auto usable(double v) -> bool { return std::abs(v) <= 1e300; }

auto short_number(double v, int digits) -> std::string {
    if (!std::isfinite(v)) {
        return std::isnan(v) ? "nan" : v > 0 ? "inf" : "-inf";
    }
    if (v == 0.0) {
        return "0";
    }
    digits = std::clamp(digits, 1, 17);
    const int k = exponent_of(std::abs(v)) - digits + 1;
    const double scaled = std::abs(v) / power_of_ten(k);
    auto n = static_cast<std::int64_t>(std::floor(scaled + 0.5000003));
    n = v < 0 ? -n : n;
    const int top = k + digits - 1;
    return exact_label(n, k, top >= 7 || top < -4);
}

auto linear_ticks(double lo, double hi, std::size_t target) -> Result<std::vector<Tick>> {
    const double size = std::max(std::abs(lo), std::abs(hi));
    if (!usable(lo) || !usable(hi) || !(hi - lo >= std::max(size * 1e-9, 1e-300)) || target < 2 || target > 100) {
        return make_error<std::vector<Tick>>(MathError::domain_error);
    }
    const double wanted = static_cast<double>(target);
    const int around = exponent_of((hi - lo) / (wanted - 1.0));
    struct Choice {
        double score;
        std::int64_t mantissa;
        int exponent;
        std::int64_t first;
        std::int64_t last;
    };
    std::optional<Choice> best;
    constexpr std::array<std::pair<std::int64_t, double>, 4> kSteps{{{1, 0.0}, {2, 0.1}, {5, 0.2}, {25, 0.3}}};
    for (int k = around - 2; k <= around + 2; ++k) {
        for (const auto& [mantissa, penalty] : kSteps) {
            const int exponent = mantissa == 25 ? k - 1 : k;
            if (exponent < -318) {
                continue;
            }
            const double step = static_cast<double>(mantissa) * power_of_ten(exponent);
            const double first = std::floor(lo / step + 1e-7);
            const double last = std::ceil(hi / step - 1e-7);
            const double count = last - first + 1.0;
            if (!(count >= 2.0 && count <= 4.0 * wanted + 4.0 && std::abs(first) < 1e15 && std::abs(last) < 1e15)) {
                continue;
            }
            // How far the ticks reach beyond the range costs something too.
            const double waste = ((last - first) * step - (hi - lo)) / (hi - lo);
            const double score = std::abs(count - wanted) / wanted + penalty / 2.0 + waste / 2.0;
            if (!best || score < best->score) {
                best = Choice{score, mantissa, exponent, static_cast<std::int64_t>(first),
                              static_cast<std::int64_t>(last)};
            }
        }
    }
    if (!best) {
        return make_error<std::vector<Tick>>(MathError::domain_error);
    }
    const std::int64_t largest = std::max(std::abs(best->first), std::abs(best->last)) * best->mantissa;
    const int top = exponent_of(static_cast<double>(largest)) + best->exponent;
    const bool scientific = top >= 7 || top < -5;
    std::vector<Tick> out;
    for (std::int64_t i = best->first; i <= best->last; ++i) {
        std::string label = exact_label(i * best->mantissa, best->exponent, scientific);
        const double value = value_of(label);
        out.push_back({value, std::move(label)});
    }
    return out;
}

auto log_ticks(double lo, double hi, std::size_t target) -> Result<std::vector<Tick>> {
    if (!(lo >= 1e-300 && hi <= 1e300 && lo < hi) || target < 2 || target > 100) {
        return make_error<std::vector<Tick>>(MathError::domain_error);
    }
    const int low = exponent_of(lo);
    int high = exponent_of(hi);
    high += power_of_ten(high) < hi ? 1 : 0;
    if (hi / lo < 10.0) {
        auto out = linear_ticks(lo, hi, target);
        if (out) {
            std::erase_if(*out, [](const Tick& t) { return !(t.value > 0.0); });
        }
        return out;
    }
    const int step = std::max(1, (high - low + static_cast<int>(target) - 1) / static_cast<int>(target));
    const bool scientific = low < -4 || high > 6;
    std::vector<Tick> out;
    for (int k = low; k < high + step; k += step) {
        std::string label = exact_label(1, k, scientific);
        const double value = value_of(label);
        out.push_back({value, std::move(label)});
    }
    return out;
}

auto date_ticks(double lo, double hi, std::size_t target) -> Result<std::vector<Tick>> {
    constexpr double kFirst = -4'371'587.0;  // 1 January -9999
    constexpr double kLast = 2'932'896.0;    // 31 December 9999
    if (!(lo >= kFirst && hi <= kLast && hi - lo >= 1.0 / 1440.0) || target < 2 || target > 100) {
        return make_error<std::vector<Tick>>(MathError::domain_error);
    }
    using namespace std::chrono;
    const double span = hi - lo;
    const double wanted = static_cast<double>(target);
    const auto civil = [](double day) { return year_month_day{sys_days{days{static_cast<int>(day)}}}; };
    const auto day_of = [](year_month_day d) {
        return static_cast<double>(sys_days{d}.time_since_epoch().count());
    };
    std::vector<Tick> out;
    const auto pick = [wanted, span](std::span<const double> steps, double unit) {
        const auto found = std::ranges::find_if(steps, [&](double s) { return span / (s * unit) <= wanted; });
        return found == steps.end() ? steps.back() : *found;
    };
    if (span > 2.0 * 365.0) {
        constexpr std::array<double, 12> steps{1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000};
        const int step = static_cast<int>(pick(steps, 365.25));
        const int from = static_cast<int>(civil(std::floor(lo)).year());
        const int to = static_cast<int>(civil(std::floor(hi)).year());
        for (int y = (from / step - 1) * step; y <= to; y += step) {
            const double value = y < -9999 ? lo - 1.0 : day_of(year{y} / January / 1);
            if (value >= lo && value <= hi) {
                out.push_back({value, std::format("{}", y)});
            }
        }
    } else if (span > 62.0) {
        constexpr std::array<double, 4> steps{1, 2, 3, 6};
        const auto step = static_cast<unsigned>(pick(steps, 30.44));
        const year_month_day start = civil(std::floor(lo));
        for (year_month d = start.year() / January; day_of(d / 1) <= hi; d += months{step}) {
            const double value = day_of(d / 1);
            if (value >= lo) {
                out.push_back({value, std::format("{}-{:02}", static_cast<int>(d.year()),
                                                  static_cast<unsigned>(d.month()))});
            }
        }
    } else {
        const bool whole = span > 2.0;
        constexpr std::array<double, 4> day_steps{1, 2, 7, 14};
        constexpr std::array<double, 13> minute_steps{1, 2, 5, 10, 15, 30, 60, 120, 180, 360, 720, 1440, 2880};
        const double step = whole ? pick(day_steps, 1.0) : pick(minute_steps, 1.0 / 1440.0) / 1440.0;
        const double first = std::ceil(lo / step - 1e-6);
        for (double i = first; i * step <= hi + step * 1e-6 && out.size() < 200; i += 1.0) {
            if (i * step < lo - 1e-7 || i * step > hi + 1e-7) {
                continue;
            }
            const auto minutes_total = static_cast<std::int64_t>(std::llround(i * step * 1440.0));
            const std::int64_t day = (minutes_total >= 0 ? minutes_total : minutes_total - 1439) / 1440;
            const std::int64_t rest = minutes_total - day * 1440;
            const year_month_day d = civil(static_cast<double>(day));
            const std::string date = std::format("{:02}-{:02}", static_cast<unsigned>(d.month()),
                                                 static_cast<unsigned>(d.day()));
            out.push_back({i * step, whole ? std::format("{}-{}", static_cast<int>(d.year()), date)
                                           : std::format("{} {:02}:{:02}", date, rest / 60, rest % 60)});
        }
    }
    return out;
}

auto colormap(std::string_view name, double t) -> Result<graphics::Color> {
    if (std::isnan(t)) {
        return make_error<graphics::Color>(MathError::domain_error);
    }
    const std::array<std::pair<std::string_view, std::span<const std::uint32_t>>, 7> maps{
        {{"viridis", kViridis}, {"magma", kMagma}, {"inferno", kInferno}, {"plasma", kPlasma}, {"rdbu", kRedBlue},
         {"gray", kGray}, {"hsv", kHue}}};
    const auto found = std::ranges::find(maps, name, [](const auto& m) { return m.first; });
    if (found == maps.end()) {
        return make_error<graphics::Color>(MathError::domain_error);
    }
    return between(found->second, std::clamp(t, 0.0, 1.0));
}

auto day_number(std::string_view date) -> Result<double> {
    // Digits stand where the pattern has a 0, and all else as it is.
    constexpr std::string_view pattern = "0000-00-00 00:00:00";
    const bool fits = (date.size() == 10 || date.size() == 16 || date.size() == 19) &&
                      std::ranges::equal(date, pattern.substr(0, date.size()), [](char c, char p) { return p == '0' ? c >= '0' && c <= '9' : c == p; });
    if (!fits) {
        return make_error<double>(MathError::syntax_error);
    }
    const auto number = [date](std::size_t at, std::size_t length) {
        int out = 0;
        for (const char c : at < date.size() ? date.substr(at, length) : std::string_view{}) {
            out = 10 * out + (c - '0');
        }
        return out;
    };
    using namespace std::chrono;
    const year_month_day day{year{number(0, 4)}, month{static_cast<unsigned>(number(5, 2))}, std::chrono::day{static_cast<unsigned>(number(8, 2))}};
    const int hour = number(11, 2);
    const int minute = number(14, 2);
    const int second = number(17, 2);
    if (!day.ok() || hour > 23 || minute > 59 || second > 59) {
        return make_error<double>(MathError::domain_error);
    }
    return static_cast<double>(sys_days{day}.time_since_epoch().count()) + (3600 * hour + 60 * minute + second) / 86400.0;
}

auto day_numbers(std::span<const std::string> dates) -> Result<std::vector<double>> {
    return try_transform(dates, [](const std::string& date) { return day_number(date); });
}

auto series_color(std::size_t index) -> graphics::Color {
    constexpr std::array<std::uint32_t, 7> palette{0x0072b2, 0xe69f00, 0x009e73, 0xd55e00,
                                                   0xcc79a7, 0x56b4e9, 0x999933};
    return rgb(palette.at(index % palette.size()));
}

auto histogram_bins(std::span<const double> values, BinRule rule, std::size_t bins) -> Result<Bins> {
    if (values.size() > kMaxData) {
        return make_error<Bins>(MathError::not_implemented);
    }
    const std::vector<double> sorted = finite_sorted(values);
    if (sorted.empty() || (rule == BinRule::count && (bins == 0 || bins > 1000))) {
        return make_error<Bins>(MathError::domain_error);
    }
    double lo = sorted.front();
    double hi = sorted.back();
    if (lo == hi) {
        const double pad = std::max(0.5, std::abs(lo) * 1e-6);
        lo -= pad;
        hi += pad;
    }
    const auto n = static_cast<double>(sorted.size());
    const double sturges = std::ceil(std::log2(n)) + 1.0;
    double count = sturges;
    const auto from_width = [&](double width) { return width > 0.0 ? std::ceil((hi - lo) / width) : sturges; };
    switch (rule) {
        case BinRule::sturges: break;
        case BinRule::scott: {
            double mean = 0.0;
            for (const double v : sorted) {
                mean += v / n;
            }
            double squares = 0.0;
            for (const double v : sorted) {
                squares += (v - mean) * (v - mean);
            }
            count = from_width(n > 1 ? 3.49 * std::sqrt(squares / (n - 1.0)) * std::pow(n, -1.0 / 3.0) : 0.0);
            break;
        }
        case BinRule::freedman_diaconis:
            count = from_width(2.0 * (quantile(sorted, 0.75) - quantile(sorted, 0.25)) * std::pow(n, -1.0 / 3.0));
            break;
        case BinRule::square_root: count = std::ceil(std::sqrt(n)); break;
        case BinRule::count: count = static_cast<double>(bins); break;
    }
    const auto total = static_cast<std::size_t>(std::clamp(count, 1.0, 1000.0));
    Bins out;
    for (std::size_t i = 0; i <= total; ++i) {
        out.edges.push_back(i == total ? hi : std::lerp(lo, hi, static_cast<double>(i) / static_cast<double>(total)));
    }
    out.counts.assign(total, 0);
    for (const double v : sorted) {
        const auto above = std::ranges::upper_bound(out.edges, v) - out.edges.begin();
        const std::size_t i = std::min(total - 1, static_cast<std::size_t>(std::max<std::ptrdiff_t>(above - 1, 0)));
        ++out.counts[i];
    }
    return out;
}

auto box_stats(std::span<const double> values) -> Result<BoxStats> {
    if (values.size() > kMaxData) {
        return make_error<BoxStats>(MathError::not_implemented);
    }
    const std::vector<double> sorted = finite_sorted(values);
    if (sorted.empty()) {
        return make_error<BoxStats>(MathError::domain_error);
    }
    BoxStats out{.first_quartile = quantile(sorted, 0.25),
                 .median = quantile(sorted, 0.5),
                 .third_quartile = quantile(sorted, 0.75),
                 .outliers = {}};
    const double reach = 1.5 * (out.third_quartile - out.first_quartile);
    out.low = out.first_quartile;
    out.high = out.third_quartile;
    for (const double v : sorted) {
        if (v < out.first_quartile - reach || v > out.third_quartile + reach) {
            out.outliers.push_back(v);
        } else {
            out.low = std::min(out.low, v);
            out.high = std::max(out.high, v);
        }
    }
    return out;
}

}  // namespace nimblecas::plot
