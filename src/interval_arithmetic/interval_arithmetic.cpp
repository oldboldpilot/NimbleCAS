// The rounding and the rules of nimblecas.interval_arithmetic.
// @author Olumuyiwa Oluwasanmi

module nimblecas.interval_arithmetic;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kLargest = std::numeric_limits<double>::max();
constexpr double kTiny = 0x1p-960;  // below this an error term may underflow
constexpr double kHuge = 0x1p1020;
constexpr double kLargestAngle = 1e5;
constexpr std::size_t kMostVariables = std::size_t{1} << 20;

auto down(double x) -> double { return std::nextafter(x, -kInf); }
auto up(double x) -> double { return std::nextafter(x, kInf); }

// `rounded` is the double nearest to rounded + error, where only the sign of the error is needed.
struct Rounding {
    double rounded;
    double error;
};
auto low(const Rounding& r) -> double { return r.error < 0.0 || std::isnan(r.error) ? down(r.rounded) : r.rounded; }
auto high(const Rounding& r) -> double { return r.error > 0.0 || std::isnan(r.error) ? up(r.rounded) : r.rounded; }

constexpr double kUnknown = std::numeric_limits<double>::quiet_NaN();

auto sum(double a, double b) -> Rounding {
    const double s = a + b;
    if (std::isinf(a) || std::isinf(b)) {
        return {s, 0.0};
    }
    if (std::abs(s) > kHuge) {
        return {s, kUnknown};
    }
    const double b_part = s - a;
    return {s, (a - (s - b_part)) + (b - b_part)};
}
// 0 times infinity is 0: the infinite end is a bound, not a number.
auto product(double a, double b) -> Rounding {
    if (a == 0.0 || b == 0.0) {
        return {0.0, 0.0};
    }
    const double p = a * b;
    if (std::isinf(a) || std::isinf(b)) {
        return {p, 0.0};
    }
    const bool exact_error = std::abs(p) > kTiny && std::abs(p) < kHuge;
    return {p, exact_error ? std::fma(a, b, -p) : kUnknown};
}
auto quotient(double a, double b) -> Rounding {
    if (a == 0.0 || std::isinf(b)) {
        return {0.0, std::isinf(b) && a != 0.0 ? kUnknown : 0.0};
    }
    const double q = a / b;
    if (std::isinf(a)) {
        return {q, 0.0};
    }
    const bool exact_error = std::abs(q) > kTiny && std::abs(q) < kHuge && std::abs(a) > kTiny;
    return {q, exact_error ? std::copysign(1.0, b) * std::fma(-q, b, a) : kUnknown};
}

// The values of an increasing library function at the ends, with its error allowed for.
template <class F>
auto increasing(const RealEnclosure& x, F f) -> RealEnclosure {
    double a = f(x.lower());
    double b = f(x.upper());
    for (int i = 0; i < 4; ++i) {
        a = down(a);
        b = up(b);
    }
    return {a, b};
}

// Whether offset + 2 pi k lies in x for an integer k, or too near to tell.
auto meets(const RealEnclosure& x, double offset) -> bool {
    constexpr double kTurn = 2.0 * std::numbers::pi;
    constexpr double kDoubt = 1e-10;
    const double k = std::ceil((x.lower() - offset) / kTurn - kDoubt);
    return offset + k * kTurn <= x.upper() + kDoubt * kTurn;
}
template <class F>
auto wave(const RealEnclosure& x, F f, double top) -> RealEnclosure {
    if (!(x.magnitude() <= kLargestAngle)) {
        return {-1.0, 1.0};
    }
    double a = f(x.lower());
    double b = f(x.upper());
    if (a > b) {
        std::swap(a, b);
    }
    for (int i = 0; i < 4; ++i) {
        a = down(a);
        b = up(b);
    }
    return {meets(x, top + std::numbers::pi) ? -1.0 : std::max(a, -1.0), meets(x, top) ? 1.0 : std::min(b, 1.0)};
}

}  // namespace

RealEnclosure::RealEnclosure(double value) : RealEnclosure(value, value) {}
RealEnclosure::RealEnclosure(double a, double b) 
    // Two infinite ends of one sign are the numbers too large for a double.
    : lower_(std::min({a, b, kLargest})), upper_(std::max({a, b, -kLargest})) {
    if (std::isnan(a) || std::isnan(b)) {
        lower_ = -kInf;
        upper_ = kInf;
    }
}
auto RealEnclosure::whole() -> RealEnclosure { return {-kInf, kInf}; }
auto RealEnclosure::around(double value) -> RealEnclosure { return {down(value), up(value)}; }

auto RealEnclosure::middle() const -> double {
    if (lower_ == -kInf && upper_ == kInf) {
        return 0.0;
    }
    return std::midpoint(std::clamp(lower_, -kLargest, kLargest), std::clamp(upper_, -kLargest, kLargest));
}
auto RealEnclosure::width() const -> double { return lower_ == upper_ ? 0.0 : high(sum(upper_, -lower_)); }
auto RealEnclosure::magnitude() const -> double { return std::max(std::abs(lower_), std::abs(upper_)); }
auto RealEnclosure::is_finite() const -> bool { return std::isfinite(lower_) && std::isfinite(upper_); }
auto RealEnclosure::contains(const RealEnclosure& other) const -> bool {
    return lower_ <= other.lower_ && other.upper_ <= upper_;
}
auto RealEnclosure::contains_inside(const RealEnclosure& other) const -> bool {
    return (lower_ < other.lower_ || lower_ == -kInf) && (other.upper_ < upper_ || upper_ == kInf);
}

auto RealEnclosure::operator-() const -> RealEnclosure { return {-upper_, -lower_}; }
auto operator+(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure {
    return {low(sum(a.lower_, b.lower_)), high(sum(a.upper_, b.upper_))};
}
auto operator-(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure { return a + (-b); }
auto operator*(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure {
    const std::array ends{product(a.lower_, b.lower_), product(a.lower_, b.upper_), product(a.upper_, b.lower_),
                          product(a.upper_, b.upper_)};
    return {std::ranges::min(ends | std::views::transform(low)), std::ranges::max(ends | std::views::transform(high))};
}
auto operator/(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure {
    if (b.contains(0.0)) {
        return RealEnclosure::whole();
    }
    const std::array ends{quotient(a.lower_, b.lower_), quotient(a.lower_, b.upper_), quotient(a.upper_, b.lower_),
                          quotient(a.upper_, b.upper_)};
    return {std::ranges::min(ends | std::views::transform(low)), std::ranges::max(ends | std::views::transform(high))};
}

auto enclose_square(const RealEnclosure& x) -> RealEnclosure {
    const double largest = x.magnitude();
    const double smallest = x.contains(0.0) ? 0.0 : std::min(std::abs(x.lower()), std::abs(x.upper()));
    return {std::max(0.0, low(product(smallest, smallest))), high(product(largest, largest))};
}
auto enclose_power(const RealEnclosure& x, int exponent) -> RealEnclosure {
    // The powers of the ends: x^n has its extremes there, and at 0 for an even n.
    const auto size = static_cast<unsigned>(std::abs(static_cast<std::int64_t>(exponent)));
    const auto at = [size](double end) {
        RealEnclosure result{1.0};
        RealEnclosure factor{end};
        for (unsigned n = size; n > 0; n /= 2) {
            if (n % 2 == 1) {
                result = result * factor;
            }
            factor = enclose_square(factor);
        }
        return result;
    };
    RealEnclosure power{1.0};
    if (size % 2 == 1) {
        power = {at(x.lower()).lower(), at(x.upper()).upper()};
    } else if (size > 0) {
        const double smallest = x.contains(0.0) ? 0.0 : std::min(std::abs(x.lower()), std::abs(x.upper()));
        power = {std::max(0.0, at(smallest).lower()), at(x.magnitude()).upper()};
    }
    return exponent < 0 ? RealEnclosure{1.0} / power : power;
}
auto enclose_sqrt(const RealEnclosure& x) -> RealEnclosure {
    if (x.lower() < 0.0) {
        return RealEnclosure::whole();
    }
    const auto root = [](double v) -> Rounding {
        const double r = std::sqrt(v);
        return {r, v == 0.0 || std::isinf(v) ? 0.0 : v > kTiny ? std::fma(-r, r, v) : kUnknown};
    };
    return {std::max(0.0, low(root(x.lower()))), high(root(x.upper()))};
}
auto enclose_exp(const RealEnclosure& x) -> RealEnclosure {
    const auto e = increasing(x, [](double v) { return std::exp(v); });
    return {std::max(0.0, e.lower()), e.upper()};
}
auto enclose_log(const RealEnclosure& x) -> RealEnclosure {
    return x.lower() > 0.0 ? increasing(x, [](double v) { return std::log(v); }) : RealEnclosure::whole();
}
auto enclose_sin(const RealEnclosure& x) -> RealEnclosure {
    return wave(x, [](double v) { return std::sin(v); }, 0.5 * std::numbers::pi);
}
auto enclose_cos(const RealEnclosure& x) -> RealEnclosure {
    return wave(x, [](double v) { return std::cos(v); }, 0.0);
}
auto enclose_atan(const RealEnclosure& x) -> RealEnclosure {
    return increasing(x, [](double v) { return std::atan(v); });
}

auto common_part(const RealEnclosure& a, const RealEnclosure& b) -> std::optional<RealEnclosure> {
    const double from = std::max(a.lower(), b.lower());
    const double to = std::min(a.upper(), b.upper());
    return from <= to ? std::optional<RealEnclosure>{RealEnclosure{from, to}} : std::nullopt;
}
auto joined(const RealEnclosure& a, const RealEnclosure& b) -> RealEnclosure {
    return {std::min(a.lower(), b.lower()), std::max(a.upper(), b.upper())};
}
auto disjoint_union(std::vector<RealEnclosure> parts) -> std::vector<RealEnclosure> {
    std::ranges::sort(parts, {}, &RealEnclosure::lower);
    std::vector<RealEnclosure> united;
    for (const auto& part : parts) {
        if (!united.empty() && part.lower() <= united.back().upper()) {
            united.back() = joined(united.back(), part);
        } else {
            united.push_back(part);
        }
    }
    return united;
}

namespace {

// a.gradient * by_a + b.gradient * by_b.
auto combined(const EnclosedJet& a, const RealEnclosure& by_a, const EnclosedJet& b, const RealEnclosure& by_b)
    -> std::vector<RealEnclosure> {
    const auto scaled = [](const EnclosedJet& x, const RealEnclosure& by) {
        return x.gradient | std::views::transform([&](const RealEnclosure& g) { return by * g; }) |
               std::ranges::to<std::vector>();
    };
    if (b.gradient.empty()) {
        return scaled(a, by_a);
    }
    if (a.gradient.empty()) {
        return scaled(b, by_b);
    }
    std::vector<RealEnclosure> total;
    for (const auto& [g, h] : std::views::zip(a.gradient, b.gradient)) {
        total.push_back(by_a * g + by_b * h);
    }
    return total;
}
auto fits(const EnclosedJet& a, const EnclosedJet& b) -> bool {
    return a.gradient.empty() || b.gradient.empty() || a.gradient.size() == b.gradient.size();
}
auto unknown(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet {
    return {RealEnclosure::whole(),
            std::vector<RealEnclosure>(std::max(a.gradient.size(), b.gradient.size()), RealEnclosure::whole())};
}
// f(x) with its derivative there. Where f is not defined on all of x, its derivative says nothing either.
auto chained(const EnclosedJet& x, const RealEnclosure& value, const RealEnclosure& slope) -> EnclosedJet {
    return {value, combined(x, slope, {}, {})};
}

}  // namespace

auto EnclosedJet::variable(const RealEnclosure& value, std::size_t index, std::size_t count) -> EnclosedJet {
    EnclosedJet x{value, std::vector<RealEnclosure>(std::min(count, kMostVariables))};
    if (index < x.gradient.size()) {
        x.gradient[index] = 1.0;
    }
    return x;
}
auto EnclosedJet::operator-() const -> EnclosedJet { return chained(*this, -value, -1.0); }
auto operator+(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet {
    return fits(a, b) ? EnclosedJet{a.value + b.value, combined(a, 1.0, b, 1.0)} : unknown(a, b);
}
auto operator-(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet {
    return fits(a, b) ? EnclosedJet{a.value - b.value, combined(a, 1.0, b, -1.0)} : unknown(a, b);
}
auto operator*(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet {
    return fits(a, b) ? EnclosedJet{a.value * b.value, combined(a, b.value, b, a.value)} : unknown(a, b);
}
auto operator/(const EnclosedJet& a, const EnclosedJet& b) -> EnclosedJet {
    if (!fits(a, b)) {
        return unknown(a, b);
    }
    const auto value = a.value / b.value;
    return {value, combined(a, RealEnclosure{1.0} / b.value, b, -value / b.value)};
}
auto operator+(const EnclosedJet& a, double b) -> EnclosedJet { return {a.value + b, a.gradient}; }
auto operator-(const EnclosedJet& a, double b) -> EnclosedJet { return {a.value - b, a.gradient}; }
auto operator*(double a, const EnclosedJet& b) -> EnclosedJet { return chained(b, a * b.value, a); }

auto enclose_square(const EnclosedJet& x) -> EnclosedJet {
    return chained(x, enclose_square(x.value), 2.0 * x.value);
}
auto enclose_power(const EnclosedJet& x, int exponent) -> EnclosedJet {
    if (exponent == 0) {
        return chained(x, 1.0, 0.0);
    }
    if (exponent == std::numeric_limits<int>::min()) {
        return unknown(x, {});
    }
    return chained(x, enclose_power(x.value, exponent),
                   RealEnclosure{static_cast<double>(exponent)} * enclose_power(x.value, exponent - 1));
}
auto enclose_sqrt(const EnclosedJet& x) -> EnclosedJet {
    const auto root = enclose_sqrt(x.value);
    return chained(x, root, 0.5 / root);
}
auto enclose_exp(const EnclosedJet& x) -> EnclosedJet {
    const auto e = enclose_exp(x.value);
    return chained(x, e, e);
}
auto enclose_log(const EnclosedJet& x) -> EnclosedJet {
    const auto slope = x.value.lower() > 0.0 ? RealEnclosure{1.0} / x.value : RealEnclosure::whole();
    return chained(x, enclose_log(x.value), slope);
}
auto enclose_sin(const EnclosedJet& x) -> EnclosedJet {
    return chained(x, enclose_sin(x.value), enclose_cos(x.value));
}
auto enclose_cos(const EnclosedJet& x) -> EnclosedJet {
    return chained(x, enclose_cos(x.value), -enclose_sin(x.value));
}
auto enclose_atan(const EnclosedJet& x) -> EnclosedJet {
    return chained(x, enclose_atan(x.value), RealEnclosure{1.0} / (enclose_square(x.value) + 1.0));
}

}  // namespace nimblecas
