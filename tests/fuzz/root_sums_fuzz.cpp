// Fuzz tests for nimblecas.root_sums (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.root_sums;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(big(n), big(d)).value_or(BigRational::from_int(-987654321)); }
// Triples: numerator, denominator, radicand. Few radicands, so that sums cancel and products are squares.
auto terms_of(const Numbers& raw) -> std::vector<RootTerm> {
    constexpr std::array<i64, 14> radicands{1, 2, 3, 5, 6, 10, 15, 30, 8, 12, 18, 49, 0, 1018081};  // the last is 1009^2
    std::vector<RootTerm> out;
    for (std::size_t i = 0; i + 2 < raw.size(); i += 3) {
        const auto which = static_cast<std::size_t>(raw.at(i + 2)) % radicands.size();
        out.push_back({q(raw[i] % 13 - 6, raw.at(i + 1) % 5 + 1), big(radicands.at(which))});
    }
    return out;
}
auto sum_of(const Numbers& raw) -> RootSum { return RootSum::make(terms_of(raw)).transform([&](const auto& value) -> RootSum { return value; }).value_or(RootSum{}); }
// The value in double, and a bound of its error.
auto plain(const std::vector<RootTerm>& terms) -> std::pair<double, double> {
    double sum = 0;
    double size = 0;
    for (const auto& [c, n] : terms) {
        const double term = c.to_double() * std::sqrt(BigRational::from_bigint(n).to_double());
        sum += term;
        size += std::abs(term);
    }
    return {sum, 1e-14 * size};
}

auto form(const Numbers& raw) -> fuzz::Verdict {
    const auto terms = terms_of(raw);
    const RootSum x = sum_of(raw);
    const auto [value, error] = plain(terms);
    const auto near = x.approximate();
    if (!near || std::abs(*near - value) > error) {
        return "the value of " + x.to_string();
    }
    if (std::abs(value) > error && x.sign() != (value > 0 ? 1 : -1)) {
        return "sign";
    }
    BigInt last;
    for (const auto& [c, n] : x.terms()) {
        if (c.is_zero() || n <= last) {
            return "terms of " + x.to_string();
        }
        last = n;
    }
    const auto r = x.rational();
    const auto reversed = [&] { auto all = terms; std::ranges::reverse(all); return RootSum::make(all).value_or(RootSum::from_int(-987654321)); }();
    return holds(reversed == x && reversed.to_string() == x.to_string() && x.is_zero() == (x.sign() == 0) && (!r || RootSum::from_rational(*r) == x), "order of the terms");
}
auto ring(const Numbers& a, const Numbers& b, const Numbers& c) -> fuzz::Verdict {
    const RootSum x = sum_of(a);
    const RootSum y = sum_of(b);
    const RootSum w = sum_of(c);
    const double product = plain(terms_of(a)).first * plain(terms_of(b)).first;
    const double size = 1 + plain(terms_of(a)).second * 1e14 * plain(terms_of(b)).second * 1e14;
    const auto approximate_result = (x * y).approximate();
    if (!approximate_result) { return "approximate gives an error"; }
    if (std::abs(*approximate_result - product) > 1e-13 * size) {
        return "product";
    }
    if (x.add(y) != x + y || x.multiply(y) != x * y || x.negate() != RootSum{}.subtract(x)) {
        return "names of the operators";
    }
    return holds((x + y) + w == x + (y + w) && x * (y + w) == x * y + x * w && (x * y) * w == x * (y * w) && x * y == y * x && x - y == -(y - x) && x.scale(q(3, 7)) == x * RootSum::from_rational(q(3, 7)) && (x - x).is_zero(), "ring");
}
// The sign of a sqrt(m) + b sqrt(n), from the squares.
auto two(i64 a, i64 m, i64 b, i64 n) -> fuzz::Verdict {
    const auto x = RootSum::make(std::array{RootTerm{q(a), big(m)}, RootTerm{q(b), big(n)}});
    if (!x) { return "make gives an error"; }
    const BigInt first = big(a) * big(a) * big(m);
    const BigInt second = big(b) * big(b) * big(n);
    const int s = first.is_zero() ? 0 : a > 0 ? 1 : -1;
    const int t = second.is_zero() ? 0 : b > 0 ? 1 : -1;
    const int want = s == t || t == 0 ? s : s == 0 ? t : first == second ? 0 : first > second ? s : t;
    const auto left = RootSum::make(std::array{RootTerm{q(a), big(m)}});
    const auto right = RootSum::make(std::array{RootTerm{q(-b), big(n)}});
    if (!left || !right) { return "make gives an error"; }
    return holds(x->sign() == want && (*left <=> *right) == (want <=> 0) && (*left == *right) == (want == 0), "sign of two terms");
}
auto field(const Numbers& a, const Numbers& b) -> fuzz::Verdict {
    const RootSum x = sum_of(a);
    const RootSum y = sum_of(b);
    const auto r = x.reciprocal();
    if (x.is_zero()) {
        return holds(r == std::unexpected(MathError::division_by_zero) && !y.divide(x), "0");
    }
    return holds(r && *r * x == RootSum::from_int(1) && *y.divide(x) * x == y && r->sign() == x.sign(), "reciprocal of " + x.to_string());
}
auto squares(const Numbers& a) -> fuzz::Verdict {
    const RootSum x = sum_of(a);
    const auto r = (x * x).root();
    return holds(r && *r == (x.sign() < 0 ? -x : x), "root of the square of " + x.to_string());
}
auto any_root(const Numbers& a) -> fuzz::Verdict {
    const RootSum x = sum_of(a);
    const auto r = x.root();
    if (r) {
        return holds(r->sign() >= 0 && *r * *r == x, "root");
    }
    return holds(r == std::unexpected(x.sign() < 0 ? MathError::domain_error : MathError::not_implemented), "error");
}
auto rational_roots_of(i64 n, i64 d) -> fuzz::Verdict {
    const auto r = RootSum::root_of(q(n, d));
    return holds(n < 0 ? r == std::unexpected(MathError::domain_error) : r && r->sign() >= 0 && *r * *r == RootSum::from_rational(q(n, d)), "root of a rational number");
}
auto bounds(const Numbers& a, i64 bits) -> fuzz::Verdict {
    const RootSum x = sum_of(a);
    const auto e = x.enclosure(static_cast<std::size_t>(bits));
    if (bits < 0 || bits > 16384) {
        return holds(e == std::unexpected(MathError::overflow), "limit");
    }
    const auto low = RootSum::from_rational(e->first);
    const auto high = RootSum::from_rational(e->second);
    const auto width = BigRational::make(big(1), big(2).pow(static_cast<std::uint64_t>(bits)));
    if (!width) { return "make gives an error"; }
    return holds(low <= x && x <= high && e->second.subtract(e->first) <= *width, "enclosure");
}
auto large(i64 a, i64 b, i64 c) -> fuzz::Verdict {
    const auto x = RootSum::make(std::array{RootTerm{q(a), big(b < 0 ? 0 : b)}, RootTerm{q(c), big(1)}});
    if (!x) { return "make gives an error"; }
    if (x->is_zero()) {
        return fuzz::pass();
    }
    return x->reciprocal().transform([&](const auto& value) -> fuzz::Verdict { return holds(value * *x == RootSum::from_int(1) && x->approximate().has_value() && (*x * *x).root() == (x->sign() < 0 ? -*x : *x) && RootSum::from_int(c).rational() == q(c), "large numbers"); }).value_or(fuzz::Verdict{"reciprocal gives an error"});
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 5000), 0, most); };
    const auto small = fuzz::integers(-40, 40);
    const auto radicand = fuzz::integers(0, 200);
    const auto any = fuzz::integers(std::numeric_limits<i64>::min() + 1, std::numeric_limits<i64>::max());
    return fuzz::Suite("fuzz: nimblecas.root_sums", 300)
        .function("make", form, numbers(18))
        .function("terms", form, numbers(18))
        .function("is_zero", form, numbers(9))
        .function("rational", form, numbers(9))
        .function("to_string", form, numbers(12))
        .function("approximate", form, numbers(12))
        .function("sign", two, small, radicand, small, radicand)
        .function("add", ring, numbers(9), numbers(9), numbers(9))
        .function("subtract", ring, numbers(9), numbers(9), numbers(9))
        .function("multiply", ring, numbers(9), numbers(9), numbers(9))
        .function("negate", ring, numbers(9), numbers(9), numbers(9))
        .function("scale", ring, numbers(9), numbers(9), numbers(9))
        .function("reciprocal", field, numbers(12), numbers(6))
        .function("divide", field, numbers(12), numbers(6))
        .function("root", squares, numbers(9))
        .law("any_root", any_root, numbers(9))
        .function("root_of", rational_roots_of, any, fuzz::integers(1, 100000))
        .function("enclosure", bounds, numbers(9), fuzz::mixed(fuzz::integers(0, 300), fuzz::integers(-3, 18000), 0.05))
        .function("from_rational", rational_roots_of, small, fuzz::integers(1, 40))
        .function("from_int", large, any, any, any)
        .run();
}
