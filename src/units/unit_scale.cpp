// NimbleCAS units of measurement: numbers, exact sizes, measured constants.
// @author Olumuyiwa Oluwasanmi

module nimblecas.units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigfloat;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.constants;
import nimblecas.integers;
import nimblecas.ratpoly.rational;

namespace nimblecas::units {
namespace {

constexpr std::int64_t kBits = 256;  // of the last step before a double
constexpr std::int64_t kMostBits = 40000;
constexpr std::int64_t kMostRoot = 24;
constexpr std::int64_t kMostPower = 1000;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto is_digit(char c) -> bool { return c >= '0' && c <= '9'; }
auto magnitude(std::int64_t v) -> std::int64_t { return v < 0 ? -v : v; }  // of numbers far from the ends
// Not less than the number of bits.
auto size_of(const BigRational& q) -> std::int64_t { return static_cast<std::int64_t>(32 * (q.numerator().limbs().size() + q.denominator().limbs().size())); }
auto in_reach(const Rational& p) -> bool { return p.numerator() >= -kMostPower * kMostRoot && p.numerator() <= kMostPower * kMostRoot && p.denominator() <= kMostRoot; }

// A number of 256 bits, with the operators of the railway.
struct Real {
    BigFloat value;
    [[nodiscard]] auto add(const Real& o) const -> Result<Real> { return value.add(o.value, kBits).transform([](BigFloat v) { return Real{std::move(v)}; }); }
    [[nodiscard]] auto subtract(const Real& o) const -> Result<Real> { return value.subtract(o.value, kBits).transform([](BigFloat v) { return Real{std::move(v)}; }); }
    [[nodiscard]] auto multiply(const Real& o) const -> Result<Real> { return value.multiply(o.value, kBits).transform([](BigFloat v) { return Real{std::move(v)}; }); }
    [[nodiscard]] auto divide(const Real& o) const -> Result<Real> { return value.divide(o.value, kBits).transform([](BigFloat v) { return Real{std::move(v)}; }); }
};
auto real(const BigInt& n) -> Result<Real> { return BigFloat::from_bigint(n, kBits).transform([](BigFloat v) { return Real{std::move(v)}; }); }
auto real(const BigRational& q) -> Result<Real> { return real(q.numerator()) / real(q.denominator()); }

auto raised(const Real& x, std::int64_t n) -> Result<Real> {
    struct State {
        Real power;
        Real square;
        std::int64_t left;
    };
    return real(BigInt::from_i64(1)).and_then([&](const Real& one) {
        return try_while(State{.power = one, .square = x, .left = magnitude(n)}, [](const State& s) { return s.left > 0; }, [](State s) -> Result<State> {
                   const auto power = s.left % 2 == 1 ? s.power.multiply(s.square) : Result<Real>{s.power};
                   return zip_results(power, s.square.multiply(s.square)).transform(unpacked([&](Real p, Real q) { return State{.power = std::move(p), .square = std::move(q), .left = s.left / 2}; }));
               })
            .and_then([&](const State& s) { return n < 0 ? one.divide(s.power) : Result<Real>{s.power}; });
    });
}
// The n-th root of a positive number, by Newton's method from the double next to it.
auto rooted(const Real& x, std::int64_t n) -> Result<Real> {
    if (n == 1) {
        return x;
    }
    // Brought into the range of double by factors 2^(128 n), which are taken out of the root again.
    struct State {
        Real x;
        std::int64_t shift;
    };
    const auto size = [](const State& s) { return s.x.value.to_double(); };
    const auto outside = [&](const State& s) { return !std::isfinite(size(s)) || size(s) < 1e-300; };
    return real(BigInt::from_i64(2)).and_then([&](const Real& two) {
        return try_while(State{.x = x, .shift = 0}, outside, [&](State s) {
                   const std::int64_t way = std::isfinite(size(s)) ? -1 : 1;
                   return (raised(two, -way * 128 * n) * s.x).transform([&](Real y) { return State{.x = std::move(y), .shift = s.shift + way}; });
               })
            .and_then([&](const State& s) {
                const auto degree = real(BigInt::from_i64(n));
                const auto less = real(BigInt::from_i64(n - 1));
                const auto start = BigFloat::from_double(std::pow(size(s), 1.0 / static_cast<double>(n)), kBits).transform([](BigFloat v) { return Real{std::move(v)}; });
                // 53 correct bits, then about 105, 210 and all.
                return start.and_then([&](const Real& first) {
                    return try_fold(std::views::iota(0, 4), first, [&](Real y, int) { return (less * y + s.x / raised(y, n - 1)) / degree; });
                }) * raised(two, 128 * s.shift);
            });
    });
}
auto raised(const Result<Real>& x, const Rational& p) -> Result<Real> {
    return x.and_then([&](const Real& v) { return raised(v, p.numerator()); }).and_then([&](const Real& v) { return rooted(v, p.denominator()); });
}
auto real_pi() -> Result<Real> {
    static const Result<BigFloat> value = pi(kBits);
    return value.transform([](const BigFloat& v) { return Real{v}; });
}

auto scaled(const Rational& p, const Rational& factor) -> Result<Rational> {
    return p.multiply(factor).and_then([](const Rational& q) { return require(in_reach(q), MathError::overflow).transform([&] { return q; }); });
}
auto summed(const Rational& a, const Rational& b) -> Result<Rational> {
    return a.add(b).and_then([](const Rational& q) { return require(in_reach(q), MathError::overflow).transform([&] { return q; }); });
}
auto power_text(std::string_view name, const Rational& p) -> std::string {
    return p == Rational::from_int(1) ? std::string{name} : p.is_integer() ? std::format("{}^{}", name, p.numerator()) : std::format("{}^({}/{})", name, p.numerator(), p.denominator());
}

}  // namespace

// ---- Numbers -------------------------------------------------------------------------------------------------------

auto read_number(std::string_view text) -> Result<BigRational> {
    if (text.size() > 1000) {
        return std::unexpected(MathError::overflow);
    }
    std::string_view rest = text;
    const auto take = [&](std::string_view some) {
        const bool found = !rest.empty() && some.contains(rest.front());
        const char c = found ? rest.front() : '\0';
        rest.remove_prefix(found ? 1 : 0);
        return c;
    };
    const auto digits = [&] {
        const auto size = static_cast<std::size_t>(std::ranges::distance(rest | std::views::take_while(is_digit)));
        const std::string_view out = rest.substr(0, size);
        rest.remove_prefix(size);
        return out;
    };
    const auto integer = [](const std::string& d) { return BigInt::from_string(d.empty() ? "0" : d); };
    const bool negative = take("+-") == '-';
    const std::string_view before = digits();
    const std::string_view after = take(".") != '\0' ? digits() : std::string_view{};
    if (before.empty() && after.empty()) {
        return std::unexpected(MathError::syntax_error);
    }
    std::int64_t exponent = 0;
    if (take("eE") != '\0') {
        const bool down = take("+-") == '-';
        const std::string_view d = digits();
        if (d.empty()) {
            return std::unexpected(MathError::syntax_error);
        }
        for (const char c : d) {
            exponent = std::min<std::int64_t>(10 * exponent + (c - '0'), 100000);
        }
        if (exponent > 5000) {
            return std::unexpected(MathError::overflow);
        }
        exponent = down ? -exponent : exponent;
    }
    std::string below = "1";
    if (take("/") != '\0') {
        below = digits();
        if (below.empty()) {
            return std::unexpected(MathError::syntax_error);
        }
    }
    if (!rest.empty()) {
        return std::unexpected(MathError::syntax_error);
    }
    const auto ten = whole(10).pow(exponent - static_cast<std::int64_t>(after.size()));
    return zip_results(integer(std::string{before} + std::string{after}), integer(below), ten).and_then(unpacked([&](const BigInt& n, const BigInt& d, const BigRational& t) {
        return BigRational::make(negative ? n.negate() : n, d).transform([&](const BigRational& q) { return q.multiply(t); });
    }));
}

auto exact_number_of(double x) -> Result<BigRational> {
    return require(std::isfinite(x)).and_then([&] {
        int exponent = 0;
        const double fraction = std::frexp(x, &exponent);  // 53 bits below 1
        return whole(2).pow(exponent - 53).transform([&](const BigRational& unit) { return whole(static_cast<std::int64_t>(std::ldexp(fraction, 53))).multiply(unit); });
    });
}

auto measured_value(MeasuredConstant constant) -> MeasuredValue {
    const auto row = [](std::string name, std::string_view value, std::string_view uncertainty) {
        return MeasuredValue{.name = std::move(name), .value = read_number(value).value_or(BigRational{}), .uncertainty = read_number(uncertainty).value_or(BigRational{})};
    };
    switch (constant) {
        case MeasuredConstant::rydberg: return row("R_inf", "10973731.568157", "0.000012");
        case MeasuredConstant::fine_structure: return row("alpha", "7.2973525643e-3", "0.0000000011e-3");
        case MeasuredConstant::electron_mass: return row("A_e", "5.485799090441e-4", "0.000000000097e-4");
        case MeasuredConstant::proton_mass: return row("A_p", "1.0072764665789", "0.0000000000083");
        case MeasuredConstant::neutron_mass: return row("A_n", "1.00866491606", "0.00000000040");
        case MeasuredConstant::gravitation: return row("G_N", "6.67430e-11", "0.00015e-11");
    }
    return {};
}

// ---- Sizes ----------------------------------------------------------------------------------------------------------

auto UnitScale::of(const BigRational& q) -> Result<UnitScale> {
    return require(q.sign() > 0).and_then([&] { return require(size_of(q) <= kMostBits + 128, MathError::overflow); }).transform([&] {
        UnitScale s;
        s.radicand_ = q;
        return s;
    });
}
auto UnitScale::of_pi() -> UnitScale {
    UnitScale s;
    s.pi_ = Rational::from_int(1);
    return s;
}
auto UnitScale::of_measured(MeasuredConstant constant) -> UnitScale {
    UnitScale s;
    s.measured_.emplace(constant, Rational::from_int(1));
    return s;
}

// Takes powers out of the root, so that equal numbers have equal parts.
auto UnitScale::simplified() const -> Result<UnitScale> {
    struct State {
        UnitScale scale;
        bool more{};
    };
    UnitScale start = *this;
    std::erase_if(start.measured_, [](const auto& m) { return m.second.is_zero(); });
    return try_fold(std::array<std::uint32_t, 9>{2, 3, 5, 7, 11, 13, 17, 19, 23}, std::move(start), [](UnitScale one, std::uint32_t p) {
        return try_while(State{.scale = std::move(one), .more = true}, [p](const State& s) { return s.more && s.scale.root_ % p == 0; }, [p](State s) {
                   const auto root = [p](const BigInt& n) { return integers::integer_root(n, p); };
                   return zip_results(root(s.scale.radicand_.numerator()), root(s.scale.radicand_.denominator())).and_then(unpacked([&](const integers::IntegerRoot& n, const integers::IntegerRoot& d) {
                       s.more = n.exact && d.exact;
                       return BigRational::make(n.root, d.root).transform([&](const BigRational& q) {
                           if (s.more) {
                               s.scale.radicand_ = q;
                               s.scale.root_ /= p;
                           }
                           return s;
                       });
                   }));
               })
            .transform([](State s) { return std::move(s.scale); });
    });
}

auto UnitScale::multiply(const UnitScale& other) const -> Result<UnitScale> {
    const std::int64_t root = std::lcm(root_, other.root_);
    const std::int64_t first = root / root_;
    const std::int64_t second = root / other.root_;
    return require(root <= kMostRoot && size_of(radicand_) * first + size_of(other.radicand_) * second <= kMostBits + 4096, MathError::overflow)
        .and_then([&] { return zip_results(radicand_.pow(first), other.radicand_.pow(second), summed(pi_, other.pi_)); })
        .and_then(unpacked([&](const BigRational& a, const BigRational& b, const Rational& pis) {
            UnitScale s;
            s.radicand_ = a.multiply(b);
            s.root_ = root;
            s.pi_ = pis;
            s.measured_ = measured_;
            return try_for_each(other.measured_, [&](const auto& m) {
                       Rational& own = s.measured_[m.first];
                       return summed(own, m.second).transform(assign_to(own));
                   })
                .and_then([&] { return s.simplified(); });
        }));
}
auto UnitScale::divide(const UnitScale& other) const -> Result<UnitScale> {
    return other.power(Rational::from_int(-1)).and_then([&](const UnitScale& inverse) { return multiply(inverse); });
}
auto UnitScale::power(const Rational& exponent) const -> Result<UnitScale> {
    const std::int64_t n = exponent.numerator();
    const std::int64_t d = exponent.denominator();
    const bool one = radicand_ == whole(1);  // which stays small whatever the power is
    return require(in_reach(exponent) && root_ * d <= kMostRoot && (one || size_of(radicand_) * magnitude(n) <= 2 * kMostBits), MathError::overflow)
        .and_then([&] { return zip_results(one ? Result<BigRational>{radicand_} : radicand_.pow(n), scaled(pi_, exponent)); })
        .and_then(unpacked([&](const BigRational& q, const Rational& pis) {
            UnitScale s;
            s.radicand_ = q;
            s.root_ = root_ * d;
            s.pi_ = pis;
            return try_for_each(measured_, [&](const auto& m) { return scaled(m.second, exponent).transform([&](const Rational& p) { s.measured_[m.first] = p; }); }).and_then([&] { return s.simplified(); });
        }));
}

auto UnitScale::rational() const -> std::optional<BigRational> { return root_ == 1 && pi_.is_zero() && measured_.empty() ? std::optional{radicand_} : std::nullopt; }
auto UnitScale::is_exact() const -> bool { return measured_.empty(); }

auto UnitScale::times(double x, const BigRational& shift) const -> Result<double> {
    return exact_number_of(x)
        .and_then([&](const BigRational& exact) -> Result<double> {
            if (const auto q = rational()) {
                return q->multiply(exact).add(shift).to_double();
            }
            Result<Real> value = raised(real(radicand_), Rational::make(1, root_).value_or(Rational::from_int(1))) * raised(real_pi(), pi_);
            for (const auto& [constant, p] : measured_) {
                value = value * raised(real(measured_value(constant).value), p);
            }
            return (value * real(exact) + real(shift)).transform([](const Real& v) { return v.value.to_double(); });
        })
        .and_then([](double out) { return require(std::isfinite(out), MathError::overflow).transform([&] { return out; }); });
}

auto UnitScale::relative_uncertainty() const -> double {
    double sum = 0.0;
    for (const auto& [constant, p] : measured_) {
        const MeasuredValue m = measured_value(constant);
        sum += std::abs(static_cast<double>(p.numerator()) / static_cast<double>(p.denominator())) * m.uncertainty.to_double() / m.value.to_double();
    }
    return sum;
}

auto UnitScale::to_string() const -> std::string {
    std::vector<std::string> parts;
    if (radicand_ != whole(1)) {
        parts.push_back(root_ == 1 ? radicand_.to_string() : std::format("({})^(1/{})", radicand_.to_string(), root_));
    }
    if (!pi_.is_zero()) {
        parts.push_back(power_text("pi", pi_));
    }
    for (const auto& [constant, p] : measured_) {
        parts.push_back(power_text(measured_value(constant).name, p));
    }
    return parts.empty() ? "1" : parts | std::views::join_with(std::string{" "}) | std::ranges::to<std::string>();
}

}  // namespace nimblecas::units
