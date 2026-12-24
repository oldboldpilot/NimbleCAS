// NimbleCAS quantities: mixed units and text.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quantities;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.units;

namespace nimblecas::quantities {
namespace {

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto ten_to(std::int64_t n) -> BigRational { return whole(10).pow(n).value_or(whole(1)); }  // 10 is not 0
auto magnitude(const BigRational& x) -> BigRational { return x.sign() < 0 ? x.negate() : x; }
// The greatest integer that is not above x >= 0, and the one next to it, halves up.
auto whole_part(const BigRational& x) -> BigInt { return x.numerator().divide(x.denominator()).value_or(BigInt{}); }
auto nearest(const BigRational& x) -> BigInt { return whole_part(x.add(whole(2).reciprocal().value_or(BigRational{}))); }

// n 10^-places for n >= 0, with all places written.
auto decimal_text(const BigInt& n, std::size_t places) -> std::string {
    std::string digits = n.to_string();
    if (places == 0) {
        return digits;
    }
    if (digits.size() <= places) {
        digits.insert(0, places + 1 - digits.size(), '0');
    }
    digits.insert(digits.size() - places, ".");
    return digits;
}
// A finite decimal of at most 40 places, or a fraction.
auto exact_text(const BigRational& x) -> std::string {
    const BigRational size = magnitude(x);
    for (std::size_t places = 0; places <= 40; ++places) {
        const BigRational scaled = size.multiply(ten_to(static_cast<std::int64_t>(places)));
        if (scaled.denominator() == BigInt::from_i64(1)) {
            return (x.sign() < 0 ? "-" : "") + decimal_text(scaled.numerator(), places);
        }
    }
    return x.to_string();
}

auto with_unit(const std::string& number, const Unit& unit, TextStyle style) -> std::string {
    if (unit.names.empty()) {
        return number;
    }
    const std::string name = unit.to_string(style);
    // No space before the signs of an angle.
    const bool sign = style == TextStyle::unicode && (name == "°" || name == "′" || name == "″");
    return number + (style == TextStyle::latex ? "\\," : sign ? "" : " ") + name;
}

}  // namespace

auto split_quantity(const Quantity& q, std::span<const Unit> parts, std::optional<std::size_t> decimals) -> Result<std::vector<Quantity>> {
    const auto plain = [](const Unit& u) { return u.offset.is_zero(); };
    return require(!parts.empty() && plain(q.unit) && std::ranges::all_of(parts, plain))
        .and_then([&] { return require(decimals.value_or(0) <= 100, MathError::overflow); })
        .and_then([&] {
            const auto in_last = [&](const Unit& u) { return units::convert_exactly(whole(1), u, parts.back()); };
            return zip_results(units::convert_exactly(q.number, q.unit, parts.back()), try_transform(parts, in_last));
        })
        .and_then(unpacked([&](const BigRational& all, const std::vector<BigRational>& sizes) {
            const bool negative = all.sign() < 0;
            BigRational rest = magnitude(all);
            if (decimals) {
                const auto places = static_cast<std::int64_t>(*decimals);
                rest = BigRational::from_bigint(nearest(rest.multiply(ten_to(places)))).multiply(ten_to(-places));
            }
            std::vector<Quantity> out;
            const auto put = [&](const BigRational& n, const Unit& u) { out.push_back({.number = negative ? n.negate() : n, .unit = u}); };
            return require(std::ranges::adjacent_find(sizes, std::ranges::less_equal{}) == sizes.end())
                .and_then([&] {
                    return try_for_each(std::views::zip(parts, sizes) | std::views::take(parts.size() - 1), [&](const auto& row) {
                        const auto& [unit, size] = row;
                        return rest.divide(size).transform([&](const BigRational& count) {
                            const BigRational n = BigRational::from_bigint(whole_part(count));
                            rest = rest.subtract(n.multiply(size));
                            put(n, unit);
                        });
                    });
                })
                .transform([&] {
                    put(rest, parts.back());
                    return std::move(out);
                });
        }));
}

auto quantity_text(const Quantity& q, TextStyle style) -> std::string { return with_unit(exact_text(q.number), q.unit, style); }

auto rounded_text(const Quantity& q, std::size_t digits, TextStyle style) -> Result<std::string> {
    return require(digits >= 1 && digits <= 100).transform([&] {
        const auto wanted = static_cast<std::int64_t>(digits);
        const BigRational x = magnitude(q.number);
        const std::string sign = q.number.sign() < 0 ? "-" : "";
        if (x.is_zero()) {
            return with_unit(decimal_text(BigInt{}, digits - 1), q.unit, style);
        }
        // 10^exponent <= x < 10^(exponent + 1): the difference of the numbers of digits is that or one more.
        std::int64_t exponent = static_cast<std::int64_t>(x.numerator().to_string().size()) - static_cast<std::int64_t>(x.denominator().to_string().size());
        exponent -= x < ten_to(exponent) ? 1 : 0;
        BigInt n = nearest(x.multiply(ten_to(wanted - 1 - exponent)));
        if (n == BigInt::from_i64(10).pow(digits)) {  // 9.99 has become 10.0
            n = BigInt::from_i64(10).pow(digits - 1);
            ++exponent;
        }
        if (exponent < -5 || exponent > 15) {
            const std::string number = sign + decimal_text(n, digits - 1);
            return with_unit(style == TextStyle::latex ? std::format("{}\\cdot 10^{{{}}}", number, exponent) : std::format("{}e{}", number, exponent), q.unit, style);
        }
        const std::int64_t places = wanted - 1 - exponent;
        const std::string number = places >= 0 ? decimal_text(n, static_cast<std::size_t>(places)) : n.multiply(BigInt::from_i64(10).pow(static_cast<std::uint64_t>(-places))).to_string();
        return with_unit(sign + number, q.unit, style);
    });
}

auto mixed_text(std::span<const Quantity> parts, TextStyle style) -> std::string {
    std::string out = std::ranges::any_of(parts, [](const Quantity& q) { return q.number.sign() < 0; }) ? "-" : "";
    bool first = true;
    for (const Quantity& q : parts) {
        const std::string part = quantity_text({.number = magnitude(q.number), .unit = q.unit}, style);
        const bool sign = part.ends_with("′") || part.ends_with("″");
        out += (first || sign ? "" : style == TextStyle::latex ? "\\;" : " ") + part;
        first = false;
    }
    return out;
}

}  // namespace nimblecas::quantities
