// Implementation of nimblecas.fuzz_exact.bigrational.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fuzz_exact.bigrational;

import std;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

namespace nimblecas::fuzz {

auto big_integers(std::size_t max_digits) -> Domain<BigInt> {
    const auto read = [](std::string_view text) {
        return BigInt::from_string(text).value_or(BigInt::from_i64(0));
    };
    return {.draw =
                [=](Source& s) {
                    if (s.chance(0.4)) {
                        return BigInt::from_i64(static_cast<std::int64_t>(s.below(41)) - 20);
                    }
                    if (s.chance(0.2)) {
                        // Next to a power of 2^32, where carries and borrows run through limbs.
                        const auto power = BigInt::from_i64(2).pow(32 * (1 + s.below(4)));
                        const auto near = BigInt::from_i64(static_cast<std::int64_t>(s.below(3)) - 1);
                        return s.chance(0.5) ? power.add(near) : power.add(near).negate();
                    }
                    std::string text = s.chance(0.5) ? "-1" : "1";
                    for (std::size_t n = s.below(max_digits); n > 0; --n) {
                        text += static_cast<char>('0' + s.below(10));
                    }
                    return read(text);
                },
            .simpler =
                [=](const BigInt& v) {
                    const std::string text = v.abs().to_string();
                    std::vector<BigInt> out;
                    if (v.is_negative()) {
                        out.push_back(v.abs());
                    }
                    if (text.size() > 1) {
                        out.push_back(read(text.substr(0, text.size() / 2)));
                        out.push_back(read(text.substr(0, text.size() - 1)));
                    } else if (!v.is_zero()) {
                        out.push_back(v.abs().subtract(BigInt::from_i64(1)));
                    }
                    return out;
                }};
}

auto big_rationals(std::size_t max_digits) -> Domain<BigRational> {
    const auto part = big_integers(max_digits);
    return {.draw =
                [=](Source& s) {
                    const auto n = part.draw(s);
                    return s.chance(0.4) ? BigRational::from_bigint(n)
                                         : BigRational::make(n, part.draw(s))
                                               .value_or(BigRational::from_bigint(n));
                },
            .simpler =
                [=](const BigRational& r) {
                    std::vector<BigRational> out;
                    if (!r.is_integer()) {
                        out.push_back(BigRational::from_bigint(r.numerator()));
                    }
                    for (const auto& n : part.simpler(r.numerator())) {
                        out.push_back(BigRational::make(n, r.denominator()).value_or(r));
                    }
                    return out;
                }};
}

}  // namespace nimblecas::fuzz
