// Fuzz tests for nimblecas.constants.
// @author Olumuyiwa Oluwasanmi
//
// A constant at p bits is the same constant at more bits rounded to p, its double is the known
// one, and the golden ratio and the square root of 2 satisfy their equations.

import std;
import nimblecas.core;
import nimblecas.bigfloat;
import nimblecas.constants;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

struct Named {
    std::function<Result<BigFloat>(std::int64_t)> at;
    double value;
};

[[nodiscard]] auto table() -> std::vector<Named> {
    constexpr double catalan_value = 0.915965594177219015;
    return {{[](std::int64_t p) { return e(p); }, std::numbers::e},
            {[](std::int64_t p) { return pi(p); }, std::numbers::pi},
            {[](std::int64_t p) { return ln2(p); }, std::numbers::ln2},
            {[](std::int64_t p) { return ln10(p); }, std::numbers::ln10},
            {[](std::int64_t p) { return sqrt2(p); }, std::numbers::sqrt2},
            {[](std::int64_t p) { return golden_ratio(p); }, std::numbers::phi},
            {[](std::int64_t p) { return catalan_constant(p); }, catalan_value},
            {[](std::int64_t p) { return euler_mascheroni(p); }, std::numbers::egamma}};
}

// At least 40 more bits: rounding twice through a nearer precision may differ from rounding once.
auto rounds(std::int64_t which, std::int64_t prec, std::int64_t more) -> fuzz::Verdict {
    const Named c = table().at(static_cast<std::size_t>(which));
    const auto low = c.at(prec);
    const auto high = c.at(prec + more);
    if (!low || !high) {
        return "refused";
    }
    const auto rounded = high->with_precision(prec);
    if (!rounded || !(*rounded == *low)) {
        return std::format("{} bits differ from {} bits rounded", prec, prec + more);
    }
    if (prec >= 53 && std::abs(high->to_double() - c.value) > 2e-15 * c.value) {
        return std::format("{} and not {}", high->to_double(), c.value);
    }
    return fuzz::pass();
}

// x^2 - x - 1 and s^2 - 2 vanish to the last bits of the precision.
auto equations(std::int64_t prec) -> fuzz::Verdict {
    const auto phi = golden_ratio(prec);
    const auto root = sqrt2(prec);
    const auto one = BigFloat::from_i64(1, prec);
    const auto two = BigFloat::from_i64(2, prec);
    if (!phi || !root || !one || !two) {
        return "refused";
    }
    const auto first = phi->multiply(*phi, prec)
                           .and_then([&](const BigFloat& x) { return x.subtract(*phi, prec); })
                           .and_then([&](const BigFloat& x) { return x.subtract(*one, prec); });
    const auto second = root->multiply(*root, prec)
                            .and_then([&](const BigFloat& x) { return x.subtract(*two, prec); });
    const double allowed = std::ldexp(1.0, static_cast<int>(4 - prec));
    if (!first || !second || std::abs(first->to_double()) > allowed ||
        std::abs(second->to_double()) > allowed) {
        return "the equation is not satisfied";
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    // Precisions that must be answered at once, with a value or a refusal.
    const auto precisions = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<std::int64_t>::min(), -1, 0, 1, 2, 3, 24, 53, 113, 1000, 65537,
        std::int64_t{1} << 20, std::numeric_limits<std::int64_t>::max() - 1,
        std::numeric_limits<std::int64_t>::max()});
    return fuzz::Suite("fuzz: nimblecas.constants", 60)
        .function("e", [](std::int64_t p) { return e(p); }, precisions)
        .function("pi", [](std::int64_t p) { return pi(p); }, precisions)
        .function("ln2", [](std::int64_t p) { return ln2(p); }, precisions)
        .function("ln10", [](std::int64_t p) { return ln10(p); }, precisions)
        .function("sqrt2", [](std::int64_t p) { return sqrt2(p); }, precisions)
        .function("golden_ratio", [](std::int64_t p) { return golden_ratio(p); }, precisions)
        .function("catalan_constant", [](std::int64_t p) { return catalan_constant(p); }, precisions)
        .function("euler_mascheroni", [](std::int64_t p) { return euler_mascheroni(p); },
                  precisions)
        .law("rounds", rounds, fuzz::integers(0, 7), fuzz::integers(1, 300),
             fuzz::integers(40, 120))
        .law("equations", equations, fuzz::integers(2, 600))
        .run();
}
