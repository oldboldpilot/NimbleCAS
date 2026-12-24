// Classical orthogonal polynomials -- implementation unit.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orthopoly;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;

namespace nimblecas {
namespace {

constexpr std::int64_t kLastOrder = 72;

// (k+1)-th step: p_{k+1} = ((a x + b) p_k - c p_{k-1}) / d.
struct Step {
    std::int64_t a;
    std::int64_t b;
    std::int64_t c;
    std::int64_t d;
};

// p_1 = slope x + shift.
template <class Rule>
[[nodiscard]] auto family(std::int64_t n, std::int64_t slope, std::int64_t shift, Rule rule)
    -> Result<RationalPoly> {
    if (n < 0) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    if (n > kLastOrder) {
        return make_error<RationalPoly>(MathError::overflow);
    }
    const auto integer = [](std::int64_t v) { return BigRational::from_int(v); };
    BigRationalPoly previous = BigRationalPoly::constant(integer(1));
    if (n == 0) {
        return to_ratpoly(previous);
    }
    BigRationalPoly current = BigRationalPoly::from_coeffs({integer(shift), integer(slope)});
    return try_for_each(std::views::iota(std::int64_t{1}, std::max<std::int64_t>(1, n)), [&](std::int64_t k) -> Result<void> {
        const Step step = rule(k);
        return integer(step.d).reciprocal().transform([&](const auto& inverse) {
            BigRationalPoly next =
                BigRationalPoly::from_coeffs({integer(step.b), integer(step.a)})
                    .multiply(current)
                    .subtract(previous.scale(integer(step.c)))
                    .scale(inverse);
            previous = std::exchange(current, std::move(next));
        });
    }).and_then([&]() -> Result<RationalPoly> { return to_ratpoly(current); });
}

}  // namespace

auto chebyshev_t(std::int64_t n) -> Result<RationalPoly> {
    return family(n, 1, 0, [](std::int64_t) { return Step{2, 0, 1, 1}; });
}

auto chebyshev_u(std::int64_t n) -> Result<RationalPoly> {
    return family(n, 2, 0, [](std::int64_t) { return Step{2, 0, 1, 1}; });
}

auto legendre(std::int64_t n) -> Result<RationalPoly> {
    return family(n, 1, 0, [](std::int64_t k) { return Step{2 * k + 1, 0, k, k + 1}; });
}

auto laguerre(std::int64_t n) -> Result<RationalPoly> {
    return family(n, -1, 1, [](std::int64_t k) { return Step{-1, 2 * k + 1, k, k + 1}; });
}

auto hermite_phys(std::int64_t n) -> Result<RationalPoly> {
    return family(n, 2, 0, [](std::int64_t k) { return Step{2, 0, 2 * k, 1}; });
}

auto hermite_prob(std::int64_t n) -> Result<RationalPoly> {
    return family(n, 1, 0, [](std::int64_t k) { return Step{1, 0, k, 1}; });
}

}  // namespace nimblecas
