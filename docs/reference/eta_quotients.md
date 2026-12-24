# `nimblecas.eta_quotients` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/eta_quotients/eta_quotients.cppm`

Eta quotients as modular forms: products of eta(d z)^r_d for d \| N with exponents r_d. Computes weight, level, character, orders at cusps, q-expansions, and proves or disproves linear relations between them. Depends on [`core`](core.md), [`bigint`](bigint.md), [`bigrational`](bigrational.md), [`q_products`](q_products.md).

```cpp
import nimblecas.eta_quotients;
```

## What is exact

All q-expansions are exact `BigInt` coefficients. Weight, leading power, and cusp orders are exact `BigRational` values. The eta quotient eta(z) = q^(1/24) (1 - q)(1 - q^2)(1 - q^3)..., where q = e^(2 pi i z).

## Conventions

An eta quotient is a product of eta(d z)^r_d indexed by divisors d of a level N. The weight is the sum of r_d / 2. The leading power (order at infinity) is the sum of d r_d / 24. Level and character are computed by the theorem of Gordon, Hughes, Newman, and Ligozat. The character is the Kronecker symbol when non-trivial. At the cusps c / d of Gamma_0(level), the width is a divisor of the level and the order is the same for all cusps with the same denominator.

## API

| Name | Type and meaning |
| :--- | :--- |
| `EtaQuotient::kMaxLevel` | `std::int64_t` constant; 1'000'000 |
| `EtaQuotient::kMaxExponent` | `std::int64_t` constant; 1'000'000 |
| `EtaQuotient()` | constructor; the constant 1 |
| `EtaQuotient::make(exponents)` | Result\<EtaQuotient\>; from a map of d to r_d; domain_error if d < 1 or outside the limits |
| `exponents()` | const std::map\<std::int64_t, std::int64_t\>&; the map of d to r_d |
| `to_string()` | std::string; human-readable form like "eta(2z)^5 eta(z)^-2" |
| `weight()` | BigRational; the sum of r_d / 2 |
| `leading_power()` | BigRational; the sum of d r_d / 24, the exponent of the first nonzero q term |
| `series(terms)` | Result\<QSeries\>; the expansion divided by q^leading_power, starting with 1 |
| `multiply(o)` | Result\<EtaQuotient\>; this · o |
| `pow(exponent)` | Result\<EtaQuotient\>; this raised to exponent; domain_error for exponent above 1'000'000 |
| `rescaled(m)` | Result\<EtaQuotient\>; f(m z) for m >= 1 |
| `eta_level(f)` | Result\<EtaLevel\>; level and discriminant; domain_error if weight is not a whole number, or if powers of q in the expansion are not whole |
| `EtaLevel::level` | `std::int64_t` |
| `EtaLevel::discriminant` | `BigInt`; D without square factors (1 for trivial character) |
| `eta_cusps(f, level)` | Result\<std::vector<EtaCusps>\>; cusps of Gamma_0(level) grouped by denominator; domain_error if level > 10^9 or is not a multiple of all d with r_d != 0 |
| `EtaCusps::denominator` | `std::int64_t`; d in cusps c / d |
| `EtaCusps::count` | `std::int64_t`; number of such cusps |
| `EtaCusps::width` | `std::int64_t`; the width of each cusp in this group |
| `EtaCusps::order` | `BigRational`; the order in the local parameter q^(1 / width) |
| `is_holomorphic(f)` | bool; no pole at any cusp |
| `is_cuspidal(f)` | bool; zero at every cusp |
| `gamma0_index(level)` | Result\<BigInt\>; the index of Gamma_0(level) in SL_2(Z); domain_error if outside 1 .. 10^9 |
| `fricke_image(f, level)` | Result\<EtaFricke\>; the image under f(z) ↦ f(-1 / (level z)); domain_error unless level is a multiple of all d with r_d != 0 |
| `EtaFricke::image` | `EtaQuotient` |
| `EtaFricke::square` | `BigRational`; the value of sqrt(square) in the transformation formula |
| `eta_relation(terms)` | Result\<EtaRelation\>; whether sum of c_i f_i = 0; domain_error if no level exists; not_implemented if more than 10000 coefficients would be compared |
| `EtaRelation::holds` | `bool` |
| `EtaRelation::coefficients` | `std::int64_t`; number of coefficients compared |
| `EtaTerm::coefficient` | `BigRational` |
| `EtaTerm::quotient` | `EtaQuotient` |
| `holomorphic_eta_quotients(level, weight, trivial_character)` | Result\<std::vector<EtaQuotient>\>; all holomorphic modular forms with the given parameters; domain_error if level or weight < 1; not_implemented if level > 1000 and more than 5 million cases would be examined |
| `eta_quotient_value(f, z)` | Result\<complex\<double\>\>; the value of f at z in the upper half plane, by dedekind_eta; overflow out of range |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | d < 1 or outside kMaxLevel / kMaxExponent in `make`; weight not a whole number, or powers of q not whole in `eta_level`; level > 10^9 or not a multiple of all d with r_d != 0 in `eta_cusps`; exponent above 1'000'000 in `pow`; level not a multiple of all d with r_d != 0 in `fricke_image`; no level exists for `eta_relation` or level < 1 or weight < 1 in `holomorphic_eta_quotients` |
| `not_implemented` | Level > 1000 with more than 5 million cases in `holomorphic_eta_quotients`; more than 10000 coefficients to compare in `eta_relation`; errors from `q_products::power_product_series` |

## Example

```cpp
// The discriminant eta(z)^24: weight 12, level 1, and the start of the tau function of Ramanujan.
const auto tau = EtaQuotient::make({{1, 24}}).and_then([](const EtaQuotient& delta) {
    return delta.series(5);
});
// tau holds {1, -24, 252, -1472, 4830}.
```
