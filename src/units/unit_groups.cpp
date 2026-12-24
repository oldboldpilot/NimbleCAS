// NimbleCAS units of measurement: products of powers with a given dimension.
// @author Olumuyiwa Oluwasanmi

module nimblecas.units;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.rational_null_space;
import nimblecas.ratpoly.rational;

namespace nimblecas::units {
namespace {

using Exponents = std::vector<BigRational>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto good_count(std::span<const Dimension> variables) -> Result<void> { return require(!variables.empty() && variables.size() <= 100); }

// The null vectors of the table of the powers, one row for each base unit.
auto null_vectors(std::span<const Dimension> variables) -> Result<std::vector<Exponents>> {
    std::map<std::string, SparseRow> rows;
    return try_for_each(std::views::iota(std::size_t{0}, variables.size()), [&](std::size_t column) {
               return try_for_each(variables[column], [&](const auto& entry) {
                   const Rational& p = entry.second;
                   return BigRational::make(BigInt::from_i64(p.numerator()), BigInt::from_i64(p.denominator())).transform([&](const BigRational& value) {
                       if (!value.is_zero()) {
                           rows[entry.first].emplace(column, value);
                       }
                   });
               });
           })
        .and_then([&] { return rational_null_space({std::from_range, rows | std::views::values}, variables.size()); });
}
// The multiple with integers that have no common divisor, and a positive leading one.
auto primitive(const Exponents& v) -> Result<std::vector<BigInt>> {
    BigRational scale = BigRational::from_int(1);
    for (const BigRational& x : v) {
        scale = scale.multiply(BigRational::from_bigint(x.multiply(scale).denominator()));
    }
    BigInt divisor;
    for (const BigRational& x : v) {
        divisor = BigInt::gcd(divisor, x.multiply(scale).numerator());
    }
    const auto lead = std::ranges::find_if(v, [](const BigRational& x) { return !x.is_zero(); });
    return require(lead != v.end())
        .and_then([&] { return (lead->sign() < 0 ? scale.negate() : scale).divide(BigRational::from_bigint(divisor)); })
        .transform([&](const BigRational& f) { return v | std::views::transform([&](const BigRational& x) { return x.multiply(f).numerator(); }) | std::ranges::to<std::vector<BigInt>>(); });
}

}  // namespace

auto independent_groups(std::span<const Dimension> variables) -> Result<std::vector<std::vector<BigInt>>> {
    return good_count(variables).and_then([&] { return null_vectors(variables); }).and_then([](const auto& basis) { return try_transform(basis, primitive); });
}
auto product_exponents(const Dimension& target, std::span<const Dimension> variables) -> Result<Exponents> {
    // With the target as the last column, a null vector with the entry e there gives the exponents -v_i / e.
    std::vector<Dimension> all(std::from_range, variables);
    all.push_back(target);
    return good_count(variables).and_then([&] { return null_vectors(all); }).and_then([](const std::vector<Exponents>& basis) {
        const auto it = std::ranges::find_if(basis, [](const Exponents& v) { return !v.back().is_zero(); });
        return require(it != basis.end())
            .and_then([&] { return require(basis.size() == 1, MathError::undefined_value); })
            .and_then([&] { return it->back().negate().reciprocal(); })
            .transform([&](const BigRational& f) { return *it | std::views::take(it->size() - 1) | std::views::transform([&](const BigRational& x) { return x.multiply(f); }) | std::ranges::to<Exponents>(); });
    });
}

}  // namespace nimblecas::units
