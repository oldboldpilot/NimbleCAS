// Small finite fields with tables.
// @author Olumuyiwa Oluwasanmi

module nimblecas.table_field;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.finite_field;

namespace nimblecas::gf {

namespace {

// q = p^n for a prime p, if there is one.
auto prime_power(std::uint64_t q) -> std::optional<std::pair<std::uint64_t, std::size_t>> {
    if (q < 2) {
        return std::nullopt;
    }
    std::uint64_t p = 2;
    while (p * p <= q && q % p != 0) {
        ++p;
    }
    if (q % p != 0) {
        return std::pair{q, std::size_t{1}};
    }
    std::size_t n = 0;
    for (; q % p == 0; q /= p) {
        ++n;
    }
    return q == 1 ? std::optional{std::pair{p, n}} : std::nullopt;
}

}  // namespace

auto TableField::make(std::uint64_t q) -> Result<TableField> {
    if (q > 65536) {
        return make_error<TableField>(MathError::overflow);
    }
    const auto parts = prime_power(q);
    if (!parts) {
        return make_error<TableField>(MathError::domain_error);
    }
    const auto [p, n] = *parts;
    return Field::extension(p, n).and_then([&](const Field& field) {
        return field.primitive_element().and_then([&](const Element& g) {
            TableField out;
            out.q_ = static_cast<std::uint32_t>(q);
            out.p_ = static_cast<std::uint32_t>(p);
            out.n_ = static_cast<std::uint32_t>(n);
            out.logarithms_.resize(q);
            out.modulus_.assign_range(field.modulus() | std::views::transform([](std::uint64_t c) { return static_cast<std::uint32_t>(c); }));
            Result<Element> x = field.one();
            for (std::uint32_t e = 0; x && e + 1 < q; ++e) {
                const auto number = std::ranges::fold_right(*x, std::uint64_t{0}, [&](std::uint64_t c, std::uint64_t sum) { return sum * p + c; });
                out.powers_.push_back(static_cast<std::uint32_t>(number));
                out.logarithms_.at(number) = e;
                x = field.multiply(*x, g);
            }
            out.minus_one_ = p == 2 ? 0 : (out.q_ - 1) / 2;
            return x.transform([&](const Element&) { return out; });
        });
    });
}

auto TableField::add(std::uint32_t a, std::uint32_t b) const -> std::uint32_t {
    a %= q_;
    b %= q_;
    if (p_ == 2) {
        return a ^ b;
    }
    // The digits in base p are added without carries.
    std::uint32_t sum = 0;
    for (std::uint32_t place = 1; a != 0 || b != 0; place *= p_) {
        sum += (a % p_ + b % p_) % p_ * place;
        a /= p_;
        b /= p_;
    }
    return sum;
}
auto TableField::negate(std::uint32_t a) const -> std::uint32_t { return multiply(a, powers_.at(minus_one_)); }
auto TableField::multiply(std::uint32_t a, std::uint32_t b) const -> std::uint32_t {
    a %= q_;
    b %= q_;
    return a == 0 || b == 0 ? 0 : powers_[(logarithms_[a] + logarithms_[b]) % (q_ - 1)];
}
auto TableField::inverse(std::uint32_t a) const -> Result<std::uint32_t> { return power(a, -1); }
auto TableField::power(std::uint32_t a, std::int64_t e) const -> Result<std::uint32_t> {
    a %= q_;
    if (e == 0) {
        return 1U;
    }
    if (a == 0) {
        return e > 0 ? Result<std::uint32_t>{0U} : make_error<std::uint32_t>(MathError::division_by_zero);
    }
    return exponential(static_cast<std::int64_t>(logarithms_[a]) * (e % (q_ - std::int64_t{1})));
}
auto TableField::exponential(std::int64_t e) const -> std::uint32_t {
    const std::int64_t period = q_ - std::int64_t{1};
    return powers_.at(static_cast<std::size_t>((e % period + period) % period));
}
auto TableField::logarithm(std::uint32_t a) const -> Result<std::uint32_t> {
    return a % q_ == 0 ? make_error<std::uint32_t>(MathError::domain_error) : Result<std::uint32_t>{logarithms_.at(a % q_)};
}

auto TableField::embedding_of(const TableField& smaller) const -> Result<std::vector<std::uint32_t>> {
    using Numbers = std::vector<std::uint32_t>;
    if (smaller.p_ != p_ || n_ % smaller.n_ != 0) {
        return make_error<Numbers>(MathError::domain_error);
    }
    const auto value_at = [&](const Numbers& digits, std::uint32_t x) {
        return std::ranges::fold_right(digits, std::uint32_t{0}, [&](std::uint32_t c, std::uint32_t sum) { return add(multiply(sum, x), c); });
    };
    // The class of the variable goes to a root of its modulus: 0 if that is x, for a prime field, and
    // otherwise a power of the generator of the subfield.
    std::uint32_t root = 0;
    for (std::int64_t e = 0; value_at(smaller.modulus_, root) != 0; ++e) {
        root = exponential(e * ((q_ - 1) / (smaller.q_ - 1)));
    }
    Numbers out;
    for (std::uint32_t i = 0; i < smaller.q_; ++i) {
        Numbers digits;
        for (std::uint32_t rest = i; rest != 0; rest /= p_) {
            digits.push_back(rest % p_);
        }
        out.push_back(value_at(digits, root));
    }
    return out;
}

}  // namespace nimblecas::gf
