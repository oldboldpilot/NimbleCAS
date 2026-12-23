// Fuzz tests for nimblecas.table_field (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Compared with nimblecas.finite_field, element by element; the numbers may be any at all.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.finite_field;
import nimblecas.fuzz;
import nimblecas.table_field;

using namespace nimblecas;
using nimblecas::gf::TableField;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto number(i64 x) -> std::uint32_t { return static_cast<std::uint32_t>(x); }

auto agrees(i64 q, i64 x, i64 y, i64 e) -> fuzz::Verdict {
    const auto small = TableField::make(static_cast<std::uint64_t>(q));
    const auto a = number(x);
    const auto b = number(y);
    const auto field = gf::Field::extension(small->characteristic(), small->degree());
    const auto element = [&](std::uint32_t i) { return *field->from_index(BigInt::from_u64(i % static_cast<std::uint64_t>(q))); };
    const auto is = [&](std::uint32_t i, const Result<gf::Element>& want) { return want.has_value() && i < q && element(i) == *want; };
    if (field->order() != BigInt::from_i64(q) || small->order() != q) {
        return "order";
    }
    if (!is(small->add(a, b), field->add(element(a), element(b))) || !is(small->subtract(a, b), field->subtract(element(a), element(b))) || !is(small->negate(a), field->negate(element(a)))) {
        return "sums";
    }
    if (!is(small->multiply(a, b), field->multiply(element(a), element(b)))) {
        return "product";
    }
    const auto power = small->power(a, e);
    const auto inverse = small->inverse(a);
    if (a % q == 0) {
        return holds(!inverse && power.has_value() == (e >= 0) && !small->logarithm(a) && (e < 0 || power == (e == 0 ? 1U : 0U)), "powers of 0");
    }
    return holds(is(*inverse, field->inverse(element(a))) && is(*power, field->power(element(a), BigInt::from_i64(e))) && small->exponential(static_cast<i64>(*small->logarithm(a))) == a % q &&
                     is(small->exponential(e), field->power(element(small->exponential(1)), BigInt::from_i64(e))) && *small->logarithm(a) + 1 < q, "powers");
}
auto embeds(i64 q, i64 n, i64 x, i64 y) -> fuzz::Verdict {
    const auto small = TableField::make(static_cast<std::uint64_t>(q));
    i64 order = 1;
    for (i64 i = 0; i < n; ++i) {
        order *= q;
    }
    const auto large = TableField::make(static_cast<std::uint64_t>(order));
    if (order > 65536) {
        return holds(!large, "accepted a large field");
    }
    const auto into = large->embedding_of(*small);
    const auto a = number(x) % small->order();
    const auto b = number(y) % small->order();
    const auto at = [&](std::uint32_t i) { return into->at(i); };
    return holds(into.has_value() && into->size() == small->order() && std::set<std::uint32_t>(into->begin(), into->end()).size() == small->order() && at(small->add(a, b)) == large->add(at(a), at(b)) &&
                     at(small->multiply(a, b)) == large->multiply(at(a), at(b)) && (n == 1 || !small->embedding_of(*large)), "not a homomorphism");
}
auto any_order(i64 q) -> fuzz::Verdict {
    const auto field = TableField::make(static_cast<std::uint64_t>(q));
    std::set<i64> primes;
    i64 rest = q;
    for (i64 d = 2; rest > 1 && q <= 65536; ++d) {
        for (; rest % d == 0; rest /= d) {
            primes.insert(d);
        }
    }
    return holds(field.has_value() == (q > 1 && q <= 65536 && primes.size() == 1), "which orders");
}

}  // namespace

auto main() -> int {
    const auto orders = fuzz::one_of(std::vector<i64>{2, 3, 4, 5, 7, 8, 9, 13, 16, 25, 27, 49, 64, 81, 121, 125, 128, 243, 251, 256});
    const auto any = fuzz::mixed(fuzz::integers(0, 300), fuzz::integers(0, 0xFFFFFFFFLL), 0.2);
    const auto exponent = fuzz::mixed(fuzz::integers(-300, 300), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.2);
    return fuzz::Suite("fuzz: nimblecas.table_field", 400)
        .law("TableField", agrees, orders, any, any, exponent)
        .law("embedding_of", embeds, fuzz::one_of(std::vector<i64>{2, 3, 4, 5, 8, 9, 16, 25, 27}), fuzz::integers(1, 4), any, any)
        .law("any_order", any_order, fuzz::mixed(fuzz::integers(0, 1000), fuzz::integers(-5, 70000), 0.3))
        .run();
}
