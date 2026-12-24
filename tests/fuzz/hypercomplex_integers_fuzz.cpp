// Fuzz tests for nimblecas.hypercomplex_integers (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Rings are closed under sum and product; a nearest integer is no farther than its neighbours; quotient and
// remainder add up and the remainder is small; a common divisor divides, and has the norm that an independent
// search in the ideal gives; factors multiply to the element; sums of squares multiply.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.fuzz;
import nimblecas.hypercomplex_integers;

using namespace nimblecas;

namespace {

using E = CayleyDickson<BigRational>;
using enum IntegerRing;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto fraction(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto half() -> BigRational { return fraction(1, 2); }

struct Case {
    IntegerRing ring = gaussian;
    E a;  // integers of the ring
    E b;
    E x;  // any element of its algebra
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("[ring {}: {} | {} | {}]", static_cast<int>(ring), a.to_string(), b.to_string(), x.to_string());
    }
};
auto cases(std::vector<IntegerRing> rings, std::int64_t size) -> fuzz::Domain<Case> {
    return {.draw = [=](fuzz::Source& s) {
        const std::size_t which = s.below(rings.size());
        const IntegerRing ring = rings[which];
        const auto basis = integral_basis(ring).value_or(std::vector<E>{});
        const auto draw = [&] {
            E sum = basis.front().scale(BigRational{}).value_or(E{});
            for (const E& e : basis) {
                const auto k = static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(2 * size + 1))) - size;
                sum = e.scale(whole(k)).and_then([&](const E& t) { return sum.add(t); }).value_or(E{});
            }
            return sum;
        };
        E a = draw();
        E b = draw();
        std::vector<BigRational> c(basis.size());
        std::ranges::generate(c, [&] {
            const auto numerator = static_cast<std::int64_t>(s.below(41)) - 20;
            const auto denominator = static_cast<std::int64_t>(s.below(8)) + 1;
            return fraction(numerator, denominator);
        });
        E x = E::make(basis.front().algebra(), std::move(c)).value_or(E{});
        return Case{ring, std::move(a), std::move(b), std::move(x)};
    }};
}
const std::vector<IntegerRing> kAll{gaussian, lipschitz, hurwitz, gravesian, octavian};
const std::vector<IntegerRing> kEuclidean{gaussian, hurwitz, octavian};

auto norm(const E& x) -> BigRational { return x.norm_squared().value_or(whole(-1)); }

auto closed(const Case& c) -> fuzz::Verdict {
    for (const auto& v : {c.a.add(c.b), c.a.subtract(c.b), c.a.multiply(c.b), c.b.multiply(c.a), c.a.conjugate()}) {
        if (v.and_then([&](const E& e) { return is_integral(c.ring, e); }) != true) {
            return "not closed";
        }
    }
    // Norm and trace of an integer are whole.
    if (is_integral(c.ring, c.x) == true && !(norm(c.x).is_integer() && c.x.trace().transform(&BigRational::is_integer) == true)) {
        return "an integer whose norm or trace is not whole";
    }
    const auto quotient = c.a.scale(half());
    return holds(quotient.and_then([&](const E& e) { return is_integral(c.ring, e); }) ==
                     quotient.and_then([&](const E& e) { return nearest_integer(c.ring, e); }).transform([&](const E& e) { return e == quotient; }),
                 "a / 2 is an integer exactly when it is the nearest one");
}

auto nearest(const Case& c) -> fuzz::Verdict {
    const auto q = nearest_integer(c.ring, c.x);
    if (q.and_then([&](const E& e) { return is_integral(c.ring, e); }) != true) {
        return "not an integer";
    }
    const auto distance = [&](const E& e) { return c.x.subtract(e).transform(norm).value_or(whole(-1)); };
    const BigRational least = q.transform(distance).value_or(whole(1000));
    const std::array<BigRational, 5> bounds{half(), whole(1), half(), whole(2), half()};
    if (least > bounds[static_cast<std::size_t>(c.ring)]) {
        return "too far";
    }
    // No neighbour at a unit is nearer; in the lattices D4 and E8 of the hurwitz and octavian integers that proves it the nearest.
    return integers_of_norm(c.ring, 1).transform([&](const std::vector<E>& units) {
        return holds(std::ranges::all_of(units, [&](const E& u) { return q.and_then([&](const E& e) { return e.add(u); }).transform(distance).value_or(BigRational{}) >= least; }),
                     "a neighbour is nearer");
    }).value_or("no units");
}

auto division(const Case& c, bool right) -> fuzz::Verdict {
    const DivisorSide side = right ? DivisorSide::right : DivisorSide::left;
    const auto d = divide_integers(c.ring, c.a, c.b, side);
    if (c.b.is_zero()) {
        return holds(d == std::unexpected(MathError::division_by_zero) || !d.has_value(), "divided by 0");
    }
    if (!d) {
        return holds(c.ring == lipschitz || c.ring == gravesian, "no division in a Euclidean ring");
    }
    return d.transform([&](const IntegerDivision& v) -> fuzz::Verdict {
        const auto back = (right ? v.quotient.multiply(c.b) : c.b.multiply(v.quotient)).and_then([&](const E& p) { return p.add(v.remainder); });
        if (back != c.a || is_integral(c.ring, v.quotient) != true || is_integral(c.ring, v.remainder) != true) {
            return "a != q b + r";
        }
        const bool euclidean = std::ranges::contains(kEuclidean, c.ring);
        return holds(norm(v.remainder) < norm(c.b) && (!euclidean || norm(v.remainder).add(norm(v.remainder)) <= norm(c.b)), "a large remainder");
    }).value_or("no division");
}

auto divisors(const Case& c, bool right) -> fuzz::Verdict {
    const DivisorSide side = right ? DivisorSide::right : DivisorSide::left;
    const auto d = greatest_common_divisor(c.ring, c.a, c.b, side);
    if (c.a.is_zero() && c.b.is_zero()) {
        return holds(d.transform(&E::is_zero) == true, "gcd(0, 0)");
    }
    const auto divides = [&](const E& e, const E& v) {
        return (right ? v.divide_right(e) : v.divide_left(e)).and_then([&](const E& q) { return is_integral(c.ring, q); }) == true;
    };
    return d.transform([&](const E& e) -> fuzz::Verdict {
        if (!divides(e, c.a) || !divides(e, c.b)) {
            return "does not divide";
        }
        // Greatest: b is the greatest common divisor of a b and b, and that of a + b and b is that of a and b.
        const auto twice = right ? greatest_common_divisor(c.ring, c.a.multiply(c.b).value_or(E{}), c.b, side) : greatest_common_divisor(c.ring, c.b.multiply(c.a).value_or(E{}), c.b, side);
        if (!c.b.is_zero() && twice.transform(norm) != norm(c.b)) {
            return "gcd(a b, b) is not b";
        }
        const auto next = c.a.add(c.b).and_then([&](const E& s) { return greatest_common_divisor(c.ring, s, c.b, side); });
        return holds(next.transform(norm) == norm(e), "gcd(a + b, b) has another norm");
    }).value_or("no divisor");
}

auto factors(const Case& c) -> fuzz::Verdict {
    const auto f = factor_hurwitz(c.a);
    if (c.a.is_zero()) {
        return holds(!f.has_value(), "factors of 0");
    }
    return f.transform([&](const HurwitzFactors& v) -> fuzz::Verdict {
        Result<E> product = E::scalar(c.a.algebra(), whole(1));
        BigInt last = BigInt::from_i64(2);
        for (const E& p : v.primes) {
            const BigRational n = norm(p);
            if (is_integral(hurwitz, p) != true || !n.is_integer() || n.numerator() < last) {
                return "a factor is no integer or out of order";
            }
            for (std::int64_t k = 2; k * k <= n.numerator().to_i64().value_or(4); ++k) {
                if (n.numerator().mod(BigInt::from_i64(k)).transform(&BigInt::is_zero) == true) {
                    return "a norm is no prime";
                }
            }
            last = n.numerator();
            product = product.and_then([&](const E& done) { return done.multiply(p); });
        }
        return holds(product.and_then([&](const E& p) { return p.multiply(v.unit); }) == c.a && norm(v.unit) == whole(1) && is_integral(hurwitz, v.unit) == true, "the product");
    }).value_or("no factors");
}

auto representations(std::int64_t pick, std::int64_t n) -> fuzz::Verdict {
    const IntegerRing ring = kAll[static_cast<std::size_t>(pick)];
    const auto all = integers_of_norm(ring, n);
    if (!all) {
        return fuzz::skip();
    }
    // The sum over divisors d of n of f(d).
    const auto over_divisors = [&](const auto& f) {
        std::int64_t sum = 0;
        for (std::int64_t d = 1; d <= n; ++d) {
            sum += n % d == 0 ? f(d) : 0;
        }
        return static_cast<std::size_t>(sum);
    };
    const std::size_t expected = n == 0             ? 1
                                 : ring == gaussian ? 4 * over_divisors([](std::int64_t d) { return d % 2 == 0 ? 0 : (d % 4 == 1 ? 1 : -1); })
                                 : ring == lipschitz ? 8 * over_divisors([](std::int64_t d) { return d % 4 == 0 ? 0 : d; })
                                 : ring == hurwitz   ? 24 * over_divisors([](std::int64_t d) { return d % 2 == 0 ? 0 : d; })
                                 : ring == octavian  ? 240 * over_divisors([](std::int64_t d) { return d * d * d; })
                                                     : 16 * over_divisors([&](std::int64_t d) { return (n + d) % 2 == 0 ? d * d * d : -d * d * d; });
    return all.transform([&](const std::vector<E>& v) {
        return holds(v.size() == expected && std::ranges::all_of(v, [&](const E& e) { return norm(e) == whole(n) && is_integral(ring, e) == true; }), "the number of representations");
    }).value_or("no answer");
}

auto squares(std::int64_t n, const std::vector<std::int64_t>& p, const std::vector<std::int64_t>& q) -> fuzz::Verdict {
    const auto formula = square_formula(n);
    return zip_results(formula, hurwitz_radon_number(n), has_square_identity(n)).transform([&](const auto& parts) -> fuzz::Verdict {
        const auto& [matrices, r, identity] = parts;
        if (static_cast<std::int64_t>(matrices.size()) != r || identity != (r == n) || !is_square_formula(matrices)) {
            return "the formula";
        }
        const auto taken = [](const std::vector<std::int64_t>& v, std::int64_t count) {
            std::vector<BigRational> out;
            for (std::int64_t i = 0; i < count; ++i) {
                const std::size_t place = static_cast<std::size_t>(i) % v.size();
                out.push_back(fraction(v[place] + i % 3, 1 + i % 2));
            }
            return out;
        };
        const auto sum = [](const std::vector<BigRational>& v) { return std::ranges::fold_left(v, BigRational{}, [](const BigRational& s, const BigRational& a) { return s.add(a.multiply(a)); }); };
        const auto x = taken(p, r);
        const auto y = taken(q, n);
        if (apply_square_formula(matrices, x, y).transform(sum) != sum(x).multiply(sum(y))) {
            return "the squares of z do not add up";
        }
        // One matrix changed is no formula.
        auto spoilt = matrices;
        spoilt.back() = spoilt.back().scale(whole(2)).value_or(spoilt.back());
        return holds(!is_square_formula(spoilt), "2 A is accepted");
    }).value_or("no formula");
}

}  // namespace

auto main() -> int {
    const auto coin = fuzz::Arbitrary<bool>::make();
    const auto entries = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 8);
    return fuzz::Suite("nimblecas.hypercomplex_integers", 200)
        .law("is_integral", closed, cases(kAll, 6))
        .law("integral_basis", closed, cases(kAll, 1))
        .law("nearest_integer", nearest, cases(kAll, 1))
        .law("divide_integers", division, cases(kAll, 9), coin)
        .law("greatest_common_divisor", divisors, cases({gaussian, hurwitz}, 9), coin)
        .law("factor_hurwitz", factors, cases({hurwitz}, 12))
        .law("integers_of_norm", representations, fuzz::integers(0, 4), fuzz::integers(0, 4))
        .law("integers_of_norm_large", representations, fuzz::integers(0, 2), fuzz::integers(0, 40))
        .law("square_formula", squares, fuzz::integers(1, 24), entries, entries)
        .law("is_square_formula", squares, fuzz::integers(1, 16), entries, entries)
        .law("apply_square_formula", squares, fuzz::integers(1, 24), entries, entries)
        .function("hurwitz_radon_number", hurwitz_radon_number)
        .function("has_square_identity", has_square_identity)
        .run();
}
