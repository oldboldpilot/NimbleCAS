// @author Olumuyiwa Oluwasanmi

module nimblecas.rsolve;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

constexpr std::int64_t max_index = 100000;
constexpr std::size_t max_total_order = 24;
constexpr std::int64_t max_shift = 100;
constexpr std::int64_t max_degree = 100;
// Budgets on the size of the exact numbers, so that no accepted call runs for minutes.
constexpr double max_integer_bits = 100000.0;  // one integer result
constexpr double max_bits = 20000.0;  // one fraction: reducing it costs a gcd of that size
constexpr double max_fraction_work = 5.0e8;  // steps * order * bits^2
constexpr std::int64_t max_factor_coefficient = 1'000'000'000'000;
constexpr std::int64_t max_factor_degree = 24;
constexpr std::int64_t max_candidates = 2'000'000;
constexpr std::int64_t max_root_scan = 100000;
constexpr std::int64_t first_prime = 1'000'000'007;
constexpr double max_total_bits = 1.0e7;   // all the terms of an iteration

[[nodiscard]] auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

[[nodiscard]] auto lcm(const BigInt& a, const BigInt& b) -> BigInt {
    return a.divide(BigInt::gcd(a, b)).value_or(a).multiply(b).abs();
}

[[nodiscard]] auto common_denominator(std::span<const BigRational> values) -> BigInt {
    auto d = BigInt::from_i64(1);
    for (const auto& v : values) {
        d = lcm(d, v.denominator());
    }
    return d;
}

// v * scale, known to be an integer.
[[nodiscard]] auto scaled(const BigRational& v, const BigInt& scale) -> BigInt {
    return v.numerator().multiply(scale.divide(v.denominator()).value_or(BigInt{}));
}

[[nodiscard]] auto to_i64(const BigInt& v) -> std::optional<std::int64_t> { return v.to_i64(); }

[[nodiscard]] auto to_exponent(const BigRational& v, std::int64_t bound)
    -> std::optional<std::int64_t> {
    if (!v.is_integer()) {
        return std::nullopt;
    }
    const auto i = to_i64(v.numerator());
    return i && *i >= 0 && *i <= bound ? i : std::nullopt;
}

[[nodiscard]] auto bits_of(const BigInt& v) -> double {
    // log2 10 per decimal digit; used on inputs only.
    return 3.33 * static_cast<double>(v.to_string().size());
}

// An estimate of the bits gained by each step of the recurrence.
[[nodiscard]] auto growth_bits(const LinearRecurrence& r) -> double {
    double size = 0.0;
    for (const auto& c : r.coefficients) {
        size += std::abs(c.to_double());
    }
    double bits = std::log2(std::max(1.0, size)) + bits_of(common_denominator(r.coefficients)) - 6.66;
    for (const auto& term : r.forcing) {
        bits += std::log2(std::max(1.0, std::abs(term.base.to_double()))) +
                bits_of(term.base.denominator()) - 3.33;
    }
    return std::isfinite(bits) ? std::max(bits, 0.01) : std::numeric_limits<double>::max();
}

[[nodiscard]] auto all_integers(std::span<const BigRational> values) -> bool {
    return std::ranges::all_of(values, [](const BigRational& v) { return v.is_integer(); });
}

[[nodiscard]] auto integral(const LinearRecurrence& r) -> bool {
    return all_integers(r.coefficients) && all_integers(r.initial) &&
           std::ranges::all_of(r.forcing, [](const ForcingTerm& f) {
               return f.base.is_integer() && all_integers(f.polynomial.coefficients());
           });
}

// Bits brought in once by the initial values and the forcing polynomials.
[[nodiscard]] auto start_bits(const LinearRecurrence& r) -> double {
    double bits = bits_of(common_denominator(r.initial));
    for (const auto& term : r.forcing) {
        bits += bits_of(common_denominator(term.polynomial.coefficients()));
    }
    return bits;
}

// Iterating fractions reduces one at every step, at a cost that grows with the square of its size.
[[nodiscard]] auto iteration_is_affordable(const LinearRecurrence& r, std::int64_t count) -> bool {
    const auto n = static_cast<double>(count);
    const auto size = n * growth_bits(r) + start_bits(r);
    const bool integers = integral(r);
    if (integers) {
        return size <= max_integer_bits && n * size <= 2.0 * max_total_bits;
    }
    const auto order = static_cast<double>(r.coefficients.size() + r.forcing.size());
    return size <= max_bits && n * order * size * size <= max_fraction_work;
}

[[nodiscard]] auto bit_limit(bool integers) -> double {
    return integers ? max_integer_bits : max_bits;
}

[[nodiscard]] auto forcing_at(std::span<const ForcingTerm> forcing, std::int64_t n)
    -> Result<BigRational> {
    BigRational total;
    for (const auto& term : forcing) {
        const auto value = term.polynomial.evaluate(integer(n));
        const auto power = term.base.pow(n);
        if (!value || !power) {
            return make_error<BigRational>(MathError::domain_error);
        }
        total = total.add(value->multiply(*power));
    }
    return total;
}

[[nodiscard]] auto well_formed(const LinearRecurrence& r) -> bool {
    return !r.coefficients.empty() && r.coefficients.size() == r.initial.size();
}

// x^k - c_0 x^(k-1) - ... - c_(k-1).
[[nodiscard]] auto characteristic(std::span<const BigRational> c) -> BigRationalPoly {
    std::vector<BigRational> low;
    low.reserve(c.size() + 1);
    for (const auto& v : c | std::views::reverse) {
        low.push_back(v.negate());
    }
    low.push_back(integer(1));
    return BigRationalPoly::from_coeffs(std::move(low));
}

// The homogeneous recurrence that the whole sequence satisfies: the characteristic polynomial
// times (x - base)^(degree + 1) for each forcing term. A zero base contributes nothing, because
// its term vanishes for every n >= 1.
struct Homogeneous {
    BigRationalPoly characteristic;
    std::vector<BigRational> initial;  // as many terms as the degree
};

[[nodiscard]] auto augment(const LinearRecurrence& r) -> Result<Homogeneous> {
    if (!well_formed(r)) {
        return make_error<Homogeneous>(MathError::domain_error);
    }
    std::size_t total = r.coefficients.size();
    for (const auto& term : r.forcing) {
        if (!term.polynomial.is_zero() && !term.base.is_zero()) {
            total += term.polynomial.coefficients().size();
        }
        if (total > max_total_order) {
            break;
        }
    }
    if (total > max_total_order) {
        return make_error<Homogeneous>(MathError::not_implemented);
    }
    auto chi = characteristic(r.coefficients);
    for (const auto& term : r.forcing) {
        if (term.polynomial.is_zero() || term.base.is_zero()) {
            continue;
        }
        const auto factor = BigRationalPoly::from_coeffs({term.base.negate(), integer(1)});
        for (std::size_t i = 0; i < term.polynomial.coefficients().size(); ++i) {
            chi = chi.multiply(factor);
        }
    }
    return linear_iterate(r, static_cast<std::int64_t>(total)).and_then([&](auto terms) -> Result<Homogeneous> { return Homogeneous{std::move(chi), std::move(terms)}; });
}

using IntPoly = std::vector<BigInt>;

// p * q modulo the monic x^k - w[0] - w[1] x - ... (w has k entries, low order first).
[[nodiscard]] auto multiply_mod(const IntPoly& p, const IntPoly& q, const IntPoly& w) -> IntPoly {
    const auto k = w.size();
    IntPoly product(p.size() + q.size() - 1);
    auto row = product.begin();
    for (const auto& a : p) {
        auto out = row;
        for (const auto& b : q) {
            *out = out->add(a.multiply(b));
            ++out;
        }
        ++row;
    }
    while (product.size() > k) {
        const auto top = std::move(product.back());
        product.pop_back();
        auto out = product.end() - static_cast<std::ptrdiff_t>(k);
        for (const auto& weight : w) {
            *out = out->add(top.multiply(weight));
            ++out;
        }
    }
    product.resize(k);
    return product;
}

// a_n of a homogeneous recurrence: with D the common denominator of the recurrence weights,
// b_n = E D^n a_n satisfies an integer recurrence, so no gcd is needed until the end.
[[nodiscard]] auto homogeneous_term(const Homogeneous& h, std::int64_t n) -> Result<BigRational> {
    const auto k = h.initial.size();
    if (n < static_cast<std::int64_t>(k)) {
        auto it = h.initial.begin();
        std::advance(it, n);
        return *it;
    }
    const auto coefficients = h.characteristic.coefficients();
    const auto d = common_denominator(coefficients);
    IntPoly weights;
    auto power = BigInt::from_i64(1);
    for (const auto& c : coefficients | std::views::reverse | std::views::drop(1)) {
        power = power.multiply(d);
        weights.push_back(scaled(c.negate(), d).multiply(power.divide(d).value_or(BigInt{})));
    }
    std::ranges::reverse(weights);

    IntPoly result(k);
    result.front() = BigInt::from_i64(1);
    IntPoly base(k);
    if (k == 1) {
        base.front() = weights.front();
    } else {
        *std::next(base.begin()) = BigInt::from_i64(1);
    }
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            result = multiply_mod(result, base, weights);
        }
        if (e > 1) {
            base = multiply_mod(base, base, weights);
        }
    }

    const auto e = common_denominator(h.initial);
    BigInt total;
    auto scale = BigInt::from_i64(1);
    auto r = result.begin();
    for (const auto& a : h.initial) {
        total = total.add(r->multiply(scaled(a, e).multiply(scale)));
        scale = scale.multiply(d);
        ++r;
    }
    return BigRational::make(std::move(total), e.multiply(d.pow(static_cast<std::uint64_t>(n))));
}

// ---- Q(sqrt d) -----------------------------------------------------------------------------

struct Surd {
    BigRational x;
    BigRational y;  // x + y sqrt(d)
};

[[nodiscard]] auto times(const Surd& a, const Surd& b, const BigRational& d) -> Surd {
    return {a.x.multiply(b.x).add(a.y.multiply(b.y).multiply(d)),
            a.x.multiply(b.y).add(a.y.multiply(b.x))};
}

// (u + v sqrt d)^n with the denominator of u and v taken out, so no gcd in the loop.
[[nodiscard]] auto surd_power(const BigRational& u, const BigRational& v, const BigRational& d,
                              std::int64_t n) -> Surd {
    const auto scale = lcm(u.denominator(), v.denominator());
    const auto radicand = d.numerator();
    auto bx = scaled(u, scale);
    auto by = scaled(v, scale);
    auto rx = BigInt::from_i64(1);
    BigInt ry;
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            auto x = rx.multiply(bx).add(ry.multiply(by).multiply(radicand));
            ry = rx.multiply(by).add(ry.multiply(bx));
            rx = std::move(x);
        }
        if (e > 1) {
            auto x = bx.multiply(bx).add(by.multiply(by).multiply(radicand));
            by = bx.multiply(by).multiply(BigInt::from_i64(2));
            bx = std::move(x);
        }
    }
    const auto den = scale.pow(static_cast<std::uint64_t>(n));
    return {BigRational::make(std::move(rx), den).value_or(BigRational{}),
            BigRational::make(std::move(ry), den).value_or(BigRational{})};
}

// Solve the square system rows * x = right-hand side (last entry of each row). nullopt when
// there is no solution; free unknowns are set to zero.
using Rows = std::vector<std::vector<BigRational>>;

[[nodiscard]] auto solve_rows(Rows rows, std::size_t unknowns)
    -> std::optional<std::vector<BigRational>> {
    std::vector<std::size_t> pivots;
    auto next = rows.begin();
    for (std::size_t column = 0; column < unknowns && next != rows.end(); ++column) {
        const auto pivot = std::find_if(next, rows.end(), [column](const auto& row) {
            return !row[column].is_zero();
        });
        if (pivot == rows.end()) {
            continue;
        }
        std::iter_swap(next, pivot);
        const auto inverse = (*next)[column].reciprocal().value_or(BigRational{});
        for (auto& v : *next) {
            v = v.multiply(inverse);
        }
        for (auto row = std::next(next); row != rows.end(); ++row) {
            if ((*row)[column].is_zero()) {
                continue;
            }
            const auto factor = (*row)[column];
            std::ranges::transform(*row, *next, row->begin(),
                                   [&factor](const BigRational& a, const BigRational& b) {
                                       return a.subtract(factor.multiply(b));
                                   });
        }
        pivots.push_back(column);
        ++next;
    }
    if (std::any_of(next, rows.end(), [](const auto& row) { return !row.back().is_zero(); })) {
        return std::nullopt;
    }
    std::vector<BigRational> solution(unknowns);
    auto row = next;
    for (const auto column : pivots | std::views::reverse) {
        --row;
        auto value = row->back();
        for (std::size_t j = column + 1; j < unknowns; ++j) {
            if (!solution[j].is_zero()) {
                value = value.subtract((*row)[j].multiply(solution[j]));
            }
        }
        solution[column] = std::move(value);
    }
    return solution;
}

// The largest s with s*s dividing n that trial division finds: every s up to 100000 for an n
// that fits int64, up to 1000 beyond that, where each BigInt division is much dearer.
[[nodiscard]] auto square_part(const BigInt& n) -> BigInt {
    auto s = BigInt::from_i64(1);
    if (auto small = to_i64(n)) {
        std::int64_t found = 1;
        for (std::int64_t p = 2; p <= 100000; ++p) {
            while (*small % (p * p) == 0) {
                *small /= p * p;
                found *= p;
            }
        }
        return BigInt::from_i64(found);
    }
    auto rest = n;
    for (std::int64_t p = 2; p <= 1000; ++p) {
        const auto prime_square = BigInt::from_i64(p * p);
        while (true) {
            const auto qr = rest.divmod(prime_square);
            if (!qr || !qr->second.is_zero()) {
                break;
            }
            rest = qr->first;
            s = s.multiply(BigInt::from_i64(p));
        }
    }
    return s;
}

[[nodiscard]] auto shift(const BigRationalPoly& p, std::int64_t h) -> BigRationalPoly {
    const auto step = BigRationalPoly::from_coeffs({integer(h), integer(1)});
    BigRationalPoly out;
    for (const auto& c : p.coefficients() | std::views::reverse) {
        out = out.multiply(step).add(BigRationalPoly::constant(c));
    }
    return out;
}

[[nodiscard]] auto exact_quotient(const BigRationalPoly& p, const BigRationalPoly& d)
    -> Result<BigRationalPoly> {
    return p.divide(d).and_then([&](auto qr) -> Result<BigRationalPoly> { return std::move(qr.quotient); });
}

// ---- arithmetic modulo a prime, to rule out common factors cheaply -------------------------

[[nodiscard]] auto residue(const BigInt& v, std::int64_t prime) -> std::int64_t {
    const auto r = v.mod(BigInt::from_i64(prime)).value_or(BigInt{});
    const auto value = to_i64(r).value_or(0);
    return value < 0 ? value + prime : value;
}

[[nodiscard]] auto invert_mod(std::int64_t a, std::int64_t prime) -> std::int64_t {
    std::int64_t out = 1;
    for (auto e = prime - 2; e != 0; e /= 2) {
        if (e % 2 != 0) {
            out = out * a % prime;
        }
        a = a * a % prime;
    }
    return out;
}

// The first prime after `from` (which is odd and near 10^9).
[[nodiscard]] auto next_prime(std::int64_t from) -> std::int64_t {
    const auto is_prime = [](std::int64_t n) {
        for (std::int64_t d = 3; d * d <= n; d += 2) {
            if (n % d == 0) {
                return false;
            }
        }
        return true;
    };
    do {
        from += 2;
    } while (!is_prime(from));
    return from;
}

// The coefficients of den * p, low order first, where den clears the denominators of p.
[[nodiscard]] auto integer_image(const BigRationalPoly& p) -> std::vector<BigInt> {
    const auto den = common_denominator(p.coefficients());
    std::vector<BigInt> out;
    for (const auto& c : p.coefficients()) {
        out.push_back(scaled(c, den));
    }
    return out;
}

// A prime that divides the leading coefficient of neither image, so that both keep their degree
// modulo it. Without that a common factor over Q can become a constant and be missed. A
// coefficient has finitely many prime factors, so the search ends.
[[nodiscard]] auto good_prime(const std::vector<BigInt>& a, const std::vector<BigInt>& b)
    -> std::int64_t {
    auto prime = first_prime;
    while (residue(a.back(), prime) == 0 || residue(b.back(), prime) == 0) {
        prime = next_prime(prime);
    }
    return prime;
}

using ModPoly = std::vector<std::int64_t>;  // low order first, no leading zero

[[nodiscard]] auto reduce(const std::vector<BigInt>& image, std::int64_t prime) -> ModPoly {
    ModPoly out;
    for (const auto& c : image) {
        out.push_back(residue(c, prime));
    }
    while (!out.empty() && out.back() == 0) {
        out.pop_back();
    }
    return out;
}

[[nodiscard]] auto gcd_degree(ModPoly a, ModPoly b, std::int64_t prime) -> std::ptrdiff_t {
    while (!b.empty()) {
        const auto inverse = invert_mod(b.back(), prime);
        while (a.size() >= b.size()) {
            const auto factor = a.back() * inverse % prime;
            auto out = a.end() - static_cast<std::ptrdiff_t>(b.size());
            for (const auto c : b) {
                *out = (*out - factor * c % prime + prime) % prime;
                ++out;
            }
            while (!a.empty() && a.back() == 0) {
                a.pop_back();
            }
        }
        std::swap(a, b);
    }
    return static_cast<std::ptrdiff_t>(a.size()) - 1;
}

[[nodiscard]] auto shift_mod(const ModPoly& p, std::int64_t h, std::int64_t prime) -> ModPoly {
    ModPoly out;
    for (const auto c : p | std::views::reverse) {
        out.insert(out.begin(), 0);  // out * x ...
        auto above = std::next(out.begin());
        for (auto it = out.begin(); above != out.end(); ++it, ++above) {
            *it = (*it + *above * h) % prime;  // ... + out * h
        }
        out.front() = (out.front() + c) % prime;
    }
    while (!out.empty() && out.back() == 0) {
        out.pop_back();
    }
    return out;
}

// Fujiwara's bound on the absolute value of the roots of p (degree >= 0).
[[nodiscard]] auto root_bound(const BigRationalPoly& p) -> double {
    const auto lead = p.leading_coefficient();
    double bound = 0.0;
    auto k = p.degree();
    for (const auto& c : p.coefficients() | std::views::take(p.degree())) {
        const auto ratio = c.divide(lead);
        const double size = ratio ? std::abs(ratio->to_double()) : 0.0;
        bound = std::max(bound, std::pow(size, 1.0 / static_cast<double>(k)));
        --k;
    }
    return std::isfinite(bound) ? 2.0 * bound : std::numeric_limits<double>::max();
}

// The non-negative integers h for which a(n) and b(n+h) may share a factor, ascending. Every h
// where they do is in the list.
[[nodiscard]] auto dispersion(const BigRationalPoly& a, const BigRationalPoly& b)
    -> Result<std::vector<std::int64_t>> {
    using Out = std::vector<std::int64_t>;
    Out out;
    if (a.degree() < 1 || b.degree() < 1) {
        return out;
    }
    const double limit = root_bound(a) + root_bound(b) + 1.0;
    if (!(limit <= static_cast<double>(max_root_scan))) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto a_image = integer_image(a);
    const auto b_image = integer_image(b);
    const auto prime = good_prime(a_image, b_image);
    const auto am = reduce(a_image, prime);
    const auto bm = reduce(b_image, prime);
    const auto work = static_cast<double>(a.degree()) * static_cast<double>(b.degree()) * limit;
    if (work > 3.0e7) {
        return make_error<Out>(MathError::not_implemented);
    }
    for (std::int64_t h = 0; h <= static_cast<std::int64_t>(limit); ++h) {
        if (gcd_degree(am, shift_mod(bm, h, prime), prime) > 0) {
            if (h > max_shift) {
                return make_error<Out>(MathError::not_implemented);
            }
            out.push_back(h);
        }
    }
    return out;
}

// ---- factors of degree 1 and 2 -------------------------------------------------------------

[[nodiscard]] auto positive_divisors(std::int64_t n) -> std::vector<std::int64_t> {
    n = n < 0 ? -n : n;
    std::vector<std::int64_t> out;
    for (std::int64_t d = 1; d <= n / d; ++d) {
        if (n % d == 0) {
            out.push_back(d);
            if (d != n / d) {
                out.push_back(n / d);
            }
        }
    }
    return out;
}

// p / d when the division is exact over the integers. Both low order first, d.back() != 0.
[[nodiscard]] auto divide_integers(std::vector<std::int64_t> p, std::span<const std::int64_t> d)
    -> std::optional<std::vector<std::int64_t>> {
    if (p.size() < d.size()) {
        return std::nullopt;
    }
    std::vector<std::int64_t> quotient;
    while (p.size() >= d.size()) {
        if (p.back() % d.back() != 0) {
            return std::nullopt;
        }
        const auto factor = p.back() / d.back();
        auto out = p.end() - static_cast<std::ptrdiff_t>(d.size());
        for (const auto c : d) {
            std::int64_t product = 0;
            if (__builtin_mul_overflow(factor, c, &product) ||
                __builtin_sub_overflow(*out, product, &*out)) {
                return std::nullopt;  // far beyond any true factor of these coefficients
            }
            ++out;
        }
        p.pop_back();
        quotient.push_back(factor);
    }
    if (std::ranges::any_of(p, [](std::int64_t c) { return c != 0; })) {
        return std::nullopt;
    }
    std::ranges::reverse(quotient);
    return quotient;
}

[[nodiscard]] auto value_at_sign(const std::vector<std::int64_t>& p, std::int64_t x)
    -> std::int64_t {
    std::int64_t total = 0;
    for (const auto c : p | std::views::reverse) {
        total = total * x + c;  // |x| = 1: no overflow for bounded coefficients
    }
    return total;
}

struct SmallFactor {
    std::vector<std::int64_t> factor;  // primitive, low order first, positive leading
    std::size_t multiplicity = 1;
};

// p as a product of factors of degree 1 and 2 with their multiplicities. not_implemented when
// something of higher degree remains, or the search is too large.
[[nodiscard]] auto small_factors(const BigRationalPoly& p) -> Result<std::vector<SmallFactor>> {
    using Out = std::vector<SmallFactor>;
    const auto refuse = make_error<Out>(MathError::not_implemented);
    if (p.degree() > max_factor_degree) {
        return refuse;
    }
    const auto denominator = common_denominator(p.coefficients());
    std::vector<std::int64_t> f;
    std::int64_t content = 0;
    for (const auto& c : p.coefficients()) {
        const auto v = to_i64(scaled(c, denominator));
        if (!v || *v > max_factor_coefficient || *v < -max_factor_coefficient) {
            return refuse;
        }
        f.push_back(*v);
        content = std::gcd(content, *v);
    }
    if (f.back() < 0) {
        content = -content;
    }
    for (auto& v : f) {
        v /= content;
    }
    Out out;
    const auto take = [&f, &out](std::vector<std::int64_t> d) {
        std::size_t times = 0;
        while (auto quotient = divide_integers(f, d)) {
            f = std::move(*quotient);
            ++times;
        }
        if (times != 0) {
            out.push_back({std::move(d), times});
        }
    };
    take({0, 1});
    std::int64_t candidates = 0;
    if (f.size() > 1) {
        for (const auto a : positive_divisors(f.back())) {
            for (const auto c : positive_divisors(f.front())) {
                for (const std::int64_t root : {c, -c}) {
                    if (++candidates > max_candidates) {
                        return refuse;
                    }
                    // (a x - root) divides f only if it divides f(1) and f(-1) there.
                    const auto at_one = value_at_sign(f, 1);
                    const auto at_minus = value_at_sign(f, -1);
                    if (f.size() > 1 && std::gcd(a, root) == 1 &&
                        (a == root || at_one % (a - root) == 0) &&
                        (a == -root || at_minus % (a + root) == 0)) {
                        take({-root, a});
                    }
                }
            }
        }
    }
    // Quadratics a x^2 + b x + c: a | leading, c | constant and a + b + c | f(1).
    if (f.size() > 4) {
        const auto leading = positive_divisors(f.back());
        const auto constants = positive_divisors(f.front());
        const auto values = positive_divisors(value_at_sign(f, 1));
        for (const auto a : leading) {
            for (const auto constant : constants) {
                for (const std::int64_t c : {constant, -constant}) {
                    for (const auto value : values) {
                        for (const std::int64_t at_one : {value, -value}) {
                            if (++candidates > max_candidates) {
                                return refuse;
                            }
                            const auto b = at_one - a - c;
                            const auto at_minus = a - b + c;
                            if (f.size() > 2 && at_minus != 0 &&
                                value_at_sign(f, -1) % at_minus == 0 &&
                                std::gcd(std::gcd(a, b), c) == 1) {
                                take({c, b, a});
                            }
                        }
                    }
                }
            }
        }
    }
    // What is left has no rational root and no quadratic factor, or is itself quadratic.
    if (f.size() == 3) {
        take(std::vector<std::int64_t>(f));
    }
    if (f.size() > 1) {
        return refuse;
    }
    return out;
}

// Whether p has an integer root n >= start.
[[nodiscard]] auto has_integer_root_from(const BigRationalPoly& p, std::int64_t start)
    -> Result<bool> {
    if (p.degree() < 1) {
        return false;
    }
    const double bound = root_bound(p);
    if (static_cast<double>(start) > bound) {
        return false;
    }
    if (!(bound <= static_cast<double>(max_root_scan))) {
        return make_error<bool>(MathError::not_implemented);
    }
    // Any prime serves here: an integer root is a root modulo it, and each hit is checked exactly.
    constexpr auto prime = first_prime;
    const auto reduced = reduce(integer_image(p), prime);
    const auto last = static_cast<std::int64_t>(bound);
    for (auto n = std::max(start, -last); n <= last; ++n) {
        std::int64_t value = 0;
        for (const auto c : reduced | std::views::reverse) {
            value = ((value * (n % prime) + c) % prime + prime) % prime;
        }
        if (value == 0) {
            const auto exact = p.evaluate(integer(n));
            if (exact && exact->is_zero()) {
                return true;
            }
        }
    }
    return false;
}

// The largest degree a polynomial solution of p(n) x(n+1) - q(n) x(n) = c(n) can have, or -1.
[[nodiscard]] auto degree_bound(const BigRationalPoly& p, const BigRationalPoly& q,
                                const BigRationalPoly& c) -> Result<std::int64_t> {
    const auto dp = p.degree();
    const auto dq = q.degree();
    const auto dc = c.degree();
    if (dp != dq || p.leading_coefficient() != q.leading_coefficient()) {
        return std::max<std::int64_t>(dc - std::max(dp, dq), -1);
    }
    // Equal leading terms: the n^(D + d) coefficient cancels.
    std::int64_t bound = std::max<std::int64_t>(dc - dp + 1, -1);
    if (dp == 0) {
        return bound;
    }
    const auto below = static_cast<std::size_t>(dp - 1);
    return q.coefficient(below).subtract(p.coefficient(below)).divide(p.leading_coefficient()).and_then([&](const auto& extra) -> Result<std::int64_t> {
        if (extra.is_integer() && extra.sign() >= 0) {
            const auto value = to_i64(extra.numerator());
            if (!value || *value > max_degree) {
                return make_error<std::int64_t>(MathError::not_implemented);
            }
            bound = std::max(bound, *value);
        }
        return std::move(bound);
    });
}

[[nodiscard]] auto poly_expr(const BigRationalPoly& p, const Expr& x) -> Result<Expr> {
    std::vector<Expr> terms;
    std::int64_t degree = 0;
    return try_for_each(p.coefficients(), [&](const auto& c) -> Result<void> {
        return (!c.is_zero() ? rational_expr(c).transform([&](const auto& constant) {
                terms.push_back(degree == 0 ? constant
                                            : constant.mul(x.pow(Expr::integer(degree))));
            }) : Result<void>{}).transform([&] { ++degree; });
    }).and_then([&]() -> Result<Expr> {
        if (terms.empty()) {
            return Expr::integer(0);
        }
        return terms.size() == 1 ? terms.front() : Expr::sum(std::move(terms));
    });
}

[[nodiscard]] auto ratio_at(const BigRationalPoly& num, const BigRationalPoly& den, std::int64_t n)
    -> Result<BigRational> {
    const auto a = num.evaluate(integer(n));
    const auto b = den.evaluate(integer(n));
    if (!a || !b) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return a->divide(*b);
}

// The smallest fraction p/q with q <= 12 and b^p == a^q, so log_b a is rational.
[[nodiscard]] auto rational_log(const BigRational& a, const BigRational& b)
    -> std::optional<BigRational> {
    auto power_a = integer(1);
    for (std::int64_t q = 1; q <= 12; ++q) {
        power_a = power_a.multiply(a);
        auto power_b = integer(1);
        for (std::int64_t p = 0; p <= 64 && !(power_a < power_b); ++p) {
            if (power_b == power_a) {
                return BigRational::make(BigInt::from_i64(p), BigInt::from_i64(q))
                    .value_or(BigRational{});
            }
            power_b = power_b.multiply(b);
        }
    }
    return std::nullopt;
}

}  // namespace

auto rational_expr(const BigRational& value) -> Result<Expr> {
    const auto num = to_i64(value.numerator());
    const auto den = to_i64(value.denominator());
    if (!num || !den) {
        return make_error<Expr>(MathError::overflow);
    }
    if (*den == 1) {
        return Expr::integer(*num);
    }
    return Expr::rational(*num, *den);
}

auto spectral_factors(const BigRationalPoly& p) -> Result<std::vector<SpectralFactor>> {
    using Out = std::vector<SpectralFactor>;
    if (p.is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    return small_factors(p).and_then([&](const auto& factors) -> Result<Out> {
        Out out;
        return try_for_each(factors, [&](const auto& entry) -> Result<void> {
            const auto& [f, m] = entry;
            std::vector<BigRational> coefficients;
            for (const auto c : f) {
                coefficients.push_back(integer(c));
            }
            return BigRationalPoly::from_coeffs(std::move(coefficients)).monic().and_then([&](const auto& monic) -> Result<void> {
                if (monic.degree() == 1) {
                    out.push_back({BigRational{}, monic.coefficient(0).negate(), BigRational{}, m});
                } else {
                    const auto half = monic.coefficient(1).divide(integer(2)).value_or(BigRational{});
                    const auto disc = half.multiply(half).subtract(monic.coefficient(0));
                    // sqrt(num/den) = sqrt(num den)/den = s sqrt(num den / s^2)/den.
                    const auto whole = disc.numerator().multiply(disc.denominator());
                    const auto s = square_part(whole);
                    const auto radicand = whole.divide(s.multiply(s));
                    const auto v = BigRational::make(s, disc.denominator());
                    if (!radicand || !v) {
                        return make_error<void>(MathError::domain_error);
                    }
                    out.push_back({BigRational::from_bigint(*radicand), half.negate(), *v, m});
                }
                return {};
            });
        }).and_then([&]() -> Result<Out> { return std::move(out); });
    });
}

auto linear_iterate(const LinearRecurrence& recurrence, std::int64_t count)
    -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    if (!well_formed(recurrence) || count < 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (count > max_index + 1 || !iteration_is_affordable(recurrence, count)) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto k = static_cast<std::ptrdiff_t>(recurrence.coefficients.size());
    Out out(recurrence.initial.begin(),
            recurrence.initial.begin() + std::min<std::ptrdiff_t>(count, k));
    out.reserve(static_cast<std::size_t>(count));
    return try_for_each(std::views::iota(std::int64_t{k}, std::max<std::int64_t>(k, count)), [&](std::int64_t n) -> Result<void> {
        return forcing_at(recurrence.forcing, n).transform([&](auto next) {
            auto previous = out.rbegin();
            for (const auto& c : recurrence.coefficients) {
                next = next.add(c.multiply(*previous));
                ++previous;
            }
            out.push_back(std::move(next));
        });
    }).and_then([&]() -> Result<Out> { return std::move(out); });
}

auto linear_nth_term(const LinearRecurrence& recurrence, std::int64_t n) -> Result<BigRational> {
    if (n < 0) {
        return make_error<BigRational>(MathError::domain_error);
    }
    if (n > max_index ||
        (well_formed(recurrence) &&
         static_cast<double>(n) * growth_bits(recurrence) + start_bits(recurrence) >
             bit_limit(integral(recurrence)))) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    return augment(recurrence).and_then([&](const auto& h) -> Result<BigRational> { return homogeneous_term(h, n); });
}

auto ClosedForm::value(std::int64_t n) const -> Result<BigRational> {
    if (n < valid_from || n < 0) {
        return make_error<BigRational>(MathError::domain_error);
    }
    if (n > max_index) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    BigRational total;
    return try_for_each(terms, [&](const auto& term) -> Result<void> {
        const auto size = std::abs(term.u.to_double()) +
                          std::abs(term.v.to_double()) *
                              std::sqrt(std::abs(term.radicand.to_double()));
        const auto bits = std::log2(std::max(2.0, size)) + bits_of(term.u.denominator()) +
                          bits_of(term.v.denominator()) - 6.66;
        const bool integers = term.u.is_integer() && term.v.is_integer() && term.s.is_integer() &&
                              term.t.is_integer();
        if (!(static_cast<double>(n) * bits <= bit_limit(integers)) ||
            term.power > max_total_order) {
            return make_error<void>(MathError::not_implemented);
        }
        return integer(n).pow(static_cast<std::int64_t>(term.power)).and_then([&](const auto& weight) -> Result<void> {
            BigRational basis;
            const auto branch = [&]() -> Result<void> {
                if (term.radicand.is_zero()) {
                    return term.u.pow(n).transform([&](const auto& power) { basis = term.s.multiply(power); });
                } else {
                    const auto a = surd_power(term.u, term.v, term.radicand, n);
                    basis = integer(2).multiply(times({term.s, term.t}, a, term.radicand).x);
                }
                return {};
            };
            return branch().transform([&] { total = total.add(basis.multiply(weight)); });
        });
    }).and_then([&]() -> Result<BigRational> { return std::move(total); });
}

auto ClosedForm::to_expr(std::string_view variable) const -> Result<Expr> {
    const auto n = Expr::symbol(std::string{variable});
    const auto half = Expr::rational(1, 2);
    std::vector<Expr> sum;
    for (const auto& term : terms) {
        const auto u = rational_expr(term.u);
        const auto v = rational_expr(term.v);
        const auto s = rational_expr(term.s);
        const auto t = rational_expr(term.t);
        const auto d = rational_expr(term.radicand);
        if (!u || !v || !s || !t || !d || !half) {
            return make_error<Expr>(MathError::overflow);
        }
        const auto weighted = [&](std::vector<Expr> factors) {
            if (term.power != 0) {
                factors.push_back(n.pow(Expr::integer(static_cast<std::int64_t>(term.power))));
            }
            return Expr::product(std::move(factors));
        };
        if (term.radicand.is_zero()) {
            sum.push_back(weighted({*s, u->pow(n)}));
        } else if (term.radicand.sign() > 0) {
            const auto root = d->pow(*half);
            for (const std::int64_t sign : {1, -1}) {
                const auto signed_root = Expr::product({Expr::integer(sign), root});
                const auto alpha = u->add(v->mul(signed_root));
                sum.push_back(weighted({s->add(t->mul(signed_root)), alpha.pow(n)}));
            }
        } else {
            const auto modulus =
                rational_expr(term.u.multiply(term.u).subtract(
                    term.v.multiply(term.v).multiply(term.radicand)));
            const auto negated = rational_expr(term.radicand.negate());
            if (!modulus || !negated) {
                return make_error<Expr>(MathError::overflow);
            }
            const auto rho = modulus->pow(*half);
            const auto theta = Expr::apply(
                "acos", {u->mul(rho.pow(Expr::integer(-1)))});
            const auto angle = n.mul(theta);
            const auto wave = Expr::sum(
                {Expr::product({Expr::integer(2), *s, Expr::apply("cos", {angle})}),
                 Expr::product({Expr::integer(-2), *t, negated->pow(*half),
                                Expr::apply("sin", {angle})})});
            sum.push_back(weighted({rho.pow(n), wave}));
        }
    }
    if (sum.empty()) {
        return Expr::integer(0);
    }
    return sum.size() == 1 ? sum.front() : Expr::sum(std::move(sum));
}

auto solve_linear_recurrence(const LinearRecurrence& recurrence) -> Result<ClosedForm> {
    return augment(recurrence).and_then([&](const auto& h) { return spectral_factors(h.characteristic); }).and_then([&](const auto& factors) -> Result<ClosedForm> {
        ClosedForm form;
        std::vector<ClosedTerm> basis;  // each with one of s, t set to 1
        for (const auto& f : factors) {
            if (f.radicand.is_zero() && f.u.is_zero()) {
                form.valid_from = static_cast<std::int64_t>(f.multiplicity);
                continue;
            }
            for (std::size_t j = 0; j < f.multiplicity; ++j) {
                basis.push_back({j, f.radicand, f.u, f.v, integer(1), BigRational{}});
                if (!f.radicand.is_zero()) {
                    basis.push_back({j, f.radicand, f.u, f.v, BigRational{}, integer(1)});
                }
            }
        }
        const auto unknowns = basis.size();
        const auto checked = static_cast<std::int64_t>(unknowns) + 16;
        return linear_iterate(recurrence, form.valid_from + checked).and_then([&](const auto& terms) -> Result<ClosedForm> {
            Rows rows;
            auto n = form.valid_from;
            return try_for_each(terms | std::views::drop(form.valid_from) | std::views::take(unknowns), [&](const auto& a) -> Result<void> {
                std::vector<BigRational> row;
                row.reserve(unknowns + 1);
                return try_for_each(basis, [&](const auto& element) -> Result<void> {
                    return ClosedForm{0, {element}}.value(n).transform([&](const auto& v) { row.push_back(v); });
                }).transform([&] {
                    row.push_back(a);
                    rows.push_back(std::move(row));
                    ++n;
                });
            }).and_then([&]() -> Result<ClosedForm> {
                const auto solution = solve_rows(std::move(rows), unknowns);
                if (!solution) {
                    return make_error<ClosedForm>(MathError::undefined_value);
                }
                // Merge the s and t elements of each quadratic root into one term.
                auto coefficient = solution->begin();
                for (auto element = basis.begin(); element != basis.end(); ++element, ++coefficient) {
                    auto term = *element;
                    if (term.radicand.is_zero()) {
                        term.s = *coefficient;
                    } else {
                        term.s = *coefficient;
                        ++element;
                        ++coefficient;
                        term.t = *coefficient;
                    }
                    if (!term.s.is_zero() || !term.t.is_zero()) {
                        form.terms.push_back(std::move(term));
                    }
                }
                // Both sequences satisfy the same recurrence of this order from valid_from on, so
                // agreement on that many consecutive terms proves them equal.
                n = form.valid_from;
                for (const auto& a : terms | std::views::drop(form.valid_from)) {
                    const auto v = form.value(n);
                    if (!v || *v != a) {
                        return make_error<ClosedForm>(MathError::undefined_value);
                    }
                    ++n;
                }
                return std::move(form);
            });
        });
    });
}

auto FirstOrderSolution::term(std::int64_t n) const -> Result<BigRational> {
    const auto& r = recurrence;
    if (n < r.start) {
        return make_error<BigRational>(MathError::domain_error);
    }
    // n - start cannot wrap: n >= start.
    if (static_cast<std::uint64_t>(n) - static_cast<std::uint64_t>(r.start) > 10000U) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    auto a = r.initial;
    // Grows by at most the size of p(j) and q(j) at each step.
    double bits = 0.0;
    double total = 0.0;
    for (auto j = r.start; j < n; ++j) {
        const auto p = ratio_at(r.p_num, r.p_den, j);
        const auto q = ratio_at(r.q_num, r.q_den, j);
        if (!p || !q) {
            return make_error<BigRational>(MathError::domain_error);
        }
        bits += std::log2(std::max(1.0, std::abs(p->to_double()))) + bits_of(p->denominator()) +
                bits_of(q->denominator()) - 6.66;
        total += bits;
        if (!(bits <= bit_limit(a.is_integer() && p->is_integer() && q->is_integer()) &&
              total <= max_total_bits)) {
            return make_error<BigRational>(MathError::not_implemented);
        }
        a = p->multiply(a).add(*q);
    }
    return a;
}

auto solve_first_order(const FirstOrderRecurrence& recurrence) -> Result<FirstOrderSolution> {
    using Out = FirstOrderSolution;
    return try_for_each(std::array{std::cref(recurrence.p_den), std::cref(recurrence.q_den)}, [&](const auto& den) -> Result<void> {
        if (den.get().is_zero()) {
            return make_error<void>(MathError::domain_error);
        }
        return has_integer_root_from(den.get(), recurrence.start).and_then([&](const auto& pole) -> Result<void> {
            if (pole) {
                return make_error<void>(MathError::domain_error);
            }
            return {};
        });
    }).and_then([&]() -> Result<FirstOrderSolution> {
        const auto n = Expr::symbol("n");
        const auto j = Expr::symbol("j");
        const auto k = Expr::symbol("k");
        const auto ratio = [](const BigRationalPoly& num, const BigRationalPoly& den,
                              const Expr& x) -> Result<Expr> {
            const auto a = poly_expr(num, x);
            const auto b = poly_expr(den, x);
            if (!a || !b) {
                return make_error<Expr>(MathError::overflow);
            }
            return a->mul(b->pow(Expr::integer(-1)));
        };
        const auto p = ratio(recurrence.p_num, recurrence.p_den, j);
        const auto q = ratio(recurrence.q_num, recurrence.q_den, k);
        const auto initial = rational_expr(recurrence.initial);
        if (!p || !q || !initial) {
            return make_error<Out>(MathError::overflow);
        }
        const auto start = Expr::integer(recurrence.start);
        const auto last = n.add(Expr::integer(-1));
        const auto homogeneous =
            initial->mul(Expr::apply("Product", {*p, j, start, last}));
        const auto inner = Expr::apply("Product", {*p, j, k.add(Expr::integer(1)), last});
        const auto particular = Expr::apply("Sum", {q->mul(inner), k, start, last});
        return Out{recurrence, homogeneous.add(particular)};
    });
}

auto linear_system_term(const BigMatrix& a, std::span<const BigRational> b,
                        std::span<const BigRational> initial, std::int64_t n)
    -> Result<std::vector<BigRational>> {
    using Out = std::vector<BigRational>;
    const auto size = a.rows();
    if (!a.is_square() || size == 0 || b.size() != size || initial.size() != size || n < 0) {
        return make_error<Out>(MathError::domain_error);
    }
    if (size > 16 || n > 10000) {
        return make_error<Out>(MathError::not_implemented);
    }
    // [[A, b], [0, 1]] over a common denominator, so the powering is on integers.
    Rows augmented;
    auto offset = b.begin();
    for (std::size_t i = 0; i < size; ++i, ++offset) {
        std::vector<BigRational> row;
        for (std::size_t j = 0; j < size; ++j) {
            row.push_back(a.at(i, j));
        }
        row.push_back(*offset);
        augmented.push_back(std::move(row));
    }
    augmented.emplace_back(size + 1);
    augmented.back().back() = integer(1);
    auto denominator = BigInt::from_i64(1);
    for (const auto& row : augmented) {
        denominator = lcm(denominator, common_denominator(row));
    }
    double norm = 1.0;
    for (const auto& row : augmented) {
        double sum = 0.0;
        for (const auto& v : row) {
            sum += std::abs(v.to_double());
        }
        norm = std::max(norm, sum);
    }
    if (!(static_cast<double>(n) * (std::log2(norm) + bits_of(denominator) - 3.33) <=
          bit_limit(denominator == BigInt::from_i64(1) && all_integers(initial)))) {
        return make_error<Out>(MathError::not_implemented);
    }
    using IntMatrix = std::vector<std::vector<BigInt>>;
    IntMatrix base;
    for (const auto& row : augmented) {
        auto& out = base.emplace_back();
        for (const auto& v : row) {
            out.push_back(scaled(v, denominator));
        }
    }
    const auto apply = [](const IntMatrix& m, const std::vector<BigInt>& v) {
        std::vector<BigInt> out;
        for (const auto& row : m) {
            out.push_back(std::inner_product(
                row.begin(), row.end(), v.begin(), BigInt{},
                [](const BigInt& x, const BigInt& y) { return x.add(y); },
                [](const BigInt& x, const BigInt& y) { return x.multiply(y); }));
        }
        return out;
    };
    const auto start_scale = common_denominator(initial);
    std::vector<BigInt> vector;
    for (const auto& v : initial) {
        vector.push_back(scaled(v, start_scale));
    }
    vector.push_back(start_scale);
    for (auto e = static_cast<std::uint64_t>(n); e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            vector = apply(base, vector);
        }
        if (e > 1) {
            IntMatrix square(base.size());
            // Column j of the square is base applied to column j.
            for (std::size_t j = 0; j < base.size(); ++j) {
                std::vector<BigInt> column;
                for (const auto& row : base) {
                    column.push_back(row[j]);
                }
                auto image = apply(base, column);
                auto out = square.begin();
                for (auto& v : image) {
                    out->push_back(std::move(v));
                    ++out;
                }
            }
            base = std::move(square);
        }
    }
    const auto total = start_scale.multiply(denominator.pow(static_cast<std::uint64_t>(n)));
    Out result;
    return try_for_each(vector | std::views::take(size), [&](const auto& v) -> Result<void> {
        return BigRational::make(v, total).transform([&](const auto& value) { result.push_back(value); });
    }).and_then([&]() -> Result<Out> { return std::move(result); });
}

auto master_theorem(const BigRational& a, const BigRational& b, const BigRational& c,
                    std::int64_t k) -> Result<MasterBound> {
    if (a < integer(1) || !(integer(1) < b) || c.sign() < 0) {
        return make_error<MasterBound>(MathError::domain_error);
    }
    const auto p = to_exponent(BigRational::from_bigint(c.numerator()), 1024);
    const auto q = to_exponent(BigRational::from_bigint(c.denominator()), 64);
    if (!p || !q || k < -1000000 || k > 1000000) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    // c < log_b a  <=>  b^p < a^q. Bound the size of the powers before forming them.
    const auto digits = [](const BigRational& v) {
        return v.numerator().to_string().size() + v.denominator().to_string().size();
    };
    if (digits(a) * static_cast<std::size_t>(*q) > 20000 ||
        digits(b) * static_cast<std::size_t>(*p) > 20000) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    const auto left = b.pow(*p);
    const auto right = a.pow(*q);
    const auto exponent_c = rational_expr(c);
    const auto ea = rational_expr(a);
    const auto eb = rational_expr(b);
    if (!left || !right || !exponent_c || !ea || !eb) {
        return make_error<MasterBound>(MathError::overflow);
    }
    const auto n = Expr::symbol("n");
    const auto log_n = Expr::apply("log", {n});
    const auto with_logs = [&](std::int64_t power) {
        const auto polynomial = c.is_zero() ? Expr::integer(1) : n.pow(*exponent_c);
        return power == 0 ? polynomial : polynomial.mul(log_n.pow(Expr::integer(power)));
    };
    if (*left < *right) {
        const auto exact = rational_log(a, b);
        auto exponent = Expr::apply("log", {*ea}).mul(
            Expr::apply("log", {*eb}).pow(Expr::integer(-1)));
        return (exact ? rational_expr(*exact).transform(assign_to(exponent)) : Result<void>{}).and_then([&]() -> Result<MasterBound> { return MasterBound{MasterCase::leaves, n.pow(exponent)}; });
    }
    if (*right < *left) {
        return MasterBound{MasterCase::root, with_logs(k)};
    }
    if (k < 0) {
        return make_error<MasterBound>(MathError::not_implemented);
    }
    return MasterBound{MasterCase::balanced, with_logs(k + 1)};
}

auto gosper(const BigRationalPoly& num, const BigRationalPoly& den) -> Result<GosperResult> {
    if (num.is_zero() || den.is_zero()) {
        return make_error<GosperResult>(MathError::domain_error);
    }
    if (num.degree() > max_degree || den.degree() > max_degree) {
        return make_error<GosperResult>(MathError::not_implemented);
    }
    const auto fail = [](MathError e) { return make_error<GosperResult>(e); };
    // num/den = z A/B with A, B monic and coprime.
    const auto common = num.gcd(den);
    if (!common) {
        return fail(common.error());
    }
    const auto top = exact_quotient(num, *common);
    const auto bottom = exact_quotient(den, *common);
    if (!top || !bottom) {
        return fail(MathError::domain_error);
    }
    const auto z = top->leading_coefficient().divide(bottom->leading_coefficient());
    const auto monic_top = top->monic();
    const auto monic_bottom = bottom->monic();
    if (!z || !monic_top || !monic_bottom) {
        return fail(MathError::domain_error);
    }
    // Gosper-Petkovsek form: num/den = a(n)/b(n) * c(n+1)/c(n), gcd(a(n), b(n+h)) = 1, h >= 0.
    auto a = monic_top->scale(*z);
    auto b = *monic_bottom;
    auto c = BigRationalPoly::constant(integer(1));
    const auto shifts = dispersion(*monic_top, *monic_bottom);
    if (!shifts) {
        return fail(shifts.error());
    }
    return try_find_first(*shifts, [&](const auto h) -> Result<std::optional<GosperResult>> {
        const auto g = a.gcd(shift(b, h));
        if (!g) {
            return fail(g.error());
        }
        if (g->degree() < 1) {
            return {};
        }
        const auto next_a = exact_quotient(a, *g);
        const auto next_b = exact_quotient(b, shift(*g, -h));
        if (!next_a || !next_b) {
            return fail(MathError::domain_error);
        }
        a = *next_a;
        b = *next_b;
        for (std::int64_t i = 1; i <= h; ++i) {
            c = c.multiply(shift(*g, -i));
            if (c.degree() > max_degree) {
                return fail(MathError::not_implemented);
            }
        }
        return {};
    }).and_then([&](auto decided) -> Result<GosperResult> {
        if (decided) {
            return *std::move(decided);
        }
        const auto q = shift(b, -1);
        const auto bound = degree_bound(a, q, c);
        if (!bound) {
            return fail(bound.error());
        }
        if (*bound < 0) {
            return GosperResult{};
        }
        if (*bound > max_degree) {
            return fail(MathError::not_implemented);
        }
        // Column i is a(n) (n+1)^i - q(n) n^i.
        std::vector<BigRationalPoly> columns;
        auto power = BigRationalPoly::constant(integer(1));
        auto shifted = BigRationalPoly::constant(integer(1));
        const auto n = BigRationalPoly::from_coeffs({BigRational{}, integer(1)});
        const auto n1 = BigRationalPoly::from_coeffs({integer(1), integer(1)});
        for (std::int64_t i = 0; i <= *bound; ++i) {
            columns.push_back(a.multiply(shifted).subtract(q.multiply(power)));
            power = power.multiply(n);
            shifted = shifted.multiply(n1);
        }
        std::size_t height = c.coefficients().size();
        for (const auto& column : columns) {
            height = std::max(height, column.coefficients().size());
        }
        // Highest degree and highest unknown first: the system is then close to triangular, so the
        // elimination creates little fill.
        Rows rows;
        for (std::size_t degree = height; degree-- > 0;) {
            std::vector<BigRational> row;
            for (const auto& column : columns | std::views::reverse) {
                row.push_back(column.coefficient(degree));
            }
            row.push_back(c.coefficient(degree));
            rows.push_back(std::move(row));
        }
        auto x = solve_rows(std::move(rows), columns.size());
        if (x) {
            std::ranges::reverse(*x);
        }
        if (!x) {
            return GosperResult{};
        }
        auto y_num = q.multiply(BigRationalPoly::from_coeffs(*x));
        auto y_den = c;
        if (y_num.is_zero()) {
            return fail(MathError::undefined_value);
        }
        const auto g = y_num.gcd(y_den);
        if (!g) {
            return fail(g.error());
        }
        const auto reduced_num = exact_quotient(y_num, *g);
        const auto reduced_den = exact_quotient(y_den, *g);
        if (!reduced_num || !reduced_den) {
            return fail(MathError::domain_error);
        }
        const auto lead = reduced_den->leading_coefficient().reciprocal();
        if (!lead) {
            return fail(lead.error());
        }
        y_num = reduced_num->scale(*lead);
        y_den = reduced_den->scale(*lead);
        // y(n+1) num/den - y(n) = 1, cleared of denominators.
        const auto next_num = shift(y_num, 1);
        const auto next_den = shift(y_den, 1);
        const auto lhs = next_num.multiply(num).multiply(y_den).subtract(
            y_num.multiply(next_den).multiply(den));
        if (!lhs.is_equal(next_den.multiply(y_den).multiply(den))) {
            return fail(MathError::undefined_value);
        }
        return GosperResult{true, std::move(y_num), std::move(y_den)};
    });
}

}  // namespace nimblecas
