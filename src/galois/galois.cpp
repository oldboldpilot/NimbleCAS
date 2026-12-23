// NimbleCAS Galois groups over Q of irreducible polynomials of degree at most 5.
// @author Olumuyiwa Oluwasanmi

module nimblecas.galois;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.finite_field;
import nimblecas.homology;
import nimblecas.numbertheory;
import nimblecas.permutation_group;

namespace nimblecas::galois {
namespace {

using u64 = std::uint64_t;
using Poly = std::vector<BigInt>;  // constant term first

constexpr u64 kPrimeLimit = 20000;

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
// In [0, m), m > 0.
auto remainder_of(const BigInt& a, const BigInt& m) -> BigInt {
    BigInt r = a.mod(m).value_or(a);
    return r.is_negative() ? r.add(m) : r;
}
auto residue(const BigInt& a, u64 p) -> u64 {
    u64 r = 0;
    for (const char c : remainder_of(a, BigInt::from_u64(p)).to_string()) {
        r = 10 * r + static_cast<u64>(c - '0');
    }
    return r;
}
auto is_prime_small(u64 n) -> bool {
    for (u64 d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            return false;
        }
    }
    return n > 1;
}

auto is_square(const BigInt& n) -> bool {
    if (n.is_negative()) {
        return false;
    }
    BigInt low;
    BigInt high = n.add(big(1));
    while (high.subtract(low) > big(1)) {
        const BigInt middle = quotient(low.add(high), big(2));
        (middle.multiply(middle) <= n ? low : high) = middle;
    }
    return low.multiply(low) == n;
}

auto evaluate(const Poly& f, const BigInt& x) -> BigInt {
    BigInt r;
    for (const BigInt& c : f | std::views::reverse) {
        r = r.multiply(x).add(c);
    }
    return r;
}
auto derivative(const Poly& f) -> Poly {
    Poly d;
    std::int64_t k = 0;
    for (const BigInt& c : f) {
        if (k > 0) {
            d.push_back(c.multiply(big(k)));
        }
        ++k;
    }
    return d;
}

auto bounded(const Poly& f) -> bool {
    return std::ranges::all_of(f, [](const BigInt& c) {
        return c.abs().to_string().size() <= kMaxCoefficientDigits;
    });
}
auto monic_of_degree(const Poly& f, std::size_t low, std::size_t high) -> bool {
    return f.size() > low && f.size() <= high + 1 && f.back() == big(1);
}

// 1 + the largest coefficient: every root is smaller in absolute value.
auto cauchy_bound(const Poly& f) -> BigInt {
    BigInt largest;
    for (const BigInt& c : f) {
        largest = std::max(largest, c.abs());
    }
    return largest.add(big(1));
}

// ---- Power sums -------------------------------------------------------------------------------

// p_0 .. p_count of the roots of a monic polynomial (Newton).
auto power_sums(const Poly& f, std::size_t count) -> Poly {
    const std::size_t n = f.size() - 1;
    // e[k] is the coefficient of x^(n-k).
    const Poly e(f.rbegin(), f.rend());
    Poly p{big(static_cast<std::int64_t>(n))};
    for (std::size_t m = 1; m <= count; ++m) {
        BigInt sum = m <= n ? e[m].multiply(big(static_cast<std::int64_t>(m))) : BigInt{};
        for (std::size_t k = 1; k < m && k <= n; ++k) {
            const std::size_t other = m - k;
            sum = sum.add(e[k].multiply(p[other]));
        }
        p.push_back(sum.negate());
    }
    return p;
}

// The gcd of two polynomials over Q.
auto to_rational(const Poly& f) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(std::ranges::to<std::vector<BigRational>>(
        f | std::views::transform([](const BigInt& c) { return BigRational::from_bigint(c); })));
}
// Removes the common factor of the coefficients.
auto primitive(Poly f) -> Poly {
    BigInt content;
    for (const BigInt& c : f) {
        content = BigInt::gcd(content, c);
    }
    if (!content.is_zero()) {
        for (BigInt& c : f) {
            c = quotient(c, content);
        }
    }
    return f;
}

// The primitive gcd of the monic f and another polynomial, by pseudo-remainders made primitive at
// every step: Euclid's algorithm over Q lets the coefficients grow without bound.
auto integer_gcd(Poly a, Poly b) -> Poly {
    a = primitive(std::move(a));
    b = primitive(std::move(b));
    while (!b.empty()) {
        while (a.size() >= b.size()) {
            const BigInt top = a.back();
            a.pop_back();
            for (BigInt& c : a) {
                c = c.multiply(b.back());
            }
            const auto window = std::span{a}.last(b.size() - 1);
            for (auto&& [out, c] : std::views::zip(window, b)) {
                out = out.subtract(top.multiply(c));
            }
            while (!a.empty() && a.back().is_zero()) {
                a.pop_back();
            }
        }
        a = primitive(std::move(a));
        std::swap(a, b);
    }
    return a;
}

// The squarefree part of a monic integer polynomial is again monic with integer coefficients, and
// gcd(f, f') is, up to sign, a monic divisor of f (Gauss).
auto squarefree_part(const Poly& f) -> Poly {
    Poly g = integer_gcd(f, derivative(f));
    if (g.back().is_negative()) {
        for (BigInt& c : g) {
            c = c.negate();
        }
    }
    // Long division by the monic g.
    Poly rest = f;
    Poly q;
    while (rest.size() >= g.size()) {
        const BigInt top = rest.back();
        rest.pop_back();
        const auto window = std::span{rest}.last(g.size() - 1);
        for (auto&& [out, c] : std::views::zip(window, g)) {
            out = out.subtract(top.multiply(c));
        }
        q.push_back(top);
    }
    std::ranges::reverse(q);
    return q;
}
auto is_squarefree(const Poly& f) -> bool { return squarefree_part(f).size() == f.size(); }

// ---- Arithmetic modulo a prime ----------------------------------------------------------------

// The factorization of f modulo p; p below 2^32.
auto factor_mod(const Poly& f, u64 p) -> Result<gf::PolyFactorization> {
    return gf::Field::extension(p, 1).and_then([&](const gf::Field& field) {
        return gf::PolynomialRing(field).factor(std::ranges::to<gf::FieldPoly>(
            f | std::views::transform(
                    [p](const BigInt& c) { return gf::Element{residue(c, p)}; })));
    });
}

// The root of f near r, known modulo p with f'(r) a unit, lifted to modulus p^k > bound.
struct Lifted {
    BigInt root;
    BigInt modulus;
};
auto lift(const Poly& f, u64 r, u64 p, const BigInt& bound) -> Result<Lifted> {
    const Poly d = derivative(f);
    // One Newton step, which doubles the precision.
    const auto refine = [&](const Lifted& at) {
        const BigInt modulus = at.modulus.multiply(at.modulus);
        return nimblecas::mod_inverse(remainder_of(evaluate(d, at.root), modulus), modulus)
            .transform([&](const BigInt& inverse) {
                return Lifted{remainder_of(at.root.subtract(evaluate(f, at.root).multiply(inverse)),
                                           modulus),
                              modulus};
            });
    };
    Result<Lifted> out{Lifted{BigInt::from_u64(r), BigInt::from_u64(p)}};
    while (out && out->modulus <= bound) {
        out = out.and_then(refine);
    }
    return out;
}
// The representative of a residue nearest 0.
auto symmetric(const BigInt& a, const BigInt& m) -> BigInt {
    const BigInt r = remainder_of(a, m);
    return r.add(r) > m ? r.subtract(m) : r;
}

// Tries the odd primes from `first` on until one of them settles the question: `attempt` answers
// nullopt for a prime that says nothing. not_converged when none does.
template <class T, class F>
auto first_prime_that_settles(u64 first, const F& attempt) -> Result<T> {
    Result<std::optional<T>> found{std::nullopt};
    for (u64 p = first; p < kPrimeLimit && found && !*found; p += 2) {
        if (is_prime_small(p)) {
            found = attempt(p);
        }
    }
    return found.and_then([](std::optional<T> answer) -> Result<T> {
        if (!answer) {
            return make_error<T>(MathError::not_converged);
        }
        return std::move(*answer);
    });
}

// The integer roots of the squarefree s from its roots modulo p; nullopt when s is not squarefree
// modulo p.
auto roots_through(const Poly& s, u64 p, const BigInt& bound,
                   const gf::PolyFactorization& factors) -> Result<std::optional<Poly>> {
    if (std::ranges::any_of(factors.factors,
                            [](const gf::PolyFactor& g) { return g.multiplicity > 1; })) {
        return std::optional<Poly>{};
    }
    Result<Poly> roots{Poly{}};
    for (const auto& [g, multiplicity] : factors.factors) {
        if (g.size() != 2) {
            continue;
        }
        const u64 r = (p - g.front().front()) % p;
        roots = std::move(roots).and_then([&](Poly known) {
            return lift(s, r, p, bound).transform([&](const Lifted& lifted) {
                const BigInt root = symmetric(lifted.root, lifted.modulus);
                if (evaluate(s, root).is_zero()) {
                    known.push_back(root);
                }
                return std::move(known);
            });
        });
    }
    return roots.transform([](Poly all) {
        std::ranges::sort(all);
        return std::optional<Poly>{std::move(all)};
    });
}

// Every integer root of f is a simple root modulo a prime that keeps the squarefree part
// squarefree, and is recovered by lifting.
auto integer_roots_of(const Poly& f) -> Result<Poly> {
    const Poly s = squarefree_part(f);
    if (s.size() < 2) {
        return Poly{};
    }
    const BigInt bound = cauchy_bound(s).add(cauchy_bound(s));
    return first_prime_that_settles<Poly>(3, [&](u64 p) {
        return factor_mod(s, p).and_then([&](const gf::PolyFactorization& factors) {
            return roots_through(s, p, bound, factors);
        });
    });
}

// ---- The universal splitting algebra ----------------------------------------------------------

// Z[x_1 .. x_n] modulo the relations saying that the x_i are the roots of f. A monomial packs the
// exponent of x_i into bits 8i and up.
using Monomial = std::uint64_t;
using Multi = std::map<Monomial, BigInt>;

auto exponent_of(Monomial m, std::size_t i) -> std::uint32_t {
    return static_cast<std::uint32_t>((m >> (8 * i)) & 0xFFU);
}
auto unit(std::size_t i, std::uint32_t e = 1) -> Monomial {
    return static_cast<Monomial>(e) << (8 * i);
}
auto accumulate(Multi& into, Monomial m, const BigInt& c) -> void {
    BigInt& slot = into[m];
    slot = slot.add(c);
    if (slot.is_zero()) {
        into.erase(m);
    }
}

class SplittingAlgebra {
public:
    explicit SplittingAlgebra(const Poly& f) : n_(f.size() - 1) {
        // The Cauchy module of x_k is the sum over i of a_i h_(i-k+1)(x_1 .. x_k), where h_d is
        // the complete homogeneous polynomial; its leading term is x_k^(n-k+1).
        for (std::size_t k = 1; k <= n_; ++k) {
            const auto top = static_cast<std::uint32_t>(n_ - k + 1);
            Multi rest;
            std::size_t i = k - 1;
            for (const BigInt& a : f | std::views::drop(k - 1)) {
                const auto degree = static_cast<std::uint32_t>(i - (k - 1));
                for (const Monomial m : homogeneous(k, degree)) {
                    if (m != unit(k - 1, top)) {
                        accumulate(rest, m, a.negate());
                    }
                }
                ++i;
            }
            tails_.push_back(std::move(rest));
        }
    }

    // The same element with every exponent of x_k at most n - k.
    [[nodiscard]] auto reduce(const Multi& value) -> Multi {
        Multi r;
        for (const auto& [m, c] : value) {
            for (const auto& [n, d] : normal_form(m)) {
                accumulate(r, n, c.multiply(d));
            }
        }
        return r;
    }

    [[nodiscard]] auto product(const Multi& a, const Multi& b) -> Multi {
        Multi r;
        for (const auto& [x, c] : a) {
            for (const auto& [y, d] : b) {
                accumulate(r, x + y, c.multiply(d));
            }
        }
        return reduce(r);
    }

private:
    // The monomials of degree d in the first k variables.
    static auto homogeneous(std::size_t k, std::uint32_t d) -> std::vector<Monomial> {
        if (k == 1) {
            return {unit(0, d)};
        }
        std::vector<Monomial> out;
        for (std::uint32_t e = 0; e <= d; ++e) {
            for (const Monomial m : homogeneous(k - 1, d - e)) {
                out.push_back(m + unit(k - 1, e));
            }
        }
        return out;
    }

    // Each monomial is rewritten once and remembered.
    auto normal_form(Monomial m) -> const Multi& {
        if (const auto found = known_.find(m); found != known_.end()) {
            return found->second;
        }
        Multi r;
        std::size_t k = n_;
        while (k >= 1 && exponent_of(m, k - 1) < n_ - k + 1) {
            --k;
        }
        if (k == 0) {
            r.emplace(m, big(1));
        } else {
            const std::size_t i = k - 1;
            const Monomial lowered = m - unit(i, static_cast<std::uint32_t>(n_ - i));
            for (const auto& [tail, c] : tails_[i]) {
                for (const auto& [n, d] : normal_form(lowered + tail)) {
                    accumulate(r, n, c.multiply(d));
                }
            }
        }
        return known_.emplace(m, std::move(r)).first->second;
    }

    std::size_t n_;
    std::vector<Multi> tails_;
    std::map<Monomial, Multi> known_;
};

using Theta = std::vector<std::vector<std::uint32_t>>;

// The monic polynomial whose n roots have the power sums q[1], .., q[n] (Newton's identities).
auto monic_from_power_sums(const Poly& q) -> Poly {
    Poly e{big(1)};  // the coefficients from the top
    for (std::size_t m = 1; m < q.size(); ++m) {
        BigInt total = q[m];
        for (std::size_t k = 1; k < m; ++k) {
            const std::size_t other = m - k;
            total = total.add(e[k].multiply(q[other]));
        }
        e.push_back(quotient(total.negate(), BigInt::from_u64(m)));
    }
    std::ranges::reverse(e);
    return e;
}

// The sum, over every choice of distinct roots for the exponents, of the product of the powers:
// one power sum at a time, less the terms in which two exponents fell on the same root.
class MonomialSums {
public:
    explicit MonomialSums(const Poly& f) : sums_(power_sums(f, 4 * (f.size() - 1))) {}

    [[nodiscard]] auto of(std::vector<std::uint32_t> exponents) -> BigInt {
        if (exponents.empty()) {
            return big(1);
        }
        std::ranges::sort(exponents, std::greater{});
        if (const auto found = known_.find(exponents); found != known_.end()) {
            return found->second;
        }
        auto rest = exponents;
        const std::uint32_t last = rest.back();
        rest.pop_back();
        BigInt total = sums_[last].multiply(of(rest));
        for (std::uint32_t& e : rest) {
            e += last;
            total = total.subtract(of(rest));
            e -= last;
        }
        known_.emplace(std::move(exponents), total);
        return total;
    }

private:
    Poly sums_;
    std::map<std::vector<std::uint32_t>, BigInt> known_;
};

auto resolvent_of(const Poly& f, const Theta& theta) -> Poly {
    const std::size_t n = f.size() - 1;
    // The orbit of theta under the symmetric group, as formal polynomials.
    std::vector<std::size_t> places =
        std::ranges::to<std::vector<std::size_t>>(std::views::iota(std::size_t{0}, n));
    std::set<std::map<Monomial, std::int64_t>> orbit;
    do {
        std::map<Monomial, std::int64_t> image;
        for (const auto& exponents : theta) {
            Monomial m = 0;
            for (auto&& [place, e] : std::views::zip(places, exponents)) {
                m += unit(place, e);
            }
            ++image[m];
        }
        orbit.insert(std::move(image));
    } while (std::ranges::next_permutation(places).found);

    // The power sums of the values are averages over all numberings of the roots of the powers of
    // one value, which are computed in the splitting algebra.
    Multi value;
    for (const auto& [m, c] : *orbit.begin()) {
        accumulate(value, m, big(c));
    }
    SplittingAlgebra algebra(f);
    MonomialSums monomials(f);
    BigInt numberings = big(1);
    for (std::size_t k = 2; k <= n; ++k) {
        numberings = numberings.multiply(BigInt::from_u64(k));
    }
    const BigInt count = BigInt::from_u64(orbit.size());
    Poly sums{count};
    Multi power{{Monomial{0}, big(1)}};
    for (std::size_t k = 1; k <= orbit.size(); ++k) {
        power = algebra.product(power, value);
        BigInt total;
        for (const auto& [m, c] : power) {
            std::vector<std::uint32_t> exponents;
            for (std::size_t i = 0; i < n; ++i) {
                exponents.push_back(exponent_of(m, i));
            }
            total = total.add(c.multiply(monomials.of(std::move(exponents))));
        }
        // The power sum is an integer, so n! divides the product.
        sums.push_back(quotient(total.multiply(count), numberings));
    }
    return monic_from_power_sums(sums);
}

// ---- Irreducibility ---------------------------------------------------------------------------

// Whether x^2 - s x + t divides the monic f exactly.
auto divides_quadratic(const Poly& f, const BigInt& s, const BigInt& t) -> bool {
    Poly r = f;
    while (r.size() > 2) {
        const BigInt top = r.back();
        r.pop_back();
        const auto window = std::span{r}.last(2);
        window.front() = window.front().subtract(top.multiply(t));
        window.back() = window.back().add(top.multiply(s));
    }
    return std::ranges::all_of(r, [](const BigInt& c) { return c.is_zero(); });
}

// f monic of degree 4 or 5 without a linear factor.
auto has_no_quadratic_factor(const Poly& f) -> Result<bool> {
    const std::size_t n = f.size() - 1;
    Theta sum(2, std::vector<std::uint32_t>(n, 0));
    sum.front().front() = 1;
    *std::next(sum.back().begin()) = 1;
    Theta pair(1, std::vector<std::uint32_t>(n, 0));
    pair.front().front() = 1;
    *std::next(pair.front().begin()) = 1;
    return integer_roots_of(resolvent_of(f, sum)).and_then([&](const Poly& sums) {
        return integer_roots_of(resolvent_of(f, pair)).transform([&](const Poly& products) {
            return std::ranges::none_of(sums, [&](const BigInt& s) {
                return std::ranges::any_of(products, [&](const BigInt& t) {
                    return divides_quadratic(f, s, t);
                });
            });
        });
    });
}

// f monic of degree 1 to 5: no linear factor, and for degree 4 and 5 no quadratic factor, whose
// middle and constant coefficients would be roots of the pair sum and pair product resolvents.
auto irreducible_monic(const Poly& f) -> Result<bool> {
    const std::size_t n = f.size() - 1;
    if (n == 1) {
        return true;
    }
    return integer_roots_of(f).and_then([&](const Poly& linear) -> Result<bool> {
        if (!linear.empty() || n < 4) {
            return linear.empty();
        }
        return has_no_quadratic_factor(f);
    });
}

auto discriminant_of(const Poly& f) -> Result<BigInt> {
    // det (p_(i+j)), the square of the Vandermonde determinant.
    const std::size_t n = f.size() - 1;
    const Poly p = power_sums(f, 2 * n);
    auto matrix = topology::IntMatrix::zero(n, n);
    std::size_t i = 0;
    for (auto& row : matrix.data) {
        std::ranges::copy(std::span{p}.subspan(i++, n), row.begin());
    }
    return topology::determinant(matrix);
}

auto text(const Poly& f, std::string_view variable) -> std::string {
    return to_rational(f).to_string(variable);
}

// Whether a rational integer is a square in Q(sqrt d).
auto square_in(const BigInt& a, const BigInt& d) -> bool {
    return is_square(a) || is_square(a.multiply(d));
}

// ---- C5 against D5 ----------------------------------------------------------------------------

// The bound on the coefficients of D b, where b is a polynomial of degree at most 4 that permutes
// the roots of the monic quintic f and D is the discriminant.
auto map_bound(const Poly& f) -> BigInt {
    const BigInt radius = cauchy_bound(f);
    BigInt slope;  // a bound for |f'| on the disc of the roots
    BigInt power = big(1);
    for (const BigInt& c : derivative(f)) {
        slope = slope.add(c.abs().multiply(power));
        power = power.multiply(radius);
    }
    return big(5).multiply(radius).multiply(radius.add(big(1)).pow(4)).multiply(slope.pow(4));
}

// The Lagrange basis polynomials modulo m on roots that are distinct modulo the prime of m.
auto lagrange_basis(const std::vector<BigInt>& roots, const BigInt& modulus)
    -> Result<std::vector<Poly>> {
    Result<std::vector<Poly>> basis{std::vector<Poly>{}};
    for (const BigInt& r : roots) {
        Poly numerator{big(1)};
        BigInt denominator = big(1);
        for (const BigInt& other : roots) {
            if (other == r) {
                continue;
            }
            Poly next(numerator.size() + 1);
            auto low = next.begin();
            for (const BigInt& c : numerator) {
                *low = low->subtract(c.multiply(other));
                ++low;
                *low = low->add(c);
            }
            numerator = std::move(next);
            denominator = remainder_of(denominator.multiply(r.subtract(other)), modulus);
        }
        basis = std::move(basis).and_then([&](std::vector<Poly> known) {
            return nimblecas::mod_inverse(denominator, modulus)
                .transform([&](const BigInt& inverse) {
                    for (BigInt& c : numerator) {
                        c = remainder_of(c.multiply(inverse), modulus);
                    }
                    known.push_back(std::move(numerator));
                    return std::move(known);
                });
        });
    }
    return basis;
}

// Whether d^5 f(b / d) vanishes modulo f, by Horner's scheme over Z[x]/(f).
auto maps_roots_to_roots(const Poly& f, const Poly& b, const BigInt& d) -> bool {
    Poly value{big(1)};
    BigInt scale = big(1);
    for (const BigInt& a : f | std::views::reverse | std::views::drop(1)) {
        scale = scale.multiply(d);
        Poly next(value.size() + b.size() - 1);
        std::size_t shift = 0;
        for (const BigInt& v : value) {
            for (auto&& [out, c] : std::views::zip(std::span{next}.subspan(shift), b)) {
                out = out.add(v.multiply(c));
            }
            ++shift;
        }
        next.front() = next.front().add(a.multiply(scale));
        while (next.size() > 5) {
            const BigInt top = next.back();
            next.pop_back();
            for (auto&& [out, c] : std::views::zip(std::span{next}.last(5), f)) {
                out = out.subtract(top.multiply(c));
            }
        }
        value = std::move(next);
    }
    return std::ranges::all_of(value, [](const BigInt& c) { return c.is_zero(); });
}

// d b for the first 5-cycle of the lifted roots that is a polynomial map, if there is one.
auto cyclic_map(const Poly& f, const BigInt& d, const std::vector<BigInt>& roots,
                const std::vector<Poly>& basis, const BigInt& modulus) -> std::optional<Poly> {
    // Each 5-cycle, written as the order in which it visits the roots from the first.
    std::array<std::size_t, 4> rest{1, 2, 3, 4};
    do {
        std::array<std::size_t, 5> image{};
        std::size_t at = 0;
        for (const std::size_t to : rest) {
            image[at] = to;
            at = to;
        }
        image[at] = 0;
        Poly b(5);
        auto from = basis.begin();
        for (const std::size_t to : image) {
            for (auto&& [out, c] : std::views::zip(b, *from)) {
                out = out.add(c.multiply(roots[to]));
            }
            ++from;
        }
        for (BigInt& c : b) {
            c = symmetric(c.multiply(d), modulus);
        }
        if (maps_roots_to_roots(f, b, d)) {
            return b;
        }
    } while (std::ranges::next_permutation(rest).found);
    return std::nullopt;
}

struct Verdict {
    bool cyclic{};
    std::string reason;
};

// What a prime that splits f completely shows: the map b exists, or no 5-cycle gives one.
auto decide_by_lifting(const Poly& f, const BigInt& d, u64 p,
                       const gf::PolyFactorization& factors) -> Result<std::optional<Verdict>> {
    const BigInt bound = map_bound(f);
    Result<std::vector<Lifted>> lifted{std::vector<Lifted>{}};
    for (const auto& [g, multiplicity] : factors.factors) {
        const u64 r = (p - g.front().front()) % p;
        lifted = std::move(lifted).and_then([&](std::vector<Lifted> known) {
            return lift(f, r, p, bound.add(bound)).transform([&](Lifted one) {
                known.push_back(std::move(one));
                return std::move(known);
            });
        });
    }
    return lifted.and_then([&](const std::vector<Lifted>& all) {
        // Every root is lifted through the same moduli.
        const BigInt modulus = all.front().modulus;
        const auto roots = std::ranges::to<std::vector<BigInt>>(
            all | std::views::transform(&Lifted::root));
        return lagrange_basis(roots, modulus).transform([&](const std::vector<Poly>& basis) {
            const auto b = cyclic_map(f, d, roots, basis, modulus);
            return std::optional<Verdict>{
                b ? Verdict{true, std::format("with D the discriminant, b = ({}) / D satisfies "
                                              "f(b) = 0 mod f: the root field contains a second "
                                              "root",
                                              text(*b, "x"))}
                  : Verdict{false, std::format("no 5-cycle of the roots, lifted from modulo {}, "
                                               "is a polynomial map",
                                               p)}};
        });
    });
}

// f of degree 5 with a group inside D5. It is C5 exactly when another root is a polynomial b in a
// given one. D times b has integer coefficients (D the discriminant), bounded in terms of the
// roots, so b is found from the roots modulo a high power of a prime that splits f, and checked.
auto cyclic_or_dihedral(const Poly& f, const BigInt& d, std::vector<std::string>& proof)
    -> Result<bool> {
    const auto attempt = [&](u64 p) -> Result<std::optional<Verdict>> {
        if (residue(d, p) == 0) {
            return std::optional<Verdict>{};
        }
        return factor_mod(f, p).and_then(
            [&](const gf::PolyFactorization& factors) -> Result<std::optional<Verdict>> {
                const auto linear = std::ranges::count_if(
                    factors.factors,
                    [](const gf::PolyFactor& g) { return g.factor.size() == 2; });
                if (linear == 1) {
                    return std::optional<Verdict>{Verdict{
                        false, std::format("modulo {} f has one linear factor: a Frobenius "
                                           "element outside C5",
                                           p)}};
                }
                if (linear != 5) {
                    return std::optional<Verdict>{};
                }
                return decide_by_lifting(f, d, p, factors);
            });
    };
    return first_prime_that_settles<Verdict>(7, attempt).transform([&](const Verdict& verdict) {
        proof.push_back(verdict.reason);
        return verdict.cyclic;
    });
}

struct Named {
    std::string name;
    Result<permgroup::Group> group;
};
auto cycles_group(std::size_t n, const std::vector<std::vector<std::vector<permgroup::Point>>>& g)
    -> Result<permgroup::Group> {
    Result<std::vector<permgroup::Permutation>> list{std::vector<permgroup::Permutation>{}};
    for (const auto& cycles : g) {
        list = std::move(list).and_then([&](std::vector<permgroup::Permutation> known) {
            return permgroup::Permutation::from_cycles(n, cycles)
                .transform([&](permgroup::Permutation p) {
                    known.push_back(std::move(p));
                    return std::move(known);
                });
        });
    }
    return list.and_then([n](std::vector<permgroup::Permutation> all) {
        return permgroup::Group::make(n, std::move(all));
    });
}

auto cubic_case(const BigInt& d, std::vector<std::string>& proof) -> Named {
    const bool square = is_square(d);
    proof.push_back(std::format("the discriminant {} is {}a square", d.to_string(),
                                square ? "" : "not "));
    return square ? Named{"C3", permgroup::cyclic_group(3)}
                  : Named{"S3", permgroup::symmetric_group(3)};
}

// f irreducible of degree 4, `cubic` its resolvent and `roots` the rational roots of that.
auto quartic_group(const Poly& f, const BigInt& d, const Poly& cubic, const Poly& roots,
                   std::vector<std::string>& proof) -> Named {
    const bool square = is_square(d);
    proof.push_back(std::format("the discriminant {} is {}a square", d.to_string(),
                                square ? "" : "not "));
    proof.push_back(std::format("the resolvent cubic {} has {} rational roots", text(cubic, "y"),
                                roots.size()));
    if (roots.empty()) {
        return square ? Named{"A4", permgroup::alternating_group(4)}
                      : Named{"S4", permgroup::symmetric_group(4)};
    }
    if (roots.size() == 3) {
        return Named{"V4", cycles_group(4, {{{0, 1}, {2, 3}}, {{0, 2}, {1, 3}}})};
    }
    // One root r: f = x^4 + a x^3 + b x^2 + c x + e is C4 exactly when x^2 + a x + (b - r) and
    // x^2 - r x + e split over Q(sqrt D) (Kappe and Warren).
    const BigInt& r = roots.front();
    const BigInt& a = f.at(3);
    const BigInt first = a.multiply(a).subtract(big(4).multiply(f.at(2).subtract(r)));
    const BigInt second = r.multiply(r).subtract(big(4).multiply(f.at(0)));
    const bool cyclic = square_in(first, d) && square_in(second, d);
    proof.push_back(std::format("over Q(sqrt D), {} and {} are {}", first.to_string(),
                                second.to_string(),
                                cyclic ? "both squares" : "not both squares"));
    return cyclic ? Named{"C4", permgroup::cyclic_group(4)}
                  : Named{"D4", permgroup::dihedral_group(4)};
}

auto quartic_case(const Poly& f, const BigInt& d, std::vector<std::string>& proof)
    -> Result<Named> {
    const Theta theta{{1, 1, 0, 0}, {0, 0, 1, 1}};
    const Poly cubic = resolvent_of(f, theta);
    return integer_roots_of(cubic).transform([&](const Poly& roots) {
        return quartic_group(f, d, cubic, roots, proof);
    });
}

// The monic polynomial with the roots b(r), r a root of f: its power sums are traces in Q[x]/f.
auto transformed(const Poly& f, const Poly& b) -> Poly {
    const std::size_t n = f.size() - 1;
    const Poly sums = power_sums(f, n - 1);
    Poly power{big(1)};
    Poly q{BigInt::from_u64(n)};  // the power sums of the new roots
    for (std::size_t m = 1; m <= n; ++m) {
        Poly next(power.size() + b.size() - 1);
        std::size_t shift = 0;
        for (const BigInt& v : power) {
            for (auto&& [out, c] : std::views::zip(std::span{next}.subspan(shift), b)) {
                out = out.add(v.multiply(c));
            }
            ++shift;
        }
        while (next.size() > n) {
            const BigInt top = next.back();
            next.pop_back();
            for (auto&& [out, c] : std::views::zip(std::span{next}.last(n), f)) {
                out = out.subtract(top.multiply(c));
            }
        }
        power = std::move(next);
        BigInt trace;
        for (auto&& [c, s] : std::views::zip(power, sums)) {
            trace = trace.add(c.multiply(s));
        }
        q.push_back(trace);
    }
    return monic_from_power_sums(q);
}

struct Sextic {
    Poly polynomial;
    std::int64_t shift{};  // t of the Tschirnhaus transformation b = x^2 + t x, or -1 for none
};

// Dummit's resolvent without repeated roots, which would spoil the criterion: of f, or else of
// another generator of the same field.
auto separable_sextic(const Poly& f) -> Result<Sextic> {
    // Dummit's theta, fixed by a Frobenius group of order 20: the sum over i of x_i^2 times the
    // two products of pairs shown.
    const Theta theta{{2, 1, 0, 0, 1}, {2, 0, 1, 1, 0}, {1, 2, 1, 0, 0}, {0, 2, 0, 1, 1},
                      {1, 0, 2, 0, 1}, {0, 1, 2, 1, 0}, {1, 1, 0, 2, 0}, {0, 0, 1, 2, 1},
                      {1, 0, 0, 1, 2}, {0, 1, 1, 0, 2}};
    for (std::int64_t t = -1; t <= 20; ++t) {
        const Poly g = t < 0 ? f : transformed(f, {BigInt{}, big(t), big(1)});
        if (!is_squarefree(g)) {
            continue;
        }
        Poly sextic = resolvent_of(g, theta);
        if (is_squarefree(sextic)) {
            return Sextic{std::move(sextic), t};
        }
    }
    return make_error<Sextic>(MathError::not_converged);
}

// f irreducible of degree 5, with the rational roots of its sextic resolvent.
auto quintic_group(const Poly& f, const BigInt& d, bool solvable, std::vector<std::string>& proof)
    -> Result<Named> {
    const bool square = is_square(d);
    if (!solvable) {
        return square ? Named{"A5", permgroup::alternating_group(5)}
                      : Named{"S5", permgroup::symmetric_group(5)};
    }
    if (!square) {
        return Named{"F20", cycles_group(5, {{{0, 1, 2, 3, 4}}, {{1, 2, 4, 3}}})};
    }
    return cyclic_or_dihedral(f, d, proof).transform([](bool cyclic) {
        return cyclic ? Named{"C5", permgroup::cyclic_group(5)}
                      : Named{"D5", permgroup::dihedral_group(5)};
    });
}

auto quintic_case(const Poly& f, const BigInt& d, std::vector<std::string>& proof)
    -> Result<Named> {
    return separable_sextic(f).and_then([&](const Sextic& sextic) {
        return integer_roots_of(sextic.polynomial).and_then([&](const Poly& roots) {
            const bool solvable = !roots.empty();
            if (sextic.shift >= 0) {
                proof.push_back(
                    std::format("Tschirnhaus transformation b = x^2 + {} x", sextic.shift));
            }
            proof.push_back(std::format("the discriminant {} is {}a square", d.to_string(),
                                        is_square(d) ? "" : "not "));
            proof.push_back(std::format("the sextic resolvent {} has {} rational root",
                                        text(sextic.polynomial, "y"), solvable ? "a" : "no"));
            return quintic_group(f, d, solvable, proof);
        });
    });
}

// The group of the irreducible monic integer polynomial g, whose discriminant is d.
auto classify(const Poly& g, const BigInt& d) -> Result<GaloisGroup> {
    std::vector<std::string> proof{std::format("{} is irreducible over Q", text(g, "x"))};
    const std::size_t n = g.size() - 1;
    const auto name = [&]() -> Result<Named> {
        switch (n) {
            case 1:
                return Named{"1", permgroup::symmetric_group(1)};
            case 2:
                return Named{"C2", permgroup::symmetric_group(2)};
            case 3:
                return cubic_case(d, proof);
            case 4:
                return quartic_case(g, d, proof);
            default:
                return quintic_case(g, d, proof);
        }
    };
    return name().and_then([&](const Named& named) {
        return named.group.transform([&](const permgroup::Group& group) {
            return GaloisGroup{.name = named.name,
                               .group = group,
                               .order = group.order(),
                               .solvable = group.is_solvable(),
                               .discriminant = d,
                               .polynomial = g,
                               .proof = proof};
        });
    });
}

}  // namespace

auto integral_form(const BigRationalPoly& f) -> Result<std::vector<BigInt>> {
    if (f.degree() < 1) {
        return make_error<Poly>(MathError::domain_error);
    }
    if (f.degree() > static_cast<std::int64_t>(kMaxDegree)) {
        return make_error<Poly>(MathError::not_implemented);
    }
    return f.monic().and_then([](const BigRationalPoly& monic) -> Result<Poly> {
        BigInt c = big(1);
        for (const BigRational& a : monic.coefficients()) {
            c = quotient(c, BigInt::gcd(c, a.denominator())).multiply(a.denominator());
        }
        // c^n monic(x / c) is monic with integer coefficients.
        Poly out;
        auto k = static_cast<std::uint64_t>(monic.degree());
        for (const BigRational& a : monic.coefficients()) {
            out.push_back(quotient(a.numerator().multiply(c.pow(k)), a.denominator()));
            --k;
        }
        if (!bounded(out)) {
            return make_error<Poly>(MathError::not_implemented);
        }
        return out;
    });
}

auto discriminant(const std::vector<BigInt>& monic) -> Result<BigInt> {
    if (!monic_of_degree(monic, 1, kMaxDegree)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return discriminant_of(monic);
}

auto resolvent(const std::vector<BigInt>& monic,
               const std::vector<std::vector<std::uint32_t>>& theta)
    -> Result<std::vector<BigInt>> {
    if (!monic_of_degree(monic, 1, kMaxDegree) ||
        !std::ranges::all_of(theta, [&](const std::vector<std::uint32_t>& exponents) {
            return exponents.size() == monic.size() - 1 &&
                   std::ranges::all_of(exponents, [](std::uint32_t e) { return e <= 4; });
        })) {
        return make_error<Poly>(MathError::domain_error);
    }
    if (!bounded(monic) || theta.size() > 32) {
        return make_error<Poly>(MathError::not_implemented);
    }
    return resolvent_of(monic, theta);
}

auto integer_roots(const std::vector<BigInt>& monic) -> Result<std::vector<BigInt>> {
    if (monic.empty() || monic.back() != big(1)) {
        return make_error<Poly>(MathError::domain_error);
    }
    if (monic.size() > 121) {
        return make_error<Poly>(MathError::not_implemented);
    }
    return integer_roots_of(monic);
}

auto is_irreducible(const BigRationalPoly& f) -> Result<bool> {
    return integral_form(f).and_then(irreducible_monic);
}

auto galois_group(const BigRationalPoly& f) -> Result<GaloisGroup> {
    return integral_form(f).and_then([](const Poly& g) {
        return irreducible_monic(g).and_then([&](bool irreducible) -> Result<GaloisGroup> {
            if (!irreducible) {
                return make_error<GaloisGroup>(MathError::domain_error);
            }
            return discriminant_of(g).and_then(
                [&](const BigInt& d) { return classify(g, d); });
        });
    });
}

auto is_solvable_by_radicals(const BigRationalPoly& f) -> Result<bool> {
    return galois_group(f).transform([](const GaloisGroup& g) { return g.solvable; });
}

}  // namespace nimblecas::galois
