// NimbleCAS Diophantine equations, Dirichlet characters and lattice reduction.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diophantine;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.integers;
import nimblecas.numbertheory;

namespace nimblecas::diophantine {
namespace {

using std::uint64_t;

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto one() -> BigInt { return big(1); }
// Division for divisors that are not 0 by the course of the computation. It is total: a = q b + r
// holds for b = 0 too, with the quotient 0 and the remainder a.
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto remainder(const BigInt& a, const BigInt& b) -> BigInt { return a.mod(b).value_or(a); }
auto divides(const BigInt& d, const BigInt& n) -> bool { return remainder(n, d).is_zero(); }
// In [0, |m|), m != 0.
auto reduce(const BigInt& a, const BigInt& m) -> BigInt {
    BigInt r = remainder(a, m);
    return r.is_negative() ? r.add(m.abs()) : r;
}
// floor(a / b), b != 0.
auto floor_divide(const BigInt& a, const BigInt& b) -> BigInt {
    const auto [q, r] = a.divmod(b).value_or(std::pair{BigInt{}, a});
    return !r.is_zero() && r.sign() != b.sign() ? q - one() : q;
}
// The integer part, 0 <= n < 2^2048.
auto square_root(const BigInt& n) -> BigInt {
    return integers::integer_root(n, 2).transform([](const integers::IntegerRoot& r) { return r.root; }).value_or(BigInt{});
}
auto to_u64(const BigInt& n) -> uint64_t { return n.to_u64().value_or(0); }
template <class T>
auto fail(MathError e) -> Result<T> {
    return make_error<T>(e);
}

// ---- linear ----------------------------------------------------------------------------------

auto matrix_fits(const IntegerMatrix& a, std::size_t limit) -> Result<void> {
    static const BigInt bound = big(2).pow(256);
    if (a.empty() || a.front().empty()) {
        return make_error<void>(MathError::domain_error);
    }
    if (a.size() > limit || a.front().size() > limit) {
        return make_error<void>(MathError::overflow);
    }
    for (const auto& row : a) {
        if (row.size() != a.front().size()) {
            return make_error<void>(MathError::domain_error);
        }
        if (std::ranges::any_of(row, [](const BigInt& v) { return v.abs() >= bound; })) {
            return make_error<void>(MathError::overflow);
        }
    }
    return {};
}

// row_i -= q row_k
auto subtract_row(std::vector<BigInt>& target, const std::vector<BigInt>& source, const BigInt& q)
    -> void {
    for (auto&& [t, s] : std::views::zip(target, source)) {
        t = t - q * s;
    }
}

auto hermite(const IntegerMatrix& a) -> HermiteForm {
    const std::size_t rows = a.size();
    const std::size_t cols = a.front().size();
    IntegerMatrix h = a;
    IntegerMatrix u(rows, std::vector<BigInt>(rows));
    for (std::size_t i = 0; i < rows; ++i) {
        u[i][i] = one();
    }
    std::size_t rank = 0;
    for (std::size_t c = 0; c < cols && rank < rows; ++c) {
        // Euclid on the column below the pivot row, always dividing by the smallest entry.
        while (true) {
            std::optional<std::size_t> pivot;
            bool others = false;
            for (std::size_t i = rank; i < rows; ++i) {
                if (h[i][c].is_zero()) {
                    continue;
                }
                if (pivot) {
                    others = true;
                }
                if (!pivot || h[i][c].abs() < h[*pivot][c].abs()) {
                    pivot = i;
                }
            }
            if (!pivot) {
                break;
            }
            std::swap(h[rank], h[*pivot]);
            std::swap(u[rank], u[*pivot]);
            if (!others) {
                break;
            }
            for (std::size_t i = rank + 1; i < rows; ++i) {
                const BigInt q = floor_divide(h[i][c], h[rank][c]);
                subtract_row(h[i], h[rank], q);
                subtract_row(u[i], u[rank], q);
            }
        }
        if (h[rank][c].is_zero()) {
            continue;
        }
        if (h[rank][c].is_negative()) {
            std::ranges::transform(h[rank], h[rank].begin(), [](const BigInt& v) { return v.negate(); });
            std::ranges::transform(u[rank], u[rank].begin(), [](const BigInt& v) { return v.negate(); });
        }
        for (std::size_t i = 0; i < rank; ++i) {
            const BigInt q = floor_divide(h[i][c], h[rank][c]);
            subtract_row(h[i], h[rank], q);
            subtract_row(u[i], u[rank], q);
        }
        ++rank;
    }
    return HermiteForm{std::move(h), std::move(u), rank};
}

// ---- Pell ------------------------------------------------------------------------------------

constexpr std::size_t kMaxPeriod = 100000;

auto check_pell(const BigInt& d) -> Result<BigInt> {
    if (d.sign() <= 0) {
        return fail<BigInt>(MathError::domain_error);
    }
    if (d > big(1000000000000LL)) {
        return fail<BigInt>(MathError::overflow);
    }
    const BigInt root = square_root(d);
    if (root * root == d) {
        return fail<BigInt>(MathError::domain_error);
    }
    return root;
}

// The expansion of (p + sqrt d) / q with q | d - p^2, calling `visit(i, q_i, g, b)` for i >= 1
// where g and b are the numerators of the step before, until it returns true or (p, q) repeats.
template <class Visit>
auto expand(const BigInt& d, const BigInt& root, BigInt p, BigInt q, Visit visit) -> Result<void> {
    BigInt g_before = p.negate();
    BigInt g = q;
    BigInt b_before = one();
    BigInt b;
    std::set<std::pair<BigInt, BigInt>> seen;
    for (std::size_t i = 0; i <= kMaxPeriod; ++i) {
        // floor((p + sqrt d) / q): sqrt d is irrational, so round its floor away correctly.
        const BigInt a = q.sign() > 0 ? floor_divide(p + root, q)
                                      : floor_divide(p + root + one(), q);
        BigInt next_g = a * g + g_before;
        BigInt next_b = a * b + b_before;
        g_before = std::exchange(g, std::move(next_g));
        b_before = std::exchange(b, std::move(next_b));
        p = a * q - p;
        q = quotient(d - p * p, q);
        if (visit(i + 1, q, g, b)) {
            return {};
        }
        if (!seen.emplace(p, q).second) {
            return {};
        }
    }
    return make_error<void>(MathError::not_converged);
}

// The first convergent with x^2 - d y^2 = +-1, and its sign.
auto first_unit(const BigInt& d, const BigInt& root)
    -> Result<std::pair<IntegerPoint, int>> {
    std::optional<std::pair<IntegerPoint, int>> found;
    const auto done = expand(d, root, BigInt{}, one(),
                             [&](std::size_t i, const BigInt& q, const BigInt& g, const BigInt& b) {
                                 if (q != one()) {
                                     return false;
                                 }
                                 found.emplace(IntegerPoint{g, b}, i % 2 == 0 ? 1 : -1);
                                 return true;
                             });
    if (!done || !found) {
        return fail<std::pair<IntegerPoint, int>>(MathError::not_converged);
    }
    return *found;
}

// (x + y sqrt d)(s + t sqrt d)
auto times_unit(const BigInt& d, const IntegerPoint& a, const IntegerPoint& b) -> IntegerPoint {
    return {a.x * b.x + d * a.y * b.y, a.x * b.y + a.y * b.x};
}

auto positive_unit(const BigInt& d, const BigInt& root) -> Result<IntegerPoint> {
    return first_unit(d, root).transform([&](const std::pair<IntegerPoint, int>& u) {
        return u.second > 0 ? u.first : times_unit(d, u.first, u.first);
    });
}

auto pell_solve(const BigInt& d, const BigInt& root, const BigInt& n) -> Result<PellSolutions> {
    const auto unit = positive_unit(d, root);
    const auto least = first_unit(d, root);
    if (!unit || !least) {
        return fail<PellSolutions>(MathError::not_converged);
    }
    PellSolutions out{*unit, {}};
    if (n.is_zero()) {
        out.seeds.push_back({BigInt{}, BigInt{}});
        return out;
    }
    // Lagrange-Matthews-Mollin: one class for each square factor f^2 of n and each square root z
    // of d modulo |n / f^2|.
    const BigInt size = n.abs();
    // The solution of the class of f and z, if there is one.
    const auto seed = [&](const BigInt& f, const BigInt& m, const BigInt& modulus, const BigInt& z) {
        std::optional<IntegerPoint> solution;
        return expand(d, root, z + z > modulus ? z - modulus : z, modulus,
                      [&](std::size_t i, const BigInt& q, const BigInt& g, const BigInt& b) {
                          if (q.abs() != one()) {
                              return false;
                          }
                          const BigInt value = (i % 2 == 0 ? q : q.negate()) * modulus;
                          if (value == m) {
                              solution = IntegerPoint{g, b};
                          } else if (least->second < 0) {
                              solution = times_unit(d, {g, b}, least->first);
                          }
                          return true;
                      }).transform([&] {
            if (solution) {
                out.seeds.push_back({f * solution->x, f * solution->y});
            }
        });
    };
    BigInt f = one();
    return try_repeat([&] { return f * f <= size; }, [&]() -> Result<void> {
        const BigInt square = std::exchange(f, f + one());
        if (!divides(square * square, size)) {
            return {};
        }
        const BigInt m = quotient(n, square * square);
        return integers::square_roots_mod(d, m.abs()).and_then([&](const std::vector<BigInt>& roots) {
            return try_for_each(roots, [&](const BigInt& z) { return seed(square, m, m.abs(), z); });
        });
    }).and_then([&]() -> Result<PellSolutions> {
        std::ranges::sort(out.seeds, [](const IntegerPoint& a, const IntegerPoint& b) {
            return std::tie(a.x, a.y) < std::tie(b.x, b.y);
        });
        return std::move(out);
    });
}

// ---- binary quadratic ------------------------------------------------------------------------

// The solutions of p x + q y + r = 0.
auto linear_equation(const BigInt& p, const BigInt& q, const BigInt& r, QuadraticSolutions& out)
    -> void {
    if (p.is_zero() && q.is_zero()) {
        out.every_pair = out.every_pair || r.is_zero();
        return;
    }
    const ExtGcd g = extended_gcd(p, q);
    BigInt divisor = g.g;
    BigInt x = g.x;
    BigInt y = g.y;
    if (divisor.is_negative()) {
        divisor = divisor.negate();
        x = x.negate();
        y = y.negate();
    }
    if (!divides(divisor, r)) {
        return;
    }
    const BigInt scale = quotient(r.negate(), divisor);
    out.families.push_back({{x * scale, quotient(q, divisor), BigInt{}},
                            {y * scale, quotient(p.negate(), divisor), BigInt{}}});
}

// Every divisor of n != 0, of both signs.
auto signed_divisors(const BigInt& n) -> Result<std::vector<BigInt>> {
    return integers::all_divisors(n.abs()).and_then([&](auto positive) -> Result<std::vector<BigInt>> {
        const std::size_t count = positive.size();
        for (std::size_t i = 0; i < count; ++i) {
            positive.push_back(positive[i].negate());
        }
        return positive;
    });
}

auto solve_quadratic(const BigInt& a, const BigInt& b, const BigInt& c, const BigInt& d,
                     const BigInt& e, const BigInt& f) -> Result<QuadraticSolutions> {
    QuadraticSolutions out;
    const BigInt two = big(2);
    const BigInt four = big(4);
    if (a.is_zero() && b.is_zero() && c.is_zero()) {
        linear_equation(d, e, f, out);
        return out;
    }
    if (a.is_zero() && c.is_zero()) {
        // (b x + e)(b y + d) = e d - b f
        const BigInt n = e * d - b * f;
        if (n.is_zero()) {
            linear_equation(b, BigInt{}, e, out);
            linear_equation(BigInt{}, b, d, out);
            return out;
        }
        return signed_divisors(n).and_then([&](const auto& divisors) -> Result<QuadraticSolutions> {
            for (const BigInt& g : divisors) {
                const BigInt h = quotient(n, g);
                if (divides(b, g - e) && divides(b, h - d)) {
                    out.points.push_back({quotient(g - e, b), quotient(h - d, b)});
                }
            }
            return std::move(out);
        });
    }
    if (a.is_zero()) {
        auto swapped = solve_quadratic(c, b, a, e, d, f);
        if (swapped) {
            for (auto& p : swapped->points) {
                std::swap(p.x, p.y);
            }
            for (auto& family : swapped->families) {
                std::swap(family.x, family.y);
            }
            if (swapped->hyperbolic) {
                swapped->hyperbolic->swapped = !swapped->hyperbolic->swapped;
            }
        }
        return swapped;
    }
    const BigInt delta = b * b - four * a * c;
    const BigInt beta = b * d - two * a * e;
    const BigInt constant = d * d - four * a * f;
    // With u = 2 a x + b y + d the equation reads u^2 = delta y^2 + 2 beta y + constant.
    const auto point = [&](const BigInt& u, const BigInt& y) {
        const BigInt numerator = u - d - b * y;
        if (divides(two * a, numerator)) {
            out.points.push_back({quotient(numerator, two * a), y});
        }
    };
    if (delta.is_zero()) {
        const BigInt k = two * beta.negate();  // u^2 + k y + l = 0
        const BigInt l = constant.negate();
        if (k.is_zero()) {
            if (l.sign() > 0) {
                return out;
            }
            const BigInt root = square_root(l.negate());
            if (root * root != l.negate()) {
                return out;
            }
            linear_equation(two * a, b, d - root, out);
            if (!root.is_zero()) {
                linear_equation(two * a, b, d + root, out);
            }
            return out;
        }
        const BigInt period = (two * a * k).abs();
        if (period > big(2000000)) {
            return fail<QuadraticSolutions>(MathError::overflow);
        }
        for (BigInt u; u < period; u = u + one()) {
            if (!divides(k, u * u + l)) {
                continue;
            }
            const BigInt y = quotient((u * u + l).negate(), k);
            const BigInt numerator = u - d - b * y;
            if (!divides(two * a, numerator)) {
                continue;
            }
            const BigInt y1 = quotient((two * u * period).negate(), k);
            const BigInt y2 = quotient((period * period).negate(), k);
            out.families.push_back(
                {{quotient(numerator, two * a), quotient(period - b * y1, two * a),
                  quotient((b * y2).negate(), two * a)},
                 {y, y1, y2}});
        }
        return out;
    }
    if (delta.is_negative()) {
        // u^2 >= 0 bounds y between the roots of the right-hand side.
        const BigInt disc = beta * beta - delta * constant;
        if (disc.is_negative()) {
            return out;
        }
        const BigInt root = square_root(disc);
        const BigInt centre = floor_divide(beta, delta.negate());
        const BigInt radius = floor_divide(root, delta.negate()) + big(2);
        if (radius > big(1000000)) {
            return fail<QuadraticSolutions>(MathError::overflow);
        }
        for (BigInt y = centre - radius; y <= centre + radius; y = y + one()) {
            const BigInt value = delta * y * y + two * beta * y + constant;
            if (value.is_negative()) {
                continue;
            }
            const BigInt u = square_root(value);
            if (u * u != value) {
                continue;
            }
            point(u, y);
            if (!u.is_zero()) {
                point(u.negate(), y);
            }
        }
        return out;
    }
    // delta u^2 = w^2 + delta constant - beta^2 with w = delta y + beta.
    const BigInt n = beta * beta - delta * constant;
    const BigInt k = square_root(delta);
    if (k * k == delta) {
        // (k u - w)(k u + w) = -n
        const BigInt product = n.negate();
        if (product.is_zero()) {
            for (const BigInt& s : {one(), one().negate()}) {
                // w = s k u
                linear_equation((s * k * two * a).negate(), delta - s * k * b, beta - s * k * d,
                                out);
            }
            return out;
        }
        return signed_divisors(product).and_then([&](const auto& divisors) -> Result<QuadraticSolutions> {
            for (const BigInt& g : divisors) {
                const BigInt h = quotient(product, g);
                if (!divides(two * k, g + h) || !divides(two, h - g)) {
                    continue;
                }
                const BigInt w = quotient(h - g, two);
                if (divides(delta, w - beta)) {
                    point(quotient(g + h, two * k), quotient(w - beta, delta));
                }
            }
            return std::move(out);
        });
    }
    if (delta > big(1000000000000LL) || n.abs() > big(1000000000000LL)) {
        return fail<QuadraticSolutions>(MathError::overflow);
    }
    return pell_solve(delta, k, n).and_then([&](const auto& pell) -> Result<QuadraticSolutions> {
        // y and x are integers according to (w, u) modulo 2 a delta, which the unit permutes: find
        // the order of the unit there.
        const BigInt modulus = (two * a * delta).abs();
        IntegerPoint power{reduce(pell.unit.x, modulus), reduce(pell.unit.y, modulus)};
        std::size_t period = 1;
        while (power.x != reduce(one(), modulus) || !power.y.is_zero()) {
            const IntegerPoint next = times_unit(delta, power, pell.unit);
            power = {reduce(next.x, modulus), reduce(next.y, modulus)};
            if (++period > 2000) {
                return fail<QuadraticSolutions>(MathError::not_converged);
            }
        }
        HyperbolicFamilies families{delta, {one(), BigInt{}}, {}, a, b, d, beta, false};
        for (std::size_t i = 0; i < period; ++i) {
            families.unit = times_unit(delta, families.unit, pell.unit);
        }
        const auto integral = [&](const IntegerPoint& p) {
            if (!divides(delta, p.x - beta)) {
                return false;
            }
            return divides(two * a, p.y - d - b * quotient(p.x - beta, delta));
        };
        for (const IntegerPoint& seed : pell.seeds) {
            IntegerPoint current = seed;
            for (std::size_t j = 0; j < (n.is_zero() ? 1 : period); ++j) {
                const IntegerPoint negated{current.x.negate(), current.y.negate()};
                for (const IntegerPoint& candidate : {current, negated}) {
                    if (integral(candidate) &&
                        std::ranges::find(families.seeds, candidate) == families.seeds.end()) {
                        families.seeds.push_back(candidate);
                    }
                }
                current = times_unit(delta, current, pell.unit);
            }
        }
        if (n.is_zero()) {
            if (!families.seeds.empty()) {
                const BigInt y = quotient(beta.negate(), delta);
                out.points.push_back({quotient((d + b * y).negate(), two * a), y});
            }
            return std::move(out);
        }
        if (!families.seeds.empty()) {
            out.hyperbolic = std::move(families);
        }
        return std::move(out);
    });
}

// ---- sums of squares -------------------------------------------------------------------------

auto check_square_argument(const BigInt& n) -> Result<void> {
    static const BigInt bound = big(10).pow(40);
    if (n.is_negative()) {
        return make_error<void>(MathError::domain_error);
    }
    if (n >= bound) {
        return make_error<void>(MathError::overflow);
    }
    return {};
}

// p = x^2 + y^2 for a prime p = 1 (mod 4): Euclid on p and a square root of -1.
auto prime_as_two_squares(const BigInt& p) -> std::array<BigInt, 2> {
    BigInt i;
    for (std::int64_t z = 2;; ++z) {
        const auto symbol = jacobi_symbol(big(z), p);
        if (symbol && *symbol == -1) {
            i = big(z).modpow(quotient(p - one(), big(4)), p).value_or(BigInt{});  // p > 0
            break;
        }
    }
    BigInt r = p;
    BigInt s = i;
    while (s * s > p) {
        r = std::exchange(s, remainder(r, s));
    }
    return {s, square_root(p - s * s)};
}

auto two_squares(const BigInt& n, const integers::Budget& budget)
    -> Result<std::optional<std::array<BigInt, 2>>> {
    using Answer = Result<std::optional<std::array<BigInt, 2>>>;
    if (n.is_zero()) {
        return Answer{std::array<BigInt, 2>{}};
    }
    return integers::factor(n, budget).and_then([&](const auto& f) -> Result<std::optional<std::array<BigInt, 2>>> {
        if (!f.complete()) {
            return fail<std::optional<std::array<BigInt, 2>>>(MathError::not_converged);
        }
        BigInt x = one();
        BigInt y;
        const auto compose = [&](const BigInt& u, const BigInt& v) {
            const BigInt next = x * u - y * v;
            y = x * v + y * u;
            x = next;
        };
        for (const auto& [p, e, proved] : f.primes) {
            if (p == big(2)) {
                for (std::uint32_t i = 0; i < e; ++i) {
                    compose(one(), one());
                }
            } else if (remainder(p, big(4)) == one()) {
                const auto [u, v] = prime_as_two_squares(p);
                for (std::uint32_t i = 0; i < e; ++i) {
                    compose(u, v);
                }
            } else if (e % 2 == 1) {
                return Answer{std::nullopt};
            } else {
                compose(p.pow(e / 2), BigInt{});
            }
        }
        std::array<BigInt, 2> out{x.abs(), y.abs()};
        std::ranges::sort(out);
        return Answer{out};
    });
}

// n = 4^a m with m not divisible by 4.
auto power_of_four(BigInt n) -> std::pair<std::uint32_t, BigInt> {
    std::uint32_t a = 0;
    while (!n.is_zero() && divides(big(4), n)) {
        n = quotient(n, big(4));
        ++a;
    }
    return {a, n};
}

auto three_squares(const BigInt& n) -> Result<std::optional<std::array<BigInt, 3>>> {
    using Answer = Result<std::optional<std::array<BigInt, 3>>>;
    const auto [a, m] = power_of_four(n);
    if (remainder(m, big(8)) == big(7)) {
        return Answer{std::nullopt};
    }
    // Rabin and Shallit: m - z^2 is a prime of the form 4k + 1 for about one z in log m, and a
    // prime is a sum of two squares at once.
    const BigInt four = big(4);
    BigInt z = square_root(m);
    for (int tries = 0; tries < 5000 && !z.is_negative(); ++tries, z = z - one()) {
        const BigInt rest = m - z * z;
        std::optional<std::array<BigInt, 2>> parts;
        if (rest.is_zero()) {
            parts = std::array<BigInt, 2>{};
        } else if (remainder(rest, four) == one() &&
                   integers::passes_baillie_psw(rest).value_or(false)) {
            parts = prime_as_two_squares(rest);
        } else if (remainder(rest, big(8)) == big(2) &&
                   integers::passes_baillie_psw(quotient(rest, big(2))).value_or(false) &&
                   remainder(quotient(rest, big(2)), four) == one()) {
            // 2 p = (a + b)^2 + (a - b)^2 when p = a^2 + b^2.
            const auto [u, v] = prime_as_two_squares(quotient(rest, big(2)));
            parts = std::array<BigInt, 2>{(v - u).abs(), u + v};
        } else if (rest < big(1000000000000LL)) {
            const auto small = two_squares(rest, {});
            if (small && *small) {
                parts = **small;
            }
        }
        if (!parts) {
            continue;
        }
        const BigInt scale = big(2).pow(a);
        std::array<BigInt, 3> out{(*parts)[0] * scale, (*parts)[1] * scale, z * scale};
        std::ranges::sort(out);
        return Answer{out};
    }
    return fail<std::optional<std::array<BigInt, 3>>>(MathError::not_converged);
}

// ---- coins -----------------------------------------------------------------------------------

struct Residues {
    std::uint64_t base{};                // the smallest coin
    std::vector<std::uint64_t> least;    // least combination in each class, or the maximum
    std::vector<std::size_t> last;       // a coin used to reach it
};

auto check_coins(const std::vector<std::uint64_t>& coins) -> Result<void> {
    if (coins.empty() || std::ranges::contains(coins, std::uint64_t{0})) {
        return make_error<void>(MathError::domain_error);
    }
    if (coins.size() > 1000 || std::ranges::min(coins) > 1ULL << 20U || std::ranges::max(coins) > 1ULL << 40U) {
        return make_error<void>(MathError::overflow);
    }
    return {};
}

// Boecker and Liptak: each coin goes twice round every circle of residues that it makes.
auto residues(const std::vector<std::uint64_t>& coins) -> Residues {
    constexpr auto none = std::numeric_limits<std::uint64_t>::max();
    const std::uint64_t base = std::ranges::min(coins);
    Residues r{base, std::vector<std::uint64_t>(base, none), std::vector<std::size_t>(base)};
    r.least[0] = 0;
    for (std::size_t i = 0; i < coins.size(); ++i) {
        const std::uint64_t coin = coins[i];
        const std::uint64_t step = coin % base;
        if (r.least[step] <= coin) {
            continue;  // the coins before give this amount too
        }
        const std::uint64_t circles = std::gcd(coin, base);
        for (std::uint64_t start = 0; start < circles; ++start) {
            std::uint64_t at = start;
            std::uint64_t value = none;
            for (std::uint64_t k = 0; k < 2 * (base / circles); ++k) {
                if (value != none && value + coin < r.least[at]) {
                    r.least[at] = value + coin;
                    r.last[at] = i;
                }
                value = r.least[at];
                at = at + step < base ? at + step : at + step - base;
            }
        }
    }
    return r;
}
auto coprime_coins(const std::vector<std::uint64_t>& coins) -> Result<Residues> {
    return check_coins(coins).and_then([&]() -> Result<Residues> {
        if (std::ranges::fold_left(coins, std::uint64_t{0},
                                   [](auto a, auto b) { return std::gcd(a, b); }) != 1) {
            return fail<Residues>(MathError::domain_error);
        }
        return residues(coins);
    });
}

// ---- cyclotomic ------------------------------------------------------------------------------

constexpr std::uint64_t kMaxOrder = 5000;

// Phi_n = prod over d | n of (x^d - 1)^mu(n/d), as power series to degree phi(n).
auto cyclotomic(std::uint64_t n) -> std::vector<BigInt> {
    std::vector<std::uint64_t> primes;
    std::uint64_t degree = n;
    std::uint64_t rest = n;
    for (std::uint64_t p = 2; rest > 1; ++p) {
        if (rest % p == 0) {
            primes.push_back(p);
            degree -= degree / p;
            while (rest % p == 0) {
                rest /= p;
            }
        }
    }
    std::vector<std::int64_t> small(degree + 1);
    std::vector<BigInt> c(degree + 1);
    c[0] = one();
    // Each squarefree e = n / d gives the factor (1 - x^d)^mu(e).
    const std::size_t subsets = std::size_t{1} << primes.size();
    std::vector<std::uint64_t> multiply;
    std::vector<std::uint64_t> divide;
    for (std::size_t mask = 0; mask < subsets; ++mask) {
        std::uint64_t e = 1;
        for (std::size_t i = 0; i < primes.size(); ++i) {
            if (((mask >> i) & 1U) != 0) {
                e *= primes[i];
            }
        }
        (std::popcount(mask) % 2 == 0 ? multiply : divide).push_back(n / e);
    }
    for (const std::uint64_t d : multiply) {
        for (std::uint64_t i = degree + 1; i-- > d;) {
            const std::uint64_t from = i - d;
            c[i] = c[i] - c[from];
        }
    }
    for (const std::uint64_t d : divide) {
        for (std::uint64_t i = d; i <= degree; ++i) {
            const std::uint64_t from = i - d;
            c[i] = c[i] + c[from];
        }
    }
    if (n == 1) {
        for (BigInt& v : c) {
            v = v.negate();
        }
    }
    return c;
}

// values modulo Phi_m, values of length m.
auto reduce_cyclotomic(std::uint64_t order, std::vector<BigInt> values) -> CyclotomicInteger {
    const std::vector<BigInt> phi = cyclotomic(order);
    const std::size_t degree = phi.size() - 1;
    for (std::size_t i = values.size(); i-- > degree;) {
        const BigInt lead = values[i];
        if (lead.is_zero()) {
            continue;
        }
        const std::size_t shift = i - degree;
        for (auto&& [v, p] : std::views::zip(std::span(values).subspan(shift, degree + 1), phi)) {
            v = v - lead * p;
        }
    }
    values.resize(degree);
    return {order, std::move(values)};
}

auto check_cyclotomic(const CyclotomicInteger& a) -> Result<void> {
    if (a.order == 0 || a.order > kMaxOrder) {
        return make_error<void>(MathError::overflow);
    }
    if (a.coefficients.size() != cyclotomic(a.order).size() - 1) {
        return make_error<void>(MathError::domain_error);
    }
    return {};
}

// ---- characters ------------------------------------------------------------------------------

struct Factor {
    std::uint64_t modulus;  // the prime power
    std::uint64_t generator;
    std::uint64_t order;
};

// Generators of the unit group modulo q, each trivial on the other prime powers.
auto unit_generators(std::uint64_t q) -> Result<std::vector<Factor>> {
    using Factors = std::vector<Factor>;
    std::vector<std::pair<std::uint64_t, std::uint64_t>> parts;  // a prime and its power in q
    std::uint64_t rest = q;
    for (std::uint64_t p = 2; rest > 1; ++p) {
        std::uint64_t part = 1;
        while (rest % p == 0) {
            rest /= p;
            part *= p;
        }
        if (part > 1) {
            parts.emplace_back(p, part);
        }
    }
    return try_fold(parts, Factors{}, [&](Factors out, const auto& item) -> Result<Factors> {
        const auto [p, part] = item;
        const auto lift = [&](std::uint64_t g) {
            for (std::uint64_t x = g % part; x < q; x += part) {
                if (x % (q / part) == 1 % (q / part)) {
                    return x;
                }
            }
            return std::uint64_t{0};
        };
        if (p == 2) {
            if (part >= 4) {
                out.push_back({part, lift(part - 1), 2});
            }
            if (part >= 8) {
                out.push_back({part, lift(5), part / 4});
            }
            return out;
        }
        return integers::primitive_root(BigInt::from_u64(part)).and_then([&](const std::optional<BigInt>& g) -> Result<Factors> {
            if (!g) {
                return fail<Factors>(MathError::undefined_value);  // a power of an odd prime has one
            }
            out.push_back({part, lift(to_u64(*g)), part / p * (p - 1)});
            return std::move(out);
        });
    });
}

auto check_character(const DirichletCharacter& chi) -> Result<void> {
    if (chi.modulus == 0 || chi.modulus > kMaxOrder || chi.exponents.size() != chi.modulus ||
        chi.root_order == 0 || chi.root_order > kMaxOrder) {
        return make_error<void>(MathError::domain_error);
    }
    for (std::uint64_t a = 0; a < chi.modulus; ++a) {
        const auto& e = chi.exponents[a];
        if (e.has_value() != (std::gcd(a, chi.modulus) == 1) || (e && *e >= chi.root_order)) {
            return make_error<void>(MathError::domain_error);
        }
    }
    return unit_generators(chi.modulus).and_then([&](const std::vector<Factor>& generators) -> Result<void> {
        // Multiplicative on the generators.
        for (const Factor& g : generators) {
            for (std::uint64_t a = 0; a < chi.modulus; ++a) {
                const std::uint64_t product = a * g.generator % chi.modulus;
                if (chi.exponents[a] &&
                    chi.exponents[product] !=
                        std::optional{(*chi.exponents[a] + *chi.exponents[g.generator]) %
                                      chi.root_order}) {
                    return make_error<void>(MathError::domain_error);
                }
            }
        }
        const std::uint64_t unit = 1 % chi.modulus;
        if (chi.exponents[unit] != std::optional<std::uint64_t>{0}) {
            return make_error<void>(MathError::domain_error);
        }
        return {};
    });
}

// ---- lattices --------------------------------------------------------------------------------

using Rat = BigRational;

auto rat(const BigInt& v) -> Rat { return Rat::from_bigint(v); }
auto dot(const std::vector<BigInt>& a, const std::vector<BigInt>& b) -> BigInt {
    BigInt sum;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        sum = sum + x * y;
    }
    return sum;
}

struct Orthogonal {
    std::vector<std::vector<Rat>> mu;  // mu[i][j], j < i
    std::vector<Rat> norm;             // |b*_i|^2
};

// domain_error when the rows are dependent.
auto orthogonalize(const IntegerMatrix& b) -> Result<Orthogonal> {
    const std::size_t n = b.size();
    Orthogonal o{std::vector(n, std::vector<Rat>(n)), std::vector<Rat>(n)};
    const auto coefficient = [&](std::size_t i, std::size_t j) {
        Rat s = rat(dot(b[i], b[j]));
        for (std::size_t k = 0; k < j; ++k) {
            s = s.subtract(o.mu[j][k].multiply(o.mu[i][k]).multiply(o.norm[k]));
        }
        return s.divide(o.norm[j]);
    };
    const auto square = [&](std::size_t i) {
        Rat s = rat(dot(b[i], b[i]));
        for (std::size_t k = 0; k < i; ++k) {
            s = s.subtract(o.mu[i][k].multiply(o.mu[i][k]).multiply(o.norm[k]));
        }
        return s.is_zero() ? fail<Rat>(MathError::domain_error) : Result<Rat>{s};
    };
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) {
        return try_for_each(std::views::iota(0UZ, i), [&](std::size_t j) { return coefficient(i, j).transform(assign_to(o.mu[i][j])); })
            .and_then([&] { return square(i).transform(assign_to(o.norm[i])); });
    }).transform([&] { return std::move(o); });
}

// The nearest integer, halves upwards.
auto nearest(const Rat& v) -> BigInt {
    const BigInt two = big(2);
    return floor_divide(v.numerator() * two + v.denominator(), v.denominator() * two);
}

// The LLL reduction of b, with its orthogonalization, which is kept up to date.
auto reduce_with(IntegerMatrix b, Orthogonal state, const Rat& delta) -> Result<IntegerMatrix> {
    auto& [mu, norm] = state;
    const std::size_t n = b.size();
    const auto size_reduce = [&](std::size_t k, std::size_t l) {
        if (mu[k][l].multiply(mu[k][l]).multiply(Rat::from_int(4)) <= Rat::from_int(1)) {
            return;
        }
        const BigInt q = nearest(mu[k][l]);
        subtract_row(b[k], b[l], q);
        mu[k][l] = mu[k][l].subtract(rat(q));
        for (std::size_t i = 0; i < l; ++i) {
            mu[k][i] = mu[k][i].subtract(rat(q).multiply(mu[l][i]));
        }
    };
    // Exchange b_k and b_(k-1) and update the orthogonalization (Cohen, 2.6.3).
    const auto exchange = [&](std::size_t k, const Rat& m, const Rat& swapped, const Rat& ratio) {
        const std::size_t p = k - 1;
        const Rat fresh = m.multiply(ratio);
        norm[k] = norm[k].multiply(ratio);
        norm[p] = swapped;
        std::swap(b[k], b[p]);
        for (std::size_t j = 0; j < p; ++j) {
            std::swap(mu[k][j], mu[p][j]);
        }
        mu[k][p] = fresh;
        for (std::size_t i = k + 1; i < n; ++i) {
            const Rat t = mu[i][k];
            mu[i][k] = mu[i][p].subtract(m.multiply(t));
            mu[i][p] = t.add(fresh.multiply(mu[i][k]));
        }
    };
    struct Step {
        std::size_t k;
        std::size_t count;
    };
    return try_while(Step{1, 0}, [n](const Step& s) { return s.k < n; }, [&](Step s) -> Result<Step> {
        if (s.count > 200000) {
            return fail<Step>(MathError::not_converged);
        }
        const std::size_t k = s.k;
        const std::size_t p = k - 1;
        size_reduce(k, p);
        const Rat m = mu[k][p];
        const Rat swapped = norm[k].add(m.multiply(m).multiply(norm[p]));
        if (swapped < delta.multiply(norm[p])) {
            return norm[p].divide(swapped).transform([&](const Rat& ratio) {
                exchange(k, m, swapped, ratio);
                return Step{std::max<std::size_t>(1, p), s.count + 1};
            });
        }
        for (std::size_t l = p; l-- > 0;) {
            size_reduce(k, l);
        }
        return Step{k + 1, s.count + 1};
    }).transform([&](const Step&) { return std::move(b); });
}

auto reduce_basis(const IntegerMatrix& b, const Rat& delta) -> Result<IntegerMatrix> {
    return matrix_fits(b, 30).and_then([&]() -> Result<IntegerMatrix> {
        if (!(delta.multiply(Rat::from_int(4)) > Rat::from_int(1)) || delta > Rat::from_int(1)) {
            return fail<IntegerMatrix>(MathError::domain_error);
        }
        return orthogonalize(b).and_then([&](Orthogonal state) { return reduce_with(b, std::move(state), delta); });
    });
}

}  // namespace

auto hermite_normal_form(const IntegerMatrix& a) -> Result<HermiteForm> {
    return matrix_fits(a, 60).and_then([&]() -> Result<HermiteForm> { return hermite(a); });
}

auto solve_linear(const IntegerMatrix& a, const std::vector<BigInt>& b)
    -> Result<std::optional<LinearSolution>> {
    using Answer = Result<std::optional<LinearSolution>>;
    return matrix_fits(a, 60).and_then([&]() -> Result<std::optional<LinearSolution>> {
        if (b.size() != a.size()) {
            return fail<std::optional<LinearSolution>>(MathError::domain_error);
        }
        const std::size_t rows = a.size();
        const std::size_t cols = a.front().size();
        IntegerMatrix transposed(cols, std::vector<BigInt>(rows));
        for (std::size_t i = 0; i < rows; ++i) {
            for (std::size_t j = 0; j < cols; ++j) {
                transposed[j][i] = a[i][j];
            }
        }
        // U A^T = H, so A U^T = H^T: solve H^T y = b and put x = U^T y.
        const HermiteForm h = hermite(transposed);
        std::vector<BigInt> residual = b;
        LinearSolution out{std::vector<BigInt>(cols), {}};
        for (std::size_t r = 0; r < h.rank; ++r) {
            const auto lead = std::ranges::find_if(h.form[r], [](const BigInt& v) {
                return !v.is_zero();
            });
            const auto at = static_cast<std::size_t>(lead - h.form[r].begin());
            if (!divides(*lead, residual[at])) {
                return Answer{std::nullopt};
            }
            const BigInt y = quotient(residual[at], *lead);
            subtract_row(residual, h.form[r], y);
            subtract_row(out.particular, h.transform[r], y.negate());
        }
        if (std::ranges::any_of(residual, [](const BigInt& v) { return !v.is_zero(); })) {
            return Answer{std::nullopt};
        }
        out.kernel.assign(h.transform.begin() + static_cast<std::ptrdiff_t>(h.rank),
                          h.transform.end());
        return Answer{std::move(out)};
    });
}

auto pell_fundamental(const BigInt& d) -> Result<IntegerPoint> {
    return check_pell(d).and_then([&](const auto& root) -> Result<IntegerPoint> { return positive_unit(d, root); });
}

auto pell_negative(const BigInt& d) -> Result<std::optional<IntegerPoint>> {
    using Answer = Result<std::optional<IntegerPoint>>;
    return check_pell(d).and_then([&](const auto& root) { return first_unit(d, root); }).and_then([&](const auto& unit) -> Result<std::optional<IntegerPoint>> { return unit.second < 0 ? Answer{unit.first} : Answer{std::nullopt}; });
}

auto pell_general(const BigInt& d, const BigInt& n) -> Result<PellSolutions> {
    return check_pell(d).and_then([&](const auto& root) -> Result<PellSolutions> {
        if (n.abs() > big(1000000000000LL)) {
            return fail<PellSolutions>(MathError::overflow);
        }
        return pell_solve(d, root, n);
    });
}

auto ParametricFamily::at(const BigInt& t) const -> IntegerPoint {
    return {x[0] + t * (x[1] + t * x[2]), y[0] + t * (y[1] + t * y[2])};
}

auto HyperbolicFamilies::at(std::size_t seed, std::int64_t n) const -> Result<IntegerPoint> {
    if (seed >= seeds.size() || a.is_zero() || discriminant.is_zero()) {
        return fail<IntegerPoint>(MathError::domain_error);
    }
    if (n > 1000 || n < -1000) {
        return fail<IntegerPoint>(MathError::overflow);
    }
    IntegerPoint square = n < 0 ? IntegerPoint{unit.x, unit.y.negate()} : unit;
    IntegerPoint p = seeds[seed];
    for (std::int64_t left = std::abs(n); left > 0; left /= 2) {
        if (left % 2 == 1) {
            p = times_unit(discriminant, p, square);
        }
        if (left > 1) {
            square = times_unit(discriminant, square, square);
        }
    }
    return ((p.x - shift).divide(discriminant)).and_then([&](const auto& y) -> Result<IntegerPoint> {
        IntegerPoint out{quotient(p.y - d - b * y, big(2) * a), y};
        if (swapped) {
            std::swap(out.x, out.y);
        }
        return std::move(out);
    });
}

auto solve_binary_quadratic(const BigInt& a, const BigInt& b, const BigInt& c, const BigInt& d,
                            const BigInt& e, const BigInt& f) -> Result<QuadraticSolutions> {
    for (const BigInt& v : {a, b, c, d, e, f}) {
        if (v.abs() > big(10000)) {
            return fail<QuadraticSolutions>(MathError::overflow);
        }
    }
    auto out = solve_quadratic(a, b, c, d, e, f);
    if (out) {
        auto& points = out->points;
        std::ranges::sort(points, [](const IntegerPoint& p, const IntegerPoint& q) {
            return std::tie(p.x, p.y) < std::tie(q.x, q.y);
        });
        const auto repeated = std::ranges::unique(points);
        points.erase(repeated.begin(), repeated.end());
    }
    return out;
}

auto sum_of_two_squares(const BigInt& n) -> Result<std::optional<std::array<BigInt, 2>>> {
    return check_square_argument(n).and_then([&]() -> Result<std::optional<std::array<BigInt, 2>>> {
        return two_squares(n, {.trial_limit = 100000,
                               .rho_iterations = 20000,
                               .p1_bound = 5000,
                               .ecm_bound = 500,
                               .ecm_curves = 6});
    });
}

auto sum_of_three_squares(const BigInt& n) -> Result<std::optional<std::array<BigInt, 3>>> {
    return check_square_argument(n).and_then([&]() -> Result<std::optional<std::array<BigInt, 3>>> { return three_squares(n); });
}

auto sum_of_four_squares(const BigInt& n) -> Result<std::array<BigInt, 4>> {
    return check_square_argument(n).and_then([&]() -> Result<std::array<BigInt, 4>> {
        // Three squares suffice except for 4^a (8 b + 7), where (2^a)^2 is set aside first.
        const auto [a, m] = power_of_four(n);
        const BigInt extra = remainder(m, big(8)) == big(7) ? big(2).pow(a) : BigInt{};
        const auto three = three_squares(n - extra * extra);
        if (!three || !*three) {
            return fail<std::array<BigInt, 4>>(MathError::not_converged);
        }
        std::array<BigInt, 4> out{(**three)[0], (**three)[1], (**three)[2], extra};
        std::ranges::sort(out);
        return std::move(out);
    });
}

auto two_squares_count(const BigInt& n) -> Result<BigInt> {
    if (n.sign() <= 0) {
        return fail<BigInt>(MathError::domain_error);
    }
    return check_square_argument(n).and_then([&]() -> Result<BigInt> {
        const auto f = integers::factor(n);
        if (!f || !f->complete()) {
            return fail<BigInt>(MathError::not_converged);
        }
        BigInt count = big(4);
        for (const auto& [p, e, proved] : f->primes) {
            const BigInt r = remainder(p, big(4));
            if (r == one()) {
                count = count * big(e + 1);
            } else if (r == big(3) && e % 2 == 1) {
                return BigInt{};
            }
        }
        return std::move(count);
    });
}

auto four_squares_count(const BigInt& n) -> Result<BigInt> {
    if (n.sign() <= 0) {
        return fail<BigInt>(MathError::domain_error);
    }
    return check_square_argument(n).and_then([&]() -> Result<BigInt> {
        // 8 times the sum of the divisors not divisible by 4 (Jacobi).
        BigInt odd = n;
        bool even = false;
        while (divides(big(2), odd)) {
            odd = quotient(odd, big(2));
            even = true;
        }
        return integers::divisor_sigma(odd, 1).transform([&](const BigInt& s) {
            return big(even ? 24 : 8) * s;
        });
    });
}

auto primitive_pythagorean_triples(std::uint64_t limit)
    -> Result<std::vector<PythagoreanTriple>> {
    if (limit > 1000000) {
        return fail<std::vector<PythagoreanTriple>>(MathError::overflow);
    }
    std::vector<std::array<std::uint64_t, 3>> found;
    for (std::uint64_t m = 2; m * m < limit; ++m) {
        for (std::uint64_t n = 1 + m % 2; n < m && m * m + n * n <= limit; n += 2) {
            if (std::gcd(m, n) == 1) {
                found.push_back({m * m + n * n, m * m - n * n, 2 * m * n});
            }
        }
    }
    std::ranges::sort(found);
    std::vector<PythagoreanTriple> out;
    for (const auto& [c, a, b] : found) {
        out.push_back({BigInt::from_u64(a), BigInt::from_u64(b), BigInt::from_u64(c)});
    }
    return out;
}

auto pythagorean_parameters(const BigInt& a, const BigInt& b, const BigInt& c)
    -> Result<std::optional<PythagoreanParameters>> {
    using Answer = Result<std::optional<PythagoreanParameters>>;
    static const BigInt bound = big(2).pow(2048);
    if (a.abs() >= bound || b.abs() >= bound || c.abs() >= bound) {
        return fail<std::optional<PythagoreanParameters>>(MathError::overflow);
    }
    if (a.sign() <= 0 || b.sign() <= 0 || c.sign() <= 0 || a * a + b * b != c * c) {
        return Answer{std::nullopt};
    }
    const BigInt k = BigInt::gcd(a, BigInt::gcd(b, c));
    BigInt odd = quotient(a, k);
    if (divides(big(2), odd)) {
        odd = quotient(b, k);
    }
    // m^2 = (c + odd) / 2, n^2 = (c - odd) / 2.
    const BigInt h = quotient(c, k);
    const BigInt m = square_root(quotient(h + odd, big(2)));
    const BigInt n = square_root(quotient(h - odd, big(2)));
    return Answer{PythagoreanParameters{m, n, k}};
}

auto frobenius_number(const std::vector<std::uint64_t>& coins) -> Result<std::int64_t> {
    return coprime_coins(coins).transform([](const Residues& r) {
        return static_cast<std::int64_t>(std::ranges::max(r.least)) -
               static_cast<std::int64_t>(r.base);
    });
}

auto frobenius_gaps(const std::vector<std::uint64_t>& coins) -> Result<BigInt> {
    return coprime_coins(coins).transform([](const Residues& r) {
        BigInt total;
        for (const std::uint64_t v : r.least) {
            total = total + BigInt::from_u64(v / r.base);
        }
        return total;
    });
}

auto coin_representation(const std::vector<std::uint64_t>& coins, std::uint64_t n)
    -> Result<std::optional<std::vector<std::uint64_t>>> {
    using Answer = Result<std::optional<std::vector<std::uint64_t>>>;
    return check_coins(coins).and_then([&]() -> Result<std::optional<std::vector<std::uint64_t>>> {
        const Residues r = residues(coins);
        const std::uint64_t slot = n % r.base;
        if (r.least[slot] > n) {
            return Answer{std::nullopt};
        }
        std::vector<std::uint64_t> counts(coins.size());
        const auto smallest =
            static_cast<std::size_t>(std::ranges::min_element(coins) - coins.begin());
        counts[smallest] = (n - r.least[slot]) / r.base;
        for (std::uint64_t value = r.least[slot]; value != 0;) {
            const std::uint64_t at = value % r.base;
            const std::size_t coin = r.last[at];
            ++counts[coin];
            value -= coins[coin];
        }
        return Answer{std::move(counts)};
    });
}

auto cyclotomic_polynomial(std::uint64_t n) -> Result<std::vector<BigInt>> {
    if (n == 0) {
        return fail<std::vector<BigInt>>(MathError::domain_error);
    }
    if (n > kMaxOrder) {
        return fail<std::vector<BigInt>>(MathError::overflow);
    }
    return cyclotomic(n);
}

auto cyclotomic_reduce(std::uint64_t order, const std::vector<BigInt>& values)
    -> Result<CyclotomicInteger> {
    if (order == 0) {
        return fail<CyclotomicInteger>(MathError::domain_error);
    }
    if (order > kMaxOrder || values.size() > 4 * kMaxOrder) {
        return fail<CyclotomicInteger>(MathError::overflow);
    }
    std::vector<BigInt> folded(order);
    for (std::size_t k = 0; k < values.size(); ++k) {
        const std::size_t at = k % order;
        folded[at] = folded[at] + values[k];
    }
    return reduce_cyclotomic(order, std::move(folded));
}

auto cyclotomic_add(const CyclotomicInteger& a, const CyclotomicInteger& b)
    -> Result<CyclotomicInteger> {
    return check_cyclotomic(a).and_then([&]() -> Result<CyclotomicInteger> {
        if (a.order != b.order || a.coefficients.size() != b.coefficients.size()) {
            return fail<CyclotomicInteger>(MathError::domain_error);
        }
        CyclotomicInteger out = a;
        for (auto&& [x, y] : std::views::zip(out.coefficients, b.coefficients)) {
            x = x + y;
        }
        return std::move(out);
    });
}

auto cyclotomic_multiply(const CyclotomicInteger& a, const CyclotomicInteger& b)
    -> Result<CyclotomicInteger> {
    return check_cyclotomic(a).and_then([&]() -> Result<CyclotomicInteger> {
        if (a.order != b.order || a.coefficients.size() != b.coefficients.size()) {
            return fail<CyclotomicInteger>(MathError::domain_error);
        }
        std::vector<BigInt> product(a.order);
        for (std::size_t i = 0; i < a.coefficients.size(); ++i) {
            if (a.coefficients[i].is_zero()) {
                continue;
            }
            for (std::size_t j = 0; j < b.coefficients.size(); ++j) {
                const std::size_t at = (i + j) % a.order;
                product[at] = product[at] + a.coefficients[i] * b.coefficients[j];
            }
        }
        return reduce_cyclotomic(a.order, std::move(product));
    });
}

auto cyclotomic_conjugate(const CyclotomicInteger& a) -> Result<CyclotomicInteger> {
    return check_cyclotomic(a).and_then([&]() -> Result<CyclotomicInteger> {
        std::vector<BigInt> mirrored(a.order);
        for (std::size_t i = 0; i < a.coefficients.size(); ++i) {
            const std::size_t at = (a.order - i) % a.order;
            mirrored[at] = a.coefficients[i];
        }
        return reduce_cyclotomic(a.order, std::move(mirrored));
    });
}

namespace {

auto character_of(std::uint64_t q, std::uint64_t index, const std::vector<Factor>& generators) -> Result<DirichletCharacter> {
    std::uint64_t count = 1;
    std::uint64_t exponent = 1;
    for (const Factor& g : generators) {
        count *= g.order;
        exponent = std::lcm(exponent, g.order);
    }
    if (index >= count) {
        return fail<DirichletCharacter>(MathError::domain_error);
    }
    DirichletCharacter chi{q, exponent, std::vector<std::optional<std::uint64_t>>(q)};
    // The digits of the index in the mixed radix of the orders are the images of the generators.
    std::vector<std::pair<std::uint64_t, std::uint64_t>> elements{{1 % q, 0}};
    std::uint64_t digits = index;
    for (const Factor& g : generators) {
        const std::uint64_t image = digits % g.order * (exponent / g.order);
        digits /= g.order;
        std::vector<std::pair<std::uint64_t, std::uint64_t>> next;
        next.reserve(elements.size() * g.order);
        for (const auto& [x, e] : elements) {
            std::uint64_t y = x;
            std::uint64_t f = e;
            for (std::uint64_t i = 0; i < g.order; ++i) {
                next.emplace_back(y, f);
                y = y * g.generator % q;
                f = (f + image) % exponent;
            }
        }
        elements = std::move(next);
    }
    for (const auto& [x, e] : elements) {
        chi.exponents[x] = e;
    }
    return chi;
}

}  // namespace

auto dirichlet_character(std::uint64_t q, std::uint64_t index) -> Result<DirichletCharacter> {
    if (q == 0) {
        return fail<DirichletCharacter>(MathError::domain_error);
    }
    if (q > kMaxOrder) {
        return fail<DirichletCharacter>(MathError::overflow);
    }
    return unit_generators(q).and_then([&](const std::vector<Factor>& generators) { return character_of(q, index, generators); });
}

auto character_value(const DirichletCharacter& chi, const BigInt& n)
    -> Result<std::optional<std::uint64_t>> {
    return check_character(chi).and_then([&]() -> Result<std::optional<std::uint64_t>> {
        const std::uint64_t at = to_u64(reduce(n, BigInt::from_u64(chi.modulus)));
        return chi.exponents[at];
    });
}

auto character_order(const DirichletCharacter& chi) -> Result<std::uint64_t> {
    return check_character(chi).and_then([&]() -> Result<std::uint64_t> {
        std::uint64_t common = chi.root_order;
        for (const auto& e : chi.exponents) {
            common = std::gcd(common, e.value_or(0));
        }
        return chi.root_order / common;
    });
}

auto character_conductor(const DirichletCharacter& chi) -> Result<std::uint64_t> {
    return check_character(chi).and_then([&]() -> Result<std::uint64_t> {
        // chi comes from d | q when it is trivial on the units that are 1 modulo d.
        for (std::uint64_t d = 1; d <= chi.modulus; ++d) {
            if (chi.modulus % d != 0) {
                continue;
            }
            bool trivial = true;
            for (std::uint64_t a = 1 % d; a < chi.modulus && trivial; a += d) {
                trivial = chi.exponents[a].value_or(0) == 0;
            }
            if (trivial) {
                return d;
            }
        }
        return chi.modulus;
    });
}

auto gauss_sum(const DirichletCharacter& chi, const BigInt& n) -> Result<CyclotomicInteger> {
    return check_character(chi).and_then([&]() -> Result<CyclotomicInteger> {
        const std::uint64_t order = std::lcm(chi.root_order, chi.modulus);
        if (order > kMaxOrder) {
            return fail<CyclotomicInteger>(MathError::overflow);
        }
        const std::uint64_t shift = to_u64(reduce(n, BigInt::from_u64(chi.modulus)));
        std::vector<BigInt> sum(order);
        for (std::uint64_t a = 0; a < chi.modulus; ++a) {
            if (!chi.exponents[a]) {
                continue;
            }
            const std::uint64_t at = (*chi.exponents[a] * (order / chi.root_order) +
                                      a * shift % chi.modulus * (order / chi.modulus)) %
                                     order;
            sum[at] = sum[at] + one();
        }
        return reduce_cyclotomic(order, std::move(sum));
    });
}

auto lll_reduce(const IntegerMatrix& basis, const BigRational& delta) -> Result<IntegerMatrix> {
    return reduce_basis(basis, delta);
}

auto lll_reduce(const IntegerMatrix& basis) -> Result<IntegerMatrix> {
    return Rat::make(big(3), big(4)).and_then([&](const Rat& delta) { return reduce_basis(basis, delta); });
}

auto is_lll_reduced(const IntegerMatrix& basis, const BigRational& delta) -> Result<bool> {
    return matrix_fits(basis, 30).and_then([&] { return orthogonalize(basis); }).transform([&](const Orthogonal& state) {
        const auto& [mu, norm] = state;
        for (std::size_t k = 1; k < basis.size(); ++k) {
            for (std::size_t j = 0; j < k; ++j) {
                if (mu[k][j].multiply(mu[k][j]).multiply(Rat::from_int(4)) > Rat::from_int(1)) {
                    return false;
                }
            }
            const std::size_t p = k - 1;
            const Rat m = mu[k][p];
            if (norm[k] < delta.subtract(m.multiply(m)).multiply(norm[p])) {
                return false;
            }
        }
        return true;
    });
}

namespace {

// The shortest vector of the lattice with the reduced basis b.
auto shortest_combination(const IntegerMatrix& b, const Orthogonal& state) -> Result<std::vector<BigInt>> {
    const auto& [mu, norm] = state;
    const std::size_t n = b.size();
    std::vector<BigInt> best = b.front();
    Rat bound = rat(dot(best, best));
    std::vector<BigInt> x(n);
    std::size_t nodes = 0;
    bool exhausted = false;
    // Fincke-Pohst: the coefficient of b_i is within reach of the centre fixed by the later ones.
    const std::function<void(std::size_t, const Rat&)> descend = [&](std::size_t level,
                                                                      const Rat& used) {
        const std::size_t i = level - 1;
        Rat centre;
        for (std::size_t j = i + 1; j < n; ++j) {
            centre = centre.subtract(rat(x[j]).multiply(mu[j][i]));
        }
        const BigInt start = nearest(centre);
        for (const BigInt& direction : {one(), one().negate()}) {
            BigInt value = direction.is_negative() ? start - one() : start;
            for (;; value = value + direction) {
                if (++nodes > 1000000) {
                    exhausted = true;
                    return;
                }
                const Rat offset = rat(value).subtract(centre);
                const Rat length = used.add(offset.multiply(offset).multiply(norm[i]));
                if (length > bound) {
                    break;
                }
                x[i] = value;
                if (i > 0) {
                    descend(i, length);
                    if (exhausted) {
                        return;
                    }
                } else if (std::ranges::any_of(x, [](const BigInt& v) { return !v.is_zero(); }) &&
                           length < bound) {
                    bound = length;
                    std::vector<BigInt> v(b.front().size());
                    for (std::size_t j = 0; j < n; ++j) {
                        subtract_row(v, b[j], x[j].negate());
                    }
                    best = std::move(v);
                }
            }
        }
        x[i] = BigInt{};
    };
    descend(n, Rat{});
    if (exhausted) {
        return fail<std::vector<BigInt>>(MathError::not_converged);
    }
    return best;
}

}  // namespace

auto shortest_vector(const IntegerMatrix& basis) -> Result<std::vector<BigInt>> {
    return matrix_fits(basis, 30).and_then([&]() -> Result<std::vector<BigInt>> {
        if (basis.size() > 10) {
            return fail<std::vector<BigInt>>(MathError::overflow);
        }
        return lll_reduce(basis).and_then([](const IntegerMatrix& b) {
            return orthogonalize(b).and_then([&](const Orthogonal& state) { return shortest_combination(b, state); });
        });
    });
}

}  // namespace nimblecas::diophantine
