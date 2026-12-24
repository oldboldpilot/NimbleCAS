// Fuzz tests for nimblecas.diophantine (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Solutions are substituted back and compared with a search of a box; lattices are compared
// through their Hermite forms.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.diophantine;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;
using namespace nimblecas::diophantine;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto to_i64(const BigInt& v) -> i64 { return std::stoll(v.to_string()); }

// Rows of the given width cut from a flat list of entries.
auto matrix(const std::vector<i64>& entries, i64 width) -> IntegerMatrix {
    IntegerMatrix out;
    const auto w = static_cast<std::size_t>(width);
    for (std::size_t at = 0; at + w <= entries.size(); at += w) {
        out.emplace_back();
        for (const i64 v : std::span(entries).subspan(at, w)) {
            out.back().push_back(big(v));
        }
    }
    return out;
}
auto image_of(const IntegerMatrix& a, const std::vector<BigInt>& x) -> std::vector<BigInt> {
    std::vector<BigInt> out;
    for (const auto& r : a) {
        BigInt sum;
        for (const auto& [u, v] : std::views::zip(r, x)) {
            sum = sum + u * v;
        }
        out.push_back(sum);
    }
    return out;
}
auto product(const IntegerMatrix& a, const IntegerMatrix& b) -> IntegerMatrix {
    IntegerMatrix out;
    for (const auto& r : a) {
        std::vector<BigInt> sum(b.front().size());
        for (const auto& [u, row] : std::views::zip(r, b)) {
            for (auto&& [s, v] : std::views::zip(sum, row)) {
                s = s + u * v;
            }
        }
        out.push_back(std::move(sum));
    }
    return out;
}
// The non-zero rows of the Hermite form: equal exactly when two row lattices are.
auto lattice(const IntegerMatrix& a) -> IntegerMatrix {
    const auto h = hermite_normal_form(a);
    if (!h) {
        return {};
    }
    return {h->form.begin(), h->form.begin() + static_cast<std::ptrdiff_t>(h->rank)};
}

auto hermite(const std::vector<i64>& entries, i64 width) -> fuzz::Verdict {
    const IntegerMatrix a = matrix(entries, width);
    const auto h = hermite_normal_form(a);
    if (a.empty()) {
        return holds(!h && h == std::unexpected(MathError::domain_error), "accepted an empty matrix");
    }
    if (!h) {
        return "refused";
    }
    if (product(h->transform, a) != h->form) {
        return "H != U A";
    }
    // A unimodular matrix has the identity as its Hermite form.
    const auto u = hermite_normal_form(h->transform);
    for (std::size_t i = 0; u && i < a.size(); ++i) {
        for (std::size_t j = 0; j < a.size(); ++j) {
            if (u->form[i][j] != big(i == j ? 1 : 0)) {
                return "U is not unimodular";
            }
        }
    }
    std::size_t next = 0;
    for (std::size_t i = 0; i < h->form.size(); ++i) {
        const auto& r = h->form[i];
        const auto lead = std::ranges::find_if(r, [](const BigInt& v) { return !v.is_zero(); });
        if (i >= h->rank) {
            if (lead != r.end()) {
                return "a row below the rank is not zero";
            }
            continue;
        }
        const auto at = static_cast<std::size_t>(lead - r.begin());
        if (lead == r.end() || at < next || lead->sign() < 0) {
            return "not in echelon form with positive pivots";
        }
        for (std::size_t k = 0; k < i; ++k) {
            if (h->form[k][at].sign() < 0 || h->form[k][at] >= *lead) {
                return "an entry above a pivot is not reduced";
            }
        }
        next = at + 1;
    }
    return fuzz::pass();
}

auto linear(const std::vector<i64>& entries, i64 width, const std::vector<i64>& seed)
    -> fuzz::Verdict {
    const IntegerMatrix a = matrix(entries, width);
    if (a.empty()) {
        return fuzz::skip();
    }
    // Half of the right-hand sides are A x for a known x, so that solutions exist.
    std::vector<BigInt> known(static_cast<std::size_t>(width));
    for (auto&& [k, v] : std::views::zip(known, seed)) {
        k = big(v);
    }
    std::vector<BigInt> b = image_of(a, known);
    const bool solvable = seed.empty() || seed.front() % 2 == 0;
    if (!solvable) {
        b.front() = b.front() + big(1);
    }
    const auto s = solve_linear(a, b);
    if (!s) {
        return "refused";
    }
    if (!*s) {
        return holds(!solvable, "missed a solution");
    }
    const LinearSolution& found = **s;
    if (image_of(a, found.particular) != b) {
        return "the particular solution is wrong";
    }
    for (const auto& k : found.kernel) {
        if (std::ranges::any_of(image_of(a, k), [](const BigInt& v) { return !v.is_zero(); })) {
            return "a kernel vector is wrong";
        }
    }
    const auto h = hermite_normal_form(a);
    if (!h || found.kernel.size() != known.size() - h->rank) {
        return "the kernel has the wrong rank";
    }
    if (!solvable) {
        return fuzz::pass();
    }
    // known - particular lies in the kernel lattice.
    std::vector<BigInt> difference;
    for (const auto& [k, p] : std::views::zip(known, found.particular)) {
        difference.push_back(k - p);
    }
    if (found.kernel.empty()) {
        return holds(std::ranges::all_of(difference, [](const BigInt& v) { return v.is_zero(); }),
                     "the solution is not unique");
    }
    IntegerMatrix extended = found.kernel;
    extended.push_back(difference);
    return holds(lattice(extended) == lattice(found.kernel), "the kernel basis misses solutions");
}

auto is_square(i64 n) -> bool {
    if (n < 0) {
        return false;
    }
    const auto r = static_cast<i64>(std::llround(std::sqrt(static_cast<double>(n))));
    return r * r == n;
}
auto norm(const BigInt& d, const IntegerPoint& p) -> BigInt { return p.x * p.x - d * p.y * p.y; }

auto pell(i64 d) -> fuzz::Verdict {
    const auto u = pell_fundamental(big(d));
    const auto m = pell_negative(big(d));
    if (d <= 0 || is_square(d)) {
        return holds(!u && !m && u == std::unexpected(MathError::domain_error), "accepted a bad D");
    }
    if (!u || !m) {
        return "refused";
    }
    if (norm(big(d), *u) != big(1) || u->x.sign() <= 0 || u->y.sign() <= 0 ||
        (*m && (norm(big(d), **m) != big(-1) || (**m).y.sign() <= 0))) {
        return "does not satisfy the equation";
    }
    // Minimal: no smaller y gives +1 or -1.
    for (i64 y = 1; y < 20000; ++y) {
        const i64 plus = d * y * y + 1;
        if (is_square(plus) && u->y > big(y)) {
            return "a smaller solution of +1 exists";
        }
        if (is_square(d * y * y - 1) && (!*m || (**m).y > big(y))) {
            return "a smaller solution of -1 exists";
        }
    }
    return fuzz::pass();
}

auto general_pell(i64 d, i64 n) -> fuzz::Verdict {
    if (d <= 0 || is_square(d)) {
        return fuzz::skip();
    }
    const auto s = pell_general(big(d), big(n));
    if (!s) {
        return "refused";
    }
    for (const IntegerPoint& p : s->seeds) {
        if (norm(big(d), p) != big(n)) {
            return "a seed does not satisfy the equation";
        }
    }
    if (n == 0) {
        return holds(s->seeds.size() == 1 && s->seeds.front().x.is_zero(), "N = 0");
    }
    // Two solutions are in one class when their quotient is a unit of norm 1.
    const auto same = [&](const IntegerPoint& a, const IntegerPoint& b) {
        const BigInt u = a.x * b.x - big(d) * a.y * b.y;
        const BigInt v = a.x * b.y - b.x * a.y;
        return u.mod(big(n)).value_or(BigInt::from_i64(-987654321)).is_zero() && v.mod(big(n)).value_or(BigInt::from_i64(-987654321)).is_zero();
    };
    for (std::size_t i = 0; i < s->seeds.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (same(s->seeds[i], s->seeds[j])) {
                return "two seeds of one class";
            }
        }
    }
    for (i64 y = 0; y < 3000; ++y) {
        const i64 square = n + d * y * y;
        if (!is_square(square)) {
            continue;
        }
        const auto x = static_cast<i64>(std::llround(std::sqrt(static_cast<double>(square))));
        for (const i64 sx : {x, -x}) {
            const IntegerPoint p{big(sx), big(y)};
            if (std::ranges::none_of(s->seeds, [&](const IntegerPoint& q) { return same(p, q); })) {
                return "a solution is in no class: " + std::to_string(sx) + " " +
                       std::to_string(y);
            }
        }
    }
    return fuzz::pass();
}

auto value(const std::array<i64, 6>& k, const IntegerPoint& p) -> BigInt {
    return big(k[0]) * p.x * p.x + big(k[1]) * p.x * p.y + big(k[2]) * p.y * p.y +
           big(k[3]) * p.x + big(k[4]) * p.y + big(k[5]);
}

// Whether the returned description holds the point (x, y) of the box.
auto covered(const QuadraticSolutions& s, const IntegerPoint& p) -> bool {
    if (s.every_pair || std::ranges::find(s.points, p) != s.points.end()) {
        return true;
    }
    for (const ParametricFamily& f : s.families) {
        for (i64 t = -400; t <= 400; ++t) {
            if (f.at(big(t)) == p) {
                return true;
            }
        }
    }
    if (!s.hyperbolic) {
        return false;
    }
    for (std::size_t seed = 0; seed < s.hyperbolic->seeds.size(); ++seed) {
        // A point of the box is a small power of the unit times a base solution, so the seed that
        // holds it is one unit period away at most.
        for (const i64 n : {0, -1, 1}) {
            const auto q = s.hyperbolic->at(seed, n);
            if (q && *q == p) {
                return true;
            }
        }
    }
    return false;
}

auto quadratic(i64 a, i64 b, i64 c, i64 d, i64 e, i64 f) -> fuzz::Verdict {
    const std::array<i64, 6> k{a, b, c, d, e, f};
    const auto s = solve_binary_quadratic(big(a), big(b), big(c), big(d), big(e), big(f));
    if (!s) {
        return s == std::unexpected(MathError::not_converged) || s == std::unexpected(MathError::overflow)
                   ? fuzz::skip()
                   : fuzz::Verdict{"refused"};
    }
    const auto solves = [&](const IntegerPoint& p) { return value(k, p).is_zero(); };
    if (!std::ranges::all_of(s->points, solves)) {
        return "a point does not satisfy the equation";
    }
    for (const ParametricFamily& family : s->families) {
        for (i64 t = -5; t <= 5; ++t) {
            if (!solves(family.at(big(t)))) {
                return "a family does not satisfy the equation";
            }
        }
    }
    if (s->hyperbolic) {
        const std::size_t stride = s->hyperbolic->seeds.size() / 40 + 1;
        for (std::size_t seed = 0; seed < s->hyperbolic->seeds.size(); seed += stride) {
            for (i64 n = -2; n <= 2; ++n) {
                const auto p = s->hyperbolic->at(seed, n);
                if (!p || !solves(*p)) {
                    return "a hyperbolic solution does not satisfy the equation";
                }
            }
        }
    }
    if (s->every_pair) {
        return holds(a == 0 && b == 0 && c == 0 && d == 0 && e == 0 && f == 0, "not every pair");
    }
    // Every seed would be searched for every point: too slow when there are thousands of them.
    if (s->hyperbolic && s->hyperbolic->seeds.size() > 200) {
        return fuzz::pass();
    }
    for (i64 x = -30; x <= 30; ++x) {
        for (i64 y = -30; y <= 30; ++y) {
            const i64 v = a * x * x + b * x * y + c * y * y + d * x + e * y + f;
            if (v == 0 && !covered(*s, {big(x), big(y)})) {
                return "missed " + std::to_string(x) + " " + std::to_string(y);
            }
        }
    }
    return fuzz::pass();
}
// The quadratics through a chosen point, so that there is always something to find.
auto quadratic_through(i64 a, i64 b, i64 c, i64 d, i64 e, i64 x, i64 y) -> fuzz::Verdict {
    return quadratic(a, b, c, d, e, -(a * x * x + b * x * y + c * y * y + d * x + e * y));
}
auto degenerate(i64 p, i64 q, i64 r, i64 s, i64 t, i64 u, i64 shift) -> fuzz::Verdict {
    // (p x + q y + r)(s x + t y + u) = shift: square discriminants, lines and parabolas.
    return quadratic(p * s, p * t + q * s, q * t, p * u + r * s, q * u + r * t, r * u - shift);
}

template <std::size_t N>
auto sum_of_squares(const std::array<BigInt, N>& parts) -> BigInt {
    BigInt sum;
    for (const BigInt& v : parts) {
        sum = sum + v * v;
    }
    return sum;
}
auto representable(i64 n, int squares) -> bool {
    if (squares == 0) {
        return n == 0;
    }
    for (i64 x = 0; x * x <= n; ++x) {
        if (representable(n - x * x, squares - 1)) {
            return true;
        }
    }
    return false;
}
auto squares_small(i64 n) -> fuzz::Verdict {
    const auto two = sum_of_two_squares(big(n));
    const auto three = sum_of_three_squares(big(n));
    const auto four = sum_of_four_squares(big(n));
    if (n < 0) {
        return holds(!two && !three && !four && two == std::unexpected(MathError::domain_error),
                     "accepted a negative number");
    }
    if (!two || !three || !four || two->has_value() != representable(n, 2) ||
        three->has_value() != representable(n, 3)) {
        return "wrong verdict";
    }
    if (sum_of_squares(*four) != big(n) || (*two && sum_of_squares(**two) != big(n)) ||
        (*three && sum_of_squares(**three) != big(n))) {
        return "the squares do not add up";
    }
    if (n == 0 || n > 400) {
        return fuzz::pass();
    }
    i64 r2 = 0;
    i64 r4 = 0;
    const auto bound = static_cast<i64>(std::sqrt(static_cast<double>(n)));
    std::map<i64, i64> pairs;
    for (i64 x = -bound; x <= bound; ++x) {
        for (i64 y = -bound; y <= bound; ++y) {
            const i64 norm_of_pair = x * x + y * y;
            ++pairs[norm_of_pair];
        }
    }
    r2 = pairs[n];
    for (const auto& [m, count] : pairs) {
        if (m <= n) {
            r4 += count * (pairs.contains(n - m) ? pairs.at(n - m) : 0);
        }
    }
    return holds(two_squares_count(big(n)) == big(r2) && four_squares_count(big(n)) == big(r4),
                 "the number of representations is wrong");
}
auto squares_large(const BigInt& a) -> fuzz::Verdict {
    const BigInt n = a.abs();
    const auto four = sum_of_four_squares(n);
    const auto three = sum_of_three_squares(n);
    const auto two = sum_of_two_squares(n);
    if (!four) {
        return four == std::unexpected(MathError::not_converged) ? fuzz::skip()
                                                        : fuzz::Verdict{"four squares refused"};
    }
    if (sum_of_squares(*four) != n) {
        return "four squares";
    }
    if (three && *three && sum_of_squares(**three) != n) {
        return "three squares";
    }
    return holds(!two || !*two || sum_of_squares(**two) == n, "two squares");
}

auto triples(i64 limit) -> fuzz::Verdict {
    const auto t = primitive_pythagorean_triples(static_cast<u64>(limit));
    if (!t) {
        return "refused";
    }
    std::size_t brute = 0;
    for (i64 c = 1; c <= limit; ++c) {
        for (i64 a = 1; a < c; a += 2) {
            const i64 square = c * c - a * a;
            if (is_square(square) && std::gcd(a, c) == 1) {
                ++brute;
            }
        }
    }
    for (const auto& [a, b, c] : *t) {
        if (a * a + b * b != c * c || BigInt::gcd(a, b) != big(1)) {
            return "not a primitive triple";
        }
    }
    return holds(t->size() == brute, "a triple is missing");
}
auto parameters(i64 m, i64 n, i64 k, i64 offset) -> fuzz::Verdict {
    const i64 a = k * (m * m - n * n);
    const i64 b = 2 * k * m * n;
    const i64 c = k * (m * m + n * n) + offset;
    const auto p = pythagorean_parameters(big(a), big(b), big(c));
    if (!p) {
        return "refused";
    }
    if (a <= 0 || b <= 0 || c <= 0 || a * a + b * b != c * c) {
        return holds(!*p, "parameters of a non-triple");
    }
    if (!*p) {
        return "missed a triple";
    }
    const BigInt odd = (**p).k * ((**p).m * (**p).m - (**p).n * (**p).n);
    const BigInt even = (**p).k * big(2) * (**p).m * (**p).n;
    return (((**p).m - (**p).n).mod(big(2))).transform([&](const auto& value) -> fuzz::Verdict { return holds(((odd == big(a) && even == big(b)) || (odd == big(b) && even == big(a))) &&
                     BigInt::gcd((**p).m, (**p).n) == big(1) &&
                     value != BigInt{},
                 "the parameters do not give the triple"); }).value_or(fuzz::Verdict{"mod gives an error"});
}

auto coins(const std::vector<i64>& values, i64 n) -> fuzz::Verdict {
    std::vector<u64> c;
    std::ranges::transform(values, std::back_inserter(c),
                           [](i64 v) { return static_cast<u64>(v); });
    const auto rep = coin_representation(c, static_cast<u64>(n));
    const auto top = frobenius_number(c);
    const auto gaps = frobenius_gaps(c);
    if (c.empty()) {
        return holds(!rep && !top && !gaps, "accepted no coins");
    }
    std::vector<bool> can(20001);
    can[0] = true;
    for (std::size_t v = 1; v < can.size(); ++v) {
        can[v] = std::ranges::any_of(c, [&](u64 coin) {
            const std::size_t rest = v - coin;
            return coin <= v && can[rest];
        });
    }
    const auto at = static_cast<std::size_t>(n);
    if (!rep || rep->has_value() != can[at]) {
        return "representability is wrong";
    }
    if (*rep) {
        u64 sum = 0;
        for (const auto& [count, coin] : std::views::zip(**rep, c)) {
            sum += count * coin;
        }
        if (sum != static_cast<u64>(n)) {
            return "the representation does not add up";
        }
    }
    if (std::ranges::fold_left(c, u64{0}, [](u64 a, u64 b) { return std::gcd(a, b); }) != 1) {
        return holds(!top && !gaps && top == std::unexpected(MathError::domain_error), "gcd above 1");
    }
    i64 largest = -1;
    i64 count = 0;
    for (std::size_t v = 0; v < can.size(); ++v) {
        if (!can[v]) {
            largest = static_cast<i64>(v);
            ++count;
        }
    }
    return holds(top == largest && gaps == big(count), "Frobenius number or gap count");
}

auto cyclotomic(i64 n) -> fuzz::Verdict {
    // The product of Phi_d over the divisors d of n is x^n - 1.
    std::vector<BigInt> all{big(1)};
    for (i64 d = 1; d <= n; ++d) {
        if (n % d != 0) {
            continue;
        }
        const auto phi = cyclotomic_polynomial(static_cast<u64>(d));
        if (!phi) {
            return "refused";
        }
        std::vector<BigInt> next(all.size() + phi->size() - 1);
        for (std::size_t i = 0; i < all.size(); ++i) {
            for (std::size_t j = 0; j < phi->size(); ++j) {
                const std::size_t at = i + j;
                next[at] = next[at] + all[i] * (*phi)[j];
            }
        }
        all = std::move(next);
    }
    std::vector<BigInt> want(static_cast<std::size_t>(n) + 1);
    want.front() = big(-1);
    want.back() = big(1);
    return holds(all == want, "the product over the divisors is not x^n - 1");
}
auto ring(i64 m, const std::vector<i64>& a, const std::vector<i64>& b) -> fuzz::Verdict {
    const auto order = static_cast<u64>(m);
    const auto element = [&](const std::vector<i64>& v) {
        std::vector<BigInt> c;
        std::ranges::transform(v, std::back_inserter(c), big);
        return cyclotomic_reduce(order, c);
    };
    const auto x = element(a);
    const auto y = element(b);
    if (!x || !y) {
        return "refused";
    }
    // Compared through the complex embedding zeta = e^(2 pi i / m).
    const auto embed = [&](const CyclotomicInteger& z) {
        std::complex<double> sum;
        double k = 0;
        for (const BigInt& c : z.coefficients) {
            sum += static_cast<double>(to_i64(c)) *
                   std::polar(1.0, 2 * std::numbers::pi * k / static_cast<double>(m));
            k += 1;
        }
        return sum;
    };
    const auto raw = [&](const std::vector<i64>& v) {
        std::complex<double> sum;
        double k = 0;
        for (const i64 c : v) {
            sum += static_cast<double>(c) *
                   std::polar(1.0, 2 * std::numbers::pi * k / static_cast<double>(m));
            k += 1;
        }
        return sum;
    };
    const auto sum = cyclotomic_add(*x, *y);
    const auto times = cyclotomic_multiply(*x, *y);
    const auto mirror = cyclotomic_conjugate(*x);
    if (!sum || !times || !mirror) {
        return "refused an operation";
    }
    const auto near = [](std::complex<double> u, std::complex<double> v) {
        return std::abs(u - v) < 1e-6 * (1 + std::abs(v));
    };
    return holds(near(embed(*x), raw(a)) && near(embed(*sum), raw(a) + raw(b)) &&
                     near(embed(*times), raw(a) * raw(b)) &&
                     near(embed(*mirror), std::conj(raw(a))),
                 "the embedding is not a ring homomorphism");
}

auto characters(i64 q, i64 i, i64 j, i64 a, i64 b) -> fuzz::Verdict {
    const auto modulus = static_cast<u64>(q);
    u64 phi = 0;
    for (i64 x = 0; x < q; ++x) {
        phi += std::gcd(x, q) == 1 ? 1 : 0;
    }
    const auto chi = dirichlet_character(modulus, static_cast<u64>(i) % phi);
    const auto psi = dirichlet_character(modulus, static_cast<u64>(j) % phi);
    if (!chi || !psi || dirichlet_character(modulus, phi)) {
        return "the characters are not indexed 0 .. phi(q) - 1";
    }
    const auto x = character_value(*chi, big(a));
    const auto y = character_value(*chi, big(b));
    const auto xy = character_value(*chi, big(a * b));
    if (!x || !y || !xy || x->has_value() != (std::gcd(a, q) == 1)) {
        return "value";
    }
    if (*x && *y && *xy != std::optional{(**x + **y) % chi->root_order}) {
        return "not multiplicative";
    }
    // Orthogonality: the sum of chi conj(psi) over the residues is phi or 0.
    std::vector<BigInt> sum(chi->root_order);
    for (i64 r = 0; r < q; ++r) {
        const auto at = static_cast<std::size_t>(r);
        if (chi->exponents[at]) {
            const u64 e = (*chi->exponents[at] + chi->root_order - *psi->exponents[at]) %
                          chi->root_order;
            sum[e] = sum[e] + big(1);
        }
    }
    const auto total = cyclotomic_reduce(chi->root_order, sum);
    const auto want = cyclotomic_reduce(chi->root_order,
                                        {big(*chi == *psi ? static_cast<i64>(phi) : 0)});
    if (!total || !want || *total != *want) {
        return "orthogonality";
    }
    // Order and conductor from their definitions.
    const auto order = character_order(*chi);
    const auto conductor = character_conductor(*chi);
    if (!order || !conductor) {
        return "refused order or conductor";
    }
    u64 least = 0;
    for (u64 n = 1; least == 0; ++n) {
        if (std::ranges::all_of(chi->exponents, [&](const auto& e) {
                return !e || *e * n % chi->root_order == 0;
            })) {
            least = n;
        }
    }
    u64 smallest = 0;
    for (u64 d = 1; smallest == 0; ++d) {
        if (modulus % d != 0) {
            continue;
        }
        bool factors = true;
        for (u64 r = 0; r < modulus; ++r) {
            for (u64 s = r % d; s < modulus; s += d) {
                factors = factors && (!chi->exponents[r] || !chi->exponents[s] ||
                                      chi->exponents[r] == chi->exponents[s]);
            }
        }
        smallest = factors ? d : 0;
    }
    return holds(*order == least && *conductor == smallest, "order or conductor");
}
// |G(chi, n)|^2 = q for a primitive chi and n prime to q, and the sum is the defining one.
auto gauss(i64 q, i64 i, i64 shift) -> fuzz::Verdict {
    const auto modulus = static_cast<u64>(q);
    u64 phi = 0;
    for (i64 x = 0; x < q; ++x) {
        phi += std::gcd(x, q) == 1 ? 1 : 0;
    }
    const auto chi = dirichlet_character(modulus, static_cast<u64>(i) % phi);
    if (!chi) {
        return "refused";
    }
    const auto g = gauss_sum(*chi, big(shift));
    if (!g) {
        return g == std::unexpected(MathError::overflow) ? fuzz::skip() : fuzz::Verdict{"refused"};
    }
    const auto cyclotomic_conjugate_result = cyclotomic_conjugate(*g);
    if (!cyclotomic_conjugate_result) { return "cyclotomic_conjugate gives an error"; }
    const auto size = cyclotomic_multiply(*g, *cyclotomic_conjugate_result);
    const bool primitive = character_conductor(*chi) == modulus;
    if (primitive && std::gcd(shift, q) == 1 && size != cyclotomic_reduce(g->order, {big(q)})) {
        return "|G|^2 != q";
    }
    // The definition, evaluated in complex arithmetic.
    std::complex<double> want;
    for (i64 a = 0; a < q; ++a) {
        const auto at = static_cast<std::size_t>(a);
        if (chi->exponents[at]) {
            const double angle = static_cast<double>(*chi->exponents[at]) /
                                     static_cast<double>(chi->root_order) +
                                 static_cast<double>(a * shift) / static_cast<double>(q);
            want += std::polar(1.0, 2 * std::numbers::pi * angle);
        }
    }
    std::complex<double> got;
    double k = 0;
    for (const BigInt& c : g->coefficients) {
        got += static_cast<double>(to_i64(c)) *
               std::polar(1.0, 2 * std::numbers::pi * k / static_cast<double>(g->order));
        k += 1;
    }
    return holds(std::abs(got - want) < 1e-6, "not the defining sum");
}

auto lattices(const std::vector<i64>& entries, i64 width, i64 quarters) -> fuzz::Verdict {
    const IntegerMatrix a = matrix(entries, width);
    const auto delta = BigRational::make(big(quarters), big(20));
    if (!delta) { return "make gives an error"; }
    const auto r = lll_reduce(a, *delta);
    const auto h = hermite_normal_form(a);
    if (!h || h->rank < a.size()) {
        return holds(!r, "reduced a dependent basis");
    }
    if (quarters <= 5 || quarters > 20) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "accepted a bad delta");
    }
    if (!r) {
        return "refused";
    }
    if (lattice(*r) != lattice(a)) {
        return "another lattice";
    }
    const auto plain = lll_reduce(a);
    return BigRational::make(big(3), big(4)).transform([&](const auto& value) -> fuzz::Verdict { return holds(is_lll_reduced(*r, *delta) == true && plain &&
                     is_lll_reduced(*plain, value) == true,
                 "not reduced"); }).value_or(fuzz::Verdict{"make gives an error"});
}
// The Lovasz and size conditions recomputed in double arithmetic on small bases.
auto reducedness(const std::vector<i64>& entries, i64 width) -> fuzz::Verdict {
    const IntegerMatrix a = matrix(entries, width);
    const auto delta = BigRational::make(big(3), big(4));
    if (!delta) { return "make gives an error"; }
    const auto got = is_lll_reduced(a, *delta);
    const auto h = hermite_normal_form(a);
    if (!h || h->rank < a.size()) {
        return holds(!got, "judged a dependent basis");
    }
    std::vector<std::vector<double>> star;
    std::vector<double> norms;
    bool want = true;
    bool close = false;
    for (const auto& row : a) {
        std::vector<double> v;
        std::ranges::transform(row, std::back_inserter(v),
                               [](const BigInt& x) { return static_cast<double>(to_i64(x)); });
        std::vector<double> w = v;
        double last = 0;
        for (const auto& [s, n] : std::views::zip(star, norms)) {
            const double mu = std::inner_product(v.begin(), v.end(), s.begin(), 0.0) / n;
            want = want && std::abs(mu) <= 0.5 + 1e-9;
            close = close || std::abs(std::abs(mu) - 0.5) < 1e-6;
            for (auto&& [x, y] : std::views::zip(w, s)) {
                x -= mu * y;
            }
            last = mu;
        }
        const double n = std::inner_product(w.begin(), w.end(), w.begin(), 0.0);
        if (!norms.empty()) {
            const double slack = n - (0.75 - last * last) * norms.back();
            want = want && slack >= -1e-9;
            close = close || std::abs(slack) < 1e-6;
        }
        star.push_back(w);
        norms.push_back(n);
    }
    return close ? fuzz::skip() : holds(got == want, "differs from floating point");
}
auto shortest(const std::vector<i64>& entries, i64 width) -> fuzz::Verdict {
    const IntegerMatrix a = matrix(entries, width);
    const auto v = shortest_vector(a);
    const auto h = hermite_normal_form(a);
    if (!h || h->rank < a.size()) {
        return holds(!v, "a dependent basis");
    }
    if (!v) {
        return "refused";
    }
    const auto length = [](const std::vector<BigInt>& x) {
        BigInt sum;
        for (const BigInt& c : x) {
            sum = sum + c * c;
        }
        return sum;
    };
    IntegerMatrix extended = a;
    extended.push_back(*v);
    if (length(*v).is_zero() || lattice(extended) != lattice(a)) {
        return "not a non-zero vector of the lattice";
    }
    // Every combination with small coefficients of a reduced basis.
    const auto reduced = lll_reduce(a);
    std::size_t combinations = 1;
    for (std::size_t i = 0; i < a.size(); ++i) {
        combinations *= 9;
    }
    for (std::size_t code = 0; code < combinations; ++code) {
        std::vector<BigInt> w(a.front().size());
        std::size_t digits = code;
        for (const auto& row : *reduced) {
            const BigInt c = big(static_cast<i64>(digits % 9) - 4);
            digits /= 9;
            for (auto&& [x, y] : std::views::zip(w, row)) {
                x = x + c * y;
            }
        }
        if (!length(w).is_zero() && length(w) < length(*v)) {
            return "a shorter vector exists";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto entry = fuzz::integers(-9, 9);
    const auto entries = fuzz::vectors_of(entry, 0, 16);
    const auto width = fuzz::integers(1, 4);
    const auto seeds = fuzz::vectors_of(entry, 0, 4);
    const auto d = fuzz::integers(-3, 200);
    const auto n = fuzz::integers(-60, 60);
    const auto coefficient = fuzz::integers(-4, 4);
    const auto offset = fuzz::integers(-6, 6);
    const auto coin = fuzz::vectors_of(fuzz::integers(1, 60), 0, 4);
    const auto modulus = fuzz::integers(1, 60);
    const auto any = fuzz::integers(-200, 200);
    const auto basis = fuzz::vectors_of(entry, 2, 9);
    const auto dimension = fuzz::integers(2, 3);
    return fuzz::Suite("fuzz: nimblecas.diophantine", 250)
        .function("hermite_normal_form", hermite, entries, width)
        .function("solve_linear", linear, entries, width, seeds)
        .function("pell_fundamental", pell, d)
        .function("pell_negative", pell, d)
        .function("pell_general", general_pell, d, n)
        .function("solve_binary_quadratic", quadratic_through, coefficient, coefficient,
                  coefficient, coefficient, coefficient, offset, offset)
        .law("any_quadratic", quadratic, coefficient, coefficient, coefficient, coefficient,
             coefficient, offset)
        .law("degenerate_quadratics", degenerate, coefficient, coefficient, coefficient,
             coefficient, coefficient, coefficient, offset)
        .function("ParametricFamily::at", degenerate, coefficient, coefficient, coefficient,
                  coefficient, coefficient, coefficient, offset)
        .function("HyperbolicFamilies::at", quadratic_through, coefficient, coefficient,
                  coefficient, coefficient, coefficient, offset, offset)
        .function("sum_of_two_squares", squares_small, fuzz::integers(-5, 3000))
        .function("sum_of_three_squares", squares_small, fuzz::integers(-5, 3000))
        .function("sum_of_four_squares", squares_small, fuzz::integers(-5, 3000))
        .function("two_squares_count", squares_small, fuzz::integers(1, 400))
        .function("four_squares_count", squares_small, fuzz::integers(1, 400))
        .law("large_sums_of_squares", squares_large, fuzz::big_integers(24))
        .function("primitive_pythagorean_triples", triples, fuzz::integers(0, 400))
        .function("pythagorean_parameters", parameters, fuzz::integers(0, 40),
                  fuzz::integers(0, 40), fuzz::integers(-2, 9), fuzz::integers(-1, 1))
        .function("frobenius_number", coins, coin, fuzz::integers(0, 3000))
        .function("frobenius_gaps", coins, coin, fuzz::integers(0, 100))
        .function("coin_representation", coins, coin, fuzz::integers(0, 3000))
        .function("cyclotomic_polynomial", cyclotomic, fuzz::integers(1, 300))
        .function("cyclotomic_reduce", ring, modulus, seeds, seeds)
        .function("cyclotomic_add", ring, modulus, seeds, seeds)
        .function("cyclotomic_multiply", ring, modulus, fuzz::vectors_of(entry, 0, 30), seeds)
        .function("cyclotomic_conjugate", ring, modulus, fuzz::vectors_of(entry, 0, 30), seeds)
        .function("dirichlet_character", characters, modulus, any, any, any, any)
        .function("character_value", characters, modulus, any, any, any, any)
        .function("character_order", characters, modulus, any, any, any, any)
        .function("character_conductor", characters, modulus, any, any, any, any)
        .function("gauss_sum", gauss, fuzz::integers(1, 36), any, any)
        .function("lll_reduce", lattices, fuzz::vectors_of(fuzz::integers(-50, 50), 1, 20), width,
                  fuzz::integers(4, 21))
        .function("is_lll_reduced", reducedness, basis, dimension)
        .function("shortest_vector", shortest, basis, dimension)
        .run();
}
