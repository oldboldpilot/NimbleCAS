// NimbleCAS algebraic number fields: Round 2 (Zassenhaus) for the ring of integers, trace duals
// for inverses and the different, the splitting of O/pO for prime ideals, and binary quadratic
// forms for quadratic class groups.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numberfield;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.bigfactor;
import nimblecas.integers;
import nimblecas.diophantine;
import nimblecas.finite_field;
import nimblecas.roots.real_roots;

namespace nimblecas::nf {
namespace {

using u64 = std::uint64_t;
using i64 = std::int64_t;
using Row = std::vector<BigInt>;
using Rows = std::vector<Row>;
using Rats = std::vector<BigRational>;
using Table = std::vector<std::vector<Row>>;
using Modp = std::vector<u64>;

auto big(i64 v) -> BigInt { return BigInt::from_i64(v); }
auto rat(const BigInt& v) -> BigRational { return BigRational::from_bigint(v); }

// The divisors passed to these three are positive moduli, contents, pivots or denominators. They
// are total: a = q b + r holds for b = 0 too, with the quotient 0 and the remainder a.
// quotient: a / b where b divides a; residue: in [0, |m|).
auto quotient(const BigInt& a, const BigInt& b) -> BigInt { return a.divide(b).value_or(BigInt{}); }
auto fraction(const BigInt& a, const BigInt& b) -> BigRational { return BigRational::make(a, b).value_or(BigRational{}); }
auto residue(const BigInt& a, const BigInt& m) -> BigInt {
    const BigInt r = a.mod(m).value_or(a);
    return r.is_negative() ? r.add(m.abs()) : r;
}
auto residue_u64(const BigInt& a, u64 p) -> u64 {
    u64 out = 0;
    for (const char c : residue(a, BigInt::from_u64(p)).to_string()) {
        out = out * 10 + static_cast<u64>(c - '0');
    }
    return out;
}

// floor(a / (b / c)) for positive a, b, c.
auto quotient_floor(const BigInt& a, const BigInt& b, const BigInt& c) -> BigInt {
    const BigInt top = a.multiply(c);
    return quotient(top.subtract(residue(top, b)), b);
}

// Runs `step` over the items for as long as it succeeds.
template <class Range, class F>
auto for_all(const Range& items, const F& step) -> Result<void> {
    Result<void> out{};
    for (const auto& item : items) {
        out = std::move(out).and_then([&] { return step(item); });
    }
    return out;
}

// ---- Hermite form -------------------------------------------------------------------------------

// The upper triangular Hermite form of a lattice of full rank n spanned by the rows.
auto hermite(Rows rows, std::size_t n) -> Result<Rows> {
    std::size_t done = 0;
    for (std::size_t col = 0; col < n; ++col) {
        for (;;) {
            std::optional<std::size_t> pivot;
            std::size_t live = 0;
            for (std::size_t r = done; r < rows.size(); ++r) {
                if (!rows[r][col].is_zero()) {
                    ++live;
                    if (!pivot || rows[r][col].abs() < rows[*pivot][col].abs()) {
                        pivot = r;
                    }
                }
            }
            if (!pivot) {
                return make_error<Rows>(MathError::domain_error);
            }
            std::swap(rows[done], rows[*pivot]);
            if (live == 1) {
                break;
            }
            for (std::size_t r = done + 1; r < rows.size(); ++r) {
                const BigInt q = quotient(
                    rows[r][col].subtract(residue(rows[r][col], rows[done][col])),
                    rows[done][col]);
                if (q.is_zero()) {
                    continue;
                }
                for (auto&& [x, y] : std::views::zip(rows[r], rows[done])) {
                    x = x.subtract(q.multiply(y));
                }
            }
        }
        if (rows[done][col].is_negative()) {
            for (BigInt& x : rows[done]) {
                x = x.negate();
            }
        }
        for (std::size_t r = 0; r < done; ++r) {
            const BigInt q = quotient(rows[r][col].subtract(residue(rows[r][col], rows[done][col])),
                                      rows[done][col]);
            for (auto&& [x, y] : std::views::zip(rows[r], rows[done])) {
                x = x.subtract(q.multiply(y));
            }
        }
        ++done;
    }
    rows.resize(n);
    return rows;
}

// The canonical form of the lattice spanned by rational rows.
auto lattice(const std::vector<Rats>& rows, std::size_t n) -> Result<Ideal> {
    BigInt den = big(1);
    for (const Rats& row : rows) {
        for (const BigRational& x : row) {
            den = den.multiply(quotient(x.denominator(), BigInt::gcd(den, x.denominator())));
        }
    }
    Rows integers;
    for (const Rats& row : rows) {
        Row r;
        for (const BigRational& x : row) {
            r.push_back(x.numerator().multiply(quotient(den, x.denominator())));
        }
        integers.push_back(std::move(r));
    }
    return hermite(std::move(integers), n).transform([&](Rows h) {
        BigInt content = den;
        for (const Row& row : h) {
            for (const BigInt& x : row) {
                content = BigInt::gcd(content, x);
            }
        }
        for (Row& row : h) {
            for (BigInt& x : row) {
                x = quotient(x, content);
            }
        }
        return Ideal{std::move(h), quotient(den, content)};
    });
}

auto rational_rows(const Ideal& a) -> std::vector<Rats> {
    std::vector<Rats> out;
    for (const Row& row : a.basis) {
        Rats r;
        for (const BigInt& x : row) {
            // A denominator of an ideal is positive.
            r.push_back(fraction(x, a.denominator));
        }
        out.push_back(std::move(r));
    }
    return out;
}

// ---- Linear algebra -----------------------------------------------------------------------------

auto row_times(const Rats& x, const std::vector<Rats>& m) -> Rats {
    Rats out(m.empty() ? 0 : m.front().size(), rat(big(0)));
    for (auto&& [c, row] : std::views::zip(x, m)) {
        for (auto&& [o, v] : std::views::zip(out, row)) {
            o = o.add(c.multiply(v));
        }
    }
    return out;
}

auto inverse_matrix(const std::vector<Rats>& m) -> Result<std::vector<Rats>> {
    const std::size_t n = m.size();
    return BigMatrix::from_rows(m)
        .and_then([n](const BigMatrix& a) { return a.solve(BigMatrix::identity(n)); })
        .transform([n](const BigMatrix& x) {
            std::vector<Rats> out(n);
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    out[i].push_back(x.at(i, j));
                }
            }
            return out;
        });
}

// Gaussian elimination modulo p < 2^31: the reduced row echelon form of the rows, without the
// zero rows, and the pivot columns.
struct Echelon {
    std::vector<Modp> rows;
    std::vector<std::size_t> pivots;
};

auto power_mod(u64 a, u64 e, u64 p) -> u64 {
    u64 out = 1;
    for (; e > 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            out = out * a % p;
        }
        a = a * a % p;
    }
    return out;
}

auto echelon(std::vector<Modp> rows, std::size_t cols, u64 p) -> Echelon {
    Echelon out;
    std::size_t done = 0;
    for (std::size_t col = 0; col < cols && done < rows.size(); ++col) {
        std::size_t r = done;
        while (r < rows.size() && rows[r][col] == 0) {
            ++r;
        }
        if (r == rows.size()) {
            continue;
        }
        std::swap(rows[r], rows[done]);
        const u64 scale = power_mod(rows[done][col], p - 2, p);
        for (u64& x : rows[done]) {
            x = x * scale % p;
        }
        for (std::size_t s = 0; s < rows.size(); ++s) {
            if (s == done || rows[s][col] == 0) {
                continue;
            }
            const u64 c = p - rows[s][col];
            for (auto&& [x, y] : std::views::zip(rows[s], rows[done])) {
                x = (x + c * y) % p;
            }
        }
        out.pivots.push_back(col);
        ++done;
    }
    rows.resize(done);
    out.rows = std::move(rows);
    return out;
}

// A basis of { x : x m = 0 } for the matrix whose rows are the images of the unit vectors.
auto kernel(const std::vector<Modp>& images, u64 p) -> std::vector<Modp> {
    const std::size_t n = images.size();
    const std::size_t width = n == 0 ? 0 : images.front().size();
    std::vector<Modp> columns(width, Modp(n, 0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < width; ++j) {
            columns[j][i] = images[i][j];
        }
    }
    const Echelon e = echelon(std::move(columns), n, p);
    std::vector<Modp> out;
    for (std::size_t free = 0; free < n; ++free) {
        if (std::ranges::contains(e.pivots, free)) {
            continue;
        }
        Modp x(n, 0);
        x[free] = 1;
        for (auto&& [row, pivot] : std::views::zip(e.rows, e.pivots)) {
            x[pivot] = (p - row[free]) % p;
        }
        out.push_back(std::move(x));
    }
    return out;
}

// ---- The algebra O/pO ---------------------------------------------------------------------------

struct Algebra {
    std::vector<std::vector<Modp>> table;
    u64 p{};

    [[nodiscard]] auto multiply(const Modp& a, const Modp& b) const -> Modp {
        Modp out(a.size(), 0);
        for (auto&& [x, row] : std::views::zip(a, table)) {
            if (x == 0) {
                continue;
            }
            for (auto&& [y, product] : std::views::zip(b, row)) {
                const u64 c = x * y % p;
                for (auto&& [o, v] : std::views::zip(out, product)) {
                    o = (o + c * v) % p;
                }
            }
        }
        return out;
    }

    [[nodiscard]] auto pth_power(const Modp& x) const -> Modp {
        Modp out = x;
        for (int bit = static_cast<int>(std::bit_width(p)) - 2; bit >= 0; --bit) {
            out = multiply(out, out);
            if (((p >> static_cast<unsigned>(bit)) & 1U) != 0) {
                out = multiply(out, x);
            }
        }
        return out;
    }
};

auto algebra(const Table& table, u64 p) -> Algebra {
    Algebra out{.table = {}, .p = p};
    for (const auto& row : table) {
        std::vector<Modp> r;
        for (const Row& v : row) {
            r.push_back(std::ranges::to<Modp>(
                v | std::views::transform([p](const BigInt& x) { return residue_u64(x, p); })));
        }
        out.table.push_back(std::move(r));
    }
    return out;
}

auto unit_vector(std::size_t n, std::size_t i) -> Modp {
    Modp e(n, 0);
    e[i] = 1;
    return e;
}

// The radical of O/pO: the kernel of x -> x^(p^k) with p^k >= n, which is linear.
auto radical(const Algebra& a) -> std::vector<Modp> {
    const std::size_t n = a.table.size();
    std::vector<Modp> images;
    for (std::size_t i = 0; i < n; ++i) {
        Modp x = unit_vector(n, i);
        for (u64 q = 1; q < n; q *= a.p) {
            x = a.pth_power(x);
        }
        images.push_back(std::move(x));
    }
    return kernel(images, a.p);
}

// The lattice pO + (the lifts of the vectors), an ideal when the vectors span one of O/pO.
auto lifted(const std::vector<Modp>& vectors, std::size_t n, const BigInt& p) -> Result<Rows> {
    Rows rows;
    for (std::size_t i = 0; i < n; ++i) {
        Row r(n);
        r[i] = p;
        rows.push_back(std::move(r));
    }
    for (const Modp& v : vectors) {
        rows.push_back(std::ranges::to<Row>(
            v | std::views::transform([](u64 x) { return BigInt::from_u64(x); })));
    }
    return hermite(std::move(rows), n);
}

// ---- Orders -------------------------------------------------------------------------------------

// The product of two polynomials in t, reduced by the monic f.
auto reduce_product(const Rats& a, const Rats& b, const Row& f) -> Rats {
    const std::size_t n = f.size() - 1;
    Rats wide(2 * n - 1, rat(big(0)));
    std::size_t shift = 0;
    for (const BigRational& x : a) {
        for (auto&& [o, y] : std::views::zip(std::span{wide}.subspan(shift), b)) {
            o = o.add(x.multiply(y));
        }
        ++shift;
    }
    while (wide.size() > n) {
        const BigRational top = wide.back();
        wide.pop_back();
        for (auto&& [o, c] : std::views::zip(std::span{wide}.last(n), f)) {
            o = o.subtract(top.multiply(rat(c)));
        }
    }
    return wide;
}

struct Order {
    std::vector<Rats> basis;    // in the power basis
    std::vector<Rats> inverse;  // coordinates = element * inverse
    Table table;
};

auto order_from(const std::vector<Rats>& generators, const Row& f) -> Result<Order> {
    const std::size_t n = f.size() - 1;
    return lattice(generators, n).and_then([&](const Ideal& l) {
        Order o;
        o.basis = rational_rows(l);
        return inverse_matrix(o.basis).and_then([&](std::vector<Rats> inverse) -> Result<Order> {
            o.inverse = std::move(inverse);
            for (const Rats& a : o.basis) {
                std::vector<Row> row;
                for (const Rats& b : o.basis) {
                    const Rats c = row_times(reduce_product(a, b, f), o.inverse);
                    if (!std::ranges::all_of(c, &BigRational::is_integer)) {
                        return make_error<Order>(MathError::domain_error);
                    }
                    row.push_back(std::ranges::to<Row>(c | std::views::transform(
                                                               [](const BigRational& x) {
                                                                   return x.numerator();
                                                               })));
                }
                o.table.push_back(std::move(row));
            }
            return std::move(o);
        });
    });
}

// One step of Round 2 at p: the ring of multipliers of the p-radical. nullopt when it is the
// order itself, which is then p-maximal.
auto enlarge(const Order& o, const BigInt& p, const Row& f) -> Result<std::optional<Order>> {
    const std::size_t n = o.basis.size();
    const u64 small = residue_u64(p, u64{1} << 62U);  // p < 2^31
    const Algebra a = algebra(o.table, small);
    return lifted(radical(a), n, p).and_then([&](const Rows& ideal) {
        std::vector<Rats> rows;
        for (const Row& r : ideal) {
            rows.push_back(std::ranges::to<Rats>(
                r | std::views::transform([](const BigInt& x) { return rat(x); })));
        }
        return inverse_matrix(rows).and_then(
            [&](const std::vector<Rats>& back) -> Result<std::optional<Order>> {
                // x -> (multiplication by x on the radical) modulo p.
                std::vector<Modp> images;
                for (std::size_t i = 0; i < n; ++i) {
                    Modp image;
                    for (const Row& r : ideal) {
                        Rats product(n, rat(big(0)));
                        for (auto&& [c, v] : std::views::zip(r, o.table[i])) {
                            for (auto&& [out, x] : std::views::zip(product, v)) {
                                out = out.add(rat(c.multiply(x)));
                            }
                        }
                        for (const BigRational& x : row_times(product, back)) {
                            // The radical is an ideal, so these are integers.
                            image.push_back(residue_u64(x.numerator(), small));
                        }
                    }
                    images.push_back(std::move(image));
                }
                const auto multipliers = kernel(images, small);
                if (multipliers.empty()) {
                    return std::optional<Order>{};
                }
                std::vector<Rats> generators = o.basis;
                const BigRational inverse_p = fraction(big(1), p);
                for (const Modp& x : multipliers) {
                    Rats element(n, rat(big(0)));
                    for (auto&& [c, w] : std::views::zip(x, o.basis)) {
                        for (auto&& [out, v] : std::views::zip(element, w)) {
                            out = out.add(rat(BigInt::from_u64(c)).multiply(v));
                        }
                    }
                    for (BigRational& v : element) {
                        v = v.multiply(inverse_p);
                    }
                    generators.push_back(std::move(element));
                }
                return order_from(generators, f).transform(
                    [](Order bigger) { return std::optional<Order>{std::move(bigger)}; });
            });
    });
}

auto maximal_at(Order o, const BigInt& p, const Row& f) -> Result<Order> {
    Result<std::optional<Order>> next = enlarge(o, p, f);
    while (next && *next) {
        o = std::move(**next);
        next = enlarge(o, p, f);
    }
    return next.transform([&](const std::optional<Order>&) { return std::move(o); });
}

auto determinant_of(const std::vector<Rats>& m) -> Result<BigRational> {
    return BigMatrix::from_rows(m).and_then([](const BigMatrix& a) { return a.determinant(); });
}

// ---- Irreducibility -----------------------------------------------------------------------------

auto to_rational(const Row& f) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(std::ranges::to<Rats>(
        f | std::views::transform([](const BigInt& c) { return rat(c); })));
}

// The degrees a factor over Q can have are sums of factor degrees modulo every prime; when only
// 0 and n survive, f is irreducible. Otherwise factor over Q.
auto irreducible(const Row& f) -> Result<bool> {
    const std::size_t n = f.size() - 1;
    std::bitset<kMaxFieldDegree + 1> possible;
    possible.set();
    // Returns whether the primes below 200 already leave no proper degree.
    Result<bool> settled{false};
    for (u64 p = 2; p < 200 && settled == false; ++p) {
        const auto field = gf::Field::extension(p, 1);
        if (!field) {
            continue;
        }
        settled = gf::PolynomialRing(*field)
                      .factor(std::ranges::to<gf::FieldPoly>(
                          f | std::views::transform([p](const BigInt& c) {
                              return gf::Element{residue_u64(c, p)};
                          })))
                      .transform([&](const auto& parts) {
                          std::bitset<kMaxFieldDegree + 1> here;
                          here.set(0);
                          for (const auto& [g, multiplicity] : parts.factors) {
                              for (u64 k = 0; k < multiplicity; ++k) {
                                  here |= here << (g.size() - 1);
                              }
                          }
                          possible &= here;
                          return possible.count() == 2 && possible.test(0) && possible.test(n);
                      });
    }
    return settled.and_then([&](bool done) -> Result<bool> {
        if (done) {
            return true;
        }
        return factor_over_Q(to_rational(f)).transform([](const auto& parts) {
            return parts.size() == 1 && parts.front().second == 1;
        });
    });
}

// ---- Quadratic forms ----------------------------------------------------------------------------

// a x^2 + b x y + c y^2 with |D| <= 4 * 10^6, so every number here stays far inside 64 bits.
struct Form {
    i64 a{};
    i64 b{};
    i64 c{};
    auto operator<=>(const Form&) const = default;
};

auto floor_div(i64 a, i64 b) -> i64 { return a / b - ((a % b != 0 && ((a < 0) != (b < 0))) ? 1 : 0); }

// u a + v b = g = gcd(a, b) >= 0.
auto extended_gcd(i64 a, i64 b) -> std::array<i64, 3> {
    std::array<i64, 3> x{a, 1, 0};
    std::array<i64, 3> y{b, 0, 1};
    while (y[0] != 0) {
        const i64 q = x[0] / y[0];
        x = std::exchange(y, {x[0] - q * y[0], x[1] - q * y[1], x[2] - q * y[2]});
    }
    if (x[0] < 0) {
        x = {-x[0], -x[1], -x[2]};
    }
    return x;
}

// Dirichlet composition of primitive forms of discriminant d (Cohen, algorithm 5.4.7).
auto compose(Form f, Form g, i64 d) -> Form {
    if (std::abs(f.a) > std::abs(g.a)) {
        std::swap(f, g);
    }
    const i64 s = (f.b + g.b) / 2;
    const i64 n = g.b - s;
    const auto first = extended_gcd(g.a, f.a);  // u g.a + v f.a = e
    const i64 e = first[0];
    const auto second = extended_gcd(s, e);  // u s + v e = h
    const i64 h = second[0];
    const i64 x = second[1];
    const i64 y = -second[2];
    const i64 v1 = f.a / h;
    const i64 v2 = g.a / h;
    const i64 m = std::abs(v1);
    i64 r = 0;
    if (m > 1) {
        r = (first[1] % m * (y % m) % m * (n % m) % m - x % m * (g.c % m) % m) % m;
        r = r < 0 ? r + m : r;
    }
    const i64 b = g.b + 2 * v2 * r;
    const i64 a = v1 * v2;
    return {a, b, (b * b - d) / (4 * a)};
}

auto root_floor(i64 n) -> i64 {
    auto r = static_cast<i64>(std::sqrt(static_cast<double>(n)));
    while (r * r > n) {
        --r;
    }
    while ((r + 1) * (r + 1) <= n) {
        ++r;
    }
    return r;
}

// The unique reduced form of the class, D < 0 and a > 0.
auto reduce_definite(Form f, i64 d) -> Form {
    for (;;) {
        // b into (-a, a].
        const i64 k = floor_div(f.a - f.b, 2 * f.a);
        f.b += 2 * k * f.a;
        f.c = (f.b * f.b - d) / (4 * f.a);
        if (f.a <= f.c) {
            if (f.a == f.c && f.b < 0) {
                f.b = -f.b;
            }
            return f;
        }
        f = {f.c, -f.b, f.a};
    }
}

// D > 0, not a square; s = floor(sqrt D).
auto is_reduced(const Form& f, i64 s) -> bool {
    const i64 twice = 2 * std::abs(f.a);
    return f.b > 0 && f.b <= s && twice > s - f.b && twice <= s + f.b;
}

auto rho(const Form& f, i64 d, i64 s) -> Form {
    const i64 m = 2 * std::abs(f.c);
    // r = -b modulo 2|c|, in (-|c|, |c|] when |c| > sqrt D, else in (sqrt D - 2|c|, sqrt D).
    const i64 low = std::abs(f.c) > s ? -std::abs(f.c) + 1 : s - m + 1;
    i64 r = (-f.b - low) % m;
    r = low + (r < 0 ? r + m : r);
    return {f.c, r, (r * r - d) / (4 * f.c)};
}

auto reduce_indefinite(Form f, i64 d, i64 s) -> Form {
    while (!is_reduced(f, s)) {
        f = rho(f, d, s);
    }
    return f;
}

// The invariant factors of a finite abelian group of order h, from the number of x with
// x^(p^k) = 1. `power_is_one(i, e)` says whether element i to the e is the identity.
template <class F>
auto invariants(std::size_t h, const F& power_is_one) -> std::vector<BigInt> {
    std::vector<u64> factors;  // the largest first
    std::size_t rest = h;
    for (std::size_t p = 2; rest > 1; ++p) {
        if (rest % p != 0) {
            continue;
        }
        std::size_t part = 1;
        while (rest % p == 0) {
            rest /= p;
            part *= p;
        }
        std::size_t previous = 1;
        u64 exponent = 1;
        while (previous < part) {
            exponent *= p;
            std::size_t count = 0;
            for (std::size_t i = 0; i < h; ++i) {
                count += power_is_one(i, exponent) ? 1U : 0U;
            }
            // count / previous = p^(number of cyclic factors of order at least this power).
            std::size_t cyclic = 0;
            for (std::size_t q = count / previous; q > 1; q /= p) {
                if (factors.size() <= cyclic) {
                    factors.push_back(1);
                }
                factors[cyclic] *= p;
                ++cyclic;
            }
            previous = count;
        }
    }
    std::vector<BigInt> out;
    for (const u64 v : factors | std::views::reverse) {
        out.push_back(BigInt::from_u64(v));
    }
    return out;
}

template <class T, class M>
auto form_power(T x, u64 e, T one, const M& multiply) -> T {
    T out = one;
    for (; e > 0; e >>= 1U) {
        if ((e & 1U) != 0) {
            out = multiply(out, x);
        }
        x = multiply(x, x);
    }
    return out;
}

auto definite_class_group(i64 d) -> ClassGroup {
    std::vector<Form> forms;
    for (i64 a = 1; 3 * a * a <= -d; ++a) {
        for (i64 b = -a + 1; b <= a; ++b) {
            if ((b * b - d) % (4 * a) != 0) {
                continue;
            }
            const i64 c = (b * b - d) / (4 * a);
            if (c >= a && !(c == a && b < 0)) {
                forms.push_back({a, b, c});
            }
        }
    }
    const Form one = reduce_definite({1, d % 2 != 0 ? 1 : 0, ((d % 2 != 0 ? 1 : 0) - d) / 4}, d);
    const auto multiply = [d](const Form& x, const Form& y) {
        return reduce_definite(compose(x, y, d), d);
    };
    return {BigInt::from_u64(forms.size()),
            invariants(forms.size(), [&](std::size_t i, u64 e) {
                return form_power(forms[i], e, one, multiply) == one;
            })};
}

auto indefinite_class_group(i64 d) -> ClassGroup {
    const i64 s = root_floor(d);
    std::map<Form, std::size_t> cycle_of;
    std::vector<Form> representative;
    for (i64 b = d % 2 != 0 ? 1 : 2; b <= s; b += 2) {
        const i64 product = (b * b - d) / 4;  // a c < 0
        for (i64 a = 1; a <= -product; ++a) {
            if (product % a != 0) {
                continue;
            }
            for (const i64 signed_a : {a, -a}) {
                const Form f{signed_a, b, product / signed_a};
                if (!is_reduced(f, s) || cycle_of.contains(f)) {
                    continue;
                }
                const std::size_t id = representative.size();
                representative.push_back(f);
                for (Form g = f; cycle_of.emplace(g, id).second; g = rho(g, d, s)) {
                }
            }
        }
    }
    // Forms give the narrow class group; the class group is its quotient by the class J of the
    // principal ideals generated by elements of negative norm.
    const auto class_of = [&](const Form& f) { return cycle_of.at(reduce_indefinite(f, d, s)); };
    const i64 parity = d % 2 != 0 ? 1 : 0;
    const std::size_t one = class_of({1, parity, (parity - d) / 4});
    const std::size_t j = class_of({-1, parity, -(parity - d) / 4});
    const auto multiply = [&](std::size_t x, std::size_t y) {
        return class_of(compose(representative[x], representative[y], d));
    };
    // One representative of each coset of {1, J}.
    std::vector<std::size_t> cosets;
    std::vector<bool> seen(representative.size(), false);
    for (std::size_t i = 0; i < representative.size(); ++i) {
        if (!seen[i]) {
            cosets.push_back(i);
            seen[i] = true;
            seen[multiply(i, j)] = true;
        }
    }
    return {BigInt::from_u64(cosets.size()),
            invariants(cosets.size(), [&](std::size_t i, u64 e) {
                const std::size_t x = form_power(cosets[i], e, one, multiply);
                return x == one || x == j;
            })};
}

// v as a 64-bit integer when it has at most 18 digits.
auto small_value(const BigInt& v) -> std::optional<i64> {
    const std::string text = v.abs().to_string();
    if (text.size() > 18) {
        return std::nullopt;
    }
    i64 out = 0;
    for (const char c : text) {
        out = out * 10 + (c - '0');
    }
    return v.is_negative() ? -out : out;
}

// The natural logarithm of t + u sqrt(d) for positive t and u.
auto log_sum(const BigInt& t, const BigInt& u, double d) -> double {
    const std::string x = t.to_string();
    const std::string y = u.to_string();
    const std::size_t digits = std::max(x.size(), y.size());
    // v / 10^digits from the leading digits of v.
    const auto scaled = [digits](const std::string& v) {
        double mantissa = 0.0;
        const std::size_t used = std::min<std::size_t>(v.size(), 18);
        for (const char c : v | std::views::take(used)) {
            mantissa = mantissa * 10.0 + (c - '0');
        }
        return mantissa * std::pow(10.0, static_cast<double>(v.size()) -
                                             static_cast<double>(used) -
                                             static_cast<double>(digits));
    };
    return std::log(scaled(x) + scaled(y) * std::sqrt(d)) +
           static_cast<double>(digits) * std::numbers::ln10;
}

}  // namespace

// ---- Field --------------------------------------------------------------------------------------

auto Field::make(const std::vector<BigInt>& monic) -> Result<Field> {
    if (monic.size() < 2 || monic.back() != big(1)) {
        return make_error<Field>(MathError::domain_error);
    }
    if (monic.size() > kMaxFieldDegree + 1) {
        return make_error<Field>(MathError::not_implemented);
    }
    return irreducible(monic).and_then([&](bool is_field) -> Result<Field> {
        if (!is_field) {
            return make_error<Field>(MathError::domain_error);
        }
        return of_irreducible(monic);
    });
}

auto Field::of_irreducible(const std::vector<BigInt>& monic) -> Result<Field> {
    const std::size_t n = monic.size() - 1;
    Field k;
    k.f_ = monic;
    std::vector<Rats> power_basis(n, Rats(n, rat(big(0))));
    for (std::size_t i = 0; i < n; ++i) {
        power_basis[i][i] = rat(big(1));
    }
    // disc f = det Tr(t^(i+j)), from the Newton power sums.
    std::vector<BigInt> sums{BigInt::from_u64(n)};
    const Row top(monic.rbegin(), monic.rend());  // top[k] is the coefficient of x^(n-k)
    for (std::size_t m = 1; m + 1 < 2 * n; ++m) {
        BigInt s = m <= n ? top[m].multiply(BigInt::from_u64(m)) : BigInt{};
        for (std::size_t j = 1; j <= std::min(m - 1, n); ++j) {
            const std::size_t other = m - j;
            s = s.add(top[j].multiply(sums[other]));
        }
        sums.push_back(s.negate());
    }
    std::vector<Rats> trace_form(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t at = i + j;
            trace_form[i].push_back(rat(sums[at]));
        }
    }
    // Only primes whose square divides disc f can divide the index.
    return determinant_of(trace_form)
        .and_then([](const BigRational& d) {
            // f is separable, so disc f is not 0.
            return integers::factor(d.numerator().abs());
        })
        .and_then([&](const integers::Factorization& factors) -> Result<Order> {
            if (!factors.complete() ||
                !std::ranges::all_of(factors.primes, &integers::PrimePower::proved)) {
                return make_error<Order>(MathError::not_implemented);
            }
            Result<Order> order = order_from(power_basis, monic);
            for (const auto& [p, exponent, proved] : factors.primes) {
                if (exponent < 2) {
                    continue;
                }
                if (p >= big(i64{1} << 31)) {
                    return make_error<Order>(MathError::not_implemented);
                }
                order = std::move(order).and_then(
                    [&](Order o) { return maximal_at(std::move(o), p, monic); });
            }
            return order;
        })
        .and_then([&](Order order) { return k.complete(std::move(order.basis),
                                                       std::move(order.inverse),
                                                       std::move(order.table)); });
}

auto Field::complete(std::vector<Rats> basis, std::vector<Rats> to_basis, Table table)
    -> Result<Field> {
    const std::size_t n = degree();
    basis_ = std::move(basis);
    to_basis_ = std::move(to_basis);
    table_ = std::move(table);
    // Tr(w_i w_j) through the table: the trace of w_m is the sum of the diagonal of its matrix.
    Row traces(n);
    for (std::size_t m = 0; m < n; ++m) {
        for (std::size_t j = 0; j < n; ++j) {
            traces[m] = traces[m].add(table_[m][j][j]);
        }
    }
    std::vector<Rats> gram(n);
    gram_.assign(n, Row(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            for (auto&& [c, t] : std::views::zip(table_[i][j], traces)) {
                gram_[i][j] = gram_[i][j].add(c.multiply(t));
            }
            gram[i].push_back(rat(gram_[i][j]));
        }
    }
    BigInt bound = big(1);
    for (const BigInt& c : f_) {
        bound = bound.add(c.abs());
    }
    return determinant_of(gram).and_then([&](const BigRational& disc) {
        return determinant_of(to_basis_).and_then([&](const BigRational& volume) {
            discriminant_ = disc.numerator();
            index_ = volume.numerator().abs();
            return count_real_roots(to_rational(f_), rat(bound.negate()), rat(bound))
                .transform([&](std::size_t real) {
                    signature_ = {real, (n - real) / 2};
                    return std::move(*this);
                });
        });
    });
}

auto Field::quadratic(const BigInt& d) -> Result<Field> {
    return make({d.negate(), BigInt{}, big(1)});
}

auto Field::cyclotomic(std::uint64_t m) -> Result<Field> {
    if (m == 0) {
        return make_error<Field>(MathError::domain_error);
    }
    if (m > 30) {  // phi(m) > 8 for every m above 30
        return make_error<Field>(MathError::not_implemented);
    }
    // Cyclotomic polynomials are irreducible (Gauss), so the test, slow for some of them, is not
    // repeated.
    return diophantine::cyclotomic_polynomial(m)
        .and_then([](const std::vector<BigInt>& phi) -> Result<Field> {
            if (phi.size() > kMaxFieldDegree + 1) {
                return make_error<Field>(MathError::not_implemented);
            }
            return of_irreducible(phi);
        })
        .transform([m](Field k) {
            k.cyclotomic_ = m;
            return k;
        });
}

auto Field::element(const std::vector<BigInt>& coefficients) const -> Result<Element> {
    if (coefficients.size() != degree()) {
        return make_error<Element>(MathError::domain_error);
    }
    return std::ranges::to<Element>(
        coefficients | std::views::transform([](const BigInt& c) { return rat(c); }));
}

auto Field::multiply(const Element& a, const Element& b) const -> Result<Element> {
    if (a.size() != degree() || b.size() != degree()) {
        return make_error<Element>(MathError::domain_error);
    }
    return reduce_product(a, b, f_);
}

namespace {

// The matrix of multiplication by a in the power basis.
auto multiplication_matrix(const Element& a, const Row& f) -> std::vector<Rats> {
    const std::size_t n = f.size() - 1;
    std::vector<Rats> out;
    for (std::size_t i = 0; i < n; ++i) {
        Rats power(n, rat(big(0)));
        power[i] = rat(big(1));
        out.push_back(reduce_product(a, power, f));
    }
    return out;
}

}  // namespace

auto Field::inverse(const Element& a) const -> Result<Element> {
    if (a.size() != degree() || std::ranges::all_of(a, &BigRational::is_zero)) {
        return make_error<Element>(MathError::domain_error);
    }
    // x with x * M = 1: the first row of the inverse.
    return inverse_matrix(multiplication_matrix(a, f_))
        .transform([](const std::vector<Rats>& m) { return m.front(); });
}

auto Field::trace(const Element& a) const -> Result<BigRational> {
    if (a.size() != degree()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    const auto m = multiplication_matrix(a, f_);
    BigRational out = rat(big(0));
    for (std::size_t i = 0; i < m.size(); ++i) {
        out = out.add(m[i][i]);
    }
    return out;
}

auto Field::norm(const Element& a) const -> Result<BigRational> {
    if (a.size() != degree()) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return determinant_of(multiplication_matrix(a, f_));
}

auto Field::characteristic_polynomial(const Element& a) const -> Result<std::vector<BigRational>> {
    if (a.size() != degree()) {
        return make_error<Rats>(MathError::domain_error);
    }
    // Newton's identities on the traces of the powers of a.
    const std::size_t n = degree();
    Rats sums{rat(big(0))};
    Rats e{rat(big(1))};
    Element power = a;
    Result<void> done{};
    for (std::size_t m = 1; m <= n; ++m) {
        done = std::move(done).and_then([&] {
            return trace(power).transform([&](const BigRational& t) {
                sums.push_back(t);
                BigRational total = sums[m];
                for (std::size_t j = 1; j < m; ++j) {
                    const std::size_t other = m - j;
                    total = total.add(e[j].multiply(sums[other]));
                }
                e.push_back(total.negate().multiply(fraction(big(1), BigInt::from_u64(m))));
                power = reduce_product(power, a, f_);
            });
        });
    }
    return done.transform([&] {
        std::ranges::reverse(e);
        return std::move(e);
    });
}

auto Field::coordinates(const Element& a) const -> Result<std::vector<BigRational>> {
    if (a.size() != degree()) {
        return make_error<Rats>(MathError::domain_error);
    }
    return row_times(a, to_basis_);
}

auto Field::is_integral(const Element& a) const -> Result<bool> {
    return coordinates(a).transform(
        [](const Rats& c) { return std::ranges::all_of(c, &BigRational::is_integer); });
}

namespace {

// Whether the matrix is n rows of n entries over a positive denominator, of full rank.
auto well_formed(const Ideal& a, std::size_t n) -> bool {
    return a.basis.size() == n && a.denominator.sign() > 0 &&
           std::ranges::all_of(a.basis, [n](const Row& r) { return r.size() == n; });
}

// The product of two elements given in integral coordinates.
auto table_product(const Rats& a, const Rats& b, const Table& table) -> Rats {
    Rats out(a.size(), rat(big(0)));
    for (auto&& [x, row] : std::views::zip(a, table)) {
        if (x.is_zero()) {
            continue;
        }
        for (auto&& [y, v] : std::views::zip(b, row)) {
            const BigRational c = x.multiply(y);
            for (auto&& [o, t] : std::views::zip(out, v)) {
                o = o.add(c.multiply(rat(t)));
            }
        }
    }
    return out;
}

auto lattice_product(const Ideal& a, const Ideal& b, const Table& table) -> Result<Ideal> {
    std::vector<Rats> rows;
    for (const Rats& x : rational_rows(a)) {
        for (const Rats& y : rational_rows(b)) {
            rows.push_back(table_product(x, y, table));
        }
    }
    return lattice(rows, table.size());
}

// { x : Tr(x L) lies in Z }.
auto dual(const Ideal& l, const Rows& gram) -> Result<Ideal> {
    const std::size_t n = gram.size();
    std::vector<Rats> m;
    for (const Row& g : gram) {
        const Rats row = std::ranges::to<Rats>(
            g | std::views::transform([](const BigInt& x) { return rat(x); }));
        Rats out;
        for (const Rats& r : rational_rows(l)) {
            BigRational s = rat(big(0));
            for (auto&& [x, y] : std::views::zip(row, r)) {
                s = s.add(x.multiply(y));
            }
            out.push_back(s);
        }
        m.push_back(std::move(out));
    }
    return inverse_matrix(m).and_then(
        [n](const std::vector<Rats>& rows) { return lattice(rows, n); });
}

}  // namespace

auto Field::ideal(const std::vector<Element>& generators) const -> Result<Ideal> {
    std::vector<Rats> rows;
    for (const Element& g : generators) {
        if (g.size() != degree()) {
            return make_error<Ideal>(MathError::domain_error);
        }
        const Rats c = row_times(g, to_basis_);
        if (std::ranges::all_of(c, &BigRational::is_zero)) {
            continue;
        }
        for (std::size_t i = 0; i < degree(); ++i) {
            Rats w(degree(), rat(big(0)));
            w[i] = rat(big(1));
            rows.push_back(table_product(c, w, table_));
        }
    }
    return lattice(rows, degree());
}

auto Field::unit_ideal() const -> Ideal {
    Ideal out{Rows(degree(), Row(degree())), big(1)};
    for (std::size_t i = 0; i < degree(); ++i) {
        out.basis[i][i] = big(1);
    }
    return out;
}

auto Field::contains(const Ideal& i, const Element& a) const -> Result<bool> {
    if (!well_formed(i, degree()) || a.size() != degree()) {
        return make_error<bool>(MathError::domain_error);
    }
    return inverse_matrix(rational_rows(i)).transform([&](const std::vector<Rats>& back) {
        return std::ranges::all_of(row_times(row_times(a, to_basis_), back),
                                   &BigRational::is_integer);
    });
}

auto Field::sum(const Ideal& a, const Ideal& b) const -> Result<Ideal> {
    if (!well_formed(a, degree()) || !well_formed(b, degree())) {
        return make_error<Ideal>(MathError::domain_error);
    }
    auto rows = rational_rows(a);
    rows.append_range(rational_rows(b));
    return lattice(rows, degree());
}

auto Field::product(const Ideal& a, const Ideal& b) const -> Result<Ideal> {
    if (!well_formed(a, degree()) || !well_formed(b, degree())) {
        return make_error<Ideal>(MathError::domain_error);
    }
    return lattice_product(a, b, table_);
}

// The dual of I is I^-1 D^-1, where D^-1 = dual(O). So I^-1 = dual(I D^-1).
auto Field::inverse(const Ideal& a) const -> Result<Ideal> {
    if (!well_formed(a, degree())) {
        return make_error<Ideal>(MathError::domain_error);
    }
    return dual(unit_ideal(), gram_)
        .and_then([&](const Ideal& codifferent) {
            return lattice_product(a, codifferent, table_);
        })
        .and_then([&](const Ideal& l) { return dual(l, gram_); });
}

auto Field::norm(const Ideal& a) const -> Result<BigRational> {
    if (!well_formed(a, degree())) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return determinant_of(rational_rows(a)).transform([](const BigRational& d) {
        return d.sign() < 0 ? d.negate() : d;
    });
}

auto Field::different() const -> Result<Ideal> {
    return dual(unit_ideal(), gram_).and_then([this](const Ideal& c) { return inverse(c); });
}

namespace {

// Bareiss elimination: every division is exact.
auto integer_determinant(std::vector<Row> m) -> BigInt {
    const std::size_t n = m.size();
    BigInt previous = big(1);
    bool negate = false;
    for (std::size_t k = 0; k + 1 < n; ++k) {
        std::size_t pivot = k;
        while (pivot < n && m[pivot][k].is_zero()) {
            ++pivot;
        }
        if (pivot == n) {
            return BigInt{};
        }
        if (pivot != k) {
            std::swap(m[pivot], m[k]);
            negate = !negate;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            for (std::size_t j = k + 1; j < n; ++j) {
                m[i][j] = quotient(
                    m[i][j].multiply(m[k][k]).subtract(m[i][k].multiply(m[k][j])), previous);
            }
        }
        previous = m[k][k];
    }
    const BigInt last = m.back().back();
    return negate ? last.negate() : last;
}

// Whether a small combination of the basis of the integral ideal P has absolute norm `size`,
// which makes it a generator: P is then principal. Combinations with coefficients of absolute
// value 1 come first, then 2, and so on, up to kTries of them.
auto generator_in(const Ideal& prime, const BigInt& size, const Table& table) -> bool {
    const std::size_t n = table.size();
    // The matrix of multiplication by each basis element of the ideal.
    std::vector<std::vector<Row>> matrices;
    for (const Row& element : prime.basis) {
        std::vector<Row> m(n, Row(n));
        for (auto&& [c, products] : std::views::zip(element, table)) {
            for (auto&& [out, v] : std::views::zip(m, products)) {
                for (auto&& [o, t] : std::views::zip(out, v)) {
                    o = o.add(c.multiply(t));
                }
            }
        }
        matrices.push_back(std::move(m));
    }
    constexpr std::size_t kTries = 3000;
    std::size_t tries = 0;
    for (i64 radius = 1; tries < kTries; ++radius) {
        std::vector<i64> c(n, -radius);
        for (bool more = true; more && tries < kTries;) {
            if (std::ranges::any_of(c, [radius](i64 v) { return std::abs(v) == radius; })) {
                ++tries;
                std::vector<Row> sum(n, Row(n));
                for (auto&& [value, m] : std::views::zip(c, matrices)) {
                    for (auto&& [out, row] : std::views::zip(sum, m)) {
                        for (auto&& [o, v] : std::views::zip(out, row)) {
                            o = o.add(v.multiply(big(value)));
                        }
                    }
                }
                if (integer_determinant(std::move(sum)).abs() == size) {
                    return true;
                }
            }
            // The next vector of [-radius, radius]^n.
            more = false;
            for (i64& v : c) {
                if (v < radius) {
                    ++v;
                    more = true;
                    break;
                }
                v = -radius;
            }
        }
    }
    return false;
}

// The largest k with the integral ideal i inside prime^k, at most `limit`.
auto exponent_in(const Ideal& i, const Ideal& prime, const Table& table, std::size_t limit)
    -> Result<std::int64_t> {
    Result<Ideal> power{prime};
    for (std::size_t k = 0; k <= limit; ++k) {
        const auto inside = power.and_then([&](const Ideal& q) {
            return inverse_matrix(rational_rows(q))
                .transform([&](const std::vector<Rats>& back) {
                    return std::ranges::all_of(rational_rows(i), [&](const Rats& r) {
                        return std::ranges::all_of(row_times(r, back), &BigRational::is_integer);
                    });
                });
        });
        if (!inside || !*inside) {
            return inside.transform([k](bool) { return static_cast<std::int64_t>(k); });
        }
        power = power.and_then(
            [&](const Ideal& q) { return lattice_product(q, prime, table); });
    }
    return make_error<std::int64_t>(MathError::not_converged);
}

// By residue degree, then ramification, then the basis.
auto prime_less(const PrimeIdeal& x, const PrimeIdeal& y) -> bool {
    if (x.residue_degree != y.residue_degree) {
        return x.residue_degree < y.residue_degree;
    }
    if (x.ramification != y.ramification) {
        return x.ramification < y.ramification;
    }
    return std::ranges::lexicographical_compare(x.ideal.basis, y.ideal.basis);
}

// The primes above p are the maximal ideals of O/pO. Modulo the radical it is a product of fields,
// whose idempotents are found among the solutions of x^p = x.
struct Splitter {
    const Algebra& a;
    Modp one;

    [[nodiscard]] auto split(std::vector<Modp> ideal) const -> Result<std::vector<Echelon>> {
        const std::size_t n = a.table.size();
        const u64 p = a.p;
        const Echelon e = echelon(std::move(ideal), n, p);
        // x with x^p - x in the ideal.
        const auto reduce = [&](Modp v) {
            for (auto&& [row, pivot] : std::views::zip(e.rows, e.pivots)) {
                const u64 c = v[pivot];
                if (c != 0) {
                    for (auto&& [x, y] : std::views::zip(v, row)) {
                        x = (x + (p - c) * y) % p;
                    }
                }
            }
            return v;
        };
        std::vector<Modp> images;
        for (std::size_t i = 0; i < n; ++i) {
            const Modp x = unit_vector(n, i);
            Modp y = a.pth_power(x);
            for (auto&& [u, v] : std::views::zip(y, x)) {
                u = (u + p - v) % p;
            }
            images.push_back(reduce(std::move(y)));
        }
        const auto fixed = kernel(images, p);
        // dim (fixed / ideal) is the number of primes over the ideal; a fixed element outside
        // F_p + ideal separates two of them.
        for (const Modp& b : fixed) {
            const Modp r = reduce(b);
            const Modp u = reduce(one);
            if (echelon({r, u}, n, p).rows.size() < 2) {
                continue;
            }
            return separate(e, b);
        }
        return std::vector<Echelon>{e};
    }

    // b satisfies b^p = b modulo the ideal, so it is in F_p in each field: split by its values.
    [[nodiscard]] auto separate(const Echelon& e, const Modp& b) const
        -> Result<std::vector<Echelon>> {
        const std::size_t n = a.table.size();
        const u64 p = a.p;
        // The minimal polynomial of b modulo the ideal: the first dependency among its powers.
        std::vector<Modp> powers{one};
        std::optional<Modp> relation;
        while (!relation && powers.size() <= n + 1) {
            powers.push_back(a.multiply(powers.back(), b));
            std::vector<Modp> images = powers;
            images.insert(images.end(), e.rows.begin(), e.rows.end());
            const auto dependencies = kernel(images, p);
            if (!dependencies.empty()) {
                relation = Modp(dependencies.front().begin(),
                                dependencies.front().begin() +
                                    static_cast<std::ptrdiff_t>(powers.size()));
            }
        }
        if (!relation) {
            return make_error<std::vector<Echelon>>(MathError::domain_error);
        }
        return gf::Field::extension(p, 1).and_then(
            [&](const gf::Field& field) -> Result<std::vector<Echelon>> {
                const auto values = gf::PolynomialRing(field).roots(
                    std::ranges::to<gf::FieldPoly>(
                        *relation |
                        std::views::transform([](u64 c) { return gf::Element{c}; })));
                if (!values || values->size() < 2) {
                    return make_error<std::vector<Echelon>>(MathError::domain_error);
                }
                std::vector<Echelon> out;
                return for_all(*values,
                               [&](const gf::Element& value) {
                                   // The ideal generated by the ideal and b - value.
                                   Modp g = b;
                                   for (auto&& [x, o] : std::views::zip(g, one)) {
                                       x = (x + (p - value.front()) % p * o) % p;
                                   }
                                   std::vector<Modp> rows = e.rows;
                                   for (std::size_t i = 0; i < n; ++i) {
                                       rows.push_back(a.multiply(g, unit_vector(n, i)));
                                   }
                                   return split(std::move(rows))
                                       .transform([&out](const std::vector<Echelon>& parts) {
                                           out.insert(out.end(), parts.begin(), parts.end());
                                       });
                               })
                    .transform([&out] { return std::move(out); });
            });
    }
};

}  // namespace

auto Field::factor_prime(const BigInt& p) const -> Result<std::vector<PrimeIdeal>> {
    using Out = std::vector<PrimeIdeal>;
    if (p >= big(i64{1} << 31)) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto small = small_value(p);
    if (!small || *small < 2 || !gf::Field::extension(static_cast<u64>(*small), 1)) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t n = degree();
    const Algebra a = algebra(table_, static_cast<u64>(*small));
    Element identity(n, rat(big(0)));
    identity.front() = rat(big(1));
    Modp one;
    for (const BigRational& c : row_times(identity, to_basis_)) {
        one.push_back(residue_u64(c.numerator(), a.p));  // 1 is in the order
    }
    const Splitter splitter{.a = a, .one = one};
    Ideal whole = unit_ideal();
    for (std::size_t i = 0; i < n; ++i) {
        whole.basis[i][i] = p;
    }
    const auto prime_above = [&](const Echelon& e) {
        return lifted(e.rows, n, p).and_then([&](Rows rows) {
            const Ideal ideal{std::move(rows), big(1)};
            // e is the largest k with pO inside P^k.
            return exponent_in(whole, ideal, table_, n)
                .transform([&](std::int64_t k) {
                    return PrimeIdeal{.prime = p,
                                      .ramification = static_cast<std::size_t>(k),
                                      .residue_degree = n - e.rows.size(),
                                      .ideal = ideal};
                });
        });
    };
    return splitter.split(radical(a)).and_then(
        [&](const std::vector<Echelon>& primes) -> Result<Out> {
            Out out;
            std::size_t total = 0;
            return for_all(primes,
                           [&](const Echelon& e) {
                               return prime_above(e).transform([&](PrimeIdeal prime) {
                                   total += prime.ramification * prime.residue_degree;
                                   out.push_back(std::move(prime));
                               });
                           })
                .and_then([&]() -> Result<Out> {
                    if (total != n) {
                        return make_error<Out>(MathError::domain_error);
                    }
                    std::ranges::sort(out, prime_less);
                    return std::move(out);
                });
        });
}

auto Field::factor(const Ideal& a) const -> Result<std::vector<IdealPower>> {
    using Out = std::vector<IdealPower>;
    if (!well_formed(a, degree())) {
        return make_error<Out>(MathError::domain_error);
    }
    // J = denominator * a is integral.
    Ideal whole{a.basis, big(1)};
    const auto size = norm(whole);
    if (!size || size->is_zero()) {
        return make_error<Out>(MathError::domain_error);
    }
    Ideal scalar = unit_ideal();
    for (std::size_t i = 0; i < degree(); ++i) {
        scalar.basis[i][i] = a.denominator;
    }
    std::set<BigInt> primes;
    const std::array<BigInt, 2> numbers{size->numerator(), a.denominator};
    Out out;
    // An exponent cannot exceed the bit length of the norm of the ideal.
    const std::size_t limit =
        4 * (size->numerator().to_string().size() + degree() * a.denominator.to_string().size());
    const auto exponents_above = [&](const BigInt& p) {
        return factor_prime(p).and_then([&](const std::vector<PrimeIdeal>& above) {
            return for_all(above, [&](const PrimeIdeal& prime) {
                return exponent_in(whole, prime.ideal, table_, limit)
                    .and_then([&](std::int64_t top) {
                        return exponent_in(scalar, prime.ideal, table_, limit)
                            .transform([&](std::int64_t bottom) {
                                if (top != bottom) {
                                    out.push_back({prime, top - bottom});
                                }
                            });
                    });
            });
        });
    };
    return for_all(numbers,
                   [&primes](const BigInt& m) {
                       return integers::factor(m).and_then(
                           [&primes](const integers::Factorization& parts) -> Result<void> {
                               if (!parts.complete()) {
                                   return std::unexpected(MathError::not_converged);
                               }
                               for (const auto& part : parts.primes) {
                                   primes.insert(part.prime);
                               }
                               return {};
                           });
                   })
        .and_then([&] { return for_all(primes, exponents_above); })
        .transform([&out] { return std::move(out); });
}

// (4/pi)^s n!/n^n sqrt|d|, between rational bounds that agree on the floor.
auto Field::minkowski_bound() const -> Result<BigInt> {
    const u64 n = degree();
    const std::size_t s = signature_.complex_pairs;
    const BigInt scale = big(10).pow(30);
    // pi to 30 places, rounded down; the square root of |d|, rounded down.
    return BigInt::from_string("3141592653589793238462643383279")
        .and_then([&](const BigInt& pi) {
            return integers::integer_root(
                       discriminant_.abs().multiply(scale.multiply(scale)), 2)
                .and_then([&](const integers::IntegerRoot& root) -> Result<BigInt> {
                    BigInt factorial = big(1);
                    for (u64 k = 2; k <= n; ++k) {
                        factorial = factorial.multiply(BigInt::from_u64(k));
                    }
                    const BigInt num = factorial.multiply(big(4).pow(s));
                    const BigInt den = BigInt::from_u64(n).pow(n).multiply(scale);
                    const BigInt low =
                        quotient_floor(num.multiply(root.root),
                                       den.multiply(pi.add(big(1)).pow(s)), scale.pow(s));
                    const BigInt high = quotient_floor(num.multiply(root.root.add(big(1))),
                                                       den.multiply(pi.pow(s)), scale.pow(s));
                    if (low != high) {
                        return make_error<BigInt>(MathError::not_converged);
                    }
                    return low;
                });
        });
}

auto Field::class_group() const -> Result<ClassGroup> {
    const std::size_t n = degree();
    if (n == 1) {
        return ClassGroup{big(1), {}};
    }
    if (n == 2) {
        const auto d = small_value(discriminant_);
        if (!d || std::abs(*d) > kMaxQuadraticDiscriminant) {
            return make_error<ClassGroup>(MathError::not_implemented);
        }
        return *d < 0 ? definite_class_group(*d) : indefinite_class_group(*d);
    }
    // Every prime ideal of norm up to the bound has to be principal.
    const auto principal_above = [this](const BigInt& p, const BigInt& bound) {
        return factor_prime(p).and_then(
            [&](const std::vector<PrimeIdeal>& above) -> Result<void> {
                for (const PrimeIdeal& prime : above) {
                    const BigInt size = p.pow(prime.residue_degree);
                    if (size <= bound && !generator_in(prime.ideal, size, table_)) {
                        return std::unexpected(MathError::not_converged);
                    }
                }
                return {};
            });
    };
    return minkowski_bound().and_then([&](const BigInt& bound) -> Result<ClassGroup> {
        if (bound > big(kMaxClassBound)) {
            return make_error<ClassGroup>(MathError::not_implemented);
        }
        Result<void> done{};
        for (i64 p = 2; big(p) <= bound; ++p) {
            if (gf::Field::extension(static_cast<u64>(p), 1)) {
                done = std::move(done).and_then([&] { return principal_above(big(p), bound); });
            }
        }
        return done.transform([] { return ClassGroup{big(1), {}}; });
    });
}

auto Field::torsion_order() const -> Result<std::size_t> {
    if (signature_.real > 0) {
        return std::size_t{2};
    }
    if (degree() == 2) {
        return std::size_t{discriminant_ == big(-3) ? 6U : discriminant_ == big(-4) ? 4U : 2U};
    }
    if (cyclotomic_ != 0) {
        return static_cast<std::size_t>(cyclotomic_ % 2 == 0 ? cyclotomic_ : 2 * cyclotomic_);
    }
    return make_error<std::size_t>(MathError::not_implemented);
}

// The least t, u > 0 with t^2 - D u^2 = +-4, among the convergents of (delta + sqrt D) / 2.
auto Field::fundamental_unit() const -> Result<RealQuadraticUnit> {
    if (degree() != 2 || discriminant_.sign() < 0) {
        return make_error<RealQuadraticUnit>(MathError::domain_error);
    }
    const auto d = small_value(discriminant_);
    if (!d || *d > kMaxQuadraticDiscriminant) {
        return make_error<RealQuadraticUnit>(MathError::not_implemented);
    }
    const i64 s = root_floor(*d);
    const i64 delta = *d % 2;
    i64 big_p = delta;
    i64 q = 2;
    BigInt p0 = big(1);
    BigInt p1 = big(0);
    BigInt q0 = big(0);
    BigInt q1 = big(1);
    const BigInt constant = big((delta - *d) / 4);
    for (int step = 0; step < 100000; ++step) {
        const i64 a = floor_div(big_p + s, q);
        p1 = std::exchange(p0, big(a).multiply(p0).add(p1));
        q1 = std::exchange(q0, big(a).multiply(q0).add(q1));
        const BigInt norm = p0.multiply(p0)
                                .subtract(big(delta).multiply(p0).multiply(q0))
                                .add(constant.multiply(q0).multiply(q0));
        if (norm.abs() == big(1)) {
            // unit = p - q (delta - sqrt D) / 2 = (t + q sqrt D) / 2 and sqrt D = (2 t_K + b) / i.
            const BigInt t = p0.add(p0).subtract(big(delta).multiply(q0));
            const BigRational half = fraction(big(1), big(2));
            const BigRational root_scale = fraction(big(1), index_);
            const Element unit{
                rat(t).add(rat(q0.multiply(f_[1])).multiply(root_scale)).multiply(half),
                rat(q0).multiply(root_scale)};
            return RealQuadraticUnit{unit, norm.sign(),
                                     log_sum(t, q0, static_cast<double>(*d)) - std::numbers::ln2};
        }
        big_p = a * q - big_p;
        q = (*d - big_p * big_p) / q;
    }
    return make_error<RealQuadraticUnit>(MathError::not_converged);
}

}  // namespace nimblecas::nf
