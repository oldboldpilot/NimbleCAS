// The implementation of nimblecas.normal_forms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.normal_forms;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.bigfactor;
import nimblecas.jordan;
import nimblecas.eigen;

namespace nimblecas {
namespace {

using Poly = BigRationalPoly;
using Q = BigRational;
using Rows = std::vector<std::vector<Q>>;

[[nodiscard]] auto one_poly() -> Poly { return Poly::constant(Q::from_int(1)); }

[[nodiscard]] auto reciprocal(const Q& q) -> Q { return *q.reciprocal(); }  // q != 0

// Polynomial division by a nonzero divisor cannot fail.
[[nodiscard]] auto quotient(const Poly& a, const Poly& b) -> Poly { return a.divide(b)->quotient; }
[[nodiscard]] auto remainder(const Poly& a, const Poly& b) -> Poly {
    return a.divide(b)->remainder;
}

[[nodiscard]] auto valid(const PolyMatrix& m) -> bool {
    return m.rows > 0 && m.cols > 0 && m.rows <= kMaxFormDimension &&
           m.cols <= kMaxFormDimension && m.data.size() == m.rows * m.cols;
}

[[nodiscard]] auto valid(const BigMatrix& m) -> bool {
    return m.rows() > 0 && m.cols() > 0 && m.rows() <= kMaxFormDimension &&
           m.cols() <= kMaxFormDimension;
}

[[nodiscard]] auto to_rows(const BigMatrix& m) -> Rows {
    Rows r(m.rows(), std::vector<Q>(m.cols()));
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            r.at(i).at(j) = m.at(i, j);
        }
    }
    return r;
}

[[nodiscard]] auto from_rows(Rows r) -> BigMatrix { return *BigMatrix::from_rows(std::move(r)); }

[[nodiscard]] auto zero_rows(std::size_t r, std::size_t c) -> Rows {
    return Rows(r, std::vector<Q>(c));
}

// --- Elementary operations on polynomial matrices --------------------------------

// row i += f row k
auto add_row(PolyMatrix& m, std::size_t i, std::size_t k, const Poly& f) -> void {
    for (std::size_t j = 0; j < m.cols; ++j) {
        m.at(i, j) = m.at(i, j).add(f.multiply(m.at(k, j)));
    }
}
auto add_column(PolyMatrix& m, std::size_t j, std::size_t k, const Poly& f) -> void {
    for (std::size_t i = 0; i < m.rows; ++i) {
        m.at(i, j) = m.at(i, j).add(f.multiply(m.at(i, k)));
    }
}
auto swap_row(PolyMatrix& m, std::size_t i, std::size_t k) -> void {
    for (std::size_t j = 0; j < m.cols; ++j) {
        std::swap(m.at(i, j), m.at(k, j));
    }
}
auto swap_column(PolyMatrix& m, std::size_t j, std::size_t k) -> void {
    for (std::size_t i = 0; i < m.rows; ++i) {
        std::swap(m.at(i, j), m.at(i, k));
    }
}
auto scale_row(PolyMatrix& m, std::size_t i, const Q& s) -> void {
    for (std::size_t j = 0; j < m.cols; ++j) {
        m.at(i, j) = m.at(i, j).scale(s);
    }
}

// Smith elimination, keeping the inverse of the left transform: its columns are the generators of
// the cyclic summands.
class SmithState {
public:
    explicit SmithState(const PolyMatrix& m)
        : form(m),
          left(PolyMatrix::identity(m.rows)),
          inverse(PolyMatrix::identity(m.rows)),
          right(PolyMatrix::identity(m.cols)) {}

    PolyMatrix form;
    PolyMatrix left;
    PolyMatrix inverse;
    PolyMatrix right;

    auto row_add(std::size_t i, std::size_t k, const Poly& f) -> void {
        add_row(form, i, k, f);
        add_row(left, i, k, f);
        add_column(inverse, k, i, f.negate());
    }
    auto row_swap(std::size_t i, std::size_t k) -> void {
        swap_row(form, i, k);
        swap_row(left, i, k);
        swap_column(inverse, i, k);
    }
    auto row_scale(std::size_t i, const Q& s) -> void {
        scale_row(form, i, s);
        scale_row(left, i, s);
        for (std::size_t r = 0; r < inverse.rows; ++r) {
            inverse.at(r, i) = inverse.at(r, i).scale(reciprocal(s));
        }
    }
    auto column_add(std::size_t j, std::size_t k, const Poly& f) -> void {
        add_column(form, j, k, f);
        add_column(right, j, k, f);
    }
    auto column_swap(std::size_t j, std::size_t k) -> void {
        swap_column(form, j, k);
        swap_column(right, j, k);
    }

    auto reduce() -> void {
        const std::size_t limit = std::min(form.rows, form.cols);
        for (std::size_t t = 0; t < limit; ++t) {
            for (;;) {
                if (!bring_pivot(t)) {
                    return;  // the rest is zero
                }
                if (clear(t)) {
                    break;
                }
            }
            row_scale(t, reciprocal(form.at(t, t).leading_coefficient()));
        }
    }

private:
    // Moves a nonzero entry of least degree of the trailing block to (t, t).
    auto bring_pivot(std::size_t t) -> bool {
        std::optional<std::pair<std::size_t, std::size_t>> best;
        for (std::size_t i = t; i < form.rows; ++i) {
            for (std::size_t j = t; j < form.cols; ++j) {
                if (!form.at(i, j).is_zero() &&
                    (!best || form.at(i, j).degree() < form.at(best->first, best->second).degree())) {
                    best = {i, j};
                }
            }
        }
        if (!best) {
            return false;
        }
        if (best->first != t) {
            row_swap(t, best->first);
        }
        if (best->second != t) {
            column_swap(t, best->second);
        }
        return true;
    }
    // Reduces row and column t by the pivot; false if a smaller pivot appeared.
    auto clear(std::size_t t) -> bool {
        const Poly pivot = form.at(t, t);
        bool clean = true;
        for (std::size_t i = t + 1; i < form.rows; ++i) {
            if (!form.at(i, t).is_zero()) {
                row_add(i, t, quotient(form.at(i, t), pivot).negate());
                clean = clean && form.at(i, t).is_zero();
            }
        }
        for (std::size_t j = t + 1; j < form.cols; ++j) {
            if (!form.at(t, j).is_zero()) {
                column_add(j, t, quotient(form.at(t, j), pivot).negate());
                clean = clean && form.at(t, j).is_zero();
            }
        }
        if (!clean) {
            return false;
        }
        // The pivot must divide everything below and to the right.
        for (std::size_t i = t + 1; i < form.rows; ++i) {
            for (std::size_t j = t + 1; j < form.cols; ++j) {
                if (!remainder(form.at(i, j), pivot).is_zero()) {
                    row_add(t, i, one_poly());
                    return false;
                }
            }
        }
        return true;
    }
};

[[nodiscard]] auto invariant_polys(const PolyMatrix& form) -> std::vector<Poly> {
    std::vector<Poly> out;
    for (std::size_t i = 0; i < std::min(form.rows, form.cols); ++i) {
        if (!form.at(i, i).is_zero()) {
            out.push_back(form.at(i, i));
        }
    }
    return out;
}

// --- Companion blocks ---------------------------------------------------------

struct PrimeFactor {
    Poly prime;  // monic
    std::int64_t exponent;
};

// Polynomials over Z/p, coefficients from the constant term, no trailing zeros.
using Residues = std::vector<std::int64_t>;

auto trim(Residues& a) -> void {
    while (!a.empty() && a.back() == 0) {
        a.pop_back();
    }
}

// a mod f, for a monic f.
[[nodiscard]] auto reduce_mod(Residues a, const Residues& f, std::int64_t p) -> Residues {
    trim(a);
    while (a.size() >= f.size()) {
        const std::int64_t lead = a.back();
        auto slot = a.end() - static_cast<std::ptrdiff_t>(f.size());
        for (const std::int64_t c : f) {
            *slot = ((*slot - lead * c) % p + p) % p;
            ++slot;
        }
        trim(a);
    }
    return a;
}

[[nodiscard]] auto make_monic(Residues a, std::int64_t p) -> Residues {
    std::int64_t inverse = 1;
    for (std::int64_t k = 0; k < p - 2; ++k) {
        inverse = inverse * a.back() % p;  // Fermat
    }
    for (std::int64_t& c : a) {
        c = c * inverse % p;
    }
    return a;
}

[[nodiscard]] auto times_mod(const Residues& a, const Residues& b, const Residues& f,
                             std::int64_t p) -> Residues {
    if (a.empty() || b.empty()) {
        return {};
    }
    Residues out(a.size() + b.size() - 1, 0);
    auto start = out.begin();
    for (const std::int64_t x : a) {
        auto slot = start++;
        for (const std::int64_t y : b) {
            *slot = (*slot + x * y) % p;
            ++slot;
        }
    }
    return reduce_mod(std::move(out), f, p);
}

// A proof that the monic p(x) is irreducible over Q: it is so modulo some small prime. A false
// answer proves nothing. It spares the factorizer, which is slow on irreducible input.
[[nodiscard]] auto irreducible_modulo_a_prime(const Poly& poly) -> bool {
    auto exact = to_ratpoly(poly);
    if (!exact || exact->degree() < 2) {
        return false;
    }
    std::int64_t common = 1;
    for (const Rational& c : exact->coefficients()) {
        if (__builtin_mul_overflow(common / std::gcd(common, c.denominator()), c.denominator(),
                                   &common)) {
            return false;
        }
    }
    for (const std::int64_t p : {2,  3,  5,  7,  11, 13, 17, 19, 23, 29, 31, 37,
                                 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89}) {
        if (common % p == 0) {
            continue;
        }
        Residues f;
        for (const Rational& c : exact->coefficients()) {
            const std::int64_t n = (c.numerator() % p + p) % p;
            f.push_back(n * ((common / c.denominator()) % p) % p);
        }
        f = make_monic(std::move(f), p);
        // Reducible means a factor of degree d <= n/2, which divides x^(p^d) - x.
        const Residues x{0, 1};
        Residues power = x;
        bool proven = true;
        for (std::size_t d = 1; 2 * d < f.size() && proven; ++d) {
            const Residues base = power;
            for (std::int64_t k = 1; k < p; ++k) {
                power = times_mod(power, base, f, p);
            }
            Residues a = f;
            Residues b = power;
            b.resize(std::max<std::size_t>(b.size(), 2), 0);
            b.at(1) = (b.at(1) + p - 1) % p;
            trim(b);
            while (!b.empty()) {
                const Residues monic_b = make_monic(b, p);
                a = reduce_mod(std::move(a), monic_b, p);
                std::swap(a, b);
            }
            proven = a.size() == 1;
        }
        if (proven) {
            return true;
        }
    }
    return false;
}

// Both signs of every divisor of v, or nothing if v is zero or too large to divide by trial.
[[nodiscard]] auto signed_divisors(std::int64_t v) -> std::optional<std::vector<std::int64_t>> {
    constexpr std::int64_t kLimit = 1'000'000'000'000;
    if (v == 0 || v > kLimit || v < -kLimit) {
        return std::nullopt;
    }
    const std::int64_t m = v < 0 ? -v : v;
    std::vector<std::int64_t> out;
    for (std::int64_t d = 1; d <= m / d; ++d) {
        if (m % d == 0) {
            out.insert(out.end(), {d, -d});
            if (d != m / d) {
                out.insert(out.end(), {m / d, -(m / d)});
            }
        }
    }
    return out;
}

// Whether g divides f in Z[x], coefficients ascending; nothing on overflow.
[[nodiscard]] auto divides(const std::vector<std::int64_t>& g, std::vector<std::int64_t> f)
    -> std::optional<bool> {
    const std::size_t degree = g.size() - 1;
    for (std::size_t top = f.size() - 1; top >= degree; --top) {
        if (f.at(top) % g.back() != 0) {
            return false;
        }
        const std::int64_t t = f.at(top) / g.back();
        for (std::size_t j = 0; j <= degree; ++j) {
            const std::size_t at = top - degree + j;
            std::int64_t product = 0;
            if (__builtin_mul_overflow(t, g.at(j), &product) ||
                __builtin_sub_overflow(f.at(at), product, &f.at(at))) {
                return std::nullopt;
            }
        }
        if (top == degree) {
            break;
        }
    }
    return std::ranges::all_of(f, [](std::int64_t c) { return c == 0; });
}

// A proof of irreducibility for degrees 2 to 5, where a reducible f has a factor of degree at
// most 2. By Gauss's lemma that factor g is in Z[x] with g's end coefficients dividing f's and
// g(1) dividing f(1), so every candidate can be tried. Some polynomials, palindromic quartics
// among them, factor modulo every prime and are only settled this way.
[[nodiscard]] auto irreducible_by_trial(const Poly& poly) -> bool {
    auto exact = to_ratpoly(poly);
    if (!exact || exact->degree() < 2 || exact->degree() > 5) {
        return false;
    }
    std::int64_t common = 1;
    for (const Rational& c : exact->coefficients()) {
        if (__builtin_mul_overflow(common / std::gcd(common, c.denominator()), c.denominator(),
                                   &common)) {
            return false;
        }
    }
    std::vector<std::int64_t> f;
    std::int64_t at_one = 0;
    for (const Rational& c : exact->coefficients()) {
        std::int64_t n = 0;
        if (__builtin_mul_overflow(c.numerator(), common / c.denominator(), &n) ||
            __builtin_add_overflow(at_one, n, &at_one)) {
            return false;
        }
        f.push_back(n);
    }
    const auto leading = signed_divisors(f.back());
    const auto constant = signed_divisors(f.front());
    const auto one = signed_divisors(at_one);
    constexpr std::size_t kCandidates = 200'000;
    if (!leading || !constant || !one ||
        leading->size() * constant->size() > kCandidates / one->size()) {
        return false;
    }
    for (const std::int64_t a : *leading) {
        if (a < 0) {
            continue;
        }
        for (const std::int64_t c : *constant) {
            const auto linear = divides({c, a}, f);
            if (!linear || *linear) {
                return false;
            }
            for (const std::int64_t value : *one) {
                const auto quadratic = f.size() > 3 ? divides({c, value - a - c, a}, f)
                                                    : std::optional<bool>{false};
                if (!quadratic || *quadratic) {
                    return false;
                }
            }
        }
    }
    return true;
}

[[nodiscard]] auto prime_factors(const Poly& p) -> Result<std::vector<PrimeFactor>> {
    if (irreducible_modulo_a_prime(p) || irreducible_by_trial(p)) {
        return std::vector<PrimeFactor>{{.prime = p, .exponent = 1}};
    }
    return factor_over_Q(p).and_then([&](const auto& f) -> Result<std::vector<PrimeFactor>> {
        std::vector<PrimeFactor> out;
        for (const auto& [q, e] : f) {
            if (q.degree() > 0) {
                out.push_back({.prime = *q.monic(), .exponent = e});
            }
        }
        return std::move(out);
    });
}

[[nodiscard]] auto power_of(const Poly& p, std::int64_t e) -> Poly {
    Poly out = one_poly();
    for (std::int64_t i = 0; i < e; ++i) {
        out = out.multiply(p);
    }
    return out;
}

// The order of the elementary divisors: (degree of p, coefficients of p, e).
[[nodiscard]] auto before(const PrimeFactor& a, const PrimeFactor& b) -> bool {
    if (a.prime.degree() != b.prime.degree()) {
        return a.prime.degree() < b.prime.degree();
    }
    for (std::int64_t i = a.prime.degree(); i >= 0; --i) {
        const auto x = a.prime.coefficient(static_cast<std::size_t>(i));
        const auto y = b.prime.coefficient(static_cast<std::size_t>(i));
        if (x != y) {
            return x < y;
        }
    }
    return a.exponent < b.exponent;
}

// p(A) v.
[[nodiscard]] auto apply_poly(const Poly& p, const Rows& a, const std::vector<Q>& v)
    -> std::vector<Q> {
    std::vector<Q> acc(v.size());
    for (const Q& c : std::views::reverse(p.coefficients())) {
        std::vector<Q> next(v.size());
        for (std::size_t i = 0; i < v.size(); ++i) {
            Q sum = c.multiply(v.at(i));
            for (std::size_t j = 0; j < v.size(); ++j) {
                if (!a.at(i).at(j).is_zero() && !acc.at(j).is_zero()) {
                    sum = sum.add(a.at(i).at(j).multiply(acc.at(j)));
                }
            }
            next.at(i) = sum;
        }
        acc = std::move(next);
    }
    return acc;
}

// The block's companion matrix: ones below the diagonal, -coefficients in the last column.
auto put_companion(Rows& m, std::size_t row, std::size_t col, const Poly& p) -> void {
    const auto d = static_cast<std::size_t>(p.degree());
    for (std::size_t i = 0; i < d; ++i) {
        m.at(row + i).at(col + d - 1) = p.coefficient(i).negate();
        if (i + 1 < d) {
            m.at(row + i + 1).at(col + i) = Q::from_int(1);
        }
    }
}

struct Cyclic {
    Poly annihilator;
    std::vector<Q> generator;
};

// Q^n as a Q[x]-module under A, split into cyclic summands with the invariant factors as
// annihilators (the Smith form of x I - A).
[[nodiscard]] auto cyclic_parts(const BigMatrix& a) -> Result<std::vector<Cyclic>> {
    using Out = std::vector<Cyclic>;
    if (!a.is_square() || !valid(a)) {
        return make_error<Out>(MathError::domain_error);
    }
    return PolyMatrix::characteristic(a).and_then([&](const auto& xi) -> Result<Out> {
        SmithState s(xi);
        s.reduce();
        const Rows rows = to_rows(a);
        const std::size_t n = a.rows();
        Out out;
        for (std::size_t i = 0; i < n; ++i) {
            const Poly d = s.form.at(i, i);
            if (d.degree() < 1) {
                continue;
            }
            std::vector<Q> v(n);
            for (std::size_t k = 0; k < n; ++k) {
                std::vector<Q> e(n);
                e.at(k) = Q::from_int(1);
                const auto image = apply_poly(s.inverse.at(k, i), rows, e);
                std::ranges::transform(v, image, v.begin(),
                                       [](const Q& x, const Q& y) { return x.add(y); });
            }
            out.push_back({.annihilator = d, .generator = std::move(v)});
        }
        return std::move(out);
    });
}

[[nodiscard]] auto assemble(const Rows& a, const std::vector<Cyclic>& parts) -> SimilarityForm {
    const std::size_t n = a.size();
    Rows form = zero_rows(n, n);
    Rows transform = zero_rows(n, n);
    SimilarityForm out;
    std::size_t at = 0;
    for (const Cyclic& c : parts) {
        put_companion(form, at, at, c.annihilator);
        std::vector<Q> v = c.generator;
        for (std::int64_t k = 0; k < c.annihilator.degree(); ++k, ++at) {
            for (std::size_t i = 0; i < n; ++i) {
                transform.at(i).at(at) = v.at(i);
            }
            v = apply_poly(Poly::monomial(Q::from_int(1), 1), a, v);
        }
        out.blocks.push_back(c.annihilator);
    }
    out.form = from_rows(std::move(form));
    out.transform = from_rows(std::move(transform));
    return out;
}

// --- Linear algebra over Q ------------------------------------------------------

// Reduced row echelon form in place; returns the pivot columns.
auto row_reduce(Rows& m, std::size_t cols) -> std::vector<std::size_t> {
    std::vector<std::size_t> pivots;
    std::size_t row = 0;
    for (std::size_t c = 0; c < cols && row < m.size(); ++c) {
        std::size_t sel = row;
        while (sel < m.size() && m.at(sel).at(c).is_zero()) {
            ++sel;
        }
        if (sel == m.size()) {
            continue;
        }
        std::swap(m.at(sel), m.at(row));
        const Q inv = reciprocal(m.at(row).at(c));
        for (Q& x : m.at(row)) {
            x = x.multiply(inv);
        }
        for (std::size_t r = 0; r < m.size(); ++r) {
            if (r == row || m.at(r).at(c).is_zero()) {
                continue;
            }
            const Q f = m.at(r).at(c);
            for (std::size_t j = c; j < m.at(r).size(); ++j) {
                if (!m.at(row).at(j).is_zero()) {
                    m.at(r).at(j) = m.at(r).at(j).subtract(f.multiply(m.at(row).at(j)));
                }
            }
        }
        pivots.push_back(c);
        ++row;
    }
    return pivots;
}

// --- Pencils ----------------------------------------------------------------------

// The dimension of the polynomial vectors of degree <= d in the kernel of A - x B.
[[nodiscard]] auto kernel_dimension(const BigMatrix& a, const BigMatrix& b, std::size_t d)
    -> std::size_t {
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    Rows t = zero_rows((d + 2) * m, (d + 1) * n);
    for (std::size_t k = 0; k <= d; ++k) {
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                t.at(k * m + i).at(k * n + j) = a.at(i, j);
                t.at((k + 1) * m + i).at(k * n + j) = b.at(i, j).negate();
            }
        }
    }
    return (d + 1) * n - row_reduce(t, (d + 1) * n).size();
}

// The minimal indices of the right kernel, ascending; `count` of them exist.
[[nodiscard]] auto minimal_indices(const BigMatrix& a, const BigMatrix& b, std::size_t count)
    -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    std::size_t previous = 0;
    std::size_t found = 0;  // indices <= d - 1
    for (std::size_t d = 0; out.size() < count && d <= a.rows() + a.cols(); ++d) {
        const std::size_t dimension = kernel_dimension(a, b, d);
        const std::size_t upto = dimension - previous;  // the number of indices <= d
        for (std::size_t i = found; i < upto; ++i) {
            out.push_back(d);
        }
        found = upto;
        previous = dimension;
    }
    return out;
}

[[nodiscard]] auto pencil(const BigMatrix& a, const BigMatrix& b) -> PolyMatrix {
    PolyMatrix p = PolyMatrix::zero(a.rows(), a.cols());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            p.at(i, j) = Poly::from_coeffs({a.at(i, j), b.at(i, j).negate()});
        }
    }
    return p;
}

// Invertible P, Q with P^-1 K = M Q^-1 for the two pairs: the solutions of M_A Y = X K_A,
// M_B Y = X K_B form a linear space whose generic element is invertible when the pencils are
// equivalent.
[[nodiscard]] auto match_pencils(const BigMatrix& ma, const BigMatrix& mb, const BigMatrix& ka,
                                 const BigMatrix& kb) -> Result<EquivalencePair> {
    const std::size_t m = ma.rows();
    const std::size_t n = ma.cols();
    const std::size_t unknowns = m * m + n * n;  // X (m x m), then Y (n x n)
    Rows system = zero_rows(2 * m * n, unknowns);
    std::size_t equation = 0;
    for (const auto& [mine, theirs] : {std::pair{std::cref(ma), std::cref(ka)},
                                       std::pair{std::cref(mb), std::cref(kb)}}) {
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j, ++equation) {
                auto& row = system.at(equation);
                for (std::size_t k = 0; k < m; ++k) {
                    row.at(i * m + k) = theirs.get().at(k, j).negate();
                }
                for (std::size_t k = 0; k < n; ++k) {
                    row.at(m * m + k * n + j) = mine.get().at(i, k);
                }
            }
        }
    }
    const auto pivots = row_reduce(system, unknowns);
    std::vector<bool> is_pivot(unknowns, false);
    for (const std::size_t p : pivots) {
        is_pivot.at(p) = true;
    }
    std::mt19937_64 engine(20261222);
    for (int attempt = 0; attempt < 40; ++attempt) {
        // Small coefficients first; a wider range if the determinant keeps vanishing.
        const std::uint64_t range = attempt < 8 ? 3U : 101U;
        std::vector<Q> solution(unknowns);
        for (std::size_t j = 0; j < unknowns; ++j) {
            if (!is_pivot.at(j)) {
                solution.at(j) = Q::from_int(static_cast<std::int64_t>(engine() % (2 * range + 1)) -
                                             static_cast<std::int64_t>(range));
            }
        }
        for (std::size_t r = 0; r < pivots.size(); ++r) {
            Q sum;
            for (std::size_t j = pivots.at(r) + 1; j < unknowns; ++j) {
                if (!is_pivot.at(j) && !system.at(r).at(j).is_zero()) {
                    sum = sum.add(system.at(r).at(j).multiply(solution.at(j)));
                }
            }
            solution.at(pivots.at(r)) = sum.negate();
        }
        Rows x = zero_rows(m, m);
        Rows y = zero_rows(n, n);
        auto next = solution.begin();
        const auto fill = [&](Rows& block) {
            for (auto& row : block) {
                for (Q& v : row) {
                    v = *next++;
                }
            }
        };
        fill(x);
        fill(y);
        const BigMatrix xm = from_rows(std::move(x));
        const BigMatrix ym = from_rows(std::move(y));
        auto left = xm.solve(BigMatrix::identity(m));
        const auto det = ym.determinant();
        if (left && det && !det->is_zero()) {
            return EquivalencePair{.left = std::move(*left), .right = ym};
        }
    }
    return make_error<EquivalencePair>(MathError::not_converged);
}

// --- Congruence ----------------------------------------------------------------

[[nodiscard]] auto transposed(const BigMatrix& a) -> BigMatrix { return *a.transpose(); }

[[nodiscard]] auto symmetric_sign(const BigMatrix& a, std::int64_t sign) -> bool {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            if (a.at(i, j) != (sign > 0 ? a.at(j, i) : a.at(j, i).negate())) {
                return false;
            }
        }
    }
    return true;
}

// Simultaneous operations on the columns and rows of m, and on the columns of p.
auto congruent_add(Rows& m, Rows& p, std::size_t i, std::size_t k, const Q& f) -> void {
    for (auto& row : p) {
        row.at(i) = row.at(i).add(f.multiply(row.at(k)));
    }
    for (auto& row : m) {
        row.at(i) = row.at(i).add(f.multiply(row.at(k)));
    }
    for (std::size_t j = 0; j < m.size(); ++j) {
        m.at(i).at(j) = m.at(i).at(j).add(f.multiply(m.at(k).at(j)));
    }
}
auto congruent_swap(Rows& m, Rows& p, std::size_t i, std::size_t k) -> void {
    for (auto& row : p) {
        std::swap(row.at(i), row.at(k));
    }
    for (auto& row : m) {
        std::swap(row.at(i), row.at(k));
    }
    std::swap(m.at(i), m.at(k));
}

// The square root of a positive rational that is a square.
[[nodiscard]] auto rational_root(const Q& q) -> std::optional<Q> {
    const auto root = [](const BigInt& v) -> std::optional<BigInt> {
        if (v.sign() < 0) {
            return std::nullopt;
        }
        if (v.is_zero()) {
            return v;
        }
        // Newton's iteration from above.
        const BigInt two = BigInt::from_u64(2);
        BigInt x = v;
        BigInt y = v.add(BigInt::from_u64(1)).divide(two).value_or(v);
        while (y < x) {
            x = y;
            y = x.add(v.divide(x).value_or(x)).divide(two).value_or(x);
        }
        return x.multiply(x) == v ? std::optional<BigInt>{x} : std::nullopt;
    };
    const auto n = root(q.numerator());
    const auto d = root(q.denominator());
    if (!n || !d) {
        return std::nullopt;
    }
    return *Q::make(*n, *d);
}

// The eigenvalue search behind rational_jordan_form tries the divisors of the characteristic
// polynomial's coefficients, so their size bounds its time.
[[nodiscard]] auto searchable(const RationalPoly& chi) -> bool {
    constexpr std::int64_t kLimit = 1'000'000'000;
    std::int64_t common = 1;
    for (const Rational& c : chi.coefficients()) {
        if (__builtin_mul_overflow(common / std::gcd(common, c.denominator()), c.denominator(),
                                   &common) ||
            common > kLimit) {
            return false;
        }
    }
    return std::ranges::all_of(chi.coefficients(), [&](const Rational& c) {
        std::int64_t scaled = 0;
        return !__builtin_mul_overflow(c.numerator(), common / c.denominator(), &scaled) &&
               scaled <= kLimit && scaled >= -kLimit;
    });
}

}  // namespace

// --- PolyMatrix -----------------------------------------------------------------

auto PolyMatrix::zero(std::size_t rows, std::size_t cols) -> PolyMatrix {
    return {.rows = rows, .cols = cols, .data = std::vector<Poly>(rows * cols)};
}

auto PolyMatrix::identity(std::size_t n) -> PolyMatrix {
    PolyMatrix m = zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        m.at(i, i) = one_poly();
    }
    return m;
}

auto PolyMatrix::characteristic(const BigMatrix& a) -> Result<PolyMatrix> {
    if (!a.is_square()) {
        return make_error<PolyMatrix>(MathError::domain_error);
    }
    PolyMatrix m = zero(a.rows(), a.rows());
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.rows(); ++j) {
            m.at(i, j) = Poly::from_coeffs({a.at(i, j).negate(), Q::from_int(i == j ? 1 : 0)});
        }
    }
    return m;
}

auto PolyMatrix::times(const PolyMatrix& o) const -> Result<PolyMatrix> {
    if (cols != o.rows || data.size() != rows * cols || o.data.size() != o.rows * o.cols) {
        return make_error<PolyMatrix>(MathError::domain_error);
    }
    PolyMatrix out = zero(rows, o.cols);
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t k = 0; k < cols; ++k) {
            if (at(i, k).is_zero()) {
                continue;
            }
            for (std::size_t j = 0; j < o.cols; ++j) {
                out.at(i, j) = out.at(i, j).add(at(i, k).multiply(o.at(k, j)));
            }
        }
    }
    return out;
}

auto PolyMatrix::is_unimodular() const -> Result<bool> {
    if (!valid(*this) || rows != cols) {
        return make_error<bool>(MathError::domain_error);
    }
    SmithState s(*this);
    s.reduce();
    for (std::size_t i = 0; i < rows; ++i) {
        if (s.form.at(i, i).degree() != 0) {
            return false;
        }
    }
    return true;
}

// --- Polynomial forms -----------------------------------------------------------

auto polynomial_smith_form(const PolyMatrix& m) -> Result<PolynomialSmith> {
    if (!valid(m)) {
        return make_error<PolynomialSmith>(MathError::domain_error);
    }
    SmithState s(m);
    s.reduce();
    return PolynomialSmith{.left = std::move(s.left),
                           .form = std::move(s.form),
                           .right = std::move(s.right)};
}

auto polynomial_hermite_form(const PolyMatrix& m) -> Result<RowForm> {
    if (!valid(m)) {
        return make_error<RowForm>(MathError::domain_error);
    }
    PolyMatrix h = m;
    PolyMatrix u = PolyMatrix::identity(m.rows);
    const auto add = [&](std::size_t i, std::size_t k, const Poly& f) {
        add_row(h, i, k, f);
        add_row(u, i, k, f);
    };
    std::size_t row = 0;
    for (std::size_t c = 0; c < h.cols && row < h.rows; ++c) {
        for (;;) {
            std::optional<std::size_t> best;
            for (std::size_t i = row; i < h.rows; ++i) {
                if (!h.at(i, c).is_zero() &&
                    (!best || h.at(i, c).degree() < h.at(*best, c).degree())) {
                    best = i;
                }
            }
            if (!best) {
                break;
            }
            swap_row(h, row, *best);
            swap_row(u, row, *best);
            bool clean = true;
            for (std::size_t i = row + 1; i < h.rows; ++i) {
                if (!h.at(i, c).is_zero()) {
                    add(i, row, quotient(h.at(i, c), h.at(row, c)).negate());
                    clean = clean && h.at(i, c).is_zero();
                }
            }
            if (!clean) {
                continue;
            }
            const Q unit = reciprocal(h.at(row, c).leading_coefficient());
            scale_row(h, row, unit);
            scale_row(u, row, unit);
            for (std::size_t i = 0; i < row; ++i) {
                add(i, row, quotient(h.at(i, c), h.at(row, c)).negate());
            }
            ++row;
            break;
        }
    }
    return RowForm{.transform = std::move(u), .form = std::move(h)};
}

auto popov_form(const PolyMatrix& m) -> Result<RowForm> {
    if (!valid(m)) {
        return make_error<RowForm>(MathError::domain_error);
    }
    PolyMatrix f = m;
    PolyMatrix u = PolyMatrix::identity(m.rows);
    const auto add = [&](std::size_t i, std::size_t k, const Poly& q) {
        add_row(f, i, k, q);
        add_row(u, i, k, q);
    };
    struct Pivot {
        std::int64_t degree;
        std::size_t column;
    };
    const auto pivot = [&](std::size_t i) -> std::optional<Pivot> {
        std::optional<Pivot> p;
        for (std::size_t j = 0; j < f.cols; ++j) {
            const auto d = f.at(i, j).degree();
            if (d >= 0 && (!p || d >= p->degree)) {
                p = Pivot{.degree = d, .column = j};
            }
        }
        return p;
    };
    // c x^k with c = lead(a) / lead(b), k = deg a - deg b: cancels the leading term of a.
    const auto cancel = [](const Poly& a, const Poly& b) {
        return Poly::monomial(a.leading_coefficient()
                                  .multiply(reciprocal(b.leading_coefficient()))
                                  .negate(),
                              static_cast<std::size_t>(a.degree() - b.degree()));
    };
    for (bool changed = true; changed;) {
        changed = false;
        // Weak Popov form: distinct pivot columns.
        for (std::size_t i = 0; i < f.rows && !changed; ++i) {
            for (std::size_t k = 0; k < f.rows && !changed; ++k) {
                const auto a = pivot(i);
                const auto b = pivot(k);
                if (i != k && a && b && a->column == b->column && a->degree >= b->degree) {
                    add(i, k, cancel(f.at(i, a->column), f.at(k, b->column)));
                    changed = true;
                }
            }
        }
        // Lower degree than the pivot in every pivot column.
        for (std::size_t k = 0; k < f.rows && !changed; ++k) {
            const auto b = pivot(k);
            for (std::size_t i = 0; b && i < f.rows && !changed; ++i) {
                if (i != k && !f.at(i, b->column).is_zero() &&
                    f.at(i, b->column).degree() >= b->degree) {
                    add(i, k, cancel(f.at(i, b->column), f.at(k, b->column)));
                    changed = true;
                }
            }
        }
    }
    for (std::size_t i = 0; i < f.rows; ++i) {
        if (const auto p = pivot(i)) {
            const Q unit = reciprocal(f.at(i, p->column).leading_coefficient());
            scale_row(f, i, unit);
            scale_row(u, i, unit);
        }
    }
    const auto key = [&](std::size_t i) {
        const auto p = pivot(i);
        return p ? std::tuple{0, p->degree, p->column} : std::tuple{1, std::int64_t{0}, i};
    };
    for (std::size_t i = 0; i < f.rows; ++i) {
        std::size_t best = i;
        for (std::size_t k = i + 1; k < f.rows; ++k) {
            if (key(k) < key(best)) {
                best = k;
            }
        }
        if (best != i) {
            swap_row(f, i, best);
            swap_row(u, i, best);
        }
    }
    return RowForm{.transform = std::move(u), .form = std::move(f)};
}

auto smith_mcmillan_form(std::size_t rows, std::size_t cols,
                         const std::vector<PolynomialRatio>& entries) -> Result<SmithMcMillan> {
    if (rows == 0 || cols == 0 || rows > kMaxFormDimension || cols > kMaxFormDimension ||
        entries.size() != rows * cols) {
        return make_error<SmithMcMillan>(MathError::domain_error);
    }
    // N = d G with d the least common denominator.
    Poly common = one_poly();
    for (const auto& e : entries) {
        if (e.denominator.is_zero()) {
            return make_error<SmithMcMillan>(MathError::division_by_zero);
        }
        const Poly g = *common.gcd(e.denominator);
        common = *common.multiply(quotient(e.denominator, g)).monic();
    }
    PolyMatrix n = PolyMatrix::zero(rows, cols);
    for (std::size_t k = 0; k < entries.size(); ++k) {
        n.data.at(k) = entries.at(k).numerator.multiply(quotient(common, entries.at(k).denominator));
    }
    SmithState s(n);
    s.reduce();
    SmithMcMillan out{.left = std::move(s.left), .right = std::move(s.right), .diagonal = {}};
    for (const Poly& d : invariant_polys(s.form)) {
        const Poly g = *d.gcd(common);
        out.diagonal.push_back(
            {.numerator = quotient(d, g), .denominator = quotient(common, g)});
    }
    return out;
}

// --- Similarity --------------------------------------------------------------------

auto invariant_rational_form(const BigMatrix& a) -> Result<SimilarityForm> {
    return cyclic_parts(a).transform(
        [&](const std::vector<Cyclic>& parts) { return assemble(to_rows(a), parts); });
}

auto primary_rational_form(const BigMatrix& a) -> Result<SimilarityForm> {
    return cyclic_parts(a).and_then([&](const auto& parts) -> Result<SimilarityForm> {
        const Rows rows = to_rows(a);
        std::vector<std::pair<PrimeFactor, Cyclic>> split;
        return try_for_each(parts, [&](const Cyclic& c) -> Result<void> {
            return prime_factors(c.annihilator).transform([&](const auto& factors) {
                for (const PrimeFactor& f : factors) {
                    const Poly q = power_of(f.prime, f.exponent);
                    split.emplace_back(
                        f, Cyclic{.annihilator = q,
                                  .generator = apply_poly(quotient(c.annihilator, q), rows, c.generator)});
                }
            });
        }).and_then([&]() -> Result<SimilarityForm> {
            std::ranges::stable_sort(split, [](const auto& x, const auto& y) {
                return before(x.first, y.first);
            });
            std::vector<Cyclic> ordered;
            for (auto& [f, c] : split) {
                ordered.push_back(std::move(c));
            }
            return assemble(rows, ordered);
        });
    });
}

auto similarity_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<BigMatrix>> {
    using Out = std::optional<BigMatrix>;
    return zip_results(invariant_rational_form(a), invariant_rational_form(b)).and_then(unpacked([&](const auto& x, const auto& y) -> Result<Out> {
        if (!(x.form == y.form)) {
            return Out{};
        }
        // S = P_a P_b^-1.
        return y.transform.solve(BigMatrix::identity(b.rows())).and_then([&](const auto& inverse) { return x.transform.multiply(inverse); }).and_then([&](auto s) -> Result<Out> { return Out{std::move(s)}; });
    }));
}

auto weyr_form(const Matrix& a) -> Result<WeyrForm> {
    if (!a.is_square() || a.rows() == 0 || a.rows() > kMaxFormDimension) {
        return make_error<WeyrForm>(MathError::domain_error);
    }
    return characteristic_polynomial_int64(a).and_then([&](const RationalPoly& chi) {
        return searchable(chi) ? rational_jordan_form(a)
                               : make_error<RationalJordan>(MathError::not_implemented);
    }).and_then([&](const auto& jordan) -> Result<WeyrForm> {
        const std::size_t n = a.rows();
        const Matrix& j = jordan.jordan;
        // The Jordan blocks, gathered by eigenvalue in order of first appearance.
        struct Block {
            std::size_t start;
            std::size_t size;
        };
        std::vector<std::pair<Rational, std::vector<Block>>> groups;
        for (std::size_t i = 0; i < n;) {
            std::size_t end = i + 1;
            while (end < n && !j.at(end - 1, end).is_zero()) {
                ++end;
            }
            const Rational lambda = j.at(i, i);
            auto it = std::ranges::find(groups, lambda, [](const auto& g) { return g.first; });
            if (it == groups.end()) {
                groups.push_back({lambda, {}});
                it = std::prev(groups.end());
            }
            it->second.push_back({.start = i, .size = end - i});
            i = end;
        }
        std::vector<std::vector<Rational>> w(n, std::vector<Rational>(n, Rational::from_int(0)));
        auto p = w;
        WeyrForm out;
        std::size_t at = 0;
        for (auto& [lambda, blocks] : groups) {
            std::ranges::stable_sort(blocks, std::greater<>{}, &Block::size);
            std::vector<std::size_t> characteristic;
            std::size_t previous = at;
            // Level k holds the k-th vector of every chain of length >= k.
            for (std::size_t k = 0; k < blocks.front().size; ++k) {
                const std::size_t level = at;
                for (const Block& b : blocks) {
                    if (b.size <= k) {
                        continue;
                    }
                    for (std::size_t i = 0; i < n; ++i) {
                        p.at(i).at(at) = jordan.transform.at(i, b.start + k);
                    }
                    w.at(at).at(at) = lambda;
                    if (k > 0) {
                        w.at(previous + (at - level)).at(at) = Rational::from_int(1);
                    }
                    ++at;
                }
                characteristic.push_back(at - level);
                previous = level;
            }
            out.characteristics.push_back(std::move(characteristic));
        }
        auto form = Matrix::from_rows(std::move(w));
        auto transform = Matrix::from_rows(std::move(p));
        if (!form || !transform) {
            return make_error<WeyrForm>(MathError::domain_error);
        }
        out.form = std::move(*form);
        out.transform = std::move(*transform);
        return std::move(out);
    });
}

// --- Equivalence -------------------------------------------------------------------

namespace {

// P A Q = [[I_r, 0], [0, 0]].
struct RankForm {
    Rows left;
    Rows right;
    std::size_t rank;
};

[[nodiscard]] auto rank_form(const BigMatrix& a) -> RankForm {
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    // Row reduce [A | I].
    Rows w = to_rows(a);
    for (std::size_t i = 0; i < m; ++i) {
        w.at(i).resize(n + m);
        w.at(i).at(n + i) = Q::from_int(1);
    }
    const auto pivots = row_reduce(w, n);
    RankForm out{.left = zero_rows(m, m), .right = zero_rows(n, n), .rank = pivots.size()};
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < m; ++j) {
            out.left.at(i).at(j) = w.at(i).at(n + j);
        }
    }
    // Columns: the pivot columns first, then each free column cleared by them.
    std::size_t at = 0;
    for (const std::size_t c : pivots) {
        out.right.at(c).at(at++) = Q::from_int(1);
    }
    for (std::size_t c = 0; c < n; ++c) {
        if (std::ranges::binary_search(pivots, c)) {
            continue;
        }
        out.right.at(c).at(at) = Q::from_int(1);
        for (std::size_t r = 0; r < pivots.size(); ++r) {
            out.right.at(pivots.at(r)).at(at) = w.at(r).at(c).negate();
        }
        ++at;
    }
    return out;
}

}  // namespace

auto equivalence_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<EquivalencePair>> {
    using Out = std::optional<EquivalencePair>;
    if (!valid(a) || !valid(b)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a.rows() != b.rows() || a.cols() != b.cols()) {
        return Out{};
    }
    RankForm x = rank_form(a);
    RankForm y = rank_form(b);
    if (x.rank != y.rank) {
        return Out{};
    }
    // P = P_b^-1 P_a, Q = Q_a Q_b^-1.
    return zip_results(from_rows(std::move(y.left)).solve(from_rows(std::move(x.left))), from_rows(std::move(y.right)).solve(BigMatrix::identity(b.cols()))).and_then(unpacked([&](auto p, const auto& q_inverse) -> Result<Out> {
        return from_rows(std::move(x.right)).multiply(q_inverse).and_then([&](auto q) -> Result<Out> { return Out{EquivalencePair{.left = std::move(p), .right = std::move(q)}}; });
    }));
}

auto polynomial_equivalence(const PolyMatrix& a, const PolyMatrix& b)
    -> Result<std::optional<PolyEquivalencePair>> {
    using Out = std::optional<PolyEquivalencePair>;
    if (!valid(a) || !valid(b)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a.rows != b.rows || a.cols != b.cols) {
        return Out{};
    }
    SmithState x(a);
    SmithState y(b);
    x.reduce();
    y.reduce();
    if (!(x.form == y.form)) {
        return Out{};
    }
    // L_a A R_a = L_b B R_b, so (L_b^-1 L_a) A (R_a R_b^-1) = B.
    SmithState inverse(y.right);  // the Smith form of a unimodular matrix is I
    inverse.reduce();
    return inverse.right.times(inverse.left).and_then([&](const auto& right_inverse) -> Result<Out> {
        return zip_results(y.inverse.times(x.left), x.right.times(right_inverse)).and_then(unpacked([&](auto p, auto q) -> Result<Out> { return Out{PolyEquivalencePair{.left = std::move(p), .right = std::move(q)}}; }));
    });
}

// --- Pencils -----------------------------------------------------------------------

auto kronecker_form(const BigMatrix& a, const BigMatrix& b) -> Result<KroneckerForm> {
    using Out = KroneckerForm;
    if (!valid(a) || !valid(b) || a.rows() != b.rows() || a.cols() != b.cols()) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t m = a.rows();
    const std::size_t n = a.cols();
    Out out;

    // Finite elementary divisors: those of A - x B.
    SmithState finite(pencil(a, b));
    finite.reduce();
    const auto invariants = invariant_polys(finite.form);
    const std::size_t normal_rank = invariants.size();
    std::vector<PrimeFactor> divisors;
    return try_for_each(invariants, [&](const Poly& d) -> Result<void> {
        return prime_factors(d).transform([&](const auto& factors) { divisors.insert(divisors.end(), factors.begin(), factors.end()); });
    }).and_then([&]() -> Result<Out> {
        std::ranges::stable_sort(divisors, before);
        for (const PrimeFactor& f : divisors) {
            out.finite_divisors.push_back(power_of(f.prime, f.exponent));
        }
        // Infinite elementary divisors: the powers of x in those of B - x A.
        SmithState reversed(pencil(b, a));
        reversed.reduce();
        for (const Poly& d : invariant_polys(reversed.form)) {
            std::size_t k = 0;
            while (d.coefficient(k).is_zero()) {
                ++k;
            }
            if (k > 0) {
                out.infinite_degrees.push_back(k);
            }
        }
        std::ranges::sort(out.infinite_degrees);
        out.right_indices = minimal_indices(a, b, n - normal_rank);
        out.left_indices = minimal_indices(transposed(a), transposed(b), m - normal_rank);

        // The canonical pencil.
        Rows ka = zero_rows(m, n);
        Rows kb = zero_rows(m, n);
        std::size_t row = 0;
        std::size_t col = 0;
        const Q one = Q::from_int(1);
        for (const std::size_t e : out.right_indices) {
            for (std::size_t i = 0; i < e; ++i) {
                kb.at(row + i).at(col + i) = one;
                ka.at(row + i).at(col + i + 1) = one;
            }
            row += e;
            col += e + 1;
        }
        for (const std::size_t h : out.left_indices) {
            for (std::size_t i = 0; i < h; ++i) {
                kb.at(row + i).at(col + i) = one;
                ka.at(row + i + 1).at(col + i) = one;
            }
            row += h + 1;
            col += h;
        }
        for (const std::size_t k : out.infinite_degrees) {
            for (std::size_t i = 0; i < k; ++i) {
                ka.at(row + i).at(col + i) = one;
                if (i + 1 < k) {
                    kb.at(row + i).at(col + i + 1) = one;
                }
            }
            row += k;
            col += k;
        }
        for (const Poly& p : out.finite_divisors) {
            const auto d = static_cast<std::size_t>(p.degree());
            put_companion(ka, row, col, p);
            for (std::size_t i = 0; i < d; ++i) {
                kb.at(row + i).at(col + i) = one;
            }
            row += d;
            col += d;
        }
        if (row != m || col != n) {
            return make_error<Out>(MathError::undefined_value);
        }
        const BigMatrix target_a = from_rows(std::move(ka));
        const BigMatrix target_b = from_rows(std::move(kb));
        return match_pencils(a, b, target_a, target_b).and_then([&](auto pair) -> Result<Out> {
            out.a = target_a;
            out.b = target_b;
            out.left = std::move(pair.left);
            out.right = std::move(pair.right);
            return std::move(out);
        });
    });
}

auto weierstrass_form(const BigMatrix& a, const BigMatrix& b) -> Result<KroneckerForm> {
    if (!a.is_square()) {
        return make_error<KroneckerForm>(MathError::domain_error);
    }
    auto form = kronecker_form(a, b);
    if (form && (!form->right_indices.empty() || !form->left_indices.empty())) {
        return make_error<KroneckerForm>(MathError::domain_error);
    }
    return form;
}

// --- Congruence ----------------------------------------------------------------------

auto congruence_diagonalization(const BigMatrix& a) -> Result<CongruenceDiagonal> {
    if (!valid(a) || !a.is_square() || !symmetric_sign(a, 1)) {
        return make_error<CongruenceDiagonal>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    Rows m = to_rows(a);
    Rows p = to_rows(BigMatrix::identity(n));
    for (std::size_t k = 0; k < n; ++k) {
        if (m.at(k).at(k).is_zero()) {
            std::size_t i = k + 1;
            while (i < n && m.at(i).at(i).is_zero()) {
                ++i;
            }
            if (i < n) {
                congruent_swap(m, p, k, i);
            } else {
                // All remaining diagonal entries vanish: e_k + e_j has value 2 m_kj.
                std::size_t j = k + 1;
                while (j < n && m.at(k).at(j).is_zero()) {
                    ++j;
                }
                if (j == n) {
                    continue;
                }
                congruent_add(m, p, k, j, Q::from_int(1));
            }
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            if (!m.at(i).at(k).is_zero()) {
                congruent_add(m, p, i, k,
                              m.at(i).at(k).multiply(reciprocal(m.at(k).at(k))).negate());
            }
        }
    }
    // A row that was skipped is zero; a later pass cannot have refilled it.
    CongruenceDiagonal out;
    for (std::size_t k = 0; k < n; ++k) {
        const int sign = m.at(k).at(k).sign();
        out.positive += sign > 0 ? 1U : 0U;
        out.negative += sign < 0 ? 1U : 0U;
        out.zero += sign == 0 ? 1U : 0U;
    }
    out.diagonal = from_rows(std::move(m));
    out.transform = from_rows(std::move(p));
    return out;
}

auto skew_normal_form(const BigMatrix& a) -> Result<SkewForm> {
    if (!valid(a) || !a.is_square() || !symmetric_sign(a, -1)) {
        return make_error<SkewForm>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    Rows m = to_rows(a);
    Rows p = to_rows(BigMatrix::identity(n));
    std::size_t k = 0;
    while (k + 1 < n) {
        std::optional<std::pair<std::size_t, std::size_t>> found;
        for (std::size_t i = k; i < n && !found; ++i) {
            for (std::size_t j = i + 1; j < n && !found; ++j) {
                if (!m.at(i).at(j).is_zero()) {
                    found = {i, j};
                }
            }
        }
        if (!found) {
            break;
        }
        if (found->first != k) {
            congruent_swap(m, p, k, found->first);
        }
        if (found->second != k + 1) {
            congruent_swap(m, p, k + 1, found->second);
        }
        // Scale the second vector so that the pairing is 1.
        const Q unit = reciprocal(m.at(k).at(k + 1));
        for (auto& row : p) {
            row.at(k + 1) = row.at(k + 1).multiply(unit);
        }
        for (auto& row : m) {
            row.at(k + 1) = row.at(k + 1).multiply(unit);
        }
        for (Q& v : m.at(k + 1)) {
            v = v.multiply(unit);
        }
        for (std::size_t i = k + 2; i < n; ++i) {
            const Q with_first = m.at(k).at(i);
            const Q with_second = m.at(k + 1).at(i);
            congruent_add(m, p, i, k + 1, with_first.negate());
            congruent_add(m, p, i, k, with_second);
        }
        k += 2;
    }
    return SkewForm{.form = from_rows(std::move(m)), .transform = from_rows(std::move(p)),
                    .rank = k};
}

auto pfaffian(const BigMatrix& a) -> Result<BigRational> {
    return skew_normal_form(a).and_then([&](const auto& form) -> Result<BigRational> {
        if (form.rank < a.rows()) {
            return Q{};
        }
        // pf(P^T A P) = det(P) pf(A), and the normal form has Pfaffian 1.
        return form.transform.determinant().and_then([](const Q& d) { return d.reciprocal(); });
    });
}

auto congruence_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<BigMatrix>> {
    using Out = std::optional<BigMatrix>;
    if (!valid(a) || !valid(b) || !a.is_square() || !b.is_square()) {
        return make_error<Out>(MathError::domain_error);
    }
    const bool symmetric = symmetric_sign(a, 1) && symmetric_sign(b, 1);
    const bool skew = symmetric_sign(a, -1) && symmetric_sign(b, -1);
    if (!symmetric && !skew) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a.rows() != b.rows()) {
        return Out{};
    }
    const std::size_t n = a.rows();
    const auto compose = [&](const BigMatrix& pa, const BigMatrix& pb) -> Result<Out> {
        // S = P_a P_b^-1.
        return pb.solve(BigMatrix::identity(n)).and_then([&](const auto& inverse) -> Result<Out> { return pa.multiply(inverse).transform([](BigMatrix s) { return Out{std::move(s)}; }); });
    };
    if (skew) {
        return zip_results(skew_normal_form(a), skew_normal_form(b)).and_then(unpacked([&](const auto& x, const auto& y) -> Result<Out> { return x.rank == y.rank ? compose(x.transform, y.transform) : Result<Out>{Out{}}; }));
    }
    return zip_results(congruence_diagonalization(a), congruence_diagonalization(b)).and_then(unpacked([&](const auto& x, const auto& y) -> Result<Out> {
        if (x.positive != y.positive || x.negative != y.negative) {
            return Out{};
        }
        Q ratio = Q::from_int(1);
        for (std::size_t i = 0; i < n; ++i) {
            if (!x.diagonal.at(i, i).is_zero()) {
                ratio = ratio.multiply(x.diagonal.at(i, i));
            }
            if (!y.diagonal.at(i, i).is_zero()) {
                ratio = ratio.multiply(reciprocal(y.diagonal.at(i, i)));
            }
        }
        if (!rational_root(ratio)) {
            return Out{};
        }
        // Match each entry of B's diagonal with one of A's in the same square class. Square classes
        // are an equivalence relation, so a greedy matching finds one if any exists.
        Rows match = zero_rows(n, n);  // y diag = match^T (x diag) match
        std::vector<bool> used(n, false);
        for (std::size_t j = 0; j < n; ++j) {
            bool placed = false;
            for (std::size_t i = 0; i < n && !placed; ++i) {
                const Q& u = x.diagonal.at(i, i);
                const Q& v = y.diagonal.at(j, j);
                if (used.at(i) || u.is_zero() != v.is_zero()) {
                    continue;
                }
                const auto root = u.is_zero() ? std::optional<Q>{Q::from_int(1)}
                                              : rational_root(v.multiply(reciprocal(u)));
                if (root) {
                    match.at(i).at(j) = *root;
                    used.at(i) = true;
                    placed = true;
                }
            }
            if (!placed) {
                return make_error<Out>(MathError::not_implemented);
            }
        }
        return x.transform.multiply(from_rows(std::move(match))).and_then([&](const auto& pa) -> Result<Out> { return compose(pa, y.transform); });
    }));
}

// --- Nonnegative matrices --------------------------------------------------------------

auto nonnegative_frobenius_form(const BigMatrix& a) -> Result<NonnegativeForm> {
    if (!valid(a) || !a.is_square()) {
        return make_error<NonnegativeForm>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    std::vector<std::vector<std::size_t>> edges(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (a.at(i, j).sign() < 0) {
                return make_error<NonnegativeForm>(MathError::domain_error);
            }
            if (!a.at(i, j).is_zero()) {
                edges.at(i).push_back(j);
            }
        }
    }
    // reach[i][j]: a path of length >= 0 from i to j.
    std::vector<std::vector<bool>> reach(n, std::vector<bool>(n, false));
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<std::size_t> stack{i};
        reach.at(i).at(i) = true;
        while (!stack.empty()) {
            const std::size_t v = stack.back();
            stack.pop_back();
            for (const std::size_t w : edges.at(v)) {
                if (!reach.at(i).at(w)) {
                    reach.at(i).at(w) = true;
                    stack.push_back(w);
                }
            }
        }
    }
    NonnegativeForm out;
    std::vector<bool> placed(n, false);
    while (out.order.size() < n) {
        // A class that no other unplaced class reaches comes next, so edges only point onward.
        std::size_t source = n;
        for (std::size_t i = 0; i < n && source == n; ++i) {
            if (placed.at(i)) {
                continue;
            }
            bool top = true;
            for (std::size_t j = 0; j < n; ++j) {
                top = top && (placed.at(j) || !reach.at(j).at(i) || reach.at(i).at(j));
            }
            if (top) {
                source = i;
            }
        }
        std::vector<std::size_t> members;
        for (std::size_t j = 0; j < n; ++j) {
            if (reach.at(source).at(j) && reach.at(j).at(source)) {
                members.push_back(j);
                placed.at(j) = true;
                out.order.push_back(j);
            }
        }
        // The period: the gcd of level(u) + 1 - level(v) over the class's edges.
        std::vector<std::optional<std::int64_t>> level(n);
        level.at(source) = 0;
        std::deque<std::size_t> queue{source};
        std::int64_t period = 0;
        while (!queue.empty()) {
            const std::size_t u = queue.front();
            queue.pop_front();
            for (const std::size_t v : edges.at(u)) {
                if (!std::ranges::binary_search(members, v)) {
                    continue;
                }
                if (!level.at(v)) {
                    level.at(v) = *level.at(u) + 1;
                    queue.push_back(v);
                } else {
                    period = std::gcd(period, *level.at(u) + 1 - *level.at(v));
                }
            }
        }
        out.block_sizes.push_back(members.size());
        out.periods.push_back(static_cast<std::size_t>(period));
    }
    Rows form = zero_rows(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            form.at(i).at(j) = a.at(out.order.at(i), out.order.at(j));
        }
    }
    out.form = from_rows(std::move(form));
    out.irreducible = out.block_sizes.size() == 1 && out.periods.front() > 0;
    out.primitive = out.irreducible && out.periods.front() == 1;
    return out;
}

}  // namespace nimblecas
