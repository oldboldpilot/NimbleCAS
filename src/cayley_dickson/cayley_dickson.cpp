// Cayley-Dickson algebras: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cayley_dickson;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.dense_solvers;
import nimblecas.expand;
import nimblecas.quaternion;
import nimblecas.statbase;
import nimblecas.symbolic;

namespace nimblecas {
namespace {

using Exact = CayleyDickson<BigRational>;
using Numeric = CayleyDickson<double>;
using Algebra = CayleyDicksonAlgebra;

auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// --- The table ------------------------------------------------------------------------------

// Whether e_i e_j has a minus sign when every gamma is +1. From the highest unit down, the doubling
// formula takes the lower parts of i and j to conj(j) i, to j i or to i conj(j), and a conjugate changes
// the sign of every unit but e_0.
constexpr auto negative_product(std::size_t i, std::size_t j) -> bool {
    bool negative = false;
    for (std::size_t bit = std::bit_floor(i | j); bit != 0; bit >>= 1) {
        const bool first = (i & bit) != 0;
        const bool second = (j & bit) != 0;
        i &= ~bit;
        j &= ~bit;
        negative ^= first && j != 0;
        if (second) {
            std::swap(i, j);
        }
    }
    return negative;
}

constexpr std::size_t kLeaf = 16;
constexpr auto kLeafSigns = [] {
    std::array<std::array<bool, kLeaf>, kLeaf> signs{};
    for (std::size_t i = 0; i < kLeaf; ++i) {
        for (std::size_t j = 0; j < kLeaf; ++j) {
            signs[i][j] = negative_product(i, j);
        }
    }
    return signs;
}();

// The products of factor(k) over the bits k of each index below 2^n.
template <class T, class Times>
auto subset_products(const std::vector<T>& factors, T one, const Times& times_of) -> std::vector<T> {
    std::vector<T> out{std::move(one)};
    out.reserve(std::size_t{1} << factors.size());
    for (const T& f : factors) {
        const std::size_t half = out.size();
        for (std::size_t i = 0; i < half; ++i) {
            out.push_back(times_of(out[i], f));
        }
    }
    return out;
}

// --- Numbers of the products ------------------------------------------------------------------

struct GaussInt {
    BigInt re;
    BigInt im;
};
using Cx = std::complex<double>;

auto plus(double a, double b) -> double { return a + b; }
auto plus(const Cx& a, const Cx& b) -> Cx { return a + b; }
auto plus(const BigInt& a, const BigInt& b) -> BigInt { return a.add(b); }
auto plus(const GaussInt& a, const GaussInt& b) -> GaussInt { return {a.re.add(b.re), a.im.add(b.im)}; }
auto minus(double a, double b) -> double { return a - b; }
auto minus(const Cx& a, const Cx& b) -> Cx { return a - b; }
auto minus(const BigInt& a, const BigInt& b) -> BigInt { return a.subtract(b); }
auto minus(const GaussInt& a, const GaussInt& b) -> GaussInt { return {a.re.subtract(b.re), a.im.subtract(b.im)}; }
auto times(double a, double b) -> double { return a * b; }
// Not a * b, which repairs infinities by a library call; an infinite result is found at the end.
auto times(const Cx& a, const Cx& b) -> Cx {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}
auto times(const BigInt& a, const BigInt& b) -> BigInt { return a.multiply(b); }
auto times(const GaussInt& a, const GaussInt& b) -> GaussInt {
    const BigInt re = a.re.multiply(b.re);
    const BigInt im = a.im.multiply(b.im);
    return {re.subtract(im), a.re.add(a.im).multiply(b.re.add(b.im)).subtract(re).subtract(im)};
}
auto halved(double a) -> double { return a * 0.5; }
auto halved(const Cx& a) -> Cx { return a * 0.5; }
// For even numbers only.
auto halved(const BigInt& a) -> BigInt { return a.divide(BigInt::from_i64(2)).value_or(BigInt{}); }
auto halved(const GaussInt& a) -> GaussInt { return {halved(a.re), halved(a.im)}; }
auto times_i(const Cx& a) -> Cx { return {-a.imag(), a.real()}; }
auto times_i(const GaussInt& a) -> GaussInt { return {a.im.negate(), a.re}; }

template <class T>
struct Complexified;
template <>
struct Complexified<double> {
    using type = Cx;
    static auto join(double re, double im) -> Cx { return {re, im}; }
    static auto re(const Cx& z) -> double { return z.real(); }
    static auto im(const Cx& z) -> double { return z.imag(); }
};
template <>
struct Complexified<BigInt> {
    using type = GaussInt;
    static auto join(const BigInt& re, const BigInt& im) -> GaussInt { return {re, im}; }
    static auto re(const GaussInt& z) -> BigInt { return z.re; }
    static auto im(const GaussInt& z) -> BigInt { return z.im; }
};
template <class T>
constexpr bool kReal = std::same_as<T, double> || std::same_as<T, BigInt>;

// The gammas as T, with the square of each unit and the products of gammas in a small table.
template <class T>
struct Scale {
    std::vector<T> gammas;
    std::vector<int> units;    // 1 or -1 for such a gamma, else 0
    std::vector<T> squares;    // e_k^2, e_0^2 = 1
    std::vector<T> leaf;       // the product of the gammas of a set of units, for the leaves
    std::vector<int> leaf_units;
};

template <class T>
auto make_scale(std::vector<T> gammas, std::vector<int> units, T one) -> Scale<T> {
    const auto product = [](const T& a, const T& b) { return times(a, b); };
    Scale<T> s;
    const std::vector<T> low(gammas.begin(), gammas.begin() + std::min<std::ptrdiff_t>(std::ssize(gammas), std::countr_zero(kLeaf)));
    const std::vector<int> low_units(units.begin(), units.begin() + std::ssize(low));
    s.leaf = subset_products<T>(low, one, product);
    s.leaf_units = subset_products<int>(low_units, 1, [](int a, int b) { return a * b; });
    // e_i^2 = -(-1)^(number of units) times the product of the gammas, for i > 0.
    s.squares = subset_products<T>(gammas, one, product);
    for (std::size_t i = 1; i < s.squares.size(); ++i) {
        if (std::popcount(i) % 2 == 0) {
            s.squares[i] = minus(T{}, s.squares[i]);
        }
    }
    s.gammas = std::move(gammas);
    s.units = std::move(units);
    return s;
}

template <class T>
auto complexified(const Scale<T>& s) -> Scale<typename Complexified<T>::type> {
    using C = Complexified<T>;
    const auto lift = [](const std::vector<T>& v) {
        std::vector<typename C::type> out;
        out.reserve(v.size());
        std::ranges::transform(v, std::back_inserter(out), [](const T& a) { return C::join(a, T{}); });
        return out;
    };
    return {lift(s.gammas), s.units, lift(s.squares), lift(s.leaf), s.leaf_units};
}

// The part of x y without e_0, for x and y without e_0, by the table.
template <class T>
auto cross_by_table(std::span<const T> x, std::span<const T> y, const Scale<T>& s) -> std::vector<T> {
    std::vector<T> out(x.size());
    for (std::size_t i = 1; i < x.size(); ++i) {
        for (std::size_t j = i + 1; j < x.size(); ++j) {
            // e_j e_i = -e_i e_j.
            T value = minus(times(x[i], y[j]), times(x[j], y[i]));
            const std::size_t common = i & j;
            const int unit = s.leaf_units[common];
            if (unit == 0) {
                value = times(value, s.leaf[common]);
            }
            T& to = out[i ^ j];
            to = kLeafSigns[i][j] == (unit < 0) ? plus(to, value) : minus(to, value);
        }
    }
    return out;
}

template <class T>
auto combined(std::span<const T> a, std::span<const T> b, const auto& of) -> std::vector<T> {
    std::vector<T> out;
    out.reserve(a.size());
    std::ranges::transform(a, b, std::back_inserter(out), of);
    return out;
}

// The same for any dimension. Write C(X, Y) for the result and take X = (A, b0 + B), Y = (C, d0 + D) with
// A, B, C, D without e_0. Since Y X = -X Y but for the part of e_0, the doubling formula becomes
//   first  = C(A, C) + g C(B, D) + g (d0 B - b0 D)
//   second = -(C(A, D) + C(B, C)) + d0 A - b0 C + e_0 part of (D A - B C),
// so the four products are those of (A + B t)(C + D t) with t^2 = g: two products C where g = 1 (t = 1 and
// -1) or where g = -1 and there is an i, one complex one for real numbers and g = -1, and three by Karatsuba
// for another g.
template <class T>
auto cross(std::span<const T> x, std::span<const T> y, const Scale<T>& s) -> std::vector<T> {
    const std::size_t n = x.size();
    if (n <= kLeaf) {
        return cross_by_table(x, y, s);
    }
    const std::size_t h = n / 2;
    const std::size_t step = static_cast<std::size_t>(std::countr_zero(h));
    const T gamma = s.gammas[step];
    const int unit = s.units[step];
    const auto a = x.first(h);
    const auto c = y.first(h);
    std::vector<T> b(x.begin() + static_cast<std::ptrdiff_t>(h), x.end());
    std::vector<T> d(y.begin() + static_cast<std::ptrdiff_t>(h), y.end());
    const T b0 = std::exchange(b.front(), T{});
    const T d0 = std::exchange(d.front(), T{});
    const std::span<const T> bs{b};
    const std::span<const T> ds{d};
    const auto add = [](const T& p, const T& q) { return plus(p, q); };
    const auto sub = [](const T& p, const T& q) { return minus(p, q); };

    std::vector<T> even;  // C(A, C) + g C(B, D)
    std::vector<T> odd;   // C(A, D) + C(B, C)
    if (unit == 1) {
        const auto p = cross<T>(combined(a, bs, add), combined(c, ds, add), s);
        const auto q = cross<T>(combined(a, bs, sub), combined(c, ds, sub), s);
        even = combined(std::span{p}, std::span{q}, [](const T& u, const T& v) { return halved(plus(u, v)); });
        odd = combined(std::span{p}, std::span{q}, [](const T& u, const T& v) { return halved(minus(u, v)); });
    } else if (unit == -1) {
        if constexpr (kReal<T>) {
            using C = Complexified<T>;
            using Z = typename C::type;
            std::vector<Z> u;
            std::vector<Z> v;
            std::ranges::transform(a, bs, std::back_inserter(u), C::join);
            std::ranges::transform(c, ds, std::back_inserter(v), C::join);
            const auto p = cross<Z>(u, v, complexified(s));
            std::ranges::transform(p, std::back_inserter(even), C::re);
            std::ranges::transform(p, std::back_inserter(odd), C::im);
        } else {
            const auto up = [](const T& p, const T& q) { return plus(p, times_i(q)); };
            const auto down = [](const T& p, const T& q) { return minus(p, times_i(q)); };
            const auto p = cross<T>(combined(a, bs, up), combined(c, ds, up), s);
            const auto q = cross<T>(combined(a, bs, down), combined(c, ds, down), s);
            even = combined(std::span{p}, std::span{q}, [](const T& u, const T& v) { return halved(plus(u, v)); });
            odd = combined(std::span{p}, std::span{q}, [](const T& u, const T& v) { return halved(times_i(minus(v, u))); });
        }
    } else {
        const auto low = cross<T>(a, c, s);
        const auto high = cross<T>(bs, ds, s);
        const auto both = cross<T>(combined(a, bs, add), combined(c, ds, add), s);
        for (std::size_t k = 0; k < h; ++k) {
            even.push_back(plus(low[k], times(gamma, high[k])));
            odd.push_back(minus(minus(both[k], low[k]), high[k]));
        }
    }

    std::vector<T> out;
    out.reserve(n);
    for (std::size_t k = 0; k < h; ++k) {
        out.push_back(plus(even[k], times(gamma, minus(times(d0, b[k]), times(b0, d[k])))));
    }
    T front{};
    for (std::size_t k = 1; k < h; ++k) {
        front = plus(front, times(s.squares[k], minus(times(d[k], a[k]), times(b[k], c[k]))));
    }
    out.push_back(front);
    for (std::size_t k = 1; k < h; ++k) {
        out.push_back(minus(minus(times(d0, a[k]), times(b0, c[k])), odd[k]));
    }
    return out;
}

template <class T>
auto product(std::vector<T> x, std::vector<T> y, const Scale<T>& s) -> std::vector<T> {
    const T x0 = std::exchange(x.front(), T{});
    const T y0 = std::exchange(y.front(), T{});
    T real = times(x0, y0);
    for (std::size_t k = 1; k < x.size(); ++k) {
        real = plus(real, times(s.squares[k], times(x[k], y[k])));
    }
    std::vector<T> out = cross<T>(x, y, s);
    out.front() = real;
    for (std::size_t k = 1; k < x.size(); ++k) {
        out[k] = plus(out[k], plus(times(x0, y[k]), times(x[k], y0)));
    }
    return out;
}

auto unit_of(const BigRational& gamma) -> int { return gamma == whole(1) ? 1 : (gamma == whole(-1) ? -1 : 0); }

auto units_of(const Algebra& algebra) -> std::vector<int> {
    std::vector<int> out;
    std::ranges::transform(algebra.gammas(), std::back_inserter(out), unit_of);
    return out;
}

// The gammas as doubles; overflow for one that has no normal double.
auto real_gammas(const Algebra& algebra) -> Result<std::vector<double>> {
    return try_transform(algebra.gammas(), [](const BigRational& g) -> Result<double> {
        const double v = g.to_double();
        return std::isnormal(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
    });
}

auto real_scale(const Algebra& algebra) -> Result<Scale<double>> {
    return real_gammas(algebra).transform(
        [&](std::vector<double> g) { return make_scale<double>(std::move(g), units_of(algebra), 1.0); });
}

auto least_common_multiple(const BigInt& a, const BigInt& b) -> BigInt {
    return a.divide(BigInt::gcd(a, b)).value_or(a).multiply(b);
}

auto integer_scaled(const BigRational& a, const BigInt& factor) -> BigInt {  // a * factor, which is whole
    return factor.divide(a.denominator()).value_or(BigInt{}).multiply(a.numerator());
}

// x y in whole numbers. With gamma = p / q, the units times q have the whole square p q, so that
// x_i e_i = (x_i / Q_i) (Q_i e_i), Q_i the product of the q of its units; then the denominators are cleared.
auto exact_product(const Algebra& algebra, const std::vector<BigRational>& x, const std::vector<BigRational>& y)
    -> std::vector<BigRational> {
    std::vector<BigInt> gammas;
    std::vector<BigInt> denominators;
    std::vector<int> units;
    for (const BigRational& g : algebra.gammas()) {
        gammas.push_back(g.numerator().multiply(g.denominator()));
        denominators.push_back(g.denominator());
        units.push_back(unit_of(g));
    }
    const BigInt one = BigInt::from_i64(1);
    const auto widths =
        subset_products<BigInt>(denominators, one, [](const BigInt& a, const BigInt& b) { return a.multiply(b); });
    const auto whole_numbers = [&](const std::vector<BigRational>& v) {
        std::vector<BigRational> reduced;
        std::ranges::transform(v, widths, std::back_inserter(reduced), [](const BigRational& a, const BigInt& w) {
            return a.divide(BigRational::from_bigint(w)).value_or(BigRational{});
        });
        const BigInt common = std::ranges::fold_left(reduced, BigInt::from_i64(1), [](const BigInt& m, const BigRational& a) {
            return least_common_multiple(m, a.denominator());
        });
        std::vector<BigInt> out;
        std::ranges::transform(reduced, std::back_inserter(out), [&](const BigRational& a) { return integer_scaled(a, common); });
        return std::pair{std::move(out), common};
    };
    auto [xs, dx] = whole_numbers(x);
    auto [ys, dy] = whole_numbers(y);
    const auto z = product<BigInt>(std::move(xs), std::move(ys), make_scale<BigInt>(std::move(gammas), std::move(units), one));
    const BigInt denominator = dx.multiply(dy);
    std::vector<BigRational> out;
    out.reserve(z.size());
    std::ranges::transform(z, widths, std::back_inserter(out), [&](const BigInt& a, const BigInt& w) {
        return BigRational::make(a.multiply(w), denominator).value_or(BigRational{});  // the denominator is above 0
    });
    return out;
}

// --- Coefficients of the three kinds ---------------------------------------------------------

auto sum_of(double a, double b) -> double { return a + b; }
auto sum_of(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto sum_of(const Expr& a, const Expr& b) -> Expr { return a.add(b); }
auto product_of(double a, double b) -> double { return a * b; }
auto product_of(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
auto product_of(const Expr& a, const Expr& b) -> Expr { return a.mul(b); }
auto opposite(double a) -> double { return -a; }
auto opposite(const BigRational& a) -> BigRational { return a.negate(); }
auto opposite(const Expr& a) -> Expr { return Expr::integer(-1).mul(a); }
auto vanishes(double a) -> bool { return a == 0.0; }
auto vanishes(const BigRational& a) -> bool { return a.is_zero(); }
auto vanishes(const Expr& a) -> bool { return a.is_equivalent_to(Expr::integer(0)); }

template <class S>
auto number(const BigRational& a) -> Result<S> {
    if constexpr (std::same_as<S, double>) {
        const double v = a.to_double();
        return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
    } else if constexpr (std::same_as<S, BigRational>) {
        return a;
    } else {
        const auto n = a.numerator().to_i64();
        const auto d = a.denominator().to_i64();
        return n && d ? Expr::rational(*n, *d) : make_error<Expr>(MathError::overflow);
    }
}

auto tidy(double a) -> Result<double> {
    return std::isfinite(a) ? Result<double>{a} : make_error<double>(MathError::overflow);
}
auto tidy(BigRational a) -> Result<BigRational> { return a; }
auto tidy(const Expr& a) -> Result<Expr> { return expand(a); }

template <class S>
auto one_over(const S& a) -> Result<S> {
    if (vanishes(a)) {
        return make_error<S>(MathError::division_by_zero);
    }
    if constexpr (std::same_as<S, double>) {
        return tidy(1.0 / a);
    } else if constexpr (std::same_as<S, BigRational>) {
        return a.reciprocal();
    } else {
        return Expr::power(a, Expr::integer(-1));
    }
}

// The norms of the basis, basis_norm(i), as S.
template <class S>
auto basis_norms(const Algebra& algebra) -> Result<std::vector<S>> {
    std::vector<BigRational> negated;
    std::ranges::transform(algebra.gammas(), std::back_inserter(negated), [](const BigRational& g) { return g.negate(); });
    return try_transform(subset_products<BigRational>(
                             negated, whole(1), [](const BigRational& a, const BigRational& b) { return a.multiply(b); }),
                         number<S>);
}

// Appends " + c e3" or " - c e3" to a sum being written.
auto append_term(std::string& out, std::string text, std::size_t index) -> void {
    const bool minus_sign = text.starts_with('-');
    if (minus_sign) {
        text.erase(0, 1);
    }
    if (index != 0) {
        text = (text == "1" ? "" : text + " ") + std::format("e{}", index);
    }
    out += out.empty() ? (minus_sign ? "-" : "") : (minus_sign ? " - " : " + ");
    out += text;
}

auto coefficient_text(double a) -> std::string { return std::format("{}", a); }
auto coefficient_text(const BigRational& a) -> std::string { return a.to_string(); }
auto coefficient_text(const Expr& a) -> std::string {
    const bool plain = std::holds_alternative<ConstantNode>(a.node().value) || std::holds_alternative<SymbolNode>(a.node().value);
    return plain ? a.to_string() : "(" + a.to_string() + ")";
}

// x for the matrix m with m x = b: rows of coefficients.
auto solved(std::vector<std::vector<BigRational>> m, const std::vector<BigRational>& b) -> Result<std::vector<BigRational>> {
    std::vector<std::vector<BigRational>> right;
    std::ranges::transform(b, std::back_inserter(right), [](const BigRational& v) { return std::vector{v}; });
    return zip_results(BigMatrix::from_rows(std::move(m)), BigMatrix::from_rows(std::move(right)))
        .and_then([](const auto& system) { return std::get<0>(system).solve(std::get<1>(system)); })
        .transform([&](const BigMatrix& x) {
            std::vector<BigRational> out;
            for (std::size_t i = 0; i < b.size(); ++i) {
                out.push_back(x.at(i, 0));
            }
            return out;
        });
}
auto solved(const std::vector<std::vector<double>>& m, const std::vector<double>& b) -> Result<std::vector<double>> {
    return RealMatrix::from_rows(m)
        .and_then(RealLu::factorize)
        .and_then([&](const RealLu& lu) { return lu.solve(b); })
        .transform([](DenseSolution s) { return std::move(s.x); })
        .transform_error([](MathError e) { return e == MathError::domain_error ? MathError::division_by_zero : e; });
}
auto solved(const std::vector<std::vector<Expr>>&, const std::vector<Expr>&) -> Result<std::vector<Expr>> {
    return make_error<std::vector<Expr>>(MathError::not_implemented);
}

template <class S>
constexpr std::size_t kSolveLimit = std::same_as<S, double> ? Algebra::kMaxTableDimension : Exact::kMaxExactSolve;

// --- The plane of an element, in doubles -------------------------------------------------------

// X = r U with U^2 = -1, 1 or 0; for U^2 = 0 r is the largest coefficient. U is empty for X = 0.
struct PlaneForm {
    ElementPlane kind = ElementPlane::elliptic;
    double x0 = 0.0;
    double r = 0.0;
    std::vector<double> unit;
    bool doubtful = false;        // X^2 is 0 but for rounding
    std::size_t directions = 0;   // coefficients of X that are not 0
};

auto plane_form(const Algebra& algebra, const std::vector<double>& c) -> Result<PlaneForm> {
    return basis_norms<double>(algebra).and_then([&](const std::vector<double>& norms) -> Result<PlaneForm> {
        PlaneForm f{.x0 = c.front()};
        double largest = 0.0;
        for (const double v : c | std::views::drop(1)) {
            largest = std::max(largest, std::abs(v));
            f.directions += v != 0.0 ? 1 : 0;
        }
        if (largest == 0.0) {
            return f;
        }
        f.unit = c;
        f.unit.front() = 0.0;
        double square = 0.0;  // of -X^2 / largest^2
        double terms = 0.0;
        for (std::size_t i = 1; i < c.size(); ++i) {
            f.unit[i] /= largest;
            const double term = norms[i] * f.unit[i] * f.unit[i];
            square += term;
            terms += std::abs(term);
        }
        if (!std::isfinite(terms)) {
            return make_error<PlaneForm>(MathError::overflow);
        }
        f.doubtful = std::abs(square) <= 0x1p-40 * terms;
        f.kind = square > 0.0 ? ElementPlane::elliptic : (square < 0.0 ? ElementPlane::hyperbolic : ElementPlane::parabolic);
        const double length = square == 0.0 ? 1.0 : std::sqrt(std::abs(square));
        f.r = largest * length;
        for (double& v : f.unit) {
            v /= length;
        }
        return std::isfinite(f.r) ? Result<PlaneForm>{f} : make_error<PlaneForm>(MathError::overflow);
    });
}

// The first e_i with a negative square, divided by its length: an axis for negative numbers.
auto default_axis(const Algebra& algebra) -> Result<std::vector<double>> {
    return basis_norms<double>(algebra).transform([](const std::vector<double>& norms) {
        std::vector<double> out(norms.size());
        for (std::size_t i = 1; i < norms.size(); ++i) {
            if (norms[i] > 0.0) {
                out[i] = 1.0 / std::sqrt(norms[i]);
                break;
            }
        }
        return out;
    });
}

auto in_plane(double real, double along, const PlaneForm& f, std::size_t dimension) -> std::vector<double> {
    std::vector<double> out(dimension);
    std::ranges::transform(f.unit, out.begin(), [&](double u) { return along * u; });
    out.front() = real;
    return out;
}

constexpr double kPhaseLimit = 0x1p20;

// ln of the hypotenuse, with no loss near 1.
auto log_hypot(double a, double b) -> double {
    const double h = std::hypot(a, b);
    return h > 0.5 && h < 2.0 ? 0.5 * std::log1p((std::abs(a) - 1.0) * (std::abs(a) + 1.0) + b * b) : std::log(h);
}

// ln x = first + second U in the plane of x. A negative number gets the axis of default_axis.
struct PlaneLog {
    PlaneForm form;
    double real = 0.0;
    double angle = 0.0;
};
auto plane_log(const Algebra& algebra, const std::vector<double>& c) -> Result<PlaneLog> {
    return plane_form(algebra, c).and_then([&](PlaneForm f) -> Result<PlaneLog> {
        if (f.unit.empty() && f.x0 == 0.0) {
            return make_error<PlaneLog>(MathError::domain_error);
        }
        if (f.unit.empty()) {
            if (f.x0 > 0.0) {
                return PlaneLog{f, std::log(f.x0), 0.0};
            }
            return default_axis(algebra).and_then([&](std::vector<double> axis) -> Result<PlaneLog> {
                if (std::ranges::all_of(axis, [](double v) { return v == 0.0; })) {
                    return make_error<PlaneLog>(MathError::domain_error);
                }
                f.unit = std::move(axis);
                return PlaneLog{f, std::log(-f.x0), std::numbers::pi};
            });
        }
        if (f.x0 < 0.0 && f.doubtful) {
            return make_error<PlaneLog>(MathError::not_implemented);
        }
        if (f.kind == ElementPlane::elliptic) {
            return PlaneLog{f, log_hypot(f.x0, f.r), std::atan2(f.r, f.x0)};
        }
        if (f.x0 <= 0.0 || (f.kind == ElementPlane::hyperbolic && f.r >= f.x0)) {
            return make_error<PlaneLog>(MathError::domain_error);
        }
        if (f.kind == ElementPlane::parabolic) {
            return PlaneLog{f, std::log(f.x0), f.r / f.x0};
        }
        return PlaneLog{f, 0.5 * (std::log(f.x0 - f.r) + std::log(f.x0 + f.r)), std::atanh(f.r / f.x0)};
    });
}

// exp(real + r U).
auto plane_exp(double real, double r, const PlaneForm& f, std::size_t dimension) -> std::vector<double> {
    const double e = std::exp(real);
    if (f.unit.empty()) {
        return in_plane(e, 0.0, f, dimension);
    }
    switch (f.kind) {
        case ElementPlane::elliptic: return in_plane(e * std::cos(r), e * std::sin(r), f, dimension);
        case ElementPlane::parabolic: return in_plane(e, e * r, f, dimension);
        case ElementPlane::hyperbolic: break;
    }
    if (std::abs(r) < 1.0) {
        return in_plane(e * std::cosh(r), e * std::sinh(r), f, dimension);
    }
    // exp(real) may be 0 or infinite where the products are not.
    const double up = 0.5 * std::exp(real + r);
    const double down = 0.5 * std::exp(real - r);
    return in_plane(up + down, up - down, f, dimension);
}

}  // namespace

// --- CayleyDicksonAlgebra ------------------------------------------------------------------------

auto CayleyDicksonAlgebra::make(std::vector<BigRational> gammas) -> Result<CayleyDicksonAlgebra> {
    if (gammas.size() > kMaxSteps || std::ranges::any_of(gammas, &BigRational::is_zero)) {
        return make_error<CayleyDicksonAlgebra>(MathError::domain_error);
    }
    return CayleyDicksonAlgebra{std::move(gammas)};
}

auto CayleyDicksonAlgebra::standard(std::size_t steps) -> Result<CayleyDicksonAlgebra> {
    return steps > kMaxSteps ? make_error<CayleyDicksonAlgebra>(MathError::domain_error)
                             : make(std::vector<BigRational>(steps, whole(-1)));
}

auto CayleyDicksonAlgebra::split(std::size_t steps) -> Result<CayleyDicksonAlgebra> {
    if (steps == 0 || steps > kMaxSteps) {
        return make_error<CayleyDicksonAlgebra>(MathError::domain_error);
    }
    std::vector<BigRational> gammas(steps, whole(-1));
    gammas.back() = whole(1);
    return make(std::move(gammas));
}

auto CayleyDicksonAlgebra::is_standard() const -> bool {
    return std::ranges::all_of(gammas_, [](const BigRational& g) { return g == whole(-1); });
}

auto CayleyDicksonAlgebra::is_definite() const -> bool {
    return std::ranges::all_of(gammas_, [](const BigRational& g) { return g.sign() < 0; });
}

auto CayleyDicksonAlgebra::basis_product(std::size_t i, std::size_t j) const -> Result<BasisProduct> {
    if (i >= dimension() || j >= dimension()) {
        return make_error<BasisProduct>(MathError::domain_error);
    }
    BigRational factor = whole(negative_product(i, j) ? -1 : 1);
    for (const auto& [k, g] : gammas_ | std::views::enumerate) {
        if (((i & j) >> static_cast<std::size_t>(k) & 1) != 0) {
            factor = factor.multiply(g);
        }
    }
    return BasisProduct{std::move(factor), i ^ j};
}

auto CayleyDicksonAlgebra::basis_norm(std::size_t i) const -> Result<BigRational> {
    return basis_product(i, i).transform([&](const BasisProduct& square) { return i == 0 ? square.factor : square.factor.negate(); });
}

auto CayleyDicksonAlgebra::multiplication_table() const -> Result<std::vector<std::vector<BasisProduct>>> {
    if (dimension() > kMaxTableDimension) {
        return make_error<std::vector<std::vector<BasisProduct>>>(MathError::not_implemented);
    }
    const auto indices = std::views::iota(std::size_t{0}, dimension());
    return try_transform(indices, [&](std::size_t i) {
        return try_transform(indices, [&](std::size_t j) { return basis_product(i, j); });
    });
}

auto CayleyDicksonAlgebra::name() const -> std::string {
    static constexpr std::array<std::string_view, 9> kNames{
        "numbers",          "complex numbers",       "quaternions",              "octonions", "sedenions",
        "trigintaduonions", "sexagintaquatronions", "centumduodetrigintanions", "ducentiquinquagintasexions"};
    if (steps() < kNames.size()) {
        const std::string plain{kNames[steps()]};
        if (is_standard()) {
            return plain;
        }
        if (split(steps()).transform([&](const CayleyDicksonAlgebra& a) { return a == *this; }).value_or(false)) {
            return "split-" + plain;
        }
    }
    std::string list;
    for (const BigRational& g : gammas_) {
        list += (list.empty() ? "" : ", ") + g.to_string();
    }
    return "Cayley-Dickson algebra (" + list + ")";
}

// --- CayleyDickson -------------------------------------------------------------------------------

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::zero_scalar() -> S {
    if constexpr (std::same_as<S, Expr>) {
        return Expr::integer(0);
    } else {
        return S{};
    }
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::finished(const Algebra& algebra, std::vector<S> c) -> Result<CayleyDickson> {
    return try_transform(std::move(c), [](const S& a) { return tidy(a); }).transform([&](std::vector<S> v) {
        return CayleyDickson{algebra, std::move(v)};
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::make(Algebra algebra, std::vector<S> coefficients) -> Result<CayleyDickson> {
    if (coefficients.size() != algebra.dimension()) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, double>) {
        if (!std::ranges::all_of(coefficients, [](double v) { return std::isfinite(v); })) {
            return make_error<CayleyDickson>(MathError::domain_error);
        }
    }
    return finished(algebra, std::move(coefficients));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::basis(Algebra algebra, std::size_t i) -> Result<CayleyDickson> {
    if (i >= algebra.dimension()) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    return number<S>(whole(1)).and_then([&](S one) {
        std::vector<S> c(algebra.dimension(), zero_scalar());
        c[i] = std::move(one);
        return make(std::move(algebra), std::move(c));
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::scalar(Algebra algebra, S value) -> Result<CayleyDickson> {
    std::vector<S> c(algebra.dimension(), zero_scalar());
    c.front() = std::move(value);
    return make(std::move(algebra), std::move(c));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::join(const CayleyDickson& a, const CayleyDickson& b, const BigRational& gamma) -> Result<CayleyDickson> {
    if (a.algebra_ != b.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    std::vector<BigRational> gammas = a.algebra_.gammas();
    gammas.push_back(gamma);
    std::vector<S> c = a.c_;
    c.insert(c.end(), b.c_.begin(), b.c_.end());
    return Algebra::make(std::move(gammas)).and_then([&](Algebra algebra) { return make(std::move(algebra), std::move(c)); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::halves() const -> Result<std::pair<CayleyDickson, CayleyDickson>> {
    if (c_.size() < 2) {
        return make_error<std::pair<CayleyDickson, CayleyDickson>>(MathError::domain_error);
    }
    const auto middle = c_.begin() + std::ssize(c_) / 2;
    std::vector<BigRational> gammas = algebra_.gammas();
    gammas.pop_back();
    return Algebra::make(std::move(gammas)).transform([&](const Algebra& half) {
        return std::pair{CayleyDickson{half, std::vector<S>(c_.begin(), middle)}, CayleyDickson{half, std::vector<S>(middle, c_.end())}};
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::is_zero() const -> bool {
    return std::ranges::all_of(c_, [](const S& a) { return vanishes(a); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::operator==(const CayleyDickson& o) const -> bool {
    return algebra_ == o.algebra_ && c_ == o.c_;
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::to_string() const -> std::string {
    std::string out;
    for (std::size_t i = 0; i < c_.size(); ++i) {
        if (!vanishes(c_[i])) {
            append_term(out, coefficient_text(c_[i]), i);
        }
    }
    return out.empty() ? "0" : out;
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::add(const CayleyDickson& o) const -> Result<CayleyDickson> {
    if (algebra_ != o.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    std::vector<S> c;
    c.reserve(c_.size());
    std::ranges::transform(c_, o.c_, std::back_inserter(c), [](const S& a, const S& b) { return sum_of(a, b); });
    return finished(algebra_, std::move(c));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::subtract(const CayleyDickson& o) const -> Result<CayleyDickson> {
    return o.negate().and_then([&](const CayleyDickson& m) { return add(m); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::scale(const S& s) const -> Result<CayleyDickson> {
    if constexpr (std::same_as<S, double>) {
        if (!std::isfinite(s)) {
            return make_error<CayleyDickson>(MathError::domain_error);
        }
    }
    std::vector<S> c;
    c.reserve(c_.size());
    std::ranges::transform(c_, std::back_inserter(c), [&](const S& a) { return product_of(s, a); });
    return finished(algebra_, std::move(c));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::negate() const -> Result<CayleyDickson> {
    std::vector<S> c;
    c.reserve(c_.size());
    std::ranges::transform(c_, std::back_inserter(c), [](const S& a) { return opposite(a); });
    return finished(algebra_, std::move(c));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::conjugate() const -> Result<CayleyDickson> {
    return negate().transform([&](CayleyDickson m) {
        m.c_.front() = c_.front();
        return m;
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::multiply(const CayleyDickson& o) const -> Result<CayleyDickson> {
    if (algebra_ != o.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, BigRational>) {
        return CayleyDickson{algebra_, exact_product(algebra_, c_, o.c_)};
    } else if constexpr (std::same_as<S, double>) {
        return real_scale(algebra_)
            .and_then([&](const Scale<double>& s) { return finished(algebra_, product<double>(c_, o.c_, s)); })
            // The sums of the fast product can leave the range where the result does not.
            .or_else([&](MathError) { return multiply_by_table(o); });
    } else {
        return multiply_by_table(o);
    }
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::multiply_by_table(const CayleyDickson& o) const -> Result<CayleyDickson> {
    if (algebra_ != o.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if (std::same_as<S, Expr> && c_.size() > kMaxSymbolicProduct) {
        return make_error<CayleyDickson>(MathError::not_implemented);
    }
    return try_transform(subset_products<BigRational>(algebra_.gammas(), whole(1),
                                                      [](const BigRational& a, const BigRational& b) { return a.multiply(b); }),
                         number<S>)
        .and_then([&](const std::vector<S>& gamma_products) {
            std::vector<S> c(c_.size(), zero_scalar());
            for (std::size_t i = 0; i < c_.size(); ++i) {
                if (vanishes(c_[i])) {
                    continue;
                }
                for (std::size_t j = 0; j < c_.size(); ++j) {
                    if (!vanishes(o.c_[j])) {
                        S term = product_of(product_of(c_[i], o.c_[j]), gamma_products[i & j]);
                        c[i ^ j] = sum_of(c[i ^ j], negative_product(i, j) ? opposite(term) : std::move(term));
                    }
                }
            }
            return finished(algebra_, std::move(c));
        });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::trace() const -> Result<S> {
    return tidy(sum_of(c_.front(), c_.front()));
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::norm_squared() const -> Result<S> {
    return inner(*this);
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::inner(const CayleyDickson& o) const -> Result<S> {
    if (algebra_ != o.algebra_) {
        return make_error<S>(MathError::domain_error);
    }
    return basis_norms<S>(algebra_).and_then([&](const std::vector<S>& norms) {
        S sum = zero_scalar();
        for (std::size_t i = 0; i < c_.size(); ++i) {
            sum = sum_of(sum, product_of(norms[i], product_of(c_[i], o.c_[i])));
        }
        return tidy(std::move(sum));
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::inverse() const -> Result<CayleyDickson> {
    if constexpr (std::same_as<S, double>) {
        // x = m y with coefficients of y at most 1, so that the squares stay in range.
        const double largest = std::ranges::max(c_ | std::views::transform([](double v) { return std::abs(v); }));
        if (largest == 0.0) {
            return make_error<CayleyDickson>(MathError::division_by_zero);
        }
        std::vector<double> y = c_;
        std::ranges::for_each(y, [&](double& v) { v /= largest; });
        const CayleyDickson small{algebra_, std::move(y)};
        return zip_results(small.conjugate(), small.norm_squared())
            .and_then([&](const auto& parts) -> Result<CayleyDickson> {
                const auto& [bar, norm] = parts;
                if (norm == 0.0) {
                    return make_error<CayleyDickson>(MathError::division_by_zero);
                }
                std::vector<double> c = bar.c_;
                std::ranges::for_each(c, [&](double& v) { v = v / norm / largest; });
                return finished(algebra_, std::move(c));
            });
    } else {
        return norm_squared().and_then(one_over<S>).and_then([&](const S& factor) {
            return conjugate().and_then([&](const CayleyDickson& bar) { return bar.scale(factor); });
        });
    }
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::divide_left(const CayleyDickson& d) const -> Result<CayleyDickson> {
    if (algebra_ != d.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if (algebra_.steps() <= 3) {
        return d.inverse().and_then([&](const CayleyDickson& i) { return i.multiply(*this); });
    }
    if (c_.size() > kSolveLimit<S>) {
        return make_error<CayleyDickson>(MathError::not_implemented);
    }
    return d.left_matrix()
        .and_then([&](const std::vector<std::vector<S>>& m) { return solved(m, c_); })
        .and_then([&](std::vector<S> x) { return finished(algebra_, std::move(x)); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::divide_right(const CayleyDickson& d) const -> Result<CayleyDickson> {
    if (algebra_ != d.algebra_) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if (algebra_.steps() <= 3) {
        return d.inverse().and_then([&](const CayleyDickson& i) { return multiply(i); });
    }
    if (c_.size() > kSolveLimit<S>) {
        return make_error<CayleyDickson>(MathError::not_implemented);
    }
    return d.right_matrix()
        .and_then([&](const std::vector<std::vector<S>>& m) { return solved(m, c_); })
        .and_then([&](std::vector<S> x) { return finished(algebra_, std::move(x)); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::pow(std::int64_t n) const -> Result<CayleyDickson> {
    constexpr std::uint64_t kLimit = std::same_as<S, double> ? 1U << 20 : (std::same_as<S, BigRational> ? 4096 : 64);
    const std::uint64_t size = n < 0 ? std::uint64_t{0} - static_cast<std::uint64_t>(n) : static_cast<std::uint64_t>(n);
    if (size > kLimit) {
        return make_error<CayleyDickson>(MathError::not_implemented);
    }
    if (n < 0) {
        return inverse().and_then([&](const CayleyDickson& i) { return i.pow(-n); });
    }
    // Powers of a + b X with X = x without x0 and X^2 = square.
    std::vector<S> direction = c_;
    direction.front() = zero_scalar();
    const CayleyDickson imaginary{algebra_, std::move(direction)};
    return zip_results(imaginary.norm_squared(), number<S>(whole(1))).and_then([&](const auto& parts) {
        const S square = opposite(std::get<0>(parts));
        const S& one = std::get<1>(parts);
        using Pair = std::pair<S, S>;
        const auto times_pair = [&](const Pair& p, const Pair& q) -> Result<Pair> {
            return zip_results(tidy(sum_of(product_of(p.first, q.first), product_of(square, product_of(p.second, q.second)))),
                               tidy(sum_of(product_of(p.first, q.second), product_of(p.second, q.first))))
                .transform([](std::tuple<S, S> v) { return Pair{std::get<0>(std::move(v)), std::get<1>(std::move(v))}; });
        };
        const auto bits = std::views::iota(0, static_cast<int>(std::bit_width(size))) | std::views::reverse;
        return try_fold(bits, Pair{one, zero_scalar()},
                        [&](const Pair& p, int bit) {
                            return times_pair(p, p).and_then([&](Pair s) {
                                return (size >> bit & 1) != 0 ? times_pair(s, Pair{c_.front(), one}) : Result<Pair>{std::move(s)};
                            });
                        })
            .and_then([&](const Pair& p) {
                return imaginary.scale(p.second).and_then([&](CayleyDickson out) {
                    out.c_.front() = p.first;
                    return Result<CayleyDickson>{std::move(out)};
                });
            });
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::commutator(const CayleyDickson& y) const -> Result<CayleyDickson> {
    return zip_results(multiply(y), y.multiply(*this)).and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::associator(const CayleyDickson& y, const CayleyDickson& z) const -> Result<CayleyDickson> {
    return zip_results(multiply(y).and_then([&](const CayleyDickson& xy) { return xy.multiply(z); }),
                       y.multiply(z).and_then([&](const CayleyDickson& yz) { return multiply(yz); }))
        .and_then([](const auto& p) { return std::get<0>(p).subtract(std::get<1>(p)); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::left_alternator(const CayleyDickson& y) const -> Result<CayleyDickson> {
    return associator(*this, y);
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::right_alternator(const CayleyDickson& y) const -> Result<CayleyDickson> {
    return y.associator(*this, *this);
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::left_matrix() const -> Result<std::vector<std::vector<S>>> {
    const auto indices = std::views::iota(std::size_t{0}, c_.size());
    return algebra_.multiplication_table().and_then([&](const std::vector<std::vector<BasisProduct>>& table) {
        return try_transform(indices, [&](std::size_t k) {
            return try_transform(indices, [&](std::size_t j) {
                return number<S>(table[k ^ j][j].factor).and_then([&](const S& f) { return tidy(product_of(f, c_[k ^ j])); });
            });
        });
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::right_matrix() const -> Result<std::vector<std::vector<S>>> {
    const auto indices = std::views::iota(std::size_t{0}, c_.size());
    return algebra_.multiplication_table().and_then([&](const std::vector<std::vector<BasisProduct>>& table) {
        return try_transform(indices, [&](std::size_t k) {
            return try_transform(indices, [&](std::size_t j) {
                return number<S>(table[j][k ^ j].factor).and_then([&](const S& f) { return tidy(product_of(f, c_[k ^ j])); });
            });
        });
    });
}

// --- Functions of doubles ------------------------------------------------------------------------

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::norm() const -> Result<double>
    requires std::same_as<S, double>
{
    const double largest = std::ranges::max(c_ | std::views::transform([](double v) { return std::abs(v); }));
    if (largest == 0.0) {
        return 0.0;
    }
    std::vector<double> y = c_;
    std::ranges::for_each(y, [&](double& v) { v /= largest; });
    return CayleyDickson{algebra_, std::move(y)}.norm_squared().and_then([&](double square) {
        return square < 0.0 ? make_error<double>(MathError::domain_error) : tidy(largest * std::sqrt(square));
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::plane() const -> Result<ElementPlane>
    requires std::same_as<S, double>
{
    return plane_form(algebra_, c_).transform([](const PlaneForm& f) { return f.kind; });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::exp() const -> Result<CayleyDickson>
    requires std::same_as<S, double>
{
    return plane_form(algebra_, c_).and_then([&](const PlaneForm& f) {
        return f.kind == ElementPlane::elliptic && f.directions > 1 && f.r > kPhaseLimit
                   ? make_error<CayleyDickson>(MathError::not_implemented)
                   : finished(algebra_, plane_exp(f.x0, f.r, f, c_.size()));
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::log() const -> Result<CayleyDickson>
    requires std::same_as<S, double>
{
    return plane_log(algebra_, c_).and_then(
        [&](const PlaneLog& l) { return finished(algebra_, in_plane(l.real, l.angle, l.form, c_.size())); });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::power(double t) const -> Result<CayleyDickson>
    requires std::same_as<S, double>
{
    if (!std::isfinite(t)) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    if (t == 0.0) {
        return scalar(algebra_, 1.0);
    }
    if (is_zero()) {
        return t > 0.0 ? Result<CayleyDickson>{*this} : make_error<CayleyDickson>(MathError::division_by_zero);
    }
    return plane_log(algebra_, c_).and_then([&](const PlaneLog& l) {
        return l.form.kind == ElementPlane::elliptic && std::abs(t * l.angle) > kPhaseLimit
                   ? make_error<CayleyDickson>(MathError::not_implemented)
                   : finished(algebra_, plane_exp(t * l.real, t * l.angle, l.form, c_.size()));
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::polar() const -> Result<CayleyDicksonPolar>
    requires std::same_as<S, double>
{
    return zip_results(plane_form(algebra_, c_), default_axis(algebra_)).and_then([&](const auto& parts) -> Result<CayleyDicksonPolar> {
        const PlaneForm& f = std::get<0>(parts);
        CayleyDicksonPolar out{.plane = f.kind};
        if (f.kind != ElementPlane::elliptic) {
            if (f.x0 == 0.0 || (f.kind == ElementPlane::hyperbolic && f.r >= std::abs(f.x0))) {
                return make_error<CayleyDicksonPolar>(MathError::domain_error);
            }
            const double ratio = f.r / f.x0;
            const bool hyperbolic = f.kind == ElementPlane::hyperbolic;
            out.modulus = hyperbolic ? f.x0 * std::sqrt((1.0 - ratio) * (1.0 + ratio)) : f.x0;
            out.angle = hyperbolic ? std::atanh(std::abs(ratio)) : std::abs(ratio);
        } else {
            out.modulus = std::hypot(f.x0, f.r);
            out.angle = std::atan2(f.r, f.x0);
            if (out.modulus == 0.0) {
                return make_error<CayleyDicksonPolar>(MathError::domain_error);
            }
        }
        std::vector<double> axis = f.unit.empty() ? std::get<1>(parts) : f.unit;
        if (f.unit.empty() && f.x0 < 0.0 && std::ranges::all_of(axis, [](double v) { return v == 0.0; })) {
            return make_error<CayleyDicksonPolar>(MathError::domain_error);
        }
        if (f.kind != ElementPlane::elliptic && f.x0 < 0.0) {
            std::ranges::for_each(axis, [](double& v) { v = -v; });
        }
        return zip_results(tidy(out.modulus), finished(algebra_, std::move(axis))).transform([&](auto checked) {
            out.axis = std::get<1>(std::move(checked));
            return out;
        });
    });
}

template <CayleyDicksonScalar S>
auto CayleyDickson<S>::evaluate(const std::function<std::complex<double>(std::complex<double>)>& f) const -> Result<CayleyDickson>
    requires std::same_as<S, double>
{
    if (!f) {
        return make_error<CayleyDickson>(MathError::domain_error);
    }
    const auto at = [&](double re, double im) -> Result<Cx> {
        const Cx w = f({re, im});
        return std::isfinite(w.real()) && std::isfinite(w.imag()) ? Result<Cx>{w} : make_error<Cx>(MathError::domain_error);
    };
    const auto at_real = [&](double re) -> Result<double> {
        return at(re, 0.0).and_then([](const Cx& w) {
            return std::abs(w.imag()) <= 1e-12 * std::abs(w.real()) ? Result<double>{w.real()} : make_error<double>(MathError::domain_error);
        });
    };
    return plane_form(algebra_, c_).and_then([&](const PlaneForm& p) {
        const auto result = [&](double real, double along) { return finished(algebra_, in_plane(real, along, p, c_.size())); };
        const auto slope = [&](double value) {
            constexpr double kStep = 0x1p-100;
            return at(p.x0, kStep).and_then([&](const Cx& w) { return result(value, w.imag() / kStep * p.r); });
        };
        if (p.unit.empty()) {
            return at_real(p.x0).and_then([&](double value) { return result(value, 0.0); });
        }
        if (p.kind == ElementPlane::elliptic) {
            return at(p.x0, p.r).and_then([&](const Cx& w) { return result(w.real(), w.imag()); });
        }
        // The difference of two values loses digits where r is small.
        if (p.kind == ElementPlane::parabolic || p.r < 0x1p-18 * std::max(1.0, std::abs(p.x0))) {
            return at_real(p.x0).and_then(slope);
        }
        return zip_results(at_real(p.x0 + p.r), at_real(p.x0 - p.r)).and_then([&](const auto& w) {
            const auto& [up, down] = w;
            return result(0.5 * (up + down), 0.5 * (up - down));
        });
    });
}

template class CayleyDickson<double>;
template class CayleyDickson<BigRational>;
template class CayleyDickson<Expr>;

// --- The types of nimblecas.quaternion -----------------------------------------------------------

namespace {

template <class S>
auto from_components(std::size_t steps, std::vector<S> c) -> Result<CayleyDickson<S>> {
    return Algebra::standard(steps).and_then([&](const Algebra& a) { return CayleyDickson<S>::make(a, std::move(c)); });
}

template <class S>
auto to_quaternion(const CayleyDickson<S>& x) -> Result<Quaternion<S>> {
    if (x.algebra().steps() != 2 || !x.algebra().is_standard()) {
        return make_error<Quaternion<S>>(MathError::domain_error);
    }
    const std::vector<S>& c = x.coefficients();
    return Quaternion<S>::make(c[0], c[1], c[2], c[3]);
}

}  // namespace

auto as_cayley_dickson(const Quaternion<BigRational>& q) -> Result<Exact> {
    return from_components<BigRational>(2, {q.components().begin(), q.components().end()});
}
auto as_cayley_dickson(const Quaternion<double>& q) -> Result<Numeric> {
    return from_components<double>(2, {q.components().begin(), q.components().end()});
}
auto as_cayley_dickson(const Octonion& x) -> Result<Exact> {
    return from_components<BigRational>(3, {x.coefficients().begin(), x.coefficients().end()});
}
auto as_quaternion(const Exact& x) -> Result<Quaternion<BigRational>> { return to_quaternion(x); }
auto as_quaternion(const Numeric& x) -> Result<Quaternion<double>> { return to_quaternion(x); }
auto as_octonion(const Exact& x) -> Result<Octonion> {
    if (x.algebra().steps() != 3 || !x.algebra().is_standard()) {
        return make_error<Octonion>(MathError::domain_error);
    }
    std::array<BigRational, 8> c;
    std::ranges::copy(x.coefficients(), c.begin());
    return Octonion::make(std::move(c));
}

}  // namespace nimblecas
