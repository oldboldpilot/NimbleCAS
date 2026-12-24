// Products of coefficients: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypercomplex_products;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

constexpr std::size_t kLeaf = 16;
constexpr auto kLeafSigns = [] {
    std::array<std::array<bool, kLeaf>, kLeaf> signs{};
    for (std::size_t i = 0; i < kLeaf; ++i) {
        for (std::size_t j = 0; j < kLeaf; ++j) {
            signs[i][j] = negative_doubling_product(i, j);
        }
    }
    return signs;
}();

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

auto unit_of(const BigRational& gamma) -> int {
    const auto p = gamma.numerator().to_i64();
    return (p == 1 || p == -1) && gamma.denominator().to_u64() == 1 ? gamma.sign() : 0;
}

auto units_of(const std::vector<BigRational>& gammas) -> std::vector<int> {
    std::vector<int> out;
    std::ranges::transform(gammas, std::back_inserter(out), unit_of);
    return out;
}

// --- Whole numbers ---------------------------------------------------------------------------

auto times_whole(const BigInt& a, const BigInt& b) -> BigInt { return a.multiply(b); }

auto least_common_multiple(const BigInt& a, const BigInt& b) -> BigInt {
    return a.divide(BigInt::gcd(a, b)).value_or(a).multiply(b);
}

auto fraction(const BigInt& numerator, const BigInt& denominator) -> BigRational {  // for a denominator above 0
    return denominator == BigInt::from_i64(1) ? BigRational::from_bigint(numerator) : BigRational::make(numerator, denominator).value_or(BigRational{});
}

// Numbers as whole numbers over one denominator.
struct Cleared {
    std::vector<BigInt> numbers;
    BigInt denominator = BigInt::from_i64(1);
};
auto cleared(const std::vector<BigRational>& values) -> Cleared {
    Cleared out;
    for (const BigRational& v : values) {
        if (v.denominator().to_u64() != 1) {
            out.denominator = least_common_multiple(out.denominator, v.denominator());
        }
    }
    const bool whole = out.denominator.to_u64() == 1;
    out.numbers.reserve(values.size());
    for (const BigRational& v : values) {
        out.numbers.push_back(whole ? v.numerator() : out.denominator.divide(v.denominator()).value_or(BigInt{}).multiply(v.numerator()));
    }
    return out;
}

// Units with the square p / q, times q, have the whole square p q. So x_i e_i = (x_i / Q_i) (Q_i e_i) for Q_i the
// product of the q of the units in e_i, and the denominators of the x_i / Q_i are cleared.
auto narrowed(const BigRational& v, const BigInt& width) -> BigRational {
    return width.to_u64() == 1 ? v : v.divide(BigRational::from_bigint(width)).value_or(BigRational{});
}
struct WholeSquares {
    std::vector<BigInt> squares;  // p q
    std::vector<BigInt> widths;   // q
};
auto whole_squares(const std::vector<BigRational>& squares) -> WholeSquares {
    WholeSquares out;
    for (const BigRational& s : squares) {
        out.squares.push_back(s.numerator().multiply(s.denominator()));
        out.widths.push_back(s.denominator());
    }
    return out;
}

auto fits_doubling(const std::vector<BigRational>& gammas, std::size_t x, std::size_t y) -> bool {
    return gammas.size() <= 12 && x == std::size_t{1} << gammas.size() && y == x && std::ranges::none_of(gammas, &BigRational::is_zero);
}

// The generators of a Clifford algebra by the kind of their squares.
struct SquareKinds {
    std::uint32_t zero = 0;
    std::uint32_t negative = 0;
    std::uint32_t large = 0;  // not 0, 1 or -1
};
auto square_kinds(const std::vector<BigRational>& squares) -> SquareKinds {
    SquareKinds out;
    for (std::uint32_t bit = 1; const BigRational& s : squares) {
        out.zero |= s.is_zero() ? bit : 0U;
        out.negative |= s.sign() < 0 ? bit : 0U;
        out.large |= !s.is_zero() && unit_of(s) == 0 ? bit : 0U;
        bit <<= 1U;
    }
    return out;
}

// The product of the factors of the generators in a mask.
auto product_over(std::uint32_t mask, const std::vector<BigInt>& factors) -> BigInt {
    BigInt p = BigInt::from_i64(1);
    for (; mask != 0; mask &= mask - 1) {
        p = p.multiply(factors[static_cast<std::size_t>(std::countr_zero(mask))]);
    }
    return p;
}

struct BladeSum {
    std::vector<std::uint32_t> masks;
    Cleared values;
};
auto blade_sum(const BladeTerms& terms, const WholeSquares& unit, std::uint32_t large) -> BladeSum {
    BladeSum out;
    std::vector<BigRational> values;
    out.masks.reserve(terms.size());
    values.reserve(terms.size());
    for (const auto& [mask, v] : terms) {
        out.masks.push_back(mask);
        values.push_back((mask & large) == 0 ? v : narrowed(v, product_over(mask & large, unit.widths)));
    }
    out.values = cleared(values);
    return out;
}

}  // namespace

auto doubling_product(const std::vector<BigRational>& gammas, const std::vector<BigRational>& x, const std::vector<BigRational>& y)
    -> Result<std::vector<BigRational>> {
    if (!fits_doubling(gammas, x.size(), y.size())) {
        return make_error<std::vector<BigRational>>(MathError::domain_error);
    }
    WholeSquares unit = whole_squares(gammas);
    const BigInt one = BigInt::from_i64(1);
    const auto widths = subset_products<BigInt>(unit.widths, one, times_whole);
    const auto narrow = [&](const std::vector<BigRational>& v) {
        std::vector<BigRational> out;
        std::ranges::transform(v, widths, std::back_inserter(out), narrowed);
        return cleared(out);
    };
    Cleared a = narrow(x);
    Cleared b = narrow(y);
    const auto z = product<BigInt>(std::move(a.numbers), std::move(b.numbers), make_scale<BigInt>(std::move(unit.squares), units_of(gammas), one));
    const BigInt denominator = a.denominator.multiply(b.denominator);
    std::vector<BigRational> out;
    out.reserve(z.size());
    std::ranges::transform(z, widths, std::back_inserter(out), [&](const BigInt& v, const BigInt& w) { return fraction(v.multiply(w), denominator); });
    return out;
}

auto doubling_product(const std::vector<BigRational>& gammas, const std::vector<double>& x, const std::vector<double>& y)
    -> Result<std::vector<double>> {
    if (!fits_doubling(gammas, x.size(), y.size())) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return try_transform(gammas, [](const BigRational& g) -> Result<double> {
        const double v = g.to_double();
        return std::isnormal(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
    }).and_then([&](std::vector<double> g) -> Result<std::vector<double>> {
        auto z = product<double>(x, y, make_scale<double>(std::move(g), units_of(gammas), 1.0));
        const bool finite = std::ranges::all_of(z, [](double v) { return std::isfinite(v); });
        return finite ? Result<std::vector<double>>{std::move(z)} : make_error<std::vector<double>>(MathError::overflow);
    });
}

auto blade_product(const std::vector<BigRational>& squares, const BladeTerms& a, const BladeTerms& b, BladePairs pairs) -> Result<BladeTerms> {
    const auto inside = [&](const BladeTerms& t) { return t.empty() || t.rbegin()->first >> squares.size() == 0; };
    if (squares.size() > 16 || !inside(a) || !inside(b)) {
        return make_error<BladeTerms>(MathError::domain_error);
    }
    const SquareKinds kinds = square_kinds(squares);
    const WholeSquares unit = kinds.large == 0 ? WholeSquares{} : whole_squares(squares);
    const BladeSum x = blade_sum(a, unit, kinds.large);
    const BladeSum y = blade_sum(b, unit, kinds.large);
    const auto add_products = [&](auto& sums) {
        for (const auto& [i, u] : std::views::zip(x.masks, x.values.numbers)) {
            for (const auto& [j, v] : std::views::zip(y.masks, y.values.numbers)) {
                const std::uint32_t common = i & j;
                if ((common & kinds.zero) != 0 || !takes_blades(pairs, i, j)) {
                    continue;
                }
                BigInt term = u.multiply(v);
                if ((common & kinds.large) != 0) {
                    term = term.multiply(product_over(common & kinds.large, unit.squares).abs());
                }
                BigInt& to = sums[i ^ j];
                const bool minus_sign = odd_blade_order(i, j) != (std::popcount(common & kinds.negative) % 2 == 1);
                to = minus_sign ? to.subtract(term) : to.add(term);
            }
        }
    };
    const BigInt denominator = x.values.denominator.multiply(y.values.denominator);
    BladeTerms out;
    const auto keep = [&](std::uint32_t mask, const BigInt& v) {
        if (!v.is_zero()) {
            out.emplace_hint(out.end(), mask, fraction((mask & kinds.large) == 0 ? v : v.multiply(product_over(mask & kinds.large, unit.widths)), denominator));
        }
    };
    // An array where the products fill it, a map where it would hold mostly zeros.
    if (std::size_t{1} << squares.size() <= 2 * a.size() * b.size()) {
        std::vector<BigInt> sums(std::size_t{1} << squares.size());
        add_products(sums);
        for (std::uint32_t mask = 0; mask < sums.size(); ++mask) {
            keep(mask, sums[mask]);
        }
    } else {
        std::map<std::uint32_t, BigInt> sums;
        add_products(sums);
        for (const auto& [mask, v] : sums) {
            keep(mask, v);
        }
    }
    return out;
}

}  // namespace nimblecas
