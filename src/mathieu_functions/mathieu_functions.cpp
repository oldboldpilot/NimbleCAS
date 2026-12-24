// Implementation of nimblecas.mathieu_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mathieu_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.bessel_complex_order;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr double kMostOrder = 300.0;
constexpr double kMostQ = 1e5;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto real_ball(const WideReal& v) -> WideBall { return WideBall{WideComplex{v}, v.exponent() - 440}; }
auto times_i(const WideComplex& z) -> WideComplex { return {-z.im, z.re}; }

// --- Fourier series --------------------------------------------------------------

enum class Kind { floquet, cosine, sine };

// The coefficient of exp(i k z), cos(k z) or sin(k z) for each frequency k, by index: the frequencies are
// first + 2 i.
struct Series {
    Kind kind = Kind::cosine;
    WideReal eigenvalue;
    WideReal first;
    std::vector<WideReal> c;
};

// Frequencies with the coefficients.
auto terms(const Series& s) {
    return s.c | std::views::enumerate | std::views::transform([first = s.first](const auto& t) { return std::pair{first + WideReal{2.0 * static_cast<double>(std::get<0>(t))}, std::get<1>(t)}; });
}

// sum c_k e^(i k z), sum c_k cos(k z) or sum c_k sin(k z).
auto value_at(const Series& s, const WideComplex& z) -> WideBall {
    const WideComplex up = wide_exp(times_i(z));
    const WideComplex down = wide_exp(-times_i(z));
    const WideComplex start = times_i(z) * WideComplex{s.first};
    WideComplex rising = wide_exp(start);
    WideComplex falling = wide_exp(-start);
    WideComplex sum;
    std::int64_t largest = -(std::int64_t{1} << 60);
    std::int64_t last = largest;
    std::optional<std::int64_t> first;
    for (const WideReal& c : s.c) {
        const WideComplex both = s.kind == Kind::floquet ? rising : s.kind == Kind::cosine ? (rising + falling).scaled(-1) : (falling - rising).scaled(-1);
        const WideComplex term = both * WideComplex{c};
        sum += s.kind == Kind::sine ? times_i(term) : term;
        last = c.exponent() + (s.kind == Kind::floquet ? rising.exponent() : std::max(rising.exponent(), falling.exponent()));
        first = first.value_or(last);
        largest = std::max(largest, last);
        rising *= up * up;
        falling *= down * down;
    }
    // The coefficients are small at the ends of the series, but e^(i k z) is not: the terms left out are below
    // those at the ends.
    const std::int64_t cut = s.c.size() < 2 ? largest - 440 : std::max(last, s.kind == Kind::floquet ? first.value_or(last) : last) + 6;
    return WideBall{sum, std::max(largest + 2 * std::max<std::int64_t>(z.exponent(), 0) - 440, cut)};
}
// The sum of c_k k^power.
auto moment(const Series& s, int power) -> WideReal {
    return std::ranges::fold_left(terms(s), WideReal{}, [power](const WideReal& sum, const auto& t) { return sum + (power == 0 ? t.second : t.first * t.second); });
}

auto too_large(double order, double q) -> bool { return std::abs(order) > kMostOrder || std::abs(q) > kMostQ; }
// Enough for the terms c_k e^(i k z) with |Im z| = height, which are largest near k = q^(1/2) e^height.
auto rows_for(double order, const WideReal& q, double height) -> std::size_t {
    // q can be too small for a double, and the exponential too large.
    const double root = 1.4 * std::sqrt(std::abs(q.to_double()));
    const double terms = root == 0.0 ? 0.0 : std::min(root * std::exp(height), 1e6);
    return static_cast<std::size_t>(0.5 * std::abs(order) + terms) + 50;
}
auto height_of(const WideComplex& z) -> double { return std::abs(z.im.to_double()); }

// The matrix of the coefficients of cos (parity 0 or 1 of n) or sin: the frequencies are even or odd.
auto parity_matrix(Kind kind, bool odd, const WideReal& q, std::size_t rows) -> WideTridiagonal {
    WideTridiagonal m{std::vector<WideReal>(rows, q), {}, std::vector<WideReal>(rows, q)};
    const double first = odd ? 1.0 : kind == Kind::cosine ? 0.0 : 2.0;
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const double k = first + 2.0 * static_cast<double>(i);
        m.diagonal.push_back(wide(k * k));
    });
    if (odd) {
        m.diagonal.front() += kind == Kind::cosine ? q : -q;
    } else if (kind == Kind::cosine) {
        *std::ranges::next(m.below.begin()) = q.scaled(1);
    }
    return m;
}

auto scaled_by(std::vector<WideReal> v, const WideReal& factor) -> std::vector<WideReal> {
    std::ranges::for_each(v, [&](WideReal& x) { x *= factor; });
    return v;
}

// ce_n or se_n (28.4), with int_0^(2 pi) = pi and ce_n(0) > 0 or se_n'(0) > 0.
auto integer_series(Kind kind, int n, const WideReal& q, double height) -> Result<Series> {
    const bool odd = n % 2 != 0;
    const std::size_t index = static_cast<std::size_t>(kind == Kind::cosine || odd ? n / 2 : n / 2 - 1);
    return tridiagonal_limit([&](std::size_t rows) { return parity_matrix(kind, odd, q, rows); }, [index](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, index); }, rows_for(n, q, height))
        .transform([&](WideEigenpair pair) {
            Series s{kind, pair.value, wide(odd ? 1.0 : kind == Kind::cosine ? 0.0 : 2.0), std::move(pair.vector)};
            WideReal norm = std::ranges::fold_left(s.c, WideReal{}, [](const WideReal& sum, const WideReal& c) { return sum + c * c; });
            if (kind == Kind::cosine && !odd) {
                norm += s.c.front() * s.c.front();
            }
            const WideReal root = wide_sqrt(norm);
            const bool negative = moment(s, kind == Kind::cosine ? 0 : 1).negative();
            s.c = scaled_by(std::move(s.c), wide(negative ? -1.0 : 1.0) / root);
            return s;
        });
}

// me_nu for nu not an integer: the frequencies nu + 2n for n from -side to side around -nu/2.
auto floquet_series(double nu, const WideReal& q, double height) -> Result<Series> {
    const double centre = -2.0 * std::round(0.5 * nu);  // nu + centre is in [-1, 1]
    const auto failure = make_error<Series>(MathError::not_implemented);
    const double base = std::abs(nu);
    std::size_t side = rows_for(nu, q, height);
    std::optional<Result<Series>> decided;
    return try_repeat([&] { return !decided && 2 * side + 1 <= kMostRows; }, [&]() -> Result<void> {
        const WideReal first = wide(nu) + wide(centre - 2.0 * static_cast<double>(side));
        const std::size_t rows = 2 * side + 1;
        WideTridiagonal m{std::vector<WideReal>(rows, q), {}, std::vector<WideReal>(rows, q)};
        std::size_t index = 0;
        std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
            const WideReal k = first + wide(2.0 * static_cast<double>(i));
            m.diagonal.push_back(k * k);
            index += k.abs() < wide(base) ? 1 : 0;
        });
        return tridiagonal_eigenpair(m, index).and_then([&](auto pair) -> Result<void> {
            const std::int64_t edge = std::max(pair.vector.front().exponent(), pair.vector.back().exponent());
            if (edge < -420) {
                Series s{Kind::floquet, pair.value, first, std::move(pair.vector)};
                const WideReal root = wide_sqrt(std::ranges::fold_left(s.c, WideReal{}, [](const WideReal& sum, const WideReal& c) { return sum + c * c; }));
                const bool negative = moment(s, 0).negative();
                s.c = scaled_by(std::move(s.c), wide(negative ? -1.0 : 1.0) / root);
                decided = s;
                return {};
            }
            side *= 2;
            return {};
        });
    }).and_then([&]() -> Result<Series> {
        if (decided) {
            return *std::move(decided);
        }
        return failure;
    });
}

auto check(double nu, double q, Complex z) -> std::optional<MathError> {
    if (!std::isfinite(nu) || !std::isfinite(q) || !std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return MathError::domain_error;
    }
    return too_large(nu, q) ? std::optional{MathError::not_implemented} : std::nullopt;
}
auto is_integer(double nu) -> bool { return nu == std::round(nu); }

// me_nu(z), ce_nu(z) and se_nu(z) for an exact z, as a function of what is needed.
auto eigenfunction(Kind kind, double nu, const WideReal& q, const WideComplex& z) -> WideBall {
    if (is_integer(nu)) {
        const int n = static_cast<int>(nu);
        const Kind which = kind == Kind::floquet ? (n >= 0 ? Kind::cosine : Kind::sine) : kind;
        // 28.12.14 and 28.12.15 for negative orders.
        const int order = std::abs(n);
        if (which == Kind::sine && order == 0) {
            return WideBall{MathError::domain_error};
        }
        const auto s = integer_series(which, order, q, height_of(z));
        if (!s) {
            return WideBall{s.error()};
        }
        const WideBall v = value_at(*s, z);
        if (kind != Kind::floquet) {
            return kind == Kind::sine && n < 0 ? -v : v;
        }
        const WideBall root = real_ball(wide_sqrt(wide(2.0)));
        return which == Kind::cosine ? root * v : WideBall{WideComplex{WideReal{}, wide(-1.0)}} * root * v;
    }
    const auto s = floquet_series(nu, q, height_of(z));
    if (!s) {
        return WideBall{s.error()};
    }
    if (kind == Kind::floquet) {
        return value_at(*s, z);
    }
    const WideBall plus = value_at(*s, z);
    const WideBall minus = value_at(*s, -z);
    return kind == Kind::cosine ? (plus + minus).scaled(-1) : WideBall{WideComplex{WideReal{}, wide(-0.5)}} * (plus - minus);
}

// --- The second solutions of integer order -----------------------------------------

// z w + f for the periodic solution w = ce_n or se_n: f of the other parity is a Fourier series too.
struct Second {
    Series periodic;
    Series other;
    WideReal norm;         // C_n or S_n
    std::int64_t lost = 0;  // the bits that the nearness of a_n and b_n costs
};

auto second_solution(Kind kind, int n, const WideReal& q, double height) -> Result<Second> {
    return integer_series(kind, n, q, height).and_then([&](const Series& w) -> Result<Second> {
        const bool odd = n % 2 != 0;
        const Kind other = kind == Kind::cosine ? Kind::sine : Kind::cosine;
        // (eigenvalue - T) f = 2 k c_k for the sines, -2 k c_k for the cosines.
        const std::size_t rows = w.c.size();
        const WideTridiagonal t = parity_matrix(other, odd, q, rows);
        std::vector<WideReal> right;
        if (!odd && other == Kind::cosine) {
            right.emplace_back();
        }
        right.append_range(terms(w) | std::views::drop(!odd && kind == Kind::cosine ? 1 : 0) | std::views::transform([&](const auto& p) { return (p.first * p.second).scaled(1) * wide(kind == Kind::cosine ? 1.0 : -1.0); }));
        right.resize(rows);
        // Elimination from the first row down. From the last row up it would meet the matrix of the sines inside
        // that of the cosines, which is singular at b_n.
        std::vector<WideReal> pivot(rows);
        std::vector<WideReal> sum(rows);
        WideReal pivot_above{1.0};
        WideReal sum_above;
        WideReal coupling;
        for (auto [p, v, d, r, above, below] : std::views::zip(pivot, sum, t.diagonal, right, t.above, t.below)) {
            const WideReal ratio = below / pivot_above;
            p = w.eigenvalue - d - ratio * coupling;
            v = r + ratio * sum_above;
            pivot_above = p;
            sum_above = v;
            coupling = above;
        }
        std::vector<WideReal> f;
        WideReal after;
        for (const auto& [p, v, above] : std::views::zip(pivot, sum, t.above) | std::views::reverse) {
            after = (v + above * after) / p;
            f.push_back(after);
        }
        std::ranges::reverse(f);
        const std::int64_t least = std::ranges::min(pivot | std::views::transform([](const WideReal& v) { return v.exponent(); }));
        WideReal norm = std::ranges::fold_left(f, WideReal{}, [](const WideReal& v, const WideReal& c) { return v + c * c; });
        if (!odd && other == Kind::cosine) {
            norm += f.front() * f.front();
        }
        const std::int64_t size = std::ranges::max(f | std::views::transform([](const WideReal& v) { return v.exponent(); }));
        if (!norm.defined() || size > 300) {
            return make_error<Second>(MathError::not_implemented);
        }
        const double sign = q.negative() && odd ? -1.0 : 1.0;
        const Series series{other, w.eigenvalue, wide(odd ? 1.0 : other == Kind::cosine ? 0.0 : 2.0), std::move(f)};
        return Second{w, series, wide(sign) / wide_sqrt(norm), std::max<std::int64_t>(size, 0) + std::max<std::int64_t>(-least, 0)};
    });
}

// z w(z) + f(z), without the factor C_n or S_n.
auto secular(const Second& s, const WideComplex& z) -> WideBall {
    const WideBall f = value_at(s.other, z);
    return WideBall{z} * value_at(s.periodic, z) + f.widened(f.error() + s.lost + 10);
}

auto second_kind(Kind kind, int n, const WideReal& q, const WideComplex& z) -> WideBall {
    if (q.is_zero()) {
        // 28.5.7.
        const Series flat{kind == Kind::cosine ? Kind::sine : Kind::cosine, {}, wide(n), {wide(1.0)}};
        return n == 0 ? WideBall{z} : value_at(flat, z);
    }
    const auto s = second_solution(kind, n, q, height_of(z));
    return s ? secular(*s, z) * real_ball(s->norm).widened(s->norm.exponent() + s->lost - 430) : WideBall{s.error()};
}

// --- Radial functions ------------------------------------------------------------

// The products of Bessel functions of the argument h at z = 0 (28.24): J and Y, or I and K.
struct Bessel {
    std::vector<WideBall> first;   // J_k or I_k for k = 0, 1, ..
    std::vector<WideBall> second;  // Y_k or K_k
    bool modified = false;

    // For negative k by the parity in k.
    [[nodiscard]] auto at(const std::vector<WideBall>& v, std::int64_t k) const -> WideBall {
        const WideBall& w = v.at(static_cast<std::size_t>(std::abs(k)));
        return k < 0 && k % 2 != 0 && !modified ? -w : w;
    }
};

// J or I of the orders top, top - 1, .. by the recurrence toward smaller orders, which is stable for all signs
// of the order.
auto downward(const WideReal& top, std::size_t count, double h, bool modified) -> std::vector<WideBall> {
    const WideComplex x{h};
    const auto start = [&](const WideReal& order) { return modified ? ball_bessel_i(WideComplex{order}, x) : ball_bessel_j(WideComplex{order}, x); };
    const WideBall above = start(top + wide(1.0));
    const WideBall first = start(top);
    if (above.failure() || first.failure()) {
        return std::vector<WideBall>(count, WideBall{MathError::not_implemented});
    }
    WideReal before = above.value().re;
    WideReal now = first.value().re;
    // A common bound for the relative errors of the two values at the start.
    const std::int64_t bits = std::min({first.bits(), above.bits(), std::int64_t{440}}) - 10;
    std::vector<WideBall> out;
    WideReal order = top;
    std::ranges::for_each(std::views::iota(0uz, count), [&](std::size_t) {
        out.push_back(WideBall{WideComplex{now}, std::max(now.exponent(), before.exponent()) - bits});
        const WideReal turned = (order / wide(h)).scaled(1) * now;
        before = std::exchange(now, modified ? turned + before : turned - before);
        order -= wide(1.0);
    });
    return out;
}

auto bessel_table(double h, std::size_t count, bool modified) -> Bessel {
    Bessel out{downward(wide(static_cast<double>(count) - 1.0), count, h, modified), {}, modified};
    std::ranges::reverse(out.first);
    const WideComplex x{h};
    const auto start = [&](double order) { return modified ? ball_bessel_k(WideComplex{order}, x) : ball_bessel_y(WideComplex{order}, x); };
    // Forward for Y and K, which grow.
    WideReal before = start(0.0).value().re;
    WideReal now = start(1.0).value().re;
    out.second.push_back(WideBall{WideComplex{before}, before.exponent() - 430});
    for (const std::size_t k : std::views::iota(1uz, count)) {
        out.second.push_back(WideBall{WideComplex{now}, std::max(now.exponent(), before.exponent()) - 430});
        const WideReal turned = wide(2.0 * static_cast<double>(k)) / wide(h) * now;
        before = std::exchange(now, modified ? turned + before : turned - before);
    }
    return out;
}

// The value at z = 0, or the derivative there, of the sums 28.24.2 to 28.24.13, which consist of
// J_i(h e^-z) C_k(h e^z) +- J_k(h e^-z) C_i(h e^z) with i = l - s and k = l + s + the first frequency.
struct Origin {
    double h;
    bool derivative;
    bool second;     // C = Y or K
    bool plus;       // the sign between the products
    bool alternate;  // the factor (-1)^l
    std::int64_t m;  // the factor (-1)^m; for I it is (-1)^s
};

auto at_origin(const Series& c, const Bessel& b, const Origin& form) -> WideBall {
    const auto largest = std::ranges::max_element(c.c, {}, [](const WideReal& v) { return v.exponent(); });
    const std::int64_t s = largest - c.c.begin();
    const std::int64_t shift = std::llround(c.first.to_double());
    const auto& other = form.second ? b.second : b.first;
    const auto product = [&](std::int64_t i, std::int64_t k) { return b.at(b.first, i) * b.at(other, k); };
    // f_k' = f_(k-1) - (k / h) f_k for J, Y and I, and -K_(k-1) - (k / h) K_k.
    const WideBall turn{form.second && b.modified ? -1.0 : 1.0};
    const auto slope = [&](std::int64_t i, std::int64_t k) {
        return WideBall{form.h} * (turn * product(i, k - 1) - product(i - 1, k)) + WideBall{static_cast<double>(i - k)} * product(i, k);
    };
    WideBall sum;
    for (const auto& [l, v] : c.c | std::views::enumerate) {
        const std::int64_t i = l - s;
        const std::int64_t k = l + s + shift;
        const WideBall one = form.derivative ? slope(i, k) : product(i, k);
        const WideBall two = form.derivative ? slope(k, i) : product(k, i);
        const WideBall term = form.plus ? one + two : one - two;
        sum = sum + (form.alternate && l % 2 != 0 ? -term : term) * WideBall{WideComplex{v}, v.exponent() - 440};
    }
    // epsilon_0 = 2 for the constant term.
    const double epsilon = s == 0 && shift == 0 ? 0.5 : 1.0;
    const bool negative = form.alternate && (b.modified ? s : form.m) % 2 != 0;
    return WideBall{negative ? -epsilon : epsilon} * sum / WideBall{WideComplex{*largest}, largest->exponent() - 440};
}

// The radial functions of integer order, with C(z) = ce_n(iz) or -i se_n(iz) and G(z) the solution of the other
// parity: the first kind is kappa C and the second alpha C + beta G.
struct Radial {
    Second solutions;
    WideBall start;         // C(0) or C'(0)
    WideBall first_start;   // the first kind, or its derivative, at 0
    WideBall second_start;  // the same of the second kind
};

auto radial_error(Kind kind, int n, double h) -> std::optional<MathError> {
    if (!std::isfinite(h) || h <= 0.0 || n < (kind == Kind::sine ? 1 : 0)) {
        return MathError::domain_error;
    }
    return too_large(n, h * h) ? std::optional{MathError::not_implemented} : std::nullopt;
}

auto radial(Kind kind, int n, double h, bool modified, double height) -> Result<Radial> {
    if (const auto e = radial_error(kind, n, h)) {
        return make_error<Radial>(*e);
    }
    const bool odd = n % 2 != 0;
    const bool sine = kind == Kind::sine;
    const WideReal q = wide(h) * wide(h);
    // The modified functions of odd order have the coefficients of the other parity, for q = +h^2 (28.24.8 ..).
    const Kind table_kind = modified && odd ? (sine ? Kind::cosine : Kind::sine) : kind;
    return integer_series(table_kind, n, q, 0.0).and_then([&](const Series& c) {
        return second_solution(kind, n, modified ? -q : q, height).transform([&](Second solutions) {
            const Bessel table = bessel_table(h, 2 * c.c.size() + 4, modified);
            const std::int64_t m = sine && !odd ? n / 2 - 1 : n / 2;
            const WideBall first = at_origin(c, table, {h, sine, false, !sine, true, m});
            const WideBall second = at_origin(c, table, {h, sine, true, modified && odd ? sine : !sine, !modified, m});
            const WideBall start = real_ball(moment(solutions.periodic, sine ? 1 : 0));
            return Radial{std::move(solutions), start, first, second};
        });
    });
}

// The kinds 1 to 4 of Mc and Ms, or 1 for I and 2 for K.
auto radial_value(const Radial& r, int kind, bool modified, const WideComplex& z) -> WideBall {
    const bool sine = r.solutions.periodic.kind == Kind::sine;
    const WideComplex turned = times_i(z);
    const WideBall minus_i{WideComplex{WideReal{}, wide(-1.0)}};
    const WideBall w = value_at(r.solutions.periodic, turned);
    const WideBall c = sine ? minus_i * w : w;
    const WideBall kappa = r.first_start / r.start;
    const WideBall first = kappa * c;
    if (kind == 1) {
        return first;
    }
    // G(0) = 0 and G'(0) = C(0) + sum k f_k for the cosines, G(0) = sum f_k and G'(0) = 0 for the sines.
    const WideReal other = moment(r.solutions.other, sine ? 0 : 1);
    const WideBall f{WideComplex{other}, std::max(other.exponent(), r.solutions.lost) + r.solutions.lost - 430};
    const WideBall g = sine ? secular(r.solutions, turned) : minus_i * secular(r.solutions, turned);
    const WideBall wronskian = sine ? -(r.start * f) : r.start * (r.start + f);
    // The Wronskians 2 / pi of J and Y, and -1 of I and K.
    const WideBall expected = modified ? WideBall{-1.0} : WideBall{2.0} / ball_pi();
    const WideBall second = r.second_start / r.start * c + expected / (kappa * wronskian) * g;
    if (kind == 2) {
        return second;
    }
    const WideBall turned_second = WideBall{WideComplex{WideReal{}, wide(kind == 3 ? 1.0 : -1.0)}} * second;
    return first + turned_second;
}

// M_nu^(1)(0, h) for nu not an integer by 28.24.1, for s = me_nu; with sign -1 it is M_-nu^(1)(0, h).
auto floquet_origin(const Series& s, double nu, double h, int sign) -> WideBall {
    const auto largest = std::ranges::max_element(s.c, {}, [](const WideReal& v) { return v.exponent(); });
    const std::int64_t row = largest - s.c.begin();
    const std::int64_t first = std::llround((s.first - wide(nu)).to_double() / 2.0);
    const WideComplex x{h};
    const WideReal centre = s.first + wide(2.0 * static_cast<double>(row));
    // J_(sign (i - row))(h) and J_(sign (frequency_i + centre) / 2)(h), in the order of falling orders.
    const std::size_t rows = s.c.size();
    const WideReal end = centre + wide(sign > 0 ? static_cast<double>(rows) - 1.0 - static_cast<double>(row) : -static_cast<double>(row));
    const auto fractional = downward(sign > 0 ? end : -end, rows, h, false);
    const auto whole = downward(wide(sign > 0 ? static_cast<double>(rows) - 1.0 - static_cast<double>(row) : static_cast<double>(row)), rows, h, false);
    std::vector<WideBall> products = std::views::zip_transform([](const WideBall& a, const WideBall& b) { return a * b; }, fractional, whole) | std::ranges::to<std::vector>();
    if (sign > 0) {
        std::ranges::reverse(products);
    }
    WideBall sum;
    for (const auto& [i, t] : std::views::zip(s.c, products) | std::views::enumerate) {
        const auto& [c, product] = t;
        const WideBall term = product * WideBall{WideComplex{c}, c.exponent() - 440};
        sum = sum + ((first + i) % 2 != 0 ? -term : term);
    }
    return sum / WideBall{WideComplex{*largest}, largest->exponent() - 440};
}

auto floquet_radial(int kind, double nu, double h, const WideComplex& z) -> WideBall {
    if (!std::isfinite(h) || h <= 0.0) {
        return WideBall{MathError::domain_error};
    }
    if (too_large(nu, h * h)) {
        return WideBall{MathError::not_implemented};
    }
    const auto s = floquet_series(nu, wide(h) * wide(h), std::abs(z.re.to_double()));
    if (!s) {
        return WideBall{s.error()};
    }
    // 28.22.13, where me_-nu(w) = me_nu(-w).
    const WideBall origin = real_ball(moment(*s, 0));
    const WideBall first = floquet_origin(*s, nu, h, 1) / origin * value_at(*s, -times_i(z));
    if (kind == 1) {
        return first;
    }
    // 28.22.14.
    const WideBall reflected = floquet_origin(*s, nu, h, -1) / origin * value_at(*s, times_i(z));
    const WideComplex order{nu};
    const WideBall second = (ball_sin_pi(order + WideComplex{0.5}) * first - reflected) / ball_sin_pi(order);
    if (kind == 2) {
        return second;
    }
    return first + WideBall{WideComplex{WideReal{}, wide(kind == 3 ? 1.0 : -1.0)}} * second;
}

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

auto rounded_function(Kind kind, double nu, double q, Complex z, bool modified) -> Result<Complex> {
    if (const auto e = check(nu, q, z)) {
        return make_error<Complex>(*e);
    }
    const WideComplex x{z};
    if (!modified) {
        return eigenfunction(kind, nu, wide(q), x).rounded();
    }
    // me_nu(-iz), ce_nu(iz) and -i se_nu(iz).
    const WideBall v = eigenfunction(kind, nu, wide(q), kind == Kind::floquet ? -times_i(x) : times_i(x));
    return (kind == Kind::sine ? WideBall{WideComplex{WideReal{}, wide(-1.0)}} * v : v).rounded();
}
auto rounded_second(Kind kind, int n, double q, Complex z, bool modified) -> Result<Complex> {
    if (const auto e = check(n, q, z)) {
        return make_error<Complex>(*e);
    }
    if (n < (kind == Kind::sine ? 1 : 0)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (kind == Kind::cosine && z == Complex{}) {
        return Complex{};  // odd
    }
    const WideComplex x{z};
    const WideBall v = second_kind(kind, n, wide(q), modified ? times_i(x) : x);
    return (modified && kind == Kind::cosine ? WideBall{WideComplex{WideReal{}, wide(-1.0)}} * v : v).rounded();
}
auto rounded_radial(Kind kind, int which, int n, double h, Complex z, bool modified) -> Result<Complex> {
    if (!finite(z) || which < 1 || which > 4) {
        return make_error<Complex>(MathError::domain_error);
    }
    return radial(kind, n, h, modified, std::abs(z.real())).and_then([&](const Radial& r) { return radial_value(r, which, modified, WideComplex{z}).rounded(); });
}
// g = (2 / pi)^(1/2) / M^(1)(0) (28.22.1) and f = -(pi / 2)^(1/2) g M^(2)(0) (28.22.9), with derivatives for the sines.
auto joining(Kind kind, int n, double h, bool second) -> Result<double> {
    return radial(kind, n, h, false, 0.0).and_then([&](const Radial& r) {
        const WideBall root = real_ball(wide_sqrt(wide(2.0) / wide_pi()));
        const WideBall g = root / r.first_start;
        return (second ? -(g * r.second_start / root) : g).rounded_real();
    });
}

}  // namespace

auto mathieu_lambda(double nu, double q) -> Result<double> {
    if (const auto e = check(nu, q, {})) {
        return make_error<double>(*e);
    }
    const auto series = is_integer(nu) ? integer_series(nu >= 0.0 ? Kind::cosine : Kind::sine, static_cast<int>(std::abs(nu)), wide(q), 0.0) : floquet_series(nu, wide(q), 0.0);
    return series.and_then([](const Series& s) { return WideBall{WideComplex{s.eigenvalue}, std::max<std::int64_t>(s.eigenvalue.exponent(), 0) - 420}.rounded_real(); });
}

auto mathieu_me(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::floquet, nu, q, z, false); }
auto mathieu_ce_of_order(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::cosine, nu, q, z, false); }
auto mathieu_se_of_order(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::sine, nu, q, z, false); }
auto mathieu_fe(int n, double q, Complex z) -> Result<Complex> { return rounded_second(Kind::cosine, n, q, z, false); }
auto mathieu_ge(int n, double q, Complex z) -> Result<Complex> { return rounded_second(Kind::sine, n, q, z, false); }

auto mathieu_modified_ce(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::cosine, nu, q, z, true); }
auto mathieu_modified_se(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::sine, nu, q, z, true); }
auto mathieu_modified_me(double nu, double q, Complex z) -> Result<Complex> { return rounded_function(Kind::floquet, nu, q, z, true); }
auto mathieu_modified_fe(int n, double q, Complex z) -> Result<Complex> { return rounded_second(Kind::cosine, n, q, z, true); }
auto mathieu_modified_ge(int n, double q, Complex z) -> Result<Complex> { return rounded_second(Kind::sine, n, q, z, true); }

auto mathieu_m(int kind, double nu, double h, Complex z) -> Result<Complex> {
    if (!std::isfinite(nu) || !finite(z) || kind < 1 || kind > 4) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (std::abs(nu) > kMostOrder) {
        return make_error<Complex>(MathError::not_implemented);
    }
    if (!is_integer(nu)) {
        return floquet_radial(kind, nu, h, WideComplex{z}).rounded();
    }
    const int n = static_cast<int>(nu);
    if (n >= 0) {
        return mathieu_mc(kind, n, h, z);
    }
    return mathieu_ms(kind, -n, h, z).transform([n](Complex v) { return n % 2 != 0 ? -v : v; });
}
auto mathieu_mc(int kind, int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::cosine, kind, n, h, z, false); }
auto mathieu_ms(int kind, int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::sine, kind, n, h, z, false); }
auto mathieu_ie(int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::cosine, 1, n, h, z, true); }
auto mathieu_io(int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::sine, 1, n, h, z, true); }
auto mathieu_ke(int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::cosine, 2, n, h, z, true); }
auto mathieu_ko(int n, double h, Complex z) -> Result<Complex> { return rounded_radial(Kind::sine, 2, n, h, z, true); }

auto mathieu_joining_ge(int n, double h) -> Result<double> { return joining(Kind::cosine, n, h, false); }
auto mathieu_joining_go(int n, double h) -> Result<double> { return joining(Kind::sine, n, h, false); }
auto mathieu_joining_fe(int n, double h) -> Result<double> { return joining(Kind::cosine, n, h, true); }
auto mathieu_joining_fo(int n, double h) -> Result<double> { return joining(Kind::sine, n, h, true); }

}  // namespace nimblecas
