// Implementation of nimblecas.mathieu_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.mathieu_functions;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_pencil;
import nimblecas.bessel_complex_order;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr double kMostOrder = 300.0;
constexpr double kMostQ = 1e5;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto near_ball(const WideComplex& v) -> WideBall { return WideBall{v, v.exponent() - 440}; }
auto is_real(const WideComplex& v) -> bool { return v.im.is_zero(); }
auto lifted(const std::vector<WideReal>& v) -> std::vector<WideComplex> { return {v.begin(), v.end()}; }
auto times_i(const WideComplex& z) -> WideComplex { return {-z.im, z.re}; }

// --- Fourier series --------------------------------------------------------------

enum class Kind { floquet, cosine, sine };

// The coefficient of exp(i k z), cos(k z) or sin(k z) for each frequency k, by index: the frequencies are
// first + 2 i.
struct Series {
    Kind kind = Kind::cosine;
    WideComplex eigenvalue;
    WideReal first;
    std::vector<WideComplex> c;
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
    for (const WideComplex& c : s.c) {
        const WideComplex both = s.kind == Kind::floquet ? rising : s.kind == Kind::cosine ? (rising + falling).scaled(-1) : (falling - rising).scaled(-1);
        const WideComplex term = both * c;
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
auto moment(const Series& s, int power) -> WideComplex {
    return std::ranges::fold_left(terms(s), WideComplex{}, [power](const WideComplex& sum, const auto& t) { return sum + (power == 0 ? t.second : WideComplex{t.first} * t.second); });
}

auto too_large(double order, Complex q) -> bool { return std::abs(order) > kMostOrder || std::abs(q) > kMostQ; }
// Enough for the terms c_k e^(i k z) with |Im z| = height, which are largest near k = q^(1/2) e^height.
auto rows_for(double order, const WideComplex& q, double height) -> std::size_t {
    // q can be too small for a double, and the exponential too large.
    const double root = 1.4 * std::sqrt(wide_abs(q).to_double());
    const double terms = root == 0.0 ? 0.0 : std::min(root * std::exp(height), 1e6);
    return static_cast<std::size_t>(0.5 * std::abs(order) + terms) + 50;
}
auto height_of(const WideComplex& z) -> double { return std::abs(z.im.to_double()); }

// The matrix of the coefficients of cos (parity 0 or 1 of n) or sin: the frequencies are even or odd.
template <class Number>
auto parity_matrix(Kind kind, bool odd, const Number& q, std::size_t rows) -> ThreeDiagonals<Number> {
    ThreeDiagonals<Number> m{std::vector<Number>(rows, q), {}, std::vector<Number>(rows, q)};
    const double first = odd ? 1.0 : kind == Kind::cosine ? 0.0 : 2.0;
    std::ranges::for_each(std::views::iota(0uz, rows), [&](std::size_t i) {
        const double k = first + 2.0 * static_cast<double>(i);
        m.diagonal.push_back(Number{k * k});
    });
    if (odd) {
        m.diagonal.front() += kind == Kind::cosine ? q : -q;
    } else if (kind == Kind::cosine) {
        *std::ranges::next(m.below.begin()) = q.scaled(1);
    }
    return m;
}

auto scaled_by(std::vector<WideComplex> v, const WideReal& factor) -> std::vector<WideComplex> {
    std::ranges::for_each(v, [&](WideComplex& x) { x *= WideComplex{factor}; });
    return v;
}

// The same matrix with the unknown 2^(1/2) c_0, which makes it symmetric, as a function of q.
auto parity_pencil(Kind kind, bool odd, std::size_t index, std::size_t rows) -> WidePencil {
    WidePencil m{parity_matrix(kind, false, WideReal{}, rows).diagonal, std::vector<WideReal>(rows), std::vector<WideReal>(rows, wide(1.0)), index};
    if (odd) {
        m.fixed = parity_matrix(kind, true, WideReal{}, rows).diagonal;
        m.slope.front() = wide(kind == Kind::cosine ? 1.0 : -1.0);
    } else if (kind == Kind::cosine) {
        m.coupling.front() = wide_sqrt(wide(2.0));
    }
    return m;
}
auto complex_series(Kind kind, int n, const WideComplex& q, double height) -> Result<Series> {
    const bool odd = n % 2 != 0;
    const std::size_t index = static_cast<std::size_t>(kind == Kind::cosine || odd ? n / 2 : n / 2 - 1);
    return pencil_eigenpair([&](std::size_t rows) { return parity_pencil(kind, odd, index, rows); }, q, rows_for(n, q, height)).transform([&](WideComplexEigenpair pair) {
        Series s{kind, pair.value, wide(odd ? 1.0 : kind == Kind::cosine ? 0.0 : 2.0), std::move(pair.vector)};
        if (kind == Kind::cosine && !odd) {
            s.c.front() *= WideComplex{wide_sqrt(wide(0.5))};
        }
        return s;
    });
}

// ce_n or se_n (28.4), with int_0^(2 pi) = pi and ce_n(0) > 0 or se_n'(0) > 0; for complex q continued from q = 0.
auto real_series(Kind kind, int n, const WideReal& q, double height) -> Result<Series> {
    const bool odd = n % 2 != 0;
    const std::size_t index = static_cast<std::size_t>(kind == Kind::cosine || odd ? n / 2 : n / 2 - 1);
    return tridiagonal_limit([&](std::size_t rows) { return parity_matrix(kind, odd, q, rows); }, [index](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, index); }, rows_for(n, q, height))
        .transform([&](const WideEigenpair& pair) {
            const Series s{kind, pair.value, wide(odd ? 1.0 : kind == Kind::cosine ? 0.0 : 2.0), lifted(pair.vector)};
            WideReal norm = std::ranges::fold_left(pair.vector, WideReal{}, [](const WideReal& sum, const WideReal& c) { return sum + c * c; });
            if (kind == Kind::cosine && !odd) {
                norm += pair.vector.front() * pair.vector.front();
            }
            const WideReal root = wide_sqrt(norm);
            const bool negative = moment(s, kind == Kind::cosine ? 0 : 1).re.negative();
            return Series{kind, s.eigenvalue, s.first, scaled_by(s.c, wide(negative ? -1.0 : 1.0) / root)};
        });
}
auto integer_series(Kind kind, int n, const WideComplex& q, double height) -> Result<Series> { return is_real(q) ? real_series(kind, n, q.re, height) : complex_series(kind, n, q, height); }

// me_nu for nu not an integer: the frequencies nu + 2n for n from -side to side around -nu/2.
auto real_floquet(double nu, const WideReal& q, double height) -> Result<Series> {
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
                const Series s{Kind::floquet, pair.value, first, lifted(pair.vector)};
                const WideReal root = wide_sqrt(std::ranges::fold_left(pair.vector, WideReal{}, [](const WideReal& sum, const WideReal& c) { return sum + c * c; }));
                const bool negative = moment(s, 0).re.negative();
                decided = Series{s.kind, s.eigenvalue, first, scaled_by(s.c, wide(negative ? -1.0 : 1.0) / root)};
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

// The same for complex q, with the rows from -side to side around the frequency nu itself.
auto complex_floquet(double nu, const WideComplex& q, double height) -> Result<Series> {
    const auto make = [nu](std::size_t rows) {
        const std::size_t side = rows / 2;
        const std::size_t size = 2 * side + 1;
        WidePencil m{{}, std::vector<WideReal>(size), std::vector<WideReal>(size, wide(1.0)), side, true};
        std::ranges::for_each(std::views::iota(0uz, size), [&](std::size_t i) {
            const WideReal k = wide(nu) + wide(2.0 * (static_cast<double>(i) - static_cast<double>(side)));
            m.fixed.push_back(k * k);
        });
        return m;
    };
    return pencil_eigenpair(make, q, 2 * rows_for(nu, q, height)).transform([nu](WideComplexEigenpair pair) {
        const auto side = static_cast<double>(pair.vector.size() / 2);
        return Series{Kind::floquet, pair.value, wide(nu) - wide(2.0 * side), std::move(pair.vector)};
    });
}
auto floquet_series(double nu, const WideComplex& q, double height) -> Result<Series> { return is_real(q) ? real_floquet(nu, q.re, height) : complex_floquet(nu, q, height); }

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto check(double nu, Complex q, Complex z) -> std::optional<MathError> {
    if (!std::isfinite(nu) || !finite(q) || !finite(z)) {
        return MathError::domain_error;
    }
    return too_large(nu, q) ? std::optional{MathError::not_implemented} : std::nullopt;
}
auto is_integer(double nu) -> bool { return nu == std::round(nu); }

// me_nu(z), ce_nu(z) and se_nu(z) for an exact z, as a function of what is needed.
auto eigenfunction(Kind kind, double nu, const WideComplex& q, const WideComplex& z) -> WideBall {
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
        const WideBall root = near_ball(wide_sqrt(wide(2.0)));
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
    WideComplex squares;    // 1 / C_n^2 or 1 / S_n^2
    std::int64_t lost = 0;  // the bits that the nearness of a_n and b_n costs
};

auto second_solution(Kind kind, int n, const WideComplex& q, double height) -> Result<Second> {
    return integer_series(kind, n, q, height).and_then([&](const Series& w) -> Result<Second> {
        const bool odd = n % 2 != 0;
        const Kind other = kind == Kind::cosine ? Kind::sine : Kind::cosine;
        // (eigenvalue - T) f = 2 k c_k for the sines, -2 k c_k for the cosines.
        const std::size_t rows = w.c.size();
        const WideComplexTridiagonal t = parity_matrix(other, odd, q, rows);
        std::vector<WideComplex> right;
        if (!odd && other == Kind::cosine) {
            right.emplace_back();
        }
        right.append_range(terms(w) | std::views::drop(!odd && kind == Kind::cosine ? 1 : 0) | std::views::transform([&](const auto& p) { return (WideComplex{p.first} * p.second).scaled(1) * WideComplex{kind == Kind::cosine ? 1.0 : -1.0}; }));
        right.resize(rows);
        // Elimination from the first row down. From the last row up it would meet the matrix of the sines inside
        // that of the cosines, which is singular at b_n.
        std::vector<WideComplex> pivot(rows);
        std::vector<WideComplex> sum(rows);
        WideComplex pivot_above{1.0};
        WideComplex sum_above;
        WideComplex coupling;
        for (auto [p, v, d, r, above, below] : std::views::zip(pivot, sum, t.diagonal, right, t.above, t.below)) {
            const WideComplex ratio = below / pivot_above;
            p = w.eigenvalue - d - ratio * coupling;
            v = r + ratio * sum_above;
            pivot_above = p;
            sum_above = v;
            coupling = above;
        }
        std::vector<WideComplex> f;
        WideComplex after;
        for (const auto& [p, v, above] : std::views::zip(pivot, sum, t.above) | std::views::reverse) {
            after = (v + above * after) / p;
            f.push_back(after);
        }
        std::ranges::reverse(f);
        const std::int64_t least = std::ranges::min(pivot | std::views::transform([](const WideComplex& v) { return v.exponent(); }));
        WideComplex norm = std::ranges::fold_left(f, WideComplex{}, [](const WideComplex& v, const WideComplex& c) { return v + c * c; });
        if (!odd && other == Kind::cosine) {
            norm += f.front() * f.front();
        }
        const std::int64_t size = std::ranges::max(f | std::views::transform([](const WideComplex& v) { return v.exponent(); }));
        if (!norm.defined() || size > 300) {
            return make_error<Second>(MathError::not_implemented);
        }
        const Series series{other, w.eigenvalue, wide(odd ? 1.0 : other == Kind::cosine ? 0.0 : 2.0), std::move(f)};
        return Second{w, series, norm, std::max<std::int64_t>(size, 0) + std::max<std::int64_t>(-least, 0)};
    });
}

// The coefficient of f that is the largest for q -> 0, that of sin(n z) or cos(n z), or of sin(2 z) for n = 0.
auto leading(const Second& s, int n) -> WideComplex {
    const int frequency = std::max(n, n == 0 ? 2 : 1);
    return s.other.c.at(static_cast<std::size_t>((frequency - static_cast<int>(s.other.first.to_double())) / 2));
}
auto is_near_one(const WideComplex& r) -> bool { return (r - WideComplex{1.0}).norm() < wide(0.1); }
// The root of `squares` that is near this coefficient for q -> 0, on the line from 0 to q.
auto root_of_squares(Kind kind, int n, const WideComplex& q, const Second& s) -> Result<WideComplex> {
    const auto near = [n](const Second& v) {
        const WideComplex largest = leading(v, n);
        const WideComplex ratio = wide_sqrt(v.squares) / largest;
        return is_near_one(ratio) ? std::optional{largest * ratio} : is_near_one(-ratio) ? std::optional{-(largest * ratio)} : std::nullopt;
    };
    if (const auto root = near(s)) {
        return *root;
    }
    // Backwards to where the coefficient prevails, and from there on in steps in which the root changes little.
    const auto at = [&](double u) { return second_solution(kind, n, q * WideComplex{u}, 0.0); };
    double u = 1.0;
    double step = 0.0;
    std::optional<WideComplex> root;
    const auto backwards = [&]() -> Result<void> {
        u *= 0.5;
        step = 0.25 * u;
        return at(u).transform([&](const Second& v) { root = near(v); });
    };
    const auto forwards = [&]() -> Result<void> {
        const double next = std::min(u + step, 1.0);
        const auto squares = next == 1.0 ? Result<WideComplex>{s.squares} : at(next).transform([](const Second& w) { return w.squares; });
        return squares.transform([&](const WideComplex& w) {
            const WideComplex before = root.value_or(WideComplex{});
            const WideComplex ratio = wide_sqrt(w) / before;
            const WideComplex turned = ratio.re.negative() ? -ratio : ratio;
            const bool near_enough = is_near_one(turned);
            root = near_enough ? before * turned : before;
            u = near_enough ? next : u;
            step *= near_enough ? 1.5 : 0.5;
        });
    };
    return try_repeat([&] { return !root && u > 1e-3; }, backwards)
        .and_then([&] { return try_repeat([&] { return root && u < 1.0 && step > 1e-6; }, forwards); })
        .and_then([&] { return root && u == 1.0 ? Result<WideComplex>{root.value_or(WideComplex{})} : make_error<WideComplex>(MathError::not_implemented); });
}
// C_n or S_n.
auto second_norm(Kind kind, int n, const WideComplex& q, const Second& s) -> Result<WideComplex> {
    if (is_real(q)) {
        return WideComplex{q.re.negative() && n % 2 != 0 ? -1.0 : 1.0} / wide_sqrt(s.squares);
    }
    // f_0 has the sign of q for real q, for which C_0 is positive.
    const double sign = n == 0 && q.re.negative() ? -1.0 : 1.0;
    return root_of_squares(kind, n, q, s).transform([sign](const WideComplex& r) { return WideComplex{sign} / r; });
}

// z w(z) + f(z), without the factor C_n or S_n.
auto secular(const Second& s, const WideComplex& z) -> WideBall {
    const WideBall f = value_at(s.other, z);
    return WideBall{z} * value_at(s.periodic, z) + f.widened(f.error() + s.lost + 10);
}

auto second_kind(Kind kind, int n, const WideComplex& q, const WideComplex& z) -> WideBall {
    if (q.is_zero()) {
        // 28.5.7.
        const Series flat{kind == Kind::cosine ? Kind::sine : Kind::cosine, {}, wide(n), {WideComplex{1.0}}};
        return n == 0 ? WideBall{z} : value_at(flat, z);
    }
    const auto value = second_solution(kind, n, q, height_of(z)).and_then([&](const Second& s) {
        return second_norm(kind, n, q, s).transform([&](const WideComplex& norm) { return secular(s, z) * near_ball(norm).widened(norm.exponent() + s.lost - 430); });
    });
    return value.or_else([](MathError e) -> Result<WideBall> { return WideBall{e}; }).value_or(WideBall{});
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
auto downward(const WideReal& top, std::size_t count, const WideComplex& x, bool modified) -> std::vector<WideBall> {
    const auto start = [&](const WideReal& order) { return modified ? ball_bessel_i(WideComplex{order}, x) : ball_bessel_j(WideComplex{order}, x); };
    const WideBall above = start(top + wide(1.0));
    const WideBall first = start(top);
    if (above.failure() || first.failure()) {
        return std::vector<WideBall>(count, WideBall{MathError::not_implemented});
    }
    WideComplex before = above.value();
    WideComplex now = first.value();
    // A common bound for the relative errors of the two values at the start.
    const std::int64_t bits = std::min({first.bits(), above.bits(), std::int64_t{440}}) - 10;
    std::vector<WideBall> out;
    WideReal order = top;
    std::ranges::for_each(std::views::iota(0uz, count), [&](std::size_t) {
        out.push_back(WideBall{now, std::max(now.exponent(), before.exponent()) - bits});
        const WideComplex turned = (WideComplex{order} / x).scaled(1) * now;
        before = std::exchange(now, modified ? turned + before : turned - before);
        order -= wide(1.0);
    });
    return out;
}

auto bessel_table(const WideComplex& x, std::size_t count, bool modified) -> Bessel {
    Bessel out{downward(wide(static_cast<double>(count) - 1.0), count, x, modified), {}, modified};
    std::ranges::reverse(out.first);
    const auto start = [&](double order) { return modified ? ball_bessel_k(WideComplex{order}, x) : ball_bessel_y(WideComplex{order}, x); };
    // Forward for Y and K, which grow.
    WideComplex before = start(0.0).value();
    WideComplex now = start(1.0).value();
    out.second.push_back(WideBall{before, before.exponent() - 430});
    for (const std::size_t k : std::views::iota(1uz, count)) {
        out.second.push_back(WideBall{now, std::max(now.exponent(), before.exponent()) - 430});
        const WideComplex turned = WideComplex{2.0 * static_cast<double>(k)} / x * now;
        before = std::exchange(now, modified ? turned + before : turned - before);
    }
    return out;
}

// The value at z = 0, or the derivative there, of the sums 28.24.2 to 28.24.13, which consist of
// J_i(h e^-z) C_k(h e^z) +- J_k(h e^-z) C_i(h e^z) with i = l - s and k = l + s + the first frequency.
struct Origin {
    WideComplex h;
    bool derivative;
    bool second;     // C = Y or K
    bool plus;       // the sign between the products
    bool alternate;  // the factor (-1)^l
    std::int64_t m;  // the factor (-1)^m; for I it is (-1)^s
};

auto at_origin(const Series& c, const Bessel& b, const Origin& form) -> WideBall {
    const auto largest = std::ranges::max_element(c.c, {}, [](const WideComplex& v) { return v.exponent(); });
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
        sum = sum + (form.alternate && l % 2 != 0 ? -term : term) * near_ball(v);
    }
    // epsilon_0 = 2 for the constant term.
    const double epsilon = s == 0 && shift == 0 ? 0.5 : 1.0;
    const bool negative = form.alternate && (b.modified ? s : form.m) % 2 != 0;
    return WideBall{negative ? -epsilon : epsilon} * sum / near_ball(*largest);
}

// The radial functions of integer order, with C(z) = ce_n(iz) or -i se_n(iz) and G(z) the solution of the other
// parity: the first kind is kappa C and the second alpha C + beta G.
struct Radial {
    Second solutions;
    WideBall start;         // C(0) or C'(0)
    WideBall first_start;   // the first kind, or its derivative, at 0
    WideBall second_start;  // the same of the second kind
};

auto radial_error(Kind kind, int n, Complex h) -> std::optional<MathError> {
    if (!finite(h) || h.real() <= 0.0 || n < (kind == Kind::sine ? 1 : 0)) {
        return MathError::domain_error;
    }
    return too_large(n, h * h) ? std::optional{MathError::not_implemented} : std::nullopt;
}

auto radial(Kind kind, int n, Complex parameter, bool modified, double height) -> Result<Radial> {
    if (const auto e = radial_error(kind, n, parameter)) {
        return make_error<Radial>(*e);
    }
    const bool odd = n % 2 != 0;
    const bool sine = kind == Kind::sine;
    const WideComplex h{parameter};
    const WideComplex q = h * h;
    // The modified functions of odd order have the coefficients of the other parity, for q = +h^2 (28.24.8 ..).
    const Kind table_kind = modified && odd ? (sine ? Kind::cosine : Kind::sine) : kind;
    return integer_series(table_kind, n, q, 0.0).and_then([&](const Series& c) {
        return second_solution(kind, n, modified ? -q : q, height).transform([&](Second solutions) {
            const Bessel table = bessel_table(h, 2 * c.c.size() + 4, modified);
            const std::int64_t m = sine && !odd ? n / 2 - 1 : n / 2;
            const WideBall first = at_origin(c, table, {h, sine, false, !sine, true, m});
            const WideBall second = at_origin(c, table, {h, sine, true, modified && odd ? sine : !sine, !modified, m});
            const WideBall start = near_ball(moment(solutions.periodic, sine ? 1 : 0));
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
    const WideComplex other = moment(r.solutions.other, sine ? 0 : 1);
    const WideBall f{other, std::max(other.exponent(), r.solutions.lost) + r.solutions.lost - 430};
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
auto floquet_origin(const Series& s, double nu, const WideComplex& x, int sign) -> WideBall {
    const auto largest = std::ranges::max_element(s.c, {}, [](const WideComplex& v) { return v.exponent(); });
    const std::int64_t row = largest - s.c.begin();
    const std::int64_t first = std::llround((s.first - wide(nu)).to_double() / 2.0);
    const WideReal centre = s.first + wide(2.0 * static_cast<double>(row));
    // J_(sign (i - row))(h) and J_(sign (frequency_i + centre) / 2)(h), in the order of falling orders.
    const std::size_t rows = s.c.size();
    const WideReal end = centre + wide(sign > 0 ? static_cast<double>(rows) - 1.0 - static_cast<double>(row) : -static_cast<double>(row));
    const auto fractional = downward(sign > 0 ? end : -end, rows, x, false);
    const auto whole = downward(wide(sign > 0 ? static_cast<double>(rows) - 1.0 - static_cast<double>(row) : static_cast<double>(row)), rows, x, false);
    std::vector<WideBall> products = std::views::zip_transform([](const WideBall& a, const WideBall& b) { return a * b; }, fractional, whole) | std::ranges::to<std::vector>();
    if (sign > 0) {
        std::ranges::reverse(products);
    }
    WideBall sum;
    for (const auto& [i, t] : std::views::zip(s.c, products) | std::views::enumerate) {
        const auto& [c, product] = t;
        const WideBall term = product * near_ball(c);
        sum = sum + ((first + i) % 2 != 0 ? -term : term);
    }
    return sum / near_ball(*largest);
}

auto floquet_radial(int kind, double nu, Complex parameter, const WideComplex& z) -> WideBall {
    if (!finite(parameter) || parameter.real() <= 0.0) {
        return WideBall{MathError::domain_error};
    }
    const WideComplex h{parameter};
    if (too_large(nu, parameter * parameter)) {
        return WideBall{MathError::not_implemented};
    }
    const auto s = floquet_series(nu, h * h, std::abs(z.re.to_double()));
    if (!s) {
        return WideBall{s.error()};
    }
    // 28.22.13, where me_-nu(w) = me_nu(-w).
    const WideBall origin = near_ball(moment(*s, 0));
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

auto rounded_function(Kind kind, double nu, Complex q, Complex z, bool modified) -> Result<Complex> {
    if (const auto e = check(nu, q, z)) {
        return make_error<Complex>(*e);
    }
    const WideComplex x{z};
    if (!modified) {
        return eigenfunction(kind, nu, WideComplex{q}, x).rounded();
    }
    // me_nu(-iz), ce_nu(iz) and -i se_nu(iz).
    const WideBall v = eigenfunction(kind, nu, WideComplex{q}, kind == Kind::floquet ? -times_i(x) : times_i(x));
    return (kind == Kind::sine ? WideBall{WideComplex{WideReal{}, wide(-1.0)}} * v : v).rounded();
}
auto rounded_second(Kind kind, int n, Complex q, Complex z, bool modified) -> Result<Complex> {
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
    const WideBall v = second_kind(kind, n, WideComplex{q}, modified ? times_i(x) : x);
    return (modified && kind == Kind::cosine ? WideBall{WideComplex{WideReal{}, wide(-1.0)}} * v : v).rounded();
}
auto rounded_radial(Kind kind, int which, int n, Complex h, Complex z, bool modified) -> Result<Complex> {
    if (!finite(z) || which < 1 || which > 4) {
        return make_error<Complex>(MathError::domain_error);
    }
    return radial(kind, n, h, modified, std::abs(z.real())).and_then([&](const Radial& r) { return radial_value(r, which, modified, WideComplex{z}).rounded(); });
}
// g = (2 / pi)^(1/2) / M^(1)(0) (28.22.1) and f = -(pi / 2)^(1/2) g M^(2)(0) (28.22.9), with derivatives for the sines.
auto joining(Kind kind, int n, double h, bool second) -> Result<double> {
    return radial(kind, n, h, false, 0.0).and_then([&](const Radial& r) {
        const WideBall root = near_ball(wide_sqrt(wide(2.0) / wide_pi()));
        const WideBall g = root / r.first_start;
        return (second ? -(g * r.second_start / root) : g).rounded_real();
    });
}

auto eigenvalue(double nu, Complex q) -> Result<WideBall> {
    if (const auto e = check(nu, q, {})) {
        return make_error<WideBall>(*e);
    }
    const WideComplex p{q};
    const auto series = is_integer(nu) ? integer_series(nu >= 0.0 ? Kind::cosine : Kind::sine, static_cast<int>(std::abs(nu)), p, 0.0) : floquet_series(nu, p, 0.0);
    return series.transform([](const Series& s) { return WideBall{s.eigenvalue, std::max<std::int64_t>(s.eigenvalue.exponent(), 0) - 420}; });
}
auto radial_of_order(int kind, double nu, Complex h, Complex z) -> Result<Complex> {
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
        return rounded_radial(Kind::cosine, kind, n, h, z, false);
    }
    return rounded_radial(Kind::sine, kind, -n, h, z, false).transform([n](Complex v) { return n % 2 != 0 ? -v : v; });
}

}  // namespace

auto mathieu_lambda(double nu, double q) -> Result<double> {
    return eigenvalue(nu, q).and_then([](const WideBall& v) { return v.rounded_real(); });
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

auto mathieu_m(int kind, double nu, double h, Complex z) -> Result<Complex> { return radial_of_order(kind, nu, h, z); }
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

auto complex_mathieu_lambda(double nu, Complex q) -> Result<Complex> {
    return eigenvalue(nu, q).and_then([](const WideBall& v) { return v.rounded(); });
}
auto complex_mathieu_me(double nu, Complex q, Complex z) -> Result<Complex> { return rounded_function(Kind::floquet, nu, q, z, false); }
auto complex_mathieu_ce(double nu, Complex q, Complex z) -> Result<Complex> { return rounded_function(Kind::cosine, nu, q, z, false); }
auto complex_mathieu_se(double nu, Complex q, Complex z) -> Result<Complex> { return rounded_function(Kind::sine, nu, q, z, false); }
auto complex_mathieu_fe(int n, Complex q, Complex z) -> Result<Complex> { return rounded_second(Kind::cosine, n, q, z, false); }
auto complex_mathieu_ge(int n, Complex q, Complex z) -> Result<Complex> { return rounded_second(Kind::sine, n, q, z, false); }
auto complex_mathieu_m(int kind, double nu, Complex h, Complex z) -> Result<Complex> { return radial_of_order(kind, nu, h, z); }
auto complex_mathieu_mc(int kind, int n, Complex h, Complex z) -> Result<Complex> { return rounded_radial(Kind::cosine, kind, n, h, z, false); }
auto complex_mathieu_ms(int kind, int n, Complex h, Complex z) -> Result<Complex> { return rounded_radial(Kind::sine, kind, n, h, z, false); }

}  // namespace nimblecas
