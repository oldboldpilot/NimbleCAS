// Implementation of nimblecas.q_functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.q_functions;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Value = Result<WideComplex>;
constexpr int kMostTerms = 300'000;
constexpr std::int64_t kStop = WideReal::kBits + 16;
constexpr std::int64_t kCertain = 60;  // bits that a value must have

auto number(double v) -> WideComplex { return WideComplex{v}; }
auto one() -> WideComplex { return number(1.0); }
auto fail(MathError e) -> Value { return make_error<WideComplex>(e); }
auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto finite(std::span<const Complex> v) -> bool {
    return std::ranges::all_of(v, [](Complex z) { return finite(z); });
}
auto wide(std::span<const Complex> v) -> std::vector<WideComplex> {
    return v | std::views::transform([](Complex z) { return WideComplex{z}; }) | std::ranges::to<std::vector>();
}
// |z| < 1 exactly, and the other comparisons with 1.
auto compare_with_one(Complex z) -> std::partial_ordering {
    const WideReal n = WideComplex{z}.norm();
    return n < WideReal{1.0} ? std::partial_ordering::less : WideReal{1.0} < n ? std::partial_ordering::greater : std::partial_ordering::equivalent;
}
auto inside(Complex z) -> bool { return compare_with_one(z) == std::partial_ordering::less; }

auto narrowed(const Value& v) -> Result<Complex> {
    return v.and_then([](const WideComplex& w) { return w.defined() ? w.rounded() : make_error<Complex>(MathError::overflow); });
}

// A sum with its largest term, from which the certain bits follow.
struct Total {
    WideComplex sum;
    std::int64_t largest = WideReal{}.exponent();
    auto add(const WideComplex& term) -> void {
        sum += term;
        largest = std::max(largest, term.exponent());
    }
    // Whether later terms of this size do not matter.
    [[nodiscard]] auto negligible(const WideComplex& term) const -> bool { return term.is_zero() || term.exponent() < largest - kStop; }
    // For a finite sum, one that is less than its own error of below 2^-400 is 0.
    [[nodiscard]] auto value(bool finite_sum = false) const -> Value {
        if (!sum.defined()) {
            return fail(MathError::overflow);
        }
        const std::int64_t error = largest - WideReal::kBits + 20;
        if (finite_sum && sum.exponent() <= error && error < -400) {
            return WideComplex{};
        }
        return sum.is_zero() || sum.exponent() > error + kCertain ? Value{sum} : fail(MathError::not_implemented);
    }
};

// (a; q)_infinity for |q| < 1.
auto infinite_product(const WideComplex& a, const WideComplex& q) -> Value {
    // With few factors the product is taken to the end; otherwise to |x| < 1/2, and then
    // log (x; q)_inf = -sum_m x^m / (m (1 - q^m)).
    const bool few = q.exponent() < 0;
    WideComplex product = one();
    WideComplex x = a;
    for (int k = 0; x.exponent() > (few ? -kStop : -1); ++k) {
        if (k > kMostTerms) {
            return fail(MathError::not_implemented);
        }
        product *= one() - x;
        x *= q;
    }
    if (!few) {
        WideComplex power = x;
        WideComplex base = q;
        WideComplex sum;
        for (double m = 1.0; power.exponent() > -kStop; m += 1.0) {
            sum += power / (number(m) * (one() - base));
            power *= x;
            base *= q;
        }
        product *= wide_exp(-sum);
    }
    return product;
}

auto finite_product(const WideComplex& a, const WideComplex& q, std::int64_t n) -> Value {
    WideComplex product = one();
    WideComplex x = a;
    for (std::int64_t k = 0; k < n; ++k) {
        if (k > kMostTerms) {
            return fail(MathError::not_implemented);
        }
        product *= one() - x;
        x *= q;
        if (product.is_zero() || x.is_zero() || (x.exponent() < -kStop && q.norm() < WideReal{1.0})) {
            break;
        }
        // The factors grow from here on, so the overflow is final.
        if (!product.defined() || (product.exponent() > 5000 && x.exponent() > 2 && WideReal{1.0} < q.norm())) {
            return fail(MathError::overflow);
        }
    }
    return product;
}

auto divided(const Value& a, const Value& b) -> Value {
    if (!a || !b) {
        return a ? b : a;
    }
    return b->is_zero() ? fail(MathError::domain_error) : Value{*a / *b};
}

}  // namespace

// --- Shifted factorials and gamma ----------------------------------------------------

auto q_pochhammer(Complex a, Complex q, std::int64_t n) -> Result<Complex> {
    if (!finite(a) || !finite(q) || n == std::numeric_limits<std::int64_t>::min() || (n < 0 && q == Complex{})) {
        return make_error<Complex>(MathError::domain_error);
    }
    const WideComplex x{a};
    const WideComplex base{q};
    if (n >= 0) {
        return narrowed(finite_product(x, base, n));
    }
    // The factors 1 - a q^(-1), 1 - a q^(-2), ..
    const WideComplex inverse = one() / base;
    const Value below = finite_product(x * inverse, inverse, -n);
    if (below == std::unexpected(MathError::overflow)) {
        return Complex{};
    }
    return narrowed(divided(one(), below));
}

auto q_pochhammer_infinite(Complex a, Complex q) -> Result<Complex> {
    if (!finite(a) || !finite(q) || !inside(q)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return narrowed(infinite_product(WideComplex{a}, WideComplex{q}));
}

namespace {

auto gamma_domain(Complex z, double q) -> std::optional<MathError> {
    if (!finite(z) || !(q > 0.0) || !(q < 1.0)) {
        return MathError::domain_error;
    }
    return 1.0 - q < 1e-5 || std::abs(z) > 1e6 ? std::optional{MathError::not_implemented} : std::nullopt;
}
// (q^z; q)_infinity, exactly 0 at z = 0, -1, ..
auto gamma_product(const WideComplex& z, const WideComplex& q) -> Value {
    if (z.im.is_zero() && !(WideReal{} < z.re) && (z.re - z.re.nearest_integer()).is_zero()) {
        return WideComplex{};
    }
    return infinite_product(wide_exp(z * wide_log(q)), q);
}

}  // namespace

auto q_gamma(Complex z, double q) -> Result<Complex> {
    if (const auto error = gamma_domain(z, q)) {
        return make_error<Complex>(*error);
    }
    const WideComplex base = number(q);
    const WideComplex w{z};
    return narrowed(divided(infinite_product(base, base), gamma_product(w, base)).transform([&](const WideComplex& v) {
        return v * wide_exp((one() - w) * wide_log(one() - base));
    }));
}

auto q_beta(Complex a, Complex b, double q) -> Result<Complex> {
    if (const auto error = gamma_domain(a, q).or_else([&] { return gamma_domain(b, q); })) {
        return make_error<Complex>(*error);
    }
    const WideComplex base = number(q);
    const WideComplex x{a};
    const WideComplex y{b};
    const Value top = infinite_product(base, base).and_then([&](const WideComplex& p) {
        return gamma_product(x + y, base).transform([&](const WideComplex& s) { return p * s * (one() - base); });
    });
    const Value bottom = gamma_product(x, base).and_then([&](const WideComplex& p) {
        return gamma_product(y, base).transform([&](const WideComplex& s) { return p * s; });
    });
    return narrowed(divided(top, bottom));
}

// --- Exponential and trigonometric functions ------------------------------------------

namespace {

auto exponential(const WideComplex& x, const WideComplex& q, bool big) -> Value {
    const WideComplex scaled = (one() - q) * x;
    return big ? infinite_product(-scaled, q) : divided(one(), infinite_product(scaled, q));
}
auto exponential_function(Complex x, Complex q, bool big) -> Result<Complex> {
    if (!finite(x) || !finite(q) || !inside(q)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return narrowed(exponential(WideComplex{x}, WideComplex{q}, big));
}
// (f(ix) - f(-ix)) / 2i or (f(ix) + f(-ix)) / 2.
auto trigonometric(Complex x, Complex q, bool big, bool sine) -> Result<Complex> {
    if (!finite(x) || !finite(q) || !inside(q)) {
        return make_error<Complex>(MathError::domain_error);
    }
    const WideComplex unit{WideReal{}, WideReal{1.0}};
    const WideComplex turned = unit * WideComplex{x};
    if (sine && x != Complex{} && std::abs(x) < 1e-30) {
        // The odd part is its first term: x^3 is beyond double precision.
        return x;
    }
    return narrowed(exponential(turned, WideComplex{q}, big).and_then([&](const WideComplex& plus) {
        return exponential(-turned, WideComplex{q}, big).and_then([&](const WideComplex& minus) {
            Total total;
            total.add(plus);
            total.add(sine ? -minus : minus);
            return total.value().transform([&](const WideComplex& v) { return sine ? (v / unit).scaled(-1) : v.scaled(-1); });
        });
    }));
}

}  // namespace

auto small_q_exponential(Complex x, Complex q) -> Result<Complex> { return exponential_function(x, q, false); }
auto big_q_exponential(Complex x, Complex q) -> Result<Complex> { return exponential_function(x, q, true); }
auto small_q_sine(Complex x, Complex q) -> Result<Complex> { return trigonometric(x, q, false, true); }
auto small_q_cosine(Complex x, Complex q) -> Result<Complex> { return trigonometric(x, q, false, false); }
auto big_q_sine(Complex x, Complex q) -> Result<Complex> { return trigonometric(x, q, true, true); }
auto big_q_cosine(Complex x, Complex q) -> Result<Complex> { return trigonometric(x, q, true, false); }

// --- Basic hypergeometric series --------------------------------------------------------

namespace {

// The sum over n of prod (a; q)_n / (prod (b; q)_n (q; q)_n) ((-1)^n q^(n (n-1) / 2))^weight z^n.
struct Series {
    std::vector<WideComplex> a;
    std::vector<WideComplex> b;
    WideComplex q;
    std::int64_t weight = 0;
};

auto product_of(std::span<const WideComplex> v, const WideComplex& power) -> WideComplex {
    return std::ranges::fold_left(v, one(), [&](const WideComplex& p, const WideComplex& x) { return p * (one() - x * power); });
}
auto size_of(const Series& s) -> std::int64_t {
    std::int64_t e = 0;
    for (const auto& list : {std::cref(s.a), std::cref(s.b)}) {
        for (const WideComplex& x : list.get()) {
            e = std::max(e, x.exponent());
        }
    }
    return e;
}

// `last`: the term after which the series ends, when that is known.
auto summed(const Series& s, const WideComplex& z, std::int64_t last = kMostTerms, bool finite_sum = false) -> Value {
    const std::int64_t size = size_of(s);
    Total total;
    WideComplex term = one();
    WideComplex power = one();  // q^n
    for (std::int64_t n = 0; n <= last; ++n) {
        total.add(term);
        if (n == last && last < kMostTerms) {
            return total.value(finite_sum);
        }
        const WideComplex top = product_of(s.a, power);
        if (top.is_zero() || z.is_zero()) {
            return total.value(finite_sum);
        }
        const WideComplex bottom = product_of(s.b, power) * (one() - power * s.q);
        if (bottom.is_zero()) {
            return fail(MathError::domain_error);
        }
        term *= top / bottom * z * wide_power(-power, s.weight);
        power *= s.q;
        if (!term.defined()) {
            return fail(MathError::overflow);
        }
        // Once the parameters times q^n are small, the ratio of the terms has its final size.
        if (total.negligible(term) && power.exponent() + size < -4) {
            return total.value(finite_sum);
        }
    }
    return fail(MathError::not_implemented);
}

// The coefficients of prod (1 - x_i T).
auto in_shift(std::span<const WideComplex> x) -> std::vector<WideComplex> {
    std::vector<WideComplex> c{one()};
    for (const WideComplex& v : x) {
        std::vector<WideComplex> next = c;
        next.emplace_back();
        for (auto [to, from] : std::views::zip(next | std::views::drop(1), c)) {
            to -= v * from;
        }
        c = std::move(next);
    }
    return c;
}

// For weight 0: with T f(z) = f(qz),
//     prod_j (1 - (b_j / q) T) (1 - T) f = z prod_i (1 - a_i T) f,
// which gives f(z) from f(qz), f(q^2 z), ..; the first of them are inside the circle |z| = 2^-start.
auto continued(const Series& s, const WideComplex& z, std::int64_t start) -> Value {
    std::vector<WideComplex> lower = s.b;
    for (WideComplex& v : lower) {
        v /= s.q;
    }
    lower.push_back(one());
    std::vector<WideComplex> left = in_shift(lower);
    std::vector<WideComplex> right = in_shift(s.a);
    const std::size_t order = std::max(left.size(), right.size());
    left.resize(order);
    right.resize(order);
    std::vector<WideComplex> points{z};
    while (points.back().exponent() > -start) {
        if (points.size() > 20'000) {
            return fail(MathError::not_implemented);
        }
        points.push_back(points.back() * s.q);
    }
    // f at q times the point, q^2 times, ..
    std::deque<WideComplex> known;
    WideComplex inner = points.back() * s.q;
    for (std::size_t k = 1; k < order; ++k) {
        const Value v = summed(s, inner);
        if (!v) {
            return v;
        }
        known.push_back(*v);
        inner *= s.q;
    }
    for (const WideComplex& at : std::views::reverse(points)) {
        const WideComplex lead = one() - at;
        if (lead.is_zero()) {
            return fail(MathError::domain_error);
        }
        WideComplex sum;
        for (const auto& [l, r, f] : std::views::zip(left | std::views::drop(1), right | std::views::drop(1), known)) {
            sum += (at * r - l) * f;
        }
        known.push_front(sum / lead);
        known.pop_back();
    }
    return known.front().defined() ? Value{known.front()} : fail(MathError::overflow);
}

auto agree(const WideComplex& a, const WideComplex& b) -> bool {
    const WideComplex d = a - b;
    return d.is_zero() || d.exponent() < std::max(a.exponent(), b.exponent()) - kCertain;
}

auto series_value(const Series& s, const WideComplex& z) -> Value {
    if (s.weight < 0) {
        // Only a series that ends has a value.
        WideComplex power = one();
        for (std::int64_t n = 0; n < 3000; ++n) {
            if (product_of(s.a, power).is_zero()) {
                return summed(s, z, n);
            }
            power *= s.q;
        }
        return fail(MathError::not_implemented);
    }
    if (s.q.is_zero()) {
        // The ratio of the terms is z from the second on (weight 0), or they end there.
        const WideComplex lower = product_of(s.b, one());
        if (lower.is_zero()) {
            return fail(MathError::domain_error);
        }
        const WideComplex first = product_of(s.a, one()) / lower * z;
        if (s.weight > 0) {
            return one() + (s.weight % 2 == 0 ? first : -first);
        }
        const WideComplex rest = one() - z;
        return first.is_zero() ? Value{one()} : rest.is_zero() ? fail(MathError::domain_error) : Value{one() + first / rest};
    }
    if (s.weight > 0 || z.norm() < WideReal{0.25}) {
        return summed(s, z);
    }
    // A zero of (b; q)_n stops the series before the recurrence would show it.
    WideComplex power = one();
    for (int n = 0; n < kMostTerms && power.exponent() + size_of(s) >= -1; ++n) {
        if (product_of(s.a, power).is_zero()) {
            return summed(s, z, n);
        }
        if (product_of(s.b, power).is_zero()) {
            return fail(MathError::domain_error);
        }
        power *= s.q;
    }
    // Two starting points: the recurrence may lose digits.
    return continued(s, z, 1).and_then([&](const WideComplex& f) {
        return continued(s, z, 5).and_then([&](const WideComplex& g) { return agree(f, g) ? Value{g} : fail(MathError::not_implemented); });
    });
}

auto weight_of(std::size_t upper, std::size_t lower) -> std::int64_t {
    return 1 + static_cast<std::int64_t>(lower) - static_cast<std::int64_t>(upper);
}

}  // namespace

auto basic_hypergeometric(std::span<const Complex> a, std::span<const Complex> b, Complex q, Complex z) -> Result<Complex> {
    if (!finite(a) || !finite(b) || !finite(q) || !finite(z)) {
        return make_error<Complex>(MathError::domain_error);
    }
    const auto side = compare_with_one(q);
    Series s{wide(a), wide(b), WideComplex{q}, weight_of(a.size(), b.size())};
    WideComplex argument{z};
    if (side == std::partial_ordering::equivalent) {
        return make_error<Complex>(MathError::not_implemented);
    }
    if (side == std::partial_ordering::greater) {
        // (a; q)_n = (1/a; 1/q)_n (-a)^n q^(n (n-1) / 2), and the last factors cancel the weight.
        if (std::ranges::contains(a, Complex{}) || std::ranges::contains(b, Complex{})) {
            return make_error<Complex>(MathError::not_implemented);
        }
        argument /= s.q;
        for (WideComplex& v : s.a) {
            argument *= v;
            v = one() / v;
        }
        for (WideComplex& v : s.b) {
            argument /= v;
            v = one() / v;
        }
        s.q = one() / s.q;
        s.weight = 0;
    }
    return narrowed(series_value(s, argument));
}

auto terminating_basic_hypergeometric(std::int64_t n, std::span<const Complex> a, std::span<const Complex> b, Complex q, Complex z)
    -> Result<Complex> {
    if (n < 0 || !finite(a) || !finite(b) || !finite(q) || !finite(z) || q == Complex{}) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (n >= kMostTerms) {
        return make_error<Complex>(MathError::not_implemented);
    }
    Series s{wide(a), wide(b), WideComplex{q}, weight_of(a.size() + 1, b.size())};
    s.a.push_back(wide_power(s.q, -n));
    return narrowed(summed(s, WideComplex{z}, n, true));
}

namespace {

// The terms for n = -1, -2, .. of the bilateral series, whose term for n = 0 is 1.
auto downward(const Series& s, const WideComplex& z) -> Value {
    // Ratio of the term n - 1 to the term n, where Q = q^(n-1):
    //     prod (1 - b Q) / (prod (1 - a Q) (-Q)^(s - r) z).
    Total total;
    WideComplex term = one();
    const WideComplex inverse = one() / s.q;
    WideComplex power = inverse;
    const auto small = [&](const WideComplex& x) { return x.is_zero() || (x * power).exponent() > 4; };
    for (int n = 0; n < kMostTerms; ++n) {
        const WideComplex bottom = product_of(s.a, power) * wide_power(-power, s.weight) * z;
        if (bottom.is_zero()) {
            return fail(MathError::domain_error);
        }
        term *= product_of(s.b, power) / bottom;
        power *= inverse;
        if (!term.defined()) {
            return fail(MathError::overflow);
        }
        total.add(term);
        if (term.is_zero() || (term.exponent() < std::max<std::int64_t>(total.largest, 0) - kStop && std::ranges::all_of(s.a, small) && std::ranges::all_of(s.b, small))) {
            return total.sum;
        }
    }
    return fail(MathError::not_implemented);
}
auto upward(const Series& s, const WideComplex& z) -> Value {
    Total total;
    WideComplex term = one();
    WideComplex power = one();
    const std::int64_t size = size_of(s);
    for (int n = 0; n < kMostTerms; ++n) {
        total.add(term);
        const WideComplex bottom = product_of(s.b, power);
        const WideComplex top = product_of(s.a, power);
        if (top.is_zero()) {
            return total.sum;
        }
        if (bottom.is_zero()) {
            return fail(MathError::domain_error);
        }
        term *= top / bottom * wide_power(-power, s.weight) * z;
        power *= s.q;
        if (!term.defined()) {
            return fail(MathError::overflow);
        }
        if (total.negligible(term) && power.exponent() + size < -4) {
            return total.sum;
        }
    }
    return fail(MathError::not_implemented);
}

}  // namespace

auto bilateral_basic_hypergeometric(std::span<const Complex> a, std::span<const Complex> b, Complex q, Complex z) -> Result<Complex> {
    if (!finite(a) || !finite(b) || !finite(q) || !finite(z) || q == Complex{} || !inside(q) || z == Complex{}) {
        return make_error<Complex>(MathError::domain_error);
    }
    const Series s{wide(a), wide(b), WideComplex{q}, weight_of(a.size(), b.size()) - 1};
    const WideComplex argument{z};
    if (s.weight < 0 || (s.weight == 0 && !inside(z))) {
        return make_error<Complex>(MathError::not_implemented);
    }
    // Downward a parameter 0 takes a factor q^(-n) from its product.
    const auto zeros_a = std::ranges::count(a, Complex{});
    const auto zeros_b = std::ranges::count(b, Complex{});
    const auto product = [](std::span<const WideComplex> v) {
        return std::ranges::fold_left(v, one(), [](const WideComplex& p, const WideComplex& x) { return x.is_zero() ? p : p * x; });
    };
    const bool converges = zeros_b > zeros_a || (zeros_b == zeros_a && (product(s.b) / product(s.a)).norm() < argument.norm());
    if (!converges) {
        return make_error<Complex>(MathError::not_implemented);
    }
    return narrowed(upward(s, argument).and_then([&](const WideComplex& up) {
        return downward(s, argument).and_then([&](const WideComplex& down) {
            Total total;
            total.add(up);
            total.add(down);
            return total.value();
        });
    }));
}

// --- Appell's functions ------------------------------------------------------------------

namespace {

auto appell_domain(std::initializer_list<Complex> parameters, Complex q, Complex x, Complex y) -> bool {
    return std::ranges::all_of(parameters, [](Complex v) { return finite(v); }) && finite(q) && finite(x) && finite(y) && inside(q) && inside(x) &&
           inside(y);
}

// sum over m, n of x^m y^n row(m) column(n) diagonal(m + n), where each factor is a quotient of shifted
// factorials given by its parameters.
struct Quotient {
    std::vector<WideComplex> top;
    std::vector<WideComplex> bottom;
};
struct Double {
    Quotient row;
    Quotient column;
    Quotient diagonal;
};

// The first values of the quotient times z^n, until they are negligible.
class Factors {
public:
    Factors(Quotient f, const WideComplex& q, const WideComplex& z) : f_(std::move(f)), q_(q), z_(z), values_{one()}, power_(one()) {}
    // nullopt: a pole.
    [[nodiscard]] auto at(std::size_t n) -> std::optional<WideComplex> {
        while (values_.size() <= n) {
            const WideComplex bottom = product_of(f_.bottom, power_);
            const WideComplex top = product_of(f_.top, power_) * z_;
            if (bottom.is_zero()) {
                return std::nullopt;
            }
            values_.push_back(values_.back() * top / bottom);
            power_ *= q_;
        }
        return values_[n];
    }

private:
    Quotient f_;
    WideComplex q_;
    WideComplex z_;
    std::vector<WideComplex> values_;
    WideComplex power_;
};

auto double_sum(Double d, const WideComplex& q, const WideComplex& x, const WideComplex& y) -> Value {
    // (q; q)_m and (q; q)_n.
    d.row.bottom.push_back(q);
    d.column.bottom.push_back(q);
    Series all;
    for (const auto& f : {std::cref(d.row), std::cref(d.column), std::cref(d.diagonal)}) {
        all.a.append_range(f.get().top);
        all.b.append_range(f.get().bottom);
    }
    const std::int64_t size = size_of(all);
    Factors row(d.row, q, x);
    Factors column(d.column, q, y);
    Factors diagonal(d.diagonal, q, one());
    Total total;
    // By diagonals m + n = N. Beyond the point where the parameters times q^N are small, the terms fall by
    // about max(|x|, |y|); 150 bits below the largest are enough for a double.
    constexpr std::int64_t kBelow = 150;
    WideComplex power = one();
    std::size_t points = 0;
    for (std::size_t whole = 0;; ++whole) {
        points += whole + 1;
        if (points > static_cast<std::size_t>(kMostTerms)) {
            return fail(MathError::not_implemented);
        }
        const auto common = diagonal.at(whole);
        if (!common) {
            return fail(MathError::domain_error);
        }
        if (common->is_zero()) {
            break;
        }
        std::int64_t largest = WideReal{}.exponent();
        for (std::size_t m = 0; m <= whole; ++m) {
            const std::size_t n = whole - m;
            const auto p = row.at(m);
            const auto r = column.at(n);
            if (!p || !r) {
                return fail(MathError::domain_error);
            }
            const WideComplex term = *p * *r * *common;
            total.add(term);
            largest = std::max(largest, term.exponent());
        }
        power *= q;
        if (largest < total.largest - kBelow && power.exponent() + size < -4) {
            break;
        }
    }
    // The part left out.
    return total.sum.is_zero() || total.sum.exponent() > total.largest - kBelow + kCertain + 20 ? total.value() : fail(MathError::not_implemented);
}

}  // namespace

auto q_appell_1(Complex a, Complex b, Complex b2, Complex c, Complex q, Complex x, Complex y) -> Result<Complex> {
    if (!appell_domain({a, b, b2, c}, q, x, y)) {
        return make_error<Complex>(MathError::domain_error);
    }
    // sum_N (a; q)_N / (c; q)_N g_N, where g_N collects m + n = N. The generating function
    //     G(t) = (bxt, b'yt; q)_inf / (xt, yt; q)_inf
    // satisfies (1 - xt)(1 - yt) G(t) = (1 - bxt)(1 - b'yt) G(qt), a recurrence of two terms.
    const WideComplex base{q};
    const WideComplex sum = WideComplex{x} + WideComplex{y};
    const WideComplex product = WideComplex{x} * WideComplex{y};
    const WideComplex other = WideComplex{b} * WideComplex{x} + WideComplex{b2} * WideComplex{y};
    const WideComplex both = product * WideComplex{b} * WideComplex{b2};
    const Series parameters{{WideComplex{a}, WideComplex{b}, WideComplex{b2}}, {WideComplex{c}}, base, 0};
    const std::int64_t size = size_of(parameters);
    Total total;
    WideComplex before;        // g_(N-1)
    WideComplex g = one();     // g_N
    WideComplex front = one();
    WideComplex power = one();  // q^N
    WideComplex previous;       // q^(N-1)
    for (int n = 0; n < kMostTerms; ++n) {
        total.add(front * g);
        const WideComplex top = one() - WideComplex{a} * power;
        const WideComplex bottom = one() - WideComplex{c} * power;
        if (top.is_zero()) {
            return narrowed(total.value());
        }
        if (bottom.is_zero()) {
            return make_error<Complex>(MathError::domain_error);
        }
        front *= top / bottom;
        const WideComplex next = ((sum - other * power) * g - (product - both * previous) * before) / (one() - power * base);
        before = std::exchange(g, next);
        previous = std::exchange(power, power * base);
        if (total.negligible(front * g) && total.negligible(front * before) && power.exponent() + size < -4) {
            return narrowed(total.value());
        }
    }
    return make_error<Complex>(MathError::not_implemented);
}

auto q_appell_2(Complex a, Complex b, Complex b2, Complex c, Complex c2, Complex q, Complex x, Complex y) -> Result<Complex> {
    if (!appell_domain({a, b, b2, c, c2}, q, x, y)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return narrowed(double_sum({{wide(std::array{b}), wide(std::array{c})}, {wide(std::array{b2}), wide(std::array{c2})}, {wide(std::array{a}), {}}}, WideComplex{q}, WideComplex{x}, WideComplex{y}));
}

auto q_appell_3(Complex a, Complex a2, Complex b, Complex b2, Complex c, Complex q, Complex x, Complex y) -> Result<Complex> {
    if (!appell_domain({a, a2, b, b2, c}, q, x, y)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return narrowed(double_sum({{wide(std::array{a, b}), {}}, {wide(std::array{a2, b2}), {}}, {{}, wide(std::array{c})}}, WideComplex{q}, WideComplex{x}, WideComplex{y}));
}

auto q_appell_4(Complex a, Complex b, Complex c, Complex c2, Complex q, Complex x, Complex y) -> Result<Complex> {
    if (!appell_domain({a, b, c, c2}, q, x, y)) {
        return make_error<Complex>(MathError::domain_error);
    }
    return narrowed(double_sum({{{}, wide(std::array{c})}, {{}, wide(std::array{c2})}, {wide(std::array{a, b}), {}}}, WideComplex{q}, WideComplex{x}, WideComplex{y}));
}

}  // namespace nimblecas
