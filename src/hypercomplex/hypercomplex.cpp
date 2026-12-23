// Hypercomplex numbers: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hypercomplex;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

auto plus(double a, double b) -> double { return a + b; }
auto plus(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto minus(double a, double b) -> double { return a - b; }
auto minus(const BigRational& a, const BigRational& b) -> BigRational { return a.subtract(b); }
auto times(double a, double b) -> double { return a * b; }
auto times(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
auto negated(double a) -> double { return -a; }
auto negated(const BigRational& a) -> BigRational { return a.negate(); }
auto vanishes(double a) -> bool { return a == 0.0; }
auto vanishes(const BigRational& a) -> bool { return a.is_zero(); }
auto scalar_text(double v) -> std::string { return std::format("{}", v); }
auto scalar_text(const BigRational& v) -> std::string { return v.to_string(); }

// Whether a slope that underflowed at x != 0 would be magnified into a wrong derivative.
auto lost(double x, double slope, double factor) -> bool {
    return x != 0.0 && std::abs(slope) < std::numeric_limits<double>::min() &&
           std::abs(factor) > 1.0;
}

auto all_finite(const std::vector<double>& v) -> bool {
    return std::ranges::all_of(v, [](double a) { return std::isfinite(a); });
}

// Appends " + c name" or " - c name" to a sum being written.
auto append_term(std::string& out, std::string text, std::string_view name) -> void {
    const bool negative = text.starts_with('-');
    if (negative) {
        text.erase(0, 1);
    }
    if (!name.empty()) {
        if (text == "1") {
            text.clear();
        } else {
            text += ' ';
        }
    }
    if (out.empty()) {
        out = negative ? "-" : "";
    } else {
        out += negative ? " - " : " + ";
    }
    out += text;
    out += name;
}

}  // namespace

// =============================================================================
// Dual
// =============================================================================

template <HypercomplexScalar S>
auto Dual<S>::make(S value, S derivative) -> Result<Dual> {
    if constexpr (std::same_as<S, double>) {
        if (!std::isfinite(value) || !std::isfinite(derivative)) {
            return make_error<Dual>(MathError::domain_error);
        }
    }
    return Dual{std::move(value), std::move(derivative)};
}

template <HypercomplexScalar S>
auto Dual<S>::constant(S value) -> Result<Dual> {
    return make(std::move(value), S{});
}

template <HypercomplexScalar S>
auto Dual<S>::variable(S value) -> Result<Dual> {
    if constexpr (std::same_as<S, double>) {
        return make(value, 1.0);
    } else {
        return make(std::move(value), BigRational::from_int(1));
    }
}

namespace {

// A computed dual number: parts that left the double range are an overflow.
template <class S>
auto computed(S a, S b) -> Result<Dual<S>> {
    return Dual<S>::make(std::move(a), std::move(b)).transform_error([](MathError) {
        return MathError::overflow;
    });
}

}  // namespace

template <HypercomplexScalar S>
auto Dual<S>::add(const Dual& o) const -> Result<Dual> {
    return computed<S>(plus(a_, o.a_), plus(b_, o.b_));
}

template <HypercomplexScalar S>
auto Dual<S>::subtract(const Dual& o) const -> Result<Dual> {
    return computed<S>(minus(a_, o.a_), minus(b_, o.b_));
}

template <HypercomplexScalar S>
auto Dual<S>::multiply(const Dual& o) const -> Result<Dual> {
    return computed<S>(times(a_, o.a_), plus(times(a_, o.b_), times(b_, o.a_)));
}

template <HypercomplexScalar S>
auto Dual<S>::divide(const Dual& o) const -> Result<Dual> {
    if (vanishes(o.a_)) {
        return make_error<Dual>(MathError::division_by_zero);
    }
    if constexpr (std::same_as<S, double>) {
        // a o.b / o.a, with the division first that does not underflow.
        const double q = a_ / o.a_;
        const double cross = a_ == 0.0 || std::isnormal(q) ? q * o.b_ : a_ * (o.b_ / o.a_);
        return computed<S>(q, (b_ - cross) / o.a_);
    } else {
        const BigRational r = *o.a_.reciprocal();
        const BigRational q = a_.multiply(r);
        return computed<S>(q, b_.subtract(q.multiply(o.b_)).multiply(r));
    }
}

template <HypercomplexScalar S>
auto Dual<S>::reciprocal() const -> Result<Dual> {
    S one{};
    if constexpr (std::same_as<S, double>) {
        one = 1.0;
    } else {
        one = BigRational::from_int(1);
    }
    return Dual{std::move(one), S{}}.divide(*this);
}

template <HypercomplexScalar S>
auto Dual<S>::negate() const -> Dual {
    return Dual{negated(a_), negated(b_)};
}

template <HypercomplexScalar S>
auto Dual<S>::pow(std::int64_t n) const -> Result<Dual> {
    constexpr std::int64_t limit =
        std::same_as<S, double> ? std::int64_t{1} << 53 : std::int64_t{4096};
    if (n > limit || n < -limit) {
        return make_error<Dual>(MathError::not_implemented);
    }
    if (n < 0 && vanishes(a_)) {
        return make_error<Dual>(MathError::division_by_zero);
    }
    if constexpr (std::same_as<S, double>) {
        if (n == 0) {
            return Dual{1.0, 0.0};
        }
        const auto exponent = static_cast<double>(n);
        const double lower = std::pow(a_, exponent - 1.0);
        if (lost(a_, lower, exponent * b_)) {
            return make_error<Dual>(MathError::not_implemented);
        }
        return computed<S>(std::pow(a_, exponent), b_ == 0.0 ? 0.0 : exponent * lower * b_);
    } else {
        if (n == 0) {
            return Dual{BigRational::from_int(1), BigRational{}};
        }
        const auto lower = a_.pow(n - 1);
        // a^(n-1) exists: 0 to a negative power was refused above.
        return Dual{lower->multiply(a_), BigRational::from_int(n).multiply(*lower).multiply(b_)};
    }
}

template <HypercomplexScalar S>
auto Dual<S>::operator==(const Dual& o) const -> bool {
    return a_ == o.a_ && b_ == o.b_;
}

template <HypercomplexScalar S>
auto Dual<S>::to_string() const -> std::string {
    std::string out;
    append_term(out, scalar_text(a_), "");
    append_term(out, scalar_text(b_), "eps");
    return out;
}

namespace {

// f(a) + f'(a) b eps. The slope is not evaluated against b = 0, where f' may be out of range.
auto chain(double a, double value, double slope, double b) -> Result<Dual<double>> {
    if (lost(a, slope, b)) {
        return make_error<Dual<double>>(MathError::not_implemented);
    }
    return computed<double>(value, b == 0.0 ? 0.0 : slope * b);
}

auto outside() -> Result<Dual<double>> {
    return make_error<Dual<double>>(MathError::domain_error);
}

}  // namespace

template <HypercomplexScalar S>
auto Dual<S>::exp() const -> Result<Dual>
    requires std::same_as<S, double>
{
    const double e = std::exp(a_);
    return chain(a_, e, e, b_);
}

template <HypercomplexScalar S>
auto Dual<S>::log() const -> Result<Dual>
    requires std::same_as<S, double>
{
    if (!(a_ > 0.0)) {
        return outside();
    }
    return computed<S>(std::log(a_), b_ / a_);
}

template <HypercomplexScalar S>
auto Dual<S>::sqrt() const -> Result<Dual>
    requires std::same_as<S, double>
{
    if (!(a_ > 0.0)) {
        return outside();
    }
    const double root = std::sqrt(a_);
    return computed<S>(root, b_ / root / 2.0);
}

template <HypercomplexScalar S>
auto Dual<S>::sin() const -> Result<Dual>
    requires std::same_as<S, double>
{
    return chain(a_, std::sin(a_), std::cos(a_), b_);
}

template <HypercomplexScalar S>
auto Dual<S>::cos() const -> Result<Dual>
    requires std::same_as<S, double>
{
    return chain(a_, std::cos(a_), -std::sin(a_), b_);
}

template <HypercomplexScalar S>
auto Dual<S>::tan() const -> Result<Dual>
    requires std::same_as<S, double>
{
    const double c = std::cos(a_);
    return computed<S>(std::tan(a_), b_ / c / c);
}

template <HypercomplexScalar S>
auto Dual<S>::asin() const -> Result<Dual>
    requires std::same_as<S, double>
{
    if (!(std::abs(a_) < 1.0)) {
        return outside();
    }
    return computed<S>(std::asin(a_), b_ / std::sqrt((1.0 - a_) * (1.0 + a_)));
}

template <HypercomplexScalar S>
auto Dual<S>::acos() const -> Result<Dual>
    requires std::same_as<S, double>
{
    if (!(std::abs(a_) < 1.0)) {
        return outside();
    }
    return computed<S>(std::acos(a_), -b_ / std::sqrt((1.0 - a_) * (1.0 + a_)));
}

template <HypercomplexScalar S>
auto Dual<S>::atan() const -> Result<Dual>
    requires std::same_as<S, double>
{
    const double h = std::hypot(1.0, a_);
    return computed<S>(std::atan(a_), b_ / h / h);
}

template <HypercomplexScalar S>
auto Dual<S>::sinh() const -> Result<Dual>
    requires std::same_as<S, double>
{
    return chain(a_, std::sinh(a_), std::cosh(a_), b_);
}

template <HypercomplexScalar S>
auto Dual<S>::cosh() const -> Result<Dual>
    requires std::same_as<S, double>
{
    return chain(a_, std::cosh(a_), std::sinh(a_), b_);
}

template <HypercomplexScalar S>
auto Dual<S>::tanh() const -> Result<Dual>
    requires std::same_as<S, double>
{
    const double c = std::cosh(a_);
    return computed<S>(std::tanh(a_), b_ / c / c);
}

template class Dual<double>;
template class Dual<BigRational>;

auto derivative(const std::function<Result<Dual<double>>(const Dual<double>&)>& f, double x)
    -> Result<Dual<double>> {
    const auto at = Dual<double>::variable(x);
    if (!at) {
        return at;
    }
    return f(*at);
}

// =============================================================================
// SplitComplex
// =============================================================================

auto SplitComplex::make(BigRational a, BigRational b) -> SplitComplex {
    SplitComplex z;
    z.a_ = std::move(a);
    z.b_ = std::move(b);
    return z;
}

auto SplitComplex::from_null_components(const BigRational& p, const BigRational& m)
    -> SplitComplex {
    const BigRational half = *BigRational::from_int(2).reciprocal();
    return make(p.add(m).multiply(half), p.subtract(m).multiply(half));
}

auto SplitComplex::add(const SplitComplex& o) const -> SplitComplex {
    return make(a_.add(o.a_), b_.add(o.b_));
}

auto SplitComplex::subtract(const SplitComplex& o) const -> SplitComplex {
    return make(a_.subtract(o.a_), b_.subtract(o.b_));
}

auto SplitComplex::multiply(const SplitComplex& o) const -> SplitComplex {
    return make(a_.multiply(o.a_).add(b_.multiply(o.b_)),
                a_.multiply(o.b_).add(b_.multiply(o.a_)));
}

auto SplitComplex::negate() const -> SplitComplex { return make(a_.negate(), b_.negate()); }

auto SplitComplex::conjugate() const -> SplitComplex { return make(a_, b_.negate()); }

auto SplitComplex::modulus() const -> BigRational {
    return a_.multiply(a_).subtract(b_.multiply(b_));
}

auto SplitComplex::null_components() const -> std::pair<BigRational, BigRational> {
    return {a_.add(b_), a_.subtract(b_)};
}

auto SplitComplex::reciprocal() const -> Result<SplitComplex> {
    const auto r = modulus().reciprocal();
    if (!r) {
        return make_error<SplitComplex>(r.error());
    }
    return make(a_.multiply(*r), b_.multiply(*r).negate());
}

auto SplitComplex::divide(const SplitComplex& o) const -> Result<SplitComplex> {
    return o.reciprocal().transform([this](const SplitComplex& i) { return multiply(i); });
}

auto SplitComplex::to_string() const -> std::string {
    std::string out;
    append_term(out, a_.to_string(), "");
    append_term(out, b_.to_string(), "j");
    return out;
}

// =============================================================================
// Multicomplex
// =============================================================================

namespace {

// e_s e_t = (-1)^|s and t| e_(s xor t).
template <class S>
auto convolve(const std::vector<S>& a, const std::vector<S>& b) -> std::vector<S> {
    std::vector<S> out(a.size());
    for (std::size_t s = 0; s < a.size(); ++s) {
        // Doubles are not skipped: 0 times an overflowed factor must stay visible as NaN.
        if constexpr (std::same_as<S, BigRational>) {
            if (a[s].is_zero()) {
                continue;
            }
        }
        for (std::size_t t = 0; t < b.size(); ++t) {
            const std::size_t at = s ^ t;
            const S term = times(a[s], b[t]);
            out[at] = std::popcount(s & t) % 2 == 0 ? plus(out[at], term) : minus(out[at], term);
        }
    }
    return out;
}

// The sum (-1)^|m and t| v_m over m, for every t.
template <class S>
auto walsh(std::vector<S> v) -> std::vector<S> {
    for (std::size_t half = 1; half < v.size(); half *= 2) {
        for (std::size_t i = 0; i < v.size(); ++i) {
            if ((i & half) != 0) {
                continue;
            }
            const std::size_t j = i | half;
            S low = plus(v[i], v[j]);
            v[j] = minus(v[i], v[j]);
            v[i] = std::move(low);
        }
    }
    return v;
}

// (re, im) times i^k.
template <class S>
auto turned(ComplexPair<S> z, int k) -> ComplexPair<S> {
    switch (k & 3) {
        case 1:
            return {negated(z.im), z.re};
        case 2:
            return {negated(z.re), negated(z.im)};
        case 3:
            return {z.im, negated(z.re)};
        default:
            return z;
    }
}

// c has 2^n entries, n >= 1; entry (t, b) holds the coefficient of i_t i_1^b.
template <class S>
auto components_of(const std::vector<S>& c) -> std::vector<ComplexPair<S>> {
    const std::size_t half = c.size() / 2;
    std::vector<S> re(half);
    std::vector<S> im(half);
    for (std::size_t t = 0; t < half; ++t) {
        const std::size_t even = 2 * t;
        const std::size_t odd = even | 1U;
        const auto z = turned(ComplexPair<S>{c[even], c[odd]}, std::popcount(t));
        re[t] = z.re;
        im[t] = z.im;
    }
    re = walsh(std::move(re));
    im = walsh(std::move(im));
    std::vector<ComplexPair<S>> out;
    out.reserve(half);
    for (std::size_t m = 0; m < half; ++m) {
        out.push_back({re[m], im[m]});
    }
    return out;
}

template <class S>
auto coefficients_of(const std::vector<ComplexPair<S>>& z) -> std::vector<S> {
    const std::size_t half = z.size();
    std::vector<S> re;
    std::vector<S> im;
    for (const auto& p : z) {
        re.push_back(p.re);
        im.push_back(p.im);
    }
    re = walsh(std::move(re));
    im = walsh(std::move(im));
    S weight{};
    if constexpr (std::same_as<S, double>) {
        weight = 1.0 / static_cast<double>(half);
    } else {
        weight = *BigRational::from_int(static_cast<std::int64_t>(half)).reciprocal();
    }
    std::vector<S> out;
    out.reserve(2 * half);
    for (std::size_t t = 0; t < half; ++t) {
        const auto p = turned(ComplexPair<S>{re[t], im[t]}, 4 - std::popcount(t) % 4);
        out.push_back(times(p.re, weight));
        out.push_back(times(p.im, weight));
    }
    return out;
}

template <class S>
auto halves_of(const std::vector<S>& c) -> std::pair<std::vector<S>, std::vector<S>> {
    const auto middle = c.begin() + static_cast<std::ptrdiff_t>(c.size() / 2);
    return {std::vector<S>(c.begin(), middle), std::vector<S>(middle, c.end())};
}

using Reals = std::vector<double>;

auto joined(Reals a, const Reals& b) -> Reals {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

auto sum_of(Reals a, const Reals& b) -> Reals {
    std::ranges::transform(a, b, a.begin(), std::plus<>{});
    return a;
}

auto difference_of(Reals a, const Reals& b) -> Reals {
    std::ranges::transform(a, b, a.begin(), std::minus<>{});
    return a;
}

enum class Entire : std::uint8_t { exp, sin, cos, sinh, cosh };

// f(a + b i_n) by the addition theorems, down to the reals.
auto entire(Entire f, const Reals& z) -> Reals {
    if (z.size() == 1) {
        const double x = z.front();
        switch (f) {
            case Entire::exp:
                return {std::exp(x)};
            case Entire::sin:
                return {std::sin(x)};
            case Entire::cos:
                return {std::cos(x)};
            case Entire::sinh:
                return {std::sinh(x)};
            case Entire::cosh:
                return {std::cosh(x)};
        }
    }
    const auto [a, b] = halves_of(z);
    const auto of = [](Entire g, const Reals& v) { return entire(g, v); };
    switch (f) {
        case Entire::exp: {
            const Reals e = of(Entire::exp, a);
            return joined(convolve(e, of(Entire::cos, b)), convolve(e, of(Entire::sin, b)));
        }
        case Entire::sin:
            return joined(convolve(of(Entire::sin, a), of(Entire::cosh, b)),
                          convolve(of(Entire::cos, a), of(Entire::sinh, b)));
        case Entire::cos: {
            Reals high = convolve(of(Entire::sin, a), of(Entire::sinh, b));
            std::ranges::transform(high, high.begin(), std::negate<>{});
            return joined(convolve(of(Entire::cos, a), of(Entire::cosh, b)), high);
        }
        case Entire::sinh:
            return joined(convolve(of(Entire::sinh, a), of(Entire::cos, b)),
                          convolve(of(Entire::cosh, a), of(Entire::sin, b)));
        case Entire::cosh:
            return joined(convolve(of(Entire::cosh, a), of(Entire::cos, b)),
                          convolve(of(Entire::sinh, a), of(Entire::sin, b)));
    }
    return z;
}

// Above order 1 the recursion multiplies factors as large as e^|imaginary part|. Past this
// bound one could overflow while another underflows, so the value is refused.
auto beyond_reach(const Reals& z) -> bool {
    double imaginary = 0.0;
    for (std::size_t s = 1; s < z.size(); ++s) {
        imaginary += std::abs(z[s]);
    }
    return z.size() > 2 && !(imaginary <= 300.0);
}

auto finite_or_overflow(Reals c) -> Result<Multicomplex<double>> {
    return Multicomplex<double>::make(std::move(c)).transform_error([](MathError) {
        return MathError::overflow;
    });
}

// 1 / (a + b i_n) = (a - b i_n) / (a^2 + b^2). Unlike the idempotent components, this keeps
// the small coefficients that multicomplex-step differentiation reads.
auto reciprocal_reals(const Reals& z) -> Reals {
    if (z.size() == 1) {
        return {1.0 / z.front()};
    }
    const auto [a, b] = halves_of(z);
    const Reals r = reciprocal_reals(sum_of(convolve(a, a), convolve(b, b)));
    Reals high = convolve(b, r);
    std::ranges::transform(high, high.begin(), std::negate<>{});
    return joined(convolve(a, r), high);
}

}  // namespace

template <HypercomplexScalar S>
auto Multicomplex<S>::make(std::vector<S> coefficients) -> Result<Multicomplex> {
    if (!std::has_single_bit(coefficients.size()) ||
        coefficients.size() > std::size_t{1} << kMaxOrder) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, double>) {
        if (!all_finite(coefficients)) {
            return make_error<Multicomplex>(MathError::domain_error);
        }
    }
    return Multicomplex{std::move(coefficients)};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::scalar(std::size_t order, S value) -> Result<Multicomplex> {
    if (order > kMaxOrder) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    std::vector<S> c(std::size_t{1} << order);
    c.front() = std::move(value);
    return make(std::move(c));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::unit(std::size_t order, std::size_t k) -> Result<Multicomplex> {
    if (order > kMaxOrder || k == 0 || k > order) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    std::vector<S> c(std::size_t{1} << order);
    const std::size_t mask = std::size_t{1} << (k - 1);
    if constexpr (std::same_as<S, double>) {
        c[mask] = 1.0;
    } else {
        c[mask] = BigRational::from_int(1);
    }
    return Multicomplex{std::move(c)};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::join(const Multicomplex& a, const Multicomplex& b) -> Result<Multicomplex> {
    if (a.c_.size() != b.c_.size() || a.order() >= kMaxOrder) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    std::vector<S> c = a.c_;
    c.insert(c.end(), b.c_.begin(), b.c_.end());
    return Multicomplex{std::move(c)};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::from_idempotent_components(const std::vector<ComplexPair<S>>& components)
    -> Result<Multicomplex> {
    if (!std::has_single_bit(components.size()) ||
        components.size() > std::size_t{1} << (kMaxOrder - 1)) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, double>) {
        const bool finite = std::ranges::all_of(components, [](const ComplexPair<S>& z) {
            return std::isfinite(z.re) && std::isfinite(z.im);
        });
        if (!finite) {
            return make_error<Multicomplex>(MathError::domain_error);
        }
        return finite_or_overflow(coefficients_of(components));
    } else {
        return make(coefficients_of(components));
    }
}

template <HypercomplexScalar S>
auto Multicomplex<S>::order() const -> std::size_t {
    return static_cast<std::size_t>(std::countr_zero(c_.size()));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::coefficient(std::size_t mask) const -> Result<S> {
    if (mask >= c_.size()) {
        return make_error<S>(MathError::domain_error);
    }
    return c_[mask];
}

template <HypercomplexScalar S>
auto Multicomplex<S>::split() const -> Result<std::pair<Multicomplex, Multicomplex>> {
    if (c_.size() == 1) {
        return make_error<std::pair<Multicomplex, Multicomplex>>(MathError::domain_error);
    }
    auto [a, b] = halves_of(c_);
    return std::pair{Multicomplex{std::move(a)}, Multicomplex{std::move(b)}};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::idempotent_components() const -> Result<std::vector<ComplexPair<S>>> {
    using Components = std::vector<ComplexPair<S>>;
    if (c_.size() == 1) {
        return make_error<Components>(MathError::domain_error);
    }
    Components z = components_of(c_);
    if constexpr (std::same_as<S, double>) {
        if (!std::ranges::all_of(z, [](const ComplexPair<S>& p) {
                return std::isfinite(p.re) && std::isfinite(p.im);
            })) {
            return make_error<Components>(MathError::overflow);
        }
    }
    return z;
}

template <HypercomplexScalar S>
auto Multicomplex<S>::add(const Multicomplex& o) const -> Result<Multicomplex> {
    if (c_.size() != o.c_.size()) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    std::vector<S> out(c_.size());
    std::ranges::transform(c_, o.c_, out.begin(),
                           [](const S& a, const S& b) { return plus(a, b); });
    return make(std::move(out)).transform_error([](MathError) { return MathError::overflow; });
}

template <HypercomplexScalar S>
auto Multicomplex<S>::subtract(const Multicomplex& o) const -> Result<Multicomplex> {
    return add(o.negate());
}

template <HypercomplexScalar S>
auto Multicomplex<S>::multiply(const Multicomplex& o) const -> Result<Multicomplex> {
    if (c_.size() != o.c_.size()) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    return make(convolve(c_, o.c_)).transform_error([](MathError) { return MathError::overflow; });
}

template <HypercomplexScalar S>
auto Multicomplex<S>::scale(const S& s) const -> Result<Multicomplex> {
    if constexpr (std::same_as<S, double>) {
        if (!std::isfinite(s)) {
            return make_error<Multicomplex>(MathError::domain_error);
        }
    }
    std::vector<S> out(c_.size());
    std::ranges::transform(c_, out.begin(), [&](const S& a) { return times(a, s); });
    return make(std::move(out)).transform_error([](MathError) { return MathError::overflow; });
}

template <HypercomplexScalar S>
auto Multicomplex<S>::negate() const -> Multicomplex {
    std::vector<S> out(c_.size());
    std::ranges::transform(c_, out.begin(), [](const S& a) { return negated(a); });
    return Multicomplex{std::move(out)};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::conjugate(std::size_t k) const -> Result<Multicomplex> {
    if (k == 0 || k > order()) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    const std::size_t bit = std::size_t{1} << (k - 1);
    std::vector<S> out = c_;
    for (std::size_t s = 0; s < out.size(); ++s) {
        if ((s & bit) != 0) {
            out[s] = negated(out[s]);
        }
    }
    return Multicomplex{std::move(out)};
}

template <HypercomplexScalar S>
auto Multicomplex<S>::reciprocal() const -> Result<Multicomplex> {
    if (std::ranges::all_of(c_, [](const S& a) { return vanishes(a); })) {
        return make_error<Multicomplex>(MathError::division_by_zero);
    }
    if constexpr (std::same_as<S, double>) {
        const double largest = std::abs(
            std::ranges::max(c_, {}, [](double v) { return std::abs(v); }));
        int e = 0;
        static_cast<void>(std::frexp(largest, &e));
        Reals u = c_;
        for (double& v : u) {
            v = std::ldexp(v, -e);
        }
        if (u.size() > 1) {
            const bool near = std::ranges::any_of(components_of(u), [](const auto& z) {
                return !(std::hypot(z.re, z.im) > 0x1p-20);
            });
            if (near) {
                return make_error<Multicomplex>(MathError::not_implemented);
            }
        }
        Reals r = reciprocal_reals(u);
        Reals residual = convolve(u, r);
        residual.front() -= 1.0;
        if (!std::ranges::all_of(residual, [](double v) { return std::abs(v) <= 1e-8; })) {
            return make_error<Multicomplex>(MathError::not_implemented);
        }
        for (double& v : r) {
            v = std::ldexp(v, -e);
        }
        return finite_or_overflow(std::move(r));
    } else {
        if (c_.size() == 1) {
            return Multicomplex{{*c_.front().reciprocal()}};
        }
        auto z = components_of(c_);
        for (auto& p : z) {
            const auto r = p.re.multiply(p.re).add(p.im.multiply(p.im)).reciprocal();
            if (!r) {
                return make_error<Multicomplex>(MathError::division_by_zero);
            }
            p = {p.re.multiply(*r), p.im.multiply(*r).negate()};
        }
        return Multicomplex{coefficients_of(z)};
    }
}

template <HypercomplexScalar S>
auto Multicomplex<S>::divide(const Multicomplex& o) const -> Result<Multicomplex> {
    if (c_.size() != o.c_.size()) {
        return make_error<Multicomplex>(MathError::domain_error);
    }
    const auto r = o.reciprocal();
    if (!r) {
        return r;
    }
    return multiply(*r);
}

template <HypercomplexScalar S>
auto Multicomplex<S>::operator==(const Multicomplex& o) const -> bool {
    return c_ == o.c_;
}

template <HypercomplexScalar S>
auto Multicomplex<S>::to_string() const -> std::string {
    std::string out;
    for (std::size_t s = 0; s < c_.size(); ++s) {
        if (vanishes(c_[s])) {
            continue;
        }
        std::string name;
        for (std::size_t k = 0; k < kMaxOrder; ++k) {
            if ((s >> k & 1U) != 0) {
                name += std::format("i{}", k + 1);
            }
        }
        append_term(out, scalar_text(c_[s]), name);
    }
    return out.empty() ? "0" : out;
}

template <HypercomplexScalar S>
auto Multicomplex<S>::exp() const -> Result<Multicomplex>
    requires std::same_as<S, double>
{
    if (beyond_reach(c_)) {
        return make_error<Multicomplex>(MathError::not_implemented);
    }
    // The real coefficient is applied once, at the end, so that it cannot overflow or underflow
    // inside the recursion.
    Reals rest = c_;
    rest.front() = 0.0;
    Reals out = entire(Entire::exp, rest);
    const double half = std::exp(c_.front() / 2.0);
    for (double& v : out) {
        v = v == 0.0 ? 0.0 : v * half * half;
    }
    return finite_or_overflow(std::move(out));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::sin() const -> Result<Multicomplex>
    requires std::same_as<S, double>
{
    if (beyond_reach(c_)) {
        return make_error<Multicomplex>(MathError::not_implemented);
    }
    return finite_or_overflow(entire(Entire::sin, c_));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::cos() const -> Result<Multicomplex>
    requires std::same_as<S, double>
{
    if (beyond_reach(c_)) {
        return make_error<Multicomplex>(MathError::not_implemented);
    }
    return finite_or_overflow(entire(Entire::cos, c_));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::sinh() const -> Result<Multicomplex>
    requires std::same_as<S, double>
{
    if (beyond_reach(c_)) {
        return make_error<Multicomplex>(MathError::not_implemented);
    }
    return finite_or_overflow(entire(Entire::sinh, c_));
}

template <HypercomplexScalar S>
auto Multicomplex<S>::cosh() const -> Result<Multicomplex>
    requires std::same_as<S, double>
{
    if (beyond_reach(c_)) {
        return make_error<Multicomplex>(MathError::not_implemented);
    }
    return finite_or_overflow(entire(Entire::cosh, c_));
}

template class Multicomplex<double>;
template class Multicomplex<BigRational>;

auto multicomplex_derivative(const MulticomplexFunction& f, const std::vector<double>& point,
                             const std::vector<std::size_t>& wrt, StepOptions options)
    -> Result<double> {
    const std::size_t n = wrt.size();
    const double h = options.step;
    const bool usable =
        n >= 1 && n <= Multicomplex<double>::kMaxOrder && h > 0.0 && h <= 1.0 &&
        static_cast<double>(n) * std::log2(h) >= -900.0 &&
        std::ranges::all_of(wrt, [&](std::size_t v) { return v < point.size(); }) &&
        all_finite(point);
    if (!usable) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<Reals> parts(point.size(), Reals(std::size_t{1} << n));
    auto value = point.begin();
    for (Reals& c : parts) {
        c.front() = *value++;
    }
    std::size_t bit = 1;
    for (const std::size_t v : wrt) {
        parts[v][bit] = h;
        bit *= 2;
    }
    std::vector<Multicomplex<double>> arguments;
    for (Reals& c : parts) {
        arguments.push_back(*Multicomplex<double>::make(std::move(c)));
    }
    const auto result = f(arguments);
    if (!result) {
        return make_error<double>(result.error());
    }
    if (result->order() != n) {
        return make_error<double>(MathError::domain_error);
    }
    double d = result->coefficients().back();
    // A zero next to a value too small to carry step^n times itself says nothing.
    const double value_part = std::abs(result->coefficients().front());
    const bool drowned = d == 0.0 && value_part != 0.0 &&
                         value_part * std::pow(h, static_cast<double>(n)) <
                             std::numeric_limits<double>::min();
    if (drowned || (d != 0.0 && !std::isnormal(d))) {
        return make_error<double>(MathError::not_implemented);
    }
    for (std::size_t k = 0; k < n; ++k) {
        d /= h;
    }
    if (!std::isfinite(d)) {
        return make_error<double>(MathError::overflow);
    }
    return d;
}

// =============================================================================
// Multivector
// =============================================================================

namespace {

constexpr std::size_t kMaxPairs = std::size_t{1} << 22;

auto dimension_of(Signature s) -> std::size_t { return s.p + s.q + s.r; }

auto valid(Signature s) -> bool {
    constexpr std::size_t n = Multivector::kMaxDimension;
    return s.p <= n && s.q <= n && s.r <= n && dimension_of(s) <= n;
}

auto full_mask(Signature s) -> std::uint32_t {
    return static_cast<std::uint32_t>((std::uint64_t{1} << dimension_of(s)) - 1);
}

// The sign of sorting the factors of blade a followed by those of blade b.
auto reorder_sign(std::uint32_t a, std::uint32_t b) -> int {
    int swaps = 0;
    for (a >>= 1U; a != 0; a >>= 1U) {
        swaps += std::popcount(a & b);
    }
    return swaps % 2 == 0 ? 1 : -1;
}

// The product of the squares of the generators in `common`: 1, -1 or 0.
auto metric_sign(Signature s, std::uint32_t common) -> int {
    const std::uint64_t above_p = ~((std::uint64_t{1} << s.p) - 1);
    const std::uint64_t above_q = ~((std::uint64_t{1} << (s.p + s.q)) - 1);
    if ((common & above_q) != 0) {
        return 0;
    }
    return std::popcount(common & above_p) % 2 == 0 ? 1 : -1;
}

auto accumulate(Multivector::Terms& terms, std::uint32_t mask, const BigRational& v) -> void {
    if (v.is_zero()) {
        return;
    }
    const auto [at, inserted] = terms.try_emplace(mask, v);
    if (!inserted) {
        at->second = at->second.add(v);
        if (at->second.is_zero()) {
            terms.erase(at);
        }
    }
}

// The bilinear extension of a product of blades; `keep` selects the pairs that contribute.
template <class Keep>
auto bilinear(Signature s, const Multivector::Terms& a, const Multivector::Terms& b, Keep keep)
    -> Result<Multivector> {
    if (a.size() * b.size() > kMaxPairs) {
        return make_error<Multivector>(MathError::not_implemented);
    }
    Multivector::Terms out;
    for (const auto& [ma, va] : a) {
        for (const auto& [mb, vb] : b) {
            const int sign = keep(ma, mb) ? reorder_sign(ma, mb) * metric_sign(s, ma & mb) : 0;
            if (sign != 0) {
                const BigRational v = va.multiply(vb);
                accumulate(out, ma ^ mb, sign > 0 ? v : v.negate());
            }
        }
    }
    return Multivector::make(s, std::move(out));
}

// Negates the terms whose grade k has `odd(k)`.
template <class Odd>
auto signed_by_grade(Multivector::Terms terms, Odd odd) -> Multivector::Terms {
    for (auto& [mask, v] : terms) {
        if (odd(std::popcount(mask))) {
            v = v.negate();
        }
    }
    return terms;
}

}  // namespace

auto Multivector::make(Signature signature, Terms terms) -> Result<Multivector> {
    if (!valid(signature) ||
        (!terms.empty() && terms.rbegin()->first > full_mask(signature))) {
        return make_error<Multivector>(MathError::domain_error);
    }
    std::erase_if(terms, [](const auto& t) { return t.second.is_zero(); });
    return Multivector{signature, std::move(terms)};
}

auto Multivector::scalar(Signature signature, BigRational value) -> Result<Multivector> {
    return make(signature, Terms{{0U, std::move(value)}});
}

auto Multivector::generator(Signature signature, std::size_t k) -> Result<Multivector> {
    if (!valid(signature) || k == 0 || k > dimension_of(signature)) {
        return make_error<Multivector>(MathError::domain_error);
    }
    return make(signature, Terms{{std::uint32_t{1} << (k - 1), BigRational::from_int(1)}});
}

auto Multivector::pseudoscalar(Signature signature) -> Result<Multivector> {
    if (!valid(signature)) {
        return make_error<Multivector>(MathError::domain_error);
    }
    return make(signature, Terms{{full_mask(signature), BigRational::from_int(1)}});
}

auto Multivector::coefficient(std::uint32_t mask) const -> BigRational {
    const auto at = terms_.find(mask);
    return at == terms_.end() ? BigRational{} : at->second;
}

auto Multivector::add(const Multivector& o) const -> Result<Multivector> {
    if (signature_ != o.signature_) {
        return make_error<Multivector>(MathError::domain_error);
    }
    Terms out = terms_;
    for (const auto& [mask, v] : o.terms_) {
        accumulate(out, mask, v);
    }
    return Multivector{signature_, std::move(out)};
}

auto Multivector::subtract(const Multivector& o) const -> Result<Multivector> {
    return add(o.negate());
}

auto Multivector::geometric(const Multivector& o) const -> Result<Multivector> {
    if (signature_ != o.signature_) {
        return make_error<Multivector>(MathError::domain_error);
    }
    return bilinear(signature_, terms_, o.terms_,
                    [](std::uint32_t, std::uint32_t) { return true; });
}

auto Multivector::outer(const Multivector& o) const -> Result<Multivector> {
    if (signature_ != o.signature_) {
        return make_error<Multivector>(MathError::domain_error);
    }
    return bilinear(signature_, terms_, o.terms_,
                    [](std::uint32_t a, std::uint32_t b) { return (a & b) == 0; });
}

auto Multivector::inner(const Multivector& o) const -> Result<Multivector> {
    if (signature_ != o.signature_) {
        return make_error<Multivector>(MathError::domain_error);
    }
    return bilinear(signature_, terms_, o.terms_,
                    [](std::uint32_t a, std::uint32_t b) { return (a & ~b) == 0; });
}

auto Multivector::scale(const BigRational& s) const -> Multivector {
    Terms out;
    for (const auto& [mask, v] : terms_) {
        accumulate(out, mask, v.multiply(s));
    }
    return Multivector{signature_, std::move(out)};
}

auto Multivector::negate() const -> Multivector {
    return Multivector{signature_, signed_by_grade(terms_, [](int) { return true; })};
}

auto Multivector::reverse() const -> Multivector {
    return Multivector{signature_,
                       signed_by_grade(terms_, [](int k) { return (k & 3) == 2 || (k & 3) == 3; })};
}

auto Multivector::grade_involution() const -> Multivector {
    return Multivector{signature_, signed_by_grade(terms_, [](int k) { return (k & 1) != 0; })};
}

auto Multivector::clifford_conjugate() const -> Multivector {
    return Multivector{signature_,
                       signed_by_grade(terms_, [](int k) { return (k & 3) == 1 || (k & 3) == 2; })};
}

auto Multivector::grade(std::size_t k) const -> Multivector {
    Terms out = terms_;
    std::erase_if(out, [k](const auto& t) {
        return static_cast<std::size_t>(std::popcount(t.first)) != k;
    });
    return Multivector{signature_, std::move(out)};
}

auto Multivector::complement() const -> Multivector {
    const std::uint32_t full = full_mask(signature_);
    Terms out;
    for (const auto& [mask, v] : terms_) {
        const std::uint32_t rest = full & ~mask;
        out.emplace(rest, reorder_sign(mask, rest) > 0 ? v : v.negate());
    }
    return Multivector{signature_, std::move(out)};
}

auto Multivector::dual() const -> Result<Multivector> {
    if (signature_.r != 0) {
        return make_error<Multivector>(MathError::domain_error);
    }
    const auto i = pseudoscalar(signature_);
    if (!i) {
        return i;
    }
    const auto inverse_i = i->inverse();
    if (!inverse_i) {
        return inverse_i;
    }
    return inner(*inverse_i);
}

auto Multivector::inverse() const -> Result<Multivector> {
    if (is_zero()) {
        return make_error<Multivector>(MathError::division_by_zero);
    }
    // For X = ~A and then the Clifford conjugate: A X = s != 0 gives A^-1 = X / s, and
    // A X = 0 with X != 0 shows that there is no inverse.
    for (const Multivector& x : {reverse(), clifford_conjugate()}) {
        const auto product = geometric(x);
        if (!product) {
            return product;
        }
        if (product->is_zero()) {
            return make_error<Multivector>(MathError::division_by_zero);
        }
        if (product->terms_.size() == 1 && product->terms_.begin()->first == 0) {
            return x.scale(*product->terms_.begin()->second.reciprocal());
        }
    }
    return make_error<Multivector>(MathError::not_implemented);
}

auto Multivector::to_string() const -> std::string {
    const bool wide = dimension_of(signature_) > 9;
    std::string out;
    for (const auto& [mask, v] : terms_) {
        std::string name;
        for (std::size_t k = 0; k < kMaxDimension; ++k) {
            if ((mask >> k & 1U) != 0) {
                if (wide && !name.empty()) {
                    name += ',';
                }
                name += std::format("{}", k + 1);
            }
        }
        if (!name.empty()) {
            name = wide ? std::format("e({})", name) : "e" + name;
        }
        append_term(out, v.to_string(), name);
    }
    return out.empty() ? "0" : out;
}

}  // namespace nimblecas
