// Quaternions, rotations and octonions: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quaternion;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using Four = std::array<double, 4>;
using Exact = std::array<BigRational, 4>;

constexpr double kMaxPhase = 1048576.0;  // 2^20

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

template <class Range>
auto all_finite(const Range& r) -> bool {
    return std::ranges::all_of(r, [](double v) { return std::isfinite(v); });
}

template <class S>
auto hamilton(const std::array<S, 4>& a, const std::array<S, 4>& b) -> std::array<S, 4> {
    const auto& [p, q, r, s] = a;
    const auto& [w, x, y, z] = b;
    return {minus(minus(minus(times(p, w), times(q, x)), times(r, y)), times(s, z)),
            minus(plus(plus(times(p, x), times(q, w)), times(r, z)), times(s, y)),
            plus(plus(minus(times(p, y), times(q, z)), times(r, w)), times(s, x)),
            plus(minus(plus(times(p, z), times(q, y)), times(r, x)), times(s, w))};
}

// The binary exponent of the largest component: max < 2^e, and 0 for a zero quaternion.
auto exponent_of(const Four& a) -> int {
    int e = 0;
    const double largest = std::ranges::max(a, {}, [](double v) { return std::abs(v); });
    static_cast<void>(std::frexp(largest, &e));
    return e;
}

auto shifted(Four a, int e) -> Four {
    for (double& v : a) {
        v = std::ldexp(v, e);
    }
    return a;
}

// a b = value * 2^exponent, with no overflow and no harmful underflow on the way. The operands
// are rescaled only when the product is near an end of the range, so that a moderate factor such
// as 1 does not lose the small components of the other.
struct Scaled {
    Four value;
    int exponent;
};

auto product(const Four& a, const Four& b) -> Scaled {
    const int ea = exponent_of(a);
    const int eb = exponent_of(b);
    if (ea + eb > -900 && ea + eb < 1000) {
        return {hamilton(a, b), 0};
    }
    return {hamilton(shifted(a, -ea), shifted(b, -eb)), ea + eb};
}

auto squares(const Four& a) -> double {
    return a[0] * a[0] + a[1] * a[1] + a[2] * a[2] + a[3] * a[3];
}

// |a| as mantissa * 2^exponent, which cannot overflow.
auto split_norm(const Four& a) -> std::pair<double, int> {
    const int e = exponent_of(a);
    return {std::sqrt(squares(shifted(a, -e))), e};
}

// The components of a / |a|; `a` must not be zero.
auto unit_of(const Four& a) -> Four {
    Four u = shifted(a, -exponent_of(a));
    const double n = std::sqrt(squares(u));
    for (double& v : u) {
        v /= n;
    }
    return u;
}

// The inverse of d as conj(u) / |u|^2 * 2^-e, with u = d * 2^-e of moderate size.
struct Reciprocal {
    Four conjugate;
    double square;
    int exponent;
};

auto reciprocal_of(const Four& d) -> Reciprocal {
    const int e = exponent_of(d);
    const Four u = shifted(d, -e);
    return {{u[0], -u[1], -u[2], -u[3]}, squares(u), e};
}

auto finish(Scaled s, double divisor, int extra) -> Result<Four> {
    for (double& v : s.value) {
        v = std::ldexp(v / divisor, s.exponent + extra);
    }
    if (!all_finite(s.value)) {
        return make_error<Four>(MathError::overflow);
    }
    return s.value;
}

auto exact_norm_squared(const Exact& a) -> BigRational {
    BigRational sum;
    for (const BigRational& v : a) {
        sum = sum.add(v.multiply(v));
    }
    return sum;
}

auto exact_inverse(const Exact& a) -> Result<Exact> {
    const BigRational n = exact_norm_squared(a);
    if (n.is_zero()) {
        return make_error<Exact>(MathError::division_by_zero);
    }
    const BigRational r = *n.reciprocal();
    return Exact{a[0].multiply(r), a[1].multiply(r).negate(), a[2].multiply(r).negate(),
                 a[3].multiply(r).negate()};
}

// d^-1 q when `left`, else q d^-1.
auto quotient(const Four& q, const Four& d, bool left) -> Result<Four> {
    if (std::ranges::all_of(d, [](double v) { return v == 0.0; })) {
        return make_error<Four>(MathError::division_by_zero);
    }
    const Reciprocal r = reciprocal_of(d);
    const Scaled p = left ? product(r.conjugate, q) : product(q, r.conjugate);
    return finish(p, r.square, -r.exponent);
}

auto quotient(const Exact& q, const Exact& d, bool left) -> Result<Exact> {
    const auto inverse = exact_inverse(d);
    if (!inverse) {
        return make_error<Exact>(inverse.error());
    }
    return left ? hamilton(*inverse, q) : hamilton(q, *inverse);
}

auto scalar_text(double v) -> std::string { return std::format("{}", v); }
auto scalar_text(const BigRational& v) -> std::string { return v.to_string(); }

// "c0 + c1 u1 - ...": zero terms left out, a coefficient of +-1 written as the unit alone.
template <class S, std::size_t N>
auto sum_text(const std::array<S, N>& c, const std::array<std::string_view, N>& units)
    -> std::string {
    std::string out;
    auto unit = units.begin();
    for (const S& value : c) {
        const std::string_view name = *unit++;
        if (vanishes(value)) {
            continue;
        }
        std::string text = scalar_text(value);
        const bool negative = text.starts_with('-');
        if (negative) {
            text.erase(0, 1);
        }
        if (!name.empty() && text == "1") {
            text.clear();
        }
        if (out.empty()) {
            out = negative ? "-" : "";
        } else {
            out += negative ? " - " : " + ";
        }
        out += text;
        out += name;
    }
    return out.empty() ? "0" : out;
}

// The sign of a . b for the components as given: rounding the four products or normalizing
// first could turn a zero, or a nearly cancelled sum, into either sign.
auto negative_dot(const Four& a, const Four& b) -> bool {
    const Four u = unit_of(a);
    const Four v = unit_of(b);
    const double rounded = u[0] * v[0] + u[1] * v[1] + u[2] * v[2] + u[3] * v[3];
    if (std::abs(rounded) > 1e-12) {
        return rounded < 0.0;
    }
    // Each product is an integer times a power of two; add them at the lowest power.
    constexpr int lowest = -2 * (1074 + 53);
    BigInt sum;
    auto other = b.begin();
    for (const double value : a) {
        int ea = 0;
        int eb = 0;
        const auto ma = static_cast<std::int64_t>(std::ldexp(std::frexp(value, &ea), 53));
        const auto mb = static_cast<std::int64_t>(std::ldexp(std::frexp(*other++, &eb), 53));
        if (ma != 0 && mb != 0) {
            const int shift = ea + eb - 106 - lowest;
            sum = sum.add(BigInt::from_i64(ma)
                              .multiply(BigInt::from_i64(mb))
                              .multiply(BigInt::from_u64(2).pow(static_cast<std::uint64_t>(shift))));
        }
    }
    return sum.is_negative();
}

auto wrapped(double angle) -> double {
    constexpr double pi = std::numbers::pi;
    if (angle > pi) {
        return angle - 2.0 * pi;
    }
    return angle <= -pi ? angle + 2.0 * pi : angle;
}

auto transpose_times_minus_identity(const RotationMatrix& r) -> double {
    double worst = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            double sum = 0.0;
            for (const auto& row : r) {
                sum += row[i] * row[j];
            }
            worst = std::max(worst, std::abs(sum - (i == j ? 1.0 : 0.0)));
        }
    }
    return worst;
}

auto determinant(const RotationMatrix& r) -> double {
    return r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1]) -
           r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0]) +
           r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
}

// The sign with w > 0, or at w = 0 the first nonzero component positive.
auto canonical(Four q) -> Four {
    const auto first = std::ranges::find_if(q, [](double v) { return v != 0.0; });
    if (first != q.end() && *first < 0.0) {
        for (double& v : q) {
            v = -v;
        }
    }
    for (double& v : q) {
        v += 0.0;  // no negative zeros
    }
    return q;
}

}  // namespace

// --- Quaternion: both scalars -------------------------------------------------

template <QuaternionScalar S>
auto Quaternion<S>::make(S w, S x, S y, S z) -> Result<Quaternion> {
    std::array<S, 4> c{std::move(w), std::move(x), std::move(y), std::move(z)};
    if constexpr (std::same_as<S, double>) {
        if (!all_finite(c)) {
            return make_error<Quaternion>(MathError::domain_error);
        }
    }
    return Quaternion{std::move(c)};
}

template <QuaternionScalar S>
auto Quaternion<S>::is_zero() const -> bool {
    return std::ranges::all_of(c_, [](const S& v) { return vanishes(v); });
}

template <QuaternionScalar S>
auto Quaternion<S>::add(const Quaternion& o) const -> Result<Quaternion> {
    return make(plus(c_[0], o.c_[0]), plus(c_[1], o.c_[1]), plus(c_[2], o.c_[2]),
                plus(c_[3], o.c_[3]))
        .transform_error([](MathError) { return MathError::overflow; });
}

template <QuaternionScalar S>
auto Quaternion<S>::subtract(const Quaternion& o) const -> Result<Quaternion> {
    return add(o.negate());
}

template <QuaternionScalar S>
auto Quaternion<S>::multiply(const Quaternion& o) const -> Result<Quaternion> {
    if constexpr (std::same_as<S, double>) {
        return finish(product(c_, o.c_), 1.0, 0).transform([](Four c) { return Quaternion{c}; });
    } else {
        return Quaternion{hamilton(c_, o.c_)};
    }
}

template <QuaternionScalar S>
auto Quaternion<S>::scale(const S& s) const -> Result<Quaternion> {
    if constexpr (std::same_as<S, double>) {
        if (!std::isfinite(s)) {
            return make_error<Quaternion>(MathError::domain_error);
        }
    }
    return make(times(c_[0], s), times(c_[1], s), times(c_[2], s), times(c_[3], s))
        .transform_error([](MathError) { return MathError::overflow; });
}

template <QuaternionScalar S>
auto Quaternion<S>::negate() const -> Quaternion {
    return Quaternion{{negated(c_[0]), negated(c_[1]), negated(c_[2]), negated(c_[3])}};
}

template <QuaternionScalar S>
auto Quaternion<S>::conjugate() const -> Quaternion {
    return Quaternion{{c_[0], negated(c_[1]), negated(c_[2]), negated(c_[3])}};
}

template <QuaternionScalar S>
auto Quaternion<S>::dot(const Quaternion& o) const -> Result<S> {
    if constexpr (std::same_as<S, double>) {
        const int ea = exponent_of(c_);
        const int eb = exponent_of(o.c_);
        const bool moderate = ea + eb > -900 && ea + eb < 1000;
        const Four a = moderate ? c_ : shifted(c_, -ea);
        const Four b = moderate ? o.c_ : shifted(o.c_, -eb);
        double sum = a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
        sum = std::ldexp(sum, moderate ? 0 : ea + eb);
        if (!std::isfinite(sum)) {
            return make_error<S>(MathError::overflow);
        }
        return sum;
    } else {
        S sum;
        for (std::size_t i = 0; i < 4; ++i) {
            sum = sum.add(c_[i].multiply(o.c_[i]));
        }
        return sum;
    }
}

template <QuaternionScalar S>
auto Quaternion<S>::norm_squared() const -> Result<S> {
    return dot(*this);
}

template <QuaternionScalar S>
auto Quaternion<S>::inverse() const -> Result<Quaternion> {
    if constexpr (std::same_as<S, double>) {
        if (is_zero()) {
            return make_error<Quaternion>(MathError::division_by_zero);
        }
        const Reciprocal r = reciprocal_of(c_);
        return finish({r.conjugate, 0}, r.square, -r.exponent).transform([](Four c) {
            return Quaternion{c};
        });
    } else {
        return exact_inverse(c_).transform([](Exact c) { return Quaternion{std::move(c)}; });
    }
}

template <QuaternionScalar S>
auto Quaternion<S>::divide_left(const Quaternion& d) const -> Result<Quaternion> {
    return quotient(c_, d.c_, true).transform([](auto c) { return Quaternion{std::move(c)}; });
}

template <QuaternionScalar S>
auto Quaternion<S>::divide_right(const Quaternion& d) const -> Result<Quaternion> {
    return quotient(c_, d.c_, false).transform([](auto c) { return Quaternion{std::move(c)}; });
}

template <QuaternionScalar S>
auto Quaternion<S>::pow(std::int64_t n) const -> Result<Quaternion> {
    constexpr std::int64_t limit = std::same_as<S, double> ? 1048576 : 4096;
    if (n > limit || n < -limit) {
        return make_error<Quaternion>(MathError::not_implemented);
    }
    Result<Quaternion> base = n < 0 ? inverse() : Result<Quaternion>{*this};
    std::array<S, 4> one{};
    if constexpr (std::same_as<S, double>) {
        one[0] = 1.0;
    } else {
        one[0] = BigRational::from_int(1);
    }
    Result<Quaternion> out = Quaternion{std::move(one)};
    for (std::int64_t k = n < 0 ? -n : n; k > 0 && base && out; k /= 2) {
        if (k % 2 != 0) {
            out = out->multiply(*base);
        }
        if (k > 1) {
            base = base->multiply(*base);
        }
    }
    return base ? out : base;
}

template <QuaternionScalar S>
auto Quaternion<S>::operator==(const Quaternion& o) const -> bool {
    return c_ == o.c_;
}

template <QuaternionScalar S>
auto Quaternion<S>::to_string() const -> std::string {
    return sum_text(c_, std::array<std::string_view, 4>{"", "i", "j", "k"});
}

// --- Quaternion: double only ---------------------------------------------------

template <QuaternionScalar S>
auto Quaternion<S>::norm() const -> Result<double>
    requires std::same_as<S, double>
{
    const auto [m, e] = split_norm(c_);
    const double n = std::ldexp(m, e);
    if (!std::isfinite(n)) {
        return make_error<double>(MathError::overflow);
    }
    return n;
}

template <QuaternionScalar S>
auto Quaternion<S>::normalized() const -> Result<Quaternion>
    requires std::same_as<S, double>
{
    if (is_zero()) {
        return make_error<Quaternion>(MathError::division_by_zero);
    }
    return Quaternion{unit_of(c_)};
}

template <QuaternionScalar S>
auto Quaternion<S>::exp() const -> Result<Quaternion>
    requires std::same_as<S, double>
{
    const Four v{0.0, c_[1], c_[2], c_[3]};
    const auto [m, e] = split_norm(v);
    const double r = std::ldexp(m, e);
    const auto nonzero = std::ranges::count_if(v, [](double a) { return a != 0.0; });
    if (nonzero > 1 && !(r <= kMaxPhase)) {
        return make_error<Quaternion>(MathError::not_implemented);
    }
    const double cosine = std::cos(r);
    const double ratio = r == 0.0 ? 1.0 : std::sin(r) / r;
    // e^w can overflow while its product with a small cosine or component does not.
    const double half = std::exp(c_[0] / 2.0);
    const auto grown = [half](double a) { return a == 0.0 ? 0.0 : a * half * half; };
    const Four out{grown(cosine), grown(v[1] * ratio), grown(v[2] * ratio), grown(v[3] * ratio)};
    if (!all_finite(out)) {
        return make_error<Quaternion>(MathError::overflow);
    }
    return Quaternion{out};
}

template <QuaternionScalar S>
auto Quaternion<S>::log() const -> Result<Quaternion>
    requires std::same_as<S, double>
{
    if (is_zero()) {
        return make_error<Quaternion>(MathError::domain_error);
    }
    const auto [m, e] = split_norm(c_);
    const double ln = std::log(m) + e * std::numbers::ln2;
    const Four v{0.0, c_[1], c_[2], c_[3]};
    if (v == Four{}) {
        return Quaternion{{ln, c_[0] < 0.0 ? std::numbers::pi : 0.0, 0.0, 0.0}};
    }
    const Four direction = unit_of(v);
    const auto [vm, ve] = split_norm(v);
    // Both arguments on one scale; a far smaller |v| underflows to the correct limit 0 or pi.
    const double angle = std::atan2(std::ldexp(vm, ve - e), std::ldexp(c_[0], -e));
    return Quaternion{{ln, direction[1] * angle, direction[2] * angle, direction[3] * angle}};
}

template <QuaternionScalar S>
auto Quaternion<S>::power(double t) const -> Result<Quaternion>
    requires std::same_as<S, double>
{
    if (!std::isfinite(t)) {
        return make_error<Quaternion>(MathError::domain_error);
    }
    if (t == 0.0) {
        return Quaternion{{1.0, 0.0, 0.0, 0.0}};
    }
    if (is_zero()) {
        if (t < 0.0) {
            return make_error<Quaternion>(MathError::division_by_zero);
        }
        return Quaternion{};
    }
    const auto l = log();
    const auto scaled = l->scale(t);
    if (!scaled) {
        return scaled;
    }
    // The angle is t times a rounded one, so a large t leaves no correct digit in its cosine.
    if (std::hypot(scaled->x(), scaled->y(), scaled->z()) > kMaxPhase) {
        return make_error<Quaternion>(MathError::not_implemented);
    }
    return scaled->exp();
}

template <QuaternionScalar S>
auto Quaternion<S>::to_rotation_matrix() const -> Result<RotationMatrix>
    requires std::same_as<S, double>
{
    if (is_zero()) {
        return make_error<RotationMatrix>(MathError::division_by_zero);
    }
    const auto [w, x, y, z] = unit_of(c_);
    return RotationMatrix{{{1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z),
                            2.0 * (x * z + w * y)},
                           {2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z),
                            2.0 * (y * z - w * x)},
                           {2.0 * (x * z - w * y), 2.0 * (y * z + w * x),
                            1.0 - 2.0 * (x * x + y * y)}}};
}

template <QuaternionScalar S>
auto Quaternion<S>::rotate(const Vector3& v) const -> Result<Vector3>
    requires std::same_as<S, double>
{
    if (!all_finite(v)) {
        return make_error<Vector3>(MathError::domain_error);
    }
    const auto r = to_rotation_matrix();
    if (!r) {
        return make_error<Vector3>(r.error());
    }
    const Four wide{0.0, v[0], v[1], v[2]};
    const int e = exponent_of(wide);
    const Four u = shifted(wide, -e);
    Vector3 out{};
    auto target = out.begin();
    for (const auto& row : *r) {
        *target++ = std::ldexp(row[0] * u[1] + row[1] * u[2] + row[2] * u[3], e);
    }
    if (!all_finite(out)) {
        return make_error<Vector3>(MathError::overflow);
    }
    return out;
}

template <QuaternionScalar S>
auto Quaternion<S>::from_rotation_matrix(const RotationMatrix& r) -> Result<Quaternion>
    requires std::same_as<S, double>
{
    const bool bounded = std::ranges::all_of(r, [](const auto& row) {
        return std::ranges::all_of(row, [](double a) { return std::abs(a) <= 2.0; });
    });
    if (!bounded || !(transpose_times_minus_identity(r) <= 1e-8) || !(determinant(r) > 0.0)) {
        return make_error<Quaternion>(MathError::domain_error);
    }
    // Shepperd: take the square root of the largest of 4w^2, 4x^2, 4y^2, 4z^2, and divide the
    // other three out of it.
    const double trace = r[0][0] + r[1][1] + r[2][2];
    Four q{};
    if (trace >= r[0][0] && trace >= r[1][1] && trace >= r[2][2]) {
        const double s = 2.0 * std::sqrt(1.0 + trace);
        q = {s / 4.0, (r[2][1] - r[1][2]) / s, (r[0][2] - r[2][0]) / s, (r[1][0] - r[0][1]) / s};
    } else if (r[0][0] >= r[1][1] && r[0][0] >= r[2][2]) {
        const double s = 2.0 * std::sqrt(1.0 + r[0][0] - r[1][1] - r[2][2]);
        q = {(r[2][1] - r[1][2]) / s, s / 4.0, (r[0][1] + r[1][0]) / s, (r[0][2] + r[2][0]) / s};
    } else if (r[1][1] >= r[2][2]) {
        const double s = 2.0 * std::sqrt(1.0 - r[0][0] + r[1][1] - r[2][2]);
        q = {(r[0][2] - r[2][0]) / s, (r[0][1] + r[1][0]) / s, s / 4.0, (r[1][2] + r[2][1]) / s};
    } else {
        const double s = 2.0 * std::sqrt(1.0 - r[0][0] - r[1][1] + r[2][2]);
        q = {(r[1][0] - r[0][1]) / s, (r[0][2] + r[2][0]) / s, (r[1][2] + r[2][1]) / s, s / 4.0};
    }
    return Quaternion{canonical(unit_of(q))};
}

template <QuaternionScalar S>
auto Quaternion<S>::from_axis_angle(const Vector3& axis, double angle) -> Result<Quaternion>
    requires std::same_as<S, double>
{
    const Four v{0.0, axis[0], axis[1], axis[2]};
    if (!all_finite(v) || !std::isfinite(angle) || v == Four{}) {
        return make_error<Quaternion>(MathError::domain_error);
    }
    const Four u = unit_of(v);
    const double sine = std::sin(angle / 2.0);
    return Quaternion{{std::cos(angle / 2.0), u[1] * sine, u[2] * sine, u[3] * sine}};
}

template <QuaternionScalar S>
auto Quaternion<S>::to_axis_angle() const -> Result<AxisAngle>
    requires std::same_as<S, double>
{
    if (is_zero()) {
        return make_error<AxisAngle>(MathError::division_by_zero);
    }
    const Four q = canonical(unit_of(c_));
    const Four v{0.0, q[1], q[2], q[3]};
    if (v == Four{}) {
        return AxisAngle{{1.0, 0.0, 0.0}, 0.0};
    }
    const auto [m, e] = split_norm(v);
    const Four u = unit_of(v);
    return AxisAngle{{u[1], u[2], u[3]}, 2.0 * std::atan2(std::ldexp(m, e), q[0])};
}

template <QuaternionScalar S>
auto Quaternion<S>::from_euler(const EulerAngles& a) -> Result<Quaternion>
    requires std::same_as<S, double>
{
    if (!std::isfinite(a.yaw) || !std::isfinite(a.pitch) || !std::isfinite(a.roll)) {
        return make_error<Quaternion>(MathError::domain_error);
    }
    const Four z{std::cos(a.yaw / 2.0), 0.0, 0.0, std::sin(a.yaw / 2.0)};
    const Four y{std::cos(a.pitch / 2.0), 0.0, std::sin(a.pitch / 2.0), 0.0};
    const Four x{std::cos(a.roll / 2.0), std::sin(a.roll / 2.0), 0.0, 0.0};
    return Quaternion{hamilton(hamilton(z, y), x)};
}

template <QuaternionScalar S>
auto Quaternion<S>::to_euler() const -> Result<EulerAngles>
    requires std::same_as<S, double>
{
    if (is_zero()) {
        return make_error<EulerAngles>(MathError::division_by_zero);
    }
    // With c, s = cos, sin of pitch/2: (w+y, x-z) has length c+s and angle (roll-yaw)/2,
    // (w-y, x+z) has length c-s and angle (roll+yaw)/2. Unlike the matrix formulas this stays
    // accurate as the pitch approaches +-pi/2 (Bernardes and Viollet, 2022).
    const auto [w, x, y, z] = unit_of(c_);
    const double plus_length = std::hypot(w + y, x - z);
    const double minus_length = std::hypot(w - y, x + z);
    const double difference = std::atan2(x - z, w + y);
    const double sum = std::atan2(x + z, w - y);
    EulerAngles out;
    out.pitch = 2.0 * std::atan2(plus_length, minus_length) - std::numbers::pi / 2.0;
    constexpr double lock = 1e-12;
    if (minus_length <= lock) {
        out.yaw = wrapped(-2.0 * difference);
        out.gimbal_lock = true;
    } else if (plus_length <= lock) {
        out.yaw = wrapped(2.0 * sum);
        out.gimbal_lock = true;
    } else {
        out.roll = wrapped(sum + difference);
        out.yaw = wrapped(sum - difference);
    }
    return out;
}

auto slerp(const Quaternion<double>& a, const Quaternion<double>& b, double t)
    -> Result<Quaternion<double>> {
    if (!(t >= 0.0 && t <= 1.0)) {
        return make_error<Quaternion<double>>(MathError::domain_error);
    }
    if (a.is_zero() || b.is_zero()) {
        return make_error<Quaternion<double>>(MathError::division_by_zero);
    }
    const Four p = unit_of(a.components());
    Four q = unit_of(b.components());
    if (negative_dot(a.components(), b.components())) {
        for (double& v : q) {
            v = -v;
        }
    }
    Four apart{};
    Four together{};
    for (std::size_t i = 0; i < 4; ++i) {
        apart[i] = p[i] - q[i];
        together[i] = p[i] + q[i];
    }
    // Accurate for small angles, where acos of the dot product is not.
    const double angle =
        2.0 * std::atan2(std::sqrt(squares(apart)), std::sqrt(squares(together)));
    double from = 1.0 - t;
    double to = t;
    if (angle > 1e-8) {
        from = std::sin((1.0 - t) * angle) / std::sin(angle);
        to = std::sin(t * angle) / std::sin(angle);
    }
    Four out{};
    for (std::size_t i = 0; i < 4; ++i) {
        out[i] = from * p[i] + to * q[i];
    }
    const Four u = unit_of(out);
    return Quaternion<double>::make(u[0], u[1], u[2], u[3]);
}

template class Quaternion<double>;
template class Quaternion<BigRational>;

// --- Octonion --------------------------------------------------------------------

namespace {

auto conjugated(const Exact& a) -> Exact {
    return {a[0], a[1].negate(), a[2].negate(), a[3].negate()};
}

auto halves(const std::array<BigRational, 8>& c) -> std::pair<Exact, Exact> {
    return {{c[0], c[1], c[2], c[3]}, {c[4], c[5], c[6], c[7]}};
}

}  // namespace

auto Octonion::make(std::array<BigRational, 8> c) -> Octonion {
    Octonion o;
    o.c_ = std::move(c);
    return o;
}

auto Octonion::basis(std::size_t i) -> Result<Octonion> {
    if (i > 7) {
        return make_error<Octonion>(MathError::domain_error);
    }
    Octonion o;
    o.c_[i] = BigRational::from_int(1);
    return o;
}

auto Octonion::is_zero() const -> bool {
    return std::ranges::all_of(c_, [](const BigRational& v) { return v.is_zero(); });
}

auto Octonion::add(const Octonion& o) const -> Octonion {
    Octonion out;
    std::ranges::transform(c_, o.c_, out.c_.begin(),
                           [](const BigRational& a, const BigRational& b) { return a.add(b); });
    return out;
}

auto Octonion::subtract(const Octonion& o) const -> Octonion { return add(o.negate()); }

auto Octonion::multiply(const Octonion& o) const -> Octonion {
    const auto [a, b] = halves(c_);
    const auto [c, d] = halves(o.c_);
    const Exact ac = hamilton(a, c);
    const Exact db = hamilton(conjugated(d), b);
    const Exact da = hamilton(d, a);
    const Exact bc = hamilton(b, conjugated(c));
    return make({ac[0].subtract(db[0]), ac[1].subtract(db[1]), ac[2].subtract(db[2]),
                 ac[3].subtract(db[3]), da[0].add(bc[0]), da[1].add(bc[1]), da[2].add(bc[2]),
                 da[3].add(bc[3])});
}

auto Octonion::scale(const BigRational& s) const -> Octonion {
    Octonion out;
    std::ranges::transform(c_, out.c_.begin(),
                           [&](const BigRational& a) { return a.multiply(s); });
    return out;
}

auto Octonion::negate() const -> Octonion { return scale(BigRational::from_int(-1)); }

auto Octonion::conjugate() const -> Octonion {
    Octonion out = negate();
    out.c_[0] = c_[0];
    return out;
}

auto Octonion::norm_squared() const -> BigRational {
    const auto [a, b] = halves(c_);
    return exact_norm_squared(a).add(exact_norm_squared(b));
}

auto Octonion::inverse() const -> Result<Octonion> {
    const auto r = norm_squared().reciprocal();
    if (!r) {
        return make_error<Octonion>(r.error());
    }
    return conjugate().scale(*r);
}

auto Octonion::divide_left(const Octonion& d) const -> Result<Octonion> {
    return d.inverse().transform([this](const Octonion& i) { return i.multiply(*this); });
}

auto Octonion::divide_right(const Octonion& d) const -> Result<Octonion> {
    return d.inverse().transform([this](const Octonion& i) { return multiply(i); });
}

auto Octonion::to_string() const -> std::string {
    return sum_text(c_, std::array<std::string_view, 8>{"", "e1", "e2", "e3", "e4", "e5", "e6",
                                                       "e7"});
}

}  // namespace nimblecas
