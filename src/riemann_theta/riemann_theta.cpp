// Implementation of nimblecas.riemann_theta.
// @author Olumuyiwa Oluwasanmi

module nimblecas.riemann_theta;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr std::size_t kMostRows = 6;
constexpr double kMostPoints = 200'000.0;
// Terms below exp(-kDepth) = 2^-440 of the largest are left out.
constexpr double kDepth = 305.0;
constexpr std::int64_t kNothing = 380;

// A small square matrix by rows.
template <class T>
class Square {
public:
    explicit Square(std::size_t n) : n_(n), entries_(n * n) {}
    [[nodiscard]] auto row(std::size_t i) -> std::span<T> { return std::span{entries_}.subspan(i * n_, n_); }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const T> { return std::span{entries_}.subspan(i * n_, n_); }

private:
    std::size_t n_;
    std::vector<T> entries_;
};

// v . A . v = sum_i d_i (v_i + sum_{j > i} u_ij v_j)^2, d_i > 0: the bounds of v_i depend on v_j for j > i.
struct Ellipsoid {
    std::vector<double> d;
    Square<double> u;
};
auto ellipsoid_of(const Square<double>& form, std::size_t g) -> std::optional<Ellipsoid> {
    Square<double> a = form;
    Ellipsoid e{std::vector<double>(g), Square<double>(g)};
    for (std::size_t i = 0; i < g; ++i) {
        const double pivot = a.row(i)[i];
        // Below rounding a pivot has no sign.
        if (!(pivot > 1e-14 * form.row(i)[i]) || !(pivot > 0.0)) {
            return std::nullopt;
        }
        e.d[i] = pivot;
        for (std::size_t j = i + 1; j < g; ++j) {
            e.u.row(i)[j] = a.row(i)[j] / pivot;
        }
        for (std::size_t j = i + 1; j < g; ++j) {
            for (std::size_t k = i + 1; k < g; ++k) {
                a.row(j)[k] -= e.u.row(i)[j] * a.row(i)[k];
            }
        }
    }
    return e;
}

// Y x = b for a positive definite Y.
auto solved(Square<WideReal> y, std::vector<WideReal> b) -> std::vector<WideReal> {
    const std::size_t g = b.size();
    for (std::size_t i = 0; i < g; ++i) {
        for (std::size_t j = i + 1; j < g; ++j) {
            const WideReal f = y.row(j)[i] / y.row(i)[i];
            for (std::size_t k = i; k < g; ++k) {
                y.row(j)[k] -= f * y.row(i)[k];
            }
            b[j] -= f * b[i];
        }
    }
    for (std::size_t i = g; i-- > 0;) {
        for (std::size_t k = i + 1; k < g; ++k) {
            b[i] -= y.row(i)[k] * b[k];
        }
        b[i] /= y.row(i)[i];
    }
    return b;
}

struct Problem {
    std::size_t g;
    Square<WideComplex> omega;
    std::vector<WideComplex> z;  // z + beta
    std::vector<WideReal> alpha;
    std::vector<WideReal> peak;  // n + alpha of the largest term: -Y^-1 Im z
    Ellipsoid shape;
};

class Sum {
public:
    explicit Sum(const Problem& p) : p_(p), v_(p.g), from_peak_(p.g) {}

    // False when there are too many points.
    [[nodiscard]] auto run() -> bool { return level(p_.g - 1, kDepth); }
    [[nodiscard]] auto value() const -> WideComplex {
        return sum_.is_zero() || sum_.exponent() < largest_ - kNothing ? WideComplex{} : sum_;
    }

private:
    // The coordinates above i are fixed; `left` is what remains of the depth.
    auto level(std::size_t i, double left) -> bool {
        double shift = 0.0;
        for (std::size_t j = i + 1; j < p_.g; ++j) {
            shift += p_.shape.u.row(i)[j] * from_peak_[j];
        }
        // n runs over the integers near peak - alpha - shift, counted from the nearest one.
        const WideReal middle = p_.peak[i] - p_.alpha[i] - WideReal{shift};
        const WideReal nearest = middle.nearest_integer();
        const double offset = (middle - nearest).to_double();
        const double radius = std::sqrt(left / p_.shape.d[i]);
        const double low = std::ceil(offset - radius);
        const double high = std::floor(offset + radius);
        points_ += std::max(0.0, high - low + 1.0);
        if (!(points_ <= kMostPoints)) {
            return false;
        }
        for (double n = low; n <= high; n += 1.0) {
            v_[i] = nearest + WideReal{n} + p_.alpha[i];
            if (i == 0) {
                line(high - low);
                return true;
            }
            from_peak_[i] = (v_[i] - p_.peak[i]).to_double();
            const double t = n - offset;
            if (!level(i - 1, std::max(0.0, left - p_.shape.d[i] * t * t))) {
                return false;
            }
        }
        return true;
    }

    // The innermost sum, `steps` up from v, by the ratio of neighbours.
    auto line(double steps) -> void {
        const WideComplex turn{WideReal{}, wide_pi()};
        const WideComplex& corner = p_.omega.row(0).front();
        // The exponent over pi i is v . Omega . v + 2 v . z; `change` is its growth for v_1 + 1.
        WideComplex form;
        WideComplex change = corner + p_.z.front().scaled(1);
        for (std::size_t i = 0; i < p_.g; ++i) {
            WideComplex inner = p_.z[i].scaled(1);
            for (std::size_t j = 0; j < p_.g; ++j) {
                inner += p_.omega.row(i)[j] * WideComplex{v_[j]};
            }
            form += WideComplex{v_[i]} * inner;
            change += (p_.omega.row(0)[i] * WideComplex{v_[i]}).scaled(1);
        }
        WideComplex term = wide_exp(turn * form);
        WideComplex ratio = wide_exp(turn * change);
        const WideComplex square = wide_exp(turn * corner.scaled(1));
        for (double n = 0.0; n <= steps; n += 1.0) {
            sum_ += term;
            largest_ = std::max(largest_, term.exponent());
            term *= ratio;
            ratio *= square;
        }
    }

    const Problem& p_;
    std::vector<WideReal> v_;         // n + alpha
    std::vector<double> from_peak_;
    WideComplex sum_;
    std::int64_t largest_ = WideReal{}.exponent();
    double points_ = 0.0;
};

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

auto problem_of(std::span<const Complex> z, std::span<const Complex> omega, const ThetaCharacteristic& c) -> Result<Problem> {
    const std::size_t g = z.size();
    const auto real_finite = [](double v) { return std::isfinite(v); };
    if (g == 0 || c.alpha.size() != g || c.beta.size() != g || omega.size() % g != 0 || omega.size() / g != g ||
        !std::ranges::all_of(z, finite) || !std::ranges::all_of(omega, finite) || !std::ranges::all_of(c.alpha, real_finite) ||
        !std::ranges::all_of(c.beta, real_finite)) {
        return make_error<Problem>(MathError::domain_error);
    }
    Square<Complex> given(g);
    Square<double> form(g);
    for (std::size_t i = 0; i < g; ++i) {
        std::ranges::copy(omega.subspan(i * g, g), given.row(i).begin());
    }
    for (std::size_t i = 0; i < g; ++i) {
        for (std::size_t j = 0; j < g; ++j) {
            if (given.row(i)[j] != given.row(j)[i]) {
                return make_error<Problem>(MathError::domain_error);
            }
            form.row(i)[j] = std::numbers::pi * given.row(i)[j].imag();
        }
    }
    auto shape = ellipsoid_of(form, g);
    if (!shape) {
        return make_error<Problem>(MathError::domain_error);
    }
    const auto large = [](Complex v) { return std::abs(v) > 1e12; };
    if (g > kMostRows || std::ranges::any_of(z, large) || std::ranges::any_of(omega, large) || std::ranges::any_of(c.alpha, large) ||
        std::ranges::any_of(c.beta, large)) {
        return make_error<Problem>(MathError::not_implemented);
    }
    Problem p{g, Square<WideComplex>(g), {}, {}, {}, std::move(*shape)};
    Square<WideReal> imaginary(g);
    std::vector<WideReal> right;
    for (std::size_t i = 0; i < g; ++i) {
        std::ranges::transform(given.row(i), p.omega.row(i).begin(), [](Complex v) { return WideComplex{v}; });
        std::ranges::transform(given.row(i), imaginary.row(i).begin(), [](Complex v) { return WideReal{v.imag()}; });
        p.z.push_back(WideComplex{z[i]} + WideComplex{c.beta[i]});
        p.alpha.emplace_back(c.alpha[i]);
        right.emplace_back(-z[i].imag());
    }
    p.peak = solved(imaginary, right);
    return p;
}

auto value(const Problem& p, bool scaled) -> Result<Complex> {
    Sum sum(p);
    if (!sum.run()) {
        return make_error<Complex>(MathError::not_implemented);
    }
    WideComplex v = sum.value();
    if (scaled) {
        // -pi Im z . Y^-1 . Im z = pi Im z . peak.
        const WideReal exponent = std::ranges::fold_left(std::views::zip(p.z, p.peak), WideReal{}, [](const WideReal& s, const auto& e) {
            return s + std::get<0>(e).im * std::get<1>(e);
        });
        v *= WideComplex{wide_exp(exponent * wide_pi())};
    }
    return v.defined() ? v.rounded() : make_error<Complex>(MathError::overflow);
}

auto no_characteristic(std::size_t g) -> ThetaCharacteristic { return {std::vector<double>(g), std::vector<double>(g)}; }

}  // namespace

auto riemann_theta(std::span<const Complex> z, std::span<const Complex> omega, const ThetaCharacteristic& characteristic)
    -> Result<Complex> {
    return problem_of(z, omega, characteristic).and_then([](const Problem& p) { return value(p, false); });
}

auto riemann_theta(std::span<const Complex> z, std::span<const Complex> omega) -> Result<Complex> {
    return riemann_theta(z, omega, no_characteristic(z.size()));
}

auto scaled_riemann_theta(std::span<const Complex> z, std::span<const Complex> omega) -> Result<Complex> {
    return problem_of(z, omega, no_characteristic(z.size())).and_then([](const Problem& p) { return value(p, true); });
}

}  // namespace nimblecas
