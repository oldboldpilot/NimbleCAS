// NimbleCAS Green functions on products: the heat kernel, eigenfunctions and images of each factor.
// @author Olumuyiwa Oluwasanmi

module nimblecas.product_green;

import std;
import nimblecas.core;
import nimblecas.special;

namespace nimblecas::green {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr int kImages = 4;    // on each side, at the time where the sum over eigenfunctions takes over
constexpr int kSeries = 60;   // eigenfunctions that count after that time

// The kernel on the line and its derivative in s, for the distance z = x - s.
auto gauss(double t, double z) -> double { return std::exp(-z * z / (4.0 * t)) / std::sqrt(4.0 * kPi * t); }
auto gauss_slope(double t, double z) -> double { return z / (2.0 * t) * gauss(t, z); }
auto reflection(EndCondition kind) -> double { return kind == EndCondition::value ? -1.0 : 1.0; }

// With a film at 0 the reflection is gauss(z) (q - 1) for z = x + s: q goes from 2 for short times to 0 for long ones, so that the wall turns from one with
// du/dn = 0 into one with u = 0. From film exp(film z + film^2 t) erfc(xi) = gauss(z) (2 - q) with xi = z / (2 sqrt t) + film sqrt t.
auto film_part(double t, double z, double film) -> double {
    const double root = std::sqrt(t);
    const double xi = z / (2.0 * root) + film * root;
    // 1 - sqrt(pi) xi erfcx(xi), by its series in 1 / xi^2 where it is small.
    double small = 0.0;
    if (xi > 8.0) {
        double term = 1.0;
        for (const int k : std::views::iota(1, 14)) {
            term *= -(2.0 * k - 1.0) / (2.0 * xi * xi);
            small -= term;
        }
    } else {
        small = 1.0 - std::sqrt(kPi) * xi * erfcx(xi).value_or(0.0);
    }
    return xi == 0.0 ? 2.0 : 2.0 * small + z * (1.0 - small) / (root * xi);
}
// All that one end adds to the kernel on the line.
auto from_end(double t, double z, const DomainEnd& end, bool slope) -> double {
    if (end.kind == EndCondition::film) {
        const double q = film_part(t, z, end.film);
        return slope ? end.film * q * gauss(t, z) - gauss_slope(t, z) : (q - 1.0) * gauss(t, z);
    }
    return reflection(end.kind) * (slope ? -gauss_slope(t, z) : gauss(t, z));
}

// The angle a with u ~ sin(k x + a) at an end: tan a = k / film.
auto end_phase(const DomainEnd& end, double k) -> double {
    return end.kind == EndCondition::value ? 0.0 : end.kind == EndCondition::slope ? kPi / 2.0 : std::atan2(k, end.film);
}
auto end_phase_slope(const DomainEnd& end, double k) -> double { return end.kind == EndCondition::film ? end.film / (end.film * end.film + k * k) : 0.0; }

// k L + a(k) + b(k) = (n + 1) pi, where the left side increases.
auto wave_number(const Interval& i, std::size_t n) -> double {
    const double target = static_cast<double>(n + 1) * kPi;
    double low = (target - kPi) / i.length;
    double high = target / i.length;
    double k = low + (high - low) / 2.0;
    for ([[maybe_unused]] const int step : std::views::iota(0, 200)) {
        const double rest = k * i.length + end_phase(i.left, k) + end_phase(i.right, k) - target;
        (rest > 0.0 ? high : low) = k;
        const double next = k - rest / (i.length + end_phase_slope(i.left, k) + end_phase_slope(i.right, k));
        const double chosen = next > low && next < high ? next : low + (high - low) / 2.0;
        if (std::abs(chosen - k) <= 1e-16 * k) {
            break;
        }
        k = chosen;
    }
    return k;
}

auto good_end(const DomainEnd& e) -> bool { return e.kind == EndCondition::value || e.kind == EndCondition::slope || (e.kind == EndCondition::film && e.film > 0.0 && std::isfinite(e.film)); }

}  // namespace

auto require(bool condition, MathError error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }

auto FactorKernel::make(const DomainFactor& factor) -> Result<FactorKernel> {
    const bool good = std::visit([]<class F>(const F& f) {
        if constexpr (std::is_same_v<F, WholeLine>) {
            return true;
        } else if constexpr (std::is_same_v<F, HalfLine>) {
            return good_end(f.end);
        } else if constexpr (std::is_same_v<F, Interval>) {
            return f.length > 0.0 && std::isfinite(f.length) && good_end(f.left) && good_end(f.right);
        } else {
            return f.length > 0.0 && std::isfinite(f.length);
        }
    }, factor);
    return require(good).transform([&] {
        FactorKernel k;
        k.factor_ = factor;
        if (std::holds_alternative<Interval>(factor)) {
            const Interval& i = std::get<Interval>(factor);
            k.film_ = i.left.kind == EndCondition::film || i.right.kind == EndCondition::film;
            k.length_ = i.length;
            k.zero_mode_ = i.left.kind == EndCondition::slope && i.right.kind == EndCondition::slope;
            // The period of the images is 2 L, and the end of the short times is where images and eigenfunctions fall alike. With a film only one reflection is
            // known in closed form, and two are below rounding for shorter times still.
            k.change_ = k.film_ ? i.length * i.length / 150.0 : i.length * i.length / kPi;
        } else if (std::holds_alternative<PeriodicLine>(factor)) {
            k.length_ = std::get<PeriodicLine>(factor).length;
            k.zero_mode_ = true;
            k.change_ = k.length_ * k.length_ / (4.0 * kPi);
        } else if (std::holds_alternative<HalfLine>(factor)) {
            k.film_ = std::get<HalfLine>(factor).end.kind == EndCondition::film;
        }
        return k;
    });
}

auto FactorKernel::contains(double x) const -> bool {
    return std::isfinite(x) && (std::holds_alternative<WholeLine>(factor_) || std::holds_alternative<PeriodicLine>(factor_) || (x >= 0.0 && x <= length_));
}
auto FactorKernel::decay() const -> double {
    return bounded() ? 0.0 : std::holds_alternative<HalfLine>(factor_) && std::get<HalfLine>(factor_).end.kind != EndCondition::slope ? 1.5 : 0.5;
}
auto FactorKernel::distance(double x, double s) const -> double {
    if (!std::holds_alternative<PeriodicLine>(factor_)) {
        return std::abs(x - s);
    }
    return std::abs(std::remainder(x - s, length_));
}

auto FactorKernel::mode(std::size_t n, double x, double s, bool slope) const -> FactorMode {
    if (std::holds_alternative<PeriodicLine>(factor_)) {
        // 1 / L, then 2 / L cos(k (x - s)) for the two waves together.
        const double k = 2.0 * kPi * static_cast<double>(n) / length_;
        const double weight = (n == 0 ? 1.0 : 2.0) / length_;
        return {.eigenvalue = k * k, .product = weight * (slope ? k * std::sin(k * (x - s)) : std::cos(k * (x - s)))};
    }
    const Interval& i = std::get<Interval>(factor_);
    if (zero_mode_ && n == 0) {
        return {.eigenvalue = 0.0, .product = slope ? 0.0 : 1.0 / length_};
    }
    const double k = film_ ? wave_number(i, n) : (static_cast<double>(n + 1) * kPi - end_phase(i.left, 1.0) - end_phase(i.right, 1.0)) / length_;
    const double a = end_phase(i.left, k);
    const double size = length_ / 2.0 - (std::sin(2.0 * (k * length_ + a)) - std::sin(2.0 * a)) / (4.0 * k);
    return {.eigenvalue = k * k, .product = std::sin(k * x + a) * (slope ? k * std::cos(k * s + a) : std::sin(k * s + a)) / size};
}

auto FactorKernel::at(double t, double x, double s, bool slope) const -> FactorValue {
    const auto line = [&](double z) { return slope ? gauss_slope(t, z) : gauss(t, z); };
    if (std::holds_alternative<WholeLine>(factor_)) {
        const double z = x - s;
        const double lasting = slope ? 0.0 : gauss(t, 0.0);
        return {.whole = line(z), .lasting = lasting, .rest = slope ? line(z) : std::expm1(-z * z / (4.0 * t)) * lasting};
    }
    if (std::holds_alternative<HalfLine>(factor_)) {
        const DomainEnd& end = std::get<HalfLine>(factor_).end;
        const double near = x - s;
        const double far = x + s;
        if (end.kind != EndCondition::slope && !slope) {  // without a difference near the wall and for long times
            const double v = -gauss(t, near) * std::expm1(-x * s / t) + (end.kind == EndCondition::film ? film_part(t, far, end.film) * gauss(t, far) : 0.0);
            return {.whole = v, .lasting = 0.0, .rest = v};
        }
        const double v = line(near) + from_end(t, far, end, slope);
        const double lasting = end.kind == EndCondition::slope && !slope ? gauss(t, 0.0) : 0.0;
        return {.whole = v, .lasting = 2.0 * lasting, .rest = lasting > 0.0 ? (std::expm1(-near * near / (4.0 * t)) + std::expm1(-far * far / (4.0 * t))) * lasting : v};
    }
    const double lasting = zero_mode_ && !slope ? 1.0 / length_ : 0.0;
    if (t > change_) {
        double rest = 0.0;
        for (std::size_t n = zero_mode_ ? 1 : 0; n < kSeries; ++n) {
            const FactorMode m = mode(n, x, s, slope);
            const double fall = m.eigenvalue * t;
            if (fall > 750.0) {
                break;
            }
            rest += m.product * std::exp(-fall);
        }
        return {.whole = lasting + rest, .lasting = lasting, .rest = rest};
    }
    double sum = 0.0;
    if (std::holds_alternative<PeriodicLine>(factor_)) {
        const double z = std::remainder(x - s, length_);
        for (const int m : std::views::iota(-kImages, kImages + 1)) {
            sum += line(z - m * length_);
        }
    } else if (film_) {
        // The right end is the left one for the distances from it; the derivative in s changes its sign there.
        const Interval& i = std::get<Interval>(factor_);
        sum = line(x - s) + from_end(t, x + s, i.left, slope) + (slope ? -1.0 : 1.0) * from_end(t, 2.0 * length_ - x - s, i.right, slope);
    } else {
        const Interval& i = std::get<Interval>(factor_);
        const double a = reflection(i.left.kind);
        const double both = a * reflection(i.right.kind);
        for (const int m : std::views::iota(-kImages, kImages + 1)) {
            const double weight = m % 2 == 0 ? 1.0 : both;
            const double shift = 2.0 * m * length_;
            sum += weight * (line(x - s - shift) + a * (slope ? -1.0 : 1.0) * line(x + s - shift));
        }
    }
    return {.whole = sum, .lasting = lasting, .rest = sum - lasting};
}

auto FactorKernel::images(double x, double s, double radius) const -> Result<std::vector<FactorImage>> {
    std::vector<FactorImage> out;
    const auto add = [&](double at, double weight, double sign) {
        if (std::abs(x - at) <= radius) {
            out.push_back({.at = at, .weight = weight, .sign = sign});
        }
    };
    return require(!film_)
        .and_then([&] { return require(!bounded() || radius / length_ < 1e6, MathError::overflow); })
        .transform([&] {
            if (std::holds_alternative<WholeLine>(factor_)) {
                add(s, 1.0, 1.0);
            } else if (std::holds_alternative<HalfLine>(factor_)) {
                add(s, 1.0, 1.0);
                add(-s, reflection(std::get<HalfLine>(factor_).end.kind), -1.0);
            } else {
                const bool periodic = std::holds_alternative<PeriodicLine>(factor_);
                const double period = periodic ? length_ : 2.0 * length_;
                const double a = periodic ? 0.0 : reflection(std::get<Interval>(factor_).left.kind);
                const double both = periodic ? 1.0 : a * reflection(std::get<Interval>(factor_).right.kind);
                const auto most = static_cast<std::int64_t>(std::ceil((radius + std::abs(x) + std::abs(s)) / period));
                for (std::int64_t m = -most; m <= most; ++m) {
                    const double weight = m % 2 == 0 ? 1.0 : both;
                    const double shift = static_cast<double>(m) * period;
                    add(shift + s, weight, 1.0);
                    if (!periodic) {
                        add(shift - s, a * weight, -1.0);
                    }
                }
            }
            return out;
        });
}

auto FactorKernel::evolved(std::complex<double> tau, double x, double s) const -> Result<std::complex<double>> {
    using Z = std::complex<double>;
    const auto line = [&](double z) { return std::exp(-z * z / (4.0 * tau)) / std::sqrt(4.0 * kPi * tau); };
    if (std::holds_alternative<WholeLine>(factor_)) {
        return line(x - s);
    }
    if (std::holds_alternative<HalfLine>(factor_)) {
        const DomainEnd& end = std::get<HalfLine>(factor_).end;
        if (end.kind != EndCondition::film) {
            return line(x - s) + reflection(end.kind) * line(x + s);
        }
        // film exp(film z + film^2 tau) erfc(xi) with xi = z / (2 sqrt tau) + film sqrt tau, and exp(xi^2) erfc(xi) = w(i xi) for Re xi >= 0.
        const double z = x + s;
        const Z root = std::sqrt(tau);
        const Z xi = z / (2.0 * root) + end.film * root;
        return faddeeva_w(Z{-xi.imag(), xi.real()}).transform([&](Z w) { return line(x - s) + line(z) - end.film * std::exp(-z * z / (4.0 * tau)) * w; });
    }
    // Images fall like exp(-z^2 Re(1 / tau) / 4), eigenfunctions like exp(-k^2 Re tau): both are left out below exp(-40).
    constexpr double kLeast = 40.0;
    constexpr double kMost = 200000.0;
    const double reach = std::sqrt(4.0 * kLeast / (1.0 / tau).real());
    const double images_needed = 4.0 * reach / length_ + 4.0;
    const double modes_needed = std::sqrt(kLeast / tau.real()) * length_ / kPi + 4.0;
    if (!film_ && images_needed < modes_needed) {
        return require(images_needed < kMost, MathError::not_converged).and_then([&] { return images(x, s, reach + length_); }).transform([&](const std::vector<FactorImage>& all) {
            return std::ranges::fold_left(all, Z{}, [&](Z sum, const FactorImage& i) { return sum + i.weight * line(x - i.at); });
        });
    }
    return require(modes_needed < kMost, MathError::not_converged).transform([&] {
        return std::ranges::fold_left(std::views::iota(std::size_t{0}, static_cast<std::size_t>(modes_needed)), Z{}, [&](Z sum, std::size_t n) {
            const FactorMode m = mode(n, x, s, false);
            return sum + m.product * std::exp(-m.eigenvalue * tau);
        });
    });
}

}  // namespace nimblecas::green
