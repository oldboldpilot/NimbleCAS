// Implementation of nimblecas.transforms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.transforms;

import std;
import nimblecas.core;
import nimblecas.fft;

namespace nimblecas::transforms {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;

constexpr std::size_t kMaxLength = std::size_t{1} << 24U;
constexpr std::size_t kMaxRadix = 31;
constexpr std::size_t kMaxFractional = 256;
constexpr double kTau = 2.0 * std::numbers::pi;
constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
[[nodiscard]] auto finite(Complex v) -> bool {
    return std::isfinite(v.real()) && std::isfinite(v.imag());
}

template <class Range>
[[nodiscard]] auto all_finite(const Range& values) -> bool {
    return std::ranges::all_of(values, [](const auto& v) { return finite(v); });
}

// The checks every input owes.
template <class T>
[[nodiscard]] auto admit(std::span<const T> x) -> std::optional<MathError> {
    if (x.size() > kMaxLength) {
        return MathError::not_implemented;
    }
    if (x.empty() || !all_finite(x)) {
        return MathError::domain_error;
    }
    return std::nullopt;
}

template <class T>
[[nodiscard]] auto checked(std::vector<T> values) -> Result<std::vector<T>> {
    if (!all_finite(values)) {
        return make_error<std::vector<T>>(MathError::overflow);
    }
    return values;
}

// exp(-2 pi i num / den), reducing the fraction first so that the angle stays small.
[[nodiscard]] auto root(std::size_t num, std::size_t den) -> Complex {
    return std::polar(1.0, -kTau * static_cast<double>(num % den) / static_cast<double>(den));
}

[[nodiscard]] auto smallest_factor(std::size_t n) -> std::size_t {
    for (std::size_t p : {std::size_t{4}, std::size_t{2}}) {
        if (n % p == 0) {
            return p;
        }
    }
    for (std::size_t p = 3; p * p <= n; p += 2) {
        if (n % p == 0) {
            return p;
        }
    }
    return n;
}

// Forward transform of any length: decimation in time over the factors of n. `roots` holds the
// n-th roots of unity of the outermost length, which every inner length divides.
[[nodiscard]] auto mixed_radix(const CVector& x, const CVector& roots) -> Result<CVector> {
    const std::size_t n = x.size();
    if (n == 1) {
        return x;
    }
    const std::size_t p = smallest_factor(n);
    if (p > kMaxRadix && p == n) {
        return fft(x);
    }
    const std::size_t m = n / p;
    const std::size_t step = roots.size() / n;
    std::vector<CVector> parts;
    parts.reserve(p);
    for (std::size_t r = 0; r < p; ++r) {
        CVector part(m);
        for (std::size_t j = 0; j < m; ++j) {
            part[j] = x.at(j * p + r);
        }
        auto done = mixed_radix(part, roots);
        if (!done) {
            return done;
        }
        parts.push_back(std::move(*done));
    }
    CVector out(n);
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t low = k % m;
        Complex sum{};
        std::size_t turn = 0;
        for (const CVector& part : parts) {
            sum += part.at(low) * roots.at(turn * step);
            turn = (turn + k) % n;
        }
        out[k] = sum;
    }
    return out;
}

// sign -1 is the forward transform, +1 the unnormalized inverse.
[[nodiscard]] auto transform(CVector x, int sign) -> Result<CVector> {
    const std::size_t n = x.size();
    if (sign > 0) {
        std::ranges::for_each(x, [](Complex& v) { v = std::conj(v); });
    }
    CVector roots(n);
    for (std::size_t k = 0; k < n; ++k) {
        roots[k] = root(k, n);
    }
    auto out = mixed_radix(x, roots);
    if (out && sign > 0) {
        std::ranges::for_each(*out, [](Complex& v) { v = std::conj(v); });
    }
    return out;
}

[[nodiscard]] auto scaled(Result<CVector> v, double factor) -> Result<CVector> {
    if (!v) {
        return v;
    }
    std::ranges::for_each(*v, [factor](Complex& z) { z *= factor; });
    return checked(std::move(*v));
}

[[nodiscard]] auto shape_fits(std::size_t size, std::span<const std::size_t> shape) -> bool {
    std::size_t product = 1;
    for (std::size_t extent : shape) {
        if (extent == 0 || extent > size || product > size / extent) {
            return false;
        }
        product *= extent;
    }
    return !shape.empty() && product == size;
}

[[nodiscard]] auto transform_nd(std::span<const Complex> x, std::span<const std::size_t> shape,
                                int sign) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    if (!shape_fits(x.size(), shape)) {
        return make_error<CVector>(MathError::domain_error);
    }
    CVector data(x.begin(), x.end());
    std::size_t stride = data.size();
    for (std::size_t extent : shape) {
        const std::size_t block = stride;
        stride /= extent;
        for (std::size_t base = 0; base < data.size(); base += block) {
            for (std::size_t offset = 0; offset < stride; ++offset) {
                CVector line(extent);
                for (std::size_t j = 0; j < extent; ++j) {
                    line[j] = data.at(base + offset + j * stride);
                }
                auto done = transform(std::move(line), sign);
                if (!done) {
                    return done;
                }
                for (std::size_t j = 0; j < extent; ++j) {
                    data.at(base + offset + j * stride) = (*done)[j];
                }
            }
        }
    }
    return checked(std::move(data));
}

// The cosine and sine transforms are read off the dft of a symmetric extension of x.
struct Extension {
    CVector signal;
    std::size_t first;  // bin of y_0
    std::size_t step;   // bins between y_k and y_{k+1}
};

[[nodiscard]] auto extend(std::span<const double> x, TrigType type, bool sine) -> Extension {
    const std::size_t n = x.size();
    const double mirror = sine ? -1.0 : 1.0;
    const auto build = [](std::size_t length, std::size_t first, std::size_t step) {
        return Extension{CVector(length), first, step};
    };
    const auto put = [mirror](Extension& e, std::size_t at, double v) {
        e.signal.at(at) = v;
        e.signal.at(e.signal.size() - at) = mirror * v;
    };
    switch (type) {
        case TrigType::one: {
            auto e = build(sine ? 2 * n + 2 : 2 * n - 2, sine ? 1 : 0, 1);
            for (std::size_t j = 0; j < n; ++j) {
                if (!sine && j == 0) {
                    e.signal.at(0) = x[j];
                } else if (!sine && j == n - 1) {
                    e.signal.at(j) = x[j];
                } else {
                    put(e, sine ? j + 1 : j, x[j]);
                }
            }
            return e;
        }
        case TrigType::two: {
            auto e = build(4 * n, sine ? 1 : 0, 1);
            for (std::size_t j = 0; j < n; ++j) {
                put(e, 2 * j + 1, x[j]);
            }
            return e;
        }
        case TrigType::three: {
            auto e = build(4 * n, 1, 2);
            for (std::size_t j = 0; j < n; ++j) {
                if (sine) {
                    // x_{n-1} counts once: it sits at n and 3n, so half at each.
                    put(e, j + 1, j + 1 == n ? 0.5 * x[j] : x[j]);
                } else if (j == 0) {
                    e.signal.at(0) = x[j];
                } else {
                    put(e, j, x[j]);
                }
            }
            return e;
        }
        case TrigType::four: break;
    }
    auto e = build(8 * n, 1, 2);
    for (std::size_t j = 0; j < n; ++j) {
        put(e, 2 * j + 1, x[j]);
    }
    return e;
}

[[nodiscard]] auto trig(std::span<const double> x, TrigType type, bool sine) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    if (!sine && type == TrigType::one && x.size() < 2) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (x.size() > kMaxLength / 8) {
        return make_error<RVector>(MathError::not_implemented);
    }
    Extension e = extend(x, type, sine);
    auto spectrum = transform(std::move(e.signal), -1);
    if (!spectrum) {
        return make_error<RVector>(spectrum.error());
    }
    RVector y(x.size());
    for (std::size_t k = 0; k < y.size(); ++k) {
        const Complex v = spectrum->at(e.first + k * e.step);
        y[k] = sine ? -v.imag() : v.real();
    }
    return checked(std::move(y));
}

[[nodiscard]] auto inverse_trig(std::span<const double> y, TrigType type, bool sine)
    -> Result<RVector> {
    const auto dual = type == TrigType::two     ? TrigType::three
                      : type == TrigType::three ? TrigType::two
                                                : type;
    auto x = trig(y, dual, sine);
    if (!x) {
        return x;
    }
    const auto n = static_cast<double>(y.size());
    const double period = type != TrigType::one ? 2.0 * n
                          : sine                ? 2.0 * (n + 1.0)
                                                : 2.0 * (n - 1.0);
    std::ranges::for_each(*x, [period](double& v) { v /= period; });
    return x;
}

// theta * q to twice the working precision, as a unit complex number.
[[nodiscard]] auto turn(double theta, double q) -> Complex {
    const double high = theta * q;
    const double low = std::fma(theta, q, -high);
    return std::polar(1.0, high) * std::polar(1.0, low);
}

[[nodiscard]] auto power_of_two_above(std::size_t n) -> std::size_t { return std::bit_ceil(n); }

// Bluestein on the unit circle: jk = (j^2 + k^2 - (k-j)^2) / 2.
[[nodiscard]] auto chirp_on_circle(std::span<const Complex> x, std::size_t m, double theta_w,
                                   double theta_a) -> Result<CVector> {
    const std::size_t n = x.size();
    const std::size_t length = power_of_two_above(n + m - 1);
    const auto chirp = [theta_w](std::size_t j) {
        const auto d = static_cast<double>(j);
        return turn(theta_w, 0.5 * d * d);
    };
    CVector u(length);
    CVector v(length);
    for (std::size_t j = 0; j < n; ++j) {
        u[j] = x[j] * turn(-theta_a, static_cast<double>(j)) * chirp(j);
    }
    for (std::size_t k = 0; k < m; ++k) {
        v[k] = std::conj(chirp(k));
    }
    for (std::size_t j = 1; j < n; ++j) {
        v.at(length - j) = std::conj(chirp(j));
    }
    auto fu = fft(u);
    auto fv = fft(v);
    if (!fu || !fv) {
        return make_error<CVector>(MathError::overflow);
    }
    std::ranges::transform(*fu, *fv, fu->begin(), std::multiplies{});
    auto conv = ifft(*fu);
    if (!conv) {
        return conv;
    }
    CVector out(m);
    for (std::size_t k = 0; k < m; ++k) {
        out[k] = chirp(k) * (*conv)[k];
    }
    return checked(std::move(out));
}

[[nodiscard]] auto mod_pow(std::uint64_t base, std::uint64_t exponent, std::uint64_t p)
    -> std::uint64_t {
    std::uint64_t result = 1 % p;
    base %= p;
    for (; exponent != 0; exponent >>= 1U) {
        if ((exponent & 1U) != 0) {
            result = result * base % p;
        }
        base = base * base % p;
    }
    return result;
}

[[nodiscard]] auto is_prime(std::uint64_t p) -> bool {
    if (p < 4) {
        return p >= 2;
    }
    if (p % 2 == 0) {
        return false;
    }
    for (std::uint64_t d = 3; d * d <= p; d += 2) {
        if (p % d == 0) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] auto ntt_root(std::uint64_t n, std::uint64_t p) -> std::optional<std::uint64_t> {
    if (n == 1) {
        return 1;
    }
    // Half of all h are non-residues and give order n, so the search ends early.
    for (std::uint64_t h = 2; h < p; ++h) {
        const std::uint64_t g = mod_pow(h, (p - 1) / n, p);
        if (mod_pow(g, n / 2, p) == p - 1) {
            return g;
        }
    }
    return std::nullopt;
}

auto butterflies(std::vector<std::uint64_t>& a, std::uint64_t g, std::uint64_t p) -> void {
    const std::size_t n = a.size();
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1U;
        for (; (j & bit) != 0; bit >>= 1U) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            std::swap(a[i], a[j]);
        }
    }
    for (std::size_t half = 1; half < n; half <<= 1U) {
        const std::uint64_t step = mod_pow(g, n / (2 * half), p);
        for (std::size_t start = 0; start < n; start += 2 * half) {
            std::uint64_t w = 1;
            for (std::size_t k = 0; k < half; ++k) {
                std::uint64_t& low = a.at(start + k);
                std::uint64_t& high = a.at(start + k + half);
                const std::uint64_t u = low;
                const std::uint64_t v = high * w % p;
                low = (u + v) % p;
                high = (u + p - v) % p;
                w = w * step % p;
            }
        }
    }
}

[[nodiscard]] auto number_transform(std::span<const std::uint64_t> x, std::uint64_t p, bool inverse)
    -> Result<std::vector<std::uint64_t>> {
    using Out = std::vector<std::uint64_t>;
    const std::uint64_t n = x.size();
    if (n > kMaxLength) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (p >= (std::uint64_t{1} << 32U) || !is_prime(p) || !std::has_single_bit(n) ||
        (p - 1) % n != 0 || std::ranges::any_of(x, [p](std::uint64_t v) { return v >= p; })) {
        return make_error<Out>(MathError::domain_error);
    }
    auto g = ntt_root(n, p);
    if (!g) {
        return make_error<Out>(MathError::domain_error);
    }
    Out a(x.begin(), x.end());
    butterflies(a, inverse ? mod_pow(*g, p - 2, p) : *g, p);
    if (inverse) {
        const std::uint64_t scale = mod_pow(n, p - 2, p);
        std::ranges::for_each(a, [&](std::uint64_t& v) { v = v * scale % p; });
    }
    return a;
}

constexpr std::array<std::uint64_t, 3> kPrimes{167772161, 469762049, 754974721};

[[nodiscard]] auto residues_of_product(std::span<const std::int64_t> a,
                                       std::span<const std::int64_t> b, std::size_t length,
                                       std::uint64_t p) -> Result<std::vector<std::uint64_t>> {
    const auto reduce = [&](std::span<const std::int64_t> in) {
        std::vector<std::uint64_t> out(length);
        const auto m = static_cast<std::int64_t>(p);
        std::ranges::transform(in, out.begin(), [m](std::int64_t v) {
            return static_cast<std::uint64_t>(((v % m) + m) % m);
        });
        return out;
    };
    auto fa = number_transform(reduce(a), p, false);
    auto fb = number_transform(reduce(b), p, false);
    if (!fa || !fb) {
        return make_error<std::vector<std::uint64_t>>(MathError::domain_error);
    }
    std::ranges::transform(*fa, *fb, fa->begin(),
                           [p](std::uint64_t u, std::uint64_t v) { return u * v % p; });
    return number_transform(*fa, p, true);
}

// The integer of least magnitude with these three residues, if it fits int64.
[[nodiscard]] auto from_residues(std::uint64_t r0, std::uint64_t r1, std::uint64_t r2)
    -> std::optional<std::int64_t> {
    const auto [p0, p1, p2] = kPrimes;
    // Garner: the value is r0 + p0 t1 + p0 p1 t2 with mixed-radix digits.
    const std::uint64_t t1 = (r1 + p1 - r0 % p1) % p1 * mod_pow(p0, p1 - 2, p1) % p1;
    const std::uint64_t so_far = (r0 + p0 % p2 * t1) % p2;
    const std::uint64_t t2 =
        (r2 + p2 - so_far) % p2 * mod_pow(p0 % p2 * (p1 % p2), p2 - 2, p2) % p2;
    // Digits above half the modulus stand for negative numbers. M is odd, so (M-1)/2 has the
    // digits ((p0-1)/2, (p1-1)/2, (p2-1)/2).
    const std::array<std::uint64_t, 3> digits{t2, t1, r0};
    const std::array<std::uint64_t, 3> half{(p2 - 1) / 2, (p1 - 1) / 2, (p0 - 1) / 2};
    const bool negative = digits > half;
    const std::array<std::uint64_t, 3> magnitude =
        negative ? std::array<std::uint64_t, 3>{p2 - 1 - t2, p1 - 1 - t1, p0 - 1 - r0} : digits;
    // |v| is magnitude, plus 1 when negative.
    const std::uint64_t base = p0 * p1;
    constexpr auto kTop = static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max());
    const std::uint64_t low = magnitude[1] * p0 + magnitude[2];
    if (magnitude[0] > (kTop - low) / base) {
        return std::nullopt;
    }
    const std::uint64_t value = magnitude[0] * base + low;
    return negative ? -static_cast<std::int64_t>(value) - 1 : static_cast<std::int64_t>(value);
}

// Cyclic Jacobi for a symmetric matrix: eigenvalues and eigenvectors (columns of v).
using Dense = std::vector<RVector>;

[[nodiscard]] auto jacobi_eigen(Dense a) -> std::vector<std::pair<double, RVector>> {
    const std::size_t n = a.size();
    Dense v(n, RVector(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        v[i][i] = 1.0;
    }
    for (int sweep = 0; sweep < 60; ++sweep) {
        bool rotated = false;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double off = a[p][q];
                if (std::abs(off) <= 2.0 * kEps) {
                    continue;
                }
                rotated = true;
                const double theta = (a[q][q] - a[p][p]) / (2.0 * off);
                const double t = std::copysign(1.0, theta) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1.0 / std::hypot(t, 1.0);
                const double s = t * c;
                const auto rotate = [c, s](double& x, double& y) {
                    const double u = x;
                    const double w = y;
                    x = c * u - s * w;
                    y = s * u + c * w;
                };
                for (std::size_t k = 0; k < n; ++k) {
                    rotate(a[k][p], a[k][q]);
                }
                for (std::size_t k = 0; k < n; ++k) {
                    rotate(a[p][k], a[q][k]);
                    rotate(v[p][k], v[q][k]);
                }
            }
        }
        if (!rotated) {
            break;
        }
    }
    std::vector<std::pair<double, RVector>> out;
    for (std::size_t i = 0; i < n; ++i) {
        out.emplace_back(a[i][i], std::move(v[i]));
    }
    std::ranges::sort(out, std::greater{}, [](const auto& e) { return e.first; });
    return out;
}

// The orthonormal eigenvectors of the dft, indexed by Hermite order k (empty where k is unused).
[[nodiscard]] auto hermite_vectors(std::size_t n) -> std::vector<RVector> {
    // Orthonormal bases of the even and the odd sequences.
    Dense even;
    Dense odd;
    for (std::size_t j = 0; 2 * j <= n; ++j) {
        const std::size_t mirror = (n - j) % n;
        RVector e(n, 0.0);
        if (mirror == j) {
            e.at(j) = 1.0;
            even.push_back(std::move(e));
            continue;
        }
        const double h = 1.0 / std::numbers::sqrt2;
        e.at(j) = h;
        e.at(mirror) = h;
        even.push_back(e);
        e.at(mirror) = -h;
        odd.push_back(std::move(e));
    }
    std::vector<RVector> out(n + 1);
    const auto solve = [&](const Dense& basis, std::size_t first) {
        const std::size_t m = basis.size();
        // S = circular second difference + diag(2 cos(2 pi j / n) - 4).
        const auto apply = [n](const RVector& x) {
            RVector y(n);
            for (std::size_t j = 0; j < n; ++j) {
                const double d = 2.0 * std::cos(kTau * static_cast<double>(j) / static_cast<double>(n)) - 4.0;
                y[j] = x.at((j + 1) % n) + x.at((j + n - 1) % n) + d * x[j];
            }
            return y;
        };
        Dense block(m, RVector(m));
        for (std::size_t c = 0; c < m; ++c) {
            const RVector sv = apply(basis[c]);
            for (std::size_t r = 0; r < m; ++r) {
                block[r][c] = std::inner_product(sv.begin(), sv.end(), basis[r].begin(), 0.0);
            }
        }
        const auto pairs = jacobi_eigen(std::move(block));
        for (std::size_t i = 0; i < pairs.size(); ++i) {
            RVector full(n, 0.0);
            for (std::size_t r = 0; r < m; ++r) {
                for (std::size_t j = 0; j < n; ++j) {
                    full[j] += pairs[i].second[r] * basis[r][j];
                }
            }
            // With n even the last even order is n, skipping n - 1.
            std::size_t order = first + 2 * i;
            out.at(order) = std::move(full);
        }
    };
    solve(even, 0);
    solve(odd, 1);
    return out;
}

[[nodiscard]] auto quarter_power(std::size_t k) -> Complex {
    constexpr std::array<std::pair<double, double>, 4> kPowers{{{1, 0}, {0, -1}, {-1, 0}, {0, 1}}};
    const auto [re, im] = kPowers.at(k % 4);
    return {re, im};
}

// --- Non-uniform ---------------------------------------------------------------

struct Grid {
    std::size_t size;                 // points of the oversampled grid
    std::vector<std::size_t> nearest;  // grid point of each sample
    RVector offset;                   // half-width-scaled distance to it
    double half;                      // largest |mode|, at least 1
    std::size_t terms;                // Taylor terms
    double truncation;                // theta^terms / terms!
};

[[nodiscard]] auto grid_for(std::span<const double> points, std::size_t modes) -> Grid {
    Grid g{.size = std::bit_ceil(std::max<std::size_t>(2 * modes, 4)),
           .nearest = {},
           .offset = {},
           .half = static_cast<double>(std::max<std::size_t>(modes / 2, 1)),
           .terms = 0,
           .truncation = 1.0};
    const double spacing = kTau / static_cast<double>(g.size);
    double largest = 0.0;
    for (double t : points) {
        const double cell = std::nearbyint(t / spacing);
        const double offset = g.half * (t - cell * spacing);
        const auto size = static_cast<std::int64_t>(g.size);
        const auto index = ((static_cast<std::int64_t>(cell) % size) + size) % size;
        g.nearest.push_back(static_cast<std::size_t>(index));
        g.offset.push_back(offset);
        largest = std::max(largest, std::abs(offset));
    }
    while (g.truncation > 0.25 * kEps && g.terms < 40) {
        ++g.terms;
        g.truncation *= largest / static_cast<double>(g.terms);
    }
    g.terms = std::max<std::size_t>(g.terms, 1);
    return g;
}

[[nodiscard]] auto nufft_bound(const Grid& g, std::size_t modes, double total) -> double {
    // Rounding: the reduction of a point costs |m| 4 pi eps in phase, each FFT eps per stage.
    const double rounding = kEps * (16.0 * static_cast<double>(modes) + 32.0 +
                                    8.0 * std::log2(static_cast<double>(g.size)) *
                                        std::sqrt(static_cast<double>(g.size)));
    return (g.truncation + rounding) * total;
}

[[nodiscard]] auto admit_points(std::span<const double> points) -> std::optional<MathError> {
    if (auto bad = admit(points)) {
        return bad;
    }
    if (std::ranges::any_of(points, [](double t) { return std::abs(t) > 2.0 * kTau; })) {
        return MathError::domain_error;
    }
    return std::nullopt;
}

[[nodiscard]] auto magnitude_sum(std::span<const Complex> v) -> double {
    double total = 0.0;
    for (const Complex& z : v) {
        total += std::abs(z);
    }
    return total;
}

[[nodiscard]] auto real_parts(const CVector& v, std::size_t count) -> RVector {
    RVector out(count);
    for (std::size_t i = 0; i < count; ++i) {
        out[i] = v.at(i).real();
    }
    return out;
}

[[nodiscard]] auto padded(std::span<const double> v, std::size_t length) -> CVector {
    CVector out(length);
    std::ranges::copy(v, out.begin());
    return out;
}

[[nodiscard]] auto cyclic(std::span<const double> a, std::span<const double> b, std::size_t length,
                          bool conjugate_second) -> Result<CVector> {
    auto fa = transform(padded(a, length), -1);
    auto fb = transform(padded(b, length), -1);
    if (!fa || !fb) {
        return make_error<CVector>(MathError::overflow);
    }
    std::ranges::transform(*fa, *fb, fa->begin(), [conjugate_second](Complex u, Complex v) {
        return u * (conjugate_second ? std::conj(v) : v);
    });
    return scaled(transform(std::move(*fa), 1), 1.0 / static_cast<double>(length));
}

[[nodiscard]] auto admit_pair(std::span<const double> a, std::span<const double> b)
    -> std::optional<MathError> {
    if (auto bad = admit(a)) {
        return bad;
    }
    return admit(b);
}

}  // namespace

auto dft(std::span<const Complex> x) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    return scaled(transform(CVector(x.begin(), x.end()), -1), 1.0);
}

auto inverse_dft(std::span<const Complex> spectrum) -> Result<CVector> {
    if (auto bad = admit(spectrum)) {
        return make_error<CVector>(*bad);
    }
    const double scale = 1.0 / static_cast<double>(spectrum.size());
    // Scale first: the sum of n values near the top of the range must not overflow.
    CVector in(spectrum.begin(), spectrum.end());
    std::ranges::for_each(in, [scale](Complex& z) { z *= scale; });
    return scaled(transform(std::move(in), 1), 1.0);
}

auto dft_nd(std::span<const Complex> x, std::span<const std::size_t> shape) -> Result<CVector> {
    return transform_nd(x, shape, -1);
}

auto inverse_dft_nd(std::span<const Complex> spectrum, std::span<const std::size_t> shape)
    -> Result<CVector> {
    if (auto bad = admit(spectrum)) {
        return make_error<CVector>(*bad);
    }
    const double scale = 1.0 / static_cast<double>(spectrum.size());
    CVector in(spectrum.begin(), spectrum.end());
    std::ranges::for_each(in, [scale](Complex& z) { z *= scale; });
    return transform_nd(in, shape, 1);
}

auto real_dft(std::span<const double> x) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    auto full = transform(padded(x, x.size()), -1);
    if (!full) {
        return full;
    }
    full->resize(x.size() / 2 + 1);
    return checked(std::move(*full));
}

auto inverse_real_dft(std::span<const Complex> half, std::size_t n) -> Result<RVector> {
    if (auto bad = admit(half)) {
        return make_error<RVector>(*bad);
    }
    if (n == 0 || n > kMaxLength || half.size() != n / 2 + 1) {
        return make_error<RVector>(MathError::domain_error);
    }
    const double limit = 1e-9 * magnitude_sum(half);
    if (std::abs(half.front().imag()) > limit ||
        (n % 2 == 0 && std::abs(half.back().imag()) > limit)) {
        return make_error<RVector>(MathError::domain_error);
    }
    const double scale = 1.0 / static_cast<double>(n);
    CVector full(n);
    full[0] = half[0].real() * scale;
    for (std::size_t k = 1; k < half.size(); ++k) {
        full.at(k) = half[k] * scale;
        full.at(n - k) = std::conj(half[k]) * scale;
    }
    if (n % 2 == 0) {
        full.at(n / 2) = half.back().real() * scale;
    }
    auto x = transform(std::move(full), 1);
    if (!x) {
        return make_error<RVector>(x.error());
    }
    return checked(real_parts(*x, n));
}

auto dct(std::span<const double> x, TrigType type) -> Result<RVector> {
    return trig(x, type, false);
}
auto inverse_dct(std::span<const double> y, TrigType type) -> Result<RVector> {
    return inverse_trig(y, type, false);
}
auto dst(std::span<const double> x, TrigType type) -> Result<RVector> { return trig(x, type, true); }
auto inverse_dst(std::span<const double> y, TrigType type) -> Result<RVector> {
    return inverse_trig(y, type, true);
}

auto hartley(std::span<const double> x) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    auto spectrum = transform(padded(x, x.size()), -1);
    if (!spectrum) {
        return make_error<RVector>(spectrum.error());
    }
    RVector out(x.size());
    std::ranges::transform(*spectrum, out.begin(), [](Complex z) { return z.real() - z.imag(); });
    return checked(std::move(out));
}

auto chirp_z(std::span<const Complex> x, std::size_t m, Complex w, Complex a) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    if (m > kMaxLength / 4 || x.size() > kMaxLength / 4) {
        return make_error<CVector>(MathError::not_implemented);
    }
    if (m == 0 || !finite(w) || !finite(a) || w == Complex{} || a == Complex{}) {
        return make_error<CVector>(MathError::domain_error);
    }
    const double mw = std::abs(w);
    const double ma = std::abs(a);
    if (std::abs(mw - 1.0) <= 4.0 * kEps && std::abs(ma - 1.0) <= 4.0 * kEps) {
        return chirp_on_circle(x, m, std::arg(w), std::arg(a));
    }
    if (x.size() > kMaxLength / m) {
        return make_error<CVector>(MathError::not_implemented);
    }
    CVector out(m);
    for (std::size_t k = 0; k < m; ++k) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            const auto dj = static_cast<double>(j);
            const double jk = dj * static_cast<double>(k);
            const double size = std::exp(jk * std::log(mw) - dj * std::log(ma));
            out[k] += x[j] * size * turn(std::arg(w), jk) * turn(-std::arg(a), dj);
        }
    }
    return checked(std::move(out));
}

auto goertzel(std::span<const double> x, double frequency) -> Result<Complex> {
    if (auto bad = admit(x)) {
        return make_error<Complex>(*bad);
    }
    if (!finite(frequency)) {
        return make_error<Complex>(MathError::domain_error);
    }
    const double omega = kTau * (frequency - std::nearbyint(frequency));
    const bool low = std::cos(omega) > 0.0;
    const double s = std::sin(0.5 * omega);
    const double c = std::cos(0.5 * omega);
    const double lambda = low ? -4.0 * s * s : 4.0 * c * c;
    const double sigma = low ? 1.0 : -1.0;
    double u = 0.0;
    double d = 0.0;
    for (double v : x | std::views::reverse) {
        d = v + lambda * u + sigma * d;
        u = d + sigma * u;
    }
    // u is u_0 and sigma (u - d) is u_1 of the Clenshaw recurrence.
    const double next = sigma * (u - d);
    const Complex result = u - std::polar(1.0, omega) * next;
    if (!finite(result)) {
        return make_error<Complex>(MathError::overflow);
    }
    return result;
}

auto sliding_dft(std::span<const double> x, std::size_t window) -> Result<std::vector<CVector>> {
    using Frames = std::vector<CVector>;
    if (auto bad = admit(x)) {
        return make_error<Frames>(*bad);
    }
    if (window == 0 || window > x.size()) {
        return make_error<Frames>(MathError::domain_error);
    }
    const std::size_t count = x.size() - window + 1;
    if (count > kMaxLength / window) {
        return make_error<Frames>(MathError::not_implemented);
    }
    CVector twiddle(window);
    for (std::size_t k = 0; k < window; ++k) {
        twiddle[k] = std::conj(root(k, window));
    }
    Frames frames;
    frames.reserve(count);
    for (std::size_t t = 0; t < count; ++t) {
        CVector next;
        if (t % window == 0) {
            auto direct = transform(padded(x.subspan(t, window), window), -1);
            if (!direct) {
                return make_error<Frames>(direct.error());
            }
            next = std::move(*direct);
        } else {
            next = frames.back();
            const auto span = x.subspan(t - 1, window + 1);
            const double change = span.back() - span.front();
            std::ranges::transform(next, twiddle, next.begin(),
                                   [change](Complex v, Complex w) { return w * (v + change); });
        }
        if (!all_finite(next)) {
            return make_error<Frames>(MathError::overflow);
        }
        frames.push_back(std::move(next));
    }
    return frames;
}

auto analytic_signal(std::span<const double> x) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    const std::size_t n = x.size();
    auto spectrum = transform(padded(x, n), -1);
    if (!spectrum) {
        return spectrum;
    }
    const double scale = 1.0 / static_cast<double>(n);
    for (std::size_t k = 0; k < n; ++k) {
        const double keep = k == 0 || 2 * k == n ? 1.0 : 2 * k < n ? 2.0 : 0.0;
        (*spectrum)[k] *= keep * scale;
    }
    return scaled(transform(std::move(*spectrum), 1), 1.0);
}

auto hilbert_transform(std::span<const double> x) -> Result<RVector> {
    auto z = analytic_signal(x);
    if (!z) {
        return make_error<RVector>(z.error());
    }
    RVector out(z->size());
    std::ranges::transform(*z, out.begin(), [](Complex v) { return v.imag(); });
    return out;
}

auto ntt(std::span<const std::uint64_t> x, std::uint64_t p) -> Result<std::vector<std::uint64_t>> {
    return number_transform(x, p, false);
}

auto inverse_ntt(std::span<const std::uint64_t> spectrum, std::uint64_t p)
    -> Result<std::vector<std::uint64_t>> {
    return number_transform(spectrum, p, true);
}

auto exact_convolution(std::span<const std::int64_t> a, std::span<const std::int64_t> b)
    -> Result<std::vector<std::int64_t>> {
    using Out = std::vector<std::int64_t>;
    if (a.empty() || b.empty()) {
        return make_error<Out>(MathError::domain_error);
    }
    if (a.size() > kMaxLength || b.size() > kMaxLength || a.size() + b.size() - 1 > kMaxLength) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto largest = [](std::span<const std::int64_t> v) {
        double m = 0.0;
        for (std::int64_t e : v) {
            m = std::max(m, std::abs(static_cast<double>(e)));
        }
        return m;
    };
    // The three primes multiply to more than 2^85.
    if (static_cast<double>(std::min(a.size(), b.size())) * largest(a) * largest(b) >= 0x1p84) {
        return make_error<Out>(MathError::overflow);
    }
    const std::size_t terms = a.size() + b.size() - 1;
    const std::size_t length = std::bit_ceil(terms);
    std::array<std::vector<std::uint64_t>, 3> residue;
    for (auto&& [out, p] : std::views::zip(residue, kPrimes)) {
        auto done = residues_of_product(a, b, length, p);
        if (!done) {
            return make_error<Out>(done.error());
        }
        out = std::move(*done);
    }
    Out out(terms);
    for (std::size_t i = 0; i < terms; ++i) {
        auto v = from_residues(residue[0][i], residue[1][i], residue[2][i]);
        if (!v) {
            return make_error<Out>(MathError::overflow);
        }
        out[i] = *v;
    }
    return out;
}

auto walsh_hadamard(std::span<const double> x) -> Result<RVector> {
    if (auto bad = admit(x)) {
        return make_error<RVector>(*bad);
    }
    if (!std::has_single_bit(x.size())) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector a(x.begin(), x.end());
    for (std::size_t half = 1; half < a.size(); half <<= 1U) {
        for (std::size_t start = 0; start < a.size(); start += 2 * half) {
            for (std::size_t k = 0; k < half; ++k) {
                double& low = a.at(start + k);
                double& high = a.at(start + k + half);
                const double u = low;
                low = u + high;
                high = u - high;
            }
        }
    }
    return checked(std::move(a));
}

auto inverse_walsh_hadamard(std::span<const double> y) -> Result<RVector> {
    if (auto bad = admit(y)) {
        return make_error<RVector>(*bad);
    }
    RVector in(y.begin(), y.end());
    const double scale = 1.0 / static_cast<double>(y.size());
    std::ranges::for_each(in, [scale](double& v) { v *= scale; });
    return walsh_hadamard(in);
}

auto fractional_fourier(std::span<const Complex> x, double order) -> Result<CVector> {
    if (auto bad = admit(x)) {
        return make_error<CVector>(*bad);
    }
    if (!finite(order)) {
        return make_error<CVector>(MathError::domain_error);
    }
    const std::size_t n = x.size();
    if (n > kMaxFractional) {
        return make_error<CVector>(MathError::not_implemented);
    }
    const double a = std::remainder(order, 4.0);
    const auto vectors = hermite_vectors(n);
    const double unit = 1.0 / std::sqrt(static_cast<double>(n));
    CVector out(n);
    std::size_t used = 0;
    for (std::size_t k = 0; k < vectors.size(); ++k) {
        const RVector& v = vectors[k];
        if (v.empty()) {
            continue;
        }
        ++used;
        // The order assigned to an eigenvector must be its eigenvalue under the dft.
        CVector as_complex(n);
        std::ranges::copy(v, as_complex.begin());
        auto image = transform(std::move(as_complex), -1);
        if (!image) {
            return image;
        }
        for (std::size_t j = 0; j < n; ++j) {
            if (std::abs((*image)[j] * unit - quarter_power(k) * v[j]) > 1e-8) {
                return make_error<CVector>(MathError::not_implemented);
            }
        }
        Complex projection{};
        for (std::size_t j = 0; j < n; ++j) {
            projection += v[j] * x[j];
        }
        projection *= std::polar(1.0, -0.5 * std::numbers::pi * a * static_cast<double>(k));
        for (std::size_t j = 0; j < n; ++j) {
            out[j] += projection * v[j];
        }
    }
    if (used != n) {
        return make_error<CVector>(MathError::not_implemented);
    }
    return checked(std::move(out));
}

auto nufft_type1(std::span<const double> points, std::span<const Complex> strengths,
                 std::size_t modes) -> Result<NonUniformResult> {
    if (auto bad = admit_points(points)) {
        return make_error<NonUniformResult>(*bad);
    }
    if (auto bad = admit(strengths)) {
        return make_error<NonUniformResult>(*bad);
    }
    if (strengths.size() != points.size() || modes == 0 || modes > (std::size_t{1} << 20U)) {
        return make_error<NonUniformResult>(MathError::domain_error);
    }
    const Grid g = grid_for(points, modes);
    NonUniformResult out{.values = CVector(modes), .error_bound = 0.0};
    CVector weighted(strengths.begin(), strengths.end());
    CVector factor(modes, Complex{1.0, 0.0});
    const auto lowest = -static_cast<std::int64_t>(modes / 2);
    const auto size = static_cast<std::int64_t>(g.size);
    for (std::size_t p = 0; p < g.terms; ++p) {
        CVector grid(g.size);
        for (std::size_t j = 0; j < points.size(); ++j) {
            grid.at(g.nearest[j]) += weighted[j];
            weighted[j] *= g.offset[j] / static_cast<double>(p + 1);
        }
        auto spectrum = transform(std::move(grid), -1);
        if (!spectrum) {
            return make_error<NonUniformResult>(spectrum.error());
        }
        for (std::size_t i = 0; i < modes; ++i) {
            const std::int64_t m = lowest + static_cast<std::int64_t>(i);
            out.values[i] += factor[i] * spectrum->at(static_cast<std::size_t>((m + size) % size));
            factor[i] *= Complex{0.0, -static_cast<double>(m) / g.half};
        }
    }
    out.error_bound = nufft_bound(g, modes, magnitude_sum(strengths));
    if (!all_finite(out.values) || !finite(out.error_bound)) {
        return make_error<NonUniformResult>(MathError::overflow);
    }
    return out;
}

auto nufft_type2(std::span<const Complex> coefficients, std::span<const double> points)
    -> Result<NonUniformResult> {
    if (auto bad = admit_points(points)) {
        return make_error<NonUniformResult>(*bad);
    }
    if (auto bad = admit(coefficients)) {
        return make_error<NonUniformResult>(*bad);
    }
    const std::size_t modes = coefficients.size();
    if (modes > (std::size_t{1} << 20U)) {
        return make_error<NonUniformResult>(MathError::not_implemented);
    }
    const Grid g = grid_for(points, modes);
    NonUniformResult out{.values = CVector(points.size()), .error_bound = 0.0};
    CVector weighted(coefficients.begin(), coefficients.end());
    RVector power(points.size(), 1.0);
    const auto lowest = -static_cast<std::int64_t>(modes / 2);
    const auto size = static_cast<std::int64_t>(g.size);
    for (std::size_t p = 0; p < g.terms; ++p) {
        CVector grid(g.size);
        for (std::size_t i = 0; i < modes; ++i) {
            const std::int64_t m = lowest + static_cast<std::int64_t>(i);
            grid.at(static_cast<std::size_t>((m + size) % size)) = weighted[i];
            weighted[i] *= Complex{0.0, static_cast<double>(m) / g.half};
        }
        auto values = transform(std::move(grid), 1);
        if (!values) {
            return make_error<NonUniformResult>(values.error());
        }
        for (std::size_t j = 0; j < points.size(); ++j) {
            out.values[j] += power[j] * values->at(g.nearest[j]);
            power[j] *= g.offset[j] / static_cast<double>(p + 1);
        }
    }
    out.error_bound = nufft_bound(g, modes, magnitude_sum(coefficients));
    if (!all_finite(out.values) || !finite(out.error_bound)) {
        return make_error<NonUniformResult>(MathError::overflow);
    }
    return out;
}

auto circular_convolution(std::span<const double> a, std::span<const double> b) -> Result<RVector> {
    if (auto bad = admit_pair(a, b)) {
        return make_error<RVector>(*bad);
    }
    if (a.size() != b.size()) {
        return make_error<RVector>(MathError::domain_error);
    }
    auto c = cyclic(a, b, a.size(), false);
    if (!c) {
        return make_error<RVector>(c.error());
    }
    return real_parts(*c, a.size());
}

auto circular_correlation(std::span<const double> a, std::span<const double> b) -> Result<RVector> {
    if (auto bad = admit_pair(a, b)) {
        return make_error<RVector>(*bad);
    }
    if (a.size() != b.size()) {
        return make_error<RVector>(MathError::domain_error);
    }
    auto c = cyclic(a, b, a.size(), true);
    if (!c) {
        return make_error<RVector>(c.error());
    }
    return real_parts(*c, a.size());
}

auto correlation(std::span<const double> a, std::span<const double> b) -> Result<RVector> {
    if (auto bad = admit_pair(a, b)) {
        return make_error<RVector>(*bad);
    }
    const RVector reversed(b.rbegin(), b.rend());
    auto c = convolve(a, reversed);
    if (!c) {
        return c;
    }
    return checked(std::move(*c));
}

auto overlap_add(std::span<const double> x, std::span<const double> h, std::size_t block)
    -> Result<RVector> {
    if (auto bad = admit_pair(x, h)) {
        return make_error<RVector>(*bad);
    }
    if (block == 0 || block > kMaxLength) {
        return make_error<RVector>(MathError::domain_error);
    }
    RVector out(x.size() + h.size() - 1, 0.0);
    for (std::size_t start = 0; start < x.size(); start += block) {
        const auto part = x.subspan(start, std::min(block, x.size() - start));
        auto c = convolve(part, h);
        if (!c) {
            return c;
        }
        for (std::size_t i = 0; i < c->size(); ++i) {
            out.at(start + i) += (*c)[i];
        }
    }
    return checked(std::move(out));
}

}  // namespace nimblecas::transforms
