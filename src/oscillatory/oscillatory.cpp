// Adaptive Levin collocation, and Fourier integrals by summation over half periods.
// @author Olumuyiwa Oluwasanmi

module nimblecas.oscillatory;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.matrix_functions;
import nimblecas.numerical_limits;
import nimblecas.quadrature;
import nimblecas.special;

namespace nimblecas {

namespace {

using Complex = std::complex<double>;
constexpr double kEpsilon = std::numeric_limits<double>::epsilon();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr std::size_t kNodes = 16;
// A panel over which the phase changes by less than this is integrated without regard to it.
constexpr double kSlowPhase = 5.0;
// Levin's equation is well posed when the phase changes at least this fast, per half panel.
constexpr double kFastPhase = 2.0;

auto valid(const QuadratureOptions& options) -> bool {
    return std::isfinite(options.absolute) && std::isfinite(options.relative) && options.absolute >= 0.0 &&
           options.relative >= 0.0 && options.absolute + options.relative > 0.0 &&
           std::ranges::all_of(options.breakpoints, [](double x) { return std::isfinite(x); });
}
auto tolerance(const QuadratureOptions& options, double size) -> double {
    return std::max(options.absolute, options.relative * size);
}

// The Chebyshev polynomials and their derivatives at the Chebyshev points of the first kind of [-1, 1],
// which do not include the ends.
struct Basis {
    std::array<double, kNodes> node;
    std::array<double, kNodes> weight;                      // of Fejer's first rule
    std::array<std::array<double, kNodes>, kNodes> value;   // [node][degree]
    std::array<std::array<double, kNodes>, kNodes> slope;
};
auto basis() -> const Basis& {
    static const Basis kBasis = [] {
        Basis b{};
        constexpr double n = static_cast<double>(kNodes);
        for (std::size_t j = 0; j < kNodes; ++j) {
            const double angle = (static_cast<double>(j) + 0.5) * std::numbers::pi / n;
            b.node[j] = std::cos(angle);
            double weight = 1.0;
            for (std::size_t k = 0; k < kNodes; ++k) {
                const double d = static_cast<double>(k);
                b.value[j][k] = std::cos(d * angle);
                b.slope[j][k] = d * std::sin(d * angle) / std::sin(angle);
                if (k >= 1 && 2 * k < kNodes) {
                    weight -= 2.0 * std::cos(2.0 * d * angle) / (4.0 * d * d - 1.0);
                }
            }
            b.weight[j] = 2.0 * weight / n;
        }
        return b;
    }();
    return kBasis;
}

struct Problem {
    const Integrand& amplitude;
    const Integrand& phase;
    std::optional<double> slope;  // of the phase, where it is constant and known
    std::size_t evaluations = 0;
};
struct Estimate {
    Complex value{};
    double rounding = 0.0;
    bool resolved = true;  // false when neither rule applies, and the value means nothing
};

auto constant(double x) -> std::array<double, kNodes> {
    std::array<double, kNodes> values{};
    values.fill(x);
    return values;
}
// The derivative at the nodes of the polynomial through the values there.
auto slope_of(const std::array<double, kNodes>& g) -> std::array<double, kNodes> {
    const auto& t = basis();
    std::array<double, kNodes> coefficient{};
    for (const auto [g_j, values] : std::views::zip(g, t.value)) {
        for (const auto [c, v] : std::views::zip(coefficient, values)) {
            c += 2.0 / static_cast<double>(kNodes) * g_j * v;
        }
    }
    coefficient[0] *= 0.5;
    std::array<double, kNodes> slope{};
    for (const auto [s, slopes] : std::views::zip(slope, t.slope)) {
        s = std::inner_product(slopes.begin(), slopes.end(), coefficient.begin(), 0.0);
    }
    return slope;
}

// The integral over one panel. domain_error for a value that is not finite.
auto panel_integral(Problem& problem, double a, double b) -> Result<Estimate> {
    const auto& t = basis();
    const double centre = std::midpoint(a, b);
    const double half = 0.5 * (b - a);
    std::array<double, kNodes> f{};
    std::array<double, kNodes> g{};
    for (const auto [x, amplitude, phase] : std::views::zip(t.node, f, g)) {
        amplitude = problem.amplitude(centre + half * x);
        phase = problem.phase(centre + half * x);
        if (!std::isfinite(amplitude) || !std::isfinite(phase)) {
            return make_error<Estimate>(MathError::domain_error);
        }
    }
    problem.evaluations += kNodes;
    const auto size = [](double x) { return std::abs(x); };
    const double height = std::ranges::max(f | std::views::transform(size));
    const double angle = std::ranges::max(g | std::views::transform(size));
    const auto [lowest, highest] = std::ranges::minmax(g);

    if (highest - lowest < kSlowPhase) {
        Complex sum{};
        for (const auto [w, amplitude, phase] : std::views::zip(t.weight, f, g)) {
            sum += w * amplitude * std::polar(1.0, phase);
        }
        return Estimate{half * sum, 2.0 * half * height * kEpsilon * (4.0 + angle)};
    }

    const auto slope = problem.slope ? constant(half * *problem.slope) : slope_of(g);
    const double slowest = std::ranges::min(slope | std::views::transform(size));
    if (slowest < kFastPhase) {
        return Estimate{{}, 0.0, false};
    }

    // p' + i phase' p = amplitude, whose slowly varying solution gives the integral at the ends:
    // [p exp(i phase)]. The unknowns are the Chebyshev coefficients of p.
    ZMatrix matrix = ZMatrix::zero(kNodes, kNodes);
    ZMatrix right = ZMatrix::zero(kNodes, 1);
    auto entry = matrix.data.begin();
    for (const auto [values, slopes, s] : std::views::zip(t.value, t.slope, slope)) {
        for (const auto [v, d] : std::views::zip(values, slopes)) {
            *entry++ = Complex{d, s * v};
        }
    }
    std::ranges::transform(f, right.data.begin(), [half](double x) { return Complex{half * x}; });
    const double at_a = problem.phase(a);
    const double at_b = problem.phase(b);
    if (!std::isfinite(at_a) || !std::isfinite(at_b)) {
        return make_error<Estimate>(MathError::domain_error);
    }
    return dense_solve(matrix, right).transform([&](const ZMatrix& c) {
        Complex upper{};
        Complex lower{};
        double sign = 1.0;
        for (const auto& c_k : c.data) {
            upper += c_k;
            lower += sign * c_k;
            sign = -sign;
        }
        const double ends = std::abs(upper) + std::abs(lower);
        // The slope that comes from interpolation has the rounding of the phase, times about n^3 / 4.
        const double drift = problem.slope ? 0.0 : static_cast<double>(kNodes * kNodes * kNodes / 4) * angle / slowest;
        return Estimate{upper * std::polar(1.0, at_b) - lower * std::polar(1.0, at_a),
                        kEpsilon * ends * (16.0 + angle + drift)};
    });
}

// A panel with its two halves, whose sum is its value and whose difference from the whole its error.
struct Panel {
    double a;
    double b;
    Estimate left;
    Estimate right;
    double change;
    double error;
    [[nodiscard]] auto value() const -> Complex { return left.value + right.value; }
    [[nodiscard]] auto rounding() const -> double { return left.rounding + right.rounding; }
    auto operator<(const Panel& other) const -> bool { return error < other.error; }
};
// `before` is the same difference for the panel that this one is a half of. Where the differences fall by a
// factor q only, as they do at a singularity, what is left is the sum of a geometric series.
auto split(Problem& problem, double a, double b, const Estimate& whole, double before) -> Result<Panel> {
    const double middle = std::midpoint(a, b);
    return panel_integral(problem, a, middle).and_then([&](const Estimate& left) {
        return panel_integral(problem, middle, b).transform([&](const Estimate& right) {
            const bool known = whole.resolved && left.resolved && right.resolved;
            const double change = known ? std::abs(left.value + right.value - whole.value) : kInf;
            const double q = std::min(change / before, 0.95);
            return Panel{a, b, left, right, change, change * (before < kInf ? std::max(2.0, q / (1.0 - q)) : 4.0)};
        });
    });
}

// The interior breakpoints between the limits, with the limits.
auto partition(double a, double b, const std::vector<double>& breakpoints) -> std::vector<double> {
    std::vector<double> points{a, b};
    std::ranges::copy_if(breakpoints, std::back_inserter(points), [=](double x) { return a < x && x < b; });
    std::ranges::sort(points);
    const auto [first, last] = std::ranges::unique(points);
    points.erase(first, last);
    return points;
}

// The integral over [a, b], a < b, by bisection of the panels with the largest errors.
auto refine(Problem& problem, double a, double b, const QuadratureOptions& options) -> Result<OscillatoryResult> {
    std::vector<Panel> heap;
    return try_for_each(partition(a, b, options.breakpoints) | std::views::adjacent<2>, [&](const auto entry) -> Result<void> {
        const auto [from, to] = entry;
        return panel_integral(problem, from, to).and_then([&](const Estimate& whole) {
            return split(problem, from, to, whole, kInf);
        }).transform([&](const auto& panel) { heap.push_back(panel); });
    }).and_then([&]() -> Result<OscillatoryResult> {
        std::make_heap(heap.begin(), heap.end());
        for (;;) {
            Complex value{};
            double error = 0.0;
            double rounding = 0.0;
            for (const auto& p : heap) {
                value += p.value();
                error += p.error;
                rounding += p.rounding();
            }
            const double allowed = tolerance(options, std::abs(value));
            if (error + rounding <= allowed) {
                if (!std::isfinite(std::abs(value))) {
                    return make_error<OscillatoryResult>(MathError::overflow);
                }
                return OscillatoryResult{value, error + rounding, problem.evaluations};
            }
            // A quarter of the panels at a time, so that the sums above cost little.
            for (std::size_t count = heap.size() / 4 + 1; count > 0; --count) {
                std::pop_heap(heap.begin(), heap.end());
                const Panel worst = heap.back();
                heap.pop_back();
                const double middle = std::midpoint(worst.a, worst.b);
                if (problem.evaluations + 4 * kNodes > options.max_evaluations || (error < kInf && rounding > allowed) ||
                    !(std::midpoint(worst.a, middle) > worst.a) || !(std::midpoint(middle, worst.b) > middle)) {
                    return make_error<OscillatoryResult>(MathError::not_converged);
                }
                const auto halves = split(problem, worst.a, middle, worst.left, worst.change).and_then([&](const Panel& left) {
                    return split(problem, middle, worst.b, worst.right, worst.change).transform([&](const Panel& right) {
                        return std::array{left, right};
                    });
                });
                if (!halves) {
                    return std::unexpected(halves.error());
                }
                for (const auto& half : *halves) {
                    heap.push_back(half);
                    std::push_heap(heap.begin(), heap.end());
                }
                if (heap.front().error <= 0.1 * allowed / static_cast<double>(heap.size())) {
                    break;
                }
            }
        }
    });
}

auto sum_within(const QuadratureResult& a, const QuadratureResult& b, const QuadratureOptions& options)
    -> Result<QuadratureResult> {
    const QuadratureResult sum{a.value + b.value, a.error + b.error, a.evaluations + b.evaluations};
    return sum.error <= tolerance(options, std::abs(sum.value))
               ? Result<QuadratureResult>{sum}
               : make_error<QuadratureResult>(MathError::not_converged);
}

// f(x) K(frequency x) on [a, inf), with a >= 0 or any a for the cosine and sine; frequency > 0.
class HalfLine {
public:
    HalfLine(const Integrand& f, const Oscillation& oscillation, const QuadratureOptions& options)
        : f_(f), oscillation_(oscillation), options_(options) {}

    // The integral over finite [a, b].
    auto finite(double a, double b, const QuadratureOptions& options) const -> Result<QuadratureResult> {
        const double w = oscillation_.frequency;
        const double period = std::numbers::pi / w;
        if (oscillation_.kernel == OscillatingKernel::bessel_j || b - a <= 16.0 * period) {
            return integrate_adaptive(product(), a, b, options);
        }
        // The first periods apart: there f may have a singularity that a zero of the kernel removes.
        QuadratureOptions half = options;
        half.absolute *= 0.5;
        half.relative *= 0.5;
        const double cut = a + 2.0 * period;
        return integrate_adaptive(product(), a, cut, half).and_then([&](const QuadratureResult& near) {
            return levin(cut, b, half).and_then([&](const QuadratureResult& far) {
                return sum_within(near, far, options);
            });
        });
    }
    auto levin(double a, double b, const QuadratureOptions& options) const -> Result<QuadratureResult> {
        const double w = oscillation_.frequency;
        const Integrand phase = [w](double x) { return w * x; };
        Problem problem{f_, phase, w};
        return refine(problem, a, b, options)
            .transform([&](const OscillatoryResult& r) {
                const bool cosine = oscillation_.kernel == OscillatingKernel::cosine;
                return QuadratureResult{cosine ? r.value.real() : r.value.imag(), r.error, r.evaluations};
            });
    }

    auto infinite(double a) const -> Result<QuadratureResult> {
        double from = a;
        for (const double x : options_.breakpoints) {
            from = std::max(from, x);
        }
        // The zeros of the kernel, exact for the cosine and the sine, are spaced by pi / frequency.
        const double period = std::numbers::pi / oscillation_.frequency;
        const double offset = first_zero();
        // The first at least half a period on: a feature of f at `from` lies in the part with the extra
        // breakpoints below, not at the start of a long half period.
        const double index = std::ceil(from / period - offset + 0.5);
        if (!(index < 1e12) || !(period < 1e200) || !(period > 1e-200)) {
            return make_error<QuadratureResult>(MathError::not_converged);
        }
        const double start = (index + offset) * period;
        QuadratureOptions near = options_;
        near.absolute *= 0.25;
        near.relative *= 0.25;
        // The scale of f may be far shorter than a period.
        for (double step = 0.25 * (start - from); step > 1e-9 * (start - from); step *= 0.25) {
            near.breakpoints.push_back(from + step);
        }
        return finite(a, start, near).and_then([&](const QuadratureResult& head) {
            return tail(index + offset, period, std::abs(head.value)).and_then([&](const QuadratureResult& rest) {
                return sum_within(head, rest, options_);
            });
        });
    }

private:
    [[nodiscard]] auto kernel(double u) const -> double {
        switch (oscillation_.kernel) {
            case OscillatingKernel::cosine: return std::cos(u);
            case OscillatingKernel::sine: return std::sin(u);
            case OscillatingKernel::bessel_j: break;
        }
        // An error becomes a value that is not finite, which the integrators refuse.
        return bessel_j(oscillation_.order, u).value_or(kInf);
    }
    [[nodiscard]] auto product() const -> Integrand {
        return [this](double x) { return f_(x) * kernel(oscillation_.frequency * x); };
    }
    // In units of pi. For the Bessel function it is the leading term of the zeros far out.
    [[nodiscard]] auto first_zero() const -> double {
        switch (oscillation_.kernel) {
            case OscillatingKernel::cosine: return 0.5;
            case OscillatingKernel::sine: return 0.0;
            case OscillatingKernel::bessel_j: break;
        }
        return std::fmod(0.5 * oscillation_.order + 0.75, 1.0);
    }
    // The sum of the integrals over [(first + k) period, (first + k + 1) period], k >= 0.
    auto tail(double first, double period, double head) const -> Result<QuadratureResult> {
        double errors = 0.0;
        std::size_t evaluations = 0;
        QuadratureOptions panel;
        panel.relative = std::clamp(0.01 * options_.relative, 1e-13, 1e-3);
        panel.absolute = 1e-3 * tolerance(options_, head);
        panel.max_evaluations = 100'000;
        const Integrand integrand = product();
        const auto term = [&](std::uint64_t k) -> Result<double> {
            const double at = first + static_cast<double>(k);
            if (k >= kFar) {
                // Asked for only to see whether f falls; the size of a half period of the kernel is enough.
                const double x = (at + 0.5) * period;
                const double decay = oscillation_.kernel == OscillatingKernel::bessel_j ? 1.0 / std::sqrt(at) : 1.0;
                return (k % 2 == 0 ? 1.0 : -1.0) * f_(x) * period * decay;
            }
            return integrate_adaptive(integrand, at * period, (at + 1.0) * period, panel)
                .transform([&](const QuadratureResult& r) {
                    errors += r.error;
                    evaluations += r.evaluations;
                    return r.value;
                });
        };
        // At most this many half periods: beyond them the tail is not alternating but irregular.
        LimitOptions sum{.absolute = 0.25 * tolerance(options_, head), .relative = 0.25 * options_.relative,
                         .max_terms = 1024};
        return infinite_sum(term, 0, sum).transform([&](const LimitEstimate& s) {
            return QuadratureResult{s.value, s.error + 2.0 * errors, evaluations};
        });
    }

    static constexpr std::uint64_t kFar = 1024;
    const Integrand& f_;
    const Oscillation& oscillation_;
    const QuadratureOptions& options_;
};

auto negated(QuadratureResult r) -> QuadratureResult {
    r.value = -r.value;
    return r;
}

}  // namespace

auto integrate_oscillatory(const Integrand& amplitude, const Integrand& phase, double a, double b,
                           const QuadratureOptions& options) -> Result<OscillatoryResult> {
    if (!valid(options) || !std::isfinite(a) || !std::isfinite(b) || !std::isfinite(b - a) || !amplitude || !phase) {
        return make_error<OscillatoryResult>(MathError::domain_error);
    }
    if (a == b) {
        return OscillatoryResult{{}, 0.0, 0};
    }
    Problem problem{amplitude, phase, std::nullopt};
    return refine(problem, std::min(a, b), std::max(a, b), options).transform([&](OscillatoryResult r) {
        r.value = a < b ? r.value : -r.value;
        return r;
    });
}

auto integrate_fourier(const Integrand& f, const Oscillation& oscillation, double a, double b,
                       const QuadratureOptions& options) -> Result<QuadratureResult> {
    const bool bessel = oscillation.kernel == OscillatingKernel::bessel_j;
    const double w = oscillation.frequency;
    if (!valid(options) || std::isnan(a) || std::isnan(b) || !std::isfinite(w) || !f ||
        !(oscillation.order >= 0.0 && oscillation.order <= (bessel ? 100.0 : 0.0)) ||
        (bessel && !(w > 0.0 && a >= 0.0 && b >= 0.0))) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    if (a == b) {
        return QuadratureResult{0.0, 0.0, 0};
    }
    if (a > b) {
        return integrate_fourier(f, oscillation, b, a, options).transform(negated);
    }
    const bool sine = oscillation.kernel == OscillatingKernel::sine;
    if (w == 0.0) {
        return sine ? Result<QuadratureResult>{QuadratureResult{0.0, 0.0, 0}} : integrate_adaptive(f, a, b, options);
    }
    if (w < 0.0) {
        const auto r = integrate_fourier(f, {-w, oscillation.kernel}, a, b, options);
        return sine ? r.transform(negated) : r;
    }
    if (std::isinf(a)) {
        // The part below 0, or below b, mirrored.
        const double cut = std::min(b, 0.0);
        QuadratureOptions mirrored = options;
        std::ranges::transform(options.breakpoints, mirrored.breakpoints.begin(), std::negate{});
        QuadratureOptions half = options;
        if (b > cut) {
            for (QuadratureOptions& o : {std::ref(mirrored), std::ref(half)}) {
                o.absolute *= 0.5;
                o.relative *= 0.5;
            }
        }
        const Integrand reflected = [&f](double x) { return f(-x); };
        auto below = integrate_fourier(reflected, oscillation, -cut, kInf, mirrored);
        if (sine) {
            below = below.transform(negated);
        }
        if (!below || b <= cut) {
            return below;
        }
        return integrate_fourier(f, oscillation, cut, b, half).and_then([&](const QuadratureResult& r) {
            return sum_within(r, *below, options);
        });
    }
    const HalfLine line{f, oscillation, options};
    return std::isinf(b) ? line.infinite(a) : line.finite(a, b, options);
}

}  // namespace nimblecas
