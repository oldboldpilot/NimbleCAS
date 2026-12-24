// The integrators of nimblecas.quadrature.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quadrature;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {

namespace {

constexpr double kEpsilon = std::numeric_limits<double>::epsilon();

struct Estimate {
    double value = 0.0;
    double error = 0.0;
    double seen = 0.0;  // the part of the error that the rules see
};

auto valid(const QuadratureOptions& options) -> bool {
    return options.absolute >= 0.0 && options.relative >= 0.0 &&
           options.absolute + options.relative > 0.0;
}
auto accurate(const Estimate& e, const QuadratureOptions& options) -> bool {
    return e.error <= std::max(options.absolute, options.relative * std::abs(e.value));
}

// A sum with a running compensation (Neumaier), so that many small panels do not lose digits.
class Sum {
public:
    auto add(double x) -> void {
        const double next = total_ + x;
        lost_ += std::abs(total_) >= std::abs(x) ? (total_ - next) + x : (x - next) + total_;
        total_ = next;
    }
    [[nodiscard]] auto total() const -> double { return total_ + lost_; }

private:
    double total_ = 0.0;
    double lost_ = 0.0;
};

// Pieces of the domain, worst first. Refines the worst until the total is accurate.
//
// Where an integrand has a singularity, halving the piece next to it leaves a piece of the same
// shape, whose estimate and whose true error both shrink by one ratio. The true errors before and
// after then differ by the change of the total, which gives the true error left: change * ratio /
// (1 - ratio). For x^-0.99 that is a hundred times what the two rules see. The factor is bounded,
// so that the running sums keep their digits; at the bound no result is accurate.
constexpr double kMaxExtrapolation = 1e6;

//
// A logarithm beside the power makes what is left larger than one ratio tells: twice the estimate.
auto remaining_error(const Estimate& parent, const Estimate& child, double change) -> double {
    if (!(child.seen > 0.0)) {
        return child.error;
    }
    const double ratio = child.seen / parent.seen;
    const double factor = ratio < 1.0 ? std::min(ratio / (1.0 - ratio), kMaxExtrapolation) : kMaxExtrapolation;
    return std::max(child.error, 2.0 * change * factor);
}

template <class Region>
struct Piece {
    Region region;
    Estimate estimate;
    auto operator<(const Piece& other) const -> bool { return estimate.error < other.estimate.error; }
};
// `measure(region)` gives an estimate or an error. It may note in the region how to split it. `split(region)`
// gives two halves, or nothing when the region is too small to split. `judge(parent, child, change)`
// is the error of a half, given the change of the value that the split made.
template <class Region, class Measure, class Split, class Judge>
auto refine(const std::vector<Region>& start, std::size_t cost, const QuadratureOptions& options,
            const Measure& measure, const Split& split, const Judge& judge) -> Result<QuadratureResult> {
    std::priority_queue<Piece<Region>> pieces;
    std::size_t evaluations = 0;
    Sum value;
    Sum error;
    Sum size;  // of the values without their signs
    const auto add = [&](Region region, const Estimate& e) {
        value.add(e.value);
        error.add(e.error);
        size.add(std::abs(e.value));
        pieces.push({std::move(region), e});
    };
    for (Region region : start) {
        const auto e = measure(region);
        evaluations += cost;
        if (!e) {
            return make_error<QuadratureResult>(e.error());
        }
        add(std::move(region), *e);
    }
    bool split_once = false;
    while (true) {
        const Estimate total{value.total(), std::max(error.total(), 0.0)};
        if (!std::isfinite(total.value) || !std::isfinite(total.error)) {
            return make_error<QuadratureResult>(MathError::not_converged);
        }
        // The judge sees a singularity only when a piece is split. So that happens once, if it can, unless all
        // the error is rounding.
        const bool done = accurate(total, options);
        const auto answer = [&] { return QuadratureResult{total.value, total.error, evaluations}; };
        if (done && (split_once || total.error <= 100.0 * kEpsilon * size.total())) {
            return answer();
        }
        const Piece<Region> worst = pieces.top();
        pieces.pop();
        auto halves = split(worst.region);
        if (!halves || evaluations + 2 * cost > options.max_evaluations) {
            return done ? Result<QuadratureResult>{answer()} : make_error<QuadratureResult>(MathError::not_converged);
        }
        split_once = true;
        value.add(-worst.estimate.value);
        error.add(-worst.estimate.error);
        size.add(-std::abs(worst.estimate.value));
        auto& [left, right] = *halves;
        auto e1 = measure(left);
        auto e2 = measure(right);
        evaluations += 2 * cost;
        if (!e1 || !e2) {
            return make_error<QuadratureResult>(e1 ? e2.error() : e1.error());
        }
        // A change in the last digits is rounding, which is the same in small pieces as in large ones. It must not
        // pass for a singularity.
        const double difference = std::abs(e1->value + e2->value - worst.estimate.value);
        const double change = difference > 64.0 * kEpsilon * size.total() ? difference : 0.0;
        e1->error = judge(worst.estimate, *e1, change);
        e2->error = judge(worst.estimate, *e2, change);
        add(std::move(left), *e1);
        add(std::move(right), *e2);
    }
}

// The 21-point Kronrod rule and the 10-point Gauss rule inside it, on [-1, 1]: the nodes that are
// not negative. Computed to 60 digits from the Stieltjes polynomial; exact to degree 31.
struct KronrodNode {
    double node;
    double kronrod;
    double gauss;
};
constexpr std::array<KronrodNode, 10> kKronrod{{
    {0.99565716302580808074, 0.011694638867371874278, 0.0},
    {0.97390652851717172008, 0.032558162307964727479, 0.066671344308688137594},
    {0.930157491355708226, 0.054755896574351996031, 0.0},
    {0.86506336668898451073, 0.075039674810919952767, 0.14945134915058059315},
    {0.78081772658641689706, 0.093125454583697605535, 0.0},
    {0.67940956829902440623, 0.1093871588022976419, 0.219086362515982044},
    {0.56275713466860468334, 0.12349197626206585108, 0.0},
    {0.4333953941292471908, 0.13470921731147332593, 0.26926671930999635509},
    {0.29439286270146019813, 0.1427759385770600808, 0.0},
    {0.14887433898163121088, 0.14773910490133849137, 0.29552422471475287017},
}};
constexpr double kKronrodCentre = 0.14944555400291690566;
constexpr std::size_t kKronrodCost = 21;

// The Legendre polynomial of degree n > 0 at x.
constexpr auto legendre(int n, double x) -> double {
    double before = 1.0;
    double now = x;
    for (int k = 1; k < n; ++k) {
        before = std::exchange(now, ((2.0 * k + 1.0) * x * now - k * before) / (k + 1.0));
    }
    return now;
}
// The two rules differ by a multiple of the coefficient of P_20 in the function, and by those of higher
// even degree. That is a component of the error that crosses 0 as the panel moves over the function: there
// the rules agree by accident. These weights, applied to f(node) - f(-node), give the coefficient of P_19
// with the same multiple. For a wave the two are like sine and cosine, so that both are not small at once.
constexpr std::array<double, 10> kOdd = [] {
    double multiple = 0.0;
    for (const auto& [node, wk, wg] : kKronrod) {
        multiple += 2.0 * wg * legendre(20, node);
    }
    std::array<double, 10> out{};
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = 19.5 * multiple * kKronrod[i].kronrod * legendre(19, kKronrod[i].node);
    }
    return out;
}();
// With it the true error of 4 million integrals was at most 0.2 of the estimate, for smooth functions and for
// algebraic and logarithmic singularities at the ends (docs/reference/quadrature.md).
constexpr double kKronrodSafety = 10.0;

using Interval = std::pair<double, double>;

// A part of the range: x itself, or 1/|x - anchor| for a part that reaches to infinity. Near
// infinity the reciprocal is near 0, so that x keeps its full relative precision.
struct Panel {
    Interval interval;
    double anchor = 0.0;
    double toward = 0.0;  // 1 or -1 for the infinite end, 0 for x itself
};

auto kronrod(const Integrand& integrand, const Panel& panel) -> Result<Estimate> {
    const auto& interval = panel.interval;
    bool finite = true;
    const auto f = [&](double u) {
        const double value = integrand(panel.toward == 0.0 ? u : panel.anchor + panel.toward / u);
        finite = finite && std::isfinite(value);
        return panel.toward == 0.0 || value == 0.0 ? value : value / u / u;
    };
    const double half = 0.5 * interval.second - 0.5 * interval.first;
    const double centre = 0.5 * interval.first + 0.5 * interval.second;
    const double middle = f(centre);
    double fine = kKronrodCentre * middle;
    double coarse = 0.0;
    double magnitude = std::abs(fine);
    struct Sample {
        double left;
        double right;
        double weight;
    };
    std::vector<Sample> samples;
    for (const auto& [node, wk, wg] : kKronrod) {
        const Sample s{f(centre - half * node), f(centre + half * node), wk};
        fine += wk * (s.left + s.right);
        coarse += wg * (s.left + s.right);
        magnitude += wk * (std::abs(s.left) + std::abs(s.right));
        samples.push_back(s);
    }
    if (!std::isfinite(magnitude)) {
        return make_error<Estimate>(finite ? MathError::not_converged : MathError::domain_error);
    }
    // The estimate of QUADPACK: the difference of the rules is far too pessimistic for a smooth
    // function, so it is scaled by the variation of the function, with a floor for rounding.
    const double mean = 0.5 * fine;
    double variation = kKronrodCentre * std::abs(middle - mean);
    for (const auto& [left, right, weight] : samples) {
        variation += weight * (std::abs(left - mean) + std::abs(right - mean));
    }
    double odd = 0.0;
    for (const auto& [sample, weight] : std::views::zip(samples, kOdd)) {
        odd += weight * (sample.right - sample.left);
    }
    double error = std::hypot(fine - coarse, odd);
    if (variation > 0.0 && error > 0.0) {
        error = kKronrodSafety * variation * std::min(1.0, std::pow(200.0 * error / variation, 1.5));
    }
    error = std::max(error, 10.0 * kEpsilon * magnitude);
    return Estimate{half * fine, half * error, half * error};
}

auto bisect(const Panel& panel) -> std::optional<std::pair<Panel, Panel>> {
    const auto [a, b] = panel.interval;
    // Too few doubles are left for 21 distinct points, or their reciprocals overflow.
    if (b - a <= 64.0 * kEpsilon * std::max(std::abs(a), std::abs(b)) || b - a < 1e-300) {
        return std::nullopt;
    }
    std::pair<Panel, Panel> out{panel, panel};
    const double middle = 0.5 * a + 0.5 * b;
    out.first.interval.second = middle;
    out.second.interval.first = middle;
    return out;
}

// The pieces of [a, b] between the breakpoints that lie inside, or nothing if one is NaN.
auto split_at(double a, double b, std::vector<double> points) -> std::optional<std::vector<Interval>> {
    if (std::ranges::any_of(points, [](double p) { return std::isnan(p); })) {
        return std::nullopt;
    }
    std::erase_if(points, [=](double p) { return p <= a || p >= b; });
    points.append_range(std::array{a, b});
    std::ranges::sort(points);
    points.erase(std::ranges::unique(points).begin(), points.end());
    return points | std::views::adjacent<2> | std::views::transform([](const auto& p) {
               return Interval{std::get<0>(p), std::get<1>(p)};
           }) |
           std::ranges::to<std::vector>();
}

auto negated(Result<QuadratureResult> r) -> Result<QuadratureResult> {
    if (r) {
        r->value = -r->value;
    }
    return r;
}

// A sum of integrals: parts(options) computes all of them and adds them up. Each part meets the tolerance for
// itself, which is not enough where they cancel. They are then computed again, to the tolerance of the sum.
auto summed(const QuadratureOptions& options, const std::function<Result<QuadratureResult>(const QuadratureOptions&)>& parts)
    -> Result<QuadratureResult> {
    const auto met = [&](const QuadratureResult& r) -> Result<QuadratureResult> {
        return accurate({r.value, r.error}, options) ? Result<QuadratureResult>{r} : make_error<QuadratureResult>(MathError::not_converged);
    };
    return parts(options).and_then([&](const QuadratureResult& first) -> Result<QuadratureResult> {
        QuadratureOptions strict = options;
        strict.absolute = 0.5 * std::max(options.absolute, options.relative * std::abs(first.value));
        strict.relative = 0.0;
        if (accurate({first.value, first.error}, options) || !valid(strict) || first.evaluations >= options.max_evaluations) {
            return met(first);
        }
        strict.max_evaluations -= first.evaluations;
        return parts(strict).and_then([&](QuadratureResult second) {
            second.evaluations += first.evaluations;
            return met(second);
        });
    });
}

// The number of equal panels to start with. One panel would accept a function whose peak its 21
// points miss.
constexpr int kPanels = 8;

auto add_panels(std::vector<Panel>& out, const Interval& range, double anchor = 0.0, double toward = 0.0)
    -> void {
    double left = range.first;
    for (int k = 1; k <= kPanels; ++k) {
        const double right = k == kPanels
                                 ? range.second
                                 : std::lerp(range.first, range.second, static_cast<double>(k) / kPanels);
        if (right > left) {
            out.push_back({{left, right}, anchor, toward});
            left = right;
        }
    }
}

// The levels of the tanh-sinh rule: step 1, 1/2, 1/4, ...
constexpr int kLevels = 12;
constexpr int kFirstTestedLevel = 3;
// With the first factor the true error of 2 million integrals was at most 0.3 of the estimate, for functions that
// are smooth inside (docs/reference/quadrature.md). The second one belongs to the square of the last change but one.
constexpr double kDoubleSafety = 10.0;
constexpr double kSquare = 10.0;

// The samples of one side of the tanh-sinh rule, from which the part beyond the last one follows.
class Decay {
public:
    // The integrand times the distance from the end, at that distance.
    auto add(double distance, double size) -> void { samples_.push_back({std::log(distance), size}); }

    // What the integrand has between the end and the last sample. If distance * f falls like
    // distance^s, that is (distance * f) / s. A slope that is not positive means that the integral
    // diverges, or that the samples do not show otherwise. The slope is taken over a factor of at
    // least e^6 in the distance, because near the spacing of doubles single samples are rough.
    [[nodiscard]] auto beyond() const -> double {
        constexpr double kUnknown = std::numeric_limits<double>::infinity();
        if (samples_.empty()) {
            return kUnknown;
        }
        const double end = samples_.back().position;
        const auto largest_between = [&](double from, double to) {
            Sample best{.position = end, .size = -1.0};
            for (const Sample& s : samples_ | std::views::reverse) {
                if (s.position - end > to) {
                    break;
                }
                if (s.position - end >= from && s.size > best.size) {
                    best = s;
                }
            }
            return best;
        };
        const Sample near = largest_between(0.0, 1.0);
        if (near.size == 0.0) {
            return 0.0;
        }
        const auto reference = std::ranges::find_if(
            samples_ | std::views::reverse, [&](const Sample& s) { return s.position - end >= 6.0; });
        if (reference == std::ranges::end(samples_ | std::views::reverse)) {
            return kUnknown;
        }
        const Sample far = largest_between(reference->position - end, reference->position - end + 1.0);
        const double slope = std::log(far.size / near.size) / (far.position - near.position);
        // Logarithmic factors and rounding disturb the slope: twice the estimate.
        return slope > 0.0 ? 2.0 * near.size / slope : kUnknown;
    }

private:
    struct Sample {
        double position;
        double size;
    };
    std::vector<Sample> samples_;
};

// One side of the tanh-sinh rule over all levels. The first levels follow the terms to the end of
// the range even after they stop to count, because a second scale can lie beyond the first, as in
// 1 + 10^12 exp(-10^24 x). `reach` is the last place where a term counted.
struct Side {
    bool left;
    double reach = 1.0;
};

// Integrates over [a, b]. With `rounded`, a point that rounds to an end is not used, and what is
// left out there is added to the error.
auto double_exponential(const EndpointIntegrand& f, double a, double b,
                        const QuadratureOptions& options, bool rounded) -> Result<QuadratureResult> {
    const double half = 0.5 * b - 0.5 * a;
    const double centre = 0.5 * a + 0.5 * b;
    std::size_t evaluations = 0;
    bool finite = true;
    double cut_off = 0.0;   // what lies beyond the last usable point
    double magnitude = 0.0;
    Sum sum;
    const auto term = [&](double value) {
        finite = finite && std::isfinite(value);
        magnitude += std::abs(value);
        sum.add(value);
    };
    // One side, from the centre out: t = first, first + step, ...
    const auto walk = [&](Side& side, double first, double step, bool explore) {
        double previous = std::numeric_limits<double>::infinity();
        bool quiet = false;  // two terms in a row did not count
        Decay decay;
        for (double t = first; finite && evaluations < options.max_evaluations; t += step) {
            const double q = std::exp(-std::numbers::pi * std::sinh(t));
            const double distance = half * (2.0 * q / (1.0 + q));
            const double weight = half * std::numbers::pi * std::cosh(t) * 2.0 * q / ((1.0 + q) * (1.0 + q));
            const double x = side.left ? a + distance : b - distance;
            const bool at_end = side.left ? x == a : x == b;
            if (weight < std::numeric_limits<double>::min() ||
                distance < std::numeric_limits<double>::min() || (rounded && at_end)) {
                if (!quiet) {
                    cut_off += decay.beyond();
                }
                return;
            }
            const double other = (b - a) - distance;
            ++evaluations;
            const double sample = side.left ? f(x, distance, other) : f(x, other, distance);
            const double value = weight * sample;
            if (quiet && !std::isfinite(value)) {
                return;  // formulas often break down so close to the end, where nothing counts
            }
            term(value);
            const double size = std::abs(value);
            decay.add(distance, distance * std::abs(sample));
            // Terms that are all zero so far say nothing: the integrand may live nearer to the end.
            const double negligible = 1e-3 * kEpsilon * magnitude;
            quiet = t > 1.0 && magnitude > 0.0 && std::max(size, previous) <= negligible;
            if (size > negligible) {
                side.reach = std::max(side.reach, t);
            }
            if (quiet && !explore && t > side.reach) {
                return;
            }
            previous = size;
        }
    };
    ++evaluations;
    term(half * std::numbers::pi / 2.0 * f(centre, half, half));
    std::array<Side, 2> sides{Side{.left = true}, Side{.left = false}};
    double h = 1.0;
    double last = std::numeric_limits<double>::quiet_NaN();
    double last_change = std::numeric_limits<double>::quiet_NaN();
    for (int level = 0; level < kLevels; ++level) {
        cut_off = 0.0;
        for (Side& side : sides) {
            walk(side, h, level == 0 ? h : 2.0 * h, level <= kFirstTestedLevel);
        }
        if (!finite) {
            return make_error<QuadratureResult>(MathError::domain_error);
        }
        if (evaluations >= options.max_evaluations) {
            break;
        }
        const double value = h * sum.total();
        // Halving the step squares the relative error, so that a change far below the square of the one before
        // it is an accident: two levels can agree on a function that neither resolves.
        const double change = std::abs(value - last);
        const double square = last_change * std::min(1.0, kSquare * last_change / (h * magnitude));
        const double error = kDoubleSafety * std::max(change, square) + cut_off + 10.0 * kEpsilon * h * magnitude;
        if (level >= kFirstTestedLevel && accurate({value, error}, options)) {
            return QuadratureResult{value, error, evaluations};
        }
        last = value;
        last_change = change;
        h *= 0.5;
    }
    return make_error<QuadratureResult>(MathError::not_converged);
}

struct Box {
    std::vector<double> centre;
    std::vector<double> half;
    std::size_t axis = 0;  // the direction to split
};

// With it the true error of 500,000 integrals of smooth functions was at most 0.4 of the estimate
// (docs/reference/quadrature.md).
constexpr double kBoxSafety = 4.0;

// The rules of Genz and Malik (1980), degrees 7 and 5, scaled so that the weights sum to 1.
auto genz_malik(const FieldIntegrand& f, Box& box) -> Result<Estimate> {
    const auto n = static_cast<double>(box.centre.size());
    const double near = std::sqrt(9.0 / 70.0);
    const double far = std::sqrt(9.0 / 10.0);
    const double corner = std::sqrt(9.0 / 19.0);
    std::vector<double> point = box.centre;
    const double middle = f(point);
    double near_sum = 0.0;
    double far_sum = 0.0;
    double pair_sum = 0.0;
    double corner_sum = 0.0;
    double magnitude = std::abs(middle);
    double total_size = magnitude;
    double samples = 1.0;
    const auto sample = [&] {
        const double v = f(point);
        magnitude = std::max(magnitude, std::abs(v));
        total_size += std::abs(v);
        samples += 1.0;
        return v;
    };
    double roughest = -1.0;
    double total_roughness = 0.0;
    for (const auto& [axis, entry] : std::views::zip(point, box.centre, box.half) | std::views::enumerate) {
        auto& [x, c, w] = entry;
        const auto both = [&](double offset) {
            x = c - w * offset;
            const double left = sample();
            x = c + w * offset;
            const double sum = left + sample();
            x = c;
            return sum;
        };
        const double close = both(near);
        const double wide = both(far);
        near_sum += close;
        far_sum += wide;
        // The fourth difference; (near / far)^2 is 1/7.
        const double roughness = std::abs(close - 2.0 * middle - (wide - 2.0 * middle) / 7.0);
        total_roughness += roughness;
        if (roughness > roughest) {
            roughest = roughness;
            box.axis = static_cast<std::size_t>(axis);
        }
        for (auto&& [y, d, v] : std::views::zip(point, box.centre, box.half) | std::views::take(axis)) {
            for (const double sign : {-1.0, 1.0}) {
                y = d + sign * v * far;
                pair_sum += both(far);
            }
            y = d;
        }
    }
    for (std::size_t signs = 0; signs < std::size_t{1} << box.centre.size(); ++signs) {
        std::size_t rest = signs;
        for (auto&& [x, c, w] : std::views::zip(point, box.centre, box.half)) {
            x = c + (rest % 2 == 1 ? w : -w) * corner;
            rest /= 2;
        }
        corner_sum += sample();
    }
    if (!std::isfinite(magnitude)) {
        return make_error<Estimate>(MathError::domain_error);
    }
    const double volume = std::ranges::fold_left(box.half, 1.0, [](double p, double w) { return p * 2.0 * w; });
    const double fine = ((12824.0 - 9120.0 * n + 400.0 * n * n) * middle + 2940.0 * near_sum +
                         (1820.0 - 400.0 * n) * far_sum + 200.0 * pair_sum +
                         6859.0 * std::exp2(-n) * corner_sum) / 19683.0;
    const double coarse = ((729.0 - 950.0 * n + 50.0 * n * n) * middle + 367.5 * near_sum +
                           (132.5 - 50.0 * n) * far_sum + 25.0 * pair_sum) / 729.0;
    // The rules can agree by accident: their difference is a sum of terms of degree 6 with either
    // sign, which can cancel. The fourth differences are added without signs and cannot. Relative to the
    // mean size of the function, their power 3/2 is of degree 6 too.
    const double mean = total_size / samples;
    const double guard = mean > 0.0 ? total_roughness * std::sqrt(total_roughness / mean) : 0.0;
    const double error = volume * std::max(kBoxSafety * std::max(std::abs(fine - coarse), guard), 10.0 * kEpsilon * magnitude);
    return Estimate{volume * fine, error, error};
}

// The Gauss rule from the recurrence x p_k = b_{k+1} p_{k+1} + a_k p_k + b_k p_{k-1} of the
// orthonormal polynomials; `off_squared` starts with b_1^2, and `mass` is the integral of the
// weight. The nodes are the eigenvalues of the tridiagonal matrix, found by counting signs.
auto gauss_rule(const std::vector<double>& diagonal, const std::vector<double>& off_squared, double mass)
    -> GaussRule {
    // How many eigenvalues are below x, and p(x) / p'(x) for the characteristic polynomial p, the product
    // of the pivots.
    struct Count {
        std::size_t below;
        double newton;
    };
    const auto at = [&](double x) -> Count {
        std::size_t count = 0;
        double pivot = 1.0;
        double slope = 0.0;  // of the pivot
        double sum = 0.0;    // of slope / pivot: p' / p
        for (std::size_t i = 0; i < diagonal.size(); ++i) {
            const double part = off_squared[i] / pivot;
            slope = part * slope / pivot - 1.0;
            pivot = diagonal[i] - x - part;
            if (pivot == 0.0) {
                pivot = -kEpsilon * kEpsilon;
            }
            sum += slope / pivot;
            count += pivot < 0.0 ? 1 : 0;
        }
        return {count, 1.0 / sum};
    };
    double radius = 0.0;
    double before = 0.0;
    for (const auto [a, b2] : std::views::zip(diagonal, off_squared)) {
        radius = std::max(radius, std::abs(a) + 2.0 * std::sqrt(std::max(b2, before)));
        before = b2;
    }
    radius *= 2.0;
    GaussRule rule;
    for (std::size_t k = 0; k < diagonal.size(); ++k) {
        double low = rule.nodes.empty() ? -radius : rule.nodes.back();
        double high = radius;
        const double finest = 1e-3 * kEpsilon * radius;
        // Bisection; and once node k is alone between low and high, up to 12 steps of Newton, the last of
        // which is enclosed as closely as rounding lets it be.
        bool low_is_next = false;   // k eigenvalues are below low
        bool high_is_next = false;  // k + 1 are below high
        const auto split = [&](double x) {
            const Count c = at(x);
            if (c.below > k) {
                high = x;
                high_is_next = c.below == k + 1;
            } else {
                low = x;
                low_is_next = c.below == k;
            }
            return c.newton;
        };
        const auto inside = [&](double x) { return x > low && x < high; };
        int newton_steps = 0;
        double next = std::numeric_limits<double>::quiet_NaN();
        while (true) {
            const double middle = 0.5 * low + 0.5 * high;
            if (middle <= low || middle >= high || high - low < finest) {
                break;
            }
            const double x = inside(next) ? next : middle;
            const double step = split(x);
            next = std::numeric_limits<double>::quiet_NaN();
            if (low_is_next && high_is_next && newton_steps < 12) {
                ++newton_steps;
                next = x - step;
                if (std::abs(step) < 1e-8 * radius) {
                    newton_steps = 12;
                    const double margin = 4.0 * (kEpsilon * std::abs(next) + finest);
                    for (const double side : {next - margin, next + margin}) {
                        if (inside(side)) {
                            split(side);
                        }
                    }
                }
            }
        }
        const double x = 0.5 * low + 0.5 * high;
        // The weight is mass / sum of p_j(x)^2 with p_0 = 1.
        double previous = 0.0;
        double current = 1.0;
        double squares = 1.0;
        for (std::size_t i = 1; i < diagonal.size(); ++i) {
            const auto before_it = i - 1;
            previous = std::exchange(current, ((x - diagonal[before_it]) * current - std::sqrt(off_squared[before_it]) * previous) /
                                                  std::sqrt(off_squared[i]));
            squares += current * current;
            if (squares > 1e300) {
                break;
            }
        }
        rule.nodes.push_back(x);
        rule.weights.push_back(squares > 1e300 ? 0.0 : mass / squares);
    }
    return rule;
}

// Gamma(x + 1) without the overflow of one factor alone when used in ratios: the arguments here
// are below 103, where tgamma is finite.
auto factorial(double x) -> double { return std::tgamma(x + 1.0); }

auto valid_exponent(double x) -> bool { return x > -1.0 && x <= 50.0; }
auto valid_size(std::size_t n) -> bool { return n >= 1 && n <= kMaxGaussPoints; }

}  // namespace

auto integrate_adaptive(const Integrand& f, double a, double b, const QuadratureOptions& options)
    -> Result<QuadratureResult> {
    if (std::isnan(a) || std::isnan(b) || !valid(options)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    if (a > b) {
        return negated(integrate_adaptive(f, b, a, options));
    }
    if (a == b) {
        return QuadratureResult{0.0, 0.0, 0};
    }
    if (std::isfinite(a) && std::isfinite(b) && std::isinf(b - a)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    // The outermost finite points anchor the infinite ends. Next to its anchor each end has a part
    // of length 1 in x itself, where the spacing of doubles is finest.
    std::vector<double> points = options.breakpoints;
    if (std::isinf(a) && std::isinf(b) && std::ranges::none_of(points, [](double p) { return std::isfinite(p); })) {
        points.push_back(0.0);
    }
    const auto pieces = split_at(a, b, std::move(points));
    if (!pieces) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    std::vector<Panel> panels;
    for (const auto& [left, right] : *pieces) {
        if (std::isfinite(left) && std::isfinite(right)) {
            add_panels(panels, {left, right});
        } else if (std::isinf(right)) {
            add_panels(panels, {left, left + 1.0});
            add_panels(panels, {0.0, 1.0}, left, 1.0);
        } else {
            add_panels(panels, {right - 1.0, right});
            add_panels(panels, {0.0, 1.0}, right, -1.0);
        }
    }
    return refine(panels, kKronrodCost, options, [&f](const Panel& p) { return kronrod(f, p); }, bisect,
                  remaining_error);
}

auto integrate_endpoint_distances(const EndpointIntegrand& f, double a, double b,
                                  const QuadratureOptions& options) -> Result<QuadratureResult> {
    if (!std::isfinite(b - a) || !valid(options) || !options.breakpoints.empty()) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    if (a > b) {
        const EndpointIntegrand swapped = [&f](double x, double from_b, double to_a) {
            return f(x, to_a, from_b);
        };
        return negated(double_exponential(swapped, b, a, options, false));
    }
    return a == b ? QuadratureResult{0.0, 0.0, 0} : double_exponential(f, a, b, options, false);
}

auto integrate_endpoint_singular(const Integrand& f, double a, double b, const QuadratureOptions& options)
    -> Result<QuadratureResult> {
    if (!std::isfinite(b - a) || !valid(options)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    if (a > b) {
        return negated(integrate_endpoint_singular(f, b, a, options));
    }
    if (a == b) {
        return QuadratureResult{0.0, 0.0, 0};
    }
    const auto pieces = split_at(a, b, options.breakpoints);
    if (!pieces) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    const EndpointIntegrand plain = [&f](double x, double, double) { return f(x); };
    return summed(options, [&](QuadratureOptions each) {
        each.absolute /= static_cast<double>(pieces->size());
        return try_fold(*pieces, QuadratureResult{0.0, 0.0, 0}, [&](const QuadratureResult& total, const Interval& piece) {
            return double_exponential(plain, piece.first, piece.second, each, true).transform([&](const QuadratureResult& r) {
                each.max_evaluations -= std::min(each.max_evaluations, r.evaluations);
                return QuadratureResult{total.value + r.value, total.error + r.error, total.evaluations + r.evaluations};
            });
        });
    });
}

auto integrate_principal_value(const Integrand& f, double a, double b, double pole,
                               const QuadratureOptions& options) -> Result<QuadratureResult> {
    if (!std::isfinite(b - a) || !(a < pole && pole < b) || !valid(options)) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    // Around the pole the odd part cancels, which leaves (f(pole + t) - f(pole - t)) / t. The
    // longer side has a rest without a pole.
    const double reach = std::min(pole - a, b - pole);
    const auto odd_part = [&](double t) { return (f(pole + t) - f(pole - t)) / t; };
    const auto quotient = [&](double x) { return f(x) / (x - pole); };
    const bool right = b - pole > pole - a;
    return summed(options, [&](QuadratureOptions half) {
        half.absolute *= 0.5;
        QuadratureOptions around = half;
        std::ranges::transform(half.breakpoints, around.breakpoints.begin(), [&](double p) { return std::abs(p - pole); });
        return zip_results(integrate_adaptive(odd_part, 0.0, reach, around),
                           integrate_adaptive(quotient, right ? pole + reach : a, right ? b : pole - reach, half))
            .transform(unpacked([](const QuadratureResult& symmetric, const QuadratureResult& rest) {
                return QuadratureResult{symmetric.value + rest.value, symmetric.error + rest.error,
                                        symmetric.evaluations + rest.evaluations};
            }));
    });
}

auto integrate_box(const FieldIntegrand& f, std::span<const double> lower, std::span<const double> upper,
                   const QuadratureOptions& options) -> Result<QuadratureResult> {
    const std::size_t n = lower.size();
    if (n < 2 || n > 15 || upper.size() != n || !valid(options) || !options.breakpoints.empty()) {
        return make_error<QuadratureResult>(MathError::domain_error);
    }
    Box whole;
    double sign = 1.0;
    for (const auto [a, b] : std::views::zip(lower, upper)) {
        if (!std::isfinite(b - a)) {
            return make_error<QuadratureResult>(MathError::domain_error);
        }
        sign *= b < a ? -1.0 : 1.0;
        whole.centre.push_back(0.5 * a + 0.5 * b);
        whole.half.push_back(0.5 * std::abs(b - a));
    }
    if (std::ranges::contains(whole.half, 0.0)) {
        return QuadratureResult{0.0, 0.0, 0};
    }
    const auto split = [](const Box& box) -> std::optional<std::pair<Box, Box>> {
        std::pair<Box, Box> out{box, box};
        const double quarter = 0.5 * box.half[box.axis];
        const double c = box.centre[box.axis];
        if (quarter <= 64.0 * kEpsilon * std::abs(c) || quarter < std::numeric_limits<double>::min()) {
            return std::nullopt;
        }
        out.first.half[box.axis] = quarter;
        out.second.half[box.axis] = quarter;
        out.first.centre[box.axis] = c - quarter;
        out.second.centre[box.axis] = c + quarter;
        return out;
    };
    const std::size_t cost = 1 + 4 * n + 2 * n * (n - 1) + (std::size_t{1} << n);
    // As many halvings to start with as there are directions, and at least 4, for a quarter of the evaluations at
    // most: the points of a few boxes miss too much of a function that has a corner or a peak.
    const std::size_t halvings = std::max<std::size_t>(4, n);
    std::vector<Box> boxes{std::move(whole)};
    std::size_t used = 0;
    for (std::size_t k = 0; k < halvings && used + 3 * boxes.size() * cost <= options.max_evaluations / 4; ++k) {
        std::vector<Box> halves;
        for (Box& box : boxes) {
            if (const auto e = genz_malik(f, box); !e) {  // it finds the direction to split
                return e.transform([](const Estimate&) { return QuadratureResult{}; });
            }
            auto two = split(box);
            if (!two) {
                return make_error<QuadratureResult>(MathError::not_converged);
            }
            halves.push_back(std::move(two->first));
            halves.push_back(std::move(two->second));
        }
        used += boxes.size() * cost;
        boxes = std::move(halves);
    }
    QuadratureOptions rest = options;
    rest.max_evaluations -= used;
    // The change of the total by a split is nearly the true error of the box. Where the estimate was below half
    // of that, those of the two halves are raised in the same proportion.
    const auto judge = [](const Estimate& parent, const Estimate& child, double change) {
        return child.error * std::max(1.0, 2.0 * change / parent.error);
    };
    auto r = refine(boxes, cost, rest, [&f](Box& box) { return genz_malik(f, box); }, split, judge)
                 .transform([used](QuadratureResult total) {
                     total.evaluations += used;
                     return total;
                 });
    return sign < 0.0 ? negated(std::move(r)) : r;
}

auto gauss_jacobi(std::size_t n, double alpha, double beta) -> Result<GaussRule> {
    if (!valid_size(n) || !valid_exponent(alpha) || !valid_exponent(beta)) {
        return make_error<GaussRule>(MathError::domain_error);
    }
    const double s = alpha + beta;
    std::vector<double> diagonal;
    std::vector<double> off_squared{0.0};
    for (std::size_t i = 0; i < n; ++i) {
        const auto k = static_cast<double>(i);
        const double m = 2.0 * k + s;
        diagonal.push_back(i == 0 ? (beta - alpha) / (s + 2.0)
                                  : (beta - alpha) * (beta + alpha) / (m * (m + 2.0)));
        const double j = k + 1.0;
        const double p = 2.0 * j + s;
        // For j = 1 the factor j + s cancels against p - 1, and both vanish when s = -1.
        off_squared.push_back(i == 0 ? 4.0 * (1.0 + alpha) * (1.0 + beta) / (p * p * (p + 1.0))
                                     : 4.0 * j * (j + alpha) * (j + beta) * (j + s) /
                                           (p * p * (p + 1.0) * (p - 1.0)));
    }
    const double mass = std::exp2(s + 1.0) * (factorial(alpha) / factorial(s + 1.0)) * factorial(beta);
    return gauss_rule(diagonal, off_squared, mass);
}
auto gauss_legendre(std::size_t n) -> Result<GaussRule> { return gauss_jacobi(n, 0.0, 0.0); }

auto gauss_laguerre(std::size_t n, double alpha) -> Result<GaussRule> {
    if (!valid_size(n) || !valid_exponent(alpha)) {
        return make_error<GaussRule>(MathError::domain_error);
    }
    std::vector<double> diagonal;
    std::vector<double> off_squared{0.0};
    for (std::size_t i = 0; i < n; ++i) {
        const auto k = static_cast<double>(i);
        diagonal.push_back(2.0 * k + alpha + 1.0);
        off_squared.push_back((k + 1.0) * (k + 1.0 + alpha));
    }
    return gauss_rule(diagonal, off_squared, factorial(alpha));
}

auto gauss_hermite(std::size_t n) -> Result<GaussRule> {
    if (!valid_size(n)) {
        return make_error<GaussRule>(MathError::domain_error);
    }
    std::vector<double> off_squared{0.0};
    for (std::size_t i = 1; i <= n; ++i) {
        off_squared.push_back(0.5 * static_cast<double>(i));
    }
    return gauss_rule(std::vector<double>(n, 0.0), off_squared, 1.0 / std::numbers::inv_sqrtpi);
}

}  // namespace nimblecas
