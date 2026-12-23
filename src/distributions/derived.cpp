// Distributions made from others: truncated, mixture, affine image, order statistic, finite.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {

using Derived = std::optional<Result<LawPtr>>;

auto order(std::size_t n) -> double { return static_cast<double>(n); }

auto affine_law(const LawPtr& base, double a, double b) -> Result<LawPtr> {
    if (const Derived special = base->affine(a, b)) {
        return *special;
    }
    if (base->discrete() && !base->lattice()) {
        return make_error<LawPtr>(MathError::not_implemented);
    }
    return located(std::format("affine({}, {}, {})", a, b, base->describe()), {}, base, b, a);
}

auto from_both(double log_lower, double log_upper) -> Tails {
    // Each logarithm is right on its own; take the plain numbers from the smaller one.
    Tails t = log_lower < log_upper ? from_log_lower(log_lower) : from_log_upper(log_upper);
    t.log_lower = std::min(log_lower, 0.0);
    t.log_upper = std::min(log_upper, 0.0);
    return t;
}

class TruncatedLaw final : public Law {
public:
    TruncatedLaw(LawPtr base, Range range, double log_mass)
        : base_(std::move(base)), range_(range), log_mass_(log_mass) {}

    [[nodiscard]] auto describe() const -> std::string override {
        return std::format("truncated({}, {}, {})", base_->describe(), range_.lower, range_.upper);
    }
    [[nodiscard]] auto range() const -> Range override { return range_; }
    [[nodiscard]] auto discrete() const -> bool override { return base_->discrete(); }
    [[nodiscard]] auto lattice() const -> bool override { return base_->lattice(); }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return log_density_at(*base_, x).transform([this](double v) { return v - log_mass_; });
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        // The part above x starts at the next point of a discrete law.
        return parts(x, lattice() ? x + 1.0 : (discrete() ? std::nextafter(x, kInf) : x));
    }
    [[nodiscard]] auto left_tails(double x) const -> Result<Tails> override {
        return parts(discrete() ? std::nextafter(x, -kInf) : x, x);
    }
    [[nodiscard]] auto one_peak() const -> bool override { return base_->one_peak(); }
    [[nodiscard]] auto moment_limit() const -> double override {
        return std::isfinite(range_.lower) && std::isfinite(range_.upper) ? kInf : base_->moment_limit();
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return base_->mode().and_then([this](double m) -> Result<double> {
            const double nearest = std::clamp(m, range_.lower, range_.upper);
            if (nearest == m) {
                return m;
            }
            // Past the only peak the density falls, so the nearest point wins, if the end is a point.
            const bool known = base_->one_peak() && log_density_at(*this, nearest).value_or(-kInf) > -kInf;
            return known ? Result<double>{nearest} : make_error<double>(MathError::not_implemented);
        });
    }
    [[nodiscard]] auto costly_tails() const -> bool override { return base_->costly_tails(); }
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double> override {
        if (discrete()) {
            return Law::expectation(g);
        }
        if (base_->costly_tails()) {
            return density_expectation(*this, g);
        }
        if (log_mass_ < -600.0) {
            return by_density(g);
        }
        return tails_at(*base_, range_.lower).and_then([&](const Tails& low) {
            return tails_at(*base_, range_.upper).and_then([&](const Tails& high) -> Result<double> {
                const double mass = std::exp(log_mass_);
                if (mass < 1e-4 * std::min(high.lower, low.upper)) {
                    return by_density(g);  // too narrow for differences of probabilities
                }
                const auto side = [&](bool upper, double from, double to) {
                    if (from < to && to - from < 1e-12 * mass) {
                        // An end at the median, up to rounding: nothing for a quadrature to resolve.
                        return quantile_at(*base_, {.p = std::midpoint(from, to), .upper = upper}).and_then([&](double x) {
                            const double value = g(x);
                            return std::isfinite(value) ? Result<double>{(to - from) * value} : make_error<double>(MathError::domain_error);
                        });
                    }
                    return from < to ? partial_expectation(*base_, g, upper, from, to) : Result<double>{0.0};
                };
                return side(false, low.lower, std::min(high.lower, 0.5)).and_then([&](double below) {
                    return side(true, high.upper, std::min(low.upper, 0.5)).transform([&](double above) {
                        return (below + above) / mass;
                    });
                });
            });
        });
    }
    [[nodiscard]] auto truncated(double lower, double upper) const -> Derived override {
        return truncated_law(base_, std::max(lower, range_.lower), std::min(upper, range_.upper));
    }

    [[nodiscard]] static auto truncated_law(const LawPtr& base, double lower, double upper) -> Result<LawPtr> {
        if (const Derived special = base->truncated(lower, upper)) {
            return *special;
        }
        const auto [lowest, highest] = base->range();
        const Range range{std::max(lowest, base->lattice() ? std::ceil(lower) : lower),
                          std::min(highest, base->lattice() ? std::floor(upper) : upper)};
        return log_interval(*base, range.lower, range.upper).and_then([&](double log_mass) -> Result<LawPtr> {
            if (!std::isfinite(log_mass)) {
                return make_error<LawPtr>(MathError::domain_error);
            }
            return std::make_shared<TruncatedLaw>(base, range, log_mass);
        });
    }

private:
    [[nodiscard]] auto by_density(const RealFunction& g) const -> Result<double> {
        QuadratureOptions options;
        for (const double p : {0.1, 0.5, 0.9, 0.999}) {
            // Only a hint where to look, so a missing one does no harm.
            const double x = quantile_at(*this, {.p = p}).value_or(range_.lower);
            if (x > range_.lower && x < range_.upper && (options.breakpoints.empty() || x > options.breakpoints.back())) {
                options.breakpoints.push_back(x);
            }
        }
        const auto weighted = [&](double x) {
            return log_density_at(*this, x)
                .transform([&](double v) { return g(x) * std::exp(v); })
                .value_or(std::numeric_limits<double>::quiet_NaN());
        };
        return integrate_adaptive(weighted, range_.lower, range_.upper, options)
            .transform([](const QuadratureResult& r) { return r.value; });
    }
    [[nodiscard]] auto parts(double last, double next) const -> Result<Tails> {
        return log_interval(*base_, range_.lower, last).and_then([&](double below) {
            return log_interval(*base_, next, range_.upper).transform([&](double above) {
                return from_both(below - log_mass_, above - log_mass_);
            });
        });
    }
    LawPtr base_;
    Range range_;
    double log_mass_;
};

struct Component {
    double weight;  // the weights add to 1
    LawPtr law;
};

class MixtureLaw final : public Law {
public:
    explicit MixtureLaw(std::vector<Component> parts) : parts_(std::move(parts)) {}

    [[nodiscard]] auto describe() const -> std::string override {
        std::string text;
        for (const auto& [weight, law] : parts_) {
            text += std::format("{}{} * {}", text.empty() ? "" : " + ", weight, law->describe());
        }
        return std::format("mixture({})", text);
    }
    [[nodiscard]] auto range() const -> Range override {
        Range all{kInf, -kInf};
        for (const auto& [_, law] : parts_) {
            const auto [low, high] = law->range();
            all = {std::min(all.lower, low), std::max(all.upper, high)};
        }
        return all;
    }
    [[nodiscard]] auto discrete() const -> bool override { return parts_.front().law->discrete(); }
    [[nodiscard]] auto lattice() const -> bool override {
        return std::ranges::all_of(parts_, [](const Component& c) { return c.law->lattice(); });
    }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        double sum = -kInf;
        for (const auto& [weight, law] : parts_) {
            const auto v = log_density_at(*law, x);
            if (!v) {
                return v;
            }
            sum = log_add(sum, std::log(weight) + *v);
        }
        return sum;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return added([x](const Law& law) { return tails_at(law, x); });
    }
    [[nodiscard]] auto left_tails(double x) const -> Result<Tails> override {
        return added([x](const Law& law) { return left_tails_at(law, x); });
    }
    [[nodiscard]] auto moment_limit() const -> double override {
        return std::ranges::min(parts_ | std::views::transform([](const Component& c) { return c.law->moment_limit(); }));
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return averaged([n](const Law& law) { return raw_moment_of(law, n); });
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        return raw_moment_of(*this, 1).and_then([&](double mean) {
            // E[(X_i - m)^n] around the mean of the component first, which avoids cancellation.
            return averaged([&](const Law& law) {
                return raw_moment_of(law, 1).and_then([&](double own) -> Result<double> {
                    double sum = 0.0;
                    double choose = 1.0;
                    for (std::size_t k = 0; k <= n; ++k) {
                        const auto m = central_moment_of(law, k);
                        if (!m) {
                            return m;
                        }
                        sum += choose * std::pow(own - mean, order(n - k)) * *m;
                        choose = std::round(choose * order(n - k) / order(k + 1));
                    }
                    return finite_result(sum);
                });
            });
        });
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return make_error<double>(MathError::not_implemented);
    }
    [[nodiscard]] auto costly_tails() const -> bool override {
        return std::ranges::any_of(parts_, [](const Component& c) { return c.law->costly_tails(); });
    }
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double> override {
        return averaged([&](const Law& law) { return law.expectation(g); });
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        double left = rng.next_unit();
        for (const auto& [weight, law] : parts_) {
            left -= weight;
            if (left < 0.0) {
                return law->draw(rng);
            }
        }
        return parts_.back().law->draw(rng);
    }
    [[nodiscard]] auto affine(double a, double b) const -> Derived override {
        std::vector<Component> images;
        for (const auto& [weight, law] : parts_) {
            const auto image = affine_law(law, a, b);
            if (!image) {
                return image;
            }
            images.emplace_back(weight, *image);
        }
        return std::make_shared<MixtureLaw>(std::move(images));
    }
    [[nodiscard]] auto truncated(double lower, double upper) const -> Derived override {
        std::vector<Component> kept;
        double highest = -kInf;
        for (const auto& [weight, law] : parts_) {
            const auto log_mass = log_interval(*law, lower, upper);
            if (!log_mass) {
                return std::unexpected(log_mass.error());
            }
            if (std::isinf(*log_mass)) {
                continue;
            }
            const auto part = TruncatedLaw::truncated_law(law, lower, upper);
            if (!part) {
                return part;
            }
            kept.emplace_back(std::log(weight) + *log_mass, *part);
            highest = std::max(highest, kept.back().weight);
        }
        if (kept.empty()) {
            return make_error<LawPtr>(MathError::domain_error);
        }
        // The masses may be tiny, so the new weights come from their logarithms.
        for (Component& c : kept) {
            c.weight = std::exp(c.weight - highest);
        }
        return normalized(std::move(kept));
    }

    [[nodiscard]] static auto normalized(std::vector<Component> parts) -> LawPtr {
        std::erase_if(parts, [](const Component& c) { return c.weight == 0.0; });
        const double total = std::ranges::fold_left(parts, 0.0, [](double s, const Component& c) { return s + c.weight; });
        for (Component& c : parts) {
            c.weight /= total;
        }
        return std::make_shared<MixtureLaw>(std::move(parts));
    }

private:
    template <class F>
    [[nodiscard]] auto averaged(F f) const -> Result<double> {
        Accumulator sum;
        for (const auto& [weight, law] : parts_) {
            const Result<double> v = f(*law);
            if (!v) {
                return v;
            }
            sum.add(weight * *v);
        }
        return finite_result(sum.total());
    }
    template <class F>
    [[nodiscard]] auto added(F f) const -> Result<Tails> {
        double lower = -kInf;
        double upper = -kInf;
        for (const auto& [weight, law] : parts_) {
            const Result<Tails> t = f(*law);
            if (!t) {
                return t;
            }
            lower = log_add(lower, std::log(weight) + t->log_lower);
            upper = log_add(upper, std::log(weight) + t->log_upper);
        }
        return from_both(lower, upper);
    }
    std::vector<Component> parts_;
};

// The k-th smallest of n: P(X_(k) <= x) is the beta(k, n - k + 1) CDF at F(x).
class OrderStatisticLaw final : public Law {
public:
    OrderStatisticLaw(LawPtr base, double k, double n) : base_(std::move(base)), a_(k), b_(n - k + 1.0) {}

    [[nodiscard]] auto describe() const -> std::string override {
        return std::format("order_statistic({}, {}, {})", base_->describe(), a_, a_ + b_ - 1.0);
    }
    [[nodiscard]] auto range() const -> Range override { return base_->range(); }
    [[nodiscard]] auto discrete() const -> bool override { return base_->discrete(); }
    [[nodiscard]] auto lattice() const -> bool override { return base_->lattice(); }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (discrete()) {
            return left_tails_at(*this, x).and_then([&](const Tails& before) {
                return tails_at(*this, x).transform([&](const Tails& at) {
                    return at.lower < 0.5 ? log_subtract(at.log_lower, before.log_lower)
                                          : log_subtract(before.log_upper, at.log_upper);
                });
            });
        }
        return tails_at(*base_, x).and_then([&](const Tails& t) {
            return log_density_at(*base_, x).transform([&](double v) {
                if (std::isinf(t.log_lower) || std::isinf(t.log_upper)) {
                    const double exponent = std::isinf(t.log_lower) ? a_ : b_;
                    return exponent == 1.0 ? v - log_beta(a_, b_) : -kInf;
                }
                return log_binomial_term(a_, b_, point(t)) - std::log(1.0 / a_ + 1.0 / b_) - t.log_lower -
                       t.log_upper + v;
            });
        });
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return tails_at(*base_, x).and_then([this](const Tails& t) { return image(t); });
    }
    [[nodiscard]] auto left_tails(double x) const -> Result<Tails> override {
        return left_tails_at(*base_, x).and_then([this](const Tails& t) { return image(t); });
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        if (discrete()) {
            return std::nullopt;
        }
        // The probability scale of the base first, from whichever end is nearer.
        return quantile_at(*beta_law(a_, b_), level).and_then([&](double p) {
            if (p < 0.5 && p > 0.0) {
                return quantile_at(*base_, {.p = p});
            }
            return quantile_at(*beta_law(b_, a_), {.p = level.p, .upper = !level.upper}).and_then([&](double q) {
                return q > 0.0 && q < 1.0 ? quantile_at(*base_, {.p = q, .upper = true})
                                          : make_error<double>(MathError::overflow);
            });
        });
    }
    [[nodiscard]] auto moment_limit() const -> double override {
        // An algebraic tail of index m has index m k at the lower end and m (n - k + 1) at the upper.
        const auto [low, high] = base_->range();
        const double lower = std::isfinite(low) ? kInf : a_;
        const double upper = std::isfinite(high) ? kInf : b_;
        return base_->moment_limit() * std::min(lower, upper);
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return make_error<double>(MathError::not_implemented);
    }
    [[nodiscard]] auto costly_tails() const -> bool override { return base_->costly_tails(); }
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double> override {
        if (discrete() || a_ + b_ > 50.0) {
            return Law::expectation(g);
        }
        // An expectation of the base, with a weight that is smooth and not narrow for few variables.
        const double log_front = -log_beta(a_, b_);
        return base_->expectation([&](double x) {
            return g(x) * tails_at(*base_, x)
                              .transform([&](const Tails& t) {
                                  return std::exp(log_front) * std::pow(t.lower, a_ - 1.0) * std::pow(t.upper, b_ - 1.0);
                              })
                              .value_or(std::numeric_limits<double>::quiet_NaN());
        });
    }

private:
    [[nodiscard]] static auto point(const Tails& t) -> UnitPoint {
        return {t.lower, t.upper, t.log_lower, t.log_upper};
    }
    [[nodiscard]] auto image(const Tails& t) const -> Result<Tails> {
        if (std::isinf(t.log_lower) || std::isinf(t.log_upper)) {
            return t;
        }
        return beta_tails(a_, b_, point(t));
    }
    LawPtr base_;
    double a_;
    double b_;
};

struct Atom {
    double x;
    double mass;
    Tails tails;  // at x
};

// Finitely many points.
class FiniteLaw final : public Law {
public:
    // Sorts the points, joins equal ones, drops those without mass and scales the masses to 1.
    FiniteLaw(std::string_view name, std::vector<std::pair<double, double>> points) : name_(name) {
        std::ranges::sort(points);
        Accumulator total;
        for (const auto& [x, mass] : points) {
            total.add(mass);
            if (mass > 0.0 && !atoms_.empty() && atoms_.back().x == x) {
                atoms_.back().mass += mass;
            } else if (mass > 0.0) {
                atoms_.emplace_back(x + 0.0, mass);
            }
        }
        Accumulator below;
        for (Atom& a : atoms_) {
            a.mass /= total.total();
            below.add(a.mass);
            a.tails.lower = below.total();
        }
        Accumulator above;
        for (Atom& a : atoms_ | std::views::reverse) {
            a.tails = above.total() < 0.5 ? from_upper(above.total()) : from_lower(a.tails.lower);
            above.add(a.mass);
        }
    }

    [[nodiscard]] auto describe() const -> std::string override {
        return std::format("{}({} points)", name_, atoms_.size());
    }
    [[nodiscard]] auto range() const -> Range override { return {atoms_.front().x, atoms_.back().x}; }
    [[nodiscard]] auto discrete() const -> bool override { return true; }
    [[nodiscard]] auto lattice() const -> bool override { return false; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const auto at = std::ranges::lower_bound(atoms_, x, {}, &Atom::x);
        return at != atoms_.end() && at->x == x ? std::log(at->mass) : -kInf;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return before(std::ranges::upper_bound(atoms_, x, {}, &Atom::x));
    }
    [[nodiscard]] auto left_tails(double x) const -> Result<Tails> override {
        return before(std::ranges::lower_bound(atoms_, x, {}, &Atom::x));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        const auto at = std::ranges::find_if(atoms_, [&](const Atom& a) { return reached(a.tails, level); });
        return at != atoms_.end() ? at->x : atoms_.back().x;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        const auto top = std::ranges::max_element(atoms_, {}, &Atom::mass);
        // Masses are rounded sums, so equal ones may differ in the last digits.
        const auto rivals = std::ranges::count_if(
            atoms_, [&](const Atom& a) { return a.mass >= top->mass * (1.0 - 1e-13); });
        return rivals == 1 ? Result<double>{top->x} : make_error<double>(MathError::undefined_value);
    }
    [[nodiscard]] auto expectation(const RealFunction& g) const -> Result<double> override {
        Accumulator sum;
        for (const Atom& a : atoms_) {
            const double v = g(a.x);
            if (!std::isfinite(v)) {
                return make_error<double>(MathError::domain_error);
            }
            sum.add(a.mass * v);
        }
        return finite_result(sum.total());
    }
    [[nodiscard]] auto affine(double a, double b) const -> Derived override {
        return rebuilt([=](const Atom& atom) { return std::pair{a * atom.x + b, atom.mass}; });
    }
    [[nodiscard]] auto truncated(double lower, double upper) const -> Derived override {
        return rebuilt([=](const Atom& atom) {
            return std::pair{atom.x, atom.x >= lower && atom.x <= upper ? atom.mass : 0.0};
        });
    }
    [[nodiscard]] auto ordered(double k, double n) const -> Derived override {
        std::vector<std::pair<double, double>> points;
        Tails previous = from_lower(0.0);
        for (const Atom& a : atoms_) {
            const auto t = a.tails.upper == 0.0
                               ? Result<Tails>{from_upper(0.0)}
                               : beta_tails(k, n - k + 1.0, {a.tails.lower, a.tails.upper, a.tails.log_lower,
                                                             a.tails.log_upper});
            if (!t) {
                return std::unexpected(t.error());
            }
            points.emplace_back(a.x, std::max(0.0, t->lower < 0.5 ? t->lower - previous.lower
                                                                  : previous.upper - t->upper));
            previous = *t;
        }
        return std::make_shared<FiniteLaw>("finite", std::move(points));
    }

    // Checks the points first.
    [[nodiscard]] static auto make(std::string_view name, std::vector<std::pair<double, double>> points)
        -> Result<LawPtr> {
        double total = 0.0;
        for (const auto& [x, mass] : points) {
            if (!std::isfinite(x) || !std::isfinite(mass) || mass < 0.0) {
                return make_error<LawPtr>(MathError::domain_error);
            }
            total += mass;
        }
        if (!(total > 0.0)) {
            return make_error<LawPtr>(MathError::domain_error);
        }
        return std::isfinite(total) ? Result<LawPtr>{std::make_shared<FiniteLaw>(name, std::move(points))}
                                    : make_error<LawPtr>(MathError::overflow);
    }

private:
    template <class F>
    [[nodiscard]] auto rebuilt(F f) const -> Result<LawPtr> {
        return make("finite", atoms_ | std::views::transform(f) | std::ranges::to<std::vector>());
    }
    [[nodiscard]] auto before(std::vector<Atom>::const_iterator end) const -> Tails {
        return end == atoms_.begin() ? from_lower(0.0) : std::prev(end)->tails;
    }
    std::string name_;
    std::vector<Atom> atoms_;
};

auto wrap(const Result<LawPtr>& law) -> Result<Distribution> { return law.transform(DistributionAccess::make); }

}  // namespace

auto truncated_distribution(const Distribution& x, double lower, double upper) -> Result<Distribution> {
    if (!(lower <= upper)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return wrap(TruncatedLaw::truncated_law(DistributionAccess::law(x), lower, upper));
}

auto mixture_distribution(std::span<const double> weights, std::span<const Distribution> components)
    -> Result<Distribution> {
    const auto usable = [](double w) { return std::isfinite(w) && w >= 0.0; };
    if (components.empty() || weights.size() != components.size() || !std::ranges::all_of(weights, usable) ||
        std::ranges::max(weights) == 0.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    const double largest = std::ranges::max(weights);  // scaled first, so that the sum cannot overflow
    std::vector<Component> parts;
    for (const auto& [weight, component] : std::views::zip(weights, components)) {
        parts.emplace_back(weight / largest, DistributionAccess::law(component));
        if (parts.back().law->discrete() != parts.front().law->discrete()) {
            return make_error<Distribution>(MathError::domain_error);
        }
    }
    return DistributionAccess::make(MixtureLaw::normalized(std::move(parts)));
}

auto affine_distribution(const Distribution& x, double a, double b) -> Result<Distribution> {
    if (!std::isfinite(a) || !std::isfinite(b) || a == 0.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return wrap(affine_law(DistributionAccess::law(x), a, b));
}

auto order_statistic_distribution(const Distribution& x, std::int64_t k, std::int64_t n) -> Result<Distribution> {
    if (k < 1 || k > n) {
        return make_error<Distribution>(MathError::domain_error);
    }
    if (n > 1'000'000'000) {
        return make_error<Distribution>(MathError::not_implemented);
    }
    const auto rank = static_cast<double>(k);
    const auto size = static_cast<double>(n);
    const LawPtr base = DistributionAccess::law(x);
    if (const Derived special = base->ordered(rank, size)) {
        return wrap(*special);
    }
    return DistributionAccess::make(std::make_shared<OrderStatisticLaw>(base, rank, size));
}

auto empirical_distribution(std::span<const double> data) -> Result<Distribution> {
    return wrap(FiniteLaw::make("empirical", data | std::views::transform([](double x) { return std::pair{x, 1.0}; }) |
                                                 std::ranges::to<std::vector>()));
}

auto finite_distribution(std::span<const double> values, std::span<const double> weights) -> Result<Distribution> {
    if (values.size() != weights.size()) {
        return make_error<Distribution>(MathError::domain_error);
    }
    std::vector<std::pair<double, double>> points;
    for (const auto& [x, w] : std::views::zip(values, weights)) {
        points.emplace_back(x, w);
    }
    return wrap(FiniteLaw::make("finite", std::move(points)));
}

}  // namespace nimblecas
