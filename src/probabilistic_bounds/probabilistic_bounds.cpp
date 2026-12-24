// The implementation of nimblecas.probabilistic_bounds.
// @author Olumuyiwa Oluwasanmi

module nimblecas.probabilistic_bounds;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigcombinatorics;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.integers;

namespace nimblecas {
namespace {

using Q = BigRational;

constexpr double kSlack = 1e-14;
constexpr std::size_t kMostEvents = 1000;
constexpr std::size_t kMostVariables = 16;

auto whole(std::size_t n) -> Q { return Q::from_int(static_cast<std::int64_t>(n)); }
auto real(std::size_t n) -> double { return static_cast<double>(n); }
auto one() -> Q { return Q::from_int(1); }

auto is_size(double x) -> bool { return std::isfinite(x) && x >= 0.0; }
auto is_positive(double x) -> bool { return std::isfinite(x) && x > 0.0; }

// x rounded up; `size` is that of the numbers it was computed from.
auto above(double x, double size) -> double { return x + kSlack * (std::abs(x) + size) + std::numeric_limits<double>::denorm_min(); }
auto below(double x, double size) -> double { return x - kSlack * (std::abs(x) + size) - std::numeric_limits<double>::denorm_min(); }
// Below 1e-308 doubles are as far apart as the least one, and rounding is absolute: this covers a few roundings there.
constexpr double kLeast = 4.0 * std::numeric_limits<double>::denorm_min();
// factor exp(exponent) as a bound on a probability. An exponent below the range of double gives the least bound.
auto tail_of(double exponent, double size, double factor = 1.0) -> double {
    const double e = exponent == -std::numeric_limits<double>::infinity() ? 0.0 : std::exp(above(exponent, size)) * factor * (1.0 + kSlack);
    return std::isnan(e) ? 1.0 : std::min(e + kLeast, 1.0);
}

// h(u) = (1 + u) ln(1 + u) - u for u >= -1, rounded down, without cancellation for a small u.
auto rate(double u) -> double {
    if (u <= -1.0) {
        return 1.0;
    }
    if (std::abs(u) > 0.01) {
        return below((1.0 + u) * std::log1p(u) - u, std::abs(u));
    }
    // u^2/2 - u^3/6 + u^4/12 - ..: (-u)^k / (k (k - 1)).
    double sum = 0.0;
    double power = u * u;
    for (int k = 2; k < 12; ++k) {
        sum += power / static_cast<double>(k * (k - 1));
        power *= -u;
    }
    return below(sum, 0.0);
}

auto log_choose(double n, double k) -> double { return std::lgamma(n + 1.0) - std::lgamma(k + 1.0) - std::lgamma(n - k + 1.0); }

auto choose(std::size_t n, std::size_t k) -> Result<Q> {
    return binomial(static_cast<std::int64_t>(n), static_cast<std::int64_t>(k)).transform([](const BigInt& b) { return Q::from_bigint(b); });
}
auto in_unit_interval(const Q& p) -> bool { return p.sign() >= 0 && p <= one(); }

auto is_proper(const RamseySearch& s) -> bool { return s.red >= 2 && s.red <= 64 && s.blue >= 2 && s.blue <= 64; }
// ramsey_alteration in double precision.
auto alteration_estimate(const RamseySearch& s, double n, double p) -> double {
    const auto lost = [&](double k, double q) { return k > n ? 0.0 : std::exp(log_choose(n, k) + 0.5 * k * (k - 1.0) * std::log(q)); };
    return n - lost(real(s.red), p) - lost(real(s.blue), 1.0 - p);
}

// --- Events on independent variables --------------------------------------------------------------------

// An event as its variables with the value that each must have.
using Literals = std::map<std::size_t, bool>;

auto literals_of(const ProductEvents& e) -> Result<std::vector<Literals>> {
    using All = std::vector<Literals>;
    if (!std::ranges::all_of(e.probabilities, in_unit_interval)) {
        return make_error<All>(MathError::domain_error);
    }
    if (e.events.size() > kMostEvents) {
        return make_error<All>(MathError::not_implemented);
    }
    return try_transform(e.events, [&](const CylinderEvent& event) -> Result<Literals> {
        Literals out;
        for (const auto& [names, value] : {std::pair{std::cref(event.present), true}, std::pair{std::cref(event.absent), false}}) {
            for (const std::size_t i : names.get()) {
                if (i >= e.probabilities.size() || !out.emplace(i, value).second) {
                    return make_error<Literals>(MathError::domain_error);
                }
            }
        }
        return out;
    });
}
auto probability_of(const Literals& event, const std::vector<Q>& p) -> Q {
    return std::ranges::fold_left(event, one(), [&](const Q& product, const auto& literal) { return product.multiply(literal.second ? p.at(literal.first) : one().subtract(p.at(literal.first))); });
}
// P(both), or nothing when they share no variable.
auto joint_probability(const Literals& a, const Literals& b, const std::vector<Q>& p) -> std::optional<Q> {
    Literals both = a;
    bool shared = false;
    bool conflict = false;
    for (const auto& [i, value] : b) {
        const auto [place, fresh] = both.emplace(i, value);
        shared = shared || !fresh;
        conflict = conflict || place->second != value;
    }
    return !shared ? std::nullopt : std::optional{conflict ? Q{} : probability_of(both, p)};
}

// The probability that no event happens, the variables from `next` on being free.
class Enumeration {
public:
    Enumeration(const std::vector<Literals>& events, const std::vector<Q>& p) : events_(events), p_(p) {
        std::set<std::size_t> used;
        for (const Literals& e : events) {
            used.insert_range(e | std::views::keys);
        }
        used_.assign(used.begin(), used.end());
    }
    [[nodiscard]] auto variables() const -> std::size_t { return used_.size(); }
    [[nodiscard]] auto from(std::size_t next) -> Q {
        // Decided already: an event has happened, or none can.
        const auto met = [&](const Literals& e) { return std::ranges::all_of(e, [&](const auto& l) { return chosen_.contains(l.first) && chosen_.at(l.first) == l.second; }); };
        if (std::ranges::any_of(events_, met)) {
            return {};
        }
        if (next == used_.size()) {
            return one();
        }
        const std::size_t i = used_.at(next);
        Q sum;
        for (const bool value : {false, true}) {
            const Q weight = value ? p_.at(i) : one().subtract(p_.at(i));
            if (!weight.is_zero()) {
                chosen_.insert_or_assign(i, value);
                sum = sum.add(weight.multiply(from(next + 1)));
                chosen_.erase(i);
            }
        }
        return sum;
    }

private:
    const std::vector<Literals>& events_;
    const std::vector<Q>& p_;
    std::vector<std::size_t> used_;
    std::map<std::size_t, bool> chosen_;
};

}  // namespace

// --- Alteration ------------------------------------------------------------------------------------------

auto ramsey_alteration(const RamseyAlteration& choice) -> Result<BigRational> {
    const auto& [red, blue, n, p] = choice;
    if (!is_proper({red, blue, n}) || n > 100'000 || !in_unit_interval(p)) {
        return make_error<Q>(MathError::domain_error);
    }
    const auto lost = [&](std::size_t k, const Q& q) {
        return zip_results(choose(n, k), q.pow(static_cast<std::int64_t>(k * (k - 1) / 2))).transform([](const auto& parts) { return std::get<0>(parts).multiply(std::get<1>(parts)); });
    };
    return zip_results(lost(red, p), lost(blue, one().subtract(p))).transform([&](const auto& parts) { return whole(n).subtract(std::get<0>(parts)).subtract(std::get<1>(parts)); });
}

auto ramsey_alteration_bound(const RamseySearch& search) -> Result<RamseyAlterationBound> {
    if (!is_proper(search) || search.most < 1 || search.most > 2000) {
        return make_error<RamseyAlterationBound>(MathError::domain_error);
    }
    double best = -std::numeric_limits<double>::infinity();
    std::size_t n = 1;
    std::int64_t part = 32;
    for (std::size_t m = 1; m <= search.most; ++m) {
        for (std::int64_t j = 1; j < 64; ++j) {
            const double value = alteration_estimate(search, real(m), static_cast<double>(j) / 64.0);
            if (value > best) {
                best = value;
                n = m;
                part = j;
            }
        }
    }
    return Q::make(BigInt::from_i64(part), BigInt::from_i64(64)).and_then([&](const Q& p) {
        const RamseyAlteration choice{search.red, search.blue, n, p};
        return ramsey_alteration(choice).transform([&](const Q& expected) {
            // Some colouring leaves at least the mean, so the next whole number.
            auto vertices = static_cast<std::size_t>(std::max(0.0, std::ceil(expected.to_double()) + 1.0));
            while (vertices > 0 && expected <= whole(vertices - 1)) {
                --vertices;
            }
            return RamseyAlterationBound{vertices, choice};
        });
    });
}

auto caro_wei_bound(std::span<const std::size_t> degrees) -> BigRational {
    // Equal degrees are taken together, which keeps the sum short.
    std::map<std::size_t, std::size_t> counts;
    std::ranges::for_each(degrees, [&](std::size_t d) { ++counts[d]; });
    return std::ranges::fold_left(counts, Q{}, [](const Q& sum, const auto& item) {
        return sum.add(Q::make(BigInt::from_u64(item.second), BigInt::from_u64(item.first).add(BigInt::from_u64(1))).value_or(Q{}));
    });
}

auto hypergraph_independent_bound(const UniformHypergraph& h) -> Result<double> {
    if (h.edge_size < 2) {
        return make_error<double>(MathError::domain_error);
    }
    const double n = real(h.vertices);
    const double m = real(h.edges);
    const double k = real(h.edge_size);
    const double p = k * m <= n ? 1.0 : std::pow(n / (k * m), 1.0 / (k - 1.0));
    return std::max(0.0, below(n * p - m * std::pow(p, k), n));
}

auto dominating_set_bound(const MinimumDegree& g) -> Result<double> {
    const double n = real(g.vertices);
    const double d = real(g.degree);
    if (g.degree == 0) {
        return n;
    }
    const double q = std::pow(d + 1.0, -1.0 / d);
    return std::min(n, above(n * (1.0 - q + std::pow(q, d + 1.0)), n));
}

auto girth_chromatic_failure(const GirthChromatic& choice) -> Result<double> {
    const auto& [n, girth, colours, p] = choice;
    if (n < 1 || n > 1'000'000'000 || girth < 3 || girth > 100 || colours < 1 || colours > 1000 || !(p > 0.0 && p < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    // The expected number of cycles of length i is n (n - 1) .. (n - i + 1) p^i / (2 i).
    double cycles = 0.0;
    double paths = 1.0;
    for (std::size_t i = 1; i <= girth; ++i) {
        paths *= std::max(0.0, real(n) - real(i - 1)) * p;
        cycles += i >= 3 ? paths / (2.0 * real(i)) : 0.0;
    }
    const std::size_t size = (n + 2 * colours - 1) / (2 * colours);
    const double s = real(size);
    const double sets = log_choose(real(n), s);
    const double edges = 0.5 * s * (s - 1.0) * std::log1p(-p);
    // lgamma of 1e9 has an absolute error of about 1e-5; its size is in the slack.
    const double independent = std::exp(above(sets + edges, std::lgamma(real(n) + 1.0) + std::abs(edges)));
    const double total = above(2.0 * cycles / real(n), 0.0) + independent;
    return std::isfinite(total) ? Result<double>{std::min(1.0, above(total, 0.0))} : Result<double>{1.0};
}

// --- Janson and Suen ---------------------------------------------------------------------------------------

auto event_sums(const ProductEvents& e) -> Result<EventSums> {
    return literals_of(e).transform([&](const std::vector<Literals>& events) {
        const auto single = events | std::views::transform([&](const Literals& a) { return probability_of(a, e.probabilities); }) | std::ranges::to<std::vector<Q>>();
        EventSums out{.mean = {}, .pairs = {}, .largest = {}, .neighbours = {}, .none_if_free = one()};
        std::vector<Q> around(events.size());
        for (std::size_t i = 0; i < events.size(); ++i) {
            const Q& p = single.at(i);
            out.mean = out.mean.add(p);
            out.largest = std::max(out.largest, p);
            out.none_if_free = out.none_if_free.multiply(one().subtract(p));
            for (std::size_t j = 0; j < i; ++j) {
                if (const auto both = joint_probability(events.at(i), events.at(j), e.probabilities)) {
                    out.pairs = out.pairs.add(*both);
                    around.at(i) = around.at(i).add(single.at(j));
                    around.at(j) = around.at(j).add(p);
                }
            }
        }
        out.neighbours = std::ranges::fold_left(around, Q{}, [](const Q& a, const Q& b) { return std::max(a, b); });
        return out;
    });
}

auto exact_avoidance(const ProductEvents& e) -> Result<BigRational> {
    return literals_of(e).and_then([&](const std::vector<Literals>& events) {
        Enumeration all(events, e.probabilities);
        return all.variables() > kMostVariables ? make_error<Q>(MathError::not_implemented) : Result<Q>{all.from(0)};
    });
}

auto janson_bounds(const ProductEvents& e) -> Result<AvoidanceBounds> {
    if (!std::ranges::all_of(e.events, [](const CylinderEvent& a) { return a.absent.empty(); })) {
        return make_error<AvoidanceBounds>(MathError::domain_error);
    }
    return event_sums(e).transform([](const EventSums& s) {
        if (s.none_if_free.is_zero()) {
            // An event that is certain: both bounds are 0, which no double above 0 can say better.
            return AvoidanceBounds{{}, std::numeric_limits<double>::denorm_min()};
        }
        const double mean = s.mean.to_double();
        const double pairs = s.pairs.to_double();
        const double plain = tail_of(pairs - mean, pairs + mean);
        const double spread = one().subtract(s.largest).to_double();
        const double independent = s.none_if_free.to_double() + kLeast;
        const double product = independent * std::exp(above(pairs / spread, 0.0)) * (1.0 + kSlack) + kLeast;
        const double wide = s.mean.is_zero() ? 1.0 : tail_of(-mean * (mean / (mean + 2.0 * pairs)), 0.0);
        return AvoidanceBounds{s.none_if_free, std::min({plain, product, wide})};
    });
}

auto janson_tail(const LowerTail& tail) -> Result<double> {
    const auto& [mean, pairs, deviation] = tail;
    if (!is_size(mean) || !is_size(pairs) || !is_size(deviation) || deviation > mean) {
        return make_error<double>(MathError::domain_error);
    }
    return mean == 0.0 ? 1.0 : tail_of(-mean * (mean / (mean + 2.0 * pairs)) * rate(-deviation / mean), 0.0);
}

auto suen_avoidance(const DependencySums& sums) -> Result<double> {
    const auto& [mean, pairs, neighbours] = sums;
    if (!is_size(mean) || !is_size(pairs) || !is_size(neighbours)) {
        return make_error<double>(MathError::domain_error);
    }
    const double lifted = pairs == 0.0 ? 0.0 : pairs * std::exp(2.0 * neighbours);
    const double first = std::isfinite(lifted) ? tail_of(lifted - mean, (1.0 + neighbours) * lifted + mean) : 1.0;
    double exponent = 0.5 * mean;
    exponent = pairs > 0.0 ? std::min(exponent, mean * (mean / (8.0 * pairs))) : exponent;
    exponent = neighbours > 0.0 ? std::min(exponent, mean / (6.0 * neighbours)) : exponent;
    return std::min(first, tail_of(-exponent, 0.0));
}

auto suen_avoidance(const ProductEvents& e) -> Result<double> {
    return event_sums(e).and_then([](const EventSums& s) { return suen_avoidance(DependencySums{s.mean.to_double(), s.pairs.to_double(), s.neighbours.to_double()}); });
}

// --- Entropy ------------------------------------------------------------------------------------------------

auto shearer_bound(const TraceSizes& f) -> Result<ShearerBound> {
    if (f.n == 0 || f.sets.size() != f.traces.size() || f.sets.empty() || std::ranges::any_of(f.traces, [](const BigInt& t) { return t.is_negative(); })) {
        return make_error<ShearerBound>(MathError::domain_error);
    }
    std::map<std::size_t, std::size_t> held;
    for (const auto& s : f.sets) {
        const std::set<std::size_t> distinct(s.begin(), s.end());
        if (distinct.size() != s.size() || (!distinct.empty() && *distinct.rbegin() >= f.n)) {
            return make_error<ShearerBound>(MathError::domain_error);
        }
        std::ranges::for_each(s, [&](std::size_t i) { ++held[i]; });
    }
    if (held.size() != f.n) {
        return make_error<ShearerBound>(MathError::domain_error);
    }
    const std::size_t cover = std::ranges::min(held | std::views::values);
    if (cover > 1000) {
        return make_error<ShearerBound>(MathError::not_implemented);
    }
    const BigInt product = std::ranges::fold_left(f.traces, BigInt::from_u64(1), [](const BigInt& a, const BigInt& b) { return a.multiply(b); });
    return integers::integer_root(product, static_cast<std::uint32_t>(cover)).transform([&](const integers::IntegerRoot& r) { return ShearerBound{cover, r.root}; });
}

auto bregman_bound(std::span<const std::size_t> row_sums) -> double {
    if (std::ranges::contains(row_sums, 0UZ)) {
        return 0.0;
    }
    const double log = std::ranges::fold_left(row_sums, 0.0, [](double sum, std::size_t r) { return sum + std::lgamma(real(r) + 1.0) / real(r); });
    return row_sums.empty() ? 1.0 : std::exp(above(log, real(row_sums.size())));
}

auto independent_sets_log2_bound(const RegularGraph& g) -> Result<double> {
    if (g.degree == 0) {
        return make_error<double>(MathError::domain_error);
    }
    const double d = real(g.degree);
    // log2(2^(d + 1) - 1)
    const double log = d + 1.0 + std::log1p(-std::exp2(-d - 1.0)) / std::numbers::ln2;
    return above(real(g.vertices) * (log / (2.0 * d)), 0.0);
}

auto small_subsets_log2_bound(const SmallSubsets& s) -> Result<double> {
    if (s.k > s.n / 2) {
        return make_error<double>(MathError::domain_error);
    }
    if (s.k == 0) {
        return 0.0;
    }
    const double x = real(s.k) / real(s.n);
    return above(real(s.n) * (-x * std::log2(x) - (1.0 - x) * std::log1p(-x) / std::numbers::ln2), 0.0);
}

auto relative_entropy_tail(const RelativeEntropyTail& tail) -> Result<double> {
    const auto& [n, p, q] = tail;
    if (!(p > 0.0 && p < 1.0) || !(q >= 0.0 && q <= 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    // q ln(q/p) + (1 - q) ln((1 - q)/(1 - p)) = p h((q - p)/p) + (1 - p) h((p - q)/(1 - p)), both parts positive.
    const double entropy = p * rate((q - p) / p) + (1.0 - p) * rate((p - q) / (1.0 - p));
    return tail_of(-real(n) * entropy, 0.0);
}

auto self_bounding_tails(const MeanDeviation& z) -> Result<SelfBoundingTails> {
    if (!is_positive(z.mean) || !is_size(z.deviation)) {
        return make_error<SelfBoundingTails>(MathError::domain_error);
    }
    const double u = z.deviation / z.mean;
    const double upper = std::isfinite(u) ? tail_of(-z.mean * rate(u), 0.0) : tail_of(-z.deviation, 0.0);
    // Z >= 0 cannot fall below its mean by more than the mean.
    return SelfBoundingTails{upper, u > 1.0 ? std::numeric_limits<double>::denorm_min() : tail_of(-z.mean * rate(-u), 0.0)};
}

auto gaussian_lipschitz_tail(const LipschitzTail& f) -> Result<double> {
    if (!is_positive(f.lipschitz) || !is_size(f.deviation)) {
        return make_error<double>(MathError::domain_error);
    }
    const double u = f.deviation / f.lipschitz;
    return tail_of(-0.5 * u * u, 0.0);
}

auto efron_stein_variance(std::span<const BigRational> changes) -> Result<BigRational> {
    if (std::ranges::any_of(changes, [](const Q& c) { return c.sign() < 0; })) {
        return make_error<Q>(MathError::domain_error);
    }
    return std::ranges::fold_left(changes, Q{}, [](const Q& sum, const Q& c) { return sum.add(c.multiply(c)); }).divide(Q::from_int(4));
}

auto talagrand_tails(const CertifiableFunction& x) -> Result<TalagrandTails> {
    const auto& [median, certificate, change, deviation] = x;
    if (!is_positive(median) || !is_positive(certificate) || !is_positive(change) || !is_size(deviation)) {
        return make_error<TalagrandTails>(MathError::domain_error);
    }
    const auto tail = [&](double level) {
        const double u = deviation / change;
        return tail_of(-u * (u / (4.0 * certificate * level)), 0.0, 2.0);
    };
    return TalagrandTails{tail(median + deviation), tail(median)};
}

// --- Martingales ----------------------------------------------------------------------------------------------

auto freedman_bound(const MartingaleTail& tail) -> Result<double> {
    const auto& [deviation, variance, step] = tail;
    if (!is_size(deviation) || !is_positive(variance) || !is_positive(step)) {
        return make_error<double>(MathError::domain_error);
    }
    const double scale = variance / step / step;
    const double u = deviation / variance * step;
    // Out of range one of the two weaker forms still holds: exp(-t^2 / (2 (v + step t / 3))).
    const double weak = -deviation * (deviation / (2.0 * (variance + step * deviation / 3.0)));
    return is_positive(scale) && std::isfinite(u) ? tail_of(-scale * rate(u), 0.0) : tail_of(std::isfinite(weak) ? weak : 0.0, 0.0);
}

auto doob_maximal_bound(const MaximalInequality& m) -> Result<BigRational> {
    if (m.moment.sign() < 0 || m.level.sign() <= 0 || m.power < 1 || m.power > 1000) {
        return make_error<Q>(MathError::domain_error);
    }
    return m.level.pow(static_cast<std::int64_t>(m.power)).and_then([&](const Q& l) { return m.moment.divide(l); }).transform([](const Q& q) { return std::min(q, one()); });
}

auto chromatic_number_tail(const ChromaticDeviation& d) -> Result<double> {
    if (d.vertices < 2 || !is_size(d.deviation)) {
        return make_error<double>(MathError::domain_error);
    }
    return tail_of(-d.deviation * (d.deviation / (2.0 * (real(d.vertices) - 1.0))), 0.0, 2.0);
}

}  // namespace nimblecas
