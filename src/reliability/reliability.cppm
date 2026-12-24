// Reliability: systems of independent components, fault trees, repairable systems, demonstration tests.
// @author Olumuyiwa Oluwasanmi
//
// Errors:
//   domain_error     a number that is not finite or outside its range, a component or gate that does not exist
//   undefined_value  a result that the data do not determine
//   not_implemented  a size above a stated limit
//   overflow         a diagram or a list of sets above the limits of nimblecas.boolean_functions, or a finite input without a
//                    finite result

export module nimblecas.reliability;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Systems and fault trees ---------------------------------------------------------------
// The top event of a system is a function of independent events 0, ..., n - 1 that uses gates without negation. For a block
// diagram the events are "component i works" and the top is "the system works"; for a fault tree the events are failures and the
// top is the failure of the system.

struct SystemGate {
    // True when at least `least` of the inputs are true: 1 for OR, the number of the inputs for AND, k for "k out of n". Input
    // i < n is event i, and input n + j the gate j, which must stand before this one. No input may stand twice.
    std::size_t least{};
    std::vector<std::size_t> inputs;
};
// Measures of the event i with the probability p_i, for the probability P of the top.
struct EventImportance {
    double birnbaum{};         // P(top | i) - P(top | not i), the derivative of P with respect to p_i
    double criticality{};      // birnbaum p_i / P
    double fussell_vesely{};   // the probability, given the top, that a minimal set with i has happened
    double achievement{};      // risk achievement worth, P(top | i) / P
    double prevented{};        // P(top | not i) / P, one over the risk reduction worth
    auto operator==(const EventImportance&) const -> bool = default;
};
class EventSystem {
public:
    // The last gate is the top. From 1 to 1000 events.
    [[nodiscard]] static auto from_gates(std::size_t events, std::vector<SystemGate> gates) -> Result<EventSystem>;
    // The top happens when all events of one of the sets do: the path sets of a block diagram, the cut sets of a fault tree.
    [[nodiscard]] static auto from_sets(std::size_t events, std::span<const std::vector<std::size_t>> sets) -> Result<EventSystem>;

    [[nodiscard]] auto events() const -> std::size_t;
    // Exact but for rounding, by a decision diagram. p has the probability of each event.
    [[nodiscard]] auto probability(std::span<const double> p) const -> Result<double>;
    [[nodiscard]] auto happens(const std::vector<bool>& events) const -> Result<bool>;
    // undefined_value when the top has the probability 0.
    [[nodiscard]] auto importance(std::span<const double> p) const -> Result<std::vector<EventImportance>>;
    // The minimal sets of events that make the top happen, and the minimal sets that must fail to happen to prevent it: for a
    // fault tree the minimal cut sets and the minimal path sets. By size, then in lexicographic order; at most 1e6.
    [[nodiscard]] auto minimal_sets() const -> Result<std::vector<std::vector<std::size_t>>>;
    [[nodiscard]] auto preventing_sets() const -> Result<std::vector<std::vector<std::size_t>>>;

private:
    struct State;
    explicit EventSystem(std::shared_ptr<const State> state);
    std::shared_ptr<const State> state_;
};

// The probabilities that exactly 0, 1, ..., n of independent events with these probabilities happen (the law of the number of
// successes, "Poisson binomial"). At most 10,000 events. All terms are positive, so small ones keep their digits.
[[nodiscard]] auto success_count_law(std::span<const double> p) -> Result<std::vector<double>>;
// The probability that at least k events in a row happen among events in a line: the failure of a "consecutive k out of n"
// system, with p the probabilities of failure. At most 10,000 events, and 1 <= k <= 10,000.
[[nodiscard]] auto run_probability(std::span<const double> p, std::size_t k) -> Result<double>;

// A component that fails at one constant rate and is repaired at another works at this time after it was new, and at a random
// late time for an infinite `time`. Rates above 0.
[[nodiscard]] auto availability(double failure_rate, double repair_rate, double time) -> Result<double>;

// --- Repairable systems ------------------------------------------------------------------------
// Failures at the ages t_1 <= ... <= t_n above 0 of one system that was watched up to the age `end`. When the watch ended with
// the last failure, `end` equals t_n, and that failure is left out of the sums, as its age is not random given the end.

struct TrendTest {
    double statistic{};
    double p_value{};  // two-sided, for the null hypothesis of a constant rate
};
// Laplace: the sum of the ages against its law for a constant rate, normal(0, 1) in the limit. Above 0 for a rate that grows.
[[nodiscard]] auto laplace_trend_test(std::span<const double> failures, double end) -> Result<TrendTest>;
// 2 sum ln(end / t_i), chi-squared with two degrees of freedom for each failure for a constant rate (MIL-HDBK-189). Small for a
// rate that grows.
[[nodiscard]] auto power_law_trend_test(std::span<const double> failures, double end) -> Result<TrendTest>;

// Failures at the rate shape / scale * (t / scale)^(shape - 1): the process of Crow and AMSAA (Duane growth), by maximum
// likelihood. shape < 1 for a system that gets better.
struct PowerLawFit {
    double shape{};
    double scale{};
    double unbiased_shape{};
    double lower_shape{};  // limits with the confidence asked for, exact
    double upper_shape{};
    double rate{};  // at the end; 1 / rate is the mean time to the next failure
};
// undefined_value for fewer than 2 failures below the end.
[[nodiscard]] auto fit_power_law_process(std::span<const double> failures, double end, double confidence = 0.95) -> Result<PowerLawFit>;

// One system of several: the ages of its events and the age at which the watch ended.
struct EventHistory {
    std::vector<double> events;
    double end{};
};
struct MeanCumulativePoint {
    double age{};
    std::size_t at_risk{};
    double mean{};      // events per system up to this age
    double variance{};  // of the mean, robust to dependence in a system (Lawless and Nadeau 1995)
    auto operator==(const MeanCumulativePoint&) const -> bool = default;
};
// Nelson: the mean number of events of a system up to each age at which one happens. At most 1e7 systems times ages.
[[nodiscard]] auto mean_cumulative_function(std::span<const EventHistory> systems) -> Result<std::vector<MeanCumulativePoint>>;

// --- Demonstration --------------------------------------------------------------------------------

// The smallest number of units for a test that shows this reliability with this confidence when at most `failures` <= 1e6 of
// them fail.
[[nodiscard]] auto demonstration_units(double reliability, double confidence, std::int64_t failures = 0) -> Result<std::int64_t>;
struct ConfidenceLimits {
    double lower{};
    double upper{};
    auto operator==(const ConfidenceLimits&) const -> bool = default;
};
// Limits for a proportion with this number of successes, each with the risk (1 - confidence) / 2 (Clopper and Pearson 1934).
[[nodiscard]] auto proportion_limits(std::int64_t successes, std::int64_t trials, double confidence = 0.95) -> Result<ConfidenceLimits>;
// Limits for the rate of failures at a constant rate, from their number and the sum of the times of all units. `at_failure` when
// the test ended with a failure and not at a time set before.
[[nodiscard]] auto rate_limits(std::int64_t failures, double total_time, double confidence = 0.95, bool at_failure = false) -> Result<ConfidenceLimits>;

}  // namespace nimblecas
