// The implementation of nimblecas.hmm.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hmm;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.rational_tools;

namespace nimblecas {
namespace {

using Row = std::vector<Rational>;
using Table = std::vector<Row>;
using Symbols = std::span<const std::size_t>;

constexpr auto positions = std::views::iota(0UZ);

[[nodiscard]] auto rat_to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// domain_error unless no value is negative and the sum is exactly 1.
template <std::ranges::input_range R>
[[nodiscard]] auto check_distribution(R&& values) -> Result<void> {
    return try_fold(std::forward<R>(values), Rational{}, [](const Rational& sum, const Rational& v) {
        return v.numerator() < 0 ? make_error<Rational>(MathError::domain_error) : sum.add(v);
    }).and_then([](const Rational& total) { return total == Rational::from_int(1) ? Result<void>{} : make_error<void>(MathError::domain_error); });
}

[[nodiscard]] auto check_rows(const Matrix& m) -> Result<void> {
    return try_for_each(std::views::iota(0UZ, m.rows()), [&](std::size_t i) {
        return check_distribution(std::views::iota(0UZ, m.cols()) | std::views::transform([&](std::size_t j) { return m.at(i, j); }));
    });
}

// At least one observation, and each of them a symbol of the model.
[[nodiscard]] auto check_observations(const HiddenMarkovModel& model, Symbols obs) -> Result<void> {
    const bool known = !obs.empty() && std::ranges::all_of(obs, [m = model.num_symbols()](std::size_t o) { return o < m; });
    return known ? Result<void>{} : make_error<void>(MathError::domain_error);
}

// The first row of the forward table: pi(i) B(i, symbol).
[[nodiscard]] auto first_row(const HiddenMarkovModel& model, std::size_t symbol) -> Result<Row> {
    return try_transform(std::views::zip(positions, model.initial()), [&](const auto& entry) {
        const auto& [i, p] = entry;
        return p.multiply(model.emission().at(i, symbol));
    });
}

// The next row of the forward table: sum_i row(i) A(i, j), times B(j, symbol).
[[nodiscard]] auto next_row(const HiddenMarkovModel& model, const Row& row, std::size_t symbol) -> Result<Row> {
    return try_transform(std::views::iota(0UZ, row.size()), [&](std::size_t j) {
        return try_fold(std::views::zip(positions, row), Rational{}, [&](const Rational& sum, const auto& entry) {
            const auto& [i, p] = entry;
            return sum + p.multiply(model.transition().at(i, j));
        }).and_then([&](const Rational& arrived) { return arrived.multiply(model.emission().at(j, symbol)); });
    });
}

// The row of the backward table before this one: sum_j A(i, j) B(j, symbol) row(j).
[[nodiscard]] auto previous_row(const HiddenMarkovModel& model, const Row& row, std::size_t symbol) -> Result<Row> {
    return try_transform(std::views::iota(0UZ, row.size()), [&](std::size_t i) {
        return try_fold(std::views::zip(positions, row), Rational{}, [&](const Rational& sum, const auto& entry) {
            const auto& [j, p] = entry;
            return sum + model.transition().at(i, j).multiply(model.emission().at(j, symbol)) * p;
        });
    });
}

}  // namespace

auto HiddenMarkovModel::make(std::vector<Rational> initial, Matrix transition, Matrix emission)
    -> Result<HiddenMarkovModel> {
    const std::size_t n = initial.size();
    if (n == 0 || !transition.is_square() || transition.rows() != n || emission.rows() != n || emission.cols() == 0) {
        return make_error<HiddenMarkovModel>(MathError::domain_error);
    }
    return check_distribution(initial)
        .and_then([&] { return check_rows(transition); })
        .and_then([&] { return check_rows(emission); })
        .transform([&] { return HiddenMarkovModel{std::move(initial), std::move(transition), std::move(emission)}; });
}

auto forward(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<ForwardTable> {
    Table alpha;
    const auto keep = [&](Row row) { alpha.push_back(std::move(row)); };
    return check_observations(model, obs)
        .and_then([&] {
            alpha.reserve(obs.size());
            return first_row(model, obs.front()).transform(keep);
        })
        .and_then([&] { return try_for_each(obs.subspan(1), [&](std::size_t symbol) { return next_row(model, alpha.back(), symbol).transform(keep); }); })
        .and_then([&] { return rational_sum(alpha.back()); })
        .transform([&](const Rational& likelihood) { return ForwardTable{.alpha = std::move(alpha), .likelihood = likelihood}; });
}

auto observation_likelihood(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<Rational> {
    return forward(model, obs).transform([](const ForwardTable& table) { return table.likelihood; });
}

auto backward(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<std::vector<std::vector<Rational>>> {
    return check_observations(model, obs).and_then([&] {
        // From the last row to the first.
        Table beta{Row(model.num_states(), Rational::from_int(1))};
        beta.reserve(obs.size());
        return try_for_each(obs.subspan(1) | std::views::reverse, [&](std::size_t symbol) {
            return previous_row(model, beta.back(), symbol).transform([&](Row row) { beta.push_back(std::move(row)); });
        }).transform([&] {
            std::ranges::reverse(beta);
            return std::move(beta);
        });
    });
}

namespace {

// gamma: alpha beta / p, entry by entry.
[[nodiscard]] auto state_posteriors(const Table& alpha, const Table& beta, const Rational& p) -> Result<Table> {
    return try_transform(std::views::zip(alpha, beta), [&](const auto& rows) {
        return try_transform(std::views::zip(std::get<0>(rows), std::get<1>(rows)), [&](const auto& entry) { return std::get<0>(entry).multiply(std::get<1>(entry)) / p; });
    });
}

// xi: alpha_t(i) A(i, j) B(j, o_{t+1}) beta_{t+1}(j) / p for every t but the last.
[[nodiscard]] auto step_posteriors(const HiddenMarkovModel& model, Symbols obs, const Table& alpha, const Table& beta, const Rational& p) -> Result<std::vector<Table>> {
    return try_transform(std::views::zip(alpha, beta | std::views::drop(1), obs.subspan(1)), [&](const auto& step) {
        const auto& [from, to, symbol] = step;
        return try_transform(std::views::zip(positions, from), [&](const auto& source) {
            const auto& [i, left] = source;
            return try_transform(std::views::zip(positions, to), [&](const auto& target) {
                const auto& [j, right] = target;
                return left.multiply(model.transition().at(i, j)) * model.emission().at(j, symbol) * right / p;
            });
        });
    });
}

}  // namespace

auto posteriors(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<Posteriors> {
    return forward(model, obs).and_then([&](const ForwardTable& ahead) {
        return backward(model, obs).and_then([&](const Table& beta) {
            if (ahead.likelihood.is_zero()) {  // an observation that cannot be
                return make_error<Posteriors>(MathError::domain_error);
            }
            return state_posteriors(ahead.alpha, beta, ahead.likelihood).and_then([&](Table gamma) {
                return step_posteriors(model, obs, ahead.alpha, beta, ahead.likelihood).transform([&](std::vector<Table> xi) {
                    return Posteriors{.gamma = std::move(gamma), .xi = std::move(xi)};
                });
            });
        });
    });
}

namespace {

// The probability of the best path to a state, and the state it comes from.
struct Best {
    Rational value;
    std::size_t from{0};
};

// The greatest of f(0), ..., f(n - 1), the first of equal ones; n >= 1.
template <typename F>
[[nodiscard]] auto greatest(std::size_t n, F f) -> Result<Best> {
    return f(0UZ).and_then([&](const Rational& first) {
        return try_fold(std::views::iota(1UZ, n), Best{.value = first}, [&](const Best& best, std::size_t i) {
            return f(i).and_then([&](const Rational& value) {
                return value.subtract(best.value).transform([&](const Rational& gain) { return gain.numerator() > 0 ? Best{.value = value, .from = i} : best; });
            });
        });
    });
}

using Step = std::vector<Best>;

[[nodiscard]] auto next_step(const HiddenMarkovModel& model, const Step& step, std::size_t symbol) -> Result<Step> {
    return try_transform(std::views::iota(0UZ, step.size()), [&](std::size_t j) {
        return greatest(step.size(), [&](std::size_t i) { return step[i].value.multiply(model.transition().at(i, j)); }).and_then([&](const Best& best) {
            return best.value.multiply(model.emission().at(j, symbol)).transform([&](const Rational& value) { return Best{.value = value, .from = best.from}; });
        });
    });
}

// The states on the best path, which ends in `last`.
[[nodiscard]] auto trace_back(const std::vector<Step>& steps, std::size_t last) -> std::vector<std::size_t> {
    std::vector<std::size_t> states{last};
    states.reserve(steps.size());
    for (const Step& step : steps | std::views::drop(1) | std::views::reverse) {
        const std::size_t state = states.back();
        states.push_back(step[state].from);
    }
    std::ranges::reverse(states);
    return states;
}

}  // namespace

auto viterbi(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<ViterbiPath> {
    std::vector<Step> steps;
    const auto keep = [&](Step step) { steps.push_back(std::move(step)); };
    return check_observations(model, obs)
        .and_then([&] {
            steps.reserve(obs.size());
            return first_row(model, obs.front());
        })
        .transform([&](const Row& row) { keep(row | std::views::transform([](const Rational& p) { return Best{.value = p}; }) | std::ranges::to<Step>()); })
        .and_then([&] { return try_for_each(obs.subspan(1), [&](std::size_t symbol) { return next_step(model, steps.back(), symbol).transform(keep); }); })
        .and_then([&] {
            const Step& end = steps.back();
            return greatest(end.size(), [&](std::size_t i) { return Result<Rational>{end[i].value}; });
        })
        .transform([&](const Best& best) { return ViterbiPath{.states = trace_back(steps, best.from), .probability = best.value}; });
}

auto path_probability(const HiddenMarkovModel& model, std::span<const std::size_t> states,
                      std::span<const std::size_t> obs) -> Result<Rational> {
    if (states.size() != obs.size() || std::ranges::any_of(states, [n = model.num_states()](std::size_t s) { return s >= n; })) {
        return make_error<Rational>(MathError::domain_error);
    }
    const Matrix& a = model.transition();
    const Matrix& b = model.emission();
    return check_observations(model, obs)
        .and_then([&] {
            const std::size_t first = states.front();
            return model.initial()[first].multiply(b.at(first, obs.front()));
        })
        .and_then([&](const Rational& start) {
            return try_fold(std::views::zip(states, states.subspan(1), obs.subspan(1)), start, [&](const Rational& p, const auto& step) {
                const auto& [from, to, symbol] = step;
                return a.at(from, to).multiply(b.at(to, symbol)).and_then([&](const Rational& q) { return p.multiply(q); });
            });
        });
}

namespace {

[[nodiscard]] auto add_to(Rational& sum, const Rational& v) -> Result<void> { return sum.add(v).transform(assign_to(sum)); }

[[nodiscard]] auto add_to_all(Row& sums, const Row& values) -> Result<void> {
    return try_for_each(std::views::zip(sums, values), [](const auto& pair) { return add_to(std::get<0>(pair), std::get<1>(pair)); });
}

[[nodiscard]] auto divide_all(Row& values, const Rational& by) -> Result<void> {
    return try_for_each(values, [&](Rational& v) { return v.divide(by).transform(assign_to(v)); });
}

// The expected counts over all sequences; one entry or one row for each state.
struct Counts {
    Row starts;      // sequences that start in it
    Table moves;     // moves from it to each state
    Row departures;  // moves from it to any state
    Table symbols;   // visits to it that show each symbol
    Row visits;

    Counts(std::size_t n, std::size_t m) : starts(n), moves(n, Row(n)), departures(n), symbols(n, Row(m)), visits(n) {}

    [[nodiscard]] auto add_moves(const Row& gamma, const Table& xi) -> Result<void> {
        return add_to_all(departures, gamma).and_then([&] {
            return try_for_each(std::views::zip(moves, xi), [](const auto& rows) { return add_to_all(std::get<0>(rows), std::get<1>(rows)); });
        });
    }
    [[nodiscard]] auto add_visits(std::size_t symbol, const Row& gamma) -> Result<void> {
        return add_to_all(visits, gamma).and_then([&] {
            return try_for_each(std::views::zip(symbols, gamma), [&](const auto& state) { return add_to(std::get<0>(state)[symbol], std::get<1>(state)); });
        });
    }
    [[nodiscard]] auto add(Symbols obs, const Posteriors& post) -> Result<void> {
        return add_to_all(starts, post.gamma.front())
            .and_then([&] { return try_for_each(std::views::zip(post.gamma, post.xi), [&](const auto& step) { return add_moves(std::get<0>(step), std::get<1>(step)); }); })
            .and_then([&] { return try_for_each(std::views::zip(obs, post.gamma), [&](const auto& step) { return add_visits(std::get<0>(step), std::get<1>(step)); }); });
    }

    // The frequencies as probabilities; division_by_zero for a state that is never visited or never left.
    [[nodiscard]] auto estimate(std::size_t sequences) && -> Result<HiddenMarkovModel> {
        return divide_all(starts, Rational::from_int(static_cast<std::int64_t>(sequences)))
            .and_then([&] {
                return try_for_each(std::views::zip(moves, departures, symbols, visits), [](const auto& state) {
                    const auto& [move_row, left, symbol_row, seen] = state;
                    return divide_all(move_row, left).and_then([&] { return divide_all(symbol_row, seen); });
                });
            })
            .and_then([&] { return zip_results(Matrix::from_rows(std::move(moves)), Matrix::from_rows(std::move(symbols))); })
            .and_then(unpacked([&](Matrix a, Matrix b) { return HiddenMarkovModel::make(std::move(starts), std::move(a), std::move(b)); }));
    }
};

// One exact step of the estimation.
[[nodiscard]] auto baum_welch_step(const HiddenMarkovModel& model, std::span<const std::vector<std::size_t>> sequences) -> Result<HiddenMarkovModel> {
    Counts counts{model.num_states(), model.num_symbols()};
    return try_for_each(sequences, [&](const std::vector<std::size_t>& obs) {
        return posteriors(model, obs).and_then([&](const Posteriors& post) { return counts.add(obs, post); });
    }).and_then([&] { return std::move(counts).estimate(sequences.size()); });
}

// The product of the likelihoods of the sequences, which are independent.
[[nodiscard]] auto joint_likelihood(const HiddenMarkovModel& model, std::span<const std::vector<std::size_t>> sequences) -> Result<Rational> {
    return try_fold(sequences, Rational::from_int(1), [&](const Rational& total, const std::vector<std::size_t>& obs) {
        return observation_likelihood(model, obs).and_then([&](const Rational& p) { return total.multiply(p); });
    });
}

}  // namespace

auto baum_welch(const HiddenMarkovModel& model,
                std::span<const std::vector<std::size_t>> sequences, std::size_t max_iterations)
    -> Result<BaumWelchResult> {
    // A model that has stopped moving never overflows, so the count alone has to end the loop.
    constexpr std::size_t most_iterations = 10000;
    if (sequences.empty()) {
        return make_error<BaumWelchResult>(MathError::domain_error);
    }
    if (max_iterations > most_iterations) {
        return make_error<BaumWelchResult>(MathError::not_implemented);
    }
    BaumWelchResult out{.model = model, .likelihoods = {}};
    out.likelihoods.reserve(max_iterations + 1);
    const auto record = [&] { return joint_likelihood(out.model, sequences).transform([&](const Rational& p) { out.likelihoods.push_back(p); }); };
    return record()
        .and_then([&] {
            return try_for_each(std::views::iota(0UZ, max_iterations), [&](std::size_t) {
                return baum_welch_step(out.model, sequences).transform(assign_to(out.model)).and_then(record);
            });
        })
        .transform([&] { return std::move(out); });
}

namespace {

// Divides by the sum of the values and gives its logarithm; domain_error for the sum 0, an observation that cannot be.
[[nodiscard]] auto normalise(std::vector<double>& values) -> Result<double> {
    const double sum = std::ranges::fold_left(values, 0.0, std::plus{});
    if (sum == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    std::ranges::for_each(values, [sum](double& v) { v /= sum; });
    return std::log(sum);
}

[[nodiscard]] auto first_scaled(const HiddenMarkovModel& model, std::size_t symbol) -> std::vector<double> {
    return std::views::zip(positions, model.initial()) | std::views::transform([&](const auto& entry) {
               const auto& [i, p] = entry;
               return rat_to_double(p) * rat_to_double(model.emission().at(i, symbol));
           }) | std::ranges::to<std::vector>();
}

[[nodiscard]] auto next_scaled(const HiddenMarkovModel& model, const std::vector<double>& row, std::size_t symbol) -> std::vector<double> {
    return std::views::iota(0UZ, row.size()) | std::views::transform([&](std::size_t j) {
               double sum = 0.0;
               for (const auto& [i, p] : std::views::zip(positions, row)) {
                   sum += p * rat_to_double(model.transition().at(i, j));
               }
               return sum * rat_to_double(model.emission().at(j, symbol));
           }) | std::ranges::to<std::vector>();
}

}  // namespace

auto forward_scaled(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<ScaledForward> {
    ScaledForward out;
    const auto keep = [&](std::vector<double> row) {
        return normalise(row).transform([&](double log_sum) {
            out.alpha_hat.push_back(std::move(row));
            out.log_likelihood += log_sum;
        });
    };
    return check_observations(model, obs)
        .and_then([&] {
            out.alpha_hat.reserve(obs.size());
            return keep(first_scaled(model, obs.front()));
        })
        .and_then([&] { return try_for_each(obs.subspan(1), [&](std::size_t symbol) { return keep(next_scaled(model, out.alpha_hat.back(), symbol)); }); })
        .transform([&] { return std::move(out); });
}

auto log_likelihood(const HiddenMarkovModel& model, std::span<const std::size_t> obs)
    -> Result<double> {
    return forward_scaled(model, obs).transform([](const ScaledForward& table) { return table.log_likelihood; });
}

}  // namespace nimblecas
