// NimbleCAS game search: Monte Carlo trees and multi-armed bandits.
// @author Olumuyiwa Oluwasanmi

module nimblecas.game_search;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.portable_math;
import nimblecas.rng;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas {
namespace {

using game_detail::chances_of;
using game_detail::moves_of;

auto non_negative(double x) -> bool { return std::isfinite(x) && x >= 0.0; }

// ln n for a count, which is at least 1.
auto log_count(double n) -> double { return portable_log(std::max(n, 1.0)).value_or(0.0); }

// What was done at a position, in the order of play.
struct Ply {
    PlayerTurn turn;
    GameMove move;
    [[nodiscard]] auto operator==(const Ply&) const -> bool = default;
    [[nodiscard]] auto operator<=>(const Ply&) const = default;
};

struct Child {
    std::size_t node;
    std::uint64_t first_visits{};  // playouts in which the move came at once or later
    double first_total{};
};

struct TreeNode {
    GamePosition position;
    GameMove move{};
    std::optional<std::int64_t> outcome;
    PlayerTurn turn{PlayerTurn::maximizer};
    std::vector<GameMove> untried;          // a player's moves, the next one last
    std::vector<ChanceOutcome> outcomes;    // at a chance position
    std::vector<Child> children;
    std::uint64_t visits{};
    double total{};  // sum of the maximizer's rewards, each in [0, 1]
};

class PlayoutTree {
public:
    PlayoutTree(const GameRules& game, const TreeSearchOptions& options)
        : game_(game), options_(options), rng_(Rng::seeded(options.seed)) {}

    [[nodiscard]] auto run(const GamePosition& start) -> Result<TreeSearchResult> {
        return make_node(start, 0)
            .and_then([&](TreeNode root) -> Result<void> {
                if (root.outcome || root.turn == PlayerTurn::chance) {
                    return std::unexpected(MathError::domain_error);
                }
                nodes_.push_back(std::move(root));
                return {};
            })
            .and_then([&]() -> Result<void> {
                for (std::uint64_t i = 0; i < options_.playouts; ++i) {
                    if (const auto done = playout(); !done) {
                        return done;
                    }
                }
                return {};
            })
            .transform([&] { return report(); });
    }

private:
    [[nodiscard]] auto make_node(GamePosition position, GameMove move) const -> Result<TreeNode> {
        TreeNode node{.position = std::move(position), .move = move};
        node.outcome = game_.outcome(node.position);
        if (node.outcome) {
            return node;
        }
        node.turn = game_.turn(node.position);
        if (node.turn == PlayerTurn::chance) {
            return chances_of(game_, node.position).transform([&](auto outcomes) {
                node.outcomes = std::move(outcomes);
                return std::move(node);
            });
        }
        return moves_of(game_, node.position).transform([&](auto moves) {
            std::ranges::reverse(moves);
            node.untried = std::move(moves);
            return std::move(node);
        });
    }

    // Selection, growth by one node, playout, and the way back.
    [[nodiscard]] auto playout() -> Result<void> {
        std::vector<std::size_t> path{0};
        std::vector<Ply> plies;
        bool done = false;
        return try_repeat([&] { return !done; }, [&]() -> Result<void> {
            const std::size_t at = path.back();
            if (nodes_[at].outcome) {
                done = true;
                return {};
            }
            return descend(at).and_then([&](const auto& step) -> Result<void> {
                if (!step) {
                    done = true;
                    return {};  // the tree is full
                }
                const TreeNode& next = nodes_[step->node];
                plies.push_back({nodes_[at].turn, next.move});
                path.push_back(step->node);
                if (step->grown) {
                    done = true;
                    return {};
                }
                return {};
            });
        }).and_then([&]() -> Result<void> {
            return simulate(nodes_[path.back()], plies)
                .and_then([&](std::int64_t outcome) { return reward(outcome); })
                .transform([&](double r) { learn(path, plies, r); });
        });
    }

    struct Step {
        std::size_t node;
        bool grown;
    };

    [[nodiscard]] auto descend(std::size_t at) -> Result<std::optional<Step>> {
        const TreeNode& node = nodes_[at];
        if (node.turn == PlayerTurn::chance) {
            const GameMove drawn = draw(node.outcomes);
            const auto known = std::ranges::find_if(
                node.children, [&](const Child& c) { return nodes_[c.node].move == drawn; });
            return known != node.children.end() ? Result<std::optional<Step>>{Step{known->node, false}}
                                                : grow(at, drawn);
        }
        if (!node.untried.empty() && node.children.size() < width(node)) {
            const GameMove move = node.untried.back();
            return grow(at, move).transform([&](std::optional<Step> step) {
                if (step) {
                    nodes_[at].untried.pop_back();
                    return step;
                }
                return nodes_[at].children.empty() ? step
                                                   : std::optional{Step{select(nodes_[at]), false}};
            });
        }
        return Step{select(node), false};
    }

    // How many moves the node may consider now.
    [[nodiscard]] auto width(const TreeNode& node) const -> std::size_t {
        if (!options_.widening) {
            return std::numeric_limits<std::size_t>::max();
        }
        const double n = static_cast<double>(node.visits);
        return portable_pow(n, options_.widening->exponent)
            .transform([&](double p) {
                const double w = std::ceil(options_.widening->factor * p);
                return w >= 1e9 ? std::size_t{1'000'000'000}
                                : std::max(std::size_t{1}, static_cast<std::size_t>(w));
            })
            .value_or(std::size_t{1'000'000'000});  // the power overflowed
    }

    [[nodiscard]] auto grow(std::size_t at, GameMove move) -> Result<std::optional<Step>> {
        if (nodes_.size() >= options_.node_budget) {
            return std::optional<Step>{};
        }
        return make_node(game_.play(nodes_[at].position, move), move)
            .transform([&](TreeNode child) {
                const std::size_t id = nodes_.size();
                nodes_.push_back(std::move(child));
                nodes_[at].children.push_back({.node = id});
                return std::optional{Step{id, true}};
            });
    }

    // The child with the greatest upper confidence bound for the side to move.
    [[nodiscard]] auto select(const TreeNode& node) const -> std::size_t {
        const double log_n = log_count(static_cast<double>(node.visits));
        const double k = options_.rave.value_or(0.0);
        const double visits = static_cast<double>(node.visits);
        const double blend = k == 0.0 ? 0.0 : std::sqrt(k / (3.0 * visits + k));
        const auto seen = [&](double mean) {
            return node.turn == PlayerTurn::maximizer ? mean : 1.0 - mean;
        };
        std::size_t best = node.children.front().node;
        double best_score = -1.0;
        for (const Child& child : node.children) {
            const TreeNode& c = nodes_[child.node];
            const double n = static_cast<double>(c.visits);  // at least one playout went there
            const double mean = seen(c.total / n);
            const double first =
                child.first_visits == 0
                    ? mean
                    : seen(child.first_total / static_cast<double>(child.first_visits));
            const double score = (1.0 - blend) * mean + blend * first +
                                 options_.exploration * std::sqrt(log_n / n);
            if (score > best_score) {
                best_score = score;
                best = child.node;
            }
        }
        return best;
    }

    [[nodiscard]] auto draw(const std::vector<ChanceOutcome>& outcomes) -> GameMove {
        double total = 0.0;
        for (const ChanceOutcome& c : outcomes) {
            total += static_cast<double>(c.weight);
        }
        double left = rng_.next_unit() * total;
        for (const ChanceOutcome& c : outcomes) {
            left -= static_cast<double>(c.weight);
            if (left < 0.0) {
                return c.move;
            }
        }
        return outcomes.back().move;  // rounding
    }

    // Plays on from the last node of the path to the end of the game.
    [[nodiscard]] auto simulate(const TreeNode& from, std::vector<Ply>& plies)
        -> Result<std::int64_t> {
        if (from.outcome) {
            return *from.outcome;
        }
        GamePosition p = from.position;
        return try_find_first(std::views::iota(0UZ, options_.playout_depth), [&](std::size_t depth) -> Result<std::optional<std::int64_t>> {
            const PlayerTurn turn = game_.turn(p);
            return (turn == PlayerTurn::chance
                    ? chances_of(game_, p).transform([&](const auto& c) { return draw(c); })
                    : moves_of(game_, p).and_then([&](const auto& moves) { return choose(p, moves); })).and_then([&](const auto& move) -> Result<std::optional<std::int64_t>> {
                plies.push_back({turn, move});
                p = game_.play(p, move);
                if (const auto outcome = game_.outcome(p)) {
                    return *outcome;
                }
                return {};
            });
        }).and_then([&](auto decided) -> Result<std::int64_t> {
            if (decided) {
                return *std::move(decided);
            }
            return options_.estimate ? Result<std::int64_t>{options_.estimate(p)}
                                     : make_error<std::int64_t>(MathError::not_converged);
        });
    }

    [[nodiscard]] auto choose(const GamePosition& p, const std::vector<GameMove>& moves)
        -> Result<GameMove> {
        if (!options_.policy) {
            const auto pick = static_cast<std::size_t>(rng_.next_u64() % moves.size());
            return moves[pick];
        }
        const GameMove move = options_.policy(p, moves, rng_);
        return std::ranges::contains(moves, move) ? Result<GameMove>{move}
                                                  : make_error<GameMove>(MathError::domain_error);
    }

    [[nodiscard]] auto reward(std::int64_t outcome) const -> Result<double> {
        if (outcome < options_.low || outcome > options_.high) {
            return make_error<double>(MathError::domain_error);
        }
        return (static_cast<double>(outcome) - static_cast<double>(options_.low)) / span();
    }
    [[nodiscard]] auto span() const -> double {
        return static_cast<double>(options_.high) - static_cast<double>(options_.low);
    }

    auto learn(const std::vector<std::size_t>& path, const std::vector<Ply>& plies, double r)
        -> void {
        for (const std::size_t id : path) {
            ++nodes_[id].visits;
            nodes_[id].total += r;
        }
        if (!options_.rave) {
            return;
        }
        // From the end back: the plies made at a node of the path or later.
        std::set<Ply> later;
        for (const Ply& ply : plies | std::views::drop(path.size())) {
            later.insert(ply);
        }
        for (std::size_t i = std::min(path.size(), plies.size()); i-- > 0;) {
            later.insert(plies[i]);
            TreeNode& node = nodes_[path[i]];
            for (Child& child : node.children) {
                if (later.contains({node.turn, nodes_[child.node].move})) {
                    ++child.first_visits;
                    child.first_total += r;
                }
            }
        }
    }

    [[nodiscard]] auto report() const -> TreeSearchResult {
        const TreeNode& root = nodes_.front();
        TreeSearchResult result{.playouts = root.visits, .nodes = nodes_.size()};
        for (const Child& child : root.children) {
            const TreeNode& c = nodes_[child.node];
            const double mean = c.total / static_cast<double>(c.visits);
            result.moves.push_back(
                {c.move, c.visits, static_cast<double>(options_.low) + mean * span()});
        }
        const bool maximizer = root.turn == PlayerTurn::maximizer;
        result.move = std::ranges::max_element(result.moves, {}, [&](const MoveStatistics& m) {
                          return std::pair{m.visits, maximizer ? m.value : -m.value};
                      })->move;
        return result;
    }

    const GameRules& game_;
    const TreeSearchOptions& options_;
    Rng rng_;
    std::vector<TreeNode> nodes_;
};

auto valid(const TreeSearchOptions& o) -> bool {
    return o.playouts > 0 && o.node_budget > 1 && o.low < o.high && non_negative(o.exploration) &&
           (!o.rave || non_negative(*o.rave)) &&
           (!o.widening || (non_negative(o.widening->factor) && non_negative(o.widening->exponent)));
}

// --- Bandits -----------------------------------------------------------------------

constexpr std::size_t kMaxRounds = std::size_t{1} << 24;
constexpr std::size_t kMaxArms = std::size_t{1} << 20;

// Plays the rounds; `choose` names the arm of round t = 0, 1, ... and `learn` hears the reward.
template <class Choose, class Learn>
auto play_rounds(const BanditArm& pull, std::size_t arms, std::size_t rounds, Rng environment,
                 Choose choose, Learn learn) -> Result<BanditRun> {
    if (!pull || arms == 0) {
        return make_error<BanditRun>(MathError::domain_error);
    }
    if (arms > kMaxArms || rounds > kMaxRounds) {
        return make_error<BanditRun>(MathError::not_implemented);
    }
    BanditRun run{.arms = std::vector<ArmStatistics>(arms)};
    for (std::size_t t = 0; t < rounds; ++t) {
        const std::size_t arm = choose(std::span<const ArmStatistics>{run.arms}, t);
        const double r = pull(arm, environment);
        if (!(r >= 0.0 && r <= 1.0)) {
            return make_error<BanditRun>(MathError::domain_error);
        }
        ArmStatistics& a = run.arms[arm];
        ++a.pulls;
        a.mean += (r - a.mean) / static_cast<double>(a.pulls);
        run.total += r;
        run.choices.push_back(arm);
        learn(arm, r);
    }
    return run;
}

// The arm of greatest score, the first of equals.
template <class Score>
auto best_arm(std::span<const ArmStatistics> arms, Score score) -> std::size_t {
    std::size_t best = 0;
    double best_score = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < arms.size(); ++i) {
        if (const double s = score(arms[i]); s > best_score) {
            best_score = s;
            best = i;
        }
    }
    return best;
}

constexpr auto kNothing = [](std::size_t, double) {};

}  // namespace

auto monte_carlo_tree_search(const GameRules& game, const GamePosition& start,
                             const TreeSearchOptions& options) -> Result<TreeSearchResult> {
    if (!game_detail::complete(game) || !valid(options)) {
        return make_error<TreeSearchResult>(MathError::domain_error);
    }
    return PlayoutTree(game, options).run(start);
}

auto epsilon_greedy(const BanditArm& pull, std::size_t arms, std::size_t rounds, double epsilon,
                    std::uint64_t seed) -> Result<BanditRun> {
    if (!(epsilon >= 0.0 && epsilon <= 1.0)) {
        return make_error<BanditRun>(MathError::domain_error);
    }
    const Rng root = Rng::seeded(seed);
    Rng own = root.split(0);
    return play_rounds(
        pull, arms, rounds, root.split(1),
        [&](std::span<const ArmStatistics> seen, std::size_t t) -> std::size_t {
            if (t < arms) {
                return t;
            }
            if (own.next_unit() < epsilon) {
                return static_cast<std::size_t>(own.next_u64() % arms);
            }
            return best_arm(seen, [](const ArmStatistics& a) { return a.mean; });
        },
        kNothing);
}

auto ucb1(const BanditArm& pull, std::size_t arms, std::size_t rounds, double exploration,
          std::uint64_t seed) -> Result<BanditRun> {
    if (!non_negative(exploration)) {
        return make_error<BanditRun>(MathError::domain_error);
    }
    return play_rounds(
        pull, arms, rounds, Rng::seeded(seed).split(1),
        [&](std::span<const ArmStatistics> seen, std::size_t t) -> std::size_t {
            if (t < arms) {
                return t;
            }
            const double log_t = log_count(static_cast<double>(t));
            return best_arm(seen, [&](const ArmStatistics& a) {
                return a.mean + exploration * std::sqrt(log_t / static_cast<double>(a.pulls));
            });
        },
        kNothing);
}

auto thompson_sampling(const BanditArm& pull, std::size_t arms, std::size_t rounds,
                       std::uint64_t seed) -> Result<BanditRun> {
    if (arms > kMaxArms) {
        return make_error<BanditRun>(MathError::not_implemented);
    }
    const Rng root = Rng::seeded(seed);
    Rng own = root.split(0);
    // Successes + 1 and failures + 1: the parameters of the posteriors, always at least 1.
    std::vector<std::pair<double, double>> beta(arms, {1.0, 1.0});
    return play_rounds(
        pull, arms, rounds, root.split(1),
        [&](std::span<const ArmStatistics>, std::size_t) -> std::size_t {
            std::size_t best = 0;
            double best_draw = -1.0;
            for (std::size_t i = 0; i < arms; ++i) {
                const double x = portable_gamma(beta[i].first, own).value_or(0.0);
                const double y = portable_gamma(beta[i].second, own).value_or(0.0);
                if (const double draw = x / (x + y); draw > best_draw) {
                    best_draw = draw;
                    best = i;
                }
            }
            return best;
        },
        [&](std::size_t arm, double r) {
            const bool success = own.next_unit() < r;
            (success ? beta[arm].first : beta[arm].second) += 1.0;
        });
}

}  // namespace nimblecas
