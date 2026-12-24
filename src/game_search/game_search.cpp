// NimbleCAS game search: minimax and its refinements, proof numbers, chance positions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.game_search;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.rng;

namespace nimblecas {

namespace game_detail {

auto complete(const GameRules& game) -> bool {
    return game.turn && game.outcome && game.moves && game.play;
}

auto moves_of(const GameRules& game, const GamePosition& position)
    -> Result<std::vector<GameMove>> {
    auto moves = game.moves(position);
    return moves.empty() ? make_error<std::vector<GameMove>>(MathError::domain_error)
                         : Result<std::vector<GameMove>>{std::move(moves)};
}

auto chances_of(const GameRules& game, const GamePosition& position)
    -> Result<std::vector<ChanceOutcome>> {
    if (!game.chances) {
        return make_error<std::vector<ChanceOutcome>>(MathError::domain_error);
    }
    auto outcomes = game.chances(position);
    const bool negative =
        std::ranges::any_of(outcomes, [](const ChanceOutcome& c) { return c.weight < 0; });
    std::erase_if(outcomes, [](const ChanceOutcome& c) { return c.weight == 0; });
    if (negative || outcomes.empty()) {
        return make_error<std::vector<ChanceOutcome>>(MathError::domain_error);
    }
    return outcomes;
}

}  // namespace game_detail

namespace {

using game_detail::PositionHash;

constexpr auto kLeast = std::numeric_limits<std::int64_t>::min();
constexpr auto kMost = std::numeric_limits<std::int64_t>::max();
constexpr std::size_t kMaxPlies = 160;  // bounds the recursion

// Values as the side to move sees them. ~v reverses the order of all of int64, which -v does not.
auto seen_by(PlayerTurn turn, std::int64_t value) -> std::int64_t {
    return turn == PlayerTurn::maximizer ? value : ~value;
}

struct Window {
    std::int64_t low{kLeast};
    std::int64_t high{kMost};

    // The same window for the other way of seeing; seen_by is its own inverse.
    [[nodiscard]] auto seen(PlayerTurn turn) const -> Window {
        return turn == PlayerTurn::maximizer ? *this : Window{~high, ~low};
    }
};

struct Found {
    std::int64_t value{};
    std::vector<GameMove> line;
    bool proven{true};
};

enum class Method : std::uint8_t { exhaustive, cutoffs, scout };

// Inside the window a value is exact; at or outside its ends it is a bound (fail-soft). The ends
// of int64 are exact all the same, since nothing lies beyond them.
class Search {
public:
    Search(const GameRules& game, const GameSearchOptions& options, Method method, bool remember)
        : game_(game), options_(options), method_(method), remember_(remember) {}

    [[nodiscard]] auto run(const GamePosition& start, std::size_t depth) -> Result<GameValue> {
        return visit(start, depth, {}).transform([&](Found found) {
            return GameValue{.value = found.value,
                             .line = std::move(found.line),
                             .proven = found.proven,
                             .depth = depth,
                             .nodes = nodes_};
        });
    }
    [[nodiscard]] auto out_of_budget() const -> bool { return nodes_ > options_.node_budget; }

private:
    enum class Kind : std::uint8_t { exact, at_least, at_most };
    struct Entry {
        std::int64_t value;
        Kind kind;
        bool proven;
        std::size_t depth;
        GameMove move;
    };

    [[nodiscard]] auto visit(const GamePosition& p, std::size_t depth, Window window)
        -> Result<Found> {
        if (++nodes_ > options_.node_budget) {
            return make_error<Found>(MathError::not_converged);
        }
        if (const auto outcome = game_.outcome(p)) {
            return Found{.value = *outcome};
        }
        if (depth == 0) {
            return stop(p, options_.noisy ? options_.noisy_depth : 0, window);
        }
        const PlayerTurn turn = game_.turn(p);
        if (turn == PlayerTurn::chance) {
            return make_error<Found>(MathError::domain_error);
        }
        const auto known = remember_ ? recall(p) : std::nullopt;
        if (known) {
            if (auto answer = usable(*known, depth, window)) {
                return *std::move(answer);
            }
        }
        return game_detail::moves_of(game_, p)
            .transform([&](std::vector<GameMove> moves) {
                return ordered(p, std::move(moves), known);
            })
            .and_then([&](const std::vector<GameMove>& moves) {
                return best_of(p, turn, moves, window, std::nullopt,
                               [&](const GamePosition& next, Window w) {
                                   return visit(next, depth - 1, w);
                               });
            })
            .transform([&](Found found) {
                if (remember_) {
                    keep(p, depth, window, found);
                }
                return found;
            });
    }

    // At the depth limit: the estimate, or better after noisy moves.
    [[nodiscard]] auto stop(const GamePosition& p, std::size_t noisy_left, Window window)
        -> Result<Found> {
        if (!options_.estimate) {
            return make_error<Found>(MathError::not_converged);
        }
        const std::int64_t estimate = options_.estimate(p);
        const PlayerTurn turn = game_.turn(p);
        if (turn == PlayerTurn::chance) {
            return make_error<Found>(MathError::domain_error);
        }
        Found stay{.value = estimate, .line = {}, .proven = false};
        const auto moves = noisy_left == 0 ? std::vector<GameMove>{} : options_.noisy(p);
        if (moves.empty()) {
            return stay;
        }
        return best_of(p, turn, moves, window, std::move(stay),
                       [&](const GamePosition& next, Window w) -> Result<Found> {
                           if (++nodes_ > options_.node_budget) {
                               return make_error<Found>(MathError::not_converged);
                           }
                           if (const auto outcome = game_.outcome(next)) {
                               return Found{.value = *outcome};
                           }
                           return stop(next, noisy_left - 1, w);
                       });
    }

    // The best move for `turn`; `floor` is what the side to move has without moving.
    template <class Child>
    [[nodiscard]] auto best_of(const GamePosition& p, PlayerTurn turn,
                               const std::vector<GameMove>& moves, Window absolute,
                               std::optional<Found> floor, Child child) -> Result<Found> {
        const Window window = absolute.seen(turn);
        std::optional<Found> best = std::move(floor);
        bool proven = !best || best->proven;
        return try_find_first(moves, [&](const GameMove move) -> Result<std::optional<bool>> {
            const GamePosition next = game_.play(p, move);
            const std::int64_t reached =
                best ? std::max(window.low, seen_by(turn, best->value)) : window.low;
            if (method_ != Method::exhaustive && best && reached >= window.high) {
                return true;
            }
            const Window open = method_ == Method::exhaustive ? Window{}
                                                              : Window{reached, window.high};
            const bool ask = method_ == Method::scout && best && open.low + 1 < open.high;
            return child(next, (ask ? Window{open.low, open.low + 1} : open).seen(turn))
                    .and_then([&](Found found) -> Result<Found> {
                        const std::int64_t v = seen_by(turn, found.value);
                        // Better, but how much better was not asked.
                        return ask && v > open.low && v < open.high
                                   ? child(next, open.seen(turn))
                                   : Result<Found>{std::move(found)};
                    })
                    .transform([&](Found found) {
                        proven = proven && found.proven;
                        if (!best || seen_by(turn, found.value) > seen_by(turn, best->value)) {
                            found.line.insert(found.line.begin(), move);
                            best = std::move(found);
                        }
                    }).and_then([&]() -> Result<std::optional<bool>> { return {}; });
        }).and_then([&](const auto&) -> Result<Found> {
            best->proven = proven;  // the caller passes a floor or at least one move
            return *std::move(best);
        });
    }

    [[nodiscard]] auto ordered(const GamePosition& p, std::vector<GameMove> moves,
                               const std::optional<Entry>& known) const -> std::vector<GameMove> {
        if (options_.rank) {
            std::vector<std::pair<std::int64_t, GameMove>> ranked;
            for (const GameMove move : moves) {
                ranked.emplace_back(options_.rank(p, move), move);
            }
            std::ranges::stable_sort(ranked, std::greater{},
                                     &std::pair<std::int64_t, GameMove>::first);
            std::ranges::copy(ranked | std::views::values, moves.begin());
        }
        if (known) {
            std::ranges::stable_partition(moves, [&](GameMove m) { return m == known->move; });
        }
        return moves;
    }

    [[nodiscard]] auto recall(const GamePosition& p) const -> std::optional<Entry> {
        const auto found = table_.find(p);
        return found == table_.end() ? std::nullopt : std::optional{found->second};
    }

    // An entry stands for the search to `depth` only if that search would see the same tree: it
    // had the same depth, or it met no depth limit and had no more depth than this one.
    [[nodiscard]] static auto usable(const Entry& e, std::size_t depth, Window window)
        -> std::optional<Found> {
        const bool same = e.depth == depth || (e.proven && e.depth < depth);
        const bool enough = e.kind == Kind::exact ||
                            (e.kind == Kind::at_least && e.value >= window.high) ||
                            (e.kind == Kind::at_most && e.value <= window.low);
        if (!same || !enough) {
            return std::nullopt;
        }
        return Found{.value = e.value, .line = {e.move}, .proven = e.proven};
    }

    auto keep(const GamePosition& p, std::size_t depth, Window window, const Found& found)
        -> void {
        const Kind kind = found.value >= window.high && window.high != kMost ? Kind::at_least
                          : found.value <= window.low && window.low != kLeast ? Kind::at_most
                                                                              : Kind::exact;
        table_.insert_or_assign(p, Entry{.value = found.value,
                                         .kind = kind,
                                         .proven = found.proven,
                                         .depth = depth,
                                         .move = found.line.front()});
    }

    const GameRules& game_;
    const GameSearchOptions& options_;
    Method method_;
    bool remember_;
    std::uint64_t nodes_{};
    std::unordered_map<GamePosition, Entry, PositionHash> table_;
};

auto accepted(const GameRules& game, const GameSearchOptions& options) -> Result<void> {
    if (!game_detail::complete(game)) {
        return std::unexpected(MathError::domain_error);
    }
    const std::size_t noisy = options.noisy ? options.noisy_depth : 0;
    if (options.depth > kMaxPlies || noisy > kMaxPlies - options.depth) {
        return std::unexpected(MathError::not_implemented);
    }
    return {};
}

auto single_search(const GameRules& game, const GamePosition& start,
                   const GameSearchOptions& options, Method method) -> Result<GameValue> {
    return accepted(game, options).and_then([&] {
        return Search(game, options, method, false).run(start, options.depth);
    });
}

}  // namespace

auto minimax(const GameRules& game, const GamePosition& start, const GameSearchOptions& options)
    -> Result<GameValue> {
    return single_search(game, start, options, Method::exhaustive);
}

auto alpha_beta(const GameRules& game, const GamePosition& start,
                const GameSearchOptions& options) -> Result<GameValue> {
    return single_search(game, start, options, Method::cutoffs);
}

auto principal_variation_search(const GameRules& game, const GamePosition& start,
                                const GameSearchOptions& options) -> Result<GameValue> {
    return single_search(game, start, options, Method::scout);
}

auto iterative_deepening_search(const GameRules& game, const GamePosition& start,
                                const GameSearchOptions& options) -> Result<GameValue> {
    return accepted(game, options).and_then([&] {
        Search search(game, options, Method::scout, true);
        auto last = search.run(start, 0);
        for (std::size_t depth = 1; depth <= options.depth; ++depth) {
            if (last && last->proven) {
                break;
            }
            auto deeper = search.run(start, depth);
            if (search.out_of_budget()) {
                break;
            }
            last = std::move(deeper);
            // Too shallow without an estimate is no reason to stop; any other error is.
            if (!last && last.error() != MathError::not_converged) {
                break;
            }
        }
        return last;
    });
}

// --- Proof numbers ---------------------------------------------------------------

namespace {

constexpr std::uint64_t kInfinite = std::numeric_limits<std::uint64_t>::max();
constexpr std::size_t kNoNode = std::numeric_limits<std::size_t>::max();

auto plus(std::uint64_t a, std::uint64_t b) -> std::uint64_t {
    return a > kInfinite - b ? kInfinite : a + b;
}

struct ProofNode {
    GamePosition position;
    GameMove move{};
    std::size_t parent{kNoNode};
    std::size_t first{};  // the children are consecutive
    std::size_t count{};
    bool maximizer{};
    std::uint64_t proof{1};
    std::uint64_t disproof{1};
};

class ProofTree {
public:
    ProofTree(const GameRules& game, std::int64_t threshold, std::uint64_t budget)
        : game_(game), threshold_(threshold), budget_(budget) {}

    [[nodiscard]] auto run(const GamePosition& start) -> Result<GameProof> {
        return add(start, 0, kNoNode).and_then([&] { return grow(); }).transform([&] {
            const ProofNode& root = nodes_.front();
            GameProof result{.reached = std::nullopt,
                             .move = std::nullopt,
                             .proof = root.proof,
                             .disproof = root.disproof,
                             .nodes = nodes_.size()};
            if (root.proof == 0 || root.disproof == 0) {
                result.reached = root.proof == 0;
                // Whoever has the result moves here: name the move that keeps it.
                if (root.maximizer == *result.reached) {
                    for (const ProofNode& child : children(root)) {
                        if ((root.maximizer ? child.proof : child.disproof) == 0) {
                            result.move = child.move;
                            break;
                        }
                    }
                }
            }
            return result;
        });
    }

private:
    [[nodiscard]] auto children(const ProofNode& n) const -> std::span<const ProofNode> {
        return std::span{nodes_}.subspan(n.first, n.count);
    }

    [[nodiscard]] auto add(GamePosition position, GameMove move, std::size_t parent)
        -> Result<void> {
        ProofNode node{.position = std::move(position), .move = move, .parent = parent};
        const auto outcome = game_.outcome(node.position);
        const PlayerTurn turn = outcome ? PlayerTurn::maximizer : game_.turn(node.position);
        if (turn == PlayerTurn::chance) {
            return std::unexpected(MathError::domain_error);
        }
        node.maximizer = turn == PlayerTurn::maximizer;
        if (outcome) {
            node.proof = *outcome >= threshold_ ? 0 : kInfinite;
            node.disproof = *outcome >= threshold_ ? kInfinite : 0;
        }
        nodes_.push_back(std::move(node));
        return {};
    }

    // Expands the leaf whose value would settle the most, until the root is settled.
    [[nodiscard]] auto grow() -> Result<void> {
        while (nodes_.front().proof != 0 && nodes_.front().disproof != 0) {
            std::size_t at = 0;
            while (nodes_[at].count != 0) {
                const ProofNode& n = nodes_[at];
                const auto cost = [&](const ProofNode& c) {
                    return n.maximizer ? c.proof : c.disproof;
                };
                const auto best = std::ranges::min_element(children(n), {}, cost);
                at = n.first + static_cast<std::size_t>(
                                   std::ranges::distance(children(n).begin(), best));
            }
            const GamePosition position = nodes_[at].position;
            const auto moves = game_detail::moves_of(game_, position);
            if (!moves) {
                return std::unexpected(moves.error());
            }
            if (moves->size() > budget_ - std::min<std::uint64_t>(budget_, nodes_.size())) {
                return {};  // the budget is spent: the root stays open
            }
            nodes_[at].first = nodes_.size();
            for (const GameMove move : *moves) {
                if (const auto added = add(game_.play(position, move), move, at); !added) {
                    return added;
                }
            }
            nodes_[at].count = moves->size();
            for (; at != kNoNode; at = nodes_[at].parent) {
                update(nodes_[at]);
            }
        }
        return {};
    }

    auto update(ProofNode& n) const -> void {
        std::uint64_t least_proof = kInfinite;
        std::uint64_t least_disproof = kInfinite;
        std::uint64_t all_proofs = 0;
        std::uint64_t all_disproofs = 0;
        for (const ProofNode& c : children(n)) {
            least_proof = std::min(least_proof, c.proof);
            least_disproof = std::min(least_disproof, c.disproof);
            all_proofs = plus(all_proofs, c.proof);
            all_disproofs = plus(all_disproofs, c.disproof);
        }
        n.proof = n.maximizer ? least_proof : all_proofs;
        n.disproof = n.maximizer ? all_disproofs : least_disproof;
    }

    const GameRules& game_;
    std::int64_t threshold_;
    std::uint64_t budget_;
    std::vector<ProofNode> nodes_;
};

// --- Chance ------------------------------------------------------------------------

class Expectation {
public:
    Expectation(const GameRules& game, const GameSearchOptions& options)
        : game_(game), options_(options) {}

    [[nodiscard]] auto visit(const GamePosition& p, std::size_t depth)
        -> Result<ExpectedGameValue> {
        if (++nodes_ > options_.node_budget) {
            return make_error<ExpectedGameValue>(MathError::not_converged);
        }
        if (const auto outcome = game_.outcome(p)) {
            return leaf(*outcome, true);
        }
        if (depth == 0) {
            return options_.estimate ? Result<ExpectedGameValue>{leaf(options_.estimate(p), false)}
                                     : make_error<ExpectedGameValue>(MathError::not_converged);
        }
        const PlayerTurn turn = game_.turn(p);
        return (turn == PlayerTurn::chance ? average(p, depth) : best(p, turn, depth))
            .transform([&](ExpectedGameValue v) {
                v.nodes = nodes_;
                return v;
            });
    }

private:
    [[nodiscard]] auto leaf(std::int64_t value, bool proven) const -> ExpectedGameValue {
        return {.value = BigRational::from_int(value),
                .move = std::nullopt,
                .proven = proven,
                .nodes = nodes_};
    }

    [[nodiscard]] auto average(const GamePosition& p, std::size_t depth)
        -> Result<ExpectedGameValue> {
        return game_detail::chances_of(game_, p).and_then(
            [&](const std::vector<ChanceOutcome>& outcomes) -> Result<ExpectedGameValue> {
                BigRational sum = BigRational::from_int(0);
                BigRational total = BigRational::from_int(0);
                bool proven = true;
                return try_for_each(outcomes, [&](const ChanceOutcome& c) -> Result<void> {
                    const BigRational weight = BigRational::from_int(c.weight);
                    return visit(game_.play(p, c.move), depth - 1)
                                          .transform([&](const ExpectedGameValue& v) {
                                              sum = sum.add(v.value.multiply(weight));
                                              total = total.add(weight);
                                              proven = proven && v.proven;
                                          });
                }).and_then([&]() -> Result<ExpectedGameValue> {
                    return sum.divide(total).transform([&](BigRational mean) {
                        return ExpectedGameValue{.value = std::move(mean),
                                                 .move = std::nullopt,
                                                 .proven = proven,
                                                 .nodes = nodes_};
                    });
                });
            });
    }

    [[nodiscard]] auto best(const GamePosition& p, PlayerTurn turn, std::size_t depth)
        -> Result<ExpectedGameValue> {
        return game_detail::moves_of(game_, p).and_then(
            [&](const std::vector<GameMove>& moves) -> Result<ExpectedGameValue> {
                std::optional<ExpectedGameValue> best;
                bool proven = true;
                return try_for_each(moves, [&](const GameMove move) -> Result<void> {
                    return visit(game_.play(p, move), depth - 1).transform([&](ExpectedGameValue v) {
                            proven = proven && v.proven;
                            if (!best || (turn == PlayerTurn::maximizer ? v.value > best->value
                                                                        : v.value < best->value)) {
                                best = std::move(v);
                                best->move = move;
                            }
                        });
                }).and_then([&]() -> Result<ExpectedGameValue> {
                    best->proven = proven;  // there was at least one move
                    return *std::move(best);
                });
            });
    }

    const GameRules& game_;
    const GameSearchOptions& options_;
    std::uint64_t nodes_{};
};

}  // namespace

auto proof_number_search(const GameRules& game, const GamePosition& start, std::int64_t threshold,
                         std::uint64_t node_budget) -> Result<GameProof> {
    if (!game_detail::complete(game)) {
        return make_error<GameProof>(MathError::domain_error);
    }
    if (node_budget > (std::uint64_t{1} << 24)) {
        return make_error<GameProof>(MathError::not_implemented);
    }
    return ProofTree(game, threshold, node_budget).run(start);
}

auto expectiminimax(const GameRules& game, const GamePosition& start,
                    const GameSearchOptions& options) -> Result<ExpectedGameValue> {
    return accepted(game, options).and_then([&] {
        return Expectation(game, options).visit(start, options.depth);
    });
}

}  // namespace nimblecas
