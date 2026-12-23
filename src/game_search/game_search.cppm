// NimbleCAS search in games: exact and heuristic play, Monte Carlo trees, bandits, nimbers.
// @author Olumuyiwa Oluwasanmi
//
// A game is given by callables on positions. Every value is seen from the maximizer's side; the
// maximizer and the minimizer may move in any order, so passes and double moves need nothing
// special. Results are deterministic: the randomized searches take a seed and give the same
// answer on every platform (nimblecas.rng, nimblecas.portable_math).
//
// Errors: domain_error for a game that breaks its own rules (a missing callable, a position that
// is neither over nor has a move, a chance position in a function that takes none);
// not_converged when a budget or a depth limit is spent before there is an answer;
// not_implemented beyond a stated limit. The callables must not throw and must be pure.

export module nimblecas.game_search;

import std;
import nimblecas.core;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.rng;

export namespace nimblecas {

using GameMove = std::int64_t;                   // any name the rules give a move
using GamePosition = std::vector<std::int64_t>;  // any encoding; equal means same position

enum class PlayerTurn : std::uint8_t { maximizer, minimizer, chance };

struct ChanceOutcome {
    GameMove move{};
    std::int64_t weight{1};  // relative frequency, not negative

    [[nodiscard]] auto operator==(const ChanceOutcome&) const -> bool = default;
};

struct GameRules {
    std::function<PlayerTurn(const GamePosition&)> turn;
    // The value of a finished game; nullopt while it goes on. Asked before the others.
    std::function<std::optional<std::int64_t>(const GamePosition&)> outcome;
    std::function<std::vector<GameMove>(const GamePosition&)> moves;
    std::function<GamePosition(const GamePosition&, GameMove)> play;
    // Only for games with chance positions: what can happen there.
    std::function<std::vector<ChanceOutcome>(const GamePosition&)> chances{};
};

// --- Exact and depth-limited play ---------------------------------------------
struct GameSearchOptions {
    std::size_t depth{64};               // plies; depth + noisy_depth is at most 160
    std::uint64_t node_budget{10'000'000};
    // The estimated value of an unfinished position at the depth limit. Without it, reaching the
    // limit is not_converged.
    std::function<std::int64_t(const GamePosition&)> estimate{};
    // Moves with a greater rank are tried first; ties keep the order of the rules.
    std::function<std::int64_t(const GamePosition&, GameMove)> rank{};
    // Quiescence: the moves still tried at the depth limit, for up to noisy_depth plies. The side
    // to move may always stop and take the estimate instead.
    std::function<std::vector<GameMove>(const GamePosition&)> noisy{};
    std::size_t noisy_depth{8};
};

struct GameValue {
    std::int64_t value{};
    std::vector<GameMove> line;  // best play for both sides; it reaches a position of that value
    bool proven{};               // no estimate was used: this is the value of the game
    std::size_t depth{};         // the depth limit of the search that gave the value
    std::uint64_t nodes{};       // positions visited

    [[nodiscard]] auto operator==(const GameValue&) const -> bool = default;
};

// The value by plain exhaustive search. No chance positions.
[[nodiscard]] auto minimax(const GameRules& game, const GamePosition& start,
                           const GameSearchOptions& options = {}) -> Result<GameValue>;

// The same value as minimax. Moves that cannot matter are cut off.
[[nodiscard]] auto alpha_beta(const GameRules& game, const GamePosition& start,
                              const GameSearchOptions& options = {}) -> Result<GameValue>;

// The same value as minimax: every move after the first is only asked, with an empty window,
// whether it is better, and searched again if it is.
[[nodiscard]] auto principal_variation_search(const GameRules& game, const GamePosition& start,
                                              const GameSearchOptions& options = {})
    -> Result<GameValue>;

// Principal variation search to depth 1, 2, ... options.depth, with a table of the positions
// already met; it stops early once the value is proven. When the budget runs out, the last
// completed depth is the answer (not_converged if there is none). The value is that of minimax
// at the reported depth. `line` starts with a best move and may stop early.
[[nodiscard]] auto iterative_deepening_search(const GameRules& game, const GamePosition& start,
                                              const GameSearchOptions& options = {})
    -> Result<GameValue>;

struct GameProof {
    std::optional<bool> reached;       // nullopt: the budget was spent, nothing is known
    std::optional<GameMove> move;      // a move that keeps the proven result, if there is one
    std::uint64_t proof{};             // least number of leaves still to be won to prove it
    std::uint64_t disproof{};          // and to disprove it
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const GameProof&) const -> bool = default;
};

// Proof-number search: can the maximizer force an outcome of at least `threshold`? No chance
// positions. The tree is kept in memory: not_implemented above 2^24 nodes of budget.
[[nodiscard]] auto proof_number_search(const GameRules& game, const GamePosition& start,
                                       std::int64_t threshold,
                                       std::uint64_t node_budget = 1'000'000) -> Result<GameProof>;

struct ExpectedGameValue {
    BigRational value;
    std::optional<GameMove> move;  // a best move; nullopt when the start is over or chance's
    bool proven{};                 // no estimate was used
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const ExpectedGameValue&) const -> bool = default;
};

// The exact expected value under best play, with chance positions. domain_error if the weights of
// a chance position are negative or all zero. `rank` and `noisy` are not used.
[[nodiscard]] auto expectiminimax(const GameRules& game, const GamePosition& start,
                                  const GameSearchOptions& options = {})
    -> Result<ExpectedGameValue>;

// --- Monte Carlo tree search ---------------------------------------------------
// A position visited n times considers its first ceil(factor * n^exponent) moves, at least one.
struct ProgressiveWidening {
    double factor{1.0};
    double exponent{0.5};
};

struct TreeSearchOptions {
    std::uint64_t playouts{10'000};
    std::size_t node_budget{1'000'000};  // when the tree is full, playouts go on without growth
    double exploration{1.4142135623730951};  // c in mean + c sqrt(ln N / n), on rewards in [0, 1]
    std::int64_t low{-1};   // every outcome lies in [low, high]; it is scaled to [0, 1]
    std::int64_t high{1};
    std::uint64_t seed{1};
    std::size_t playout_depth{1000};  // plies after leaving the tree
    // The value at that depth; without it, a playout that gets there is not_converged.
    std::function<std::int64_t(const GamePosition&)> estimate{};
    // The move of a playout, which must be one of those offered; uniformly random if absent.
    std::function<GameMove(const GamePosition&, std::span<const GameMove>, Rng&)> policy{};
    // Rapid action value estimation: k in the weight sqrt(k / (3 N + k)) of the
    // all-moves-as-first mean. Moves of the same name must mean the same thing.
    std::optional<double> rave{};
    std::optional<ProgressiveWidening> widening{};
};

struct MoveStatistics {
    GameMove move{};
    std::uint64_t visits{};
    double value{};  // mean outcome of its playouts, in the units of the outcomes

    [[nodiscard]] auto operator==(const MoveStatistics&) const -> bool = default;
};

struct TreeSearchResult {
    GameMove move{};                    // the most visited, then the better mean, then the first
    std::vector<MoveStatistics> moves;  // the moves tried at the start position, in order
    std::uint64_t playouts{};
    std::size_t nodes{};

    [[nodiscard]] auto operator==(const TreeSearchResult&) const -> bool = default;
};

// UCT. It estimates and proves nothing: the best move is found in the limit of many playouts.
// One player (only the maximizer moves), two players and chance positions are all allowed, but
// the start position must be a player's. domain_error for an outcome outside [low, high],
// low >= high, no playouts, or a parameter that is negative or not finite.
[[nodiscard]] auto monte_carlo_tree_search(const GameRules& game, const GamePosition& start,
                                           const TreeSearchOptions& options = {})
    -> Result<TreeSearchResult>;

// --- Multi-armed bandits --------------------------------------------------------
// The reward, in [0, 1], of pulling an arm; the generator is the environment's own.
using BanditArm = std::function<double(std::size_t arm, Rng& rng)>;

struct ArmStatistics {
    std::uint64_t pulls{};
    double mean{};

    [[nodiscard]] auto operator==(const ArmStatistics&) const -> bool = default;
};

struct BanditRun {
    std::vector<ArmStatistics> arms;
    std::vector<std::size_t> choices;  // the arm of each round
    double total{};                    // sum of the rewards

    [[nodiscard]] auto operator==(const BanditRun&) const -> bool = default;
};

// Each policy plays `rounds` rounds. domain_error for no arms, a reward outside [0, 1] or a
// parameter out of range; not_implemented above 2^24 rounds or 2^20 arms.
//
// Every arm once, then the best mean so far, or with probability epsilon a random arm.
[[nodiscard]] auto epsilon_greedy(const BanditArm& pull, std::size_t arms, std::size_t rounds,
                                  double epsilon, std::uint64_t seed) -> Result<BanditRun>;
// Every arm once, then the largest mean + exploration * sqrt(ln t / pulls). The analysis of Auer,
// Cesa-Bianchi and Fischer has exploration sqrt(2).
[[nodiscard]] auto ucb1(const BanditArm& pull, std::size_t arms, std::size_t rounds,
                        double exploration, std::uint64_t seed) -> Result<BanditRun>;
// The largest draw from the arms' Beta posteriors, from a uniform prior. A reward strictly
// between 0 and 1 counts as a success with that probability (Agrawal and Goyal).
[[nodiscard]] auto thompson_sampling(const BanditArm& pull, std::size_t arms, std::size_t rounds,
                                     std::uint64_t seed) -> Result<BanditRun>;

// The exact Gittins index of every state of a Markov chain with rewards: the best ratio, over
// stopping rules, of discounted reward to discounted time (Varaiya, Walrand and Buyukkoc).
// domain_error unless the rows are probabilities, there is one reward for each state and
// 0 <= discount < 1; not_implemented above 32 states.
[[nodiscard]] auto gittins_indices(const BigMatrix& transition,
                                   std::span<const BigRational> reward,
                                   const BigRational& discount)
    -> Result<std::vector<BigRational>>;

// --- Impartial games, normal play: whoever cannot move loses ----------------------
using ImpartialMoves = std::function<std::vector<GamePosition>(const GamePosition&)>;

// The least non-negative integer not in the list.
[[nodiscard]] auto minimal_excludant(std::span<const std::uint64_t> values) -> std::uint64_t;
// The exclusive or: the Grundy value of a sum of games.
[[nodiscard]] auto nim_sum(std::span<const std::uint64_t> values) -> std::uint64_t;

// The Sprague-Grundy value of a position; the player to move wins if and only if it is not 0.
// domain_error if play can return to a position; not_converged above `position_budget`
// different positions.
[[nodiscard]] auto grundy_value(const ImpartialMoves& moves, const GamePosition& start,
                                std::size_t position_budget = 1'000'000) -> Result<std::uint64_t>;

struct NimMove {
    std::size_t heap{};
    std::uint64_t remaining{};  // what the move leaves in that heap

    [[nodiscard]] auto operator==(const NimMove&) const -> bool = default;
};

// A winning move in Nim, or nullopt if every move loses.
[[nodiscard]] auto nim_winning_move(std::span<const std::uint64_t> heaps)
    -> std::optional<NimMove>;

// The Grundy values of heaps 0 .. count - 1 in the octal game 0.d1 d2 d3 ...: k counters may be
// taken from a heap if d_k has bit 1 and nothing is left, bit 2 and one heap is left, bit 4 and
// two heaps are left. domain_error for a digit above 7; not_implemented for count above 20000.
[[nodiscard]] auto octal_grundy_values(std::span<const std::uint8_t> digits, std::size_t count)
    -> Result<std::vector<std::uint64_t>>;

}  // namespace nimblecas

// Shared by the implementation units; not exported.
namespace nimblecas::game_detail {

[[nodiscard]] auto complete(const GameRules& game) -> bool;

// The moves of a player's position: domain_error if there are none.
[[nodiscard]] auto moves_of(const GameRules& game, const GamePosition& position)
    -> Result<std::vector<GameMove>>;

// The outcomes of a chance position with a positive weight, and nothing else.
[[nodiscard]] auto chances_of(const GameRules& game, const GamePosition& position)
    -> Result<std::vector<ChanceOutcome>>;

struct PositionHash {
    [[nodiscard]] auto operator()(const GamePosition& position) const noexcept -> std::size_t {
        std::uint64_t h = position.size();
        for (const std::int64_t word : position) {
            h = splitmix64(h ^ static_cast<std::uint64_t>(word));
        }
        return static_cast<std::size_t>(h);
    }
};

}  // namespace nimblecas::game_detail
