// NimbleCAS game search: impartial games, and the Gittins index.
// @author Olumuyiwa Oluwasanmi

module nimblecas.game_search;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigmatrix;
import nimblecas.bigrational;

namespace nimblecas {
namespace {

using game_detail::PositionHash;

// A position being worked on, and the values of its options found so far.
struct Frame {
    GamePosition position;
    std::vector<GamePosition> options;
    std::vector<std::uint64_t> values;
};

// Rows of reward and discounted time to go, from each state of `known` while play stays there.
auto continued(const BigMatrix& transition, std::span<const BigRational> reward,
               const BigRational& discount, const std::vector<std::size_t>& known)
    -> Result<BigMatrix> {
    const BigRational one = BigRational::from_int(1);
    std::vector<std::vector<BigRational>> system;
    std::vector<std::vector<BigRational>> right;
    for (const std::size_t i : known) {
        std::vector<BigRational> row;
        for (const std::size_t j : known) {
            const BigRational p = discount.multiply(transition.at(i, j)).negate();
            row.push_back(i == j ? one.add(p) : p);
        }
        system.push_back(std::move(row));
        right.push_back({reward[i], one});
    }
    return BigMatrix::from_rows(std::move(system)).and_then([&](const BigMatrix& a) {
        return BigMatrix::from_rows(std::move(right)).and_then([&](const BigMatrix& b) {
            return a.solve(b);
        });
    });
}

auto stochastic(const BigMatrix& m) -> bool {
    for (std::size_t i = 0; i < m.rows(); ++i) {
        BigRational sum = BigRational::from_int(0);
        for (std::size_t j = 0; j < m.cols(); ++j) {
            if (m.at(i, j).sign() < 0) {
                return false;
            }
            sum = sum.add(m.at(i, j));
        }
        if (sum != BigRational::from_int(1)) {
            return false;
        }
    }
    return true;
}

}  // namespace

auto minimal_excludant(std::span<const std::uint64_t> values) -> std::uint64_t {
    std::vector<std::uint8_t> present(values.size(), 0);
    for (const std::uint64_t v : values) {
        if (v < present.size()) {
            present[static_cast<std::size_t>(v)] = 1;
        }
    }
    return static_cast<std::uint64_t>(
        std::ranges::distance(present.begin(), std::ranges::find(present, 0)));
}

auto nim_sum(std::span<const std::uint64_t> values) -> std::uint64_t {
    return std::ranges::fold_left(values, std::uint64_t{0}, std::bit_xor{});
}

auto grundy_value(const ImpartialMoves& moves, const GamePosition& start,
                  std::size_t position_budget) -> Result<std::uint64_t> {
    if (!moves) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    if (position_budget == 0) {
        return make_error<std::uint64_t>(MathError::not_converged);
    }
    // nullopt: on the stack, so meeting it again closes a cycle.
    std::unordered_map<GamePosition, std::optional<std::uint64_t>, PositionHash> values;
    std::vector<Frame> stack;
    const auto open = [&](const GamePosition& p) {
        values.emplace(p, std::nullopt);
        stack.push_back({.position = p, .options = moves(p), .values = {}});
    };
    open(start);
    while (true) {
        Frame& top = stack.back();
        if (top.options.empty()) {
            const std::uint64_t value = minimal_excludant(top.values);
            values[top.position] = value;
            stack.pop_back();
            if (stack.empty()) {
                return value;
            }
            continue;  // the parent looks its option up again
        }
        const auto known = values.find(top.options.back());
        if (known == values.end()) {
            if (values.size() >= position_budget) {
                return make_error<std::uint64_t>(MathError::not_converged);
            }
            open(GamePosition(top.options.back()));
        } else if (!known->second) {
            return make_error<std::uint64_t>(MathError::domain_error);
        } else {
            top.values.push_back(*known->second);
            top.options.pop_back();
        }
    }
}

auto nim_winning_move(std::span<const std::uint64_t> heaps) -> std::optional<NimMove> {
    const std::uint64_t sum = nim_sum(heaps);
    for (std::size_t i = 0; i < heaps.size(); ++i) {
        if ((heaps[i] ^ sum) < heaps[i]) {
            return NimMove{.heap = i, .remaining = heaps[i] ^ sum};
        }
    }
    return std::nullopt;
}

auto octal_grundy_values(std::span<const std::uint8_t> digits, std::size_t count)
    -> Result<std::vector<std::uint64_t>> {
    if (std::ranges::any_of(digits, [](std::uint8_t d) { return d > 7; })) {
        return make_error<std::vector<std::uint64_t>>(MathError::domain_error);
    }
    if (count > 20'000) {
        return make_error<std::vector<std::uint64_t>>(MathError::not_implemented);
    }
    std::vector<std::uint64_t> values;
    for (std::size_t n = 0; n < count; ++n) {
        std::vector<std::uint64_t> reached;
        for (std::size_t taken = 1; taken <= std::min(n, digits.size()); ++taken) {
            const std::uint8_t digit = digits.subspan(taken - 1).front();
            const std::size_t left = n - taken;
            if ((digit & 1U) != 0 && left == 0) {
                reached.push_back(0);
            }
            if ((digit & 2U) != 0 && left > 0) {
                reached.push_back(values[left]);
            }
            if ((digit & 4U) != 0) {
                for (std::size_t a = 1; a < left && a <= left - a; ++a) {
                    const std::size_t b = left - a;
                    reached.push_back(values[a] ^ values[b]);
                }
            }
        }
        values.push_back(minimal_excludant(reached));
    }
    return values;
}

auto gittins_indices(const BigMatrix& transition, std::span<const BigRational> reward,
                     const BigRational& discount) -> Result<std::vector<BigRational>> {
    const std::size_t n = reward.size();
    if (n > 32) {
        return make_error<std::vector<BigRational>>(MathError::not_implemented);
    }
    if (n == 0 || transition.rows() != n || transition.cols() != n || discount.sign() < 0 ||
        discount >= BigRational::from_int(1) || !stochastic(transition)) {
        return make_error<std::vector<BigRational>>(MathError::domain_error);
    }
    std::vector<std::optional<BigRational>> index(n);
    // States in order of decreasing index. From a state outside it is best to go on exactly while
    // the chain is in the states of larger index, so the best ratio outside is the next index.
    std::vector<std::size_t> known;
    return try_repeat([&] { return known.size() < n; }, [&]() -> Result<void> {
        return (known.empty() ? Result<BigMatrix>{BigMatrix::zero(0, 2)}
                                          : continued(transition, reward, discount, known)).and_then([&](const auto& values) -> Result<void> {
            std::optional<std::pair<std::size_t, BigRational>> next;
            return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
                if (index[i]) {
                    return {};
                }
                BigRational gain = reward[i];
                BigRational time = BigRational::from_int(1);
                for (std::size_t k = 0; k < known.size(); ++k) {
                    const BigRational p = discount.multiply(transition.at(i, known[k]));
                    gain = gain.add(p.multiply(values.at(k, 0)));
                    time = time.add(p.multiply(values.at(k, 1)));
                }
                // time is at least 1
                return gain.divide(time).transform([&](const auto& ratio) {
                    if (!next || ratio > next->second) {
                        next = {i, ratio};
                    }
                });
            }).transform([&] {
                index[next->first] = next->second;  // some state was left
                known.push_back(next->first);
            });
        });
    }).and_then([&]() -> Result<std::vector<BigRational>> {
        std::vector<BigRational> result;
        for (const auto& value : index) {
            result.push_back(*value);
        }
        return std::move(result);
    });
}

}  // namespace nimblecas
