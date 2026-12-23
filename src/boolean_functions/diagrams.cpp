// Binary decision diagrams and zero-suppressed diagrams.
// @author Olumuyiwa Oluwasanmi

module nimblecas.boolean_functions;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::boolean {

namespace {

using Triple = std::array<std::size_t, 3>;
struct TripleHash {
    auto operator()(const Triple& t) const -> std::size_t {
        std::uint64_t h = 0;
        for (const std::size_t x : t) {
            h = (h ^ x) * 0x9E3779B97F4A7C15;
            h ^= h >> 32;
        }
        return static_cast<std::size_t>(h);
    }
};
using Memo = std::unordered_map<Triple, std::size_t, TripleHash>;

// Nodes without repetition. The levels are numbered from the top; the constants are below all.
class NodeStore {
public:
    explicit NodeStore(std::size_t levels)
        : nodes_{{.variable = levels}, {.variable = levels}} {}
    [[nodiscard]] auto operator[](std::size_t at) const -> const DiagramNode& { return nodes_.at(at); }
    [[nodiscard]] auto size() const -> std::size_t { return nodes_.size(); }
    auto unique(std::size_t level, std::size_t low, std::size_t high) -> std::size_t {
        const auto [place, fresh] = known_.try_emplace({level, low, high}, nodes_.size());
        if (fresh) {
            nodes_.push_back({.variable = level, .low = low, .high = high});
        }
        return place->second;
    }
    // The nodes that the root reaches, children first, low before high.
    [[nodiscard]] auto extract(std::size_t root) const -> std::pair<std::vector<DiagramNode>, std::size_t> {
        std::vector<DiagramNode> out(nodes_.begin(), nodes_.begin() + 2);
        std::unordered_map<std::size_t, std::size_t> number{{0, 0}, {1, 1}};
        std::vector<std::size_t> path{root};
        while (!path.empty()) {
            const std::size_t at = path.back();
            const DiagramNode& node = nodes_[at];
            if (number.contains(at)) {
                path.pop_back();
            } else if (!number.contains(node.low)) {
                path.push_back(node.low);
            } else if (!number.contains(node.high)) {
                path.push_back(node.high);
            } else {
                number.emplace(at, out.size());
                out.push_back({.variable = node.variable, .low = number.at(node.low), .high = number.at(node.high)});
                path.pop_back();
            }
        }
        return {std::move(out), number.at(root)};
    }

private:
    std::vector<DiagramNode> nodes_;
    Memo known_;
};

auto power_of_two(std::size_t n) -> BigInt { return BigInt::from_i64(2).pow(n); }

}  // namespace

// ---- Binary decision diagrams --------------------------------------------------------------------

// Inside the builder the nodes carry levels; a Bdd carries variables.
class BddBuilder {
public:
    explicit BddBuilder(std::vector<std::size_t> order) : order_(std::move(order)), store_(order_.size()) {}

    [[nodiscard]] static auto levels_of(std::span<const std::size_t> order) -> std::vector<std::size_t> {
        std::vector<std::size_t> level(order.size() + 1, order.size());
        for (std::size_t l = 0; l < order.size(); ++l) {
            level.at(order[l]) = l;
        }
        return level;
    }
    [[nodiscard]] auto store() const -> const NodeStore& { return store_; }
    auto make(std::size_t level, std::size_t low, std::size_t high) -> std::size_t {
        return low == high ? low : store_.unique(level, low, high);
    }
    // The place of each node of the diagram in the store, after `change` has seen it.
    auto rebuild(const Bdd& f, auto change) -> std::vector<std::size_t> {
        const auto level = levels_of(f.order_);
        std::vector<std::size_t> place{0, 1};
        for (const DiagramNode& node : f.nodes_ | std::views::drop(2)) {
            place.push_back(change(level.at(node.variable), place.at(node.low), place.at(node.high)));
        }
        return place;
    }
    auto copy(const Bdd& f) -> std::size_t {
        return rebuild(f, [&](std::size_t l, std::size_t low, std::size_t high) { return make(l, low, high); }).at(f.root_);
    }
    // f ? g : h
    auto choose(std::size_t f, std::size_t g, std::size_t h) -> Result<std::size_t> {
        if (f < 2 || g == h) {
            return f == 0 ? h : g;
        }
        if (g == 1 && h == 0) {
            return f;
        }
        if (const auto known = memo_.find({f, g, h}); known != memo_.end()) {
            return known->second;
        }
        const std::size_t level = std::min({store_[f].variable, store_[g].variable, store_[h].variable});
        const auto side = [&](std::size_t at, bool high) {
            const DiagramNode& node = store_[at];
            return node.variable != level ? at : high ? node.high : node.low;
        };
        return choose(side(f, false), side(g, false), side(h, false)).and_then([&](std::size_t low) {
            return choose(side(f, true), side(g, true), side(h, true)).and_then([&](std::size_t high) -> Result<std::size_t> {
                const std::size_t at = make(level, low, high);
                if (std::max(store_.size(), memo_.size()) > Bdd::kMostNodes) {
                    return make_error<std::size_t>(MathError::overflow);
                }
                memo_.emplace(Triple{f, g, h}, at);
                return at;
            });
        });
    }
    // The levels l and l + 1 change places.
    auto exchange(const Bdd& f, std::size_t l) -> std::size_t {
        std::swap(order_.at(l), order_.at(l + 1));
        return rebuild(f, [&](std::size_t level, std::size_t low, std::size_t high) {
                   if (level == l + 1) {
                       return make(l, low, high);
                   }
                   if (level != l) {
                       return make(level, low, high);
                   }
                   // The lower variable was moved up already, so it is at level l in the children.
                   const auto side = [&](std::size_t at, bool up) {
                       const DiagramNode& node = store_[at];
                       return node.variable != l ? at : up ? node.high : node.low;
                   };
                   const std::size_t zero = make(l + 1, side(low, false), side(high, false));
                   const std::size_t one = make(l + 1, side(low, true), side(high, true));
                   return make(l, zero, one);
               }).at(f.root_);
    }
    [[nodiscard]] auto finish(std::size_t root) const -> Bdd {
        auto [nodes, at] = store_.extract(root);
        for (DiagramNode& node : nodes | std::views::drop(2)) {
            node.variable = order_.at(node.variable);
        }
        return Bdd{order_, std::move(nodes), at};
    }

private:
    std::vector<std::size_t> order_;
    NodeStore store_;
    Memo memo_;
};

namespace {

auto natural_order(std::size_t n) -> std::vector<std::size_t> {
    return std::views::iota(std::size_t{0}, n) | std::ranges::to<std::vector<std::size_t>>();
}
auto exchanged(const Bdd& f, std::size_t level) -> Bdd {
    BddBuilder builder(f.order() | std::ranges::to<std::vector<std::size_t>>());
    const std::size_t root = builder.exchange(f, level);
    return builder.finish(root);
}

}  // namespace

Bdd::Bdd(std::vector<std::size_t> order, std::vector<DiagramNode> nodes, std::size_t root)
    : order_(std::move(order)), nodes_(std::move(nodes)), root_(root) {}

auto Bdd::constant(std::size_t variables, bool value) -> Result<Bdd> {
    if (variables > kMostVariables) {
        return make_error<Bdd>(MathError::overflow);
    }
    return BddBuilder(natural_order(variables)).finish(value ? 1 : 0);
}
auto Bdd::variable(std::size_t variables, std::size_t i) -> Result<Bdd> {
    if (i >= variables) {
        return make_error<Bdd>(MathError::domain_error);
    }
    if (variables > kMostVariables) {
        return make_error<Bdd>(MathError::overflow);
    }
    BddBuilder builder(natural_order(variables));
    const std::size_t root = builder.make(i, 0, 1);
    return builder.finish(root);
}

auto Bdd::from_table(const TruthTable& f) -> Bdd {
    BddBuilder builder(natural_order(f.variables()));
    // For the variables from l on: the function of them for each value of those before.
    std::vector<std::size_t> row(f.points());
    for (std::size_t x = 0; x < row.size(); ++x) {
        row[x] = f.at(x) ? 1 : 0;
    }
    for (std::size_t l = f.variables(); l-- > 0;) {
        const std::size_t half = row.size() / 2;
        for (std::size_t x = 0; x < half; ++x) {
            row[x] = builder.make(l, row[x], row.at(x + half));
        }
        row.resize(half);
    }
    return builder.finish(row.front());
}

auto Bdd::if_then_else(const Bdd& f, const Bdd& g, const Bdd& h) -> Result<Bdd> {
    if (f.order_ != g.order_ || f.order_ != h.order_) {
        return make_error<Bdd>(MathError::domain_error);
    }
    BddBuilder builder(f.order_);
    const std::size_t a = builder.copy(f);
    const std::size_t b = builder.copy(g);
    const std::size_t c = builder.copy(h);
    return builder.choose(a, b, c).transform([&](std::size_t root) { return builder.finish(root); });
}

auto Bdd::apply(Operation op, const Bdd& f, const Bdd& g) -> Result<Bdd> {
    if (f.order_ != g.order_) {
        return make_error<Bdd>(MathError::domain_error);
    }
    BddBuilder builder(f.order_);
    const std::size_t a = builder.copy(f);
    const std::size_t b = builder.copy(g);
    const std::size_t not_b = builder.copy(g.negated());
    // Where f has a fixed value, the operation is one of the four functions of g.
    const auto of_g = [&](bool value) -> std::size_t {
        const bool zero = boolean::apply(op, value, false);
        const bool one = boolean::apply(op, value, true);
        return zero == one ? (zero ? 1 : 0) : one ? b : not_b;
    };
    return builder.choose(a, of_g(true), of_g(false)).transform([&](std::size_t root) { return builder.finish(root); });
}

auto Bdd::negated() const -> Bdd {
    Bdd out = *this;
    // The constants change places, and every other node stays. The numbering does as well: it
    // depends on the links between branch nodes only.
    for (DiagramNode& node : out.nodes_ | std::views::drop(2)) {
        node.low ^= node.low < 2 ? 1 : 0;
        node.high ^= node.high < 2 ? 1 : 0;
    }
    out.root_ ^= out.root_ < 2 ? 1 : 0;
    return out;
}

auto Bdd::restricted(std::size_t variable, bool value) const -> Result<Bdd> {
    if (variable >= variables()) {
        return make_error<Bdd>(MathError::domain_error);
    }
    BddBuilder builder(order_);
    const std::size_t fixed = BddBuilder::levels_of(order_).at(variable);
    const auto place = builder.rebuild(*this, [&](std::size_t level, std::size_t low, std::size_t high) {
        return level != fixed ? builder.make(level, low, high) : value ? high : low;
    });
    return builder.finish(place.at(root_));
}

auto Bdd::quantified(std::span<const std::size_t> variables, Operation op) const -> Result<Bdd> {
    return std::ranges::fold_left(variables, Result<Bdd>{*this}, [&](const Result<Bdd>& so_far, std::size_t v) {
        return so_far.and_then([&](const Bdd& f) {
            return f.restricted(v, false).and_then([&](const Bdd& zero) {
                return f.restricted(v, true).and_then([&](const Bdd& one) { return apply(op, zero, one); });
            });
        });
    });
}
auto Bdd::exists(std::span<const std::size_t> variables) const -> Result<Bdd> {
    return quantified(variables, Operation::either);
}
auto Bdd::for_all(std::span<const std::size_t> variables) const -> Result<Bdd> {
    return quantified(variables, Operation::both);
}
auto Bdd::composed(std::size_t variable, const Bdd& g) const -> Result<Bdd> {
    return restricted(variable, false).and_then([&](const Bdd& zero) {
        return restricted(variable, true).and_then([&](const Bdd& one) { return if_then_else(g, one, zero); });
    });
}

auto Bdd::evaluate(const std::vector<bool>& point) const -> Result<bool> {
    if (point.size() != variables()) {
        return make_error<bool>(MathError::domain_error);
    }
    std::size_t at = root_;
    while (at >= 2) {
        at = point.at(nodes_[at].variable) ? nodes_[at].high : nodes_[at].low;
    }
    return at == 1;
}

auto Bdd::count_solutions() const -> BigInt {
    // The solutions in the variables from the level of the node on.
    const auto level = BddBuilder::levels_of(order_);
    std::vector<BigInt> count{BigInt{}, BigInt::from_i64(1)};
    const auto below = [&](std::size_t from, std::size_t at) {
        return count.at(at).multiply(power_of_two(level.at(nodes_.at(at).variable) - from));
    };
    for (const DiagramNode& node : nodes_ | std::views::drop(2)) {
        const std::size_t next = level.at(node.variable) + 1;
        count.push_back(below(next, node.low).add(below(next, node.high)));
    }
    return below(0, root_);
}

auto Bdd::probability(std::span<const double> p) const -> Result<double> {
    if (p.size() != variables()) {
        return make_error<double>(MathError::domain_error);
    }
    std::vector<double> value{0, 1};
    for (const DiagramNode& node : nodes_ | std::views::drop(2)) {
        value.push_back((1 - p[node.variable]) * value.at(node.low) + p[node.variable] * value.at(node.high));
    }
    return value.at(root_);
}

auto Bdd::best_solution(std::span<const std::int64_t> weights) const
    -> Result<std::optional<std::vector<bool>>> {
    using Answer = std::optional<std::vector<bool>>;
    if (weights.size() != variables()) {
        return make_error<Answer>(MathError::domain_error);
    }
    // No partial sum exceeds the sum of the absolute values.
    std::uint64_t total = 0;
    for (const std::int64_t w : weights) {
        const std::uint64_t size = w < 0 ? ~static_cast<std::uint64_t>(w) + 1 : static_cast<std::uint64_t>(w);
        total += size;
        if (total < size || total > static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())) {
            return make_error<Answer>(MathError::overflow);
        }
    }
    if (root_ == 0) {
        return Answer{};
    }
    // spare[l]: the best sum of the variables from level l on when nothing restricts them.
    const auto level = BddBuilder::levels_of(order_);
    std::vector<std::int64_t> spare(variables() + 1);
    for (std::size_t l = variables(); l-- > 0;) {
        spare[l] = spare.at(l + 1) + std::max<std::int64_t>(weights[order_[l]], 0);
    }
    std::vector<std::optional<std::int64_t>> best{std::nullopt, 0};
    const auto below = [&](std::size_t from, std::size_t at) {
        return best.at(at).transform([&](std::int64_t b) { return b + spare.at(from) - spare.at(level.at(nodes_.at(at).variable)); });
    };
    const auto high_side = [&](const DiagramNode& node) {
        return below(level.at(node.variable) + 1, node.high).transform([&](std::int64_t b) { return b + weights[node.variable]; });
    };
    for (const DiagramNode& node : nodes_ | std::views::drop(2)) {
        best.push_back(std::max(below(level.at(node.variable) + 1, node.low), high_side(node)));
    }
    std::vector<bool> point;
    std::ranges::transform(weights, std::back_inserter(point), [](std::int64_t w) { return w > 0; });
    for (std::size_t at = root_; at >= 2;) {
        const DiagramNode& node = nodes_[at];
        const bool high = high_side(node) == best[at];
        point.at(node.variable) = high;
        at = high ? node.high : node.low;
    }
    return Answer{std::move(point)};
}

auto Bdd::to_table() const -> Result<TruthTable> {
    return TruthTable::make(variables()).transform([&](TruthTable t) {
        for (std::size_t x = 0; x < t.points(); ++x) {
            std::size_t at = root_;
            while (at >= 2) {
                at = (x >> nodes_[at].variable & 1) != 0 ? nodes_[at].high : nodes_[at].low;
            }
            t.set(x, at == 1);
        }
        return t;
    });
}

auto Bdd::reordered(std::span<const std::size_t> order) const -> Result<Bdd> {
    if (!std::ranges::is_permutation(order, order_)) {
        return make_error<Bdd>(MathError::domain_error);
    }
    Bdd f = *this;
    for (std::size_t to = 0; to < order.size(); ++to) {
        auto at = static_cast<std::size_t>(std::ranges::find(f.order_, order[to]) - f.order_.begin());
        for (; at > to; --at) {
            f = exchanged(f, at - 1);
            if (f.nodes_.size() > kMostNodes) {
                return make_error<Bdd>(MathError::overflow);
            }
        }
    }
    return f;
}

auto Bdd::sifted() const -> Bdd {
    Bdd best = *this;
    std::vector<std::size_t> frequency(variables());
    for (const DiagramNode& node : nodes_ | std::views::drop(2)) {
        ++frequency.at(node.variable);
    }
    std::vector<std::size_t> agenda = natural_order(variables());
    std::ranges::stable_sort(agenda, std::greater{}, [&](std::size_t v) { return frequency.at(v); });
    for (const std::size_t v : agenda) {
        // Down to the bottom and up to the top from where it is.
        const Bdd start = best;
        const auto home = static_cast<std::size_t>(std::ranges::find(start.order_, v) - start.order_.begin());
        const auto offer = [&](const Bdd& f) {
            if (f.size() < best.size()) {
                best = f;
            }
        };
        Bdd f = start;
        for (std::size_t at = home; at + 1 < variables() && f.size() < 2 * start.size() + 16; ++at) {
            f = exchanged(f, at);
            offer(f);
        }
        f = start;
        for (std::size_t at = home; at > 0 && f.size() < 2 * start.size() + 16; --at) {
            f = exchanged(f, at - 1);
            offer(f);
        }
    }
    return best;
}

// ---- Families of sets --------------------------------------------------------------------------

class FamilyBuilder {
public:
    explicit FamilyBuilder(std::size_t elements) : elements_(elements), store_(elements) {}

    auto make(std::size_t v, std::size_t low, std::size_t high) -> std::size_t {
        return high == 0 ? low : store_.unique(v, low, high);
    }
    auto copy(const Family& f) -> std::size_t {
        std::vector<std::size_t> place{0, 1};
        for (const DiagramNode& node : f.nodes_ | std::views::drop(2)) {
            place.push_back(make(node.variable, place.at(node.low), place.at(node.high)));
        }
        return place.at(f.root_);
    }
    [[nodiscard]] auto finish(std::size_t root) const -> Result<Family> {
        if (full()) {
            return make_error<Family>(MathError::overflow);
        }
        auto [nodes, at] = store_.extract(root);
        return Family{elements_, std::move(nodes), at};
    }

    // Every operation splits the families by the least element v of both: the sets without v, and
    // those with it, v taken away.
    auto unite(std::size_t f, std::size_t g) -> std::size_t {
        if (f == g || g == 0) {
            return f;
        }
        if (f == 0) {
            return g;
        }
        return split(0, std::min(f, g), std::max(f, g), [&](const Split& s) {
            const std::size_t low = unite(s.f0, s.g0);
            return make(s.v, low, unite(s.f1, s.g1));
        });
    }
    auto intersect(std::size_t f, std::size_t g) -> std::size_t {
        if (f == g || f == 0 || g == 0) {
            return f == g ? f : 0;
        }
        return split(1, std::min(f, g), std::max(f, g), [&](const Split& s) {
            const std::size_t low = intersect(s.f0, s.g0);
            return make(s.v, low, intersect(s.f1, s.g1));
        });
    }
    auto subtract(std::size_t f, std::size_t g) -> std::size_t {
        if (f == g || f == 0 || g == 0) {
            return f == g ? 0 : f;
        }
        return split(2, f, g, [&](const Split& s) {
            const std::size_t low = subtract(s.f0, s.g0);
            return make(s.v, low, subtract(s.f1, s.g1));
        });
    }
    auto join_all(std::size_t f, std::size_t g) -> std::size_t {
        if (f < 2 || g < 2) {
            return f == 0 || g == 0 ? 0 : f == 1 ? g : f;
        }
        return split(3, std::min(f, g), std::max(f, g), [&](const Split& s) {
            const std::size_t low = join_all(s.f0, s.g0);
            const std::size_t with_f = join_all(s.f1, unite(s.g0, s.g1));
            return make(s.v, low, unite(with_f, join_all(s.f0, s.g1)));
        });
    }
    auto meet_all(std::size_t f, std::size_t g) -> std::size_t {
        if (f < 2 || g < 2) {
            return f == 0 || g == 0 ? 0 : 1;
        }
        return split(4, std::min(f, g), std::max(f, g), [&](const Split& s) {
            const std::size_t with_f = meet_all(s.f0, unite(s.g0, s.g1));
            const std::size_t low = unite(with_f, meet_all(s.f1, s.g0));
            return make(s.v, low, meet_all(s.f1, s.g1));
        });
    }
    // g must not be 0.
    auto divide_by(std::size_t f, std::size_t g) -> std::size_t {
        if (g == 1 || f == 0) {
            return f;
        }
        return split(5, f, g, [&](const Split& s) {
            if (s.g1 == 0) {  // v is not in the divisor
                const std::size_t low = divide_by(s.f0, s.g0);
                return make(s.v, low, divide_by(s.f1, s.g0));
            }
            const std::size_t high = divide_by(s.f1, s.g1);
            return s.g0 == 0 ? high : intersect(high, divide_by(s.f0, s.g0));
        });
    }
    auto not_above(std::size_t f, std::size_t g) -> std::size_t {
        if (g == 0 || f == 0) {
            return f;
        }
        if (g == 1 || f == g) {
            return 0;
        }
        return split(6, f, g, [&](const Split& s) {
            const std::size_t low = not_above(s.f0, s.g0);
            return make(s.v, low, not_above(s.f1, unite(s.g0, s.g1)));
        });
    }
    auto not_below(std::size_t f, std::size_t g) -> std::size_t {
        if (g == 0 || f == 0) {
            return f;
        }
        if (f == 1 || f == g) {
            return 0;
        }
        return split(7, f, g, [&](const Split& s) {
            const std::size_t low = not_below(s.f0, unite(s.g0, s.g1));
            return make(s.v, low, not_below(s.f1, s.g1));
        });
    }
    auto least(std::size_t f) -> std::size_t {
        return f < 2 ? f : split(8, f, 0, [&](const Split& s) {
            const std::size_t low = least(s.f0);
            return make(s.v, low, not_above(least(s.f1), low));
        });
    }
    auto greatest(std::size_t f) -> std::size_t {
        return f < 2 ? f : split(9, f, 0, [&](const Split& s) {
            const std::size_t high = greatest(s.f1);
            return make(s.v, not_below(greatest(s.f0), high), high);
        });
    }
    auto hit(std::size_t f) -> std::size_t {
        if (f < 2) {
            return 1 - f;
        }
        return split(10, f, 0, [&](const Split& s) {
            const std::size_t low = hit(unite(s.f0, s.f1));
            return make(s.v, low, not_above(hit(s.f0), low));
        });
    }

private:
    struct Split {
        std::size_t v, f0, f1, g0, g1;
    };
    auto split(std::size_t operation, std::size_t f, std::size_t g, auto rule) -> std::size_t {
        const Triple key{operation, f, g};
        if (const auto known = memo_.find(key); known != memo_.end()) {
            return known->second;
        }
        if (full()) {  // the result is not used
            return 0;
        }
        const DiagramNode a = store_[f];
        const DiagramNode b = store_[g];
        const std::size_t v = std::min(a.variable, b.variable);
        const std::size_t out = rule(Split{.v = v,
                                           .f0 = a.variable == v ? a.low : f, .f1 = a.variable == v ? a.high : 0,
                                           .g0 = b.variable == v ? b.low : g, .g1 = b.variable == v ? b.high : 0});
        memo_.emplace(key, out);
        return out;
    }

    [[nodiscard]] auto full() const -> bool { return std::max(store_.size(), memo_.size()) > Family::kMostNodes; }

    std::size_t elements_;
    NodeStore store_;
    Memo memo_;
};

namespace {

// An operation of two families, by a member function of the builder.
auto of_two(const Family& f, const Family& g, auto operation) -> Result<Family> {
    if (f.elements() != g.elements()) {
        return make_error<Family>(MathError::domain_error);
    }
    FamilyBuilder builder(f.elements());
    const std::size_t a = builder.copy(f);
    const std::size_t b = builder.copy(g);
    const std::size_t root = operation(builder, a, b);
    return builder.finish(root);
}
auto of_one(const Family& f, auto operation) -> Result<Family> {
    FamilyBuilder builder(f.elements());
    const std::size_t root = operation(builder, builder.copy(f));
    return builder.finish(root);
}

}  // namespace

auto Family::none(std::size_t elements) -> Result<Family> {
    return elements > kMostElements ? make_error<Family>(MathError::overflow) : FamilyBuilder(elements).finish(0);
}
auto Family::all_subsets(std::size_t elements) -> Result<Family> {
    if (elements > kMostElements) {
        return make_error<Family>(MathError::overflow);
    }
    FamilyBuilder builder(elements);
    std::size_t root = 1;
    for (std::size_t v = elements; v-- > 0;) {
        root = builder.make(v, root, root);
    }
    return builder.finish(root);
}
auto Family::from_sets(std::size_t elements, std::span<const ElementSet> sets) -> Result<Family> {
    if (elements > kMostElements) {
        return make_error<Family>(MathError::overflow);
    }
    FamilyBuilder builder(elements);
    std::vector<std::size_t> roots;
    for (ElementSet set : sets) {
        std::ranges::sort(set, std::greater{});
        if (!set.empty() && set.front() >= elements) {
            return make_error<Family>(MathError::domain_error);
        }
        set.erase(std::ranges::unique(set).begin(), set.end());
        roots.push_back(std::ranges::fold_left(set, std::size_t{1}, [&](std::size_t below, std::size_t v) { return builder.make(v, 0, below); }));
    }
    const std::size_t root = std::ranges::fold_left(roots, std::size_t{0}, [&](std::size_t f, std::size_t g) { return builder.unite(f, g); });
    return builder.finish(root);
}

auto Family::count() const -> BigInt {
    std::vector<BigInt> count{BigInt{}, BigInt::from_i64(1)};
    for (const DiagramNode& node : nodes_ | std::views::drop(2)) {
        count.push_back(count.at(node.low).add(count.at(node.high)));
    }
    return count.at(root_);
}

auto Family::contains(const ElementSet& set) const -> bool {
    std::set<std::size_t> rest(set.begin(), set.end());
    std::size_t at = root_;
    while (at >= 2) {
        const DiagramNode& node = nodes_[at];
        at = rest.erase(node.variable) == 1 ? node.high : node.low;
    }
    return at == 1 && rest.empty();
}

auto Family::sets(std::size_t most) const -> Result<std::vector<ElementSet>> {
    if (count() > BigInt::from_u64(most)) {
        return make_error<std::vector<ElementSet>>(MathError::overflow);
    }
    std::vector<ElementSet> out;
    ElementSet chosen;
    const auto walk = [&](const auto& self, std::size_t at) -> void {
        if (at == 1) {
            out.push_back(chosen);
        }
        if (at >= 2) {
            const DiagramNode& node = nodes_.at(at);
            self(self, node.low);
            chosen.push_back(node.variable);
            self(self, node.high);
            chosen.pop_back();
        }
    };
    walk(walk, root_);
    std::ranges::sort(out);
    return out;
}

auto Family::united(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.unite(f, g); });
}
auto Family::common(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.intersect(f, g); });
}
auto Family::without(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.subtract(f, g); });
}
auto Family::joined(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.join_all(f, g); });
}
auto Family::met(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.meet_all(f, g); });
}
auto Family::divided(const Family& other) const -> Result<Family> {
    return other.root_ == 0 ? make_error<Family>(MathError::domain_error)
                            : of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.divide_by(f, g); });
}
auto Family::not_containing(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.not_above(f, g); });
}
auto Family::not_within(const Family& other) const -> Result<Family> {
    return of_two(*this, other, [](FamilyBuilder& b, std::size_t f, std::size_t g) { return b.not_below(f, g); });
}
auto Family::minimal() const -> Result<Family> {
    return of_one(*this, [](FamilyBuilder& b, std::size_t f) { return b.least(f); });
}
auto Family::maximal() const -> Result<Family> {
    return of_one(*this, [](FamilyBuilder& b, std::size_t f) { return b.greatest(f); });
}
auto Family::hitting_sets() const -> Result<Family> {
    return of_one(*this, [](FamilyBuilder& b, std::size_t f) { return b.hit(f); });
}

}  // namespace nimblecas::boolean
