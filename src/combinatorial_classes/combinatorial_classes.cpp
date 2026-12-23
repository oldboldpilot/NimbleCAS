// How many objects of each size there are, from the way they are built.
// @author Olumuyiwa Oluwasanmi

module nimblecas.combinatorial_classes;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::classes {

namespace {

using Kind = Construction::Kind;
using Counts = std::vector<BigInt>;

constexpr std::size_t kLargest = 256;
constexpr std::size_t kMostParts = 128;

auto zero() -> BigInt { return BigInt::from_u64(0); }
auto one() -> BigInt { return BigInt::from_u64(1); }
auto big(std::size_t x) -> BigInt { return BigInt::from_u64(x); }
// An exact quotient.
auto quotient(const BigInt& a, std::size_t b) -> BigInt { return a.divide(big(b)).value_or(zero()); }

// A part of a construction with its numbers so far.
struct Node {
    Construction::Part part;
    std::size_t first = 0;  // the arguments, or the node with the class of the name
    std::size_t second = 0;
    Counts counts;
    Counts rows;   // for a cycle: the numbers of sequences
    Counts marks;  // n times the coefficients of a logarithm, for a cycle or a set without labels
};

class Table {
public:
    Table(std::vector<Node> nodes, Labels labels) : nodes_(std::move(nodes)), labelled_(labels == Labels::with) {}

    // The numbers of the size n, when those of all smaller sizes are there. False if some have no end.
    auto grow(std::size_t n) -> bool {
        next_row(n);
        for (Node& node : nodes_) {
            node.counts.push_back(zero());
            node.rows.push_back(zero());
            node.marks.push_back(zero());
        }
        // Each round has at least one more part for good, unless one needs itself in the same size.
        for (std::size_t round = 0; round <= nodes_.size(); ++round) {
            bool changed = false;
            for (Node& node : nodes_) {
                auto value = coefficient(node, n);
                if (!value) {
                    return false;
                }
                changed = changed || *value != node.counts.back();
                node.counts.back() = *std::move(value);
            }
            if (!changed) {
                return true;
            }
        }
        return false;
    }
    [[nodiscard]] auto counts(std::size_t node) const -> const Counts& { return nodes_.at(node).counts; }

private:
    std::vector<Node> nodes_;
    bool labelled_;
    Counts choose_;            // the binomial coefficients of n
    Counts choose_from_rest_;  // and of n - 1

    auto next_row(std::size_t n) -> void {
        choose_from_rest_ = std::exchange(choose_, Counts(n + 1, one()));
        for (std::size_t k = 1; k < n; ++k) {
            choose_[k] = choose_from_rest_.at(k - 1) + choose_from_rest_[k];
        }
    }
    // The sum of a_k b_(n-k) for k from `from` to n; with labels, times the ways to share them out: all of
    // n, or all but the least one, which is in the first.
    [[nodiscard]] auto convolve(const Counts& a, const Counts& b, std::size_t n, std::size_t from, bool least_first = false) const -> BigInt {
        BigInt sum = zero();
        for (std::size_t k = from; k <= n; ++k) {
            const BigInt term = a[k] * b.at(n - k);
            sum = sum + (!labelled_ ? term : least_first ? term * choose_from_rest_.at(k - 1) : term * choose_[k]);
        }
        return sum;
    }
    auto coefficient(Node& node, std::size_t n) const -> std::optional<BigInt> {
        const Counts& a = nodes_[node.first].counts;
        const Counts& b = nodes_[node.second].counts;
        switch (node.part.kind) {
            case Kind::empty: return n == 0 ? one() : zero();
            case Kind::atom: return n == 1 ? one() : zero();
            case Kind::name: return a[n];
            case Kind::sum: return a[n] + b[n];
            case Kind::product: return convolve(a, b, n, 0);
            case Kind::sizes: return n >= node.part.least && n <= node.part.most ? a[n] : zero();
            default: break;
        }
        if (!a.front().is_zero()) {
            return std::nullopt;
        }
        if (n == 0) {
            node.rows.front() = one();
            return node.part.kind == Kind::cycle ? zero() : one();
        }
        if (node.part.kind == Kind::sequence) {
            return convolve(a, node.counts, n, 1);
        }
        return node.part.kind == Kind::cycle ? cycles(node, a, n) : sets(node, a, n);
    }
    auto cycles(Node& node, const Counts& a, std::size_t n) const -> BigInt {
        // The derivative of the logarithm of 1 / (1 - a) is a' / (1 - a).
        node.rows.back() = convolve(a, node.rows, n, 1);
        if (labelled_) {
            return convolve(a, node.rows, n, 1, true);
        }
        node.marks.back() = zero();
        for (std::size_t k = 1; k <= n; ++k) {
            node.marks.back() = node.marks.back() + big(k) * a[k] * node.rows.at(n - k);
        }
        // Those that are the same after a turn by a part of the circle, for each turn (Burnside).
        BigInt sum = zero();
        for (std::size_t period = 1; period <= n; ++period) {
            if (n % period == 0) {
                const std::size_t turns = n / period;
                const auto coprime = std::ranges::count_if(std::views::iota(std::size_t{1}, turns + 1), [&](std::size_t k) { return std::gcd(k, turns) == 1; });
                sum = sum + big(static_cast<std::size_t>(coprime)) * node.marks[period];
            }
        }
        return quotient(sum, n);
    }
    auto sets(Node& node, const Counts& a, std::size_t n) const -> BigInt {
        if (labelled_) {
            // The component with the least label, and a set of others.
            return convolve(a, node.counts, n, 1, true);
        }
        // The same from the derivative of the logarithm, with the copies of each object.
        node.marks.back() = zero();
        for (std::size_t d = 1; d <= n; ++d) {
            if (n % d == 0) {
                const BigInt term = big(d) * a[d];
                const bool add = node.part.kind == Kind::multiset || n / d % 2 == 1;
                node.marks.back() = add ? node.marks.back() + term : node.marks.back() - term;
            }
        }
        return quotient(convolve(node.marks, node.counts, n, 1), n);
    }
};

auto is_binary(Kind k) -> bool { return k == Kind::sum || k == Kind::product; }
auto is_leaf(Kind k) -> bool { return k == Kind::empty || k == Kind::atom || k == Kind::name; }

// ---- For large sizes ---------------------------------------------------------------------------

auto are_weights(std::span<const double> w) -> bool {
    std::size_t divisor = 0;
    for (std::size_t k = 0; k < w.size(); ++k) {
        divisor = w[k] > 0.0 ? std::gcd(divisor, k) : divisor;
    }
    return divisor == 1 && std::ranges::all_of(w, [](double x) { return std::isfinite(x) && x >= 0.0; });
}
// The sum of factor(k) w_k x^k.
template <typename Factor>
auto series(std::span<const double> w, double x, Factor factor) -> double {
    double sum = 0.0;
    for (std::size_t k = w.size(); k-- > 0;) {
        sum = sum * x + factor(static_cast<double>(k)) * w[k];
    }
    return sum;
}
// Where a growing function passes 0, from 0 to `high`.
template <typename Function>
auto crossing(double high, Function f) -> double {
    double low = 0.0;
    // Down to neighbours: the middle is then one of the ends.
    for (double middle = high / 2; middle > low && middle < high; middle = low + (high - low) / 2) {
        (f(middle) < 0.0 ? low : high) = middle;
    }
    return high;
}
auto finite(Growth g) -> Result<Growth> {
    const bool good = std::isfinite(g.constant) && std::isfinite(g.base) && g.constant > 0.0 && g.base > 0.0;
    return good ? Result<Growth>{g} : make_error<Growth>(MathError::overflow);
}

}  // namespace

// ---- Constructions -----------------------------------------------------------------------------

auto Construction::then(Part part) const -> Construction {
    Construction out = *this;
    out.parts_.push_back(std::move(part));
    return out;
}
auto Construction::empty() -> Construction { return Construction{}.then({.kind = Kind::empty}); }
auto Construction::atom() -> Construction { return Construction{}.then({.kind = Kind::atom}); }
auto Construction::name(std::string name) -> Construction { return Construction{}.then({.kind = Kind::name, .name = std::move(name)}); }
auto Construction::operator+(const Construction& other) const -> Construction {
    Construction both = *this;
    both.parts_.append_range(other.parts_);
    return both.then({.kind = Kind::sum});
}
auto Construction::operator*(const Construction& other) const -> Construction {
    Construction both = *this;
    both.parts_.append_range(other.parts_);
    return both.then({.kind = Kind::product});
}
auto Construction::sequence() const -> Construction { return then({.kind = Kind::sequence}); }
auto Construction::multiset() const -> Construction { return then({.kind = Kind::multiset}); }
auto Construction::powerset() const -> Construction { return then({.kind = Kind::powerset}); }
auto Construction::cycle() const -> Construction { return then({.kind = Kind::cycle}); }
auto Construction::sizes(std::size_t least, std::size_t most) const -> Construction { return then({.kind = Kind::sizes, .least = least, .most = most}); }

auto count_objects(std::span<const Equation> equations, std::size_t largest, Labels labels) -> Result<std::vector<BigInt>> {
    if (equations.empty()) {
        return make_error<Counts>(MathError::domain_error);
    }
    const auto sizes = equations | std::views::transform([](const Equation& e) { return e.construction.parts().size(); });
    if (largest > kLargest || equations.size() > kMostParts || std::ranges::fold_left(sizes, std::size_t{0}, std::plus{}) > kMostParts) {
        return make_error<Counts>(MathError::overflow);
    }
    // The last part of each construction is the class itself.
    std::map<std::string, std::size_t> place;
    std::size_t last = 0;
    for (const Equation& equation : equations) {
        last += equation.construction.parts().size();
        if (!place.emplace(equation.name, last - 1).second) {
            return make_error<Counts>(MathError::domain_error);
        }
    }
    std::vector<Node> nodes;
    for (const Equation& equation : equations) {
        std::vector<std::size_t> open;  // the parts that nothing has used yet
        for (const Construction::Part& part : equation.construction.parts()) {
            Node node{.part = part};
            if (is_binary(part.kind)) {
                node.second = open.back();
                open.pop_back();
            }
            if (!is_leaf(part.kind)) {
                node.first = open.back();
                open.pop_back();
            }
            if (part.kind == Kind::name) {
                const auto found = place.find(part.name);
                if (found == place.end()) {
                    return make_error<Counts>(MathError::domain_error);
                }
                node.first = found->second;
            }
            open.push_back(nodes.size());
            nodes.push_back(std::move(node));
        }
    }
    Table table{std::move(nodes), labels};
    for (std::size_t n = 0; n <= largest; ++n) {
        if (!table.grow(n)) {
            return make_error<Counts>(MathError::domain_error);
        }
    }
    return table.counts(equations.front().construction.parts().size() - 1);
}
auto count_objects(const Construction& construction, std::size_t largest, Labels labels) -> Result<std::vector<BigInt>> {
    if (std::ranges::contains(construction.parts(), Kind::name, &Construction::Part::kind)) {
        return make_error<Counts>(MathError::domain_error);
    }
    const std::array<Equation, 1> only{{{.name = {}, .construction = construction}}};
    return count_objects(only, largest, labels);
}

auto sequence_growth(std::span<const double> counts) -> Result<Growth> {
    if (counts.empty() || counts.front() != 0.0 || !are_weights(counts)) {
        return make_error<Growth>(MathError::domain_error);
    }
    // One term alone is 1 there already.
    double high = std::numeric_limits<double>::infinity();
    for (std::size_t k = 1; k < counts.size(); ++k) {
        high = counts[k] > 0.0 ? std::min(high, std::pow(counts[k], -1.0 / static_cast<double>(k))) : high;
    }
    const double r = crossing(high, [&](double x) { return series(counts, x, [](double) { return 1.0; }) - 1.0; });
    return finite({.constant = 1.0 / series(counts, r, std::identity{}), .base = 1.0 / r, .exponent = 0.0});
}
auto tree_growth(std::span<const double> weights) -> Result<Growth> {
    if (weights.empty() || !(weights.front() > 0.0) || !are_weights(weights) || std::ranges::none_of(weights | std::views::drop(2), [](double w) { return w > 0.0; })) {
        return make_error<Growth>(MathError::domain_error);
    }
    // The function t = z w(t) of the trees stops being smooth where w(t) = t w'(t); one term alone is
    // enough at `high`.
    double high = std::numeric_limits<double>::infinity();
    for (std::size_t k = 2; k < weights.size(); ++k) {
        const double times = static_cast<double>(k) - 1.0;
        high = weights[k] > 0.0 ? std::min(high, std::pow(weights.front() / times / weights[k], 1.0 / static_cast<double>(k))) : high;
    }
    const double t = crossing(high, [&](double x) { return series(weights, x, [](double k) { return k - 1.0; }); });
    const double w = series(weights, t, [](double) { return 1.0; });
    // t^2 times the second derivative.
    const double second = series(weights, t, [](double k) { return k * (k - 1.0); });
    return finite({.constant = t * std::sqrt(w / (2.0 * std::numbers::pi * second)), .base = w / t, .exponent = -1.5});
}

}  // namespace nimblecas::classes
