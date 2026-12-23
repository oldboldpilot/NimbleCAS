// Fuzz tests for nimblecas.combinatorial_classes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Against lists of all objects, which are written as texts and made unique, for random constructions.

import std;
import nimblecas.core;
import nimblecas.combinatorial_classes;
import nimblecas.bigint;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::classes;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Kind = Construction::Kind;
using Objects = std::set<std::string>;
using Equations = std::vector<Equation>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }

// A construction from numbers, by a stack. With `guard` each name stands behind an atom.
auto construction_of(const Numbers& raw, std::span<const std::string> names, bool guard) -> Construction {
    std::vector<Construction> stack;
    const auto take = [&] {
        const Construction top = stack.empty() ? Construction::atom() : stack.back();
        if (!stack.empty()) {
            stack.pop_back();
        }
        return top;
    };
    for (const i64 x : raw) {
        switch (x % 12) {
            case 0: stack.push_back(Construction::empty()); break;
            case 1:
            case 2: stack.push_back(Construction::atom()); break;
            case 3:
                if (!names.empty()) {
                    const auto name = Construction::name(*(names.begin() + (x / 12) % std::ssize(names)));
                    stack.push_back(guard ? Construction::atom() * name : name);
                }
                break;
            case 4:
            case 5: {
                const auto b = take();
                stack.push_back(take() + b);
                break;
            }
            case 6:
            case 7: {
                const auto b = take();
                stack.push_back(take() * b);
                break;
            }
            // Mostly with the empty object taken out first.
            case 8: stack.push_back((x / 12 % 6 == 0 ? take() : take().sizes(1)).sequence()); break;
            case 9: stack.push_back((x / 12 % 6 == 0 ? take() : take().sizes(1)).cycle()); break;
            case 10: stack.push_back(x / 12 % 2 == 0 ? take().sizes(1).multiset() : take().sizes(1).powerset()); break;
            default: stack.push_back(take().sizes(static_cast<std::size_t>(x / 12 % 3), static_cast<std::size_t>(x / 12 % 5))); break;
        }
    }
    return take();
}
struct Tree {
    Construction::Part part;
    std::vector<Tree> arguments;
};
auto tree_of(const Construction& c) -> Tree {
    std::vector<Tree> stack;
    for (const auto& part : c.parts()) {
        const std::size_t n = part.kind == Kind::sum || part.kind == Kind::product ? 2 : part.kind == Kind::empty || part.kind == Kind::atom || part.kind == Kind::name ? 0 : 1;
        Tree t{.part = part, .arguments = {}};
        t.arguments.assign(stack.end() - static_cast<std::ptrdiff_t>(n), stack.end());
        stack.resize(stack.size() - n);
        stack.push_back(std::move(t));
    }
    return stack.front();
}

// All objects with exactly these labels; without labels, of so many atoms, written as the lowest bits.
class Listing {
public:
    Listing(std::map<std::string, Tree> classes, bool labelled) : classes_(std::move(classes)), labelled_(labelled) {}
    auto objects(const Tree& t, unsigned content) -> Objects {
        Objects out;
        const auto add = [&](std::string s) {
            out.insert(std::move(s));
            too_many = too_many || out.size() > 3000;
        };
        if (too_many) {
            return out;
        }
        switch (t.part.kind) {
            case Kind::empty: return content == 0 ? Objects{"e"} : Objects{};
            case Kind::atom: return std::has_single_bit(content) && (labelled_ || content == 1) ? Objects{labelled_ ? std::format("{}", std::countr_zero(content)) : "z"} : Objects{};
            case Kind::name: return objects(classes_.at(t.part.name), content);
            case Kind::sum:
                std::ranges::for_each(objects(t.arguments[0], content), [&](const std::string& s) { add("l" + s); });
                std::ranges::for_each(objects(t.arguments[1], content), [&](const std::string& s) { add("r" + s); });
                return out;
            case Kind::product:
                for (const auto& [part, rest] : splits(content)) {
                    const Objects left = objects(t.arguments[0], part);
                    if (!left.empty()) {
                        const Objects right = objects(t.arguments[1], rest);
                        for (const auto& a : left) {
                            std::ranges::for_each(right, [&](const std::string& b) { add("(" + a + b + ")"); });
                        }
                    }
                }
                return out;
            case Kind::sizes: {
                const auto n = static_cast<std::size_t>(std::popcount(content));
                return n >= t.part.least && n <= t.part.most ? objects(t.arguments[0], content) : Objects{};
            }
            default: break;
        }
        for (std::vector<std::string> row : rows(t.arguments[0], content)) {
            if (t.part.kind == Kind::cycle) {
                std::vector<std::string> best = row;
                for (std::size_t i = 0; i < row.size(); ++i) {
                    std::ranges::rotate(row, row.begin() + 1);
                    best = std::min(best, row);
                }
                row = best;
            } else if (t.part.kind != Kind::sequence) {
                std::ranges::sort(row);
            }
            if ((t.part.kind == Kind::cycle && row.empty()) || (t.part.kind == Kind::powerset && std::ranges::adjacent_find(row) != row.end())) {
                continue;
            }
            std::string text = "[";
            std::ranges::for_each(row, [&](const std::string& s) { text += s + ","; });
            add(text + "]");
        }
        return out;
    }
    // Whether something is built of a class with an object without atoms.
    auto refuses(const Tree& t) -> bool {
        const bool many = t.part.kind == Kind::sequence || t.part.kind == Kind::cycle || t.part.kind == Kind::multiset || t.part.kind == Kind::powerset;
        return std::ranges::any_of(t.arguments, [&](const Tree& a) { return refuses(a) || (many && !objects(a, 0).empty()); });
    }
    bool too_many = false;

private:
    std::map<std::string, Tree> classes_;
    bool labelled_;

    auto splits(unsigned content) const -> std::vector<std::pair<unsigned, unsigned>> {
        std::vector<std::pair<unsigned, unsigned>> out;
        for (unsigned part = 0; part <= content; ++part) {
            if (labelled_ && (part & content) == part) {
                out.emplace_back(part, content ^ part);
            } else if (!labelled_ && (part & (part + 1)) == 0) {
                out.emplace_back(part, content >> std::popcount(part));
            }
        }
        return out;
    }
    auto rows(const Tree& t, unsigned content) -> std::vector<std::vector<std::string>> {
        if (content == 0) {
            return {{}};
        }
        std::vector<std::vector<std::string>> out;
        for (const auto& [part, rest] : splits(content)) {
            if (part == 0) {
                continue;
            }
            const Objects heads = objects(t, part);
            if (heads.empty() || too_many) {
                continue;
            }
            for (const auto& tail : rows(t, rest)) {
                for (const auto& head : heads) {
                    std::vector<std::string> row{head};
                    row.append_range(tail);
                    out.push_back(std::move(row));
                    if (out.size() > 20000) {
                        too_many = true;
                        return out;
                    }
                }
            }
        }
        return out;
    }
};

auto listed(const Equations& equations, bool labelled) -> fuzz::Verdict {
    const std::size_t most = labelled ? 4 : 6;
    std::map<std::string, Tree> classes;
    for (const Equation& e : equations) {
        classes.emplace(e.name, tree_of(e.construction));
    }
    const auto got = count_objects(equations, most, labelled ? Labels::with : Labels::without);
    Listing list{classes, labelled};
    if (std::ranges::any_of(classes | std::views::values, [&](const Tree& t) { return list.refuses(t); })) {
        return holds(!got, "accepted");
    }
    if (!got) {
        return "refused";
    }
    for (std::size_t n = 0; n <= most; ++n) {
        const unsigned content = (1U << n) - 1;
        std::vector<std::size_t> counts;
        for (const Equation& e : equations) {
            counts.push_back(list.objects(classes.at(e.name), content).size());
        }
        if (list.too_many) {
            return fuzz::pass();
        }
        if (got->at(n) != big(static_cast<i64>(counts.front()))) {
            return std::format("{} of the size {}, not {}", got->at(n).to_string(), n, counts.front());
        }
    }
    return fuzz::pass();
}
auto closed(const Numbers& raw, i64 labelled) -> fuzz::Verdict {
    const Construction c = construction_of(raw, {}, true);
    const auto direct = count_objects(c, 5, static_cast<Labels>(labelled));
    if (direct != count_objects(Equations{{.name = "x", .construction = c}}, 5, static_cast<Labels>(labelled)) || c != construction_of(raw, {}, true)) {
        return "one equation";
    }
    return listed({{.name = "", .construction = c}}, labelled != 0);
}
auto recursive(const Numbers& a, const Numbers& b, i64 labelled) -> fuzz::Verdict {
    const std::array<std::string, 2> names{"A", "B"};
    return listed({{.name = "A", .construction = construction_of(a, names, true)}, {.name = "B", .construction = construction_of(b, names, true)}}, labelled != 0);
}

// Choice and pairs alone, by applying all equations at once until nothing changes.
using Row = std::array<double, 4>;
auto one_round(const Tree& t, const std::map<std::string, Row>& known) -> Row {
    Row out{};
    switch (t.part.kind) {
        case Kind::empty: out[0] = 1; return out;
        case Kind::atom: out[1] = 1; return out;
        case Kind::name: return known.at(t.part.name);
        default: break;
    }
    const Row a = one_round(t.arguments[0], known);
    if (t.part.kind == Kind::sizes) {
        for (std::size_t n = 0; n < 4; ++n) {
            out[n] = n >= t.part.least && n <= t.part.most ? a[n] : 0.0;
        }
        return out;
    }
    const Row b = one_round(t.arguments[1], known);
    for (std::size_t n = 0; n < 4; ++n) {
        out[n] = t.part.kind == Kind::sum ? a[n] + b[n] : 0.0;
        for (std::size_t k = 0; k <= n && t.part.kind == Kind::product; ++k) {
            out[n] += a[k] * b.at(n - k);
        }
    }
    return out;
}
auto endless(const Numbers& a, const Numbers& b, const Numbers& c) -> fuzz::Verdict {
    const std::array<std::string, 3> names{"A", "B", "C"};
    Equations equations;
    std::map<std::string, Tree> trees;
    std::map<std::string, Row> known;
    for (const auto& [name, raw] : std::views::zip(names, std::array{a, b, c})) {
        // Without sequences, sets and cycles.
        Numbers simple;
        std::ranges::copy_if(raw, std::back_inserter(simple), [](i64 x) { return x % 12 < 8 || x % 12 == 11; });
        equations.push_back({.name = name, .construction = construction_of(simple, names, false)});
        trees.emplace(name, tree_of(equations.back().construction));
        known.emplace(name, Row{});
    }
    bool stable = false;
    for (int round = 0; round < 40 && !stable; ++round) {
        std::map<std::string, Row> next;
        for (const auto& [name, tree] : trees) {
            next.emplace(name, one_round(tree, known));
        }
        stable = next == known;
        known = std::move(next);
        if (std::ranges::any_of(known | std::views::values | std::views::join, [](double x) { return x > 1e15; })) {
            break;
        }
    }
    const auto got = count_objects(equations, 3);
    if (got.has_value() != stable) {
        return stable ? "refused" : "infinitely many";
    }
    return holds(!got || std::ranges::equal(*got, known.at("A"), {}, {}, [](double x) { return big(static_cast<i64>(x)); }), "the least solution");
}

auto usable(const Numbers& w) -> bool {
    std::size_t divisor = 0;
    for (std::size_t k = 0; k < w.size(); ++k) {
        divisor = w[k] > 0 ? std::gcd(divisor, k) : divisor;
    }
    return divisor == 1 && std::ranges::none_of(w, [](i64 x) { return x < 0; });
}
auto doubles(const Numbers& raw) -> std::vector<double> {
    std::vector<double> out;
    std::ranges::for_each(raw, [&](i64 x) { out.push_back(static_cast<double>(x)); });
    return out;
}
auto sequences(const Numbers& raw, i64 divisor) -> fuzz::Verdict {
    // Parts too: the radius is then above 1.
    std::vector<double> w = doubles(raw);
    std::ranges::for_each(w, [&](double& x) { x /= static_cast<double>(divisor); });
    const auto got = sequence_growth(w);
    if (got.has_value() != (usable(raw) && raw.front() == 0)) {
        return "which";
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::domain_error), "the error");
    }
    // The numbers by their recurrence, divided by base^n.
    std::vector<double> part = w;
    for (std::size_t k = 0; k < w.size(); ++k) {
        part[k] *= std::pow(got->base, -static_cast<double>(k));
    }
    std::vector<double> u{1.0};
    for (std::size_t n = 1; n < 30000; ++n) {
        double sum = 0.0;
        for (std::size_t k = 1; k < w.size() && k <= n; ++k) {
            sum += part[k] * u.at(n - k);
        }
        u.push_back(sum);
    }
    // Where all sizes but one have a common divisor, they swing for long: the mean of 60, which 1 to 6
    // divide, does not (9 z^2 + z^5).
    const double mean = std::ranges::fold_left(u | std::views::drop(u.size() - 60), 0.0, std::plus{}) / 60.0;
    return holds(std::abs(mean / got->constant - 1.0) < 3e-5 && got->exponent == 0.0, "sequence_growth");
}
auto trees(const Numbers& raw) -> fuzz::Verdict {
    const auto w = doubles(raw);
    const auto got = tree_growth(w);
    if (got.has_value() != (usable(raw) && raw.front() > 0 && std::ranges::any_of(raw | std::views::drop(2), [](i64 x) { return x > 0; }))) {
        return "which";
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::domain_error), "the error");
    }
    // Trees and forests of k trees with n nodes, divided by base^n.
    constexpr std::size_t kMost = 240;
    std::vector<std::vector<double>> forests(w.size(), std::vector<double>(kMost + 1));
    forests.front().front() = 1.0;
    for (std::size_t n = 1; n <= kMost; ++n) {
        double sum = 0.0;
        for (std::size_t k = 0; k < w.size(); ++k) {
            sum += w[k] * forests[k].at(n - 1) / got->base;
        }
        forests.at(1)[n] = sum;
        for (std::size_t k = 2; k < w.size(); ++k) {
            double both = 0.0;
            for (std::size_t m = 1; m < n; ++m) {
                both += forests.at(1)[m] * forests.at(k - 1).at(n - m);
            }
            forests[k][n] = both;
        }
    }
    const auto quotient = [&](std::size_t n) { return forests.at(1)[n] * std::pow(static_cast<double>(n), 1.5) / got->constant; };
    // The error falls as 1 / n: twice the one less the other leaves the next term.
    const double limit = 2.0 * quotient(kMost) - quotient(kMost / 2);
    return holds(std::abs(limit - 1.0) < 0.01 && got->exponent == -1.5, "tree_growth");
}
auto any_size(double a, double b, double c, i64 size, const Numbers& raw) -> fuzz::Verdict {
    const std::vector<double> w{a, b, c, a};
    for (const auto& g : {sequence_growth(w), tree_growth(w), sequence_growth(std::vector{0.0, a, b, c}), tree_growth(std::vector{a, b, c})}) {
        if (g && !(std::isfinite(g->constant) && std::isfinite(g->base) && g->constant > 0.0 && g->base > 0.0)) {
            return "not a number";
        }
    }
    const auto n = static_cast<std::size_t>(size);
    const Construction all = construction_of(raw, {}, true);
    Construction row = Construction::atom();
    for (std::size_t i = 0; i < 64; ++i) {
        row = row + Construction::atom();
    }
    return holds((n <= 256 || !count_objects(all, n)) && !count_objects(row, 2) && !sequence_growth({}) && !tree_growth({}), "limits");
}

}  // namespace

auto main() -> int {
    const auto code = [](std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 359), 1, most); };
    const auto weights = [](std::size_t least, std::size_t most) { return fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 3), fuzz::integers(-1, 9), 0.1), least, most); };
    const auto labels = fuzz::integers(0, 1);
    return fuzz::Suite("fuzz: nimblecas.combinatorial_classes", 1000)
        .function("count_objects", closed, code(9), labels)
        .law("recursive", recursive, code(9), code(7), labels)
        .law("endless", endless, code(7), code(7), code(7))
        .function("sequence_growth", sequences, fuzz::mixed(weights(0, 6), fuzz::mapped(weights(1, 5), [](Numbers v) { v.insert(v.begin(), 0); return v; }), 0.9), fuzz::integers(1, 40))
        .function("tree_growth", trees, weights(0, 5))
        .law("any_size", any_size, fuzz::any_real(), fuzz::any_real(), fuzz::any_real(), fuzz::mixed(fuzz::integers(0, 40), fuzz::integers(257, std::numeric_limits<i64>::max()), 0.5), code(6))
        .run();
}
