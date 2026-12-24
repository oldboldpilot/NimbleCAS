// @author Olumuyiwa Oluwasanmi

module nimblecas.tape;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;

namespace nimblecas::tape {

namespace {

auto binary(Op op) -> bool {
    return op == Op::add || op == Op::mul || op == Op::divide || op == Op::power || op == Op::atan2 ||
           op == Op::minimum || op == Op::maximum;
}
auto leaf(Op op) -> bool { return op == Op::constant || op == Op::input; }

auto apply(Op op, double a, double b) -> double {
    switch (op) {
        case Op::add: return a + b;
        case Op::mul: return a * b;
        case Op::divide: return a / b;
        case Op::power: return std::pow(a, b);
        case Op::atan2: return std::atan2(a, b);
        case Op::minimum: return std::min(a, b);
        case Op::maximum: return std::max(a, b);
        case Op::floor: return std::floor(a);
        case Op::sin: return std::sin(a);
        case Op::cos: return std::cos(a);
        case Op::tan: return std::tan(a);
        case Op::asin: return std::asin(a);
        case Op::acos: return std::acos(a);
        case Op::atan: return std::atan(a);
        case Op::sinh: return std::sinh(a);
        case Op::cosh: return std::cosh(a);
        case Op::tanh: return std::tanh(a);
        case Op::asinh: return std::asinh(a);
        case Op::acosh: return std::acosh(a);
        case Op::atanh: return std::atanh(a);
        case Op::exp: return std::exp(a);
        case Op::log: return std::log(a);
        case Op::log10: return std::log10(a);
        case Op::log2: return std::log2(a);
        case Op::sqrt: return std::sqrt(a);
        case Op::abs: return std::abs(a);
        case Op::sign: return a > 0.0 ? 1.0 : (a < 0.0 ? -1.0 : 0.0);
        case Op::erf: return std::erf(a);
        case Op::erfc: return std::erfc(a);
        case Op::gamma: return std::tgamma(a);
        case Op::lgamma: return std::lgamma(a);
        case Op::constant:
        case Op::input: break;
    }
    return std::numeric_limits<double>::quiet_NaN();
}

// The functions that are one instruction.
auto op_of(std::string_view name) -> std::optional<Op> {
    static constexpr std::array<std::pair<std::string_view, Op>, 24> table{{
        {"sin", Op::sin},     {"cos", Op::cos},     {"tan", Op::tan},     {"asin", Op::asin},
        {"acos", Op::acos},   {"atan", Op::atan},   {"sinh", Op::sinh},   {"cosh", Op::cosh},
        {"tanh", Op::tanh},   {"asinh", Op::asinh}, {"acosh", Op::acosh}, {"atanh", Op::atanh},
        {"exp", Op::exp},     {"log", Op::log},     {"ln", Op::log},      {"log10", Op::log10},
        {"log2", Op::log2},   {"sqrt", Op::sqrt},   {"abs", Op::abs},     {"sign", Op::sign},
        {"erf", Op::erf},     {"erfc", Op::erfc},   {"gamma", Op::gamma},  {"floor", Op::floor},
    }};
    const auto found = std::ranges::find(table, name, &std::pair<std::string_view, Op>::first);
    if (found != table.end()) {
        return found->second;
    }
    return name == "lgamma" ? std::optional<Op>{Op::lgamma} : std::nullopt;
}

auto cpp_call(Op op) -> std::string_view {
    switch (op) {
        case Op::power: return "std::pow";
        case Op::atan2: return "std::atan2";
        case Op::minimum: return "std::min";
        case Op::maximum: return "std::max";
        case Op::floor: return "std::floor";
        case Op::sin: return "std::sin";
        case Op::cos: return "std::cos";
        case Op::tan: return "std::tan";
        case Op::asin: return "std::asin";
        case Op::acos: return "std::acos";
        case Op::atan: return "std::atan";
        case Op::sinh: return "std::sinh";
        case Op::cosh: return "std::cosh";
        case Op::tanh: return "std::tanh";
        case Op::asinh: return "std::asinh";
        case Op::acosh: return "std::acosh";
        case Op::atanh: return "std::atanh";
        case Op::exp: return "std::exp";
        case Op::log: return "std::log";
        case Op::log10: return "std::log10";
        case Op::log2: return "std::log2";
        case Op::sqrt: return "std::sqrt";
        case Op::abs: return "std::abs";
        case Op::erf: return "std::erf";
        case Op::erfc: return "std::erfc";
        case Op::gamma: return "std::tgamma";
        case Op::lgamma: return "std::lgamma";
        default: break;
    }
    return "";
}

}  // namespace

auto Tape::run(std::span<const double> in, std::vector<double>& work, std::span<double> out) const
    -> Result<void> {
    if (in.size() != inputs_ || out.size() != outputs_.size()) {
        return make_error<void>(MathError::domain_error);
    }
    work.resize(code_.size());
    auto slot = work.begin();
    for (const Instruction& i : code_) {
        double v = i.value;
        // The commonest instructions first and without a call: this loop is where a simulation
        // spends its time.
        switch (i.op) {
            case Op::constant: break;
            case Op::input: v = in[i.a]; break;
            case Op::add: v = work[i.a] + work[i.b]; break;
            case Op::mul: v = work[i.a] * work[i.b]; break;
            default: v = apply(i.op, work[i.a], binary(i.op) ? work[i.b] : 0.0); break;
        }
        if (!std::isfinite(v)) {
            return make_error<void>(MathError::domain_error);
        }
        *slot++ = v;
    }
    std::ranges::transform(outputs_, out.begin(), [&](Node n) { return work[n]; });
    return {};
}

auto Tape::to_cpp(std::string_view name) const -> Result<std::string> {
    const auto word = [](char c) {
        return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
    };
    if (name.empty() || !std::ranges::all_of(name, word) ||
        std::isdigit(static_cast<unsigned char>(name.front())) != 0) {
        return make_error<std::string>(MathError::domain_error);
    }
    std::string out = std::format(
        "inline void {}(std::span<const double, {}> in, std::span<double, {}> out) {{\n", name,
        inputs_, outputs_.size());
    std::size_t n = 0;
    for (const Instruction& i : code_) {
        std::string value;
        switch (i.op) {
            // Hexadecimal digits keep every bit.
            case Op::constant:
                value = std::format("{}0x{:a}", std::signbit(i.value) ? "-" : "",
                                    std::abs(i.value));
                break;
            case Op::input: value = std::format("in[{}]", i.a); break;
            case Op::add: value = std::format("t{} + t{}", i.a, i.b); break;
            case Op::mul: value = std::format("t{} * t{}", i.a, i.b); break;
            case Op::divide: value = std::format("t{} / t{}", i.a, i.b); break;
            case Op::power:
            case Op::atan2:
            case Op::minimum:
            case Op::maximum:
                value = std::format("{}(t{}, t{})", cpp_call(i.op), i.a, i.b);
                break;
            case Op::sign:
                value = std::format("t{0} > 0.0 ? 1.0 : (t{0} < 0.0 ? -1.0 : 0.0)", i.a);
                break;
            default: value = std::format("{}(t{})", cpp_call(i.op), i.a); break;
        }
        out += std::format("    const double t{} = {};\n", n++, value);
    }
    std::size_t k = 0;
    for (const Node node : outputs_) {
        out += std::format("    out[{}] = t{};\n", k++, node);
    }
    out += "}\n";
    return out;
}

auto Tape::compile(std::span<const Expr> outputs, std::span<const std::string> inputs)
    -> Result<Tape> {
    Builder builder(inputs);
    std::vector<Node> nodes;
    return try_for_each(outputs, [&](const auto& e) -> Result<void> {
        return builder.compile(e).transform([&](const auto& node) { nodes.push_back(node); });
    }).and_then([&]() -> Result<Tape> { return builder.finish(nodes); });
}

Builder::Builder(std::span<const std::string> inputs) : inputs_(inputs.size()) {
    Node position = 0;
    for (const auto& name : inputs) {
        names_.insert_or_assign(name, make(Op::input, position++));
    }
}

auto Builder::make(Op op, Node a, Node b, double value) -> Node {
    if ((op == Op::add || op == Op::mul) && b < a) {
        std::swap(a, b);
    }
    // Constants fold, and adding 0 or multiplying by 1 is nothing.
    if (!leaf(op)) {
        const Instruction& first = code_[a];
        if (first.op == Op::constant && (!binary(op) || code_[b].op == Op::constant)) {
            const double folded = apply(op, first.value, binary(op) ? code_[b].value : 0.0);
            if (std::isfinite(folded)) {
                return constant(folded);
            }
        }
        const auto is = [&](Node n, double v) {
            return code_[n].op == Op::constant && code_[n].value == v;
        };
        if (op == Op::add && is(a, 0.0)) {
            return b;
        }
        if (op == Op::add && is(b, 0.0)) {
            return a;
        }
        if (op == Op::mul && is(a, 1.0)) {
            return b;
        }
        if ((op == Op::mul && is(b, 1.0)) || (op == Op::divide && is(b, 1.0))) {
            return a;
        }
    }
    const std::tuple key{op, a, b, std::bit_cast<std::uint64_t>(value)};
    const auto [found, added] = seen_.try_emplace(key, static_cast<Node>(code_.size()));
    if (added) {
        code_.push_back({.op = op, .a = a, .b = b, .value = value});
    }
    return found->second;
}

auto Builder::constant(double v) -> Node { return make(Op::constant, 0, 0, v); }

auto Builder::named(std::string_view name) const -> Result<Node> {
    const auto found = names_.find(std::string{name});
    if (found == names_.end()) {
        return make_error<Node>(MathError::domain_error);
    }
    return found->second;
}

auto Builder::bind(const std::string& name, Node node) -> void {
    names_.insert_or_assign(name, node);
}

auto Builder::compile(const Expr& e) -> Result<Node> {
    const auto all = [this](const std::vector<Expr>& list) -> Result<std::vector<Node>> {
        std::vector<Node> out;
        return try_for_each(list, [&](const auto& item) -> Result<void> {
            return compile(item).transform([&](const auto& node) { out.push_back(node); });
        }).and_then([&]() -> Result<std::vector<Node>> { return std::move(out); });
    };
    const auto join = [this](Op op, double empty) {
        return [this, op, empty](const std::vector<Node>& list) {
            if (list.empty()) {
                return constant(empty);
            }
            Node out = list.front();
            for (const Node n : list | std::views::drop(1)) {
                out = make(op, out, n);
            }
            return out;
        };
    };
    return std::visit(
        [&](const auto& node) -> Result<Node> {
            using T = std::remove_cvref_t<decltype(node)>;
            if constexpr (std::is_same_v<T, ConstantNode>) {
                double v = 0.0;
                if (std::holds_alternative<std::int64_t>(node.value)) {
                    v = static_cast<double>(std::get<std::int64_t>(node.value));
                } else if (std::holds_alternative<double>(node.value)) {
                    v = std::get<double>(node.value);
                } else {
                    const auto& q = std::get<std::pair<std::int64_t, std::int64_t>>(node.value);
                    v = static_cast<double>(q.first) / static_cast<double>(q.second);
                }
                if (!std::isfinite(v)) {
                    return make_error<Node>(MathError::domain_error);
                }
                return constant(v);
            } else if constexpr (std::is_same_v<T, SymbolNode>) {
                if (const auto found = named(node.name)) {
                    return *found;
                }
                if (node.name == "pi") {
                    return constant(std::numbers::pi);
                }
                if (node.name == "e") {
                    return constant(std::numbers::e);
                }
                return make_error<Node>(MathError::domain_error);
            } else if constexpr (std::is_same_v<T, AddNode>) {
                return all(node.terms).transform(join(Op::add, 0.0));
            } else if constexpr (std::is_same_v<T, MulNode>) {
                return all(node.factors).transform(join(Op::mul, 1.0));
            } else if constexpr (std::is_same_v<T, PowerNode>) {
                return compile(node.base).and_then([&](Node base) {
                    return compile(node.exponent).transform(
                        [&](Node exponent) { return make(Op::power, base, exponent); });
                });
            } else {
                return all(node.args).and_then([&](const std::vector<Node>& args) -> Result<Node> {
                    const std::string_view name = node.name;
                    if (args.size() == 2) {
                        if (name == "atan2") {
                            return make(Op::atan2, args[0], args[1]);
                        }
                        if (name == "min" || name == "max") {
                            return make(name == "min" ? Op::minimum : Op::maximum, args[0],
                                        args[1]);
                        }
                    }
                    if (args.size() != 1) {
                        return make_error<Node>(MathError::domain_error);
                    }
                    const Node x = args.front();
                    if (const auto op = op_of(name)) {
                        return make(*op, x);
                    }
                    const auto over = [&](Node top, Node bottom) { return quotient(top, bottom); };
                    const Node one = constant(1.0);
                    if (name == "cot") {
                        return over(make(Op::cos, x), make(Op::sin, x));
                    }
                    if (name == "sec") {
                        return over(one, make(Op::cos, x));
                    }
                    if (name == "csc") {
                        return over(one, make(Op::sin, x));
                    }
                    if (name == "coth") {
                        return over(one, make(Op::tanh, x));
                    }
                    if (name == "sech") {
                        return over(one, make(Op::cosh, x));
                    }
                    if (name == "csch") {
                        return over(one, make(Op::sinh, x));
                    }
                    if (name == "acot") {
                        return sum(constant(std::numbers::pi * 0.5), negate(make(Op::atan, x)));
                    }
                    if (name == "asec") {
                        return make(Op::acos, over(one, x));
                    }
                    if (name == "acsc") {
                        return make(Op::asin, over(one, x));
                    }
                    if (name == "acoth") {
                        return make(Op::atanh, over(one, x));
                    }
                    if (name == "asech") {
                        return make(Op::acosh, over(one, x));
                    }
                    if (name == "acsch") {
                        return make(Op::asinh, over(one, x));
                    }
                    return make_error<Node>(MathError::domain_error);
                });
            }
        },
        e.node().value);
}

auto Builder::below(std::span<const Node> of) const -> std::vector<Node> {
    if (of.empty()) {
        return {};
    }
    Node top = 0;
    for (const Node n : of) {
        top = std::max(top, n);
    }
    std::vector<char> wanted(std::size_t{top} + 1, 0);
    for (const Node n : of) {
        wanted[n] = 1;
    }
    std::vector<Node> out;
    for (Node n = top + 1; n-- > 0;) {
        if (wanted[n] == 0) {
            continue;
        }
        out.push_back(n);
        const Instruction& i = code_[n];
        if (!leaf(i.op)) {
            wanted[i.a] = 1;
            if (binary(i.op)) {
                wanted[i.b] = 1;
            }
        }
    }
    std::ranges::reverse(out);
    return out;
}

auto Builder::derivative(Node of, Node by) -> Result<Node> {
    const Node zero = constant(0.0);
    const Node one = constant(1.0);
    std::unordered_map<Node, Node> d;
    // In derivatives a product with nothing is nothing.
    const auto times = [&](Node a, Node b) { return a == zero || b == zero ? zero : product(a, b); };
    const auto over = [&](Node a, Node b) { return a == zero ? zero : quotient(a, b); };
    const Node roots[] = {of};
    for (const Node n : below(roots)) {
        const Instruction i = code_[n];  // a copy: new nodes move the code
        if (n == by) {
            d.emplace(n, one);
            continue;
        }
        if (leaf(i.op)) {
            d.emplace(n, zero);
            continue;
        }
        const Node x = i.a;
        const Node dx = d.at(x);
        const Node dy = binary(i.op) ? d.at(i.b) : zero;
        if (dx == zero && dy == zero) {
            d.emplace(n, zero);
            continue;
        }
        const Node y = i.b;
        const auto square = [&](Node v) { return product(v, v); };
        const auto root = [&](Node v) { return make(Op::sqrt, v); };
        const auto minus = [&](Node a, Node b) { return sum(a, negate(b)); };
        Node out = zero;
        switch (i.op) {
            case Op::add: out = sum(dx, dy); break;
            case Op::mul: out = sum(times(dx, y), times(x, dy)); break;
            case Op::divide: out = over(minus(times(dx, y), times(x, dy)), square(y)); break;
            case Op::power:
                if (dx != zero) {
                    out = times(dx, product(y, make(Op::power, x, sum(y, constant(-1.0)))));
                }
                if (dy != zero) {
                    out = sum(out, times(dy, product(n, make(Op::log, x))));
                }
                break;
            case Op::atan2:
                out = over(minus(times(dx, y), times(x, dy)), sum(square(x), square(y)));
                break;
            case Op::sin: out = times(dx, make(Op::cos, x)); break;
            case Op::cos: out = negate(times(dx, make(Op::sin, x))); break;
            case Op::tan: out = times(dx, sum(one, square(n))); break;
            case Op::asin: out = over(dx, root(minus(one, square(x)))); break;
            case Op::acos: out = negate(over(dx, root(minus(one, square(x))))); break;
            case Op::atan: out = over(dx, sum(one, square(x))); break;
            case Op::sinh: out = times(dx, make(Op::cosh, x)); break;
            case Op::cosh: out = times(dx, make(Op::sinh, x)); break;
            case Op::tanh: out = times(dx, minus(one, square(n))); break;
            case Op::asinh: out = over(dx, root(sum(square(x), one))); break;
            case Op::acosh: out = over(dx, root(minus(square(x), one))); break;
            case Op::atanh: out = over(dx, minus(one, square(x))); break;
            case Op::exp: out = times(dx, n); break;
            case Op::log: out = over(dx, x); break;
            case Op::log10: out = over(dx, product(x, constant(std::numbers::ln10))); break;
            case Op::log2: out = over(dx, product(x, constant(std::numbers::ln2))); break;
            case Op::sqrt: out = over(dx, product(constant(2.0), n)); break;
            case Op::abs: out = times(dx, make(Op::sign, x)); break;
            case Op::sign: out = zero; break;
            case Op::floor: out = zero; break;
            case Op::minimum:
            case Op::maximum: {
                // The derivative of whichever is taken, the mean where they are equal.
                const Node gap = i.op == Op::minimum ? minus(y, x) : minus(x, y);
                const Node share = product(constant(0.5), sum(one, make(Op::sign, gap)));
                out = sum(times(dx, share), times(dy, minus(one, share)));
                break;
            }
            case Op::erf:
            case Op::erfc: {
                const Node bell = product(constant(2.0 * std::numbers::inv_sqrtpi),
                                          make(Op::exp, negate(square(x))));
                out = times(dx, bell);
                if (i.op == Op::erfc) {
                    out = negate(out);
                }
                break;
            }
            case Op::gamma:
            case Op::lgamma:
            case Op::constant:
            case Op::input: return make_error<Node>(MathError::not_implemented);
        }
        d.emplace(n, out);
    }
    return d.at(of);
}

auto Builder::replace(Node of, Node from, Node to) -> Node {
    std::unordered_map<Node, Node> now;
    const Node roots[] = {of};
    for (const Node n : below(roots)) {
        const Instruction i = code_[n];
        if (n == from) {
            now.emplace(n, to);
        } else if (leaf(i.op)) {
            now.emplace(n, n);
        } else {
            const Node a = now.at(i.a);
            const Node b = binary(i.op) ? now.at(i.b) : 0;
            now.emplace(n, make(i.op, a, b));
        }
    }
    return now.at(of);
}

auto Builder::support(Node of) const -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    const Node roots[] = {of};
    for (const Node n : below(roots)) {
        if (code_[n].op == Op::input) {
            out.push_back(code_[n].a);
        }
    }
    std::ranges::sort(out);
    return out;
}

auto Builder::evaluate(Node of, std::span<const double> in) const -> Result<double> {
    const Node roots[] = {of};
    return finish(roots).and_then([&](const Tape& tape) -> Result<double> {
        std::vector<double> work;
        std::array<double, 1> out{};
        return tape.run(in, work, out).transform([&] { return out.front(); });
    });
}

auto Builder::finish(std::span<const Node> outputs) const -> Result<Tape> {
    if (std::ranges::any_of(outputs, [&](Node n) { return n >= code_.size(); })) {
        return make_error<Tape>(MathError::domain_error);
    }
    Tape out;
    out.inputs_ = inputs_;
    std::unordered_map<Node, Node> at;
    for (const Node n : below(outputs)) {
        Instruction i = code_[n];
        if (!leaf(i.op)) {
            i.a = at.at(i.a);
            i.b = binary(i.op) ? at.at(i.b) : 0;
        }
        at.emplace(n, static_cast<Node>(out.code_.size()));
        out.code_.push_back(i);
    }
    for (const Node n : outputs) {
        out.outputs_.push_back(at.at(n));
    }
    return out;
}

}  // namespace nimblecas::tape
