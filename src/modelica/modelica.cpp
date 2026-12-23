// @author Olumuyiwa Oluwasanmi

module nimblecas.modelica;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.simulation;

namespace nimblecas::sim {

namespace {

constexpr std::size_t kMaxSource = 1'000'000;
constexpr int kMaxDepth = 200;

struct Token {
    enum class Kind : std::uint8_t { name, number, text, symbol, end };
    Kind kind = Kind::end;
    std::string word;
    double value = 0.0;
    std::size_t line = 1;
};

auto outside(std::size_t line, std::string what) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = MathError::not_implemented,
                                      .message = std::format("line {}: not supported: {}", line,
                                                             what)});
}

auto wrong(std::size_t line, std::string what) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = MathError::domain_error,
                                      .message = std::format("line {}: {}", line, what)});
}

auto letter(char c) -> bool {
    return std::isalpha(static_cast<unsigned char>(c)) != 0 || c == '_';
}
auto digit(char c) -> bool { return std::isdigit(static_cast<unsigned char>(c)) != 0; }

auto tokens(std::string_view source) -> Checked<std::vector<Token>> {
    std::vector<Token> out;
    std::size_t line = 1;
    std::string_view rest = source;
    // Takes the first n characters, counting lines.
    const auto take = [&](std::size_t n) {
        const auto taken = rest.substr(0, n);
        line += static_cast<std::size_t>(std::ranges::count(taken, '\n'));
        rest.remove_prefix(taken.size());
        return taken;
    };
    const auto span_of = [&](auto&& keep) {
        const auto stop = std::ranges::find_if_not(rest, keep);
        return static_cast<std::size_t>(stop - rest.begin());
    };
    while (!rest.empty()) {
        const char c = rest.front();
        if (std::isspace(static_cast<unsigned char>(c)) != 0) {
            take(1);
        } else if (rest.starts_with("//")) {
            take(rest.find('\n'));
        } else if (rest.starts_with("/*")) {
            const auto close = rest.find("*/", 2);
            if (close == std::string_view::npos) {
                return wrong(line, "a comment without its end");
            }
            take(close + 2);
        } else if (c == '"') {
            std::size_t at = 1;
            bool escaped = false;
            bool closed = false;
            for (const char d : rest.substr(1)) {
                ++at;
                if (!escaped && d == '"') {
                    closed = true;
                    break;
                }
                escaped = !escaped && d == '\\';
            }
            if (!closed) {
                return wrong(line, "a string without its end");
            }
            const auto at_line = line;
            take(at);
            out.push_back({.kind = Token::Kind::text, .word = "\"", .line = at_line});
        } else if (letter(c)) {
            const auto n = span_of([](char d) { return letter(d) || digit(d); });
            out.push_back({.kind = Token::Kind::name, .word = std::string(take(n)), .line = line});
        } else if (digit(c)) {
            // digits [. digits] [e [+-] digits]
            std::size_t n = span_of(digit);
            const auto digits_from = [&](std::size_t at) {
                const auto more = rest.substr(std::min(at, rest.size()));
                return static_cast<std::size_t>(std::ranges::find_if_not(more, digit) -
                                                more.begin());
            };
            if (rest.substr(n).starts_with('.')) {
                n += 1 + digits_from(n + 1);
            }
            if (rest.substr(n).starts_with('e') || rest.substr(n).starts_with('E')) {
                const auto tail = rest.substr(n + 1);
                const std::size_t sign = tail.starts_with('+') || tail.starts_with('-') ? 1 : 0;
                const std::size_t exponent = digits_from(n + 1 + sign);
                n += exponent == 0 ? 0 : 1 + sign + exponent;
            }
            const std::string word(take(n));
            std::istringstream in(word);
            double value = 0.0;
            if (!(in >> value) || !std::isfinite(value)) {
                return wrong(line, "a number out of range");
            }
            out.push_back({.kind = Token::Kind::number, .word = word, .value = value,
                           .line = line});
        } else if (std::string_view("+-*/^()=,;.[]{}:<>").contains(c)) {
            out.push_back({.kind = Token::Kind::symbol, .word = std::string(take(1)),
                           .line = line});
        } else {
            return outside(line, std::format("the character '{}'", c));
        }
    }
    out.push_back({.kind = Token::Kind::end, .word = "the end", .line = line});
    return out;
}

struct Real {
    std::string name;
    std::optional<double> start;
    bool fixed = false;
    std::size_t line = 0;
};

struct Member {
    std::string name;
    std::string type;  // connector
    std::size_t line = 0;
};

struct Instance {
    std::string name;
    std::string type;
    std::vector<std::pair<std::string, double>> changes;
    std::size_t line = 0;
};

struct Class {
    std::string name;
    bool connector = false;
    std::size_t line = 0;
    // parameters and constants, with the value or nothing for a parameter without one
    std::vector<std::pair<std::string, std::optional<double>>> parameters;
    std::vector<Real> variables;
    std::vector<Real> inputs;
    std::vector<Real> outputs;
    std::vector<Member> pins;
    std::vector<Instance> instances;
    std::vector<Expr> equations;
    std::vector<std::pair<std::string, std::string>> connections;
    std::vector<std::size_t> connection_lines;
    std::set<std::string> dotted;  // the connector members the equations use
    // connector only
    std::string potential;
    std::string flow;
};

const std::set<std::string, std::less<>> kFunctions{
    "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "exp", "log", "sqrt",
    "abs"};

// Words of the language: none of them can be declared.
const std::set<std::string, std::less<>> kReserved{
    "algorithm", "and", "annotation", "assert", "block", "break", "class", "connect", "connector",
    "constant", "constrainedby", "der", "discrete", "each", "else", "elseif", "elsewhen",
    "encapsulated", "end", "enumeration", "equation", "expandable", "extends", "external",
    "false", "final", "flow", "for", "function", "if", "import", "impure", "in", "initial",
    "inner", "input", "loop", "model", "not", "operator", "or", "outer", "output", "package",
    "parameter", "partial", "protected", "public", "pure", "record", "redeclare", "replaceable",
    "return", "stream", "then", "time", "true", "type", "when", "while", "within", "Real",
    "Integer", "Boolean", "String", "pre", "reinit", "noEvent", "smooth", "sample", "edge",
    "change", "terminate"};

class Parser {
public:
    explicit Parser(std::vector<Token> list) : list_(std::move(list)) {}

    auto classes() -> Checked<std::vector<Class>> {
        std::vector<Class> out;
        while (peek().kind != Token::Kind::end) {
            auto one = a_class();
            if (!one) {
                return std::unexpected(one.error());
            }
            if (std::ranges::contains(out, one->name, &Class::name)) {
                return wrong(one->line, "a second class named " + one->name);
            }
            out.push_back(std::move(*one));
        }
        return out;
    }

private:
    [[nodiscard]] auto peek() const -> const Token& { return list_.at(at_); }
    auto next() -> const Token& {
        const Token& out = list_.at(at_);
        if (out.kind != Token::Kind::end) {
            ++at_;
        }
        return out;
    }
    auto accept(std::string_view word) -> bool {
        if (peek().word == word && peek().kind != Token::Kind::text) {
            next();
            return true;
        }
        return false;
    }
    auto expect(std::string_view word) -> Checked<void> {
        if (!accept(word)) {
            return wrong(peek().line,
                         std::format("expected '{}' and found '{}'", word, peek().word));
        }
        return {};
    }
    // A name being declared.
    auto fresh() -> Checked<std::string> {
        const Token& t = next();
        if (t.kind != Token::Kind::name) {
            return wrong(t.line, "expected a name and found '" + t.word + "'");
        }
        if (kReserved.contains(t.word) || kFunctions.contains(t.word)) {
            return outside(t.line, t.word);
        }
        return t.word;
    }
    auto skip_text() -> void {
        while (peek().kind == Token::Kind::text) {
            next();
            accept("+");
        }
    }
    // annotation( ... ) with balanced parentheses.
    auto skip_annotation() -> Checked<void> {
        if (!accept("annotation")) {
            return {};
        }
        if (auto open = expect("("); !open) {
            return open;
        }
        for (int depth = 1; depth > 0;) {
            const Token& t = next();
            if (t.kind == Token::Kind::end) {
                return wrong(t.line, "an annotation without its end");
            }
            if (t.kind == Token::Kind::symbol) {
                depth += t.word == "(" ? 1 : t.word == ")" ? -1 : 0;
            }
        }
        return {};
    }
    auto tail() -> Checked<void> {
        skip_text();
        return skip_annotation().and_then([&] { return expect(";"); });
    }

    // --- Expressions, in the names of the class --------------------------------------------

    auto sum(const std::set<std::string>& known, bool derivatives, int depth) -> Checked<Expr> {
        if (depth > kMaxDepth) {
            return outside(peek().line, "an expression nested this deeply");
        }
        const bool negative = accept("-");
        if (!negative) {
            accept("+");
        }
        auto out = product(known, derivatives, depth);
        if (out && negative) {
            out = Expr::integer(-1).mul(*out);
        }
        while (out && (peek().word == "+" || peek().word == "-")) {
            const bool take_away = next().word == "-";
            auto more = product(known, derivatives, depth);
            if (!more) {
                return more;
            }
            out = out->add(take_away ? Expr::integer(-1).mul(*more) : *more);
        }
        return out;
    }
    auto product(const std::set<std::string>& known, bool derivatives, int depth)
        -> Checked<Expr> {
        auto out = power(known, derivatives, depth);
        int factors = 0;
        while (out && (peek().word == "*" || peek().word == "/")) {
            if (++factors > kMaxDepth) {
                return outside(peek().line, "a product of this many factors");
            }
            const bool divide = next().word == "/";
            auto more = power(known, derivatives, depth);
            if (!more) {
                return more;
            }
            out = out->mul(divide ? Expr::power(*more, Expr::integer(-1)) : *more);
        }
        return out;
    }
    auto power(const std::set<std::string>& known, bool derivatives, int depth) -> Checked<Expr> {
        auto base = primary(known, derivatives, depth);
        if (!base || !accept("^")) {
            return base;
        }
        auto exponent = primary(known, derivatives, depth);
        if (!exponent) {
            return exponent;
        }
        return Expr::power(*base, *exponent);
    }
    auto primary(const std::set<std::string>& known, bool derivatives, int depth)
        -> Checked<Expr> {
        const Token t = next();
        if (t.kind == Token::Kind::number) {
            const bool whole = t.word.find_first_not_of("0123456789") == std::string::npos &&
                               t.value <= 1e15;
            return whole ? Expr::integer(static_cast<long long>(t.value)) : Expr::real(t.value);
        }
        if (t.word == "(") {
            auto inner = sum(known, derivatives, depth + 1);
            if (!inner) {
                return inner;
            }
            return expect(")").transform([&] { return *inner; });
        }
        if (t.kind != Token::Kind::name) {
            return wrong(t.line, "expected an expression and found '" + t.word + "'");
        }
        if (t.word == "time") {
            return time_symbol();
        }
        if (t.word == "der") {
            if (!derivatives) {
                return outside(t.line, "der here");
            }
            return expect("(").and_then([&]() -> Checked<Expr> {
                const Token& name = next();
                if (!known.contains(name.word)) {
                    return outside(name.line, "der of anything but a variable");
                }
                return expect(")").transform(
                    [&] { return der(Expr::symbol(name.word)); });
            });
        }
        if (kFunctions.contains(t.word)) {
            return expect("(").and_then([&]() -> Checked<Expr> {
                auto inner = sum(known, derivatives, depth + 1);
                if (!inner) {
                    return inner;
                }
                return expect(")").transform(
                    [&] { return Expr::apply(t.word, {*inner}); });
            });
        }
        if (kReserved.contains(t.word)) {
            return outside(t.line, t.word);
        }
        if (peek().word == "." || peek().word == "[" || peek().word == "(") {
            return outside(t.line, "the name " + t.word + peek().word + " in an expression");
        }
        if (!known.contains(t.word)) {
            return wrong(t.line, t.word + " is not declared");
        }
        return Expr::symbol(t.word);
    }

    // A number computed from parameters and constants declared before.
    auto value_of(const Class& in) -> Checked<double> {
        std::set<std::string> known;
        for (const auto& [n, v] : in.parameters) {
            if (v) {
                known.insert(n);
            }
        }
        const std::size_t line = peek().line;
        auto e = sum(known, false, 0);
        if (!e) {
            return std::unexpected(e.error());
        }
        Expr with = *e;
        for (const auto& [n, v] : in.parameters) {
            if (v) {
                with = substitute(with, Expr::symbol(n), Expr::real(*v));
            }
        }
        const auto v = eval_double(with, {});
        if (!v || !std::isfinite(*v)) {
            return wrong(line, "a value that is not a finite number");
        }
        return *v;
    }

    // --- Declarations ------------------------------------------------------------------------

    auto taken(const Class& c, const std::string& name) const -> bool {
        const auto has = [&](const std::vector<Real>& list) {
            return std::ranges::contains(list, name, &Real::name);
        };
        return has(c.variables) || has(c.inputs) || has(c.outputs) ||
               std::ranges::contains(c.pins, name, &Member::name) ||
               std::ranges::contains(c.instances, name, &Instance::name) ||
               std::ranges::any_of(c.parameters, [&](const auto& p) { return p.first == name; }) ||
               name == c.name;
    }
    auto declared(const Class& c) -> Checked<std::string> {
        const std::size_t line = peek().line;
        return fresh().and_then([&](std::string name) -> Checked<std::string> {
            if (taken(c, name)) {
                return wrong(line, name + " is declared twice");
            }
            return name;
        });
    }

    auto modifiers(const Class& c, Real& out) -> Checked<void> {
        if (!accept("(")) {
            return {};
        }
        do {
            const Token& key = next();
            if (auto equal = expect("="); !equal) {
                return equal;
            }
            if (key.word == "start") {
                const auto v = value_of(c);
                if (!v) {
                    return std::unexpected(v.error());
                }
                out.start = *v;
            } else if (key.word == "fixed" && (peek().word == "true" || peek().word == "false")) {
                out.fixed = next().word == "true";
            } else if (key.word == "unit" && peek().kind == Token::Kind::text) {
                next();
            } else {
                return outside(key.line, "the modification " + key.word);
            }
        } while (accept(","));
        return expect(")");
    }

    // `Real x(...), y;` into the list.
    auto reals(Class& c, std::vector<Real>& into) -> Checked<void> {
        do {
            const std::size_t line = peek().line;
            auto name = declared(c);
            if (!name) {
                return std::unexpected(name.error());
            }
            if (peek().word == "[") {
                return outside(line, "an array");
            }
            Real out{.name = *name, .start = {}, .fixed = false, .line = line};
            if (auto done = modifiers(c, out); !done) {
                return done;
            }
            skip_text();
            into.push_back(std::move(out));
        } while (accept(","));
        return tail();
    }

    auto parameter(Class& c, bool constant) -> Checked<void> {
        if (auto real = expect("Real"); !real) {
            return outside(peek().line, "a parameter of type " + peek().word);
        }
        do {
            const std::size_t line = peek().line;
            auto name = declared(c);
            if (!name) {
                return std::unexpected(name.error());
            }
            if (peek().word == "[" || peek().word == "(") {
                return outside(line, "an array or a modification of a parameter");
            }
            std::optional<double> value;
            if (accept("=")) {
                const auto v = value_of(c);
                if (!v) {
                    return std::unexpected(v.error());
                }
                value = *v;
            } else if (constant) {
                return wrong(line, "a constant without a value");
            }
            skip_text();
            c.parameters.emplace_back(*name, value);
        } while (accept(","));
        return tail();
    }

    auto instances(Class& c, const std::string& type, std::size_t type_line) -> Checked<void> {
        do {
            auto name = declared(c);
            if (!name) {
                return std::unexpected(name.error());
            }
            Instance out{.name = *name, .type = type, .changes = {}, .line = type_line};
            if (accept("(")) {
                do {
                    const Token& key = next();
                    if (key.kind != Token::Kind::name) {
                        return wrong(key.line, "expected a parameter name");
                    }
                    const std::string parameter_name = key.word;
                    if (peek().word != "=") {
                        return outside(key.line, "a modification of " + parameter_name);
                    }
                    next();
                    const auto v = value_of(c);
                    if (!v) {
                        return std::unexpected(v.error());
                    }
                    out.changes.emplace_back(parameter_name, *v);
                } while (accept(","));
                if (auto close = expect(")"); !close) {
                    return close;
                }
            }
            skip_text();
            c.instances.push_back(std::move(out));
        } while (accept(","));
        return tail();
    }

    auto declaration(Class& c) -> Checked<void> {
        const Token t = next();
        if (t.word == "parameter" || t.word == "constant") {
            return parameter(c, t.word == "constant");
        }
        if (t.word == "Real") {
            return reals(c, c.variables);
        }
        if (t.word == "input" || t.word == "output") {
            if (auto real = expect("Real"); !real) {
                return real;
            }
            return reals(c, t.word == "input" ? c.inputs : c.outputs);
        }
        if (t.kind != Token::Kind::name || kReserved.contains(t.word)) {
            return outside(t.line, t.word);
        }
        if (peek().word == "." || peek().word == "[") {
            return outside(t.line, "the type " + t.word + peek().word);
        }
        return instances(c, t.word, t.line);
    }

    auto connector_body(Class& c) -> Checked<void> {
        while (!accept("end")) {
            const bool flow = accept("flow");
            if (!accept("Real")) {
                return outside(peek().line, "'" + peek().word + "' in a connector");
            }
            auto name = fresh();
            if (!name) {
                return std::unexpected(name.error());
            }
            std::string& into = flow ? c.flow : c.potential;
            if (!into.empty() || *name == c.flow || *name == c.potential) {
                return outside(c.line,
                               "a connector with other than one Real and one flow Real");
            }
            into = *name;
            if (auto done = tail(); !done) {
                return done;
            }
        }
        if (c.flow.empty() || c.potential.empty()) {
            return outside(c.line, "a connector with other than one Real and one flow Real");
        }
        return {};
    }

    // The names equations may use.
    static auto names_of(const Class& c) -> std::set<std::string> {
        std::set<std::string> out;
        for (const auto& list : {std::cref(c.variables), std::cref(c.inputs),
                                 std::cref(c.outputs)}) {
            for (const Real& r : list.get()) {
                out.insert(r.name);
            }
        }
        for (const auto& [n, v] : c.parameters) {
            out.insert(n);
        }
        return out;
    }

    // a or a.b
    auto reference() -> Checked<std::string> {
        const Token& first = next();
        if (first.kind != Token::Kind::name) {
            return wrong(first.line, "expected a pin");
        }
        std::string out = first.word;
        if (accept(".")) {
            const Token& second = next();
            if (second.kind != Token::Kind::name) {
                return wrong(second.line, "expected a pin");
            }
            out += "." + second.word;
        }
        if (peek().word == "." || peek().word == "[") {
            return outside(first.line, "a pin this deep or in an array");
        }
        return out;
    }

    auto connect(Class& c) -> Checked<void> {
        const std::size_t line = peek().line;
        if (auto open = expect("("); !open) {
            return open;
        }
        auto one = reference();
        if (!one) {
            return std::unexpected(one.error());
        }
        if (auto comma = expect(","); !comma) {
            return comma;
        }
        auto two = reference();
        if (!two) {
            return std::unexpected(two.error());
        }
        c.connections.emplace_back(*one, *two);
        c.connection_lines.push_back(line);
        return expect(")").and_then([&] { return tail(); });
    }

    // Potential and flow of each pin are used in equations as pin.member: written p.v.
    auto equation(Class& c, const std::set<std::string>& known) -> Checked<void> {
        auto left = sum(known, true, 0);
        if (!left) {
            return std::unexpected(left.error());
        }
        if (auto equal = expect("="); !equal) {
            return equal;
        }
        auto right = sum(known, true, 0);
        if (!right) {
            return std::unexpected(right.error());
        }
        c.equations.push_back(left->add(Expr::integer(-1).mul(*right)));
        return tail();
    }

    // In a component model, `p.v` for a connector p is one name in equations. connect is left
    // as it is.
    auto join_pin_names(const Class& c) -> void {
        bool connecting = false;
        for (std::size_t k = at_; k + 2 < list_.size() && list_.at(k).word != "end"; ++k) {
            const Token& a = list_.at(k);
            connecting = (connecting || a.word == "connect") && a.word != ";";
            if (!connecting && a.kind == Token::Kind::name && list_.at(k + 1).word == "." &&
                list_.at(k + 2).kind == Token::Kind::name &&
                std::ranges::contains(c.instances, a.word, &Instance::name)) {
                list_.at(k).word = a.word + "." + list_.at(k + 2).word;
                const auto after = std::ranges::next(list_.begin(), static_cast<long>(k) + 1);
                list_.erase(after, std::ranges::next(after, 2));
            }
        }
    }

    auto a_class() -> Checked<Class> {
        Class c;
        const Token t = next();
        if (t.word != "model" && t.word != "connector") {
            return outside(t.line, t.word + " at the top");
        }
        c.connector = t.word == "connector";
        c.line = t.line;
        auto name = fresh();
        if (!name) {
            return std::unexpected(name.error());
        }
        c.name = *name;
        skip_text();
        const auto body = [&]() -> Checked<void> {
            if (c.connector) {
                return connector_body(c);
            }
            while (peek().word != "equation" && peek().word != "end" &&
                   peek().word != "annotation") {
                if (auto done = declaration(c); !done) {
                    return done;
                }
            }
            if (accept("equation")) {
                if (auto done = equations(c); !done) {
                    return done;
                }
            }
            if (peek().word == "annotation") {
                if (auto done = skip_annotation().and_then([&] { return expect(";"); }); !done) {
                    return done;
                }
            }
            return expect("end");
        };
        return body()
            .and_then([&] { return expect(c.name); })
            .and_then([&] { return expect(";"); })
            .transform([&] { return std::move(c); });
    }

    auto equations(Class& c) -> Checked<void> {
        join_pin_names(c);
        auto known = names_of(c);
        // Every "pin.member" that occurs is offered; which members exist is checked later.
        for (std::size_t k = at_; k < list_.size() && list_.at(k).word != "end"; ++k) {
            if (list_.at(k).kind == Token::Kind::name && list_.at(k).word.contains('.')) {
                known.insert(list_.at(k).word);
                c.dotted.insert(list_.at(k).word);
            }
        }
        while (peek().word != "end" && peek().word != "annotation") {
            if (peek().kind == Token::Kind::end) {
                return wrong(peek().line, "the model has no end");
            }
            auto done = accept("connect") ? connect(c) : equation(c, known);
            if (!done) {
                return done;
            }
        }
        return {};
    }

    std::vector<Token> list_;
    std::size_t at_ = 0;
};

// The component of one model, with the values of its parameters changed.
auto component_of(const Class& c, const std::string& name,
                  const std::vector<std::pair<std::string, double>>& changes,
                  const std::vector<Class>& classes, std::size_t line) -> Checked<Component> {
    Component out;
    out.name = name;
    for (const auto& [n, v] : changes) {
        if (std::ranges::none_of(c.parameters, [&](const auto& p) { return p.first == n; })) {
            return wrong(line, c.name + " has no parameter " + n);
        }
    }
    for (const auto& [n, v] : c.parameters) {
        const auto changed = std::ranges::find_last(changes, n, [](const auto& p) {
            return p.first;
        });
        if (changed.empty() && !v) {
            return wrong(line, std::format("parameter {} of {} has no value", n, name));
        }
        out.parameters.emplace_back(n, changed.empty() ? *v : changed.begin()->second);
    }
    const auto add = [&](const Real& r, const std::string& variable) {
        out.variables.push_back(variable);
        if (r.start) {
            (r.fixed ? out.initial : out.guesses).emplace_back(variable, *r.start);
        } else if (r.fixed) {
            out.initial.emplace_back(variable, 0.0);
        }
    };
    for (const Real& r : c.variables) {
        add(r, r.name);
    }
    for (const Real& r : c.inputs) {
        add(r, r.name);
        out.pins.push_back({r.name, Domain::input, r.name, ""});
    }
    for (const Real& r : c.outputs) {
        add(r, r.name);
        out.pins.push_back({r.name, Domain::output, r.name, ""});
    }
    std::vector<std::pair<std::string, std::string>> renamed;
    for (const Member& m : c.pins) {
        const auto type = std::ranges::find(classes, m.type, &Class::name);
        const auto across = m.name + "_" + type->potential;
        const auto through = m.name + "_" + type->flow;
        if (std::ranges::contains(out.variables, across) ||
            std::ranges::contains(out.variables, through)) {
            return wrong(m.line, "a variable clashes with a member of " + m.name);
        }
        out.variables.push_back(across);
        out.variables.push_back(through);
        out.pins.push_back({m.name, Domain::electrical, across, through});
        renamed.emplace_back(m.name + "." + type->potential, across);
        renamed.emplace_back(m.name + "." + type->flow, through);
    }
    for (const std::string& used : c.dotted) {
        if (std::ranges::none_of(renamed, [&](const auto& r) { return r.first == used; })) {
            return outside(c.line, "the name " + used + " in an equation");
        }
    }
    for (const Expr& e : c.equations) {
        Expr moved = e;
        for (const auto& [from, to] : renamed) {
            moved = substitute(moved, Expr::symbol(from), Expr::symbol(to));
            moved = substitute(moved, Expr::symbol(from + "'"), Expr::symbol(to + "'"));
        }
        out.equations.push_back(moved);
    }
    return out;
}

// Each used type exists and is what the use needs; pins of a model become its members.
auto sort_members(std::vector<Class>& classes) -> Checked<void> {
    for (Class& c : classes) {
        std::vector<Instance> models;
        for (Instance& i : c.instances) {
            const auto type = std::ranges::find(classes, i.type, &Class::name);
            if (type == classes.end()) {
                return outside(i.line, "the type " + i.type + ", which the source does not define");
            }
            if (type->connector) {
                if (!i.changes.empty()) {
                    return outside(i.line, "a modification of a connector");
                }
                c.pins.push_back({.name = i.name, .type = i.type, .line = i.line});
            } else {
                models.push_back(std::move(i));
            }
        }
        c.instances = std::move(models);
    }
    return {};
}

auto assemble(std::vector<Class> classes, std::string_view name) -> Checked<Model> {
    if (classes.empty()) {
        return wrong(1, "there is no model");
    }
    auto top = classes.end() - 1;
    if (!name.empty()) {
        top = std::ranges::find(classes, name, &Class::name);
    }
    while (name.empty() && top != classes.begin() && top->connector) {
        --top;
    }
    if (top == classes.end() || top->connector) {
        return wrong(1, "there is no model " + std::string(name));
    }
    const std::string chosen = top->name;
    if (auto done = sort_members(classes); !done) {
        return std::unexpected(done.error());
    }
    const Class& main = *std::ranges::find(classes, chosen, &Class::name);
    if (!main.pins.empty() || !main.inputs.empty() || !main.outputs.empty()) {
        return outside(main.line, "a connector, input or output of the imported model itself");
    }
    Model out;
    // Every pin, by "instance.pin": the connector's name, or input or output.
    struct End {
        std::string kind;
        std::size_t uses = 0;
    };
    std::map<std::string, End> ends;
    if (!main.variables.empty() || !main.equations.empty()) {
        auto own = component_of(main, main.name, {}, classes, main.line);
        if (!own) {
            return std::unexpected(own.error());
        }
        out.components.push_back(std::move(*own));
    } else {
        for (const auto& [n, v] : main.parameters) {
            if (!v) {
                return wrong(main.line, "parameter " + n + " has no value");
            }
        }
    }
    for (const Instance& i : main.instances) {
        const Class& type = *std::ranges::find(classes, i.type, &Class::name);
        if (!type.instances.empty()) {
            return outside(i.line, "a component with components of its own");
        }
        if (!type.connections.empty()) {
            return outside(type.line, "connect in a model used as a component");
        }
        auto made = component_of(type, i.name, i.changes, classes, i.line);
        if (!made) {
            return std::unexpected(made.error());
        }
        out.components.push_back(std::move(*made));
        for (const Member& m : type.pins) {
            ends[i.name + "." + m.name] = {.kind = m.type};
        }
        for (const Real& r : type.inputs) {
            ends[i.name + "." + r.name] = {.kind = "input"};
        }
        for (const Real& r : type.outputs) {
            ends[i.name + "." + r.name] = {.kind = "output"};
        }
    }
    auto line = main.connection_lines.begin();
    for (const auto& [one, two] : main.connections) {
        const std::size_t at = *line++;
        const auto a = ends.find(one);
        const auto b = ends.find(two);
        if (a == ends.end() || b == ends.end()) {
            return wrong(at, "there is no pin " + (a == ends.end() ? one : two));
        }
        const bool causal = a->second.kind == "input" || a->second.kind == "output" ||
                            b->second.kind == "input" || b->second.kind == "output";
        const bool fits = causal ? (a->second.kind == "input" && b->second.kind == "output") ||
                                       (a->second.kind == "output" && b->second.kind == "input")
                                 : a->second.kind == b->second.kind;
        if (!fits) {
            return wrong(at, one + " and " + two + " are not of one connector type");
        }
        ++a->second.uses;
        ++b->second.uses;
        out.connections.emplace_back(one, two);
    }
    for (const auto& [pin, end] : ends) {
        if (end.uses == 0 && end.kind != "input" && end.kind != "output") {
            out.open.push_back(pin);
        }
    }
    if (out.components.empty()) {
        return wrong(main.line, "the model has neither variables nor components");
    }
    return out;
}

}  // namespace

auto import_modelica(std::string_view source, std::string_view name) -> Checked<Model> {
    if (source.size() > kMaxSource) {
        return outside(1, "a source this long");
    }
    auto list = tokens(source);
    if (!list) {
        return std::unexpected(list.error());
    }
    return Parser(std::move(*list)).classes().and_then([name](std::vector<Class> classes) {
        return assemble(std::move(classes), name);
    });
}

}  // namespace nimblecas::sim
