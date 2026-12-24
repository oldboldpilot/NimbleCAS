// @author Olumuyiwa Oluwasanmi

module nimblecas.modelica;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.simulation;

namespace nimblecas::sim {

namespace {

constexpr std::size_t kMaxSource = 1'000'000;
constexpr int kMaxDepth = 200;
constexpr int kMaxElements = 100;           // of one array
constexpr std::size_t kMaxStatements = 10'000;  // equations, loops unrolled
constexpr std::size_t kMaxTerms = 20'000;   // of an expression after functions are put in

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
    std::vector<std::string> arrays;   // their names; the elements are variables "x[1]"
    std::vector<std::string> records;  // instances of records; the fields are variables "r.a"
    // parameters from which sizes and other values were computed when the class was read
    std::set<std::string> used;
    // connector only
    std::string potential;
    std::string flow;
    // record: variables holds the fields
    bool record = false;
    // function: its arguments, and the result in them, written "%name"
    bool function = false;
    std::vector<std::string> arguments;
    Expr result = Expr::integer(0);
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
        std::optional<Checked<std::vector<Class>>> decided;
        return try_repeat([&] { return !decided && peek().kind != Token::Kind::end; }, [&]() -> Checked<void> {
            return a_class().and_then([&](auto one) -> Checked<void> {
                if (std::ranges::contains(out, one.name, &Class::name)) {
                    decided = wrong(one.line, "a second class named " + one.name);
                    return {};
                }
                out.push_back(one);
                done_.push_back(std::move(one));
                return {};
            });
        }).and_then([&]() -> Checked<std::vector<Class>> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(out);
        });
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
        std::optional<Checked<Expr>> decided;
        return try_repeat([&] { return !decided && (out && (peek().word == "*" || peek().word == "/")); }, [&]() -> Checked<void> {
            if (++factors > kMaxDepth) {
                decided = outside(peek().line, "a product of this many factors");
                return {};
            }
            const bool divide = next().word == "/";
            return power(known, derivatives, depth).transform([&](const auto& more) { out = out->mul(divide ? Expr::power(more, Expr::integer(-1)) : more); });
        }).and_then([&]() -> Checked<Expr> {
            if (decided) {
                return *std::move(decided);
            }
            return std::move(out);
        });
    }
    auto power(const std::set<std::string>& known, bool derivatives, int depth) -> Checked<Expr> {
        auto base = primary(known, derivatives, depth);
        if (!base || !accept("^")) {
            return base;
        }
        return primary(known, derivatives, depth).and_then([&](const auto& exponent) -> Checked<Expr> { return Expr::power(*base, exponent); });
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
            return sum(known, derivatives, depth + 1).and_then([&](auto inner) -> Checked<Expr> { return expect(")").transform([&] { return inner; }); });
        }
        if (t.kind != Token::Kind::name) {
            return wrong(t.line, "expected an expression and found '" + t.word + "'");
        }
        if (t.word == "time") {
            if (in_function_) {
                return outside(t.line, "time in a function, which sees only its inputs");
            }
            return time_symbol();
        }
        const auto loop = std::ranges::find(loops_, t.word, [](const auto& l) { return l.first; });
        if (loop != loops_.end()) {
            return Expr::integer(loop->second);
        }
        if (t.word == "der") {
            if (!derivatives) {
                return outside(t.line, "der here");
            }
            return expect("(").and_then([&]() -> Checked<Expr> {
                const Token& word = next();
                const std::size_t line = word.line;
                return element(word.word).and_then([&](const std::string& name) -> Checked<Expr> {
                    if (!known.contains(name)) {
                        return outside(line, "der of anything but a variable");
                    }
                    return expect(")").transform([&] { return der(Expr::symbol(name)); });
                });
            });
        }
        if (kFunctions.contains(t.word)) {
            return expect("(").and_then([&]() -> Checked<Expr> {
                return sum(known, derivatives, depth + 1).and_then([&](const auto& inner) -> Checked<Expr> {
                    return expect(")").transform(
                        [&] { return Expr::apply(t.word, {inner}); });
                });
            });
        }
        if (kReserved.contains(t.word)) {
            return outside(t.line, t.word);
        }
        if (peek().word == "(") {
            return call(t, known, derivatives, depth);
        }
        if (peek().word == ".") {
            return outside(t.line, "the name " + t.word + peek().word + " in an expression");
        }
        return element(t.word).and_then([&](const std::string& name) -> Checked<Expr> {
            if (!known.contains(name)) {
                return wrong(t.line, name + " is not declared");
            }
            if (computing_ > 0) {
                used_.insert(name);
            }
            return Expr::symbol(name);
        });
    }

    // A call of a function of the source: its result with the arguments put in.
    auto call(const Token& t, const std::set<std::string>& known, bool derivatives, int depth)
        -> Checked<Expr> {
        const auto f = std::ranges::find(done_, t.word, &Class::name);
        if (f == done_.end() || !f->function) {
            return outside(t.line, "a call of " + t.word +
                                       ", which is not a function defined before this");
        }
        next();
        std::vector<Expr> given;
        const auto branch = [&]() -> Checked<void> {
            if (!accept(")")) {
                bool more = true;
                return try_repeat([&] { return more; }, [&]() -> Checked<void> {
                    return sum(known, derivatives, depth + 1).transform([&](const auto& one) {
                        given.push_back(one);
                        more = accept(",");
                    });
                }).and_then([&] { return expect(")"); });
            }
            return {};
        };
        return branch().and_then([&]() -> Checked<Expr> {
            if (given.size() != f->arguments.size()) {
                return wrong(t.line, std::format("{} takes {} arguments", t.word,
                                                 f->arguments.size()));
            }
            Expr out = f->result;
            auto value = given.begin();
            for (const std::string& argument : f->arguments) {
                out = substitute(out, Expr::symbol("%" + argument), *value++);
                if (out.size() > kMaxTerms) {
                    return outside(t.line, "functions that make an expression this large");
                }
            }
            return std::move(out);
        });
    }

    // A whole number from numbers, parameters, constants and loop variables.
    auto whole(int low, int high) -> Checked<int> {
        const std::size_t line = peek().line;
        std::set<std::string> known;
        for (const auto& [n, v] : constants_) {
            known.insert(n);
        }
        ++computing_;
        auto e = sum(known, false, ++indexing_);
        --indexing_;
        --computing_;
        return e.and_then([&](const auto& e) -> Checked<int> {
            Expr with = e;
            for (const auto& [n, v] : constants_) {
                with = substitute(with, Expr::symbol(n), Expr::real(v));
            }
            const auto v = eval_double(with, {});
            if (!v || !(*v >= low && *v <= high) || std::floor(*v) != *v) {
                return wrong(line, std::format("expected a whole number in [{}, {}]", low, high));
            }
            return static_cast<int>(*v);
        });
    }

    // The name, or the element of it that a subscript says.
    auto element(const std::string& name) -> Checked<std::string> {
        if (!accept("[")) {
            return name;
        }
        return whole(1, kMaxElements).and_then([&](int k) {
            return expect("]").transform([&] { return std::format("{}[{}]", name, k); });
        });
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
        ++computing_;
        auto e = sum(known, false, 0);
        --computing_;
        return e.and_then([&](const auto& e) -> Checked<double> {
            Expr with = e;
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
        });
    }

    // --- Declarations ------------------------------------------------------------------------

    auto taken(const Class& c, const std::string& name) const -> bool {
        const auto has = [&](const std::vector<Real>& list) {
            return std::ranges::contains(list, name, &Real::name);
        };
        return has(c.variables) || has(c.inputs) || has(c.outputs) ||
               std::ranges::contains(c.arrays, name) || std::ranges::contains(c.records, name) ||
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

    // step, and once more after each comma.
    auto separated(auto step) -> Checked<void> {
        bool more = true;
        return try_repeat([&] { return more; }, [&] { return step().transform([&] { more = accept(","); }); });
    }

    // ( start = ..., fixed = ..., unit = ... ) of a variable, or of each element of an array,
    // whose start may also be given as { ... }.
    auto modifiers(const Class& c, std::vector<Real>& out, bool array) -> Checked<void> {
        if (!accept("(")) {
            return {};
        }
        return separated([&] {
            const bool each = accept("each");
            const Token& key = next();
            return expect("=").and_then([&] { return modifier(c, out, array, each, key); });
        }).and_then([&] { return expect(")"); });
    }
    auto modifier(const Class& c, std::vector<Real>& out, bool array, bool each, const Token& key) -> Checked<void> {
        if (key.word == "start" && array && !each) {
            return list_of(c, out.size(), key.line).transform([&](const std::vector<double>& values) {
                auto value = values.begin();
                for (Real& r : out) {
                    r.start = *value++;
                }
            });
        }
        if (each != array) {
            return wrong(key.line, array ? "each is needed for all elements of an array"
                                         : "each on a variable that is not an array");
        }
        if (key.word == "start") {
            return value_of(c).transform([&](double v) {
                for (Real& r : out) {
                    r.start = v;
                }
            });
        }
        if (key.word == "fixed" && (peek().word == "true" || peek().word == "false")) {
            const bool fixed = next().word == "true";
            for (Real& r : out) {
                r.fixed = fixed;
            }
            return {};
        }
        if (key.word == "unit" && peek().kind == Token::Kind::text) {
            next();
            return {};
        }
        return outside(key.line, "the modification " + key.word);
    }

    // { a, b, c } of the given length.
    auto list_of(const Class& c, std::size_t length, std::size_t line)
        -> Checked<std::vector<double>> {
        return expect("{").and_then([&]() -> Checked<std::vector<double>> {
            std::vector<double> out;
            return separated([&] {
                return value_of(c).transform([&](double v) { out.push_back(v); });
            }).and_then([&] {
                return expect("}").and_then([&]() -> Checked<std::vector<double>> {
                    if (out.size() != length) {
                        return wrong(line, std::format("{} values are needed", length));
                    }
                    return std::move(out);
                });
            });
        });
    }

    // [n] after a name being declared: the names of the elements, or the name itself.
    auto elements(Class& c, const std::string& name) -> Checked<std::vector<std::string>> {
        if (!accept("[")) {
            return std::vector<std::string>{name};
        }
        return whole(1, kMaxElements)
            .and_then([&](int n) {
                return expect("]").transform([&] {
                    c.arrays.push_back(name);
                    std::vector<std::string> out;
                    for (int k = 1; k <= n; ++k) {
                        out.push_back(std::format("{}[{}]", name, k));
                    }
                    return out;
                });
            });
    }

    // `Real x(...), y[3];` into the list.
    auto reals(Class& c, std::vector<Real>& into) -> Checked<void> {
        return separated([&] {
            const std::size_t line = peek().line;
            return declared(c).and_then([&](const std::string& name) {
                return elements(c, name).and_then([&](const std::vector<std::string>& names) {
                    std::vector<Real> made;
                    for (const std::string& one : names) {
                        made.push_back({.name = one, .start = {}, .fixed = false, .line = line});
                    }
                    return modifiers(c, made, names.front() != name).transform([&] {
                        skip_text();
                        into.append_range(made);
                    });
                });
            });
        }).and_then([&] { return tail(); });
    }

    auto parameter(Class& c, bool constant) -> Checked<void> {
        if (!expect("Real")) {
            return outside(peek().line, "a parameter of type " + peek().word);
        }
        return separated([&] {
            const std::size_t line = peek().line;
            return declared(c).and_then([&](const std::string& name) {
                return elements(c, name).and_then([&](const std::vector<std::string>& names) {
                    return values_of(c, name, names, constant, line).transform([&](const std::vector<std::optional<double>>& values) {
                        skip_text();
                        auto value = values.begin();
                        for (const std::string& one : names) {
                            if (*value) {
                                constants_.emplace_back(one, **value);
                            }
                            c.parameters.emplace_back(one, *value++);
                        }
                    });
                });
            });
        }).and_then([&] { return tail(); });
    }
    // The values of a parameter or of the elements of an array of parameters, as far as they are given.
    auto values_of(const Class& c, const std::string& name, const std::vector<std::string>& names, bool constant, std::size_t line)
        -> Checked<std::vector<std::optional<double>>> {
        using Values = std::vector<std::optional<double>>;
        if (peek().word == "(") {
            return outside(line, "a modification of a parameter");
        }
        if (!accept("=")) {
            return constant ? Checked<Values>{wrong(line, "a constant without a value")} : Values(names.size());
        }
        if (names.front() == name) {
            return value_of(c).transform([](double v) { return Values{v}; });
        }
        return list_of(c, names.size(), line).transform([](const std::vector<double>& all) { return Values(all.begin(), all.end()); });
    }

    // `R r, s;` of a record R: its fields become variables of the class.
    auto record_instances(Class& c, const Class& type) -> Checked<void> {
        return separated([&] {
            return declared(c).and_then([&](const std::string& name) -> Checked<void> {
                if (peek().word == "(" || peek().word == "[") {
                    return outside(peek().line, "a modification or an array of a record");
                }
                skip_text();
                c.records.push_back(name);
                for (Real field : type.variables) {
                    field.name = name + "." + field.name;
                    c.variables.push_back(std::move(field));
                }
                return {};
            });
        }).and_then([&] { return tail(); });
    }

    // ( r = 2, c = 3 ) of a component.
    auto changes_of(const Class& c, Instance& out) -> Checked<void> {
        if (!accept("(")) {
            return {};
        }
        return separated([&]() -> Checked<void> {
            const Token& key = next();
            if (key.kind != Token::Kind::name) {
                return wrong(key.line, "expected a parameter name");
            }
            if (peek().word != "=") {
                return outside(key.line, "a modification of " + key.word);
            }
            next();
            return value_of(c).transform([&](double v) { out.changes.emplace_back(key.word, v); });
        }).and_then([&] { return expect(")"); });
    }

    auto instances(Class& c, const std::string& type, std::size_t type_line) -> Checked<void> {
        return separated([&] {
            return declared(c).and_then([&](const std::string& name) {
                Instance out{.name = name, .type = type, .changes = {}, .line = type_line};
                return changes_of(c, out).transform([&] {
                    skip_text();
                    c.instances.push_back(std::move(out));
                });
            });
        }).and_then([&] { return tail(); });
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
            return expect("Real").and_then([&] { return reals(c, t.word == "input" ? c.inputs : c.outputs); });
        }
        if (t.kind != Token::Kind::name || kReserved.contains(t.word)) {
            return outside(t.line, t.word);
        }
        if (peek().word == "." || peek().word == "[") {
            return outside(t.line, "the type " + t.word + peek().word);
        }
        const auto type = std::ranges::find(done_, t.word, &Class::name);
        if (type != done_.end() && type->record) {
            return record_instances(c, *type);
        }
        if (type != done_.end() && type->function) {
            return wrong(t.line, t.word + " is a function and not a type");
        }
        return instances(c, t.word, t.line);
    }

    // step up to `end`.
    auto until_end(auto step) -> Checked<void> {
        return try_repeat([&] { return !accept("end"); }, step);
    }

    auto connector_body(Class& c) -> Checked<void> {
        return until_end([&]() -> Checked<void> {
            const bool flow = accept("flow");
            if (!accept("Real")) {
                return outside(peek().line, "'" + peek().word + "' in a connector");
            }
            return fresh().and_then([&](const std::string& name) -> Checked<void> {
                std::string& into = flow ? c.flow : c.potential;
                if (!into.empty() || name == c.flow || name == c.potential) {
                    return outside(c.line,
                                   "a connector with other than one Real and one flow Real");
                }
                into = name;
                return tail();
            });
        }).and_then([&]() -> Checked<void> {
            if (c.flow.empty() || c.potential.empty()) {
                return outside(c.line, "a connector with other than one Real and one flow Real");
            }
            return {};
        });
    }

    auto record_body(Class& c) -> Checked<void> {
        return until_end([&]() -> Checked<void> {
            if (!accept("Real")) {
                return outside(peek().line, "'" + peek().word + "' in a record");
            }
            return reals(c, c.variables).and_then([&]() -> Checked<void> {
                if (!c.arrays.empty()) {
                    return outside(c.line, "an array in a record");
                }
                return {};
            });
        }).and_then([&]() -> Checked<void> {
            if (c.variables.empty()) {
                return wrong(c.line, "a record without a field");
            }
            return {};
        });
    }

    // input Real a; output Real y; [protected Real t;] algorithm y := expression; end. The
    // result is the one output as an expression in the inputs: nothing else can be reached, so a
    // function cannot have an effect.
    auto function_body(Class& c) -> Checked<void> {
        std::vector<std::string> outputs;
        std::vector<std::string> locals;
        bool hidden = false;
        return try_repeat([&] { return !accept("algorithm"); }, [&]() -> Checked<void> {
            const Token t = next();
            if (t.word == "protected") {
                hidden = true;
                return {};
            }
            const bool in = t.word == "input";
            const bool out = t.word == "output";
            if ((in || out) == hidden || (hidden ? t.word != "Real" : !(in || out))) {
                return outside(t.line, "'" + t.word + "' here in a function");
            }
            std::vector<std::string>& into = in ? c.arguments : out ? outputs : locals;
            return (hidden ? Checked<void>{} : expect("Real")).and_then([&] {
                return separated([&] {
                    return declared(c).and_then([&](const std::string& name) -> Checked<void> {
                        if (peek().word == "[" || peek().word == "(" || peek().word == "=") {
                            return outside(t.line, "an array, a modification or a default in a function");
                        }
                        skip_text();
                        c.variables.push_back({.name = name, .start = {}, .fixed = false});
                        into.push_back(name);
                        return {};
                    });
                });
            }).and_then([&] { return tail(); });
        }).and_then([&]() -> Checked<void> {
            if (outputs.size() != 1) {
                return outside(c.line, "a function with other than one output");
            }
            return statements(c, outputs.front(), locals);
        });
    }

    // y := expression; of a function, up to its `end`.
    auto statements(Class& c, const std::string& output, const std::vector<std::string>& locals) -> Checked<void> {
        // What each assigned name holds, in the arguments written "%name".
        std::vector<std::pair<std::string, Expr>> held;
        std::set<std::string> known(c.arguments.begin(), c.arguments.end());
        std::size_t count = 0;
        return until_end([&]() -> Checked<void> {
            const Token t = next();
            if (t.word != output && !std::ranges::contains(locals, t.word)) {
                return outside(t.line, "'" + t.word + "' as a statement of a function");
            }
            if (++count > kMaxStatements) {
                return outside(t.line, "a function this long");
            }
            return expect(":").and_then([&] { return expect("="); }).and_then([&] { return sum(known, false, 0); }).and_then([&](Expr with) -> Checked<void> {
                for (const std::string& a : c.arguments) {
                    with = substitute(with, Expr::symbol(a), Expr::symbol("%" + a));
                }
                for (const auto& [n, v] : held) {
                    with = substitute(with, Expr::symbol(n), v);
                    if (with.size() > kMaxTerms) {
                        return outside(t.line, "a function whose result is this large");
                    }
                }
                const auto before = std::ranges::find(held, t.word, [](const auto& h) {
                    return h.first;
                });
                if (before == held.end()) {
                    held.emplace_back(t.word, with);
                } else {
                    before->second = with;
                }
                known.insert(t.word);
                return tail();
            });
        }).and_then([&]() -> Checked<void> {
            const auto result = std::ranges::find(held, output, [](const auto& h) {
                return h.first;
            });
            if (result == held.end()) {
                return wrong(c.line, "the output " + output + " is not assigned");
            }
            c.result = result->second;
            c.variables.clear();
            return {};
        });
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
        return expect("(").and_then([&] { return reference(); }).and_then([&](const auto& one) -> Checked<void> {
            return expect(",").and_then([&] { return reference(); }).and_then([&](const auto& two) -> Checked<void> {
                c.connections.emplace_back(one, two);
                c.connection_lines.push_back(line);
                return expect(")").and_then([&] { return tail(); });
            });
        });
    }

    // Potential and flow of each pin are used in equations as pin.member: written p.v.
    auto equation(Class& c, const std::set<std::string>& known) -> Checked<void> {
        return sum(known, true, 0).and_then([&](const auto& left) -> Checked<void> {
            return expect("=").and_then([&] { return sum(known, true, 0); }).and_then([&](const auto& right) -> Checked<void> {
                c.equations.push_back(left.add(Expr::integer(-1).mul(right)));
                return tail();
            });
        });
    }

    // In a component model, `p.v` for a connector p is one name in equations. connect is left
    // as it is.
    auto join_pin_names(const Class& c) -> void {
        bool connecting = false;
        for (std::size_t k = at_; k + 2 < list_.size() && !closes(k); ++k) {
            const Token& a = list_.at(k);
            connecting = (connecting || a.word == "connect") && a.word != ";";
            if (!connecting && a.kind == Token::Kind::name && list_.at(k + 1).word == "." &&
                list_.at(k + 2).kind == Token::Kind::name &&
                (std::ranges::contains(c.instances, a.word, &Instance::name) ||
                 std::ranges::contains(c.records, a.word))) {
                list_.at(k).word = a.word + "." + list_.at(k + 2).word;
                const auto after = std::ranges::next(list_.begin(), static_cast<long>(k) + 1);
                list_.erase(after, std::ranges::next(after, 2));
            }
        }
    }

    // Whether the token at k is the end of the class, not of a loop.
    [[nodiscard]] auto closes(std::size_t k) const -> bool {
        const auto after = std::min(k + 1, list_.size() - 1);
        return list_.at(k).word == "end" && list_.at(after).word != "for";
    }

    auto a_class() -> Checked<Class> {
        Class c;
        const Token t = next();
        if (t.word != "model" && t.word != "connector" && t.word != "record" &&
            t.word != "function") {
            return outside(t.line, t.word + " at the top");
        }
        c.connector = t.word == "connector";
        c.record = t.word == "record";
        c.function = t.word == "function";
        constants_.clear();
        in_function_ = c.function;
        used_.clear();
        c.line = t.line;
        return fresh().and_then([&](const auto& name) -> Checked<Class> {
            c.name = name;
            skip_text();
            const auto body = [&]() -> Checked<void> {
                if (c.connector) {
                    return connector_body(c);
                }
                if (c.record) {
                    return record_body(c);
                }
                if (c.function) {
                    return function_body(c);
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
                .transform([&] {
                    c.used = used_;
                    return std::move(c);
                });
        });
    }

    auto equations(Class& c) -> Checked<void> {
        join_pin_names(c);
        auto known = names_of(c);
        // Every "pin.member" that occurs is offered; which members exist is checked later.
        for (std::size_t k = at_; k < list_.size() && !closes(k); ++k) {
            if (list_.at(k).kind == Token::Kind::name && list_.at(k).word.contains('.') &&
                !known.contains(list_.at(k).word)) {
                known.insert(list_.at(k).word);
                c.dotted.insert(list_.at(k).word);
            }
        }
        while (peek().word != "end" && peek().word != "annotation") {
            if (auto done = statement(c, known, 0); !done) {
                return done;
            }
        }
        return {};
    }

    // An equation, a connect, or a loop over a range of equations.
    auto statement(Class& c, const std::set<std::string>& known, int depth) -> Checked<void> {
        if (peek().kind == Token::Kind::end) {
            return wrong(peek().line, "the model has no end");
        }
        if (++statements_ > kMaxStatements) {
            return outside(peek().line, "this many equations");
        }
        if (accept("for")) {
            return loop(c, known, depth);
        }
        return accept("connect") ? connect(c) : equation(c, known);
    }

    // for i in low:high loop ... end for; unrolled.
    auto loop(Class& c, const std::set<std::string>& known, int depth) -> Checked<void> {
        const std::size_t line = peek().line;
        if (depth > 3) {
            return outside(line, "loops nested this deeply");
        }
        const Token& variable = next();
        if (variable.kind != Token::Kind::name || kReserved.contains(variable.word) ||
            known.contains(variable.word)) {
            return wrong(line, "a loop needs a variable of its own");
        }
        const std::string name = variable.word;
        return expect("in").and_then([&] { return whole(1, kMaxElements); }).and_then([&](const auto& low) -> Checked<void> {
            return expect(":").and_then([&] { return whole(0, kMaxElements); }).and_then([&](const auto& high) -> Checked<void> {
                return expect("loop").and_then([&]() -> Checked<void> {
                    const std::size_t body = at_;
                    if (high < low) {
                        return outside(line, "a loop over an empty range");
                    }
                    for (int k = low; k <= high; ++k) {
                        at_ = body;
                        loops_.emplace_back(name, k);
                        Checked<void> done;
                        while (done && !(peek().word == "end")) {
                            done = statement(c, known, depth + 1);
                        }
                        loops_.pop_back();
                        if (!done) {
                            return std::move(done);
                        }
                    }
                    return expect("end")
                        .and_then([&] { return expect("for"); })
                        .and_then([&] { return expect(";"); });
                });
            });
        });
    }

    std::vector<Class> done_;  // the classes read so far
    std::vector<std::pair<std::string, double>> constants_;  // of the class being read
    std::vector<std::pair<std::string, int>> loops_;
    std::size_t statements_ = 0;
    int indexing_ = 0;
    std::set<std::string> used_;  // names that went into a computed size or value
    int computing_ = 0;
    bool in_function_ = false;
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
        if (c.used.contains(n)) {
            return outside(line, "a modification of " + n + ", from which " + c.name +
                                     " computes other values or sizes");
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
    const auto no_model = [](const Class& c) { return c.connector || c.record || c.function; };
    while (name.empty() && top != classes.begin() && no_model(*top)) {
        --top;
    }
    if (top == classes.end() || no_model(*top)) {
        return wrong(1, "there is no model " + std::string(name));
    }
    const std::string chosen = top->name;
    return sort_members(classes).and_then([&]() -> Checked<Model> {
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
        const auto own = [&]() -> Checked<void> {
            if (!main.variables.empty() || !main.equations.empty()) {
                return component_of(main, main.name, {}, classes, main.line).transform([&](auto made) { out.components.push_back(std::move(made)); });
            }
            const auto open = std::ranges::find_if(main.parameters, [](const auto& p) { return !p.second; });
            if (open != main.parameters.end()) {
                return wrong(main.line, "parameter " + open->first + " has no value");
            }
            return {};
        };
        const auto attach = [&](const Instance& i) -> Checked<void> {
            const Class& type = *std::ranges::find(classes, i.type, &Class::name);
            if (!type.instances.empty()) {
                return outside(i.line, "a component with components of its own");
            }
            if (!type.connections.empty()) {
                return outside(type.line, "connect in a model used as a component");
            }
            return component_of(type, i.name, i.changes, classes, i.line).transform([&](auto made) {
                out.components.push_back(std::move(made));
                for (const Member& m : type.pins) {
                    ends[i.name + "." + m.name] = {.kind = m.type};
                }
                for (const Real& r : type.inputs) {
                    ends[i.name + "." + r.name] = {.kind = "input"};
                }
                for (const Real& r : type.outputs) {
                    ends[i.name + "." + r.name] = {.kind = "output"};
                }
            });
        };
        return own().and_then([&] { return try_for_each(main.instances, attach); }).and_then([&]() -> Checked<Model> {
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
            return std::move(out);
        });
    });
}

}  // namespace

auto import_modelica(std::string_view source, std::string_view name) -> Checked<Model> {
    if (source.size() > kMaxSource) {
        return outside(1, "a source this long");
    }
    return tokens(source).and_then([&](auto list) -> Checked<Model> {
        return Parser(std::move(list)).classes().and_then([name](std::vector<Class> classes) {
            return assemble(std::move(classes), name);
        });
    });
}

}  // namespace nimblecas::sim
