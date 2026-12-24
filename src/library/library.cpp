// The implementation of nimblecas.library.
// @author Olumuyiwa Oluwasanmi

module nimblecas.library;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.reader;
import nimblecas.ratpoly;
import nimblecas.bigratpoly;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.dense_matrix;
import nimblecas.graphics;

namespace nimblecas {

namespace {

constexpr int kMaxDepth = 64;
constexpr std::size_t kMaxExpression = 20'000;  // characters
constexpr std::int64_t kMaxExponent = 10'000;   // of a decimal number such as 1e20

auto failure(MathError code, std::string message) -> std::unexpected<CallError> {
    return std::unexpected(CallError{code, std::move(message)});
}
auto is_digit(char c) -> bool { return c >= '0' && c <= '9'; }
auto is_name_char(char c) -> bool {
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || is_digit(c) || c == '_' || c == '.';
}
auto trim(std::string_view s) -> std::string_view {
    constexpr std::string_view space = " \t\r\n";
    const auto first = s.find_first_not_of(space);
    return first == std::string_view::npos ? std::string_view{}
                                           : s.substr(first, s.find_last_not_of(space) - first + 1);
}

// Follows brackets and quotes through a text.
class Scanner {
public:
    // Whether `c` is outside every bracket and quote. A closing bracket is; an opening one is not.
    auto outside(char c) -> bool {
        if (quoted_) {
            quoted_ = escaped_ || c != '"';
            escaped_ = !escaped_ && c == '\\';
            return false;
        }
        if (c == '"') {
            quoted_ = true;
            return false;
        }
        if (c == '(' || c == '[') {
            open_.push_back(c == '(' ? ')' : ']');
            deepest_ = std::max(deepest_, open_.size());
            return false;
        }
        if (c == ')' || c == ']') {
            broken_ = broken_ || open_.empty() || open_.back() != c;
            if (!open_.empty()) {
                open_.pop_back();
            }
        }
        return open_.empty();
    }
    [[nodiscard]] auto balanced() const -> bool { return !broken_ && !quoted_ && open_.empty(); }
    [[nodiscard]] auto deepest() const -> std::size_t { return deepest_; }

private:
    std::string open_;
    std::size_t deepest_{0};
    bool quoted_{false};
    bool escaped_{false};
    bool broken_{false};
};

// The parts between top-level commas; nullopt when brackets or quotes do not match. A blank text
// has no parts.
auto split_items(std::string_view text) -> std::optional<std::vector<std::string_view>> {
    std::vector<std::string_view> out;
    if (trim(text).empty()) {
        return out;
    }
    Scanner scan;
    std::size_t begin = 0;
    std::size_t end = 0;
    for (const char c : text) {
        if (scan.outside(c) && c == ',') {
            out.push_back(text.substr(begin, end - begin));
            begin = end + 1;
        }
        ++end;
    }
    out.push_back(text.substr(begin));
    return scan.balanced() ? std::optional{out} : std::nullopt;
}
// The inside of a text that is one bracket from its first to its last character.
auto inside(std::string_view text, char open) -> std::optional<std::string_view> {
    if (text.size() < 2 || text.front() != open) {
        return std::nullopt;
    }
    Scanner scan;
    std::size_t position = 0;
    for (const char c : text) {
        ++position;
        if (scan.outside(c)) {
            break;  // the first bracket has closed
        }
    }
    return scan.balanced() && position == text.size() ? std::optional{text.substr(1, text.size() - 2)} : std::nullopt;
}

auto unquote(std::string_view text) -> std::optional<std::string> {
    if (text.size() < 2 || text.front() != '"' || text.back() != '"') {
        return std::nullopt;
    }
    std::string out;
    bool escaped = false;
    for (const char c : text.substr(1, text.size() - 2)) {
        if (escaped) {
            if (c != 'n' && c != 't' && c != '"' && c != '\\') {
                return std::nullopt;
            }
            out.push_back(c == 'n' ? '\n' : c == 't' ? '\t' : c);
            escaped = false;
        } else if (c == '"') {
            return std::nullopt;
        } else if (c == '\\') {
            escaped = true;
        } else {
            out.push_back(c);
        }
    }
    return escaped ? std::nullopt : std::optional{out};
}
auto quote(std::string_view text) -> std::string {
    std::string out = "\"";
    for (const char c : text) {
        switch (c) {
            case '\n': out += "\\n"; break;
            case '\t': out += "\\t"; break;
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            default: out.push_back(c);
        }
    }
    return out + "\"";
}

// -12, 1.5, 2e-3, 7/3 as exact numbers.
auto read_number(std::string_view text) -> std::optional<BigRational> {
    const bool negative = text.starts_with('-');
    std::string_view rest = text.substr(negative ? 1 : 0);
    const auto take_digits = [&rest] {
        const auto count = static_cast<std::size_t>(
            std::ranges::distance(rest | std::views::take_while(is_digit)));
        const auto digits = rest.substr(0, count);
        rest.remove_prefix(count);
        return std::string{digits};
    };
    std::string digits = take_digits();
    std::int64_t exponent = 0;
    if (rest.starts_with('/')) {
        rest.remove_prefix(1);
        const std::string below = take_digits();
        if (digits.empty() || below.empty() || !rest.empty()) {
            return std::nullopt;
        }
        const auto value = BigRational::make(*BigInt::from_string(digits), *BigInt::from_string(below));
        return value ? std::optional{negative ? value->negate() : *value} : std::nullopt;
    }
    if (rest.starts_with('.')) {
        rest.remove_prefix(1);
        const std::string fraction = take_digits();
        if (fraction.empty()) {
            return std::nullopt;
        }
        exponent = -static_cast<std::int64_t>(fraction.size());
        digits += fraction;
    }
    if (digits.empty()) {
        return std::nullopt;
    }
    if (rest.starts_with('e') || rest.starts_with('E')) {
        rest.remove_prefix(1);
        if (rest.starts_with('+')) {
            rest.remove_prefix(1);
        }
        std::int64_t power = 0;
        const auto read = parse_number(rest, power);
        if (read.ec != std::errc{} || std::abs(power) > kMaxExponent) {
            return std::nullopt;
        }
        rest.remove_prefix(read.length);
        exponent += power;
    }
    if (!rest.empty()) {
        return std::nullopt;
    }
    const auto scale = BigRational::from_int(10).pow(exponent);
    if (!scale) {
        return std::nullopt;
    }
    const auto value = BigRational::from_bigint(*BigInt::from_string(digits)).multiply(*scale);
    return negative ? value.negate() : value;
}

auto read_expression(std::string_view text) -> CallResult<Expr> {
    if (text.size() > kMaxExpression) {
        return failure(MathError::syntax_error, std::format("an expression longer than {} characters", kMaxExpression));
    }
    Scanner scan;
    for (const char c : text) {
        static_cast<void>(scan.outside(c));
    }
    // The reader recurses at each bracket, sign and power.
    const auto signs = std::ranges::count_if(text, [](char c) { return c == '-' || c == '^'; });
    if (scan.deepest() > 4 * static_cast<std::size_t>(kMaxDepth) || signs > 4'000) {
        return failure(MathError::syntax_error, "an expression nested too deeply");
    }
    const auto e = parse(text);
    if (!e) {
        return failure(e.error(), std::format("cannot read \"{}\": {}", text.substr(0, 80), to_string_view(e.error())));
    }
    return *e;
}

// Every text except a list and a call.
auto read_simple(std::string_view text) -> std::optional<Value> {
    if (text == "true" || text == "false") {
        return Value{text == "true"};
    }
    if (auto s = unquote(text)) {
        return Value{std::move(*s)};
    }
    if (auto n = read_number(text)) {
        return Value{std::move(*n)};
    }
    return std::nullopt;
}

auto read_value(std::string_view source, int depth) -> CallResult<Value> {
    const auto text = trim(source);
    if (depth > kMaxDepth) {
        return failure(MathError::syntax_error, "lists nested too deeply");
    }
    if (auto simple = read_simple(text)) {
        return std::move(*simple);
    }
    if (const auto body = inside(text, '[')) {
        const auto items = split_items(*body);
        if (!items) {
            return failure(MathError::syntax_error, "brackets or quotes do not match");
        }
        List out;
        for (const auto item : *items) {
            auto value = read_value(item, depth + 1);
            if (!value) {
                return value;
            }
            out.push_back(std::move(*value));
        }
        return Value{std::move(out)};
    }
    return read_expression(text).transform([](const Expr& e) { return Conversion<Expr>::to(e); });
}

auto print_double(double x) -> std::string { return std::format("{}", x); }

}  // namespace

// --- Values ------------------------------------------------------------------

auto Value::operator==(const Value& other) const -> bool { return storage_ == other.storage_; }

auto Value::kind() const -> std::string_view {
    return std::visit(
        []<class T>(const T&) -> std::string_view {
            if constexpr (std::same_as<T, std::monostate>) {
                return "nothing";
            } else if constexpr (std::same_as<T, bool>) {
                return "true or false";
            } else if constexpr (std::same_as<T, BigRational>) {
                return "an exact number";
            } else if constexpr (std::same_as<T, double>) {
                return "a floating-point number";
            } else if constexpr (std::same_as<T, std::complex<double>>) {
                return "a complex number";
            } else if constexpr (std::same_as<T, std::string>) {
                return "text";
            } else if constexpr (std::same_as<T, Graphic>) {
                return "a graphic";
            } else if constexpr (std::same_as<T, Expr>) {
                return "an expression";
            } else if constexpr (std::same_as<T, List>) {
                return "a list";
            } else {
                return "a record";
            }
        },
        storage_);
}

auto Value::to_string() const -> std::string {
    const auto joined = [](const auto& items, const auto& print) {
        std::string out;
        for (const auto& item : items) {
            out += (out.empty() ? "" : ", ") + print(item);
        }
        return out;
    };
    return std::visit(
        [&]<class T>(const T& x) -> std::string {
            if constexpr (std::same_as<T, std::monostate>) {
                return "nothing";
            } else if constexpr (std::same_as<T, bool>) {
                return x ? "true" : "false";
            } else if constexpr (std::same_as<T, double>) {
                return print_double(x);
            } else if constexpr (std::same_as<T, std::complex<double>>) {
                return std::format("{} {} {}i", print_double(x.real()), std::signbit(x.imag()) ? "-" : "+",
                                   print_double(std::abs(x.imag())));
            } else if constexpr (std::same_as<T, std::string>) {
                return quote(x);
            } else if constexpr (std::same_as<T, List>) {
                return "[" + joined(x, [](const Value& v) { return v.to_string(); }) + "]";
            } else if constexpr (std::same_as<T, Record>) {
                return "{" + joined(x, [](const Field& f) { return f.name + ": " + f.value.to_string(); }) + "}";
            } else if constexpr (std::same_as<T, Graphic>) {
                return x.scene ? std::format("graphic({}x{})", x.scene->width, x.scene->height) : "graphic()";
            } else {
                return x.to_string();
            }
        },
        storage_);
}

auto parse_value(std::string_view text) -> CallResult<Value> { return read_value(text, 0); }

// --- Conversion --------------------------------------------------------------

auto to_value(BigRational value) -> Value { return Value{std::move(value)}; }
auto exact_number(const Value& value) -> std::optional<BigRational> { return value.get<BigRational>(); }
auto as_double(const Value& value) -> std::optional<double> {
    if (const auto exact = exact_number(value)) {
        return exact->to_double();
    }
    return value.get<double>();
}

auto Conversion<std::string>::from(const Value& v) -> std::optional<std::string> {
    if (const auto e = v.get<Expr>(); e && std::holds_alternative<SymbolNode>(e->node().value)) {
        return std::get<SymbolNode>(e->node().value).name;
    }
    return v.get<std::string>();
}

auto Conversion<Rational>::from(const Value& v) -> std::optional<Rational> {
    const auto number = exact_number(v);
    if (!number) {
        return std::nullopt;
    }
    const auto num = Conversion<std::int64_t>::from(Conversion<BigInt>::to(number->numerator()));
    const auto den = Conversion<std::int64_t>::from(Conversion<BigInt>::to(number->denominator()));
    const auto out = num && den ? Rational::make(*num, *den) : make_error<Rational>(MathError::overflow);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Rational>::to(const Rational& x) -> Value {
    return to_value(BigRational::from_string(x.to_string()).value_or(BigRational{}));
}

auto as_expression(const Value& value) -> std::optional<Expr> {
    if (const auto e = value.get<Expr>()) {
        return e;
    }
    if (const auto x = value.get<double>()) {
        return Expr::real(*x);
    }
    const auto exact = exact_number(value);
    if (!exact) {
        return std::nullopt;
    }
    const auto num = Conversion<std::int64_t>::from(Conversion<BigInt>::to(exact->numerator()));
    const auto den = Conversion<std::int64_t>::from(Conversion<BigInt>::to(exact->denominator()));
    if (!num || !den) {
        return std::nullopt;
    }
    if (*den == 1) {
        return Expr::integer(*num);
    }
    const auto out = Expr::rational(*num, *den);
    return out ? std::optional{*out} : std::nullopt;
}
auto Conversion<Expr>::to(const Expr& x) -> Value {
    if (!std::holds_alternative<ConstantNode>(x.node().value)) {
        return Value{x};
    }
    return std::visit(
        []<class T>(const T& c) -> Value {
            if constexpr (std::same_as<T, double>) {
                return Value{c};
            } else if constexpr (std::same_as<T, std::int64_t>) {
                return Conversion<std::int64_t>::to(c);
            } else {
                const auto q = BigRational::make(BigInt::from_i64(c.first), BigInt::from_i64(c.second));
                return q ? to_value(*q) : Value{};
            }
        },
        std::get<ConstantNode>(x.node().value).value);
}

auto Conversion<std::complex<double>>::from(const Value& v) -> std::optional<std::complex<double>> {
    if (const auto z = v.get<std::complex<double>>()) {
        return z;
    }
    if (const auto x = as_double(v)) {
        return std::complex<double>{*x, 0.0};
    }
    const auto parts = Conversion<std::vector<double>>::from(v);
    return parts && parts->size() == 2 ? std::optional{std::complex<double>{parts->front(), parts->back()}}
                                       : std::nullopt;
}

auto Conversion<RationalPoly>::from(const Value& v) -> std::optional<RationalPoly> {
    return Conversion<std::vector<Rational>>::from(v).transform(
        [](auto c) { return RationalPoly::from_coeffs(std::move(c)); });
}
auto Conversion<RationalPoly>::to(const RationalPoly& x) -> Value {
    return Conversion<std::vector<Rational>>::to(x.coefficients() | std::ranges::to<std::vector>());
}
auto Conversion<BigRationalPoly>::from(const Value& v) -> std::optional<BigRationalPoly> {
    return Conversion<std::vector<BigRational>>::from(v).transform(
        [](auto c) { return BigRationalPoly::from_coeffs(std::move(c)); });
}
auto Conversion<BigRationalPoly>::to(const BigRationalPoly& x) -> Value {
    return Conversion<std::vector<BigRational>>::to(x.coefficients() | std::ranges::to<std::vector>());
}

namespace {
template <class Entry, class M>
auto matrix_from(const Value& v) -> std::optional<M> {
    auto rows = Conversion<std::vector<std::vector<Entry>>>::from(v);
    auto out = rows ? M::from_rows(std::move(*rows)) : make_error<M>(MathError::domain_error);
    return out ? std::optional{std::move(*out)} : std::nullopt;
}
template <class Entry, class M>
auto matrix_to(const M& x) -> Value {
    std::vector<std::vector<Entry>> rows;
    for (const std::size_t i : std::views::iota(std::size_t{0}, x.rows())) {
        rows.push_back(std::views::iota(std::size_t{0}, x.cols()) |
                       std::views::transform([&](std::size_t j) { return x.at(i, j); }) |
                       std::ranges::to<std::vector>());
    }
    return Conversion<std::vector<std::vector<Entry>>>::to(rows);
}
}  // namespace
auto Conversion<Matrix>::from(const Value& v) -> std::optional<Matrix> { return matrix_from<Rational, Matrix>(v); }
auto Conversion<Matrix>::to(const Matrix& x) -> Value { return matrix_to<Rational>(x); }
auto Conversion<BigMatrix>::from(const Value& v) -> std::optional<BigMatrix> {
    return matrix_from<BigRational, BigMatrix>(v);
}
auto Conversion<BigMatrix>::to(const BigMatrix& x) -> Value { return matrix_to<BigRational>(x); }
auto Conversion<RealMatrix>::from(const Value& v) -> std::optional<RealMatrix> { return matrix_from<double, RealMatrix>(v); }
auto Conversion<RealMatrix>::to(const RealMatrix& x) -> Value { return matrix_to<double>(x); }
auto Conversion<DenseMatrix>::from(const Value& v) -> std::optional<DenseMatrix> { return matrix_from<std::complex<double>, DenseMatrix>(v); }
auto Conversion<DenseMatrix>::to(const DenseMatrix& x) -> Value { return matrix_to<std::complex<double>>(x); }

// --- The library -------------------------------------------------------------

auto Library::insert(LibraryFunction function) -> void {
    const std::size_t position = functions_.size();
    index_[function.name].push_back(position);
    index_[function.module_name + "." + function.name].push_back(position);
    functions_.push_back(std::move(function));
    static std::atomic<std::uint64_t> revisions{0};
    revision_ = revisions.fetch_add(1) + 1;
}
auto Library::candidates(std::string_view name) const -> std::span<const std::size_t> {
    const auto found = index_.find(name);
    return found == index_.end() ? std::span<const std::size_t>{} : std::span{found->second};
}
auto Library::contains(std::string_view name) const -> bool { return !candidates(name).empty(); }

auto Library::call(std::string_view name, std::span<const Value> arguments) const -> CallResult<Value> {
    const auto unfit = [](std::string message) {
        return std::unexpected(CallError{MathError::domain_error, std::move(message), true});
    };
    const auto found = candidates(name);
    if (found.empty()) {
        return unfit(std::format("there is no function {}", name));
    }
    std::set<std::string_view> owners;
    for (const std::size_t i : found) {
        owners.insert(functions_.at(i).module_name);
    }
    if (owners.size() > 1) {
        std::string list;
        for (const auto owner : owners) {
            list += std::format("{}{}.{}", list.empty() ? "" : ", ", owner, name);
        }
        return unfit(std::format("{} is in several modules: write one of {}", name, list));
    }
    std::string problems;
    for (const std::size_t i : found) {
        auto result = functions_.at(i).invoke(arguments);
        if (result) {
            return result;
        }
        if (!result.error().unfit) {
            result.error().message = std::format("{}: {}", name, result.error().message);
            return result;
        }
        problems += (problems.empty() ? "" : "; or ") + result.error().message;
    }
    return unfit(std::format("{}: {}", name, problems));
}

auto Library::evaluate(std::string_view text) const -> CallResult<Value> { return evaluate_text(text, 0, {}); }
auto Library::evaluate(std::string_view text, const Names& names) const -> CallResult<Value> {
    return evaluate_text(text, 0, names);
}

auto Library::evaluate_text(std::string_view source, int depth, const Names& names) const -> CallResult<Value> {
    const auto text = trim(source);
    if (depth > kMaxDepth) {
        return failure(MathError::syntax_error, "nested too deeply");
    }
    if (const auto bound = names.find(text); bound != names.end()) {
        return bound->second;
    }
    if (auto simple = read_simple(text)) {
        return std::move(*simple);
    }
    const auto evaluated = [&](std::string_view body) -> CallResult<List> {
        const auto items = split_items(body);
        if (!items) {
            return failure(MathError::syntax_error, "brackets or quotes do not match");
        }
        List out;
        for (const auto item : *items) {
            auto value = evaluate_text(item, depth + 1, names);
            if (!value) {
                return std::unexpected(value.error());
            }
            out.push_back(std::move(*value));
        }
        return out;
    };
    if (const auto body = inside(text, '[')) {
        return evaluated(*body).transform([](List items) { return Value{std::move(items)}; });
    }
    const auto name = text.substr(0, static_cast<std::size_t>(std::ranges::distance(
                                         text | std::views::take_while(is_name_char))));
    const auto body = inside(text.substr(name.size()), '(');
    if (!name.empty() && body && (contains(name) || name.contains('.'))) {
        const auto arguments = evaluated(*body);
        if (!arguments) {
            return std::unexpected(arguments.error());
        }
        auto result = call(name, *arguments);
        const bool symbolic = std::ranges::any_of(*arguments, [](const Value& v) { return v.get<Expr>().has_value(); });
        if (result || !result.error().unfit || !symbolic || name.contains('.')) {
            return result;
        }
        // f(x) with a symbol where a number is needed: an expression.
        std::vector<Expr> parts;
        for (const Value& argument : *arguments) {
            const auto part = as_expression(argument);
            if (!part) {
                return result;
            }
            parts.push_back(*part);
        }
        return Value{Expr::apply(std::string{name}, std::move(parts))};
    }
    return read_expression(text).and_then([&](const Expr& e) { return evaluate_expression(e, names); });
}

auto Library::evaluate_expression(const Expr& e, const Names& names) const -> CallResult<Value> {
    // The tree with every call and every bound name replaced.
    const auto rebuilt = [this, &names](const std::vector<Expr>& parts) -> CallResult<std::vector<Expr>> {
        std::vector<Expr> out;
        for (const Expr& part : parts) {
            const auto value = evaluate_expression(part, names);
            if (!value) {
                return std::unexpected(value.error());
            }
            const auto one = as_expression(*value);
            if (!one && !value->get<BigRational>()) {
                return failure(MathError::domain_error,
                               std::format("{} cannot be part of an expression", value->kind()));
            }
            if (!one) {
                return failure(MathError::overflow,
                               std::format("{} cannot be part of an expression", value->to_string().substr(0, 80)));
            }
            out.push_back(*one);
        }
        return out;
    };
    const auto finish = [](const Expr& whole) -> CallResult<Value> {
        const auto simple = simplify(whole);
        if (!simple) {
            return failure(simple.error(), std::string{to_string_view(simple.error())});
        }
        return Conversion<Expr>::to(*simple);
    };
    return std::visit(
        [&]<class T>(const T& node) -> CallResult<Value> {
            if constexpr (std::same_as<T, AddNode>) {
                return rebuilt(node.terms).and_then([&](auto parts) { return finish(Expr::sum(std::move(parts))); });
            } else if constexpr (std::same_as<T, MulNode>) {
                return rebuilt(node.factors).and_then([&](auto parts) {
                    return finish(Expr::product(std::move(parts)));
                });
            } else if constexpr (std::same_as<T, PowerNode>) {
                return rebuilt({node.base, node.exponent}).and_then([&](const auto& parts) {
                    return finish(Expr::power(parts.front(), parts.back()));
                });
            } else if constexpr (std::same_as<T, FunctionNode>) {
                // The arguments stay values, so that a call can be given a bound list or graphic.
                List arguments;
                for (const Expr& argument : node.args) {
                    auto value = evaluate_expression(argument, names);
                    if (!value) {
                        return value;
                    }
                    arguments.push_back(std::move(*value));
                }
                auto result = call(node.name, arguments);
                if (result || !result.error().unfit) {
                    return result;
                }
                std::vector<Expr> parts;
                for (const Value& argument : arguments) {
                    const auto part = as_expression(argument);
                    if (!part) {
                        return result;
                    }
                    parts.push_back(*part);
                }
                return finish(Expr::apply(node.name, std::move(parts)));
            } else if constexpr (std::same_as<T, SymbolNode>) {
                const auto bound = names.find(node.name);
                return bound != names.end() ? bound->second : Conversion<Expr>::to(e);
            } else {
                return Conversion<Expr>::to(e);
            }
        },
        e.node().value);
}

}  // namespace nimblecas
