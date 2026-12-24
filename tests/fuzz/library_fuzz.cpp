// Fuzz tests for nimblecas.library (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.library;
import nimblecas.library.bigmatrix;
import nimblecas.library.bigrational;
import nimblecas.library.bigratpoly;
import nimblecas.library.symbolic;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.bigratpoly;
import nimblecas.fuzz_exact.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// A value of the kinds that text can express, nested up to `depth`.
auto draw(fuzz::Source& source, int depth) -> Value {
    switch (fuzz::integers(0, depth > 0 ? 4 : 3).draw(source)) {
        case 0: return Value{fuzz::integers(0, 1).draw(source) == 1};
        case 1: return Value{fuzz::big_rationals(30).draw(source)};
        case 2: return Value{fuzz::Arbitrary<std::string>::make().draw(source)};
        case 3: return Value{Expr::symbol("x").mul(Expr::symbol("y"))};
        default: {
            List items;
            const auto size = fuzz::integers(0, 4).draw(source);
            while (std::ranges::ssize(items) < size) {
                items.push_back(draw(source, depth - 1));
            }
            return Value{std::move(items)};
        }
    }
}
// Printing and reading give the value back, and evaluating it changes nothing.
auto round_trip(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const Value value = draw(source, 3);
    const auto text = value.to_string();
    const auto read = parse_value(text);
    if (!read || !(*read == value)) {
        return "reads back as " + (read ? read->to_string() : read.error().message) + " from " + text;
    }
    const auto evaluated = Library{}.evaluate(text);
    return holds(evaluated && evaluated->to_string() == Library{}.evaluate(evaluated->to_string())->to_string() &&
                     evaluated->kind() == value.kind(),
                 "evaluate");
}
// Any text is read or refused with a message, by both.
auto any_text(const std::string& text) -> fuzz::Verdict {
    const auto value = parse_value(text);
    const auto result = Library{}.evaluate(text);
    return holds((value || !value.error().message.empty()) && (result || !result.error().message.empty()),
                 "an error without a message");
}
// Text made of the characters that have a meaning.
auto dense_text(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    constexpr std::string_view alphabet = "[](),\"\\.-+*/^e019x ";
    std::string text;
    const auto length = fuzz::integers(0, 30).draw(source);
    while (std::ranges::ssize(text) < length) {
        text.push_back(*std::ranges::next(alphabet.begin(),
                                          fuzz::integers(0, std::ranges::ssize(alphabet) - 1).draw(source)));
    }
    return any_text(text);
}

template <class T>
auto converts(const T& x) -> bool {
    const auto back = Conversion<T>::from(Conversion<T>::to(x));
    if constexpr (requires { x == *back; }) {
        return back && x == *back;
    } else {
        return back && back->is_equal(x);
    }
}
auto numbers(const BigRational& q, std::int64_t n, std::uint64_t u, double x) -> fuzz::Verdict {
    if (!converts(q) || !converts(q.numerator()) || !converts(n) || !converts(u) || (x == x && !converts(x))) {
        return "a number is changed";
    }
    if (as_double(Value{q}) != q.to_double() || exact_number(Value{x}) || exact_number(to_value(q)) != q) {
        return "as_double or exact_number";
    }
    if (Value{q}.get<BigRational>() != q || Value{q}.get<double>() || Value{q}.holds() != ValueKind::exact) {
        return "get or holds";
    }
    if (integer_digits(integer_value(n)) != std::to_string(n) || integer_digits(natural_value(u)) != std::to_string(u) ||
        integer_digits(Value{q}).has_value() != q.is_integer() || integer_digits(Value{x})) {
        return "the digits of an integer";
    }
    // An integer converts exactly when it is in the range of the type.
    const auto small = Conversion<std::int8_t>::from(Conversion<std::int64_t>::to(n));
    const bool fits = n >= -128 && n <= 127;
    return holds(small.has_value() == fits && (!fits || *small == n) &&
                     Conversion<std::uint64_t>::from(Conversion<std::int64_t>::to(n)).has_value() == (n >= 0),
                 "the range of an integer type");
}
auto containers(const BigRationalPoly& p, const std::vector<double>& v, const BigRational& q) -> fuzz::Verdict {
    const auto m = BigMatrix::from_rows({{q, q.negate()}, {p.coefficient(0), p.coefficient(1)}});
    if (!m) { return "from_rows gives an error"; }
    const auto back = Conversion<BigMatrix>::from(Conversion<BigMatrix>::to(*m));
    const bool finite = std::ranges::all_of(v, [](double x) { return x == x; });
    return holds(converts(p) && (!finite || converts(v)) && back && back->to_string() == m->to_string(),
                 "a polynomial, a list or a matrix is changed");
}
auto expression(const Expr& e) -> fuzz::Verdict {
    const auto back = as_expression(Conversion<Expr>::to(e));
    // A constant such as 2/1 comes back in lowest terms: the same number.
    const bool constant = std::holds_alternative<ConstantNode>(e.node().value);
    return holds(back && (constant ? Conversion<Expr>::to(*back) == Conversion<Expr>::to(e)
                                   : back->to_string() == e.to_string()),
                 "an expression is changed");
}

// A call passes the arguments unchanged and in order, and refuses a wrong count.
auto call(const BigInt& a, const BigRational& b, const std::string& c, std::int64_t extra) -> fuzz::Verdict {
    Library library;
    library.add("m", "echo", [](const BigInt& x, const BigRational& y, std::string_view z) {
        return std::tuple{x, y, z};
    });
    List arguments{Conversion<BigInt>::to(a), Value{b}, Value{c}};
    const auto result = library.call("echo", arguments);
    if (!result || !(*result == Value{arguments}) || !library.contains("m.echo") || library.functions().size() != 1) {
        return "the arguments do not arrive";
    }
    const auto text = "m.echo(" + a.to_string() + ", " + b.to_string() + ", " + Value{c}.to_string() + ")";
    const auto evaluated = library.evaluate(text);
    if (!evaluated || !(*evaluated == *result)) {
        return "evaluate differs from call";
    }
    arguments.resize(static_cast<std::size_t>(extra));
    return holds(extra == 3 || library.call("echo", arguments).error().unfit, "accepted a wrong number of arguments");
}

// A bound name stands for its value wherever it is used, and a list stays outside expressions.
auto bound_names(std::int64_t n, const std::string& text) -> fuzz::Verdict {
    Library library;
    const auto empty = library.revision();
    library.add("t", "count", [](const std::vector<Value>& v) { return v.size(); });
    const auto one = library.revision();
    library.add("t", "same", [](const Value& v) { return v; });
    if (empty != 0 || one == empty || library.revision() == one || Library{library}.revision() != library.revision()) {
        return "the revision does not follow the functions";
    }
    Library::Names names;
    names.emplace("n", Conversion<std::int64_t>::to(n));
    names.emplace("v", Value{List{Value{text}, Value{text}}});
    const auto value = [&](std::string_view source) {
        const auto out = library.evaluate(source, names);
        return out ? out->to_string() : "error: " + out.error().message;
    };
    if (value("n") != std::to_string(n) || value("same(n)") != std::to_string(n) || value("n + 1") != std::to_string(n + 1) ||
        value("count(v)") != "2" || value("1 + count(v)") != "3" || value("same(v)") != names.at("v").to_string()) {
        return "a name is not its value: " + value("n + 1") + " " + value("1 + count(v)");
    }
    return value("v + 1").starts_with("error: ") ? fuzz::pass() : fuzz::Verdict{"a list became a number"};
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    using fuzz::integers;
    const auto seeds = Arbitrary<std::uint64_t>::make();
    const auto strings = Arbitrary<std::string>::make();
    const auto exact = Arbitrary<BigRational>::make();
    return fuzz::Suite("fuzz: nimblecas.library", 400)
        .function("parse_value", round_trip, seeds)
        .law("Library::evaluate: any text", any_text, strings)
        .law("Library::evaluate: bound names, Library::revision", bound_names, fuzz::integers(-1000, 1000), strings)
        .law("Library::evaluate: brackets, quotes and signs", dense_text, seeds)
        .function("to_value", numbers, exact, Arbitrary<std::int64_t>::make(), seeds, Arbitrary<double>::make())
        .function("exact_number", numbers, exact, integers(-200, 200), seeds, Arbitrary<double>::make())
        .function("integer_digits", numbers, exact, Arbitrary<std::int64_t>::make(), seeds, Arbitrary<double>::make())
        .function("integer_value", numbers, exact, Arbitrary<std::int64_t>::make(), seeds, Arbitrary<double>::make())
        .function("natural_value", numbers, exact, integers(-200, 200), seeds, Arbitrary<double>::make())
        .function("as_double", numbers, exact, integers(-200, 200), seeds, Arbitrary<double>::make())
        .function("as_expression", expression, Arbitrary<Expr>::make())
        .law("Conversion: polynomials, lists and matrices", containers, Arbitrary<BigRationalPoly>::make(),
             Arbitrary<std::vector<double>>::make(), exact)
        .law("Library: add, call, evaluate, contains, functions", call, Arbitrary<BigInt>::make(), exact, strings,
             integers(0, 6))
        .run();
}
