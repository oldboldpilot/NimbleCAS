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
import nimblecas.dense_matrix;
import nimblecas.library.dense_matrix;
import nimblecas.value_fuzz;

using namespace nimblecas;

// A struct of public data as the generated bindings describe one.
struct Trio {
    std::int64_t a{7};
    std::string b;
    std::optional<double> c_min;
    std::optional<double> c_max;
    [[nodiscard]] auto operator==(const Trio&) const -> bool = default;
};
namespace nimblecas {
template <>
struct Conversion<Trio> {
    static constexpr std::string_view name = "a record of a, b, c_min, c_max";
    static constexpr auto members = std::to_array<std::string_view>({"a", "b", "c_min", "c_max"});
    static constexpr bool flat = false;
    static auto visit(auto& x, auto& f) -> void {
        f("a", x.a, true);
        f("b", x.b, false);
        f("c_min", x.c_min, false);
        f("c_max", x.c_max, false);
    }
    static auto from(const Value& v) -> std::optional<Trio> { return read_struct<Trio>(v); }
};
}  // namespace nimblecas

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

// A value of the kinds that text can express, nested up to `depth`.
auto draw(fuzz::Source& source, int depth) -> Value {
    switch (fuzz::integers(0, depth > 0 ? 5 : 3).draw(source)) {
        case 5: {
            Record fields;
            const auto size = fuzz::integers(0, 4).draw(source);
            while (std::ranges::ssize(fields) < size) {
                fields.push_back({std::format("m{}_", fields.size()), draw(source, depth - 1)});
            }
            return Value{std::move(fields)};
        }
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
    constexpr std::string_view alphabet = "[](),\"\\.-+*/^e019x {}:=";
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

// The three ways to give a struct are one: a list, a record in any order, and named arguments; and a CallReader hands
// the members to it wherever the other arguments stand.
auto structs(std::int64_t a, const std::string& b, double c, double d, std::uint64_t order) -> fuzz::Verdict {
    const Trio whole{a, b, c, d};
    const auto number = [](std::int64_t n) { return Conversion<std::int64_t>::to(n); };
    Record fields{{"a", number(a)}, {"b", Value{b}}, {"c_range", Value{List{Value{c}, Value{d}}}}};
    fuzz::Source source(order);
    for (std::size_t i = fields.size(); i > 1; --i) {
        std::swap(fields.at(i - 1), fields.at(source.below(i)));
    }
    const Value list{List{number(a), Value{b}, Value{c}, Value{d}}};
    if (read_struct<Trio>(list) != whole || read_struct<Trio>(Value{fields}) != whole || read_struct<Trio>(Value{NamedArguments{fields}}) != whole) {
        return "a struct is not what its list or record says";
    }
    const auto partly = read_members(Value{Record{{"b", Value{b}}, {"a", number(a)}}}, Trio{1, "", 2.0, 3.0});
    if (partly != Trio{a, b, 2.0, 3.0} || read_members(Value{Record{{"b", Value{b}}}}, Trio{}).has_value() || read_struct<Trio>(Value{Record{{"z", number(1)}, {"a", number(a)}}})) {
        return "a missing or an unknown member";
    }
    std::vector<std::string> shown;
    describe_members<Trio>(shown);
    fields.push_back({"times", number(3)});
    const std::array<std::string_view, 3> names{"first", "times", "options"};
    const List given{Value{true}, Value{NamedArguments{fields}}};
    CallReader in(given, names, 1);
    const Trio options = in.spread<Trio>(2);
    if (options != whole || !in.take<bool>(0) || in.take<int>(1, 1) != 3 || in.problem() || in.spread_names().size() != 3 || shown.size() != 4) {
        return "CallReader";
    }
    CallReader alone(given, names, 1);
    const Trio members = alone.members_by_name<Trio>();
    MemberReader reader(list, Conversion<Trio>::members, false);
    Trio read;
    Conversion<Trio>::visit(read, reader);
    // Nobody has taken the first argument by then, which is no fault, but `times` is left over.
    return holds(members == whole && alone.problem().has_value() && read == whole && reader.problem().empty(), "members_by_name or MemberReader");
}

// Named arguments reach the function in their order after the others, and read as a map.
auto named(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    Library library;
    library.add("t", "names", [](const Value& first, const std::map<std::string, Value>& rest) {
        List out{first};
        for (const auto& [name, value] : rest) {
            out.push_back(Value{List{Value{name}, value}});
        }
        return Value{std::move(out)};
    });
    const Value first = draw(source, 1);
    List expected{first};
    std::string text = first.to_string();
    const auto count = fuzz::integers(1, 4).draw(source);
    for (std::int64_t i = 0; i < count; ++i) {
        const Value value = draw(source, 2);
        const std::string name = std::format("a{}", i);
        text += std::format(", {} {}= {}", name, fuzz::integers(0, 1).draw(source) == 1 ? " " : "", value.to_string());
        expected.push_back(Value{List{Value{name}, value}});
    }
    const auto result = library.evaluate("names(" + text + ")");
    return holds(result && result->to_string() == Library{}.evaluate(Value{expected}.to_string()).value_or(Value{}).to_string(), "names(" + text + ")");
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

// The members of a record are found by their names, those of named arguments too.
auto record_members(std::int64_t a, const std::string& b) -> fuzz::Verdict {
    const Record fields{{"a", Value{BigRational::from_int(a)}}, {"b", Value{b}}};
    const Value record{fields};
    const Value named{NamedArguments{fields}};
    const bool found = member_as<std::int64_t>(record, "a") == a && member_as<std::string>(named, "b") == b && member_value(record, "b") == Value{b};
    const bool absent = !member_value(record, "c") && !member_as<bool>(record, "b") && !member_value(Value{b}, "a");
    const bool named_so = has_member(record, "a") && !has_member(record, "ab") && !has_member(Value{b}, "a") && has_only_members(record, {"b", "c", "a"}) &&
                          !has_only_members(record, {"a"}) && !has_only_members(Value{b}, {"a"});
    return holds(found && absent && named_so, "a member");
}

auto library_of_none() -> Library { return {}; }
// A matrix of doubles is the same after it was written and read, one of complex numbers after its conversion.
auto dense_matrices(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t columns = 1 + s.below(4);
    RealMatrix real(1 + s.below(4), columns);
    DenseMatrix complex(real.rows(), columns);
    for (std::size_t i = 0; i < real.rows(); ++i) {
        for (std::size_t j = 0; j < columns; ++j) {
            const auto draw = [&] { return (s.unit() - 0.5) * (s.chance(0.2) ? 1e200 : 10.0); };
            real(i, j) = draw();
            complex(i, j) = {draw(), draw()};
        }
    }
    return holds(Conversion<RealMatrix>::from(value_fuzz::read_again(Conversion<RealMatrix>::to(real))) == real &&
                     Conversion<DenseMatrix>::from(Conversion<DenseMatrix>::to(complex)) == complex,
                 "another matrix");
}
auto matrices_of_anything(std::uint64_t seed) -> fuzz::Verdict {
    constexpr auto kWords = std::to_array<std::string_view>({"1", "1/3", "x", "[1, 2]", "[[1, 2], [3, 4]]", "[]"});
    return value_fuzz::refused_or_read<RealMatrix>(seed, kWords);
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
        .function("read_struct", structs, integers(-99, 99), strings, fuzz::reals(-9, 9), fuzz::reals(-9, 9), seeds)
        .law("read_members, MemberReader::operator, MemberReader::problem", structs, integers(-99, 99), strings, fuzz::reals(-9, 9), fuzz::reals(-9, 9), seeds)
        .function("describe_members", structs, integers(-99, 99), strings, fuzz::reals(-9, 9), fuzz::reals(-9, 9), seeds)
        .law("CallReader::take, CallReader::spread, CallReader::members_by_name, CallReader::spread_names, CallReader::problem", structs,
             integers(-99, 99), strings, fuzz::reals(-9, 9), fuzz::reals(-9, 9), seeds)
        .law("Library::evaluate: arguments by name", named, seeds)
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
        .law("member_value", record_members, fuzz::integers(-100, 100), fuzz::any_string(6))
        .function("member_as", [](const std::string& s) { return member_as<std::string>(Value{Record{{"b", Value{s}}}}, "b") == s; }, fuzz::any_string(6))
        .function("held", [](const std::string& s) { return library_of_none().held(s) == 0; }, fuzz::any_string(6))
        .law("has_member", record_members, fuzz::integers(-100, 100), fuzz::any_string(6))
        .law("has_only_members", record_members, fuzz::integers(-100, 100), fuzz::any_string(6))
        .law("Conversion: dense matrices", dense_matrices, seeds)
        .law("Conversion: dense matrices of anything", matrices_of_anything, seeds)
        .run();
}
