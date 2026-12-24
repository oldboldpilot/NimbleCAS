// Fuzz tests for nimblecas.standard_library (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every bound function is called with drawn arguments of the kinds it asks for. It must return a
// value or an error: a crash, an exception or a hang is a defect of that function. After a crash,
// the file named by NIMBLECAS_LIBRARY_TRACE holds the call that was running.
// NIMBLECAS_LIBRARY_ONLY restricts the calls to the function at that position.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.library;
import nimblecas.standard_library;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto pick(fuzz::Source& source, std::int64_t low, std::int64_t high) -> std::int64_t {
    return fuzz::integers(low, high).draw(source);
}
auto small_number(fuzz::Source& source) -> Value {
    const auto n = BigRational::from_int(pick(source, -4, 9));
    return pick(source, 0, 2) == 0 ? Value{n.divide(BigRational::from_int(pick(source, 1, 5))).value_or(n)} : Value{n};
}
auto expression(fuzz::Source& source) -> Value {
    constexpr auto samples = std::to_array<std::string_view>(
        {"x", "x^2 - 2", "1/(1 + x^2)", "sin(x)", "exp(-x)", "x*y", "(x + 1)^3", "log(x)", "3", "x/(x - 1)", "-1/2"});
    return parse_value(*std::ranges::next(samples.begin(), pick(source, 0, std::ranges::ssize(samples) - 1))).transform([&](const auto& value) -> Value { return value; }).value_or(Value{});
}
auto list_of(fuzz::Source& source, std::int64_t size, const auto& draw) -> Value {
    List out;
    while (std::ranges::ssize(out) < size) {
        out.push_back(draw(source));
    }
    return Value{std::move(out)};
}

// An argument that the description of a parameter allows, with drawn sizes shared by the lists of
// one call, so that vectors and matrices often fit together.
auto argument(fuzz::Source& source, std::string_view kind, std::int64_t size) -> Value {
    if (kind.starts_with("one of ")) {
        const auto names = kind.substr(7, kind.rfind(", as text") - 7);
        const auto all = names | std::views::split(std::string_view{", "}) | std::views::transform([](auto part) {
                             return std::string{std::string_view{part}};
                         }) | std::ranges::to<std::vector>();
        return Value{all.at(static_cast<std::size_t>(pick(source, 0, std::ranges::ssize(all) - 1)))};
    }
    if (kind == "true or false") {
        return Value{pick(source, 0, 1) == 1};
    }
    if (kind.starts_with("an integer")) {
        return Value{BigRational::from_int(pick(source, kind.contains("not negative") ? 0 : -4, 9))};
    }
    if (kind.starts_with("a list of rows")) {
        return list_of(source, size, [size](fuzz::Source& s) { return list_of(s, size, small_number); });
    }
    if (kind == "a list") {
        // Numbers, integers or rows: the element type is not in the description.
        const auto form = pick(source, 0, 3);
        return list_of(source, size, [form, size](fuzz::Source& s) {
            return form == 0   ? list_of(s, size, small_number)
                   : form == 1 ? Value{BigRational::from_int(pick(s, 0, 9))}
                               : small_number(s);
        });
    }
    if (kind.starts_with("a list")) {
        return list_of(source, size, small_number);
    }
    if (kind.starts_with("text")) {
        return Value{std::string{pick(source, 0, 3) == 0 ? "y" : "x"}};
    }
    if (kind.starts_with("an expression")) {
        return expression(source);
    }
    return small_number(source);
}

// Functions that ran for more than 5 seconds on small arguments: exact work without a budget
// (BL-034). The list may only shrink.
constexpr auto unbounded = std::to_array<std::string_view>(
    {"celestial.verify_elements_round_trip",
     "celestial.cr3bp_l4_characteristic_polynomial", "celestial.cr3bp_jacobi_conserved",
     "celestial.cr3bp_verify_triangular", "celestial.cr3bp_l4_stability", "celestial.hohmann_biparabolic_crossover",
     "celestial.hohmann_bielliptic_crossover", "celestial.cr3bp_routh_discriminant",
     "pdeham.ham_reaction_diffusion"});

// Calls the function at a drawn position. The case that fails prints the call.
auto call_any(std::uint64_t seed, std::int64_t position) -> fuzz::Verdict {
    if (const auto only = environment_variable("NIMBLECAS_LIBRARY_ONLY")) {
        static_cast<void>(parse_number(*only, position));
    }
    const auto functions = standard_library().functions();
    const auto& function = *std::ranges::next(functions.begin(), position % std::ranges::ssize(functions));
    if (std::ranges::contains(unbounded, function.module_name + "." + function.name)) {
        return fuzz::pass();
    }
    fuzz::Source source(seed);
    const auto size = pick(source, 0, 4);
    List arguments;
    std::string shown;
    for (const auto kind : function.parameters) {
        arguments.push_back(argument(source, kind, size));
        shown += (shown.empty() ? "" : ", ") + arguments.back().to_string();
    }
    const auto call = std::format("{}.{}({})", function.module_name, function.name, shown);
    if (const auto path = environment_variable("NIMBLECAS_LIBRARY_TRACE")) {
        std::ofstream{*path} << call << '\n';
    }
    const auto result = function.invoke(arguments);
    if (!result && result.error().message.empty()) {
        return "an error without a message from " + call;
    }
    if (result && result->to_string().empty()) {
        return "a value without text from " + call;
    }
    return fuzz::pass();
}
// The library is the same object for everyone, and every function is found by its full name.
auto complete(std::int64_t position) -> fuzz::Verdict {
    const auto functions = standard_library().functions();
    const auto& function = *std::ranges::next(functions.begin(), position % std::ranges::ssize(functions));
    const auto name = function.module_name + "." + function.name;
    const auto wrong = standard_library().call(name, List(40));
    return standard_library().contains(name) && !wrong && wrong.error().unfit
               ? fuzz::pass()
               : fuzz::Verdict{name + " is not found, or takes 40 arguments"};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.standard_library", 4000)
        .function("standard_library", complete, fuzz::integers(0, 1'000'000))
        .law("every function returns a value or an error", call_any, seeds, fuzz::integers(0, 1'000'000))
        .run();
}
