// Which functions do the same under different names: all functions that text can call, compared by what
// they return.
// @author Olumuyiwa Oluwasanmi
//
// Functions whose parameters are of compatible kinds get the same drawn arguments. Two that never return
// different values, and agree on enough values that few others return, are reported as twins, a line each
// with the evidence. The test fails when the comparison does not find twins that are known, or takes
// known different functions for twins; the report itself is for a reader and fails nothing.
//
// NIMBLECAS_FUZZ_SEED draws other arguments: chance twins do not survive several seeds.
//
// What it cannot see: a function that is neither bound to text nor in members() below, one that needs
// arguments of a form that is not drawn here, and a difference outside the drawn range.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.homology;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.library;
import nimblecas.library.bigmatrix;
import nimblecas.library.bigrational;
import nimblecas.library.bigratpoly;
import nimblecas.library.matrix;
import nimblecas.library.rational;
import nimblecas.library.symbolic;
import nimblecas.standard_library;
import nimblecas.fuzz;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr std::size_t kCases = 64;  // even: with two parameters of one kind, neighbours are swapped
constexpr double kLeastBits = 14.0;
constexpr std::size_t kLeastDistinct = 4;
constexpr std::size_t kLeastTruths = 6;  // of each of true and false, for two predicates
constexpr auto kForCase = std::chrono::milliseconds{500};
constexpr auto kForFunction = std::chrono::seconds{8};

// Exact work without a budget (BL-034), as in standard_library_fuzz.
constexpr auto kUnbounded = std::to_array<std::string_view>(
    {"celestial.verify_elements_round_trip", "celestial.cr3bp_l4_characteristic_polynomial",
     "celestial.cr3bp_jacobi_conserved", "celestial.cr3bp_verify_triangular", "celestial.cr3bp_l4_stability",
     "celestial.hohmann_biparabolic_crossover", "celestial.hohmann_bielliptic_crossover",
     "celestial.cr3bp_routh_discriminant", "pdeham.ham_reaction_diffusion"});

// Members of the value classes, which have no binding of their own.
auto members() -> const Library& {
    static const Library value = [] {
        Library out;
        out.add("matrix", "Matrix::determinant", [](const Matrix& a) { return a.determinant(); })
            .add("matrix", "Matrix::inverse", [](const Matrix& a) { return a.inverse(); })
            .add("matrix", "Matrix::transpose", [](const Matrix& a) { return a.transpose(); })
            .add("matrix", "Matrix::trace", [](const Matrix& a) { return a.trace(); })
            .add("matrix", "Matrix::rank", [](const Matrix& a) { return a.rank(); })
            .add("matrix", "Matrix::solve", [](const Matrix& a, const Matrix& b) { return a.solve(b); })
            .add("matrix", "Matrix::multiply", [](const Matrix& a, const Matrix& b) { return a.multiply(b); })
            .add("matrix", "Matrix::add", [](const Matrix& a, const Matrix& b) { return a.add(b); })
            .add("matrix", "Matrix::subtract", [](const Matrix& a, const Matrix& b) { return a.subtract(b); })
            .add("bigmatrix", "BigMatrix::determinant", [](const BigMatrix& a) { return a.determinant(); })
            .add("bigmatrix", "BigMatrix::transpose", [](const BigMatrix& a) { return a.transpose(); })
            .add("bigmatrix", "BigMatrix::rank", [](const BigMatrix& a) { return a.rank(); })
            .add("bigmatrix", "BigMatrix::solve", [](const BigMatrix& a, const BigMatrix& b) { return a.solve(b); })
            .add("bigmatrix", "BigMatrix::multiply", [](const BigMatrix& a, const BigMatrix& b) { return a.multiply(b); })
            .add("homology", "determinant",
                 [](const std::vector<std::vector<std::int64_t>>& a) {
                     return topology::IntMatrix::from_rows(a, a.size()).and_then([](const topology::IntMatrix& m) {
                         return topology::determinant(m);
                     });
                 })
            .add("bigint", "BigInt::gcd", [](const BigInt& a, const BigInt& b) { return BigInt::gcd(a, b); })
            .add("bigint", "BigInt::multiply", [](const BigInt& a, const BigInt& b) { return a.multiply(b); })
            .add("bigratpoly", "BigRationalPoly::gcd",
                 [](const BigRationalPoly& a, const BigRationalPoly& b) { return a.gcd(b); })
            .add("bigratpoly", "BigRationalPoly::multiply",
                 [](const BigRationalPoly& a, const BigRationalPoly& b) { return a.multiply(b); })
            .add("bigratpoly", "BigRationalPoly::derivative", [](const BigRationalPoly& a) { return a.derivative(); })
            .add("bigratpoly", "BigRationalPoly::evaluate",
                 [](const BigRationalPoly& a, const BigRational& x) { return a.evaluate(x); });
        return out;
    }();
    return value;
}

// --- Arguments ---------------------------------------------------------------

// The families that a parameter may be given: "a list" does not say whether its items are rows. Empty
// when no argument is drawn for it.
auto families(std::string_view kind) -> std::vector<std::string> {
    if (kind.starts_with("one of ")) {
        return {std::string{kind}};
    }
    if (kind == "true or false") {
        return {"b"};
    }
    if (kind.starts_with("an integer") || kind.starts_with("an exact number") || kind == "a real number" ||
        kind.starts_with("a complex number")) {
        return {"n"};
    }
    if (kind.starts_with("a list of rows")) {
        return {"m"};
    }
    if (kind.starts_with("a list of")) {
        return {"l"};
    }
    if (kind == "a list") {
        return {"l", "m"};
    }
    if (kind.starts_with("text")) {
        return {"t"};
    }
    return kind.starts_with("an expression") ? std::vector<std::string>{"e"} : std::vector<std::string>{};
}
using Signature = std::vector<std::string>;
auto signatures(const LibraryFunction& f) -> std::vector<Signature> {
    std::vector<Signature> out{{}};
    for (const auto kind : f.parameters) {
        std::vector<Signature> longer;
        for (const auto& family : families(kind)) {
            for (auto one : out) {
                one.push_back(family);
                longer.push_back(std::move(one));
            }
        }
        out = std::move(longer);
        if (out.size() > 8) {
            return {};
        }
    }
    return f.parameters.empty() ? std::vector<Signature>{} : out;
}

auto between(fuzz::Source& s, std::int64_t low, std::int64_t high) -> std::int64_t {
    return low + static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(high - low + 1)));
}
auto fraction(std::int64_t above, std::int64_t below) -> BigRational {
    return BigRational::from_int(above).divide(BigRational::from_int(below)).value_or(BigRational::from_int(above));
}
// Numbers of one form: small, larger, in (0, 1), decimal, with common factors, negative.
auto number(fuzz::Source& s, std::size_t form) -> BigRational {
    switch (form % 6) {
        case 0: return BigRational::from_int(between(s, 0, 9));
        case 1: return BigRational::from_int(between(s, 2, 40));
        case 2: return fraction(between(s, 1, 19), 20);
        case 3: return fraction(between(s, 5, 60), 8);
        case 4: return BigRational::from_int(6 * between(s, 1, 10));
        default: return BigRational::from_int(between(s, -12, 12));
    }
}
auto as_list(const std::vector<BigRational>& numbers) -> Value {
    return Value{numbers | std::views::transform([](const BigRational& x) { return Value{x}; }) | std::ranges::to<List>()};
}
// Lists: of any numbers, ascending, with the sum 1, a permutation of 0 .. n-1, and descending.
auto list(fuzz::Source& s, std::size_t size, std::size_t form) -> Value {
    std::vector<BigRational> out;
    if (form % 6 == 3) {
        for (std::size_t i = 0; i < size; ++i) {
            const auto at = static_cast<std::ptrdiff_t>(s.below(i + 1));
            out.insert(std::next(out.begin(), at), BigRational::from_int(static_cast<std::int64_t>(i)));
        }
        return as_list(out);
    }
    if (form % 6 == 2) {
        std::vector<std::int64_t> parts;
        while (parts.size() < size) {
            parts.push_back(between(s, 1, 9));
        }
        const auto whole = std::ranges::fold_left(parts, std::int64_t{0}, std::plus{});
        return as_list(parts | std::views::transform([whole](std::int64_t p) { return fraction(p, whole); }) |
                       std::ranges::to<std::vector>());
    }
    while (out.size() < size) {
        out.push_back(number(s, form % 6 == 0 ? 1 : form % 6 == 4 ? 5 : 3));
    }
    if (form % 6 == 1) {
        std::ranges::sort(out);
    } else if (form % 6 == 5) {
        std::ranges::sort(out, std::ranges::greater{});
    }
    return as_list(out);
}
// Square matrices: any; positive definite, stochastic, upper triangular; and those on which functions
// differ that agree on nearly all others: symmetric but not definite, lower triangular, singular, and
// diagonal with one number again and again (its minimal polynomial is not the characteristic one).
auto rows(fuzz::Source& s, std::size_t size, std::size_t form) -> Value {
    form %= 8;
    if (form == 2) {
        List out;
        while (out.size() < size) {
            out.push_back(list(s, size, 2));
        }
        return Value{std::move(out)};
    }
    std::map<std::pair<std::size_t, std::size_t>, std::int64_t> cells;
    for (std::size_t i = 0; i < size; ++i) {
        for (std::size_t j = 0; j < size; ++j) {
            const auto drawn = between(s, -5, 7);
            const bool copied = (form == 1 || form == 4) && j < i;
            const bool empty = (form == 3 && j < i) || (form == 5 && i < j) || (form == 7 && i != j);
            const bool again = form == 7 && i > 0 && i + 1 < size;
            const auto extra = form == 1 && i == j ? 40 : 0;
            cells[{i, j}] = copied ? cells[{j, i}] : empty ? 0 : again ? cells[{0, 0}] : form == 6 && i == 1 ? cells[{0, j}] : drawn + extra;
        }
    }
    List out;
    for (std::size_t i = 0; i < size; ++i) {
        List row;
        for (std::size_t j = 0; j < size; ++j) {
            row.push_back(Value{BigRational::from_int(cells[{i, j}])});
        }
        out.push_back(Value{std::move(row)});
    }
    return Value{std::move(out)};
}
auto pick(fuzz::Source& s, const auto& from) {
    return *std::ranges::next(std::ranges::begin(from), static_cast<std::ptrdiff_t>(s.below(std::ranges::size(from))));
}
auto argument(fuzz::Source& s, const std::string& family, std::size_t form, std::size_t size, bool symbolic) -> Value {
    constexpr auto expressions = std::to_array<std::string_view>(
        {"x^2 - 2", "x^3 + 2*x + 5", "sin(x)", "exp(-x)", "1/(1 + x^2)", "x*exp(x)", "log(x + 2)", "cos(3*x) + x", "(x + 1)^3",
         "x/(x + 4)", "x^4 - 3*x^2 + 1", "sqrt(x + 3)"});
    if (family == "n") {
        return Value{number(s, form)};
    }
    if (family == "l") {
        return list(s, size, form);
    }
    if (family == "m") {
        return rows(s, size, form);
    }
    if (family == "b") {
        return Value{s.below(2) == 0};
    }
    if (family == "e") {
        return parse_value(pick(s, expressions)).value_or(Value{});
    }
    if (family == "t") {
        std::string word;
        for (const auto length = between(s, 3, 9); std::ssize(word) < length;) {
            word += pick(s, std::string_view{"abac"});
        }
        return Value{symbolic ? std::string{"x"} : word};
    }
    const auto inside = std::string_view{family}.substr(7, family.rfind(", as text") - 7);
    const auto names = inside | std::views::split(std::string_view{", "}) |
                       std::views::transform([](auto part) { return std::string{std::string_view{part}}; }) |
                       std::ranges::to<std::vector>();
    return Value{pick(s, names)};
}
auto arguments_for(const Signature& signature) -> std::vector<List> {
    std::uint64_t seed = 20'261'223;
    if (const auto given = environment_variable("NIMBLECAS_FUZZ_SEED")) {
        static_cast<void>(parse_number(*given, seed));
    }
    fuzz::Source s(seed);
    const bool symbolic = std::ranges::contains(signature, "e");
    std::vector<List> out;
    while (out.size() < kCases) {
        const std::size_t form = out.size() / 2;
        const auto size = static_cast<std::size_t>(between(s, 2, 5));
        List one;
        for (const auto& family : signature) {
            one.push_back(argument(s, family, form, size, symbolic));
        }
        List two{one.rbegin(), one.rend()};
        if (signature.size() != 2 || signature.front() != signature.back()) {
            two.clear();
            for (const auto& family : signature) {
                two.push_back(argument(s, family, form + 1, size, symbolic));
            }
        }
        out.push_back(std::move(one));
        out.push_back(std::move(two));
    }
    return out;
}

// --- Answers -----------------------------------------------------------------

// A value as its form, with a mark for each number, and the numbers.
struct Answer {
    std::string form;
    std::vector<std::complex<double>> numbers;
};

auto add_expression(const Expr& e, Answer& out) -> void {
    const auto at = [&e](double step) {
        std::unordered_map<std::string, double> values;
        double x = 0.734 + step;
        for (const char symbol : std::string_view{"xyztsnkabcpquvw"}) {
            values.emplace(std::string(1, symbol), x);
            x += 0.317;
        }
        return eval_double(e, values);
    };
    out.form += at(0.0)
                    .and_then([&](double one) {
                        return at(0.55).transform([&](double two) {
                            out.numbers.insert(out.numbers.end(), {one, two});
                            return std::string{"e"};
                        });
                    })
                    .value_or(e.to_string());
}
auto add_value(const Value& v, Answer& out) -> void {
    switch (v.holds()) {
        case ValueKind::exact:
        case ValueKind::real: {
            const double number = as_double(v).value_or(std::numeric_limits<double>::quiet_NaN());
            if (std::isfinite(number)) {
                out.form += "n";
                out.numbers.emplace_back(number);
            } else {
                out.form += v.to_string();
            }
            break;
        }
        case ValueKind::complex:
            out.form += "n";
            out.numbers.push_back(v.get<std::complex<double>>().value_or(0.0));
            break;
        case ValueKind::expression: add_expression(v.get<Expr>().value_or(Expr::integer(0)), out); break;
        case ValueKind::list:
            out.form += "[";
            for (const auto& item : v.get<List>().value_or(List{})) {
                add_value(item, out);
            }
            out.form += "]";
            break;
        case ValueKind::record:
            for (const auto& field : v.get<Record>().value_or(Record{})) {
                add_value(field.value, out);
            }
            break;
        default: out.form += v.to_string() + ";";
    }
}
auto answer_of(const Value& v) -> Answer {
    Answer out;
    add_value(v, out);
    return out;
}
// Of a record only its first field: a value with an error estimate is compared with a plain value.
auto head_of(const Value& v) -> Answer {
    const auto record = v.get<Record>().value_or(Record{});
    return record.size() > 1 ? answer_of(record.front().value) : answer_of(v);
}
auto close(const Answer& a, const Answer& b) -> bool {
    return a.form == b.form && std::ranges::equal(a.numbers, b.numbers, [](std::complex<double> x, std::complex<double> y) {
               const double large = std::max(std::abs(x), std::abs(y));
               // A rounding error beside an exact 0; two tiny quantities of physics are compared as they are.
               const bool nothing = std::min(std::abs(x), std::abs(y)) == 0.0 && large < 1e-13;
               return nothing || std::abs(x - y) <= 1e-8 * large;
           });
}
// Equal for close answers, nearly always: what is counted to know how rare an answer is.
auto mark(const Answer& a) -> std::string {
    std::string out = a.form;
    for (const auto x : a.numbers) {
        out += std::format(" {:.5g},{:.5g}", x.real() + 0.0, x.imag() + 0.0);
    }
    return out;
}

enum class Outcome { unfit, error, value };
struct Case {
    Outcome outcome{Outcome::unfit};
    Answer whole{};
    Answer head{};
    bool telling{false};  // not only 0, 1, -1, and not one of the arguments
};
struct Fingerprint {
    std::string name;
    std::vector<Case> cases;
};

auto examine(const LibraryFunction& f, const List& arguments) -> Case {
    return f.invoke(arguments)
        .transform([&arguments](const Value& v) {
            Case out{.outcome = Outcome::value, .whole = answer_of(v), .head = head_of(v)};
            const auto plain = [](std::complex<double> x) { return x == 0.0 || std::abs(x) == 1.0; };
            out.telling = !std::ranges::all_of(out.whole.numbers, plain) &&
                          std::ranges::none_of(arguments, [&](const Value& a) { return close(answer_of(a), out.whole); });
            return out;
        })
        .or_else([](const CallError& e) -> CallResult<Case> {
            return Case{.outcome = e.unfit ? Outcome::unfit : Outcome::error};
        })
        .value_or(Case{});
}

// Runs the cases in a thread of its own, which is left behind when it does not end: a call cannot be stopped.
auto fingerprint(const LibraryFunction& f, std::shared_ptr<const std::vector<List>> cases) -> std::optional<Fingerprint> {
    struct Shared {
        std::mutex lock;
        std::condition_variable ready;
        std::vector<Case> done;
        bool ended{false};
    };
    const auto shared = std::make_shared<Shared>();
    std::thread([shared, f, cases] {
        for (const List& arguments : *cases) {
            const auto begin = std::chrono::steady_clock::now();
            Case one;
            try {
                one = examine(f, arguments);
            } catch (const std::exception&) {  // such as std::bad_alloc, from the standard library
                one.outcome = Outcome::error;
            }
            const std::scoped_lock hold(shared->lock);
            shared->done.push_back(std::move(one));
            if (std::chrono::steady_clock::now() - begin > kForCase) {
                break;
            }
        }
        const std::scoped_lock hold(shared->lock);
        shared->ended = true;
        shared->ready.notify_one();
    }).detach();
    std::unique_lock hold(shared->lock);
    const bool ended = shared->ready.wait_for(hold, kForFunction, [&] { return shared->ended; });
    if (!ended) {
        std::println("abandoned: {}.{} after {} cases", f.module_name, f.name, shared->done.size());
    }
    Fingerprint out{.name = std::format("{}.{}", f.module_name, f.name), .cases = shared->done};
    out.cases.resize(kCases);
    const bool useful = std::ranges::any_of(out.cases, [](const Case& c) { return c.outcome == Outcome::value; });
    return useful ? std::optional{std::move(out)} : std::nullopt;
}

// --- Pairs -------------------------------------------------------------------

struct Evidence {
    std::size_t equal{0};
    std::size_t different{0};
    std::size_t one_sided{0};  // a value and an error
    std::size_t distinct{0};
    double bits{0.0};
    std::size_t truths{0};
    std::size_t falsehoods{0};
    bool swapped{false};
    std::optional<std::size_t> differs{};  // the first case with different values
    std::string kinds{};
    std::string example{};  // that case, for a pair that is nearly the same

    [[nodiscard]] auto enough() const -> bool {
        return (bits >= kLeastBits && distinct >= kLeastDistinct) || std::min(truths, falsehoods) >= kLeastTruths;
    }
    [[nodiscard]] auto twins() const -> bool { return different == 0 && enough(); }
    // Twins but for a few cases: another convention, or a defect in one of the two.
    [[nodiscard]] auto nearly() const -> bool { return different > 0 && enough() && different * 6 <= equal; }
};
// For each case, how many functions give each answer.
using Counts = std::vector<std::map<std::string, std::size_t>>;

auto compare(const Fingerprint& a, const Fingerprint& b, const Counts& counts, bool swapped) -> Evidence {
    Evidence out{.swapped = swapped};
    std::set<std::string> seen;
    for (std::size_t at = 0; at < kCases; ++at) {
        const Case& x = a.cases.at(at);
        const Case& y = b.cases.at(swapped ? at ^ 1U : at);
        if (x.outcome == Outcome::unfit || y.outcome == Outcome::unfit || (x.outcome == Outcome::error && y.outcome == Outcome::error)) {
            continue;
        }
        if (x.outcome != y.outcome) {
            ++out.one_sided;
            continue;
        }
        // The first field of a record counts when it is no integer: many records begin with a size.
        const auto measured = [](const Answer& a) {
            return std::ranges::any_of(a.numbers, [](std::complex<double> v) { return v != std::round(v.real()); });
        };
        const bool same = close(x.whole, y.whole);
        const bool first = close(x.head, y.whole) || close(x.whole, y.head);
        if (!same && first && !measured(x.head)) {
            continue;  // says nothing
        }
        if (!same && !first) {
            ++out.different;
            out.differs = out.differs.value_or(at);
            continue;
        }
        ++out.equal;
        out.truths += x.whole.form == "true;" ? 1 : 0;
        out.falsehoods += x.whole.form == "false;" ? 1 : 0;
        if (const auto key = mark(x.whole); x.telling && y.telling && !x.whole.numbers.empty()) {
            seen.insert(key);
            const auto& here = counts.at(at);
            const auto all = std::ranges::fold_left(here | std::views::values, std::size_t{0}, std::plus{});
            const auto usual = here.find(key);
            const double share = usual == here.end() ? 1.0 : static_cast<double>(usual->second);
            // In a small class a share says little: an answer counts at least 2 bits.
            out.bits += std::max(2.0, std::log2(static_cast<double>(all) / share));
        }
    }
    out.distinct = seen.size();
    return out;
}

struct Report {
    std::map<std::pair<std::string, std::string>, Evidence> found;
    std::size_t functions{0};
    std::size_t compared{0};
    std::size_t pairs{0};
};

auto survey() -> Report {
    std::map<Signature, std::vector<std::reference_wrapper<const LibraryFunction>>> classes;
    Report report;
    for (const auto library : {std::cref(standard_library()), std::cref(members())}) {
        for (const auto& f : library.get().functions()) {
            ++report.functions;
            if (std::ranges::contains(kUnbounded, f.module_name + "." + f.name)) {
                continue;
            }
            for (const auto& signature : signatures(f)) {
                classes[signature].push_back(std::cref(f));
            }
        }
    }
    std::set<std::string> compared;
    for (const auto& [signature, functions] : classes) {
        if (functions.size() < 2) {
            continue;
        }
        const auto cases = std::make_shared<const std::vector<List>>(arguments_for(signature));
        std::vector<Fingerprint> prints;
        for (const auto& f : functions) {
            if (auto print = fingerprint(f.get(), cases)) {
                compared.insert(print->name);
                prints.push_back(std::move(*print));
            }
        }
        Counts counts(kCases);
        for (const auto& print : prints) {
            for (auto&& [here, one] : std::views::zip(counts, print.cases)) {
                if (one.outcome == Outcome::value) {
                    ++here[mark(one.whole)];
                }
            }
        }
        const std::string kinds = std::ranges::fold_left(signature, std::string{}, [](std::string out, const std::string& s) {
            return std::move(out) + (s.size() > 1 ? "o" : s);
        });
        const bool reversible = signature.size() == 2 && signature.front() == signature.back();
        for (auto a = prints.begin(); a != prints.end(); ++a) {
            for (auto b = std::next(a); b != prints.end(); ++b) {
                if (a->name == b->name) {
                    continue;
                }
                ++report.pairs;
                auto evidence = compare(*a, *b, counts, false);
                if (reversible && !evidence.twins()) {
                    if (auto other = compare(*a, *b, counts, true); other.twins()) {
                        evidence = std::move(other);
                    }
                }
                evidence.kinds = kinds;
                if (evidence.nearly()) {
                    const auto at = evidence.differs.value_or(0);
                    evidence.example = std::format("\t{} -> {} and {}", Value{cases->at(at)}.to_string(), mark(a->cases.at(at).whole),
                                                   mark(b->cases.at(at).whole));
                }
                const auto key = std::minmax(a->name, b->name);
                const auto known = report.found.find({key.first, key.second});
                // With "a list" a pair may meet in two classes; one that differs in either is no twin.
                if (known != report.found.end()) {
                    if (evidence.different > known->second.different || evidence.bits > known->second.bits) {
                        evidence.different = std::max(evidence.different, known->second.different);
                        known->second = std::move(evidence);
                    }
                } else if (evidence.enough()) {
                    report.found.emplace(std::pair{key.first, key.second}, std::move(evidence));
                }
            }
        }
    }
    report.compared = compared.size();
    return report;
}
auto report() -> const Report& {
    static const Report value = survey();
    return value;
}

// --- The tests ---------------------------------------------------------------

auto are_twins(std::string_view a, std::string_view b) -> bool {
    const auto [first, second] = std::minmax(a, b);
    const auto found = report().found.find({std::string{first}, std::string{second}});
    return found != report().found.end() && found->second.twins();
}

auto listing(TestContext& t) -> void {
    const auto show = [](std::string_view title, auto keep) {
        std::vector<std::pair<double, std::string>> lines;
        for (const auto& [names, e] : report().found) {
            if (keep(e)) {
                lines.emplace_back(e.bits, std::format("{}\t{}\t{}\t{:.0f} bits\t{} equal\t{} different\t{} one-sided{}\t{}{}", title,
                                                       names.first, names.second, e.bits, e.equal, e.different, e.one_sided,
                                                       e.swapped ? "\targuments swapped" : "", e.kinds, e.example));
            }
        }
        std::ranges::sort(lines, std::ranges::greater{});
        for (const auto& [bits, line] : lines) {
            std::println("{}", line);
        }
        return lines.size();
    };
    std::println("");
    const auto twins = show("TWINS", [](const Evidence& e) { return e.twins(); });
    const auto nearly = show("NEARLY", [](const Evidence& e) { return e.nearly(); });
    std::println("{} functions, {} of them returned values, {} pairs compared: {} twins, {} nearly", report().functions,
                 report().compared, report().pairs, twins, nearly);
    t.expect(report().compared > 1000, "most functions return a value on some of the arguments");
}
// Pairs whose documentation says that they compute the same, in other ways or for other sizes.
auto known_twins(TestContext& t) -> void {
    using Pair = std::pair<std::string_view, std::string_view>;
    for (const auto& [a, b] : {Pair{"bigcombinatorics.binomial", "combinatorics.binomial_int64"},
                               Pair{"homology.determinant", "matrix.Matrix::determinant"},
                               Pair{"bigmatrix.BigMatrix::determinant", "matrix.Matrix::determinant"},
                               Pair{"analytics.mean", "stats.mean"},
                               Pair{"search.edit_distance", "search.edit_distance_memo"},
                               Pair{"fft.fft", "transforms.dft"}}) {
        t.expect(are_twins(a, b), std::format("{} and {} are twins", a, b));
    }
}
auto known_strangers(TestContext& t) -> void {
    using Pair = std::pair<std::string_view, std::string_view>;
    for (const auto& [a, b] : {Pair{"stats.mean", "stats.median"}, Pair{"bigcombinatorics.fibonacci", "bigcombinatorics.lucas"},
                               Pair{"matrix.Matrix::determinant", "matrix.Matrix::trace"},
                               Pair{"special.bessel_j", "special.bessel_y"}, Pair{"integers.totient", "integers.moebius"}}) {
        t.expect(!are_twins(a, b), std::format("{} and {} are different", a, b));
    }
}

}  // namespace

auto main() -> int {
    const int failed = TestSuite("behaviour of the catalogue")
                           .test("listing", listing)
                           .test("known_twins", known_twins)
                           .test("known_strangers", known_strangers)
                           .run();
    std::cout << std::flush;
    // Not a normal return: a call left behind may still use objects that a return would destroy.
    std::_Exit(failed);
}
