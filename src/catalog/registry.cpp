// The registry of features of nimblecas.catalog, and the search for declarations like a given one.
// @author Olumuyiwa Oluwasanmi
//
// scripts/catalog_features.py makes the records of the features. The comparison of declarations is that
// of scripts/catalog_similar.py, which the gate `catalog.py duplicates` uses: a change here is a change
// there.

module nimblecas.catalog;

import std;

namespace nimblecas {

namespace {

// --- Areas and features ------------------------------------------------------

struct Registry {
    std::vector<CatalogArea> areas;
    std::vector<CatalogFeature> features;
    std::vector<std::size_t> feature_of;  // for each declaration
};

auto fields_of(std::string_view line) -> std::vector<std::string_view> {
    return line | std::views::split('\t') | std::views::transform([](auto part) { return std::string_view{part}; }) |
           std::ranges::to<std::vector>();
}

auto build() -> Registry {
    Registry out;
    const auto entries = catalog_entries();
    out.feature_of.resize(entries.size());
    for (const std::string_view record : catalog_feature_records()) {
        CatalogFeature feature;
        std::size_t start = 0;
        bool first = true;
        for (const auto part : record | std::views::split('\n')) {
            const auto fields = fields_of(std::string_view{part});
            if (first && fields.size() == 4) {
                feature.module_name = fields.front();
                feature.area = fields.at(1);
                feature.tests = fields.at(2);
                feature.limits = fields.at(3);
                if (const auto owner = catalog_module(feature.module_name)) {
                    feature.reference = owner->reference;
                    feature.summary = owner->summary;
                }
                start = static_cast<std::size_t>(
                    std::ranges::lower_bound(entries, feature.module_name, {}, &CatalogEntry::module_name) - entries.begin());
            } else if (fields.size() == 3) {
                feature.title = fields.front();
                feature.anchor = fields.at(1);
                feature.declarations.clear();
                for (auto places = fields.at(2); places.size() >= 2; places.remove_prefix(2)) {
                    const auto digit = [](char c) { return static_cast<std::size_t>(c - '!'); };
                    const std::size_t at = start + digit(places.front()) * 90 + digit(places.at(1)) - 1;
                    if (at < entries.size()) {
                        feature.declarations.push_back(at);
                        out.feature_of.at(at) = out.features.size();
                    }
                }
                out.features.push_back(feature);
            }
            first = false;
        }
        auto area = std::ranges::find(out.areas, feature.area, &CatalogArea::name);
        if (area == out.areas.end()) {
            area = out.areas.insert(area, {.name = feature.area, .modules = {}});
        }
        area->modules.push_back(feature.module_name);
    }
    std::ranges::sort(out.areas, {}, &CatalogArea::name);
    return out;
}
auto registry() -> const Registry& {
    static const Registry value = build();
    return value;
}

// --- Likeness ----------------------------------------------------------------

constexpr double kName = 0.50;
constexpr double kText = 0.20;
constexpr double kShape = 0.30;
constexpr double kUnsaid = 0.4;  // what the text counts, as a part of the names, when one has no comment

using Words = std::vector<std::string>;  // sorted, each once

auto sorted(Words words) -> Words {
    std::ranges::sort(words);
    const auto again = std::ranges::unique(words);
    words.erase(again.begin(), again.end());
    return words;
}
auto stems_of(std::string_view text) -> Words {
    Words out;
    for (auto& word : catalog_stems(text)) {
        out.push_back(catalog_meaning(word));
    }
    return out;
}

// Words of names that say how something is done or given, and not what.
auto manner() -> const Words& {
    static const Words value = sorted(catalog_stems(
        "make create exact real complex numeric numerical big fast to from of with is as in on for "
        "parallel batch distributed shard number function general simple all one two 1d 2d 3d nd int64"));
    return value;
}
// Words of the declarations that name no subject.
auto keywords() -> const Words& {
    static const Words value = sorted(catalog_stems(
        "auto const noexcept static constexpr inline struct class template typename requires std span "
        "vector optional string view size t int double bool float function result int64 uint64 int32 uint32 "
        "array tuple pair complex expected void unsigned long char map set variant operator"));
    return value;
}
auto has(const Words& words, const std::string& word) -> bool { return std::ranges::binary_search(words, word); }

auto is_name(char c) -> bool {
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_';
}
auto trim(std::string_view text) -> std::string_view {
    const auto first = text.find_first_not_of(' ');
    return first == std::string_view::npos ? std::string_view{} : text.substr(first, text.find_last_not_of(' ') - first + 1);
}
// The place after the bracket that closes the one before `text`; its size when there is none.
auto closing(std::string_view text) -> std::size_t {
    int depth = 1;
    std::size_t at = 0;
    for (const char c : text) {
        depth += c == '(' || c == '<' || c == '{' ? 1 : c == ')' || c == '>' || c == '}' ? -1 : 0;
        if (depth == 0) {
            return at;
        }
        ++at;
    }
    return at;
}
auto parts_of(std::string_view text) -> std::vector<std::string_view> {
    std::vector<std::string_view> out;
    int depth = 0;
    std::size_t start = 0;
    std::size_t at = 0;
    for (const char c : text) {
        depth += c == '(' || c == '<' || c == '{' ? 1 : c == ')' || c == '>' || c == '}' ? -1 : 0;
        if (c == ',' && depth == 0) {
            out.push_back(trim(text.substr(start, at - start)));
            start = at + 1;
        }
        ++at;
    }
    out.push_back(trim(text.substr(start)));
    std::erase(out, std::string_view{});
    return out;
}

// The kind of a C++ type, as a short word: a matrix is a matrix, whatever its class and its numbers.
auto kind_of(std::string_view type, int depth = 0) -> std::string {
    // Namespaces, qualifiers and references say nothing here.
    std::string text;
    for (std::string_view rest = type; !rest.empty();) {
        const auto size = static_cast<std::size_t>(std::ranges::find_if_not(rest, is_name) - rest.begin());
        if (size == 0) {
            if (rest.front() != '&' && rest.front() != ':' && rest.front() != '.' && (rest.front() != ' ' || (!text.empty() && text.back() != ' '))) {
                text += rest.front();
            }
            rest.remove_prefix(1);
            continue;
        }
        const auto word = rest.substr(0, size);
        const auto after = rest.substr(size);
        if (word != "const" && word != "constexpr" && word != "static" && word != "std" && word != "nimblecas" &&
            !after.starts_with("::")) {
            text += word;
        }
        rest = after;
    }
    std::string_view plain = trim(text);
    if (plain == "auto" || plain.starts_with("function<") || plain.starts_with("function <")) {
        return "function";
    }
    const auto open = plain.find('<');
    const auto head = trim(plain.substr(0, open));
    if (open != std::string_view::npos && depth < 8) {
        const auto inside = plain.substr(open + 1, closing(plain.substr(open + 1)));
        const auto arguments = parts_of(inside);
        if (arguments.empty()) {
            return std::string{head};
        }
        if (head == "Result" || head == "optional" || head == "expected") {
            return kind_of(arguments.front(), depth + 1);
        }
        if (head == "vector" || head == "span" || head == "array" || head == "initializer_list" || head == "List") {
            const auto of = kind_of(arguments.front(), depth + 1);
            return of == "vector" ? "matrix" : of == "number" ? "vector" : "list of " + of;
        }
        if (head == "complex") {
            return "number";
        }
    }
    constexpr auto numbers = std::to_array<std::string_view>(
        {"int", "unsigned", "double", "float", "size_t", "ptrdiff_t", "int64_t", "uint64_t", "int32_t", "uint32_t", "BigInt",
         "Rational", "BigRational", "BigFloat", "BigDecimal", "DoubleDouble", "Complex", "complex", "S", "T", "Real"});
    constexpr auto polynomials =
        std::to_array<std::string_view>({"Polynomial", "RationalPoly", "BigRationalPoly", "Coefficients", "Poly"});
    constexpr auto vectors =
        std::to_array<std::string_view>({"Vector", "RationalVector", "RealVector", "ComplexVector", "BigVector"});
    if (plain == "string" || plain == "string_view" || plain == "char") {
        return "text";
    }
    return plain == "bool"                               ? "truth"
           : plain.ends_with("Matrix")                   ? "matrix"
           : std::ranges::contains(numbers, plain)       ? "number"
           : std::ranges::contains(polynomials, plain)   ? "polynomial"
           : std::ranges::contains(vectors, plain)       ? "vector"
           : head.empty()                                ? "nothing"
                                                         : std::string{head};
}

struct Shape {
    std::vector<std::string> parameters;  // sorted; those without a default
    std::string result;
};
enum class Form { function, type, unknown };

struct Compared {
    std::string module_name;
    std::string name;
    Words words;
    Words text;
    Shape shape{};
    Form form{Form::unknown};
    bool member{false};
    std::size_t entry{0};
};

// The shape of the function that a declaration declares; nullopt for a type.
auto shape_of(std::string_view signature) -> std::optional<Shape> {
    std::string code{signature};
    // An arrow would close a bracket for the scans below.
    for (auto at = code.find("->"); at != std::string::npos; at = code.find("->", at)) {
        code.replace(at, 2, "\x01");
    }
    const std::string_view text = code;
    for (auto at = text.find("auto "); at != std::string_view::npos; at = text.find("auto ", at + 1)) {
        const auto rest = text.substr(at + 5);
        const auto name = static_cast<std::size_t>(std::ranges::find_if_not(rest, is_name) - rest.begin());
        const auto after = trim(rest.substr(name));
        const auto arrow = rest.rfind('\x01');
        if (name == 0 || !after.starts_with('(') || arrow == std::string_view::npos || (at > 0 && is_name(text.at(at - 1)))) {
            continue;
        }
        Shape out;
        for (auto parameter : parts_of(after.substr(1, closing(after.substr(1))))) {
            if (parameter.contains('=')) {
                continue;
            }
            // Without the name of the parameter: `const Matrix& a`, `double x`.
            const auto last = parameter.find_last_of(" &>");
            if (last != std::string_view::npos && last + 1 < parameter.size()) {
                parameter = parameter.substr(0, last + 1);
            }
            out.parameters.push_back(kind_of(parameter));
        }
        std::ranges::sort(out.parameters);
        const auto result = trim(rest.substr(arrow + 1));
        out.result = kind_of(result.substr(0, result.find(" requires ")));
        return out;
    }
    return std::nullopt;
}

auto compared(std::string_view module_name, std::string_view name, std::string_view signature, std::string_view comment)
    -> Compared {
    const auto last = name.substr(name.rfind(':') + 1);  // npos + 1 is 0
    const auto all = sorted(stems_of(last));
    Compared out{.module_name = std::string{module_name}, .name = std::string{name}, .words = all, .text = sorted(stems_of(comment))};
    std::erase_if(out.words, [](const std::string& w) { return has(manner(), w); });
    if (out.words.empty()) {
        out.words = all;
    }
    std::erase_if(out.text, [](const std::string& w) { return w.size() < 2 || catalog_is_common(w) || has(keywords(), w); });
    out.member = name.contains("::");
    if (auto shape = shape_of(signature)) {
        out.shape = std::move(*shape);
        out.form = Form::function;
        if (out.member && !signature.starts_with("static ")) {
            out.shape.parameters.push_back(kind_of(name.substr(0, name.find("::"))));
            std::ranges::sort(out.shape.parameters);
        }
    } else {
        out.form = signature.empty() ? Form::unknown : Form::type;
    }
    return out;
}

// The number of elements in both and in either of two sorted lists that may repeat elements.
auto shared(const std::vector<std::string>& a, const std::vector<std::string>& b) -> std::pair<double, double> {
    std::vector<std::string> both;
    std::ranges::set_intersection(a, b, std::back_inserter(both));
    const auto count = static_cast<double>(both.size());
    return {count, static_cast<double>(a.size() + b.size()) - count};
}

class Likeness {
public:
    Likeness() {
        std::set<std::pair<std::string_view, std::string_view>> seen;
        std::size_t number = 0;
        for (const auto& entry : catalog_entries()) {
            const std::size_t at = number++;
            const auto last = entry.name.substr(entry.name.rfind(':') + 1);
            const bool data = entry.signature.starts_with("struct ") || entry.signature.contains("> struct ");
            if (data || catalog_is_conventional(last) || !seen.emplace(entry.module_name, entry.name).second) {
                continue;
            }
            if (const auto owner = entry.name.find("::"); owner != std::string_view::npos) {
                const auto kind = kind_of(entry.name.substr(0, owner));
                if (kind != "number" && kind != "polynomial" && kind != "vector" && kind != "matrix") {
                    continue;
                }
            }
            all_.push_back(compared(entry.module_name, entry.name, entry.signature, entry.description));
            all_.back().entry = at;
        }
        std::size_t place = 0;
        for (const auto& d : all_) {
            Words words = d.words;
            words.append_range(d.text);
            for (const auto& word : sorted(std::move(words))) {
                ++found_[word];
            }
            for (const auto& word : d.words) {
                by_word_[word].push_back(place);
            }
            ++place;
        }
    }

    [[nodiscard]] auto near(const Compared& a, double least) const -> std::vector<CatalogLikeness> {
        std::set<std::size_t> places;
        for (const auto& word : a.words) {
            if (const auto at = by_word_.find(word); at != by_word_.end()) {
                places.insert_range(at->second);
            }
        }
        std::vector<CatalogLikeness> out;
        const auto entries = catalog_entries();
        for (const std::size_t place : places) {
            const Compared& b = all_.at(place);
            const bool same = a.module_name == b.module_name && a.name == b.name;
            const bool fit = a.form == Form::unknown || a.form == b.form;
            if (same || !fit || (a.member && b.member)) {
                continue;
            }
            // Rounded to a millionth, so that the order of a sum does not decide a tie.
            if (const double likeness = std::floor(score(a, b) * 1e6 + 0.5) / 1e6; likeness >= least) {
                out.push_back({.entry = entries.subspan(b.entry).front(), .likeness = likeness});
            }
        }
        std::ranges::sort(out, [](const CatalogLikeness& x, const CatalogLikeness& y) {
            return x.likeness != y.likeness ? x.likeness > y.likeness
                                            : std::tie(x.entry.module_name, x.entry.name) < std::tie(y.entry.module_name, y.entry.name);
        });
        return out;
    }

private:
    [[nodiscard]] auto rare(const std::string& word) const -> double {
        const auto at = found_.find(word);
        const double count = at == found_.end() ? 0.0 : static_cast<double>(at->second);
        return std::log(1.0 + static_cast<double>(all_.size()) / (1.0 + count));
    }
    [[nodiscard]] auto weight(const Words& words) const -> double {
        return std::ranges::fold_left(words, 0.0, [this](double sum, const std::string& w) { return sum + rare(w); });
    }
    [[nodiscard]] auto weight_of_both(const Words& a, const Words& b) const -> double {
        return std::ranges::fold_left(a, 0.0, [&](double sum, const std::string& w) { return has(b, w) ? sum + rare(w) : sum; });
    }
    [[nodiscard]] auto alike(const Words& a, const Words& b) const -> double {
        const double both = weight_of_both(a, b);
        return both > 0.0 ? both / (weight(a) + weight(b) - both) : 0.0;
    }
    [[nodiscard]] auto score(const Compared& a, const Compared& b) const -> double {
        const double name = alike(a.words, b.words);
        double text = kUnsaid * name;
        if (!a.text.empty() && !b.text.empty()) {
            // A long and a short comment about the same thing share little of the whole.
            text = std::max(alike(a.text, b.text), 0.8 * weight_of_both(a.text, b.text) / std::min(weight(a.text), weight(b.text)));
        }
        if (a.form == Form::unknown) {
            return (kName * name + kText * text) / (kName + kText);
        }
        double shape = 0.5;  // two types
        if (a.form == Form::function) {
            const auto [both, either] = shared(a.shape.parameters, b.shape.parameters);
            shape = 0.6 * (either > 0.0 ? both / either : 1.0) + (a.shape.result == b.shape.result ? 0.4 : 0.0);
        }
        return kName * name + kText * text + kShape * shape;
    }

    std::vector<Compared> all_;
    std::unordered_map<std::string, std::size_t> found_;
    std::unordered_map<std::string, std::vector<std::size_t>> by_word_;
};
auto likeness() -> const Likeness& {
    static const Likeness value;
    return value;
}

// The comments and the code of a declaration, each on one line.
auto comment_and_code(std::string_view text) -> std::pair<std::string, std::string> {
    std::string comment;
    std::string code;
    for (const auto part : text | std::views::split('\n')) {
        const std::string_view line{part};
        const auto mark = std::min(line.find("//"), line.size());
        code += std::format("{} ", line.substr(0, mark));
        const auto said = line.substr(mark);
        comment += std::format("{} ", said.substr(std::min(said.find_first_not_of('/'), said.size())));
    }
    std::ranges::replace_if(code, [](char c) { return c == '\t' || c == '\r'; }, ' ');
    const auto again = std::ranges::unique(code, [](char a, char b) { return a == ' ' && b == ' '; });
    code.erase(again.begin(), again.end());
    while (!code.empty() && (code.back() == ' ' || code.back() == ';' || code.back() == '{')) {
        code.pop_back();
    }
    return {std::move(comment), std::move(code)};
}
// The name after a keyword, when the text has it as a word.
auto name_after(std::string_view text, std::string_view key) -> std::string_view {
    for (auto at = text.find(key); at != std::string_view::npos; at = text.find(key, at + 1)) {
        const auto rest = text.substr(at + key.size());
        const auto name = rest.substr(0, static_cast<std::size_t>(std::ranges::find_if_not(rest, is_name) - rest.begin()));
        if (!name.empty() && (at == 0 || !is_name(text.at(at - 1)))) {
            return name;
        }
    }
    return {};
}

}  // namespace

auto catalog_areas() -> std::span<const CatalogArea> { return registry().areas; }
auto catalog_features() -> std::span<const CatalogFeature> { return registry().features; }

auto catalog_features_of(std::string_view area_or_module) -> std::vector<CatalogFeature> {
    const auto alike = [](std::string_view a, std::string_view b) {
        const auto small = [](char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c + ('a' - 'A')) : c; };
        return std::ranges::equal(a, b, {}, small, small);
    };
    const bool module_named = catalog_module(area_or_module).has_value();
    return registry().features | std::views::filter([&](const CatalogFeature& f) {
               return module_named ? f.module_name == area_or_module : alike(f.area, area_or_module);
           }) |
           std::ranges::to<std::vector>();
}

auto catalog_feature_of(const CatalogEntry& entry) -> std::optional<CatalogFeature> {
    const auto entries = catalog_entries();
    const auto own = catalog_of(entry.module_name);
    const auto found = std::ranges::find(own, entry);
    if (found == own.end()) {
        return std::nullopt;
    }
    const auto start = std::ranges::lower_bound(entries, entry.module_name, {}, &CatalogEntry::module_name) - entries.begin();
    return registry().features.at(registry().feature_of.at(static_cast<std::size_t>(start + (found - own.begin()))));
}

auto catalog_providers(std::string_view question, std::size_t limit) -> std::vector<CatalogProvider> {
    std::vector<CatalogProvider> out;
    for (const auto& match : catalog_search(question, 40)) {
        const auto feature = catalog_feature_of(match.entry);
        if (!feature) {
            continue;
        }
        const auto known = std::ranges::find_if(out, [&feature](const CatalogProvider& p) {
            return p.feature.module_name == feature->module_name && p.feature.title == feature->title;
        });
        if (known != out.end()) {
            known->declarations.push_back(match.entry);
        } else if (out.size() < limit) {
            out.push_back({.feature = *feature, .score = match.score, .declarations = {match.entry}});
        }
    }
    return out;
}

auto catalog_similar(std::string_view text, std::size_t limit, double least) -> std::vector<CatalogLikeness> {
    text = text.substr(0, 10'000);
    const auto cut = [&](std::vector<CatalogLikeness> found) {
        found.resize(std::min(found.size(), limit));
        return found;
    };
    const auto asked = trim(text);
    const auto dot = asked.rfind('.');
    for (const auto& entry : catalog_lookup(dot == std::string_view::npos ? asked : asked.substr(dot + 1))) {
        if (dot == std::string_view::npos || entry.module_name == asked.substr(0, dot)) {
            return cut(likeness().near(compared(entry.module_name, entry.name, entry.signature, entry.description), least));
        }
    }
    const auto [comment, code] = comment_and_code(asked);
    if (const auto shape = shape_of(code)) {
        return cut(likeness().near(compared("", name_after(code, "auto "), code, comment), least));
    }
    for (const std::string_view key : {"class ", "struct "}) {
        if (const auto name = name_after(code, key); !name.empty() && !comment.starts_with(code)) {
            return cut(likeness().near(compared("", name, "class " + std::string{name}, comment), least));
        }
    }
    if (std::ranges::all_of(asked, [](char c) { return is_name(c) || c == '.' || c == ':'; })) {
        return cut(likeness().near(compared("", dot == std::string_view::npos ? asked : asked.substr(dot + 1), "", ""), least));
    }
    return {};
}

}  // namespace nimblecas
