// The search of nimblecas.catalog: word forms, synonyms, the index, and ranking.
// @author Olumuyiwa Oluwasanmi
//
// This is the search of scripts/catalog_index.py over the index which that script makes: the same
// steps, constants and integer arithmetic, so that both give the same answers. A change here is a
// change there; catalog_tests and `catalog.py questions` ask both the same questions.

module nimblecas.catalog;

import std;

namespace nimblecas {

namespace {

// A posting is three characters: two digits for the place of the declaration in its module (0 is
// the module itself) and one for the weight, each a printable character from '!' on.
constexpr std::uint32_t kBase = 90;
constexpr char kFirst = '!';
constexpr std::uint32_t kLevels = kBase - 1;

// Ranking, in hundredths unless it says otherwise.
constexpr double kScale = 64.0;  // of the logarithm that measures how rare a word is
constexpr std::uint32_t kModulePart = 60;
constexpr std::uint32_t kSynonym = 90;
constexpr std::uint32_t kNeighbour = 70;
constexpr std::uint32_t kCommon = 25;
constexpr std::uint32_t kMember = 75;
constexpr std::uint32_t kClass = 85;
constexpr std::uint32_t kPlainType = 65;
constexpr std::uint32_t kNoted = 15;
constexpr std::uint32_t kExact = 150;
constexpr std::uint32_t kInside = 130;
constexpr std::uint32_t kFull = 500;  // in thousandths
constexpr std::size_t kCandidates = 60;
constexpr std::size_t kMaxWords = 32;

using Phrase = std::vector<std::string>;

auto is_upper(char c) -> bool { return c >= 'A' && c <= 'Z'; }
auto is_lower(char c) -> bool { return c >= 'a' && c <= 'z'; }
auto is_digit(char c) -> bool { return c >= '0' && c <= '9'; }

auto pieces(std::string_view text, char separator) -> std::vector<std::string_view> {
    return text | std::views::split(separator) |
           std::views::transform([](auto part) { return std::string_view{part}; }) | std::ranges::to<std::vector>();
}
auto trimmed(std::string_view text) -> std::string_view {
    const auto first = text.find_first_not_of(" \r");
    return first == std::string_view::npos ? std::string_view{} : text.substr(first, text.find_last_not_of(" \r") - first + 1);
}
// The words of a line that are separated by single spaces.
auto fields_of(std::string_view line) -> std::vector<std::string_view> {
    auto out = pieces(line, ' ');
    std::erase(out, std::string_view{});
    return out;
}

// --- Words -------------------------------------------------------------------

struct Suffix {
    std::string_view ending;
    std::string_view replacement;
    std::size_t least{0};  // letters that must remain before the ending
};

// What config/catalog_words.txt says.
class Words {
public:
    explicit Words(std::string_view text) {
        std::string_view section;
        std::vector<std::string_view> groups;
        std::vector<std::string_view> common;
        for (const auto whole : pieces(text, '\n')) {
            const auto line = trimmed(whole);
            if (line.starts_with('[')) {
                section = line;
            } else if (line.empty() || line.starts_with('#')) {
                continue;
            } else if (section == "[synonyms]") {
                groups.push_back(line);
            } else if (section == "[common]") {
                common.append_range(fields_of(line));
            } else if (section == "[conventional]") {
                conventional_.insert_range(fields_of(line));
            } else if (const auto parts = fields_of(line); section == "[forms]" && parts.size() == 2) {
                forms_.emplace(parts.front(), parts.back());
            } else if (section == "[suffixes]" && parts.size() == 3) {
                Suffix rule{.ending = parts.front(), .replacement = parts.at(1)};
                rule.replacement = rule.replacement == "-" ? std::string_view{} : rule.replacement;
                std::size_t least = 0;
                for (const char c : parts.back()) {
                    least = least * 10 + static_cast<std::size_t>(c - '0');
                }
                rule.least = least;
                suffixes_.push_back(rule);
            }
        }
        for (const auto word : common) {
            common_.insert(stem(std::string{word}));
        }
        for (const auto line : groups) {
            const auto group = pieces(line.substr(line.starts_with('=') ? 1 : 0), ',') | std::views::transform([this](std::string_view p) { return stems(p); }) |
                               std::ranges::to<std::vector>();
            if (line.starts_with('=')) {
                for (const auto& phrase : group) {
                    for (const auto& word : phrase) {
                        meaning_.insert_or_assign(word, group.front().front());
                    }
                }
            }
            for (const auto& phrase : group) {
                auto& others = synonyms_[phrase];
                for (const auto& other : group) {
                    if (other != phrase && !std::ranges::contains(others, other)) {
                        others.push_back(other);
                    }
                }
                longest_ = std::max(longest_, phrase.size());
            }
        }
    }

    // The form that stands for all forms of a word.
    [[nodiscard]] auto stem(std::string word) const -> std::string {
        for (int pass = 0; pass < 4; ++pass) {
            if (const auto form = forms_.find(std::string_view{word}); form != forms_.end()) {
                return std::string{form->second};
            }
            const auto rule = std::ranges::find_if(suffixes_, [&word](const Suffix& s) {
                return word.ends_with(s.ending) && word.size() - s.ending.size() >= s.least;
            });
            if (rule == suffixes_.end() || rule->ending == rule->replacement) {
                break;
            }
            word.resize(word.size() - rule->ending.size());
            word += rule->replacement;
        }
        return word;
    }

    // The words of a text or a name in small letters, split at underscores, capitals and everything that is not an
    // ASCII letter or digit.
    [[nodiscard]] static auto parts(std::string_view text) -> Phrase {
        Phrase out;
        const auto length = [&text](auto is) {
            return static_cast<std::size_t>(std::ranges::find_if_not(text, is) - text.begin());
        };
        while (!text.empty()) {
            const std::size_t capitals = length(is_upper);
            const auto rest = text.substr(capitals);
            // "HTTPServer" is "http" and "server": the last capital belongs to the next word.
            std::size_t size = capitals > 1 && !rest.empty() && is_lower(rest.front()) ? capitals - 1 : capitals;
            if (size == capitals) {
                if (capitals <= 1) {
                    size += static_cast<std::size_t>(std::ranges::find_if_not(rest, is_lower) - rest.begin());
                }
                const auto tail = text.substr(size);
                size += static_cast<std::size_t>(std::ranges::find_if_not(tail, is_digit) - tail.begin());
            }
            if (size == 0) {
                text.remove_prefix(1);
                continue;
            }
            out.push_back(text.substr(0, size) | std::views::transform([](char c) {
                              return is_upper(c) ? static_cast<char>(c + ('a' - 'A')) : c;
                          }) |
                          std::ranges::to<std::string>());
            text.remove_prefix(size);
        }
        return out;
    }

    // Their stems.
    [[nodiscard]] auto stems(std::string_view text) const -> Phrase {
        Phrase out = parts(text);
        std::ranges::transform(out, out.begin(), [this](std::string& word) { return stem(std::move(word)); });
        return out;
    }

    [[nodiscard]] auto is_common(const std::string& stem) const -> bool { return common_.contains(stem); }
    [[nodiscard]] auto is_conventional(std::string_view name) const -> bool { return conventional_.contains(name); }
    [[nodiscard]] auto meaning(const std::string& stem) const -> std::string {
        const auto found = meaning_.find(stem);
        return found == meaning_.end() ? stem : found->second;
    }
    [[nodiscard]] auto longest_phrase() const -> std::size_t { return longest_; }
    // The phrases that mean the same; nullopt for one that the table does not have.
    [[nodiscard]] auto synonyms(const Phrase& phrase) const -> std::optional<std::span<const Phrase>> {
        const auto found = synonyms_.find(phrase);
        return found == synonyms_.end() ? std::nullopt : std::optional{std::span<const Phrase>{found->second}};
    }

private:
    std::unordered_map<std::string_view, std::string_view> forms_;
    std::vector<Suffix> suffixes_;
    std::set<std::string, std::less<>> common_;
    std::set<std::string_view> conventional_;
    std::map<std::string, std::string> meaning_;
    std::map<Phrase, std::vector<Phrase>> synonyms_;
    std::size_t longest_{1};
};

auto words() -> const Words& {
    static const Words value{catalog_words()};
    return value;
}

// --- The index ---------------------------------------------------------------

struct Posting {
    std::uint32_t place{0};  // the number of a declaration, or of a module
    std::uint32_t level{0};
};
struct Range {
    std::uint32_t begin{0};
    std::uint32_t end{0};
};
struct Term {
    std::string_view word;
    std::uint32_t letters{0};  // which letters occur, a bit for each
    Range declarations{};      // in Index::postings_
    Range modules{};
};

auto letters_of(std::string_view word) -> std::uint32_t {
    return std::ranges::fold_left(word, 0U, [](std::uint32_t set, char c) {
        return set | (is_lower(c) ? 1U << static_cast<unsigned>(c - 'a') : 1U << 26U);
    });
}

struct Distance {
    std::size_t whole{0};      // of b from a: letters changed, missing, added or exchanged with the next
    std::size_t beginning{0};  // of b from the nearest beginning of a
};
auto distance_of(std::string_view a, std::string_view b) -> Distance {
    std::vector<std::size_t> before;
    std::vector<std::size_t> row(b.size() + 1);
    std::ranges::iota(row, std::size_t{0});
    std::vector<std::size_t> after(b.size() + 1);
    std::optional<char> last_a;
    std::size_t beginning = b.size();
    std::size_t i = 0;
    for (const char x : a) {
        after.front() = ++i;
        std::optional<char> last_b;
        // Neighbouring cells of the rows as a walk of iterators, so that no index is computed.
        auto left = after.begin();
        auto above = row.begin();
        auto two_back = before.begin();
        for (const char y : b) {
            const std::size_t diagonal = *above++;
            std::size_t cost = std::min({*above + 1, *left + 1, diagonal + (x == y ? 0U : 1U)});
            if (last_a && last_b) {
                if (x == *last_b && *last_a == y) {
                    cost = std::min(cost, *two_back + 1);
                }
                ++two_back;
            }
            *++left = cost;
            last_b = y;
        }
        before = row;
        std::swap(row, after);
        last_a = x;
        beginning = std::min(beginning, row.back());
    }
    return {.whole = row.back(), .beginning = beginning};
}

// A phrase that may stand for a part of the question, with its weight.
struct Form {
    Phrase phrase;
    std::uint32_t weight{100};
};
using Part = std::vector<Form>;

class Index {
public:
    Index() {
        const auto entries = catalog_entries();
        std::unordered_map<std::string_view, std::uint32_t> known;
        known.reserve(1U << 15U);
        struct Line {
            std::uint32_t term;
            std::uint32_t module_number;
            std::string_view posts;
        };
        std::vector<Line> lines;
        kinds_.reserve(entries.size());
        for (const auto& entry : entries) {
            kinds_.push_back(kind_of(entry));
        }
        const auto records = catalog_index_records();
        for (const std::string_view record : records) {
            const auto number = static_cast<std::uint32_t>(starts_.size());
            auto rest = record;
            const auto next_line = [&rest] {
                const auto end = std::min(rest.find('\n'), rest.size());
                const auto line = rest.substr(0, end);
                rest.remove_prefix(std::min(end + 1, rest.size()));
                return line;
            };
            // The first line has the name of the module, and the declarations that a coverage page
            // or a guide points to.
            const auto head = next_line();
            const auto tab = head.find('\t');
            const auto own = catalog_of(head.substr(0, tab));
            // Declarations are ordered by the name of their module.
            const auto start = static_cast<std::size_t>(
                std::ranges::lower_bound(entries, head.substr(0, tab), {}, &CatalogEntry::module_name) - entries.begin());
            starts_.push_back({static_cast<std::uint32_t>(start), static_cast<std::uint32_t>(start + own.size())});
            for (auto marks = head.substr(tab + 1); marks.size() >= 2; marks.remove_prefix(2)) {
                const std::size_t at = start + place_of(marks) - 1;
                if (at < kinds_.size()) {
                    kinds_.at(at) += kNoted;
                }
            }
            while (!rest.empty()) {
                const auto line = next_line();
                const auto cut = line.find('\t');
                const auto word = line.substr(0, cut);
                const auto [found, added] = known.try_emplace(word, static_cast<std::uint32_t>(terms_.size()));
                if (added) {
                    terms_.push_back({.word = word, .letters = letters_of(word)});
                }
                lines.push_back({found->second, number, line.substr(cut + 1)});
            }
        }
        fill(lines);
        // By the alphabet, for the words that begin with something.
        std::ranges::sort(terms_, {}, &Term::word);
        rarity_ = terms_ | std::views::transform([this](const Term& t) { return rarity_of(t); }) | std::ranges::to<std::vector>();
    }

    [[nodiscard]] auto search(std::string_view query, std::size_t limit) const -> std::vector<CatalogMatch> {
        const auto parts = segments(query);
        if (parts.empty()) {
            return {};
        }
        const std::size_t size = kinds_.size();
        std::vector<std::uint32_t> totals(size);
        std::vector<std::uint32_t> covered(size);
        std::vector<std::uint32_t> best(size);
        std::vector<std::uint32_t> sums(size);
        std::vector<std::uint32_t> levels(size);
        std::uint32_t whole = 0;
        for (const Part& forms : parts) {
            const std::uint32_t own = rarity(forms.front().phrase);
            whole += own;
            std::ranges::fill(best, 0U);
            for (const auto& [phrase, weight] : forms) {
                std::ranges::fill(sums, 0U);
                for (const auto& word : phrase) {
                    add(word, levels, sums);
                }
                // In thousandths of the best possible for this form.
                const auto factor = static_cast<std::uint32_t>((std::uint64_t{weight} * 10U << 20U) / (std::uint64_t{rarity(phrase)} * kLevels));
                for (auto&& [most, sum] : std::views::zip(best, sums)) {
                    most = std::max(most, sum * factor >> 20U);
                }
            }
            for (auto&& [total, cover, share] : std::views::zip(totals, covered, best)) {
                total += own * share;
                cover += own * std::min(1000U, share * 4U);
            }
        }
        return ranked(parts, totals, covered, whole, limit);
    }

private:
    // The number of a two-digit place; the text has at least two characters.
    static auto place_of(std::string_view digits) -> std::uint32_t {
        const auto digit = [](char c) { return static_cast<std::uint32_t>(c - kFirst); };
        return digit(digits.front()) * kBase + digit(digits.substr(1).front());
    }
    static auto kind_of(const CatalogEntry& entry) -> std::uint32_t {
        auto signature = entry.signature;
        if (entry.name.contains("::")) {
            return kMember;
        }
        if (signature.starts_with("template <")) {
            for (const std::string_view key : {"> struct ", "> class "}) {
                if (const auto at = signature.rfind(key); at != std::string_view::npos) {
                    signature.remove_prefix(at + 2);
                    break;
                }
            }
        }
        return signature.starts_with("struct ") ? kPlainType : signature.starts_with("class ") ? kClass : 100U;
    }

    // Puts the postings of each term together: declarations first, then modules.
    auto fill(const auto& lines) -> void {
        for (const auto& line : lines) {
            Term& term = terms_.at(line.term);
            const auto count = static_cast<std::uint32_t>(line.posts.size() / 3);
            const bool of_module = line.posts.size() >= 3 && place_of(line.posts) == 0;
            term.declarations.end += count - (of_module ? 1U : 0U);
            term.modules.end += of_module ? 1U : 0U;
        }
        std::uint32_t at = 0;
        for (Term& term : terms_) {
            for (const auto range : {std::ref(term.declarations), std::ref(term.modules)}) {
                const std::uint32_t count = range.get().end;
                range.get() = {at, at};
                at += count;
            }
        }
        postings_.resize(at);
        for (const auto& line : lines) {
            Term& term = terms_.at(line.term);
            for (auto posts = line.posts; posts.size() >= 3; posts.remove_prefix(3)) {
                const auto place = place_of(posts);
                const auto level = static_cast<std::uint32_t>(posts.at(2) - kFirst);
                if (place == 0) {
                    postings_.at(term.modules.end++) = {line.module_number, level};
                } else {
                    postings_.at(term.declarations.end++) = {starts_.at(line.module_number).begin + place - 1, level};
                }
            }
        }
    }

    [[nodiscard]] auto posts(Range range) const -> std::span<const Posting> {
        return std::span{postings_}.subspan(range.begin, range.end - range.begin);
    }
    [[nodiscard]] auto find(std::string_view word) const -> std::optional<std::size_t> {
        const auto found = std::ranges::lower_bound(terms_, word, {}, &Term::word);
        return found != terms_.end() && found->word == word
                   ? std::optional{static_cast<std::size_t>(found - terms_.begin())}
                   : std::nullopt;
    }
    // The logarithm of (declarations / declarations with the word); a page counts for four.
    [[nodiscard]] auto rarity_of(const Term& term) const -> std::uint32_t {
        return rarity_of(term.word, posts(term.declarations).size() + 4 * posts(term.modules).size());
    }
    [[nodiscard]] auto rarity_of(std::string_view word, std::size_t found) const -> std::uint32_t {
        const double all = static_cast<double>(kinds_.size()) + 0.5;
        const auto value = static_cast<std::uint32_t>(kScale * std::log(1.0 + all / (static_cast<double>(found) + 0.5)) + 0.5);
        return std::max(1U, words().is_common(std::string{word}) ? value * kCommon / 100U : value);
    }
    [[nodiscard]] auto rarity(const Phrase& phrase) const -> std::uint32_t {
        return std::ranges::fold_left(phrase, 0U, [this](std::uint32_t sum, const std::string& word) {
            const auto at = find(word);
            return sum + (at ? rarity_.at(*at) : rarity_of(word, 0));
        });
    }

    // Adds what one word contributes to each declaration. `levels` is scratch.
    auto add(std::string_view word, std::vector<std::uint32_t>& levels, std::vector<std::uint32_t>& sums) const -> void {
        const auto at = find(word);
        if (!at) {
            return;
        }
        const Term& term = terms_.at(*at);
        const std::uint32_t rare = rarity_.at(*at);
        std::ranges::fill(levels, 0U);
        for (const auto& [number, level] : posts(term.modules)) {
            const auto [begin, end] = starts_.at(number);
            std::ranges::fill(std::span{levels}.subspan(begin, end - begin), level * kModulePart / 100U);
        }
        for (const auto& [entry, level] : posts(term.declarations)) {
            levels.at(entry) = std::max(levels.at(entry), level);
        }
        for (auto&& [sum, level] : std::views::zip(sums, levels)) {
            sum += rare * level;
        }
    }

    // A word that is not in the index as two that are: "nullspace".
    [[nodiscard]] auto split(const std::string& word) const -> Phrase {
        if (word.size() < 6 || find(word) || words().synonyms({word})) {
            return {word};
        }
        std::size_t most = 0;
        Phrase out{word};
        for (std::size_t at = 3; at + 2 < word.size(); ++at) {
            Phrase halves{words().stem(word.substr(0, at)), words().stem(word.substr(at))};
            const auto counts = halves | std::views::transform([this](const std::string& half) {
                                    const auto found = find(half);
                                    return found ? posts(terms_.at(*found).declarations).size() : 0;
                                });
            const std::size_t size = std::ranges::min(counts);
            if (size >= 5 && size > most) {
                most = size;
                out = std::move(halves);
            }
        }
        return out;
    }

    // Stems of the index that belong to a whole word one typing error away from `raw`, for an error in the
    // ending, which the stem has lost or kept in part: "raditaion".
    [[nodiscard]] auto repaired(const std::string& raw) const -> Phrase {
        std::map<std::string, std::ptrdiff_t> found;  // with the number of its uses
        const auto attempt = [&](std::string word) {
            auto stem = words().stem(std::move(word));
            if (const auto at = find(stem)) {
                found.emplace(std::move(stem), std::ranges::ssize(posts(terms_.at(*at).declarations)));
            }
        };
        constexpr std::string_view letters = "abcdefghijklmnopqrstuvwxyz";
        for (std::size_t at = 0; at <= raw.size(); ++at) {
            const auto before = raw.substr(0, at);
            const auto after = raw.substr(at);
            if (after.size() > 1) {
                std::string exchanged = after;
                std::ranges::swap(exchanged.at(0), exchanged.at(1));
                attempt(before + exchanged);
            }
            if (!after.empty()) {
                attempt(before + after.substr(1));
            }
            for (const char c : letters) {
                attempt(before + c + after);
                if (!after.empty()) {
                    attempt(before + c + after.substr(1));
                }
            }
        }
        std::vector<std::pair<std::ptrdiff_t, std::string>> ordered;
        for (const auto& [stem, uses] : found) {
            ordered.emplace_back(-uses, stem);
        }
        std::ranges::sort(ordered);
        return ordered | std::views::take(4) | std::views::values | std::ranges::to<Phrase>();
    }

    // Words of the index for one that is not in it: it begins them, or they are a typing error away. `raw`
    // is the word before it was reduced to its stem.
    [[nodiscard]] auto neighbours(const std::string& word, const std::string& raw) const -> Phrase {
        if (word.size() > 40) {
            return {};
        }
        std::vector<std::reference_wrapper<const Term>> found;
        if (word.size() >= 3) {
            const auto first = std::ranges::lower_bound(terms_, word, {}, [](const Term& t) { return t.word; });
            for (const Term& term : std::ranges::subrange(first, terms_.end())) {
                if (!term.word.starts_with(word)) {
                    break;
                }
                found.push_back(term);
            }
            std::ranges::sort(found, {}, [](const Term& t) { return std::pair{t.word.size(), t.word}; });
        }
        if (!found.empty() || word.size() < 4) {
            return texts(found);
        }
        const std::uint32_t letters = letters_of(word);
        for (std::size_t most = 1; most <= (word.size() < 8 ? 1U : 2U) && found.empty(); ++most) {
            for (const Term& term : terms_) {
                // A changed letter is at most one letter less and one more.
                const auto [shorter, longer] = std::pair{std::min(word.size(), term.word.size()), std::max(word.size(), term.word.size())};
                if (longer - shorter <= most && std::popcount(term.letters ^ letters) <= static_cast<int>(2 * most) &&
                    distance_of(word, term.word).whole <= most) {
                    found.push_back(term);
                }
            }
        }
        const auto uses = [this](const Term& t) { return std::ranges::ssize(posts(t.declarations)); };
        std::ranges::sort(found, {}, [&uses](const Term& t) { return std::pair{-uses(t), t.word}; });
        if (!found.empty()) {
            return texts(found);
        }
        if (raw.size() >= 6 && raw.size() <= 40) {
            if (auto close = repaired(raw); !close.empty()) {
                return close;
            }
        }
        if (word.size() < 7) {
            return {};
        }
        // The error may be in the ending, which a correct word has lost: "constellaiton" and "constell".
        for (const Term& term : terms_) {
            if (term.word.size() >= 5 && term.word.size() <= word.size() + 1 && word.size() <= term.word.size() + 7 &&
                std::popcount(term.letters & ~letters) <= 1 && distance_of(word, term.word).beginning <= 1) {
                found.push_back(term);
            }
        }
        std::ranges::sort(found, {}, [&uses](const Term& t) {
            return std::tuple{-std::ranges::ssize(t.word), -uses(t), t.word};
        });
        return texts(found);
    }

    // The words of the first four.
    static auto texts(const std::vector<std::reference_wrapper<const Term>>& found) -> Phrase {
        return found | std::views::take(4) | std::views::transform([](const Term& t) { return std::string{t.word}; }) |
               std::ranges::to<std::vector>();
    }

    // The question as parts, each with the phrases that mean the same.
    [[nodiscard]] auto segments(std::string_view query) const -> std::vector<Part> {
        // A typing error is corrected before phrases are looked up.
        Phrase plain;
        std::vector<Phrase> corrections;
        for (const auto& asked : Words::parts(query.substr(0, 1000)) | std::views::take(kMaxWords)) {
            const auto pieces = split(words().stem(asked));
            for (const auto& word : pieces) {
                auto close = find(word) || words().synonyms({word}) ? Phrase{}
                                                                    : neighbours(word, pieces.size() == 1 ? asked : std::string{});
                plain.push_back(close.empty() ? word : close.front());
                corrections.push_back(std::move(close));
            }
        }
        std::vector<Part> parts;
        std::span<const std::string> rest{plain};
        std::span<const Phrase> fixes{corrections};
        while (!rest.empty()) {
            std::size_t size = std::min(words().longest_phrase(), rest.size());
            while (size > 1 && !words().synonyms(rest.first(size) | std::ranges::to<Phrase>())) {
                --size;
            }
            Phrase phrase = rest.first(size) | std::ranges::to<Phrase>();
            const bool corrected = std::ranges::any_of(fixes.first(size), [](const Phrase& f) { return !f.empty(); });
            Part forms{{.phrase = phrase, .weight = corrected ? kNeighbour : 100U}};
            if (size == 1) {
                for (const auto& other : fixes.front() | std::views::drop(1)) {
                    forms.push_back({.phrase = {other}, .weight = kNeighbour});
                }
            }
            if (const auto others = words().synonyms(phrase)) {
                for (const auto& other : *others) {
                    forms.push_back({.phrase = other, .weight = kSynonym});
                }
            }
            // Two words that the library writes as one: "eigen values", "number theory".
            const auto next = rest.subspan(size);
            if (!next.empty()) {
                if (auto joined = phrase.back() + next.front(); find(joined)) {
                    forms.push_back({.phrase = {std::move(joined)}, .weight = 100U});
                }
            }
            parts.push_back(std::move(forms));
            rest = next;
            fixes = fixes.subspan(size);
        }
        return parts;
    }

    // Whether every word of a phrase that says something is among `own`.
    static auto within(const Phrase& phrase, const Phrase& own) -> bool {
        const auto has = [&own](const std::string& word) { return std::ranges::contains(own, word); };
        const auto telling = [](const std::string& word) { return !words().is_common(word); };
        return std::ranges::any_of(phrase, telling) ? std::ranges::all_of(phrase | std::views::filter(telling), has)
                                                    : std::ranges::all_of(phrase, has);
    }
    // For a name that says all that is asked and nothing else, or nothing else.
    static auto name_bonus(const std::vector<Part>& parts, const Phrase& own) -> std::uint32_t {
        const bool nothing_else = std::ranges::all_of(own, [&parts](const std::string& word) {
            return std::ranges::any_of(parts, [&word](const Part& forms) {
                return std::ranges::any_of(forms, [&word](const Form& form) {
                    return std::ranges::contains(form.phrase, word) &&
                           (!words().is_common(word) || std::ranges::all_of(form.phrase, [](const std::string& w) {
                               return words().is_common(w);
                           }));
                });
            });
        });
        if (!nothing_else) {
            return 100;
        }
        const bool all = std::ranges::all_of(parts, [&own](const Part& forms) {
            return std::ranges::any_of(forms, [&own](const Form& form) { return within(form.phrase, own); });
        });
        return all ? kExact : kInside;
    }

    [[nodiscard]] auto ranked(const std::vector<Part>& parts, const std::vector<std::uint32_t>& totals,
                              const std::vector<std::uint32_t>& covered, std::uint32_t whole, std::size_t limit) const
        -> std::vector<CatalogMatch> {
        struct Scored {
            std::uint32_t score;
            std::uint32_t entry;
            [[nodiscard]] auto before(const Scored& other) const -> bool {
                return score != other.score ? score > other.score : entry < other.entry;
            }
        };
        std::vector<Scored> scored;
        std::uint32_t number = 0;
        for (const auto& [total, cover, kind] : std::views::zip(totals, covered, kinds_)) {
            if (total >= whole) {
                const std::uint32_t score = total / whole * (kFull + (1000U - kFull) * (cover / whole) / 1000U) / 1000U;
                if (score > 0) {
                    scored.push_back({score * kind, number});
                }
            }
            ++number;
        }
        const auto before = [](const Scored& a, const Scored& b) { return a.before(b); };
        const auto candidates = std::ranges::next(scored.begin(), static_cast<std::ptrdiff_t>(std::min(kCandidates, scored.size())));
        std::ranges::partial_sort(scored, candidates, before);
        const auto entries = catalog_entries();
        for (auto& [score, entry] : scored | std::views::take(kCandidates)) {
            score = score * name_bonus(parts, words().stems(entries.subspan(entry).front().name)) / 100U;
        }
        std::ranges::sort(scored | std::views::take(kCandidates), before);
        // Overloads have one place, so a limit below kCandidates may need the rest too.
        std::vector<CatalogMatch> out;
        std::set<std::pair<std::string_view, std::string_view>> names;
        std::size_t seen = 0;
        for (const auto& [score, at] : scored) {
            if (out.size() >= limit) {
                break;
            }
            if (seen++ == kCandidates) {
                std::ranges::sort(candidates, scored.end(), before);
            }
            const auto& entry = entries.subspan(at).front();
            if (names.emplace(entry.module_name, entry.name).second) {
                out.push_back({.entry = entry, .score = static_cast<int>(score)});
            }
        }
        return out;
    }

    std::vector<std::uint32_t> kinds_;  // hundredths, for each declaration
    std::vector<Range> starts_;         // the declarations of each module
    std::vector<Term> terms_;           // by word
    std::vector<std::uint32_t> rarity_;
    std::vector<Posting> postings_;
};

auto index() -> const Index& {
    static const Index value;
    return value;
}

}  // namespace

auto catalog_stems(std::string_view text) -> std::vector<std::string> { return words().stems(text); }
auto catalog_is_common(const std::string& stem) -> bool { return words().is_common(stem); }
auto catalog_meaning(const std::string& stem) -> std::string { return words().meaning(stem); }
auto catalog_is_conventional(std::string_view name) -> bool { return words().is_conventional(name); }

auto catalog_search(std::string_view query, std::size_t limit) -> std::vector<CatalogMatch> {
    return index().search(query, limit);
}

}  // namespace nimblecas
