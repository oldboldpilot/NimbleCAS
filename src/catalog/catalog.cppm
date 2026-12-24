// The catalogue of NimbleCAS: every exported function and class, searchable at run time.
// @author Olumuyiwa Oluwasanmi
//
// scripts/catalog.py generates the data from the module interfaces, and a test fails when it is out
// of date. Every std::string_view here refers to static data and stays valid.

export module nimblecas.catalog;

import std;

export namespace nimblecas {

struct CatalogModule {
    std::string_view name;       // as in `import nimblecas.<name>;`
    std::string_view reference;  // the path of its page in the repository; empty when it has none
    std::string_view summary;

    [[nodiscard]] auto operator==(const CatalogModule&) const -> bool = default;
};

struct CatalogEntry {
    std::string_view module_name;
    std::string_view name;         // "gamma", or "RiordanArray::make" for a member
    std::string_view signature;    // the declaration, on one line
    std::string_view description;  // the comment above the declaration; empty when it has none

    [[nodiscard]] auto operator==(const CatalogEntry&) const -> bool = default;
};

struct CatalogMatch {
    CatalogEntry entry;
    int score;  // larger is better; comparable within one search only
};

// A part of what the library can do: a group of declarations of one module that belong together.
// scripts/catalog_features.py derives it from the section comments of the interface or the headings of
// the reference page.
struct CatalogFeature {
    std::string_view area;         // as in catalog_areas
    std::string_view module_name;
    std::string_view title;        // empty for the module as a whole, which the summary describes
    std::string_view summary;      // of the module
    std::string_view reference;    // the page of the module
    std::string_view anchor;       // "#..." of the section of that page that names most of the declarations; may be empty
    std::string_view limits;       // what the page says about limits, shortened; may be empty
    std::string_view tests;        // paths, separated by a space; may be empty
    std::string_view everyday;     // "name, name: what a person asks for; name: ..." without technical words; may be empty
    std::vector<std::size_t> declarations;  // places in catalog_entries()
};
struct CatalogArea {
    std::string_view name;
    std::vector<std::string_view> modules;
};
struct CatalogProvider {
    CatalogFeature feature;
    int score;                               // of the best of the declarations
    std::vector<CatalogEntry> declarations;  // those of the feature that answer, best first
};
struct CatalogLikeness {
    CatalogEntry entry;
    double likeness;  // from 0 to 1
};
// From here on `scripts/catalog.py duplicates` refuses a new declaration that another module has already.
inline constexpr double kCatalogNear = 0.66;

// All modules, by name.
[[nodiscard]] auto catalog_modules() -> std::span<const CatalogModule>;
// All declarations, in the order of the modules and of their interfaces.
[[nodiscard]] auto catalog_entries() -> std::span<const CatalogEntry>;
[[nodiscard]] auto catalog_module(std::string_view name) -> std::optional<CatalogModule>;
// The declarations of one module; empty when there is no such module.
[[nodiscard]] auto catalog_of(std::string_view module_name) -> std::span<const CatalogEntry>;
// Every declaration with this name: overloads, and the same name in other modules.
[[nodiscard]] auto catalog_lookup(std::string_view name) -> std::vector<CatalogEntry>;

// The areas of mathematics and computing that the library covers, by name. A module is in one area.
[[nodiscard]] auto catalog_areas() -> std::span<const CatalogArea>;
// All features, in the order of the modules. Each declaration belongs to one.
[[nodiscard]] auto catalog_features() -> std::span<const CatalogFeature>;
// The features of a module, or of an area (its name in any case); empty for an unknown name.
[[nodiscard]] auto catalog_features_of(std::string_view area_or_module) -> std::vector<CatalogFeature>;
// The feature of a declaration of the catalogue; nullopt for one that is not in it.
[[nodiscard]] auto catalog_feature_of(const CatalogEntry& entry) -> std::optional<CatalogFeature>;
// A part of a document, and how well it answers a question.
struct CatalogText {
    std::string_view title;
    std::string_view body;
};
struct CatalogTextMatch {
    std::size_t place;  // in the list that was given
    double score;       // larger is better; comparable within one call only
};
// The texts that share words with a question, best first, by the word forms and synonyms of catalog_search.
// A word counts for more when few of the texts have it, and when it is in the title.
[[nodiscard]] auto catalog_rank_texts(std::string_view question, std::span<const CatalogText> texts)
    -> std::vector<CatalogTextMatch>;
// Who provides what a question asks for: the features of the 40 best answers of catalog_search.
[[nodiscard]] auto catalog_providers(std::string_view question, std::size_t limit = 5) -> std::vector<CatalogProvider>;

// The declarations that may do the same as a given one, most alike first, from `least` on. The text is
// the name of a declaration of the library ("graph.max_flow"), a C++ declaration that need not exist,
// with comments, or a name that need not exist. Compared are the words of the names, the comments, and
// the kinds of the parameters and of the result, where Matrix, BigMatrix and a vector of rows are one
// kind. A struct is not compared, nor is a member with another member. For a description in words, which
// has no name and no shape, the result is empty: ask catalog_search.
[[nodiscard]] auto catalog_similar(std::string_view text, std::size_t limit = 8, double least = 0.45)
    -> std::vector<CatalogLikeness>;

// The declarations that answer a question in words, best first: "convex hull", "find the zero of a
// function", "mst". Forms of a word, common synonyms and abbreviations (config/catalog_words.txt)
// and typing errors are understood. A word counts by where it stands (name, comment, coverage and
// reference pages, signature, summary of the module) and by how rare it is; a declaration that
// answers a part of the question comes after those that answer more. Of overloads, one is given:
// catalog_lookup has the others. The first 1000 characters and
// 32 words count. Without a word that the library knows, nothing is found. The first call builds
// the index; calls are safe from several threads.
[[nodiscard]] auto catalog_search(std::string_view query, std::size_t limit = 20) -> std::vector<CatalogMatch>;

}  // namespace nimblecas

namespace nimblecas {

// Defined in the generated data.cpp, which explains the form of the records.
auto catalog_records() -> std::span<const std::string_view>;
auto catalog_words() -> std::string_view;  // config/catalog_words.txt

// The records in tables, defined in catalog.cpp: modules by name, declarations by module and place.
struct CatalogTables {
    std::vector<CatalogModule> modules;
    std::vector<CatalogEntry> entries;
    std::vector<std::size_t> starts;           // the first declaration of each module, and the end
    std::vector<std::string_view> page_words;  // for each module, words of its page after their weight: "7hull 3convex"
    std::vector<std::string_view> line_words;  // the same for each declaration; after a plus when a guide names it
    std::vector<CatalogFeature> features;
    std::vector<std::size_t> feature_of;  // for each declaration
};
auto catalog_tables() -> const CatalogTables&;

// What config/catalog_words.txt says about words, defined in search.cpp.
auto catalog_stems(std::string_view text) -> std::vector<std::string>;
auto catalog_is_common(const std::string& stem) -> bool;
auto catalog_meaning(const std::string& stem) -> std::string;  // the word that stands for all with that meaning
auto catalog_is_conventional(std::string_view name) -> bool;

}  // namespace nimblecas
