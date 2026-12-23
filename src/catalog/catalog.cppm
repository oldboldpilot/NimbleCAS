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

// All modules, by name.
[[nodiscard]] auto catalog_modules() -> std::span<const CatalogModule>;
// All declarations, in the order of the modules and of their interfaces.
[[nodiscard]] auto catalog_entries() -> std::span<const CatalogEntry>;
[[nodiscard]] auto catalog_module(std::string_view name) -> std::optional<CatalogModule>;
// The declarations of one module; empty when there is no such module.
[[nodiscard]] auto catalog_of(std::string_view module_name) -> std::span<const CatalogEntry>;
// Every declaration with this name: overloads, and the same name in other modules.
[[nodiscard]] auto catalog_lookup(std::string_view name) -> std::vector<CatalogEntry>;

// The declarations that contain every word of the query, ignoring case, best first. A word may
// occur in the name, the module, the signature, the description or the summary of the module; a
// hit in the name counts most. An empty query finds nothing.
[[nodiscard]] auto catalog_search(std::string_view query, std::size_t limit = 20) -> std::vector<CatalogMatch>;

}  // namespace nimblecas

namespace nimblecas {

// Defined in the generated data.cpp.
auto catalog_records() -> std::span<const std::string_view>;

}  // namespace nimblecas
