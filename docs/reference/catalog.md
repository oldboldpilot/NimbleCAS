# `nimblecas.catalog` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/catalog/catalog.cppm`, `src/catalog/catalog.cpp`; generated: `src/catalog/data.cpp`

Every exported function, class and public member function of NimbleCAS, with its declaration and the
comment above it, searchable from a program.

```cpp
import nimblecas.catalog;
```

| Function | Result |
|---|---|
| `catalog_modules()`, `catalog_module(name)` | modules, with the summary and the page from `docs/Index.md` |
| `catalog_entries()`, `catalog_of(module)` | declarations: name, signature, description |
| `catalog_lookup(name)` | the declarations with exactly this name; a member is `Class::member` |
| `catalog_search(query, limit)` | declarations that contain every word of the query, best first |

```cpp
for (const auto& [entry, score] : catalog_search("smith normal form", 5)) {
    std::println("{}: {}", entry.module_name, entry.signature);
}
```

## Types

| Name | Meaning |
| :--- | :--- |
| `CatalogModule` | `name` (as in `import nimblecas.<name>;`), `reference` (the path of its page; empty when it has none) and `summary`. |
| `CatalogEntry` | `module_name`, `name` (for a member, `Class::member`), `signature` (the declaration on one line) and `description` (the comment above it; empty when there is none). |
| `CatalogMatch` | An `entry` and its `score`. Larger is better; scores compare only within one search. Returned by `catalog_search`. |

## How it stays correct

`python scripts/catalog.py write` generates the data from the interfaces. The test `catalog_check`
fails when the file differs from what the interfaces say now, or when a module has no row in
`docs/Index.md`. From a shell, `python scripts/catalog.py find <words>` searches without a build.

## Limits

- The parser is textual. It reads functions declared with `auto name(...)`, which is the only form the
  code policy allows; it does not list operators, enumerations, constants or public data members.
- A description is the comment directly above a declaration. When a comment covers a group of
  declarations, only the first of them has it.
- The search matches words, not meanings: `eigenvalue` does not find `spectrum`.
