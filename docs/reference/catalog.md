# `nimblecas.catalog` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/catalog/catalog.cppm`, `src/catalog/catalog.cpp`, `src/catalog/search.cpp`; generated:
`src/catalog/data.cpp`, `src/catalog/index.cpp`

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
| `catalog_search(query, limit)` | declarations that answer a question in words, best first; of overloads, one |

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
`docs/Index.md`. From a shell, `python scripts/catalog.py find <words>` searches without a build, and the program
`catalog_search` (from `tools/catalog_search.cpp`) reads questions from standard input, one to a line.

The search is written twice, in Python and in C++, over one index. The test `catalog_questions` asks both
the questions of `tests/catalog_questions.txt`: the answers must be the same, and 95 % of the questions must
have one of the listed functions among the first five. Word forms, synonyms and abbreviations are in
`config/catalog_words.txt`; add a line there when a question finds nothing, then run
`python scripts/catalog.py write`.

## Limits

- The parser is textual. It reads functions declared with `auto name(...)`, which is the only form the
  code policy allows; it does not list operators, enumerations, constants or public data members.
- A description is the comment directly above a declaration. When a comment covers a group of
  declarations, only the first of them has it.
- The search knows the synonyms of `config/catalog_words.txt` and no others. A question about something
  that the library does not have gets the nearest declarations, which may be far from it.
- The words of a question count for a declaration by where they stand (name, comment, coverage and
  reference pages, signature, summary of the module) and by how rare they are. The scores have no unit.
