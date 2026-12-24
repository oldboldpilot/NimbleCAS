# `nimblecas.catalog` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/catalog/catalog.cppm`, `src/catalog/catalog.cpp`, `src/catalog/search.cpp`; generated:
`src/catalog/data.cpp`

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
| `catalog_areas()` | the areas of the library, each with its modules |
| `catalog_features()`, `catalog_features_of(area_or_module)` | the features: groups of declarations with limits, page and tests |
| `catalog_feature_of(entry)` | the feature that a declaration belongs to |
| `catalog_providers(question, limit)` | the features that provide what a question asks for |
| `catalog_rank_texts(question, texts)` | those of the given texts that share words with a question, best first; word forms and synonyms count |
| `catalog_similar(text, limit, least)` | declarations that may do the same as a name or a C++ declaration |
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
| `CatalogArea` | `name` and `modules`. |
| `CatalogFeature` | `area`, `module_name`, `title` (empty for the module as a whole), `summary`, `reference` and `anchor` (page and section), `limits` (shortened text of the page), `tests` (paths), `everyday` (what people ask for, in everyday words; may be empty), and `declarations` (places in `catalog_entries()`). |
| `CatalogProvider` | A `feature`, the `score` of its best answer and the `declarations` that answer. |
| `CatalogText` | `title` and `body` of a text, such as a section of a page. |
| `CatalogTextMatch` | `place` (index in the given list) and `score` (larger is better; scores compare only within one call). |
| `CatalogLikeness` | An `entry` and its `likeness`, from 0 to 1. From `kCatalogNear` on, the gate below refuses a new declaration. |
| `CatalogMatch` | An `entry` and its `score`. Larger is better; scores compare only within one search. Returned by `catalog_search`. |

## How it stays correct

`python scripts/catalog.py write` generates the data from the interfaces. The test `catalog_check`
fails when the file differs from what the interfaces say now, or when a module has no row in
`docs/Index.md`. From a shell, `python scripts/catalog.py find <words>` searches without a build, and the program
`catalog_search` (from `tools/catalog_search.cpp`) reads questions from standard input, one to a line.

The declarations are read in about 4 ms, and the index is made at the first search in about 12 ms, both from the
records in `data.cpp`. Each declaration has one line there, which depends only on its module and the documents, so that
a change is a small one and branches seldom clash; after a clash, run `python scripts/catalog.py write`. A search
takes 0.07 ms in the median and at most 0.2 ms, and the process needs 19 MB (Release, x86-64 server). With ten times as
many declarations these are 38 ms, 65 ms, 0.4 ms, 1.7 ms and 133 MB.

The search is written twice, in Python and in C++. The test `catalog_questions` asks the questions of
`tests/catalog_questions.txt`: the answers must be the same, and 95 % must have one of the listed functions among
the first five. Word forms, synonyms and abbreviations are in `config/catalog_words.txt`; add a line there when a
question finds nothing, then run `python scripts/catalog.py write`.

## Before a function is written

`python scripts/catalog.py similar "<declaration, name or description>"` lists what the library has
already. The test `catalog_duplicates` runs `python scripts/catalog.py duplicates`, which fails when a
declaration is near one of another module and the pair is neither in `config/catalog_known_pairs.txt`
(pairs from before the gate; the list only gets shorter) nor, with a reason, in
`config/catalog_meant_pairs.txt`.

## Names

The plain name of a function is always the exact version without a limit. A version whose result has to fit
into 64 bits has the suffix `_int64`: `binomial` and `binomial_int64`. `python scripts/catalog.py check` fails
when two modules declare the same name with the same parameters.

## Everyday words

`config/catalog_everyday.txt` has, for each feature, what people ask who do not know the technical term. The search
takes the words of these questions, and `everyday` of `CatalogFeature` has the first one for each function. A line is

```
module | title of the feature, or - | name, name: question / question / question; name: question ...
```

A new feature needs no line, but it is found better with one. `python scripts/catalog.py everyday` lists the features
without a line, and names in the file that no longer exist. Run `python scripts/catalog.py write` afterwards.

| Questions | With a right function among the first five, without the file | With the file |
| :--- | ---: | ---: |
| 122, for features drawn at random, by somebody who had not seen the file | 40 | 88 |
| 120, by somebody who knew nothing of the library | 43 | 68 |

For 35 of the 120 the judge found no function that helps among all answers. The first 122 are in
`tests/catalog_everyday_questions.txt`; the test `catalog_questions` wants an answer to 65 % of them.

## Limits

- Two functions that compute the same under names that have nothing in common are found by what they
  return: the program `catalog_behaviour_tests` calls every function that text can call on the same drawn
  arguments and prints the pairs that never differ (`TWINS`) or seldom (`NEARLY`), with the evidence. It
  takes about a minute, so it is no gate. Agreement on drawn arguments is no proof.
- The likeness compares names, comments and the kinds of parameters and results. It does not see what a
  function does: one that has another name and no common word in the comment is not found. A `struct` is
  not compared, and members of classes are compared only with free functions.
- The parser is textual. It reads functions declared with `auto name(...)`, which is the only form the
  code policy allows; it does not list operators, enumerations, constants or public data members.
- A description is the comment directly above a declaration. When a comment covers a group of
  declarations, only the first of them has it.
- The search knows the synonyms of `config/catalog_words.txt` and no others. A question about something
  that the library does not have gets the nearest declarations, which may be far from it.
- The words of a question count for a declaration by where they stand (name, comment, coverage and
  reference pages, signature, summary of the module) and by how rare they are. The scores have no unit.
- There is no membership filter in front of its tables: see [`nimblecas.filter`](filter.md) for the measurements.
