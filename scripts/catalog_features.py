"""The registry of features: which area a module belongs to, and which groups of functions it has.

@author Olumuyiwa Oluwasanmi

scripts/catalog.py is the program. Everything here is derived: the features from the section comments
of an interface (`// --- Flows ---`), or else from the headings of the reference page above the lines
that name the functions; the limits from the section of the page about them; the tests from the files in
tests/. The area comes from words: see [areas] and [corrections] in config/catalog_words.txt.
"""

import re
from collections import Counter

from catalog_index import everyday, page_text, sections, stems
from fuzz_tests import ROOT

SECTION = re.compile(r"^// ?[-=]{2,} ?([^\n]*?[A-Za-z][^\n]*?) ?[-=]{2,} *$", re.M)
LIMITS = re.compile(r"limit|honest|boundar|accura|not covered|scope", re.I)
# Headings that name a part of a page and not a feature.
PLAIN = re.compile(
    r"^(public )?(api|functions?|free functions|types?|signatures?|errors?|error (model|table|handling)|examples?|worked examples?|"
    r"see also|tests?|purpose|conventions?|limits?.*|results?|options?|constants?|tables?|constructors?|construction|accessors?|"
    r"overview|known answers|how it .*|what it .*|when to .*|choosing .*|verification|use|usage|notes?|references?|methods?|summary|"
    r"result (types?|structs?)|other|helpers?|which (one|module)|.* members|.*api.*|.*boundary.*|.*contract.*|relation(ship)? .*|the model)$",
    re.I,
)
MOST_LIMITS = 600  # characters of the text about limits; the page has the rest


def area_words():
    """[(area, [phrase of stems])] in the order of the file."""
    lines = (line.split(": ", 1) for line in sections()["areas"])
    return [(area, [stems(phrase) for phrase in words.split(",")]) for area, words in lines]


def corrections():
    return dict(line.split(": ", 1) for line in sections()["corrections"])


def areas(index):
    """Module name -> its area."""
    level = [{} for _ in index.modules]
    for word, (_, pages) in index.postings.items():
        for number, weight in pages:
            level[number][word] = weight
    said, words = corrections(), area_words()
    known = {area for area, _ in words}
    if wrong := [f"{m}: {a}" for m, a in said.items() if a not in known or m not in index.modules]:
        raise SystemExit("config/catalog_words.txt corrects what does not exist: " + ", ".join(wrong))
    out = {}
    for number, module in enumerate(index.modules):
        def weight(phrases):
            return sum(min(level[number].get(w, 0) * index.rarity(w) for w in phrase) for phrase in phrases)
        out[module] = said.get(module) or max(words, key=lambda item: weight(item[1]))[0]
    return out


def slug(heading):
    """The anchor of a heading, as GitHub makes it."""
    return re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-")


def headings(text):
    """[(heading, text up to the next heading)] of a page, fenced code left out."""
    plain = re.sub(r"^```.*?^```", "", text, flags=re.S | re.M)
    parts = re.split(r"^#{2,4} (.*)$", plain, flags=re.M)
    return [(title.strip(), body) for title, body in zip(parts[1::2], parts[2::2])]


def unmarked(text):
    """Markdown as plain text on one line."""
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"^[ \t]*[-*] +", "", text, flags=re.M)
    text = re.sub(r"^\|[ :|\-]*\|\s*$", "", text, flags=re.M)
    text = re.sub(r"^\| *(.*?) *\|\s*$", lambda m: re.sub(r"\s*(?<!\\)\|\s*", ": ", m[1], count=0), text, flags=re.M)
    return " ".join(re.sub(r"\*\*|`", "", text).split())


def limits(page):
    """What the page says about limits, cut at the end of a sentence."""
    found = [unmarked(body) for title, body in headings(page_text(page)) if LIMITS.search(title)]
    text = " ".join(part for part in found if part)
    if len(text) <= MOST_LIMITS:
        return text
    cut = max(text.rfind(end, 0, MOST_LIMITS) for end in (". ", "; "))
    return text[: cut + 1 if cut > 100 else text.rfind(" ", 0, MOST_LIMITS)] + " ..."


def tests(module):
    name = module.replace(".", "_")
    files = (ROOT / "tests" / f"{name}_tests.cpp", ROOT / "tests" / "fuzz" / f"{name}_fuzz.cpp")
    return " ".join(path.relative_to(ROOT).as_posix() for path in files if path.is_file())


def owner(name):
    return name.split("::")[0]


def sectioned(text, places):
    """Title -> the places of the declarations below that section comment, {} without such comments.
    `places` is [(offset in the interface, name)] by place."""
    marks = [(m.start(), m[1].strip(" -=")) for m in SECTION.finditer(text)]
    out = {}
    for place, (offset, _) in enumerate(places, 1):
        title = next((title for at, title in reversed(marks) if at < offset), "")
        out.setdefault(title, []).append(place)
    return out if marks else {}


def headed(page, names):
    """Title -> places, from the headings of the page that name a feature."""
    out, done = {}, set()
    for title, body in headings(page):
        if PLAIN.match(unmarked(title)):
            continue
        said = {word.split("::")[-1] for word in re.findall(r"`(?:\w+::)*(\w+)", body)}
        found = [n for n, name in enumerate(names, 1) if n not in done and "::" not in name and name in said]
        # The members of a class go where the class goes.
        classes = {names[n - 1] for n in found}
        found += [n for n, name in enumerate(names, 1) if n not in done and "::" in name and owner(name) in classes]
        if found:
            out.setdefault(unmarked(title), []).extend(sorted(found))
            done.update(found)
    rest = [n for n in range(1, len(names) + 1) if n not in done]
    return {**out, "": rest} if rest and len(out) > 1 else out if len(out) > 1 else {}


def anchor(page, names):
    """The heading of the page whose text names most of the functions."""
    best, most = "", 0
    for title, body in headings(page):
        count = len(set(names) & set(re.findall(r"\w+", body)))
        if count > most:
            best, most = "#" + slug(title), count
    return best


def feature_records(modules, index, offsets, interfaces):
    """Module name -> (area, tests, limits, [(title, anchor, what people ask)] of its features, [the number of the feature] of each
    declaration). The feature with an empty title is the module itself."""
    area, out = areas(index), {}
    for module, (head, *entries) in modules.items():
        _, page, summary = head.split("\t")
        names = [entry.split("\t")[0] for entry in entries]
        text = page_text(page)
        groups = sectioned(interfaces[module], offsets[module]) or headed(text, names) or {"": list(range(1, len(names) + 1))}
        titles, numbers = [], [0] * len(names)
        for number, (title, places) in enumerate(groups.items()):
            told = {names[n - 1].split("::")[-1] for n in places}
            # By the names, not by the title: a heading of an interface may change.
            here = {names[n - 1] for n in places}
            asked = [part for (owner_, _), parts in everyday().items() if owner_ == module for part in parts]
            said = "; ".join(f"{', '.join(known)}: {questions[0]}" for named, questions in asked if (known := [n for n in named if n in here]))
            titles.append((unmarked(title), anchor(text, told) if title else "", said))
            for n in places:
                numbers[n - 1] = number
        out[module] = area[module], tests(module), limits(page), titles, numbers
    return out
