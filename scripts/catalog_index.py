"""The search of the catalogue: word forms, synonyms, the index, and ranking.

@author Olumuyiwa Oluwasanmi

scripts/catalog.py is the program. This module and src/catalog/search.cpp are the same search: both make the
index when they start, from the records in src/catalog/data.cpp, with the same steps on integers. A test
compares the answers of both to tests/catalog_questions.txt.

What the documentation says about a declaration is not in the interfaces, so its words are in the records:
see document_words.
"""

import re
from collections import Counter, defaultdict
from functools import cache
from math import log

from fuzz_tests import ROOT

WORDS = ROOT / "config" / "catalog_words.txt"
EVERYDAY = ROOT / "config" / "catalog_everyday.txt"
LEVELS = 89  # the weight of a word in a declaration goes from 1 to this

# How much a word counts for, by where it stands, in thousandths. The words of the documentation have a digit from
# 1 to 9 in the records, which counts DOCUMENT.
NAME, DESCRIPTION, SIGNATURE = 6000, 2000, 700
MODULE_NAME, SUMMARY = 5000, 2000
DOCUMENT = 600
ALIAS, PAGE_LINE, HEADING, PAGE = 5.0, 1.2, 1.5, 4.0  # what makes the digits
SATURATION = 2500
PAGE_WORDS, LINE_WORDS = 30, 16  # at most so many words of the page for a module, of its lines for a declaration
ASKED, ASKED_ONCE, ASKED_WORDS = 3.0, 0.5, 40  # the same for the words of config/catalog_everyday.txt about a declaration

# Ranking, in hundredths unless it says otherwise.
SCALE = 64  # of the logarithm that measures how rare a word is
MODULE_PART = 60  # what a word in the page of the module is worth beside one in the declaration
SYNONYM = 90
NEIGHBOUR = 70  # a word corrected for a typing error, or completed
COMMON = 25
MEMBER, CLASS, PLAIN_TYPE, NOTED = 85, 85, 65, 15  # against 100 for a function
CANDIDATES = 60
EXACT, INSIDE = 150, 130
FULL = 500  # the part of the score that does not depend on how much of the question was found, in thousandths


@cache
def sections():
    """Section name -> its lines."""
    out, current = {}, None
    for line in WORDS.read_text("utf-8").splitlines():
        if line.startswith("["):
            current = out.setdefault(line.strip("[]"), [])
        elif line.strip() and not line.startswith("#"):
            current.append(line.strip())
    return out


@cache
def rules():
    forms = dict(line.split() for line in sections()["forms"])
    suffixes = [(a, "" if b == "-" else b, int(n)) for a, b, n in map(str.split, sections()["suffixes"])]
    return forms, suffixes


@cache
def stem(word):
    """The form that stands for all forms of a word."""
    forms, suffixes = rules()
    for _ in range(4):
        if word in forms:
            return forms[word]
        for suffix, replacement, least in suffixes:
            if word.endswith(suffix) and len(word) - len(suffix) >= least:
                break
        else:
            return word
        if suffix == replacement:
            return word
        word = word[: len(word) - len(suffix)] + replacement
    return word


SPLIT = re.compile(r"[A-Z]+(?![a-z])[0-9]*|[A-Z]?[a-z]+[0-9]*|[0-9]+")


def words(text):
    """Lower-case words of a text or a name: split at underscores, capitals and everything that is
    not an ASCII letter or digit."""
    return [part.lower() for part in SPLIT.findall(text)]


@cache
def stems(text):
    return tuple(stem(word) for word in words(text))


@cache
def common():
    return frozenset(stem(word) for line in sections()["common"] for word in line.split())


@cache
def synonyms():
    """Phrase (a tuple of stems) -> the phrases that mean the same."""
    out = defaultdict(dict)
    for line in sections()["synonyms"]:
        group = [stems(phrase) for phrase in line.removeprefix("=").split(",")]
        for phrase in group:
            out[phrase].update(dict.fromkeys(other for other in group if other != phrase))
    return {phrase: tuple(others) for phrase, others in out.items()}


# --- Making the index ------------------------------------------------------------------------------


# Words of the declarations that name no subject.
KEYWORDS = frozenset(
    stem(w)
    for w in "auto const noexcept static constexpr inline struct class template typename requires std span "
    "vector optional string view size t int double bool float function result int64 uint64 int32 uint32 "
    "array tuple pair complex expected void unsigned long char map set variant operator".split()
)


def level(weight):
    """From 1 to LEVELS, for a weight in thousandths."""
    return max(1, (2 * LEVELS * weight + weight + SATURATION) // (2 * (weight + SATURATION)))


def part(weight, count, length, usual):
    """The part of a weight for a word that occurs `count` times in a text of `length` words: less in a text that is
    longer than usual."""
    return weight * 10 * usual * count // (10 * usual * count + 3 * usual + 7 * length)


@cache
def page_text(page):
    path = ROOT / page
    return path.read_text("utf-8") if page and path.is_file() else ""


def named_in(text):
    """Function name -> the words of the lines of a page that have it in backticks."""
    out = defaultdict(Counter)
    fenced = False
    for line in text.splitlines():
        if line.startswith("```"):
            fenced = not fenced
        if fenced or "`" not in line:
            continue
        names = {n.split("::")[-1] for n in re.findall(r"`(?:\w+::)*(\w+(?:::\w+)?)(?:\([^`]*\))?`", line)}
        if 0 < len(names) <= 4:
            plain = Counter(stems(re.sub(r"`[^`]*`|\([^)]*\)", " ", line)))
            for name in names:
                out[name].update(plain)
    return out


@cache
def aliases():
    """(module, function) -> the words by which the coverage pages and guides ask for it."""
    out = defaultdict(Counter)
    pages = [*sorted((ROOT / "docs" / "reference").glob("*-coverage.md")), *sorted((ROOT / "docs" / "guides").glob("*.md"))]
    for path in pages:
        for line in path.read_text("utf-8").splitlines():
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            if not line.startswith("|") or len(cells) < 2:
                continue
            # `module`: `f`, `g`; or [module](module.md): `f`, `g`; or `module` | `f`, `g`
            where = next((i for i, cell in enumerate(cells) if re.match(r"[`\[]\w+[`\]]", cell)), None)
            if not where:
                continue
            asked = Counter(stems(re.sub(r"[`\[\]()*]", " ", " ".join(cells[:where]))))
            module = None
            for name in re.findall(r"[`\[]((?:\w+::)*\w+)[`\]]", " ".join(cells[where:])):
                if name in MODULES:
                    module = name
                elif module:
                    out[module, name].update(asked)
    return out


@cache
def everyday():
    """(module, title of a feature) -> [(names, the questions of people who need them)], from config/catalog_everyday.txt."""
    out = {}
    for line in EVERYDAY.read_text("utf-8").splitlines():
        if line and not line.startswith("#"):
            module, title, parts = (field.strip() for field in line.split("|"))
            pairs = (part.split(": ", 1) for part in parts.split("; "))
            out[module, "" if title == "-" else title] = [(names.split(", "), asked.split(" / ")) for names, asked in pairs]
    return out


@cache
def asked_words():
    """(module, name) -> the words of those questions."""
    out = defaultdict(Counter)
    for (module, _), parts in everyday().items():
        for names, questions in parts:
            for name in names:
                for question in questions:
                    out[module, name].update(set(stems(question)))
    return out


MODULES = set()  # the names of the modules, filled by document_words


def digits(weights, most):
    """The heaviest words as text, each after its digit: "7hull 3convex"."""
    marked = sorted((-min(9, round(1000 * x / DOCUMENT)), w) for w, x in weights.items() if x >= 0.0005 * DOCUMENT)
    return " ".join(sorted((f"{-digit}{word}" for digit, word in marked[:most]), key=lambda text: text[1:]))


def joined(first, second):
    """The words of both texts of digits, each once with its larger digit."""
    out = {text[1:]: text[0] for text in first.split()}
    for text in second.split():
        out[text[1:]] = max(out.get(text[1:], "0"), text[0])
    return " ".join(f"{digit}{word}" for word, digit in sorted(out.items()))


def document_words(modules):
    """(module -> the words of its page, (module, name) -> the words of the lines about that name), as digits."""
    MODULES.update(modules)
    pages, lines = {}, {}
    for module, (head, *entries) in modules.items():
        text = page_text(head.split("\t")[1])
        weights = defaultdict(float)
        for word, count in Counter(stems(" ".join(re.findall(r"^#+ (.*)", text, re.M)))).items():
            weights[word] += HEADING * count / (count + 1)
        body = Counter(stems(re.sub(r"```.*?```", " ", text, flags=re.S)))
        length = sum(body.values())
        for word, count in body.items():
            weights[word] += PAGE * count / (count + 2 + length / 200)
        # Not the words that every page has.
        useful = {w: x for w, x in weights.items() if len(w) > 1 and w not in common() and not w.isdigit()}
        pages[module] = digits(useful, PAGE_WORDS)
        named = named_in(text)
        said = {}  # what the declarations of a name say themselves
        for name, signature, description in (entry.split("\t") for entry in entries):
            said.setdefault(name, set()).update(stems(name), stems(description))
        for name, own in said.items():
            weights = defaultdict(float)
            asked = aliases().get((module, name), Counter())
            for source, weight, usual in ((named[name.split("::")[-1]], PAGE_LINE, 20), (asked, ALIAS, 8)):
                length = sum(source.values())
                for word, count in source.items():
                    if len(word) > 1 and word not in common() and (word not in own or source is asked):
                        weights[word] += weight * count / (count + 0.3 + 0.7 * length / usual)
            told = {word: ASKED * count / (count + ASKED_ONCE) for word, count in sorted(asked_words()[module, name].items(), key=lambda item: (-item[1], item[0]))[:ASKED_WORDS]
                    if len(word) > 1 and word not in common() and not word.isdigit() and word not in stems(name)}
            # A plus: a coverage page or a guide points to it, so it is what others look for.
            lines[module, name] = ("+ " if asked else "") + joined(digits(weights, LINE_WORDS), digits(told, ASKED_WORDS))
    return pages, lines


def module_weights(name, summary, page_words):
    """Stem -> weight in thousandths, of a module."""
    out = defaultdict(int)
    for word in dict.fromkeys([name.replace("_", "").replace(".", ""), *stems(name)]):
        out[word] += MODULE_NAME
    for word, count in Counter(stems(summary)).items():
        if word not in common() and not word.isdigit():
            out[word] += SUMMARY * 2 * count // (count + 1)
    for text in page_words.split():
        out[text[1:]] += int(text[0]) * DOCUMENT
    return out


def entry_weights(name, signature, description, line_words):
    """Stem -> weight in thousandths, of a declaration."""
    out = defaultdict(int)
    own = stems(name)
    for word in own:
        out[word] = NAME * 100 // (70 + 15 * len(own))
    if len(own) > 1:  # a name written together: "numbertheory" for "number theory"
        out["".join(words(name.split("::")[-1]))] += NAME // 2
    for text, weight, usual in ((description, DESCRIPTION, 20), (signature, SIGNATURE, 10)):
        source = [w for w in stems(text) if w not in KEYWORDS] if weight == SIGNATURE else stems(text)
        for word, count in Counter(source).items():
            if word in own or (len(word) > 1 and word not in common()):
                out[word] += part(weight, count, len(source), usual)
    for text in line_words.removeprefix("+").split():
        out[text[1:]] += int(text[0]) * DOCUMENT
    return out


# --- Searching -------------------------------------------------------------------------------------


def distance(a, b):
    """(letters changed, missing, added or exchanged with the next from a to b, the same from the
    nearest beginning of a to b)."""
    before, row, beginning = None, list(range(len(b) + 1)), len(b)
    for i, x in enumerate(a, 1):
        after = [i]
        for j, y in enumerate(b, 1):
            cost = min(row[j] + 1, after[j - 1] + 1, row[j - 1] + (x != y))
            if before and j > 1 and x == b[j - 2] and a[i - 2] == y:
                cost = min(cost, before[j - 2] + 1)
            after.append(cost)
        before, row = row, after
        beginning = min(beginning, row[-1])
    return row[-1], beginning


class Index:
    """The index of the records: [(module, page, summary, words of the page), [(name, signature, description, words of
    the lines about it)]] for each module."""

    def __init__(self, records):
        self.entries = []  # (module, name, signature, description)
        self.starts = []
        self.modules = []
        self.postings = {}  # word -> ([(entry, level)], [(module, level)])
        self.kinds = []
        for (module, _, summary, page_words), declared in sorted(records, key=lambda record: record[0][0]):
            number = len(self.modules)
            self.modules.append(module)
            self.starts.append(len(self.entries))
            for word, weight in module_weights(module, summary, page_words).items():
                self.postings.setdefault(word, ([], []))[1].append((number, level(weight)))
            for name, signature, description, line_words in declared:
                for word, weight in entry_weights(name, signature, description, line_words).items():
                    self.postings.setdefault(word, ([], []))[0].append((len(self.entries), level(weight)))
                self.entries.append((module, name, signature, description))
                self.kinds.append(self.kind(self.entries[-1]) + (NOTED if line_words.startswith("+") else 0))
        self.vocabulary = sorted(self.postings)

    @staticmethod
    def kind(entry):
        """Hundredths: functions before types before members."""
        _, name, signature, _ = entry
        kind = re.match(r"(?:template <.*> )?(struct|class) ", signature)
        return MEMBER if "::" in name else {"struct": PLAIN_TYPE, "class": CLASS}[kind[1]] if kind else 100

    def rarity(self, word):
        """SCALE times the logarithm of (declarations / declarations with the word)."""
        mine, theirs = self.postings.get(word, ([], []))
        total, found = len(self.entries), len(mine) + 4 * len(theirs)
        value = int(SCALE * log(1 + (total + 0.5) / (found + 0.5)) + 0.5)
        return max(1, value * COMMON // 100) if word in common() else value

    def known(self, word):
        return word in self.postings

    def settled(self, word):
        """Whether a word is taken as it is, and not for a typing error."""
        return self.known(word) or (word,) in synonyms() or word in common()

    def repaired(self, raw):
        """Stems of the index that belong to a whole word one typing error away from `raw`, for an error in
        the ending, which the stem has lost or kept in part: "raditaion"."""
        letters = "abcdefghijklmnopqrstuvwxyz"
        cuts = [(raw[:at], raw[at:]) for at in range(len(raw) + 1)]
        tried = [a + b[1] + b[0] + b[2:] for a, b in cuts if len(b) > 1] + [a + b[1:] for a, b in cuts if b]
        tried += [a + c + b[1:] for a, b in cuts if b for c in letters] + [a + c + b for a, b in cuts for c in letters]
        found = {s for s in map(stem, tried) if self.known(s)}
        return sorted(found, key=lambda w: (-len(self.postings[w][0]), w))[:4]

    def torn(self, raw):
        """A known word and what may stand for the rest, for two words written as one with an error in the second:
        "stabilitylassification". Empty when there is none."""
        if not 7 <= len(raw) <= 40:
            return []
        for at in range(len(raw) - 5, 1, -1):
            first, rest = stem(raw[:at]), stem(raw[at:])
            if self.known(first) and (close := [rest] if self.known(rest) else self.repaired(raw[at:])):
                return [first, close]
        return []

    def neighbours(self, word, raw=""):
        """Words of the index for one that is not in it: it begins them, or a typing error away. `raw` is the
        word before it was reduced to its stem."""
        if len(word) > 40:
            return []
        if len(word) >= 3:
            begun = [w for w in self.vocabulary if w.startswith(word)]
            if begun:
                return sorted(begun, key=lambda w: (len(w), w))[:4]
        if len(word) < 4:
            return []
        letters, uses = set(word), lambda w: len(self.postings[w][0])
        for most in (1,) if len(word) < 8 else (1, 2):
            close = [
                w for w in self.vocabulary
                if abs(len(w) - len(word)) <= most and len(letters ^ set(w)) <= 2 * most and distance(word, w)[0] <= most
            ]
            if close:
                return sorted(close, key=lambda w: (-uses(w), w))[:4]
        if 6 <= len(raw) <= 40 and (close := self.repaired(raw)):
            return close
        if len(word) < 7:
            return []
        # The error may be in the ending, which a correct word has lost: "constellaiton" and "constell".
        close = [
            w for w in self.vocabulary
            if 5 <= len(w) <= len(word) + 1 and len(word) <= len(w) + 7 and len(set(w) - letters) <= 1
            and distance(word, w)[1] <= 1
        ]
        return sorted(close, key=lambda w: (-len(w), -uses(w), w))[:4]

    def split(self, word):
        """A word that is not in the index as two that are: "nullspace"."""
        if self.settled(word) or len(word) < 6:
            return [word]
        cuts = [(stem(word[:at]), stem(word[at:])) for at in range(3, len(word) - 2)]
        sizes = [(min(len(self.postings.get(half, [()])[0]) for half in cut), cut) for cut in cuts]
        # Two real words, not two fragments.
        size, cut = max(sizes, key=lambda item: item[0])
        return list(cut) if size >= 5 else [word]

    def segments(self, query):
        """The question as parts, each a list of (phrase, weight in hundredths) that mean the same."""
        asked = words(query)[:32]
        parts, at, both = [], 0, ""
        longest = max(map(len, synonyms()))
        fixed = []
        pieces = [(self.split(stem(raw)), raw) for raw in asked]
        for word, raw in [(part, raw if len(parts_) == 1 else "") for parts_, raw in pieces for part in parts_]:
            close = [] if self.settled(word) else self.neighbours(word, raw)
            if not close and not self.settled(word) and (found := self.torn(raw)):
                fixed += [(found[0], []), (found[1][0], found[1])]
                continue
            fixed.append((word, close))
        # A typing error is corrected before phrases are looked up, when there is one correction.
        plain = [close[0] if close else word for word, close in fixed]
        while at < len(plain):
            size = next(
                (n for n in range(min(longest, len(plain) - at), 0, -1) if tuple(plain[at : at + n]) in synonyms()), 1
            )
            phrase = tuple(plain[at : at + size])
            corrected = any(close for _, close in fixed[at : at + size])
            forms = [(phrase, NEIGHBOUR if corrected else 100)]
            if size == 1:
                forms += [((w,), NEIGHBOUR) for w in fixed[at][1][1:]]
            forms += [(other, SYNONYM) for other in synonyms().get(phrase, ())]
            # Two words that the library writes as one, which then stands for both: "eigen values", "number theory".
            if both:
                forms.append(((both,), 100))
            both = plain[at + size - 1] + plain[at + size] if at + size < len(plain) else ""
            if both and self.known(both):
                forms.append(((both,), 100))
            else:
                both = ""
            parts.append(forms)
            at += size
        return parts

    def search(self, query, limit=20):
        """[(score, entry number)], best first."""
        parts = self.segments(query)
        whole = 0
        totals, covered = Counter(), Counter()
        for forms in parts:
            own = sum(self.rarity(word) for word in forms[0][0])
            whole += own
            best = {}
            for phrase, weight in forms:
                sums = Counter()
                # In thousandths of the best possible for this form.
                factor = (weight * 10 << 20) // (sum(self.rarity(word) for word in phrase) * LEVELS)
                for word in phrase:
                    mine, theirs = self.postings.get(word, ((), ()))
                    rare = self.rarity(word)
                    levels = Counter()
                    for number, level_ in theirs:
                        start = self.starts[number]
                        end = self.starts[number + 1] if number + 1 < len(self.starts) else len(self.entries)
                        for entry in range(start, end):
                            levels[entry] = level_ * MODULE_PART // 100
                    for entry, level_ in mine:
                        levels[entry] = max(levels[entry], level_)
                    for entry, level_ in levels.items():
                        sums[entry] += rare * level_
                for entry, value in sums.items():
                    share = value * factor >> 20
                    if share > best.get(entry, 0):
                        best[entry] = share
            for entry, share in best.items():
                totals[entry] += own * share
                covered[entry] += own * min(1000, share * 4)
        if not whole:
            return []
        scored = []
        for entry, value in totals.items():
            score = value // whole * (FULL + (1000 - FULL) * (covered[entry] // whole) // 1000) // 1000
            if score:
                scored.append((score * self.kinds[entry], entry))
        scored.sort(key=lambda item: (-item[0], item[1]))
        # Every word that is asked for, and what may stand for it.
        meant = [[set(phrase) - common() or set(phrase) for phrase, _ in forms] for forms in parts]
        out = []
        for score, entry in scored[:CANDIDATES]:
            own = set(stems(self.entries[entry][1]))
            # A name that says all that is asked, and nothing else, goes first.
            if own <= set().union(*(w for forms in meant for w in forms)):
                score = score * (EXACT if all(any(w <= own for w in forms) for forms in meant) else INSIDE) // 100
            out.append((score, entry))
        out.sort(key=lambda item: (-item[0], item[1]))
        names = {}
        for score, entry in [*out, *scored[CANDIDATES:]]:
            names.setdefault(self.entries[entry][:2], (score, entry))
        return list(names.values())[:limit]
