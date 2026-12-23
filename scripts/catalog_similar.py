"""Declarations that may do the same: by name, comment and shape.

@author Olumuyiwa Oluwasanmi

scripts/catalog.py is the program. Three things are compared, each from 0 to 1:

- the names, as sets of word stems, a rare word counting more than a common one;
- the comments, in the same way;
- the shapes: the kinds of the parameters and of the result, with `Matrix`, `BigMatrix` and a vector of
  rows as one kind, and int64, double and BigRational as one kind (a number).

A member of a class of numbers, polynomials, vectors or matrices is compared with functions, its object
as the first parameter. Members are not compared with each other: every number class has an `add`. A struct, which only holds data, is not compared. Names of the section
[conventional] of config/catalog_words.txt are not either: `to_string` means the same for every type.
src/catalog/registry.cpp does the same for catalog_similar; a change here is a change there.
"""

import re
from collections import Counter, defaultdict
from fnmatch import fnmatch
from functools import cache
from math import log

from catalog_index import KEYWORDS, common, sections, stem, stems
from fuzz_tests import ROOT

NAME, TEXT, SHAPE = 0.50, 0.20, 0.30
UNSAID = 0.4  # the text of two declarations without comments counts as this part of the likeness of their names
# Words of names that say how something is done or given, and not what.
MANNER = frozenset(stems("make create exact real complex numeric numerical big fast to from of with is as in on for "
                         "parallel batch distributed shard number function general simple all one two 1d 2d 3d nd int64"))
LISTED = 0.60  # the known pairs were listed from here on, so that no small change of a score brings one over NEAR
NEAR = 0.66  # from here on two declarations are taken for the same until someone says otherwise
STRUCT = re.compile(r"(?:template <.*> )?struct ")
KNOWN = ROOT / "config" / "catalog_known_pairs.txt"
MEANT = ROOT / "config" / "catalog_meant_pairs.txt"

NUMBER = {
    "int", "unsigned", "double", "float", "size_t", "ptrdiff_t", "int64_t", "uint64_t", "int32_t", "uint32_t",
    "BigInt", "Rational", "BigRational", "BigFloat", "BigDecimal", "DoubleDouble", "Complex", "complex", "S", "T", "Real",
}
POLYNOMIAL = {"Polynomial", "RationalPoly", "BigRationalPoly", "Coefficients", "Poly"}
VECTOR = {"Vector", "RationalVector", "RealVector", "ComplexVector", "BigVector"}


@cache
def kind(text):
    """The kind of a C++ type, as a short word."""
    text = re.sub(r"\b(const|constexpr|static|std|nimblecas|\w+(?=::))\b|::|&|\.\.\.", " ", text)
    text = " ".join(text.split())
    if text.startswith("function <") or text.startswith("function<") or text == "auto":
        return "function"
    inner = re.fullmatch(r"(Result|optional|expected) ?<(.*)>", text)
    if inner:
        return kind(inner[2].rsplit(", MathError", 1)[0])
    inner = re.fullmatch(r"(vector|span|array|initializer_list|List) ?<(.*?)(, ?\w+)?>", text)
    if inner:
        of = kind(inner[2])
        return "matrix" if of == "vector" else "vector" if of == "number" else f"list of {of}"
    if re.fullmatch(r"complex ?<.*>", text):
        return "number"
    if text in ("string", "string_view", "char"):
        return "text"
    if text == "bool":
        return "truth"
    if text.endswith("Matrix"):
        return "matrix"
    for name, group in (("number", NUMBER), ("polynomial", POLYNOMIAL), ("vector", VECTOR)):
        if text in group:
            return name
    return re.sub(r"<.*", "", text) or "nothing"


def split(text):
    """Split at top-level commas."""
    parts, depth, current = [], 0, ""
    for char in text:
        depth += {"<": 1, "(": 1, "{": 1, ">": -1, ")": -1, "}": -1}.get(char, 0)
        if char == "," and depth == 0:
            parts.append(current)
            current = ""
        else:
            current += char
    return [part.strip() for part in [*parts, current] if part.strip()]


@cache
def shape(signature):
    """(kinds of the parameters that have no default, sorted; kind of the result), or None for a type."""
    signature = signature.replace("->", "\x01")
    match = re.search(r"\bauto\s+\w+\s*\((.*)\)\s*(?:const\s*)?(?:noexcept\s*)?\x01\s*(.+)$", signature)
    if not match:
        return None
    needed = [p for p in split(match[1].replace("\x01", "to")) if "=" not in p]
    kinds = [kind(re.sub(r"(?<=[\s&>*])\w+$", "", p).strip()) for p in needed]
    return tuple(sorted(kinds)), kind(match[2].split(" requires ")[0].strip())


@cache
def standing_for():
    """Stem -> the first stem of the group of words that mean the same."""
    lines = (line[1:] for line in sections()["synonyms"] if line.startswith("="))
    return {stem_: group[0] for group in ([stem(w) for w in line.replace(",", " ").split()] for line in lines) for stem_ in group}


@cache
def meaning(word):
    return standing_for().get(word, word)


class Compared:
    """A declaration as this module sees it."""

    def __init__(self, module, name, signature, description):
        self.module, self.name, self.signature, self.description = module, name, signature, description
        words = [meaning(w) for w in stems(name.split("::")[-1])]
        self.words = frozenset(w for w in words if w not in MANNER) or frozenset(words)
        said = {meaning(w) for w in stems(description)}
        self.text = frozenset(w for w in said if len(w) > 1 and w not in common() and w not in KEYWORDS)
        self.member = "::" in name
        self.shape = shape(signature)
        self.of_value = not self.member or kind(name.split("::")[0]) in ("number", "polynomial", "matrix", "vector")
        if self.member and self.shape and not signature.startswith("static "):
            self.shape = tuple(sorted([kind(name.split("::")[0]), *self.shape[0]])), self.shape[1]

    @property
    def full(self):
        return f"{self.module}.{self.name}"


def shapes_alike(a, b):
    if a is None:  # two types
        return 0.5
    mine, theirs = Counter(a[0]), Counter(b[0])
    common_, all_ = sum((mine & theirs).values()), sum((mine | theirs).values())
    return 0.6 * (common_ / all_ if all_ else 1.0) + 0.4 * (a[1] == b[1])


class Similarity:
    """All declarations that are compared, and how rare their words are."""

    def __init__(self, declared):
        self.all = declared
        self.found = Counter(w for d in declared for w in d.words | d.text)
        self.by_word = defaultdict(list)
        for number, d in enumerate(declared):
            for word in d.words:
                self.by_word[word].append(number)

    def rare(self, word):
        return log(1 + len(self.all) / (1 + self.found[word]))

    def alike(self, a, b):
        """The part of the weight of two sets of words that both have."""
        both = sum(self.rare(w) for w in a & b)
        return both / sum(self.rare(w) for w in a | b) if both else 0.0

    def score(self, a, b):
        """Rounded to a millionth, so that the order of a sum does not decide a tie."""
        return int(self.exact_score(a, b) * 1e6 + 0.5) / 1e6

    def exact_score(self, a, b):
        name = self.alike(a.words, b.words)
        if a.text and b.text:
            # A long and a short comment about the same thing share little of the whole.
            both = sum(self.rare(w) for w in a.text & b.text)
            least = min(sum(self.rare(w) for w in a.text), sum(self.rare(w) for w in b.text))
            text = max(self.alike(a.text, b.text), 0.8 * both / least)
        else:
            text = UNSAID * name
        if a.shape == "unknown":
            return (NAME * name + TEXT * text) / (NAME + TEXT)
        return NAME * name + TEXT * text + SHAPE * shapes_alike(a.shape, b.shape)

    def near(self, a, least):
        """[(score, declaration)] of the declarations like `a`, best first, other than itself."""
        found = [
            (self.score(a, b), b)
            for b in (self.all[n] for n in sorted({n for word in a.words for n in self.by_word[word]}))
            if (a.shape is None) == (b.shape is None)
            and (a.module, a.name) != (b.module, b.name) and not (a.member and b.member)
        ]
        return sorted((item for item in found if item[0] >= least), key=lambda item: (-item[0], item[1].full))

    def pairs(self, least=NEAR):
        """[(score, a, b)] of the pairs in two modules from `least` on, best first, a before b."""
        out = []
        for a in self.all:
            for score, b in self.near(a, least) if not a.member else ():
                if a.module < b.module or (b.member and a.module != b.module):
                    out.append((score, a, b))
        return sorted(out, key=lambda item: (-item[0], item[1].full, item[2].full))


@cache
def conventional():
    return frozenset(word for line in sections()["conventional"] for word in line.split())


def compared(modules):
    """The declarations that are compared, of overloads the first."""
    out = {}
    for module, (_, *entries) in modules.items():
        for name, signature, description in (entry.split("\t") for entry in entries):
            if name.split("::")[-1] not in conventional() and not STRUCT.match(signature) and (module, name) not in out:
                out[module, name] = Compared(module, name, signature, description)
    return [d for d in out.values() if d.of_value]


def given(text, everything):
    """What `similar` was asked about: a declaration of the library by its name, a declaration that
    does not exist yet, with or without a comment above it, or a name."""
    text = text.strip()
    for d in everything:
        if text in (d.name, d.full):
            return d
    comment = " ".join(re.findall(r"//+ ?(.*)", text))
    code = " ".join(re.sub(r"//.*", " ", text).split()).rstrip(";{ ")
    name = re.search(r"\bauto (\w+) ?\(", code) or re.search(r"\b(?:struct|class) (\w+)", code)
    if name:
        return Compared("", name[1], code, comment)
    if re.fullmatch(r"(?:\w+\.)?\w+", text):
        out = Compared("", text.split(".")[-1], "", "")
        out.shape = "unknown"
        return out
    return None


# --- The gate --------------------------------------------------------------------------------------


def known_pairs():
    """The pairs of config/catalog_known_pairs.txt: near each other since before the gate."""
    lines = KNOWN.read_text("utf-8").splitlines() if KNOWN.exists() else []
    return {tuple(line.split()) for line in lines if line and not line.startswith("#")}


def meant_pairs():
    """[(pattern, pattern, reason)] of config/catalog_meant_pairs.txt."""
    lines = MEANT.read_text("utf-8").splitlines() if MEANT.exists() else []
    out = [line.split(maxsplit=2) for line in lines if line and not line.startswith("#")]
    if short := [" ".join(parts) for parts in out if len(parts) < 3]:
        raise SystemExit("a pair without a reason in config/catalog_meant_pairs.txt: " + "; ".join(short))
    return out


def refers(a, b):
    """Whether the comment of a names b and its module: "This is resolvent(Q, s) of nimblecas.semigroup."."""
    return bool(re.search(rf"\b{b.name.split('::')[-1]}\b", a.description)) and bool(
        re.search(rf"\bnimblecas\.{re.escape(b.module)}\b", a.description))


def is_meant(a, b, meant):
    return any(fnmatch(a, x) and fnmatch(b, y) or fnmatch(b, x) and fnmatch(a, y) for x, y, _ in meant)


def unexplained(modules, least=NEAR):
    """([(score, a, b)] near and neither known nor meant, [known pairs that are to go]). A pair stays known as long
    as both names exist and nothing explains it: how rare a word is depends on the whole library, so that
    scores move by a hundredth or two without a change in the pair."""
    known, meant = known_pairs(), meant_pairs()
    everything = compared(modules)
    named = {d.full: d for d in everything}

    def explained(a, b):
        return is_meant(a.full, b.full, meant) or refers(a, b) or refers(b, a)

    new = [
        (score, a, b) for score, a, b in Similarity(everything).pairs(least)
        if (a.full, b.full) not in known and not explained(a, b)
    ]
    gone = [
        (a, b) for a, b in known if a not in named or b not in named or explained(named[a], named[b])
    ]
    return new, sorted(gone)
