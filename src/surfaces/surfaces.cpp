// nimblecas.surfaces: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.surfaces;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;

namespace nimblecas::topology {
namespace {

auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

class Partition {
public:
    explicit Partition(std::size_t n) : parent_(n) {
        std::ranges::iota(parent_, std::size_t{0});
    }
    auto find(std::size_t i) -> std::size_t {
        while (parent_[i] != i) {
            parent_[i] = parent_[parent_[i]];
            i = parent_[i];
        }
        return i;
    }
    // False when the two were already together.
    auto unite(std::size_t a, std::size_t b) -> bool {
        const std::size_t x = find(a);
        const std::size_t y = find(b);
        parent_[x] = y;
        return x != y;
    }

private:
    std::vector<std::size_t> parent_;
};

auto surface(bool orientable, std::int64_t chi) -> SurfaceType {
    const std::int64_t genus = orientable ? (2 - chi) / 2 : 2 - chi;
    return {orientable, static_cast<std::size_t>(genus), chi};
}

auto letter_index(int letter) -> std::size_t {
    return static_cast<std::size_t>(std::abs(static_cast<std::int64_t>(letter))) - 1;
}
auto valid(const Presentation& g, const std::vector<int>& word) -> bool {
    return std::ranges::all_of(word, [&](int letter) {
        return letter != 0 && letter_index(letter) < g.generators;
    });
}
auto valid(const Presentation& g) -> bool {
    return g.generators <= static_cast<std::size_t>(std::numeric_limits<int>::max()) &&
           std::ranges::all_of(g.relators, [&](const auto& r) { return valid(g, r); });
}

// The vertices of the polygon after gluing, for each label the two ends of its edge.
struct Glued {
    std::vector<std::pair<std::size_t, std::size_t>> ends;  // by label, in the edge's direction
    std::vector<std::size_t> labels;                        // sorted
    std::size_t vertices{};
    bool orientable{true};
};
auto glue(const EdgeWord& word) -> Result<Glued> {
    std::map<std::size_t, std::vector<std::size_t>> places;
    for (std::size_t i = 0; i < word.size(); ++i) {
        if (word[i] == 0) {
            return make_error<Glued>(MathError::domain_error);
        }
        places[letter_index(word[i]) + 1].push_back(i);
    }
    if (word.empty() ||
        std::ranges::any_of(places, [](const auto& p) { return p.second.size() != 2; })) {
        return make_error<Glued>(MathError::domain_error);
    }
    const std::size_t n = word.size();
    const auto ends_of = [&](std::size_t i) {
        const std::size_t next = (i + 1) % n;
        return word[i] > 0 ? std::pair{i, next} : std::pair{next, i};
    };
    Partition corners(n);
    Glued out;
    for (const auto& [label, at] : places) {
        const auto first = ends_of(at[0]);
        const auto second = ends_of(at[1]);
        corners.unite(first.first, second.first);
        corners.unite(first.second, second.second);
        out.orientable = out.orientable && (word[at[0]] > 0) != (word[at[1]] > 0);
    }
    std::map<std::size_t, std::size_t> index;
    for (std::size_t i = 0; i < n; ++i) {
        index.emplace(corners.find(i), index.size());
    }
    out.vertices = index.size();
    for (const auto& [label, at] : places) {
        const auto [a, b] = ends_of(at[0]);
        out.ends.emplace_back(index[corners.find(a)], index[corners.find(b)]);
        out.labels.push_back(label);
    }
    return out;
}

// --- Words -------------------------------------------------------------------

using Word = std::vector<int>;

// Free and cyclic reduction.
auto reduced(const Word& w) -> Word {
    Word out;
    for (const int letter : w) {
        if (!out.empty() && out.back() == -letter) {
            out.pop_back();
        } else {
            out.push_back(letter);
        }
    }
    std::size_t cut = 0;
    while (out.size() > 2 * cut + 1 && out[cut] == -out.at(out.size() - cut - 1)) {
        ++cut;
    }
    return {std::next(out.begin(), static_cast<std::ptrdiff_t>(cut)),
            std::prev(out.end(), static_cast<std::ptrdiff_t>(cut))};
}
auto inverse(const Word& w) -> Word {
    Word out(w.rbegin(), w.rend());
    for (int& letter : out) {
        letter = -letter;
    }
    return out;
}
// The least cyclic rotation of the word or of its inverse: equal for conjugate relators.
auto canonical(const Word& w) -> Word {
    Word best = w;
    for (Word candidate : {w, inverse(w)}) {
        for (std::size_t i = 0; i < w.size(); ++i) {
            std::ranges::rotate(candidate, std::next(candidate.begin()));
            best = std::min(best, candidate);
        }
    }
    return best;
}
auto clean(std::vector<Word>& relators) -> void {
    std::set<Word> seen;
    std::vector<Word> out;
    for (const Word& r : relators) {
        const Word w = reduced(r);
        // Rotating a long word at every place costs its length squared.
        if (!w.empty() && (w.size() > 2000 || seen.insert(canonical(w)).second)) {
            out.push_back(w);
        }
    }
    std::ranges::stable_sort(out, {}, &Word::size);
    relators = std::move(out);
}

// --- Coset enumeration -------------------------------------------------------

// Columns 2g and 2g + 1 hold the action of generator g + 1 and of its inverse.
class CosetTable {
public:
    CosetTable(std::size_t generators, std::size_t budget)
        : columns_(2 * generators), budget_(budget) {
        add();
    }
    // False when the budget is used up.
    auto enumerate(const std::vector<Word>& relators) -> bool {
        for (std::size_t c = 0; c < table_.size(); ++c) {
            for (const Word& r : relators) {
                if (parent_[c] != c) {
                    break;
                }
                if (!scan_and_fill(c, r)) {
                    return false;
                }
            }
            for (std::size_t x = 0; parent_[c] == c && x < columns_; ++x) {
                if (!table_[c][x] && !define(c, x)) {
                    return false;
                }
            }
        }
        return true;
    }
    [[nodiscard]] auto live() const -> std::size_t {
        std::size_t n = 0;
        for (std::size_t c = 0; c < parent_.size(); ++c) {
            n += parent_[c] == c ? 1U : 0U;
        }
        return n;
    }

private:
    static auto column(int letter) -> std::size_t {
        return 2 * letter_index(letter) + (letter > 0 ? 0 : 1);
    }
    auto add() -> std::size_t {
        parent_.push_back(table_.size());
        table_.emplace_back(columns_);
        return table_.size() - 1;
    }
    auto define(std::size_t c, std::size_t x) -> bool {
        if (table_.size() >= budget_) {
            return false;
        }
        const std::size_t d = add();
        table_[c][x] = d;
        table_[d][x ^ 1U] = c;
        return true;
    }
    auto representative(std::size_t c) -> std::size_t {
        while (parent_[c] != c) {
            parent_[c] = parent_[parent_[c]];
            c = parent_[c];
        }
        return c;
    }
    auto scan_and_fill(std::size_t start, const Word& r) -> bool {
        while (true) {
            std::size_t f = start;
            std::size_t i = 0;
            while (i < r.size() && table_[f][column(r[i])]) {
                f = representative(*table_[f][column(r[i])]);
                ++i;
            }
            std::size_t b = start;
            std::size_t j = r.size();
            while (j > i && table_.at(b).at(column(-r.at(j - 1)))) {
                b = representative(*table_.at(b).at(column(-r.at(j - 1))));
                --j;
            }
            if (i == j) {
                if (f != b) {
                    coincide(f, b);
                }
                return true;
            }
            if (j == i + 1) {  // one gap: a deduction
                table_[f][column(r[i])] = b;
                table_[b][column(-r[i])] = f;
                return true;
            }
            if (!define(f, column(r[i]))) {
                return false;
            }
        }
    }
    auto coincide(std::size_t a, std::size_t b) -> void {
        std::vector<std::pair<std::size_t, std::size_t>> pending{{a, b}};
        while (!pending.empty()) {
            const auto [x, y] = pending.back();
            pending.pop_back();
            std::size_t keep = representative(x);
            std::size_t drop = representative(y);
            if (keep == drop) {
                continue;
            }
            if (drop < keep) {
                std::swap(keep, drop);
            }
            parent_[drop] = keep;
            for (std::size_t c = 0; c < columns_; ++c) {
                const auto target = table_[drop][c];
                if (!target) {
                    continue;
                }
                const std::size_t t = representative(*target);
                if (table_[keep][c]) {
                    pending.emplace_back(*table_[keep][c], t);
                } else {
                    table_[keep][c] = t;
                }
                if (table_[t][c ^ 1U]) {
                    pending.emplace_back(*table_[t][c ^ 1U], keep);
                } else {
                    table_[t][c ^ 1U] = keep;
                }
            }
        }
    }

    std::size_t columns_;
    std::size_t budget_;
    std::vector<std::vector<std::optional<std::size_t>>> table_;
    std::vector<std::size_t> parent_;
};

auto from_cokernel(const IntMatrix& relations) -> Result<AbelianGroup> {
    return smith_normal_form(relations).and_then([&](const auto& s) -> Result<AbelianGroup> {
        AbelianGroup out{relations.rows - s.rank, {}};
        std::ranges::copy_if(s.invariant_factors, std::back_inserter(out.torsion),
                             [](const BigInt& d) { return d != number(1); });
        return std::move(out);
    });
}

}  // namespace

// --- Closed surfaces ---------------------------------------------------------

auto SurfaceType::to_string() const -> std::string {
    if (orientable) {
        return genus == 0   ? "sphere"
               : genus == 1 ? "torus"
                            : std::format("orientable surface of genus {}", genus);
    }
    return genus == 1   ? "projective plane"
           : genus == 2 ? "Klein bottle"
                        : std::format("non-orientable surface with {} crosscaps", genus);
}

auto classify_surface(const SimplicialComplex& k) -> Result<SurfaceType> {
    const auto report = examine_pseudomanifold(k);
    if (k.dimension() != 2 || !report.closed) {
        return make_error<SurfaceType>(MathError::domain_error);
    }
    // The link of each vertex must be one circle: a pinched point would leave two.
    std::map<std::size_t, std::vector<Simplex>> links;
    for (const Simplex& t : k.faces(2)) {
        links[t[0]].push_back({t[1], t[2]});
        links[t[1]].push_back({t[0], t[2]});
        links[t[2]].push_back({t[0], t[1]});
    }
    for (const auto& [vertex, edges] : links) {
        std::map<std::size_t, std::size_t> index;
        for (const Simplex& e : edges) {
            index.emplace(e[0], index.size());
            index.emplace(e[1], index.size());
        }
        Partition parts(index.size());
        std::size_t pieces = index.size();
        for (const Simplex& e : edges) {
            pieces -= parts.unite(index[e[0]], index[e[1]]) ? 1U : 0U;
        }
        if (pieces != 1) {
            return make_error<SurfaceType>(MathError::domain_error);
        }
    }
    const auto chi = static_cast<std::int64_t>(k.faces(0).size()) -
                     static_cast<std::int64_t>(k.faces(1).size()) +
                     static_cast<std::int64_t>(k.faces(2).size());
    return surface(report.orientable, chi);
}

auto classify_edge_word(const EdgeWord& word) -> Result<SurfaceType> {
    return glue(word).and_then([&](const auto& g) -> Result<SurfaceType> {
        const auto chi = static_cast<std::int64_t>(g.vertices) -
                         static_cast<std::int64_t>(g.labels.size()) + 1;
        return surface(g.orientable, chi);
    });
}

// --- Presentations -----------------------------------------------------------

auto AbelianGroup::to_string() const -> std::string {
    HomologyGroup group;
    group.orders = torsion;
    group.orders.resize(torsion.size() + rank);
    return group.to_string();
}

auto abelianization(const Presentation& g) -> Result<AbelianGroup> {
    if (!valid(g)) {
        return make_error<AbelianGroup>(MathError::domain_error);
    }
    if (g.generators > kMaxMatrixSize || g.relators.size() > kMaxMatrixSize) {
        return make_error<AbelianGroup>(MathError::not_implemented);
    }
    std::vector<std::vector<std::int64_t>> exponents(
        g.generators, std::vector<std::int64_t>(g.relators.size(), 0));
    for (std::size_t r = 0; r < g.relators.size(); ++r) {
        for (const int letter : g.relators[r]) {
            exponents.at(letter_index(letter)).at(r) += letter > 0 ? 1 : -1;
        }
    }
    return IntMatrix::from_rows(exponents, g.relators.size()).and_then([&](const auto& m) -> Result<AbelianGroup> { return from_cokernel(m); });
}

auto edge_word_group(const EdgeWord& word) -> Result<Presentation> {
    return glue(word).and_then([&](const auto& g) -> Result<Presentation> {
        // Labels renumbered 1 .. E.
        const auto generator = [&](int letter) {
            const auto at = std::ranges::lower_bound(g.labels, letter_index(letter) + 1);
            const auto index = static_cast<int>(std::distance(g.labels.begin(), at)) + 1;
            return letter > 0 ? index : -index;
        };
        Presentation out{g.labels.size(), {{}}};
        for (const int letter : word) {
            out.relators.front().push_back(generator(letter));
        }
        Partition vertices(g.vertices);
        for (std::size_t e = 0; e < g.ends.size(); ++e) {
            if (vertices.unite(g.ends[e].first, g.ends[e].second)) {
                out.relators.push_back({static_cast<int>(e) + 1});
            }
        }
        return std::move(out);
    });
}

auto edge_path_group(const SimplicialComplex& k, const std::vector<Simplex>& preferred)
    -> Result<EdgePathGroup> {
    const std::size_t vertices = k.faces(0).size();
    const auto edges = k.faces(1);
    if (vertices == 0) {
        return make_error<EdgePathGroup>(MathError::domain_error);
    }
    Partition parts(vertices);
    std::vector<bool> in_tree(edges.size(), false);
    std::size_t pieces = vertices;
    const auto take = [&](std::size_t e) {
        const auto a = k.index_of({edges[e][0]});
        const auto b = k.index_of({edges[e][1]});
        if (a && b && parts.unite(*a, *b)) {
            in_tree[e] = true;
            --pieces;
        }
    };
    for (const Simplex& e : preferred) {
        const auto at = k.index_of(e);
        if (e.size() != 2 || !at) {
            return make_error<EdgePathGroup>(MathError::domain_error);
        }
        take(*at);
    }
    for (std::size_t e = 0; e < edges.size(); ++e) {
        take(e);
    }
    if (pieces != 1) {
        return make_error<EdgePathGroup>(MathError::domain_error);
    }
    EdgePathGroup out;
    std::vector<int> generator(edges.size(), 0);
    for (std::size_t e = 0; e < edges.size(); ++e) {
        if (in_tree[e]) {
            out.tree.push_back(edges[e]);
        } else {
            out.generator_edges.push_back(edges[e]);
            generator[e] = static_cast<int>(out.generator_edges.size());
        }
    }
    out.presentation.generators = out.generator_edges.size();
    for (const Simplex& t : k.faces(2)) {
        // Around the triangle: (0 1)(1 2)(0 2)^-1.
        Word relator;
        for (const auto& [face, sign] : {std::pair{Simplex{t[0], t[1]}, 1},
                                         std::pair{Simplex{t[1], t[2]}, 1},
                                         std::pair{Simplex{t[0], t[2]}, -1}}) {
            const int g = generator[k.index_of(face).value_or(0)];
            if (g != 0) {
                relator.push_back(sign * g);
            }
        }
        if (!relator.empty()) {
            out.presentation.relators.push_back(std::move(relator));
        }
    }
    return out;
}

auto van_kampen(const Presentation& a, const Presentation& b,
                const std::vector<std::vector<int>>& images_a,
                const std::vector<std::vector<int>>& images_b) -> Result<Presentation> {
    const bool fits = valid(a) && valid(b) && images_a.size() == images_b.size() &&
                      std::ranges::all_of(images_a, [&](const Word& w) { return valid(a, w); }) &&
                      std::ranges::all_of(images_b, [&](const Word& w) { return valid(b, w); }) &&
                      a.generators + b.generators <=
                          static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (!fits) {
        return make_error<Presentation>(MathError::domain_error);
    }
    const auto shift = static_cast<int>(a.generators);
    const auto moved = [shift](Word w) {
        for (int& letter : w) {
            letter += letter > 0 ? shift : -shift;
        }
        return w;
    };
    Presentation out{a.generators + b.generators, a.relators};
    for (const Word& r : b.relators) {
        out.relators.push_back(moved(r));
    }
    for (const auto [x, y] : std::views::zip(images_a, images_b)) {
        Word relator = x;
        const Word back = inverse(moved(y));
        relator.insert(relator.end(), back.begin(), back.end());
        out.relators.push_back(std::move(relator));
    }
    return out;
}

auto tietze_simplify(const Presentation& g, std::size_t budget) -> Result<Presentation> {
    if (!valid(g)) {
        return make_error<Presentation>(MathError::domain_error);
    }
    Presentation out = g;
    clean(out.relators);
    for (std::size_t step = 0; step < budget; ++step) {
        // A relator, shortest first, with a generator occurring in it once only.
        std::optional<std::size_t> which;
        std::size_t place = 0;
        for (std::size_t r = 0; r < out.relators.size() && !which; ++r) {
            std::map<std::size_t, std::size_t> count;
            for (const int letter : out.relators[r]) {
                ++count[letter_index(letter)];
            }
            for (std::size_t i = 0; i < out.relators[r].size() && !which; ++i) {
                if (count[letter_index(out.relators[r][i])] == 1) {
                    which = r;
                    place = i;
                }
            }
        }
        if (!which) {
            break;
        }
        // x w = 1 gives x = w^-1.
        Word rest = out.relators[*which];
        std::ranges::rotate(rest, std::next(rest.begin(), static_cast<std::ptrdiff_t>(place)));
        const int x = rest.front();
        rest.erase(rest.begin());
        const Word value = x > 0 ? inverse(rest) : rest;
        const Word value_inverse = inverse(value);
        const int name = std::abs(x);
        std::vector<Word> next;
        std::size_t total = 0;
        for (std::size_t r = 0; r < out.relators.size() && total <= kMaxRelatorLength; ++r) {
            if (r == *which) {
                continue;
            }
            Word w;
            for (const int letter : out.relators[r]) {
                if (std::abs(letter) == name) {
                    const Word& by = letter > 0 ? value : value_inverse;
                    w.insert(w.end(), by.begin(), by.end());
                } else {
                    w.push_back(letter);
                }
            }
            // The generators above the removed one move down.
            for (int& letter : w) {
                if (std::abs(letter) > name) {
                    letter += letter > 0 ? -1 : 1;
                }
            }
            total += w.size();
            next.push_back(std::move(w));
        }
        if (total > kMaxRelatorLength) {
            break;
        }
        out.relators = std::move(next);
        --out.generators;
        clean(out.relators);
    }
    return out;
}

auto group_order(const Presentation& g, std::size_t budget)
    -> Result<std::optional<std::size_t>> {
    using Out = std::optional<std::size_t>;
    return tietze_simplify(g).and_then([&](const auto& simple) -> Result<Out> {
        if (simple.generators == 0) {
            return Out{1};
        }
        if (simple.generators > 100 || budget > 1000000) {
            return make_error<Out>(MathError::not_implemented);
        }
        CosetTable table(simple.generators, std::max<std::size_t>(budget, 1));
        if (!table.enumerate(simple.relators)) {
            return Out{};
        }
        return Out{table.live()};
    });
}

auto triviality(const Presentation& g, std::size_t budget) -> Result<Triviality> {
    return tietze_simplify(g).and_then([&](const auto& simple) -> Result<Triviality> {
        if (simple.generators == 0) {
            return Triviality::trivial;
        }
        const auto abelian = abelianization(simple);
        if (abelian && !abelian->is_trivial()) {
            return Triviality::nontrivial;
        }
        const auto order = group_order(simple, budget);
        if (!order || !*order) {
            return Triviality::undecided;
        }
        return **order == 1 ? Triviality::trivial : Triviality::nontrivial;
    });
}

auto simply_connected(const SimplicialComplex& k, std::size_t budget) -> Result<Triviality> {
    return edge_path_group(k).and_then([&](const auto& group) -> Result<Triviality> { return triviality(group.presentation, budget); });
}

// --- Three- and four-manifolds -----------------------------------------------

auto lens_space_complex(std::uint64_t p, std::size_t dimension) -> Result<ChainComplex> {
    if (p == 0 || dimension % 2 == 0) {
        return make_error<ChainComplex>(MathError::domain_error);
    }
    if (dimension > kMaxMatrixSize) {
        return make_error<ChainComplex>(MathError::not_implemented);
    }
    // One cell in each dimension; d_k is p for even k and 0 for odd k.
    std::vector<IntMatrix> boundaries;
    for (std::size_t k = 1; k <= dimension; ++k) {
        boundaries.push_back({1, 1, {Chain{k % 2 == 0 ? BigInt::from_u64(p) : BigInt{}}}});
    }
    return ChainComplex::make(std::vector<std::size_t>(dimension + 1, 1), std::move(boundaries));
}

auto linking_matrix(const Link& link, const std::vector<std::int64_t>& framings)
    -> Result<IntMatrix> {
    const std::size_t n = link.components();
    if (framings.size() != n) {
        return make_error<IntMatrix>(MathError::domain_error);
    }
    IntMatrix out = IntMatrix::zero(n, n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
        out.data[i][i] = number(framings[i]);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
            return i != j ? link.linking_number(i, j).transform([&](const auto& l) { out.data[i][j] = number(l); }) : Result<void>{};
        });
    }).and_then([&]() -> Result<IntMatrix> { return std::move(out); });
}

auto surgery_homology(const IntMatrix& linking) -> Result<std::array<AbelianGroup, 4>> {
    using Out = std::array<AbelianGroup, 4>;
    if (linking.rows != linking.cols || linking != linking.transposed()) {
        return make_error<Out>(MathError::domain_error);
    }
    return from_cokernel(linking).and_then([&](const auto& first) -> Result<Out> {
        // H_2 = H^1 is free of the same rank as H_1.
        return Out{AbelianGroup{1, {}}, first, AbelianGroup{first.rank, {}}, AbelianGroup{1, {}}};
    });
}

auto form_invariants(const IntMatrix& form) -> Result<FormInvariants> {
    return inertia(form).and_then([&](const auto& values) -> Result<FormInvariants> {
        return determinant(form).and_then([&](const auto& det) -> Result<FormInvariants> {
            bool even = true;
            for (std::size_t i = 0; i < form.rows; ++i) {
                // x.x is a sum of the diagonal terms and twice the others.
                even = even && form.data[i][i].mod(number(2)).value_or(BigInt{}).is_zero();
            }
            return FormInvariants{form.rows,
                                  values.positive,
                                  values.negative,
                                  values.signature(),
                                  even,
                                  det.abs() == number(1),
                                  det};
        });
    });
}

auto classify_form(const IntMatrix& form) -> Result<std::string> {
    return form_invariants(form).and_then([&](const auto& f) -> Result<std::string> {
        if (f.rank == 0) {
            return std::string{"0"};
        }
        if (!f.unimodular || f.definite()) {
            return make_error<std::string>(MathError::not_implemented);
        }
        std::string out;
        const auto append = [&](std::size_t count, std::string_view what) {
            if (count > 0) {
                out += (out.empty() ? "" : " + ") + std::format("{} {}", count, what);
            }
        };
        if (!f.even) {
            append(f.positive, "<1>");
            append(f.negative, "<-1>");
            return std::move(out);
        }
        const auto size = static_cast<std::size_t>(std::abs(f.signature));
        append(size / 8, f.signature > 0 ? "E8" : "-E8");
        append((f.rank - size) / 2, "H");
        return std::move(out);
    });
}

auto e8_form() -> IntMatrix {
    IntMatrix out = IntMatrix::zero(8, 8);
    for (std::size_t i = 0; i < 8; ++i) {
        out.data[i][i] = number(2);
    }
    // The Dynkin diagram: a chain of seven with the eighth on the fifth.
    for (const auto& [a, b] : {std::pair{0, 1}, std::pair{1, 2}, std::pair{2, 3}, std::pair{3, 4},
                               std::pair{4, 5}, std::pair{5, 6}, std::pair{4, 7}}) {
        const auto i = static_cast<std::size_t>(a);
        const auto j = static_cast<std::size_t>(b);
        out.data[i][j] = number(1);
        out.data[j][i] = number(1);
    }
    return out;
}
auto hyperbolic_form() -> IntMatrix { return {2, 2, {{BigInt{}, number(1)}, {number(1), BigInt{}}}}; }

auto direct_sum(const IntMatrix& a, const IntMatrix& b) -> Result<IntMatrix> {
    if (a.rows != a.cols || b.rows != b.cols || a.data.size() != a.rows ||
        b.data.size() != b.rows) {
        return make_error<IntMatrix>(MathError::domain_error);
    }
    if (a.rows + b.rows > kMaxMatrixSize) {
        return make_error<IntMatrix>(MathError::not_implemented);
    }
    IntMatrix out = IntMatrix::zero(a.rows + b.rows, a.rows + b.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        std::ranges::copy(a.data[i], out.data[i].begin());
    }
    for (std::size_t i = 0; i < b.rows; ++i) {
        std::ranges::copy(b.data[i], std::next(out.data.at(a.rows + i).begin(),
                                               static_cast<std::ptrdiff_t>(a.cols)));
    }
    return out;
}

}  // namespace nimblecas::topology
