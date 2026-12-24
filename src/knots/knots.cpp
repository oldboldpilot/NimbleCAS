// nimblecas.knots: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.knots;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;

namespace nimblecas::topology {
namespace {

auto number(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto find_root(std::vector<std::size_t>& parent, std::size_t i) -> std::size_t {
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}
auto unite(std::vector<std::size_t>& parent, std::size_t a, std::size_t b) -> void {
    parent[find_root(parent, a)] = find_root(parent, b);
}
auto identity_partition(std::size_t n) -> std::vector<std::size_t> {
    std::vector<std::size_t> out(n);
    std::ranges::iota(out, std::size_t{0});
    return out;
}

// The crossings with their edges numbered 0 .. 2c - 1 and their places.
struct Wiring {
    std::vector<PdCrossing> edges;       // by crossing, renumbered
    std::vector<std::size_t> labels;     // the label of each number, sorted
    std::vector<std::size_t> other;      // dart 4c + p -> the other dart of the same edge
};
auto wire(const std::vector<PdCrossing>& crossings) -> Result<Wiring> {
    Wiring out;
    std::map<std::size_t, std::vector<std::size_t>> darts;
    for (std::size_t c = 0; c < crossings.size(); ++c) {
        for (std::size_t p = 0; p < 4; ++p) {
            darts[crossings[c][p]].push_back(4 * c + p);
        }
    }
    out.other.resize(4 * crossings.size());
    out.edges.resize(crossings.size());
    for (const auto& [label, ends] : darts) {
        if (ends.size() != 2) {
            return make_error<Wiring>(MathError::domain_error);
        }
        for (const std::size_t d : ends) {
            out.edges.at(d / 4).at(d % 4) = out.labels.size();
        }
        out.other[ends[0]] = ends[1];
        out.other[ends[1]] = ends[0];
        out.labels.push_back(label);
    }
    return out;
}

// The face holding each corner; corner 4c + p lies between positions p and p + 1 of crossing c.
auto faces_of(const Wiring& w) -> std::pair<std::vector<std::size_t>, std::size_t> {
    constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> face(w.other.size(), kNone);
    std::size_t count = 0;
    for (std::size_t start = 0; start < face.size(); ++start) {
        if (face[start] != kNone) {
            continue;
        }
        // Leave along a position, arrive at the far end, turn to the next position.
        std::size_t corner = start;
        while (face[corner] == kNone) {
            face[corner] = count;
            const std::size_t leave = corner / 4 * 4 + (corner % 4 + 1) % 4;
            corner = w.other[leave];
        }
        ++count;
    }
    return {face, count};
}
// The connected piece of the diagram of each crossing.
auto pieces_of(const Wiring& w) -> std::pair<std::vector<std::size_t>, std::size_t> {
    auto parent = identity_partition(w.edges.size());
    for (std::size_t d = 0; d < w.other.size(); ++d) {
        unite(parent, d / 4, w.other[d] / 4);
    }
    std::map<std::size_t, std::size_t> index;
    std::vector<std::size_t> out;
    for (std::size_t c = 0; c < w.edges.size(); ++c) {
        out.push_back(index.emplace(find_root(parent, c), index.size()).first->second);
    }
    return {out, index.size()};
}

// --- Laurent polynomials -----------------------------------------------------

using Poly = LaurentPolynomial;

auto minus(const Poly& a, const Poly& b) -> Poly {
    return a.add(b.multiply(Poly::monomial(number(-1), 0)));
}
// a / b where b divides a.
auto divide_exact(Poly a, const Poly& b) -> Poly {
    Poly out;
    while (!a.is_zero() && !b.is_zero()) {
        const auto& [top, coefficient] = *a.terms.rbegin();
        const auto& [divisor_top, divisor] = *b.terms.rbegin();
        const auto q = coefficient.divide(divisor);
        if (!q || q->is_zero()) {
            break;
        }
        const Poly term = Poly::monomial(*q, top - divisor_top);
        out = out.add(term);
        a = minus(a, b.multiply(term));
    }
    return out;
}
// By Bareiss elimination, the divisions being exact in Z[t, 1/t].
auto polynomial_determinant(std::vector<std::vector<Poly>> m) -> Poly {
    const std::size_t n = m.size();
    Poly previous = Poly::monomial(number(1), 0);
    bool negate = false;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t found = k;
        while (found < n && m[found][k].is_zero()) {
            ++found;
        }
        if (found == n) {
            return {};
        }
        if (found != k) {
            std::swap(m[k], m[found]);
            negate = !negate;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            for (std::size_t j = k + 1; j < n; ++j) {
                m[i][j] = divide_exact(
                    minus(m[i][j].multiply(m[k][k]), m[i][k].multiply(m[k][j])), previous);
            }
        }
        previous = m[k][k];
    }
    return negate ? minus({}, previous) : previous;
}

}  // namespace

auto LaurentPolynomial::monomial(const BigInt& coefficient, std::int64_t exponent)
    -> LaurentPolynomial {
    LaurentPolynomial out;
    if (!coefficient.is_zero()) {
        out.terms.emplace(exponent, coefficient);
    }
    return out;
}
auto LaurentPolynomial::add(const LaurentPolynomial& other) const -> LaurentPolynomial {
    LaurentPolynomial out = *this;
    for (const auto& [e, c] : other.terms) {
        BigInt& t = out.terms[e];
        t = t + c;
        if (t.is_zero()) {
            out.terms.erase(e);
        }
    }
    return out;
}
auto LaurentPolynomial::multiply(const LaurentPolynomial& other) const -> LaurentPolynomial {
    LaurentPolynomial out;
    for (const auto& [e, c] : terms) {
        for (const auto& [f, d] : other.terms) {
            const std::int64_t power = e + f;
            BigInt& t = out.terms[power];
            t = t + c * d;
        }
    }
    std::erase_if(out.terms, [](const auto& term) { return term.second.is_zero(); });
    return out;
}
auto LaurentPolynomial::at_unit(int x) const -> Result<BigInt> {
    if (x != 1 && x != -1) {
        return make_error<BigInt>(MathError::domain_error);
    }
    BigInt sum;
    for (const auto& [e, c] : terms) {
        sum = x == -1 && e % 2 != 0 ? sum - c : sum + c;
    }
    return sum;
}
auto LaurentPolynomial::to_string(std::string_view variable) const -> std::string {
    std::string out;
    for (const auto& [e, c] : terms) {
        const bool negative = c.sign() < 0;
        out += out.empty() ? (negative ? "-" : "") : (negative ? " - " : " + ");
        const BigInt size = c.abs();
        if (size != number(1) || e == 0) {
            out += size.to_string();
        }
        if (e != 0) {
            out += std::string{variable} + (e == 1 ? "" : std::format("^{}", e));
        }
    }
    return out.empty() ? "0" : out;
}

// --- Diagrams ----------------------------------------------------------------

auto Link::from_pd(std::vector<PdCrossing> crossings, std::size_t free_loops) -> Result<Link> {
    return oriented(std::move(crossings), free_loops, {});
}

auto Link::oriented(std::vector<PdCrossing> crossings, std::size_t free_loops,
                    const std::vector<int>& signs) -> Result<Link> {
    if (crossings.size() > kMaxCrossings || free_loops > kMaxCrossings) {
        return make_error<Link>(MathError::not_implemented);
    }
    return wire(crossings).and_then([&](const auto& w) -> Result<Link> {
        if (faces_of(w).second != crossings.size() + 2 * pieces_of(w).second) {
            return make_error<Link>(MathError::domain_error);  // not planar
        }
        Link out;
        out.free_loops_ = free_loops;
        out.edge_labels_ = w.labels;
        out.component_of_edge_.assign(w.labels.size(), 0);
        // Where each strand enters each crossing, found by walking the components.
        std::vector<bool> visited(4 * crossings.size(), false);
        std::vector<bool> entry(4 * crossings.size(), false);
        std::vector<std::pair<std::size_t, std::vector<std::size_t>>> walks;  // least edge, edges
        for (std::size_t start = 0; start < visited.size(); ++start) {
            if (visited[start]) {
                continue;
            }
            std::vector<std::size_t> entries;
            std::vector<std::size_t> exits;
            std::vector<std::size_t> edges;
            for (std::size_t d = start; !visited[d];) {
                const std::size_t across = d / 4 * 4 + (d % 4 + 2) % 4;
                visited[d] = true;
                visited[across] = true;
                entries.push_back(d);
                exits.push_back(across);
                edges.push_back(w.edges.at(d / 4).at(d % 4));
                d = w.other[across];
            }
            const bool forward = std::ranges::any_of(entries, [](std::size_t d) { return d % 4 == 0; });
            bool backward = std::ranges::any_of(entries, [](std::size_t d) { return d % 4 == 2; });
            if (forward && backward) {
                return make_error<Link>(MathError::domain_error);  // lower strands disagree
            }
            // A component that never passes under follows the wanted signs, when there are any.
            if (!forward && !backward && !signs.empty()) {
                const std::size_t first = entries.front();
                backward = (first % 4 == 3) != (signs.at(first / 4) > 0);
            }
            for (const std::size_t d : backward ? exits : entries) {
                entry[d] = true;
            }
            walks.emplace_back(std::ranges::min(edges), std::move(edges));
        }
        std::ranges::sort(walks);
        for (std::size_t k = 0; k < walks.size(); ++k) {
            for (const std::size_t e : walks[k].second) {
                out.component_of_edge_[e] = k;
            }
        }
        out.crossed_components_ = walks.size();
        for (std::size_t c = 0; c < crossings.size(); ++c) {
            out.crossings_.push_back({crossings[c], entry.at(4 * c + 3) ? 1 : -1});
        }
        return std::move(out);
    });
}

auto Link::from_braid(const std::vector<int>& word, std::size_t strands) -> Result<Link> {
    if (word.size() > kMaxCrossings || strands > kMaxCrossings) {
        return make_error<Link>(MathError::not_implemented);
    }
    std::vector<std::size_t> current = identity_partition(strands);
    std::size_t next = strands;
    std::vector<PdCrossing> crossings;
    std::vector<int> signs;
    for (const int g : word) {
        const auto i = static_cast<std::size_t>(std::abs(static_cast<std::int64_t>(g)));
        if (g == 0 || i >= strands) {
            return make_error<Link>(MathError::domain_error);
        }
        const std::size_t a = current.at(i - 1);
        const std::size_t b = current.at(i);
        const std::size_t c = next++;
        const std::size_t d = next++;
        crossings.push_back(g > 0 ? PdCrossing{b, d, c, a} : PdCrossing{a, b, d, c});
        signs.push_back(g > 0 ? 1 : -1);
        current.at(i - 1) = c;
        current.at(i) = d;
    }
    // The closure: the last edge of each place is its first one.
    std::size_t loops = 0;
    for (std::size_t place = 0; place < strands; ++place) {
        if (current[place] == place) {
            ++loops;
            continue;
        }
        for (PdCrossing& x : crossings) {
            std::ranges::replace(x, current[place], place);
        }
    }
    return oriented(std::move(crossings), loops, signs);
}

auto Link::pd() const -> std::vector<PdCrossing> {
    std::vector<PdCrossing> out;
    for (const Crossing& c : crossings_) {
        out.push_back(c.edges);
    }
    return out;
}
auto Link::free_loops() const -> std::size_t { return free_loops_; }
auto Link::crossings() const -> std::size_t { return crossings_.size(); }
auto Link::components() const -> std::size_t { return crossed_components_ + free_loops_; }
auto Link::sign(std::size_t crossing) const -> Result<int> {
    if (crossing >= crossings_.size()) {
        return make_error<int>(MathError::domain_error);
    }
    return crossings_[crossing].sign;
}
auto Link::writhe() const -> std::int64_t {
    std::int64_t sum = 0;
    for (const Crossing& c : crossings_) {
        sum += c.sign;
    }
    return sum;
}
auto Link::linking_number(std::size_t a, std::size_t b) const -> Result<std::int64_t> {
    if (a >= components() || b >= components() || a == b) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    const auto component = [&](std::size_t label) {
        const auto at = std::ranges::lower_bound(edge_labels_, label);
        return component_of_edge_[static_cast<std::size_t>(std::distance(edge_labels_.begin(), at))];
    };
    std::int64_t sum = 0;
    for (const Crossing& c : crossings_) {
        const std::size_t under = component(c.edges[0]);
        const std::size_t over = component(c.edges[1]);
        if ((under == a && over == b) || (under == b && over == a)) {
            sum += c.sign;
        }
    }
    return sum / 2;
}
auto Link::seifert_circles() const -> std::size_t {
    // The oriented smoothing: each incoming edge turns into the outgoing edge of the other strand.
    std::map<std::size_t, std::size_t> next;
    for (const Crossing& c : crossings_) {
        const std::size_t over_in = c.sign > 0 ? c.edges[3] : c.edges[1];
        const std::size_t over_out = c.sign > 0 ? c.edges[1] : c.edges[3];
        next[c.edges[0]] = over_out;
        next[over_in] = c.edges[2];
    }
    std::set<std::size_t> seen;
    std::size_t circles = free_loops_;
    for (const auto& [edge, unused] : next) {
        if (seen.contains(edge)) {
            continue;
        }
        ++circles;
        for (std::size_t e = edge; seen.insert(e).second;) {
            e = next[e];
        }
    }
    return circles;
}
auto Link::mirror() const -> Result<Link> {
    std::vector<PdCrossing> out;
    std::vector<int> signs;
    for (const Crossing& c : crossings_) {
        signs.push_back(-c.sign);
        // Start from the incoming end of the upper strand, which becomes the lower one.
        PdCrossing turned = c.edges;
        std::ranges::rotate(turned, std::next(turned.begin(), c.sign > 0 ? 3 : 1));
        out.push_back(turned);
    }
    return oriented(std::move(out), free_loops_, signs);
}

namespace {

// The diagram as a wiring, refused when the link is empty.
auto wiring_of(const Link& link) -> Result<Wiring> {
    if (link.components() == 0) {
        return make_error<Wiring>(MathError::domain_error);
    }
    return wire(link.pd());
}
auto is_split(const Link& link, const Wiring& w) -> bool {
    return pieces_of(w).second + link.free_loops() > 1;
}

// --- Kauffman bracket --------------------------------------------------------

// The arcs of the part of the diagram already smoothed: the open edges joined in pairs.
using Matching = std::map<std::size_t, std::size_t>;

// Adds an arc between two edge ends; true when it closes a circle.
auto connect(Matching& m, std::size_t a, std::size_t b) -> bool {
    if (a == b) {
        return true;
    }
    const auto end_of = [&](std::size_t e) {
        const auto it = m.find(e);
        if (it == m.end()) {
            return e;
        }
        const std::size_t far = it->second;
        m.erase(it);
        m.erase(far);
        return far;
    };
    if (const auto it = m.find(a); it != m.end() && it->second == b) {
        m.erase(a);
        m.erase(b);
        return true;
    }
    const std::size_t x = end_of(a);
    const std::size_t y = end_of(b);
    m[x] = y;
    m[y] = x;
    return false;
}

auto circle_value() -> Poly {  // -A^2 - A^-2
    return Poly::monomial(number(-1), 2).add(Poly::monomial(number(-1), -2));
}

}  // namespace

auto kauffman_bracket(const Link& link) -> Result<LaurentPolynomial> {
    return wiring_of(link).and_then([&](const auto& w) -> Result<LaurentPolynomial> {
        const Poly delta = circle_value();
        std::map<Matching, Poly> states{{Matching{}, Poly::monomial(number(1), 0)}};
        std::vector<bool> done(w.edges.size(), false);
        std::set<std::size_t> open;
        for (std::size_t step = 0; step < w.edges.size(); ++step) {
            // The crossing sharing most edges with those done keeps the frontier small.
            std::size_t best = w.edges.size();
            std::ptrdiff_t shared = -1;
            for (std::size_t c = 0; c < w.edges.size(); ++c) {
                const auto n = std::ranges::count_if(w.edges[c], [&](std::size_t e) {
                    return open.contains(e);
                });
                if (!done[c] && n > shared) {
                    best = c;
                    shared = n;
                }
            }
            done.at(best) = true;
            const PdCrossing x = w.edges.at(best);
            for (const std::size_t e : x) {
                if (!open.erase(e)) {
                    open.insert(e);
                }
            }
            std::map<Matching, Poly> next;
            for (const auto& [matching, value] : states) {
                // A joins (i, j) and (k, l), with weight A; B joins (i, l) and (j, k), weight 1/A.
                for (const bool a : {true, false}) {
                    Matching m = matching;
                    int circles = connect(m, x[0], a ? x[1] : x[3]) ? 1 : 0;
                    circles += connect(m, a ? x[2] : x[1], a ? x[3] : x[2]) ? 1 : 0;
                    Poly term = value.multiply(Poly::monomial(number(1), a ? 1 : -1));
                    for (int i = 0; i < circles; ++i) {
                        term = term.multiply(delta);
                    }
                    Poly& slot = next[m];
                    slot = slot.add(term);
                }
                if (next.size() > kMaxBracketStates) {
                    return make_error<Poly>(MathError::not_implemented);
                }
            }
            states = std::move(next);
        }
        Poly total = states.begin()->second;
        for (std::size_t i = 0; i < link.free_loops(); ++i) {
            total = total.multiply(delta);
        }
        // One circle counts 1.
        return divide_exact(total, delta);
    });
}

auto jones_polynomial(const Link& link) -> Result<LaurentPolynomial> {
    return kauffman_bracket(link).and_then([&](const auto& bracket) -> Result<LaurentPolynomial> {
        const std::int64_t w = link.writhe();
        Poly out;
        for (const auto& [e, c] : bracket.terms) {
            const std::int64_t a = e - 3 * w;  // the exponent of A, even
            out = out.add(Poly::monomial(w % 2 == 0 ? c : c.negate(), -a / 2));
        }
        return std::move(out);
    });
}

// --- Fox calculus ------------------------------------------------------------

namespace {

// The arc (maximal overpass) of each edge number, arcs numbered from 0.
auto arcs_of(const Wiring& w) -> std::pair<std::vector<std::size_t>, std::size_t> {
    auto parent = identity_partition(w.labels.size());
    for (const PdCrossing& x : w.edges) {
        unite(parent, x[1], x[3]);
    }
    std::map<std::size_t, std::size_t> index;
    std::vector<std::size_t> out;
    for (std::size_t e = 0; e < w.labels.size(); ++e) {
        out.push_back(index.emplace(find_root(parent, e), index.size()).first->second);
    }
    return {out, index.size()};
}

}  // namespace

auto alexander_polynomial(const Link& link) -> Result<LaurentPolynomial> {
    return wiring_of(link).and_then([&](const auto& w) -> Result<LaurentPolynomial> {
        if (is_split(link, w)) {
            return Poly{};
        }
        const auto [arc, arcs] = arcs_of(w);
        const std::size_t c = w.edges.size();
        if (c == 0) {
            return Poly::monomial(number(1), 0);  // the unknot
        }
        if (arcs != c) {
            return Poly{};  // a component lies over all the rest, so the link splits
        }
        // Exponents of t here; s = t^(1/2) afterwards.
        const auto term = [](std::int64_t k, std::int64_t e) { return Poly::monomial(number(k), e); };
        std::vector<std::vector<Poly>> m(c - 1, std::vector<Poly>(c - 1));
        for (std::size_t row = 0; row + 1 < c; ++row) {
            const PdCrossing& x = w.edges[row];
            const bool positive = link.sign(row).value_or(1) > 0;
            const auto add = [&](std::size_t edge, const Poly& value) {
                if (arc[edge] + 1 < c) {
                    Poly& slot = m[row].at(arc[edge]);
                    slot = slot.add(value);
                }
            };
            add(x[0], positive ? term(1, 1) : term(1, 0));
            add(x[1], positive ? term(1, 0).add(term(-1, 1)) : term(1, 1).add(term(-1, 0)));
            add(x[2], positive ? term(-1, 0) : term(-1, 1));
        }
        const Poly det = polynomial_determinant(std::move(m));
        if (det.is_zero()) {
            return det;
        }
        const std::int64_t middle = det.terms.begin()->first + det.terms.rbegin()->first;
        const BigInt at_one = det.at_unit(1).value_or(BigInt{});
        const int sign = link.components() == 1 ? at_one.sign() : det.terms.rbegin()->second.sign();
        Poly out;
        for (const auto& [e, value] : det.terms) {
            out = out.add(Poly::monomial(sign < 0 ? value.negate() : value, 2 * e - middle));
        }
        return std::move(out);
    });
}

auto wirtinger_presentation(const Link& link) -> Result<KnotGroup> {
    return wiring_of(link).and_then([&](const auto& w) -> Result<KnotGroup> {
        const auto [arc, arcs] = arcs_of(w);
        KnotGroup out{arcs + link.free_loops(), {}};
        for (std::size_t c = 0; c < w.edges.size(); ++c) {
            const PdCrossing& x = w.edges[c];
            const auto generator = [&](std::size_t edge) { return static_cast<int>(arc[edge]) + 1; };
            const int in = generator(x[0]);
            const int over = generator(x[1]);
            const int out_arc = generator(x[2]);
            // out = over in over^-1 at a positive crossing, over^-1 in over at a negative one.
            const int s = link.sign(c).value_or(1) > 0 ? over : -over;
            out.relators.push_back({s, in, -s, -out_arc});
        }
        return std::move(out);
    });
}

// --- Goeritz matrix ----------------------------------------------------------

namespace {

struct Goeritz {
    IntMatrix matrix;
    std::int64_t correction{};  // Gordon and Litherland's mu
};
auto goeritz(const Link& link, const Wiring& w) -> Goeritz {
    const auto [face, count] = faces_of(w);
    const auto [piece, pieces] = pieces_of(w);
    // Chequerboard colours: neighbouring corners differ.
    std::vector<int> colour(count, -1);
    std::vector<std::vector<std::size_t>> adjacent(count);
    for (std::size_t corner = 0; corner < face.size(); ++corner) {
        const std::size_t next = corner / 4 * 4 + (corner % 4 + 1) % 4;
        adjacent.at(face[corner]).push_back(face[next]);
        adjacent.at(face[next]).push_back(face[corner]);
    }
    // In each piece the face of corner 0 of its first crossing is coloured first.
    std::vector<bool> started(pieces, false);
    std::vector<std::size_t> deleted;
    for (std::size_t c = 0; c < w.edges.size(); ++c) {
        if (started[piece[c]]) {
            continue;
        }
        started[piece[c]] = true;
        deleted.push_back(face.at(4 * c));
        std::vector<std::size_t> pending{face.at(4 * c)};
        colour.at(face.at(4 * c)) = 0;
        while (!pending.empty()) {
            const std::size_t f = pending.back();
            pending.pop_back();
            for (const std::size_t g : adjacent[f]) {
                if (colour[g] < 0) {
                    colour[g] = 1 - colour[f];
                    pending.push_back(g);
                }
            }
        }
    }
    std::map<std::size_t, std::size_t> place;  // white face -> row
    for (std::size_t f = 0; f < count; ++f) {
        if (colour[f] == 0 && !std::ranges::contains(deleted, f)) {
            place.emplace(f, place.size());
        }
    }
    Goeritz out{IntMatrix::zero(place.size(), place.size()), 0};
    const auto add = [&](std::size_t f, std::size_t g, std::int64_t v) {
        const auto a = place.find(f);
        const auto b = place.find(g);
        if (a != place.end() && b != place.end()) {
            BigInt& slot = out.matrix.data.at(a->second).at(b->second);
            slot = slot + number(v);
        }
    };
    for (std::size_t c = 0; c < w.edges.size(); ++c) {
        // Corners 1 and 3 are swept by turning the upper strand counterclockwise (the A regions).
        const bool white_is_a = colour.at(face.at(4 * c + 1)) == 0;
        const std::int64_t eta = white_is_a ? -1 : 1;
        const std::size_t first = face.at(4 * c + (white_is_a ? 1 : 0));
        const std::size_t second = face.at(4 * c + (white_is_a ? 3 : 2));
        if (first != second) {
            add(first, first, eta);
            add(second, second, eta);
            add(first, second, -eta);
            add(second, first, -eta);
        }
        if (white_is_a != (link.sign(c).value_or(1) > 0)) {
            out.correction += eta;
        }
    }
    return out;
}

}  // namespace

auto signature(const Link& link) -> Result<std::int64_t> {
    return wiring_of(link).and_then([&](const auto& w) -> Result<std::int64_t> {
        const Goeritz g = goeritz(link, w);
        return inertia(g.matrix).and_then([&](const auto& values) -> Result<std::int64_t> { return values.signature() - g.correction; });
    });
}

auto determinant(const Link& link) -> Result<BigInt> {
    return wiring_of(link).and_then([&](const auto& w) -> Result<BigInt> {
        if (is_split(link, w)) {
            return BigInt{};
        }
        return determinant(goeritz(link, w).matrix).and_then([&](const auto& det) -> Result<BigInt> { return det.abs(); });
    });
}

auto seifert_matrix(const std::vector<int>& word, std::size_t strands) -> Result<IntMatrix> {
    if (word.size() > kMaxCrossings || strands > kMaxCrossings) {
        return make_error<IntMatrix>(MathError::not_implemented);
    }
    // A generator of H_1 for each two successive bands between the same two discs.
    struct Loop {
        std::size_t column;
        std::size_t first;
        std::size_t second;
    };
    std::vector<Loop> loops;
    std::vector<std::optional<std::size_t>> last(strands);
    for (std::size_t at = 0; at < word.size(); ++at) {
        const auto column = static_cast<std::size_t>(std::abs(static_cast<std::int64_t>(word[at])));
        if (word[at] == 0 || column >= strands) {
            return make_error<IntMatrix>(MathError::domain_error);
        }
        if (last[column]) {
            loops.push_back({column, *last[column], at});
        }
        last[column] = at;
    }
    if (strands == 0) {
        return make_error<IntMatrix>(MathError::domain_error);
    }
    // Each missing column separates the surface; a tube joining two parts adds a zero row.
    const auto tubes = static_cast<std::size_t>(std::ranges::count_if(
        std::views::iota(std::size_t{1}, strands),
        [&](std::size_t column) { return !last[column]; }));
    const std::size_t n = loops.size() + tubes;
    IntMatrix out = IntMatrix::zero(n, n);
    const auto sign = [&](std::size_t at) { return word[at] > 0 ? 1 : -1; };
    for (std::size_t i = 0; i < loops.size(); ++i) {
        const Loop& g = loops[i];
        out.data[i][i] = number(-(sign(g.first) + sign(g.second)) / 2);
        for (std::size_t j = 0; j < loops.size(); ++j) {
            const Loop& h = loops[j];
            if (h.column == g.column && h.first == g.second) {
                if (sign(g.second) > 0) {
                    out.data[i][j] = number(1);
                } else {
                    out.data[j][i] = number(-1);
                }
            }
            if (h.column == g.column + 1) {
                if (g.first < h.first && h.first < g.second && g.second < h.second) {
                    out.data[j][i] = number(-1);
                }
                if (h.first < g.first && g.first < h.second && h.second < g.second) {
                    out.data[j][i] = number(1);
                }
            }
        }
    }
    return out;
}

auto genus_bounds(const Link& link) -> Result<GenusBounds> {
    if (link.components() != 1) {
        return make_error<GenusBounds>(MathError::domain_error);
    }
    return alexander_polynomial(link).and_then([&](const auto& alexander) -> Result<GenusBounds> {
        const std::int64_t top = alexander.is_zero() ? 0 : alexander.terms.rbegin()->first;
        // Seifert's surface: a disc for each circle and a band for each crossing.
        return GenusBounds{static_cast<std::size_t>(top) / 2,
                           (1 + link.crossings() - link.seifert_circles()) / 2};
    });
}

// --- HOMFLY-PT ---------------------------------------------------------------

namespace {

using Coefficient = std::map<std::pair<int, int>, BigInt>;  // powers of v and z
using Permutation = std::vector<std::uint8_t>;
using Element = std::map<Permutation, Coefficient>;  // a sum of the basis elements T_w

auto accumulate(Coefficient& target, const Coefficient& source, int dv, int dz, int factor = 1)
    -> void {
    for (const auto& [power, value] : source) {
        const std::pair<int, int> shifted{power.first + dv, power.second + dz};
        BigInt& t = target[shifted];
        t = factor > 0 ? t + value : t - value;
    }
    std::erase_if(target, [](const auto& term) { return term.second.is_zero(); });
}

// x T_i, or x T_i^-1 = x T_i - z x, with T_i^2 = z T_i + 1.
auto times_generator(const Element& x, std::size_t i, bool inverse) -> Element {
    Element out;
    for (const auto& [w, c] : x) {
        Permutation swapped = w;
        std::swap(swapped.at(i), swapped.at(i + 1));
        accumulate(out[swapped], c, 0, 0);
        if (w.at(i) > w.at(i + 1)) {
            accumulate(out[w], c, 0, 1);
        }
        if (inverse) {
            accumulate(out[w], c, 0, 1, -1);
        }
    }
    std::erase_if(out, [](const auto& term) { return term.second.empty(); });
    return out;
}

// The Ocneanu trace of T_w, with tr(x T_last) = v^-1 tr(x) and tr(x) = (v^-1 - v) / z tr(x) when
// x leaves the last strand alone.
auto trace(const Permutation& w, std::map<Permutation, Coefficient>& memory) -> Coefficient {
    const std::size_t n = w.size();
    if (n <= 1) {
        return {{{0, 0}, number(1)}};
    }
    if (const auto it = memory.find(w); it != memory.end()) {
        return it->second;
    }
    const auto at = static_cast<std::size_t>(
        std::distance(w.begin(), std::ranges::find(w, static_cast<std::uint8_t>(n - 1))));
    Permutation shorter = w;
    shorter.erase(std::next(shorter.begin(), static_cast<std::ptrdiff_t>(at)));
    Coefficient out;
    if (at == n - 1) {
        const Coefficient inner = trace(shorter, memory);
        accumulate(out, inner, -1, -1);
        accumulate(out, inner, 1, -1, -1);
    } else {
        // T_w = T_u T_(n-2) T_(n-3) .. T_at, u being w with the largest value moved to the end.
        Element x{{shorter, {{{0, 0}, number(1)}}}};
        for (std::size_t i = n - 2; i-- > at;) {
            x = times_generator(x, i, false);
        }
        for (const auto& [u, c] : x) {
            const Coefficient inner = trace(u, memory);
            for (const auto& [power, value] : c) {
                for (const auto& [other, factor] : inner) {
                    const std::pair<int, int> sum{power.first + other.first - 1,
                                                  power.second + other.second};
                    BigInt& t = out[sum];
                    t = t + value * factor;
                }
            }
        }
        std::erase_if(out, [](const auto& term) { return term.second.is_zero(); });
    }
    memory.emplace(w, out);
    return out;
}

}  // namespace

auto homfly_polynomial(const std::vector<int>& word, std::size_t strands)
    -> Result<HomflyPolynomial> {
    if (strands == 0) {
        return make_error<HomflyPolynomial>(MathError::domain_error);
    }
    if (strands > kMaxHomflyStrands || word.size() > kMaxCrossings) {
        return make_error<HomflyPolynomial>(MathError::not_implemented);
    }
    Permutation start(strands);
    std::ranges::iota(start, std::uint8_t{0});
    Element x{{start, {{{0, 0}, number(1)}}}};
    int writhe = 0;
    for (const int g : word) {
        const auto i = static_cast<std::size_t>(std::abs(static_cast<std::int64_t>(g)));
        if (g == 0 || i >= strands) {
            return make_error<HomflyPolynomial>(MathError::domain_error);
        }
        x = times_generator(x, i - 1, g < 0);
        writhe += g > 0 ? 1 : -1;
    }
    std::map<Permutation, Coefficient> memory;
    HomflyPolynomial out;
    for (const auto& [w, c] : x) {
        const Coefficient inner = trace(w, memory);
        for (const auto& [power, value] : c) {
            for (const auto& [other, factor] : inner) {
                const std::pair<int, int> sum{power.first + other.first + writhe,
                                              power.second + other.second};
                BigInt& t = out.terms[sum];
                t = t + value * factor;
            }
        }
    }
    std::erase_if(out.terms, [](const auto& term) { return term.second.is_zero(); });
    return out;
}

auto HomflyPolynomial::to_string() const -> std::string {
    std::string out;
    for (const auto& [power, c] : terms) {
        const bool negative = c.sign() < 0;
        out += out.empty() ? (negative ? "-" : "") : (negative ? " - " : " + ");
        const auto [v, z] = power;
        if (c.abs() != number(1) || (v == 0 && z == 0)) {
            out += c.abs().to_string();
        }
        if (v != 0) {
            out += "v" + (v == 1 ? std::string{} : std::format("^{}", v));
        }
        if (z != 0) {
            out += "z" + (z == 1 ? std::string{} : std::format("^{}", z));
        }
    }
    return out.empty() ? "0" : out;
}

}  // namespace nimblecas::topology
