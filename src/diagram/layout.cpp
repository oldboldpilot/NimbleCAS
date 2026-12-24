// Layouts of networks, their drawing, and their text forms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diagram;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.graph;
import nimblecas.graphics;

namespace nimblecas::diagram {

namespace {

using graphics::Color;
using graphics::Path;
using graphics::Point;
using graphics::Scene;
using graphics::Style;
using graphics::Text;

constexpr double kSize = 12.0;
constexpr double kGap = 28.0;
constexpr double kMargin = 24.0;
constexpr std::size_t kMaxDummies = 20000;

auto valid(const Network& n) -> std::optional<MathError> {
    if (n.nodes.size() > kMaxNodes || n.edges.size() > kMaxEdges) {
        return MathError::not_implemented;
    }
    const bool inside = std::ranges::all_of(
        n.edges, [&](const Edge& e) { return e.from < n.nodes.size() && e.to < n.nodes.size(); });
    return inside ? std::nullopt : std::optional{MathError::domain_error};
}

auto node_size(const Node& node) -> Point {
    const std::string label = graphics::fit_text(node.label, kSize, 200.0);
    const double w = graphics::text_width(label, kSize);
    switch (node.shape) {
        case Shape::circle:
        case Shape::double_circle: {
            const double d = std::max(34.0, w + 16.0);
            return {d, d};
        }
        case Shape::diamond: return {std::max(44.0, w * 1.6 + 20.0), 44.0};
        case Shape::ellipse: return {std::max(44.0, w * 1.3 + 16.0), 34.0};
        case Shape::plain: return {std::max(16.0, w + 6.0), 22.0};
        default: return {std::max(34.0, w + 18.0), 30.0};
    }
}

// The point of the outline of a node on the way from its centre towards `to`.
auto outline(Point centre, Point size, Shape shape, Point to) -> Point {
    const double dx = to.x - centre.x;
    const double dy = to.y - centre.y;
    const double a = size.x / 2.0;
    const double b = size.y / 2.0;
    double reach = 0.0;
    if (shape == Shape::ellipse || shape == Shape::circle || shape == Shape::double_circle) {
        reach = std::sqrt(dx * dx / (a * a) + dy * dy / (b * b));
    } else if (shape == Shape::diamond) {
        reach = std::abs(dx) / a + std::abs(dy) / b;
    } else {
        reach = std::max(std::abs(dx) / a, std::abs(dy) / b);
    }
    return reach > 0.0 ? Point{centre.x + dx / reach, centre.y + dy / reach} : Point{centre.x, centre.y - b};
}

// The first of a few places along the route where the label meets nothing already there.
auto free_place(const Page& sheet, const std::vector<Point>& route, Text text,
                const std::vector<graphics::Rect>& taken) -> Point {
    double length = 0.0;
    for (const auto& [a, b] : route | std::views::adjacent<2>) {
        length += std::hypot(b.x - a.x, b.y - a.y);
    }
    std::optional<Point> first;
    for (const double part : {0.5, 0.35, 0.65, 0.25, 0.75, 0.15, 0.85}) {
        double left = part * length;
        Point at = route.front();
        for (const auto& [a, b] : route | std::views::adjacent<2>) {
            const double step = std::hypot(b.x - a.x, b.y - a.y);
            if (left <= step) {
                const double t = step > 0.0 ? left / step : 0.0;
                at = {std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
                break;
            }
            left -= step;
        }
        const Point p = sheet.at(at);
        text.at = {p.x, p.y + 4.0 * sheet.scale};
        first = first.value_or(text.at);
        const graphics::Rect box = graphics::text_bounds(text);
        if (std::ranges::none_of(taken, [&](const graphics::Rect& r) {
                return box.x < r.x + r.width && r.x < box.x + box.width && box.y < r.y + r.height &&
                       r.y < box.y + box.height;
            })) {
            return text.at;
        }
    }
    return *first;
}

// --- Layered -------------------------------------------------------------------

struct Layered {
    std::vector<Point> centres;                     // nodes first, then dummies
    std::vector<std::vector<std::size_t>> chains;   // of each edge: from, dummies, to
};

auto layered(const Network& n, const std::vector<Point>& sizes) -> Result<Layered> {
    const std::size_t count = n.nodes.size();
    std::vector<std::pair<std::size_t, std::size_t>> arrows;
    for (const Edge& e : n.edges) {
        arrows.emplace_back(e.from, e.to);
    }
    std::vector<std::size_t> layer = layers_of(count, arrows);
    std::vector<double> width;
    for (const Point& s : sizes) {
        width.push_back(s.x);
    }
    // A loop stands to the right of its node.
    for (const Edge& e : n.edges) {
        if (e.from == e.to) {
            width[e.from] = sizes[e.from].x + 100.0;
        }
    }
    // Dummy vertices stand where a long edge crosses a layer.
    Layered out;
    std::vector<std::pair<std::size_t, std::size_t>> links;  // between neighbouring layers
    for (const Edge& e : n.edges) {
        std::vector<std::size_t> chain{e.from};
        if (e.from != e.to) {
            const std::size_t a = layer[e.from];
            const std::size_t b = layer[e.to];
            const std::size_t span = a < b ? b - a : a - b;
            for (std::size_t k = 1; k < span; ++k) {
                if (width.size() > count + kMaxDummies) {
                    return make_error<Layered>(MathError::not_implemented);
                }
                chain.push_back(width.size());
                width.push_back(8.0);
                layer.push_back(a < b ? a + k : a - k);
            }
        }
        chain.push_back(e.to);
        for (const auto& [u, v] : chain | std::views::adjacent<2>) {
            if (layer[u] != layer[v]) {
                links.emplace_back(u, v);
            }
        }
        out.chains.push_back(std::move(chain));
    }
    const std::size_t total = width.size();
    const std::size_t depth = total == 0 ? 0 : std::ranges::max(layer) + 1;
    std::vector<std::vector<std::size_t>> rows(depth);
    for (std::size_t v = 0; v < total; ++v) {
        rows[layer[v]].push_back(v);
    }
    std::vector<std::vector<std::size_t>> above(total);
    std::vector<std::vector<std::size_t>> below(total);
    for (const auto& [u, v] : links) {
        const std::size_t high = layer[u] < layer[v] ? u : v;
        const std::size_t low = high == u ? v : u;
        below[high].push_back(low);
        above[low].push_back(high);
    }
    // Order each row by the mean position of the neighbours in the row before.
    std::vector<double> position(total, 0.0);
    const auto number_row = [&](const std::vector<std::size_t>& row) {
        for (std::size_t i = 0; i < row.size(); ++i) {
            position[row[i]] = static_cast<double>(i);
        }
    };
    std::ranges::for_each(rows, number_row);
    const auto mean = [&](const std::vector<std::size_t>& near, const std::vector<double>& of, double otherwise) {
        if (near.empty()) {
            return otherwise;
        }
        double sum = 0.0;
        for (const std::size_t v : near) {
            sum += of[v];
        }
        return sum / static_cast<double>(near.size());
    };
    for (int sweep = 0; sweep < 8; ++sweep) {
        const bool down = sweep % 2 == 0;
        for (std::size_t k = 1; k < depth; ++k) {
            const std::size_t which = down ? k : depth - 1 - k;
            auto& row = rows[which];
            std::vector<std::pair<double, std::size_t>> keys;
            for (const std::size_t v : row) {
                keys.emplace_back(mean(down ? above[v] : below[v], position, position[v]), v);
            }
            std::ranges::stable_sort(keys, {}, &std::pair<double, std::size_t>::first);
            std::ranges::copy(keys | std::views::values, row.begin());
            number_row(row);
        }
    }
    // Positions: each vertex wants the mean of its neighbours; rows keep their order and gaps.
    std::vector<double> x(total, 0.0);
    for (const auto& row : rows) {
        double at = 0.0;
        for (const std::size_t v : row) {
            x[v] = at + width[v] / 2.0;
            at += width[v] + kGap;
        }
    }
    for (int sweep = 0; sweep < 12; ++sweep) {
        const bool down = sweep % 2 == 0;
        for (std::size_t k = 0; k < depth; ++k) {
            const std::size_t which = down ? k : depth - 1 - k;
            const auto& row = rows[which];
            std::vector<double> wanted;
            for (const std::size_t v : row) {
                wanted.push_back(mean(down ? above[v] : below[v], x, x[v]));
            }
            // The average of packing from the left and from the right is also separated.
            std::vector<double> left = wanted;
            std::vector<double> right = wanted;
            for (std::size_t i = 1; i < row.size(); ++i) {
                const std::size_t j = i - 1;
                left[i] = std::max(left[i], left[j] + (width[row[j]] + width[row[i]]) / 2.0 + kGap);
            }
            for (std::size_t i = row.size(); i-- > 1;) {
                const std::size_t j = i - 1;
                right[j] = std::min(right[j], right[i] - (width[row[j]] + width[row[i]]) / 2.0 - kGap);
            }
            for (std::size_t i = 0; i < row.size(); ++i) {
                x[row[i]] = (left[i] + right[i]) / 2.0;
            }
        }
    }
    const bool labelled = std::ranges::any_of(n.edges, [](const Edge& e) { return !e.label.empty(); });
    double tallest = 30.0;
    for (const Point& s : sizes) {
        tallest = std::max(tallest, s.y);
    }
    const double step = tallest + (labelled ? 58.0 : 42.0);
    for (std::size_t v = 0; v < total; ++v) {
        out.centres.push_back({x[v], static_cast<double>(layer[v]) * step});
    }
    return out;
}

// --- Tidy tree ------------------------------------------------------------------

auto tree(const Network& n, const std::vector<Point>& sizes) -> Result<std::vector<Point>> {
    const std::size_t count = n.nodes.size();
    std::vector<std::vector<std::size_t>> children(count);
    std::vector<bool> has_parent(count, false);
    for (const Edge& e : n.edges) {
        if (e.from == e.to || has_parent[e.to]) {
            return make_error<std::vector<Point>>(MathError::domain_error);
        }
        has_parent[e.to] = true;
        children[e.from].push_back(e.to);
    }
    // Parents before children; a node never reached lies on a cycle.
    std::vector<std::size_t> order;
    std::vector<std::size_t> depth(count, 0);
    for (std::size_t v = 0; v < count; ++v) {
        if (!has_parent[v]) {
            order.push_back(v);
        }
    }
    const std::vector<std::size_t> roots = order;
    for (std::size_t i = 0; i < order.size(); ++i) {
        const std::size_t v = order[i];
        for (const std::size_t c : children[v]) {
            depth[c] = depth[v] + 1;
            order.push_back(c);
        }
    }
    if (order.size() != count) {
        return make_error<std::vector<Point>>(MathError::domain_error);
    }
    // The contour of a subtree: how far left and right it reaches on each level below its root,
    // from the root's centre.
    struct Reach {
        double left;
        double right;
    };
    using Contour = std::deque<Reach>;
    std::vector<Contour> contour(count);
    std::vector<double> offset(count, 0.0);
    // Puts subtrees side by side; returns their joint contour from the first one's centre.
    const auto join = [&](const std::vector<std::size_t>& roots_of) {
        Contour all;
        for (const std::size_t c : roots_of) {
            double shift = 0.0;
            if (!all.empty()) {
                shift = -std::numeric_limits<double>::infinity();
                for (const auto& [have, next] : std::views::zip(all, contour[c])) {
                    shift = std::max(shift, have.right - next.left + kGap);
                }
            }
            offset[c] = shift;
            std::size_t level = 0;
            for (const Reach& r : contour[c]) {
                if (level < all.size()) {
                    all[level].left = std::min(all[level].left, r.left + shift);
                    all[level].right = std::max(all[level].right, r.right + shift);
                } else {
                    all.push_back({r.left + shift, r.right + shift});
                }
                ++level;
            }
            contour[c].clear();
        }
        return all;
    };
    for (const std::size_t v : order | std::views::reverse) {
        Contour below = join(children[v]);
        if (!children[v].empty()) {
            const double middle = (offset[children[v].front()] + offset[children[v].back()]) / 2.0;
            for (const std::size_t c : children[v]) {
                offset[c] -= middle;
            }
            for (Reach& r : below) {
                r.left -= middle;
                r.right -= middle;
            }
        }
        below.push_front({-sizes[v].x / 2.0, sizes[v].x / 2.0});
        contour[v] = std::move(below);
    }
    join(roots);
    std::vector<Point> centres(count);
    double tallest = 30.0;
    for (const Point& s : sizes) {
        tallest = std::max(tallest, s.y);
    }
    for (const std::size_t v : order) {
        if (!has_parent[v]) {
            centres[v] = {offset[v], 0.0};
        }
        for (const std::size_t c : children[v]) {
            centres[c] = {centres[v].x + offset[c], static_cast<double>(depth[c]) * (tallest + 36.0)};
        }
    }
    return centres;
}

// --- Circle, grid and forces -----------------------------------------------------

auto largest(const std::vector<Point>& sizes) -> Point {
    Point out{1.0, 1.0};
    for (const Point& s : sizes) {
        out = {std::max(out.x, s.x), std::max(out.y, s.y)};
    }
    return out;
}

auto circular(const std::vector<Point>& sizes) -> std::vector<Point> {
    const auto count = static_cast<double>(sizes.size());
    const Point most = largest(sizes);
    // Neighbours on the circle are a diagonal and a gap apart.
    const double apart = std::sqrt(most.x * most.x + most.y * most.y) + kGap;
    const double radius =
        sizes.size() < 2 ? 0.0 : apart / (2.0 * std::sin(std::numbers::pi / count)) + 1.0;
    std::vector<Point> out;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        const double a = 2.0 * std::numbers::pi * static_cast<double>(i) / count - std::numbers::pi / 2.0;
        out.push_back({radius * std::cos(a), radius * std::sin(a)});
    }
    return out;
}

auto lattice(const std::vector<Point>& sizes) -> std::vector<Point> {
    std::size_t side = 1;
    while (side * side < sizes.size()) {
        ++side;
    }
    const Point most = largest(sizes);
    std::vector<Point> out;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        const std::size_t column = i % side;
        const std::size_t row = i / side;
        out.push_back({static_cast<double>(column) * (most.x + kGap), static_cast<double>(row) * (most.y + kGap * 1.5)});
    }
    return out;
}

auto forces(const Network& n, const std::vector<Point>& sizes) -> Result<std::vector<Point>> {
    const std::size_t count = n.nodes.size();
    if (count > 400) {
        return make_error<std::vector<Point>>(MathError::not_implemented);
    }
    // A start from a fixed generator, not from the circle, which symmetry would preserve.
    std::uint64_t state = 0x9e3779b97f4a7c15ULL;
    const auto unit = [&state] {
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) * 0x1.0p-53;
    };
    const double ideal = 90.0;
    const double side = ideal * std::sqrt(static_cast<double>(std::max<std::size_t>(count, 1)));
    std::vector<Point> at;
    for (std::size_t i = 0; i < count; ++i) {
        const double x = unit() * side;
        at.push_back({x, unit() * side});
    }
    constexpr int rounds = 300;
    for (int round = 0; round < rounds; ++round) {
        std::vector<Point> push(count, Point{0.0, 0.0});
        for (std::size_t i = 0; i < count; ++i) {
            for (std::size_t j = i + 1; j < count; ++j) {
                const double dx = at[i].x - at[j].x;
                const double dy = at[i].y - at[j].y;
                const double square = std::max(dx * dx + dy * dy, 0.01);
                const double f = ideal * ideal / square;
                push[i] = {push[i].x + dx * f, push[i].y + dy * f};
                push[j] = {push[j].x - dx * f, push[j].y - dy * f};
            }
        }
        for (const Edge& e : n.edges) {
            const double dx = at[e.from].x - at[e.to].x;
            const double dy = at[e.from].y - at[e.to].y;
            const double f = std::sqrt(dx * dx + dy * dy) / ideal;
            push[e.from] = {push[e.from].x - dx * f, push[e.from].y - dy * f};
            push[e.to] = {push[e.to].x + dx * f, push[e.to].y + dy * f};
        }
        const double heat = side / 8.0 * (1.0 - static_cast<double>(round) / rounds) + 0.5;
        for (std::size_t i = 0; i < count; ++i) {
            // A weak pull to the middle keeps separate components together.
            const double px = push[i].x + (side / 2.0 - at[i].x) * 0.05;
            const double py = push[i].y + (side / 2.0 - at[i].y) * 0.05;
            const double length = std::sqrt(px * px + py * py);
            if (length > 0.0) {
                const double move = std::min(length, heat) / length;
                at[i] = {at[i].x + px * move, at[i].y + py * move};
            }
        }
    }
    // Spread all centres by one factor until no two boxes meet.
    double factor = 1.0;
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t j = i + 1; j < count; ++j) {
            const double dx = std::abs(at[i].x - at[j].x);
            const double dy = std::abs(at[i].y - at[j].y);
            const double across = dx > 0.0 ? ((sizes[i].x + sizes[j].x) / 2.0 + 8.0) / dx : 1e9;
            const double along = dy > 0.0 ? ((sizes[i].y + sizes[j].y) / 2.0 + 8.0) / dy : 1e9;
            factor = std::max(factor, std::min(across, along));
        }
    }
    if (!(factor <= 50.0)) {
        return lattice(sizes);
    }
    for (Point& p : at) {
        p = {std::floor(p.x * factor + 0.50003), std::floor(p.y * factor + 0.50003)};
    }
    return at;
}

// --- Text forms ------------------------------------------------------------------

// Valid UTF-8 without control characters.
auto clean(std::string_view text) -> std::u32string {
    std::u32string out = graphics::decode_text(text);
    for (char32_t& c : out) {
        if (c < 32 || (c >= 127 && c < 160)) {
            c = U' ';
        }
    }
    return out;
}
auto dot_text(std::string_view text) -> std::string {
    std::u32string out;
    for (const char32_t c : clean(text)) {
        if (c == U'"' || c == U'\\') {
            out += U'\\';
        }
        out += c;
    }
    return graphics::encode_utf8(out);
}
auto mermaid_text(std::string_view text) -> std::string {
    std::string out;
    for (const char32_t c : clean(text)) {
        if (std::u32string_view{U"\"#&<>|`\\;[]{}()"}.contains(c)) {
            out += std::format("#{};", static_cast<std::uint32_t>(c));
        } else {
            out += graphics::encode_utf8(std::u32string(1, c));
        }
    }
    return out.empty() ? " " : out;
}

}  // namespace

// --- Shared ----------------------------------------------------------------------

auto theme(bool dark) -> Theme {
    return dark ? Theme{{24, 24, 27, 255}, {228, 228, 231, 255}, {39, 39, 42, 255}, {161, 161, 170, 255}}
                : Theme{{255, 255, 255, 255}, {39, 39, 42, 255}, {244, 244, 245, 255}, {82, 82, 91, 255}};
}

auto series(std::size_t index) -> Color {
    constexpr std::array<Color, 7> colors{{{0, 114, 178, 255},
                                           {230, 159, 0, 255},
                                           {0, 158, 115, 255},
                                           {213, 94, 0, 255},
                                           {204, 121, 167, 255},
                                           {86, 180, 233, 255},
                                           {153, 153, 153, 255}}};
    return colors.at(index % colors.size());
}

auto put_label(Scene& scene, Text text) -> void {
    const bool upright = std::abs(std::abs(text.angle) - 90.0) < 45.0;
    text.text = graphics::fit_text(text.text, text.size, (upright ? scene.height : scene.width) - 4.0);
    if (text.text.empty()) {
        return;
    }
    const graphics::Rect box = graphics::text_bounds(text);
    const auto shift = [](double low, double extent, double room) {
        return low < 1.0 ? 1.0 - low : low + extent > room - 1.0 ? std::max(room - 1.0 - low - extent, 1.0 - low) : 0.0;
    };
    text.at.x += shift(box.x, box.width, scene.width);
    text.at.y += shift(box.y, box.height, scene.height);
    scene.add(std::move(text));
}

auto page(double width, double height, const Options& options) -> Page {
    const double title = options.title.empty() ? 0.0 : 26.0;
    const double room = 4096.0 - 2.0 * kMargin - title;
    Page out;
    out.scale = std::min({1.0, room / std::max(width, 1.0), room / std::max(height, 1.0)});
    const double across = std::max(width * out.scale + 2.0 * kMargin,
                                   std::min(graphics::text_width(options.title, 14.0) + 2.0 * kMargin, 600.0));
    const double w = std::clamp(across, 80.0, 4096.0);
    const double h = std::clamp(height * out.scale + 2.0 * kMargin + title, 60.0, 4096.0);
    out.scene = Scene{.width = w, .height = h, .background = theme(options.dark).background, .title = options.title,
                      .elements = {}};
    out.left = (w - width * out.scale) / 2.0;
    out.top = kMargin + title + (h - title - 2.0 * kMargin - height * out.scale) / 2.0;
    if (!options.title.empty()) {
        put_label(out.scene, {.at = {w / 2.0, 22.0}, .text = options.title, .size = 14.0,
                              .color = theme(options.dark).ink, .anchor = graphics::Anchor::middle});
    }
    return out;
}

auto layers_of(std::size_t nodes, std::span<const std::pair<std::size_t, std::size_t>> arrows)
    -> std::vector<std::size_t> {
    std::vector<std::vector<std::size_t>> out(nodes);
    for (std::size_t i = 0; i < arrows.size(); ++i) {
        out[arrows[i].first].push_back(i);
    }
    // Depth-first search without recursion; an arrow back to a vertex still open is turned round.
    enum class Seen : std::uint8_t { never, open, done };
    std::vector<Seen> seen(nodes, Seen::never);
    std::vector<std::vector<std::size_t>> forward(nodes);
    std::vector<std::size_t> waiting(nodes, 0);
    for (std::size_t root = 0; root < nodes; ++root) {
        if (seen[root] != Seen::never) {
            continue;
        }
        std::vector<std::pair<std::size_t, std::size_t>> stack{{root, 0}};
        seen[root] = Seen::open;
        while (!stack.empty()) {
            auto& [v, next] = stack.back();
            if (next == out[v].size()) {
                seen[v] = Seen::done;
                stack.pop_back();
                continue;
            }
            const std::size_t from = v;
            const std::size_t to = arrows[out[from][next++]].second;
            if (to == from) {
                continue;
            }
            const bool back = seen[to] == Seen::open;
            forward[back ? to : from].push_back(back ? from : to);
            ++waiting[back ? from : to];
            if (seen[to] == Seen::never) {
                seen[to] = Seen::open;
                stack.emplace_back(to, 0);
            }
        }
    }
    std::vector<std::size_t> layer(nodes, 0);
    std::vector<std::size_t> ready;
    for (std::size_t v = 0; v < nodes; ++v) {
        if (waiting[v] == 0) {
            ready.push_back(v);
        }
    }
    for (std::size_t i = 0; i < ready.size(); ++i) {
        const std::size_t v = ready[i];
        for (const std::size_t to : forward[v]) {
            layer[to] = std::max(layer[to], layer[v] + 1);
            if (--waiting[to] == 0) {
                ready.push_back(to);
            }
        }
    }
    return layer;
}

// --- Placement and drawing -------------------------------------------------------

namespace {

// The size of the drawing and the route of each edge, from the centres of the nodes.
auto finish(const Network& n, const std::vector<Point>& centres, const std::vector<std::vector<Point>>& bends, Placement& out) -> void {
    // Room for everything, with loops above their nodes.
    double left = 0.0;
    double right = 0.0;
    double top = 0.0;
    double bottom = 0.0;
    bool any = false;
    const auto take = [&](double x, double y) {
        left = any ? std::min(left, x) : x;
        right = any ? std::max(right, x) : x;
        top = any ? std::min(top, y) : y;
        bottom = any ? std::max(bottom, y) : y;
        any = true;
    };
    for (const auto& [c, s] : std::views::zip(centres, out.sizes)) {
        take(c.x - s.x / 2.0, c.y - s.y / 2.0);
        take(c.x + s.x / 2.0, c.y + s.y / 2.0);
    }
    for (const auto& [e, bend] : std::views::zip(n.edges, bends)) {
        if (e.from == e.to && bend.empty()) {
            take(centres[e.from].x + out.sizes[e.from].x / 2.0 + 44.0, centres[e.from].y - out.sizes[e.from].y / 2.0 - 8.0);
        }
    }
    for (const auto& chain : bends) {
        std::ranges::for_each(chain, [&](Point p) { take(p.x, p.y); });
    }
    const auto moved = [&](Point p) { return Point{p.x - left + 18.0, p.y - top + 6.0}; };
    out.width = right - left + 36.0;
    out.height = bottom - top + 12.0;
    for (const Point& c : centres) {
        out.centres.push_back(moved(c));
    }
    // How many edges join each pair, to bend those that would lie on each other.
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> joined;
    for (const Edge& e : n.edges) {
        ++joined[std::minmax(e.from, e.to)];
    }
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> drawn;
    for (std::size_t i = 0; i < n.edges.size(); ++i) {
        const Edge& e = n.edges[i];
        const Point a = out.centres[e.from];
        const Point b = out.centres[e.to];
        const Point size_a = out.sizes[e.from];
        const Point size_b = out.sizes[e.to];
        const Shape shape_a = n.nodes[e.from].shape;
        const Shape shape_b = n.nodes[e.to].shape;
        const std::size_t among = joined[std::minmax(e.from, e.to)];
        const std::size_t index = drawn[std::minmax(e.from, e.to)]++;
        std::vector<Point> route;
        if (e.from == e.to && bends[i].empty()) {
            const double grow = 6.0 * static_cast<double>(std::min<std::size_t>(index, 3));
            const Point start = outline(a, size_a, shape_a, {a.x + size_a.x, a.y - size_a.y * 0.6});
            const Point end = outline(a, size_a, shape_a, {a.x + size_a.x, a.y + size_a.y * 0.6});
            const double reach = a.x + size_a.x / 2.0 + 34.0 + grow;
            route = {start, {reach, a.y - size_a.y / 2.0 - 8.0 - grow}, {reach, a.y + size_a.y / 2.0 + 8.0 + grow}, end};
        } else {
            std::vector<Point> through;
            for (const Point& p : bends[i]) {
                through.push_back(moved(p));
            }
            if (among > 1 && through.empty()) {
                const Point low = e.from < e.to ? a : b;
                const Point high = e.from < e.to ? b : a;
                const double dx = high.x - low.x;
                const double dy = high.y - low.y;
                const double length = std::max(std::hypot(dx, dy), 1.0);
                const double side = (static_cast<double>(index) - static_cast<double>(among - 1) / 2.0) * 44.0;
                through.push_back({(a.x + b.x) / 2.0 - dy / length * side, (a.y + b.y) / 2.0 + dx / length * side});
            }
            route.push_back(outline(a, size_a, shape_a, through.empty() ? b : through.front()));
            route.insert(route.end(), through.begin(), through.end());
            route.push_back(outline(b, size_b, shape_b, through.empty() ? a : through.back()));
        }
        out.routes.push_back(std::move(route));
    }
}

}  // namespace

auto place(const Network& n, Layout layout) -> Result<Placement> {
    if (const auto bad = valid(n)) {
        return make_error<Placement>(*bad);
    }
    Placement out;
    for (const Node& node : n.nodes) {
        out.sizes.push_back(node_size(node));
    }
    std::vector<std::vector<Point>> bends(n.edges.size());  // the dummies of each edge
    const auto centres_of = [&]() -> Result<std::vector<Point>> {
        switch (layout) {
            case Layout::layered:
                return layered(n, out.sizes).transform([&](const auto& made) {
                    for (const auto& [bend, chain] : std::views::zip(bends, made.chains)) {
                        for (std::size_t k = 1; k + 1 < chain.size(); ++k) {
                            bend.push_back(made.centres.at(chain.at(k)));
                        }
                    }
                    return made.centres | std::views::take(n.nodes.size()) | std::ranges::to<std::vector>();
                });
            case Layout::tree: return tree(n, out.sizes);
            case Layout::force: return forces(n, out.sizes);
            case Layout::circular: return circular(out.sizes);
            case Layout::grid: return lattice(out.sizes);
            case Layout::planar: return planar_centres(n, out.sizes, bends);
        }
        return std::vector<Point>{};
    };
    return centres_of().transform([&](const std::vector<Point>& centres) {
        finish(n, centres, bends, out);
        return std::move(out);
    });
}

auto draw(const Network& n, Layout layout, const Options& options) -> Result<Scene> {
    return place(n, layout).and_then([&](auto placed) -> Result<Scene> {
        const Theme colors = theme(options.dark);
        Page sheet = page(placed.width, placed.height, options);
        const double k = sheet.scale;
        Scene& scene = sheet.scene;
        std::vector<Text> labels;
        // Where nodes and earlier labels are, to keep labels off them.
        std::vector<graphics::Rect> taken;
        for (const auto& [centre, size] : std::views::zip(placed.centres, placed.sizes)) {
            const Point c = sheet.at(centre);
            taken.push_back({c.x - size.x * k / 2.0, c.y - size.y * k / 2.0, size.x * k, size.y * k});
        }
        for (const auto& [edge, route] : std::views::zip(n.edges, placed.routes)) {
            Path path;
            path.style = Style::stroked(colors.edge, 1.3 * k);
            if (edge.dash != Dash::solid) {
                path.style.dash = edge.dash == Dash::dashed ? std::vector{6.0 * k, 4.0 * k} : std::vector{1.5 * k, 3.0 * k};
            }
            path.move_to(sheet.at(route.front()));
            const bool curl = edge.from == edge.to && route.size() == 4;  // a loop without bends
            if (curl) {
                path.cubic_to(sheet.at(route[1]), sheet.at(route[2]), sheet.at(route[3]));
            } else {
                for (const Point& p : route | std::views::drop(1)) {
                    path.line_to(sheet.at(p));
                }
            }
            scene.add(std::move(path));
            if (n.directed && edge.arrow) {
                const Point tip = sheet.at(route.back());
                const Point before = sheet.at(*std::next(route.rbegin()));
                const double dx = tip.x - before.x;
                const double dy = tip.y - before.y;
                const double length = std::hypot(dx, dy);
                if (length > 0.0) {
                    const double ux = dx / length;
                    const double uy = dy / length;
                    const double s = 8.0 * k;
                    scene.add(graphics::Polygon{
                        .points = {tip,
                                   {tip.x - ux * s - uy * s * 0.45, tip.y - uy * s + ux * s * 0.45},
                                   {tip.x - ux * s + uy * s * 0.45, tip.y - uy * s - ux * s * 0.45}},
                        .style = Style::filled(colors.edge)});
                }
            }
            if (!edge.label.empty()) {
                Text text{.at = {}, .text = graphics::fit_text(edge.label, 11.0, 140.0), .size = 11.0 * k,
                          .color = colors.ink, .anchor = graphics::Anchor::middle};
                if (curl) {
                    // Right of the loop, which is three quarters of the way to its control points.
                    const Point p = sheet.at({0.25 * route[0].x + 0.75 * route[1].x, (route[0].y + route[3].y) / 2.0});
                    text.at = {p.x + 4.0 * k, p.y + 4.0 * k};
                    text.anchor = graphics::Anchor::start;
                    taken.push_back(graphics::text_bounds(text));
                } else {
                    text.at = free_place(sheet, route, text, taken);
                    taken.push_back(graphics::text_bounds(text));
                }
                labels.push_back(std::move(text));
            }
        }
        for (const auto& [node, centre, size] : std::views::zip(n.nodes, placed.centres, placed.sizes)) {
            const Point c = sheet.at(centre);
            const double a = size.x * k / 2.0;
            const double b = size.y * k / 2.0;
            const Style style{.fill = colors.fill, .stroke = colors.ink, .width = 1.2 * k, .dash = {}};
            switch (node.shape) {
                case Shape::box:
                    scene.add(graphics::Polygon{
                        .points = {{c.x - a, c.y - b}, {c.x + a, c.y - b}, {c.x + a, c.y + b}, {c.x - a, c.y + b}},
                        .style = style});
                    break;
                case Shape::rounded: {
                    const double r = std::min(8.0 * k, b);
                    Path p;
                    p.style = style;
                    p.move_to({c.x - a + r, c.y - b})
                        .line_to({c.x + a - r, c.y - b})
                        .quad_to({c.x + a, c.y - b}, {c.x + a, c.y - b + r})
                        .line_to({c.x + a, c.y + b - r})
                        .quad_to({c.x + a, c.y + b}, {c.x + a - r, c.y + b})
                        .line_to({c.x - a + r, c.y + b})
                        .quad_to({c.x - a, c.y + b}, {c.x - a, c.y + b - r})
                        .line_to({c.x - a, c.y - b + r})
                        .quad_to({c.x - a, c.y - b}, {c.x - a + r, c.y - b})
                        .close();
                    scene.add(std::move(p));
                    break;
                }
                case Shape::ellipse: {
                    constexpr double h = 0.5522847498;  // a circle as four cubics
                    Path p;
                    p.style = style;
                    p.move_to({c.x + a, c.y})
                        .cubic_to({c.x + a, c.y + b * h}, {c.x + a * h, c.y + b}, {c.x, c.y + b})
                        .cubic_to({c.x - a * h, c.y + b}, {c.x - a, c.y + b * h}, {c.x - a, c.y})
                        .cubic_to({c.x - a, c.y - b * h}, {c.x - a * h, c.y - b}, {c.x, c.y - b})
                        .cubic_to({c.x + a * h, c.y - b}, {c.x + a, c.y - b * h}, {c.x + a, c.y})
                        .close();
                    scene.add(std::move(p));
                    break;
                }
                case Shape::circle: scene.add(graphics::Circle{c, a, style}); break;
                case Shape::double_circle:
                    scene.add(graphics::Circle{c, a, style});
                    scene.add(graphics::Circle{c, std::max(a - 4.0 * k, 1.0), style});
                    break;
                case Shape::diamond:
                    scene.add(graphics::Polygon{.points = {{c.x, c.y - b}, {c.x + a, c.y}, {c.x, c.y + b}, {c.x - a, c.y}},
                                                .style = style});
                    break;
                case Shape::plain: break;
            }
            put_label(scene, {.at = {c.x, c.y + 4.3 * k}, .text = graphics::fit_text(node.label, kSize, 200.0),
                              .size = kSize * k, .color = colors.ink, .anchor = graphics::Anchor::middle});
        }
        // Edge labels last, on a patch of background so that lines do not run through them.
        for (Text& t : labels) {
            const graphics::Rect box = graphics::text_bounds(t);
            scene.add(graphics::Polygon{.points = {{box.x - 2, box.y}, {box.x + box.width + 2, box.y},
                                                   {box.x + box.width + 2, box.y + box.height}, {box.x - 2, box.y + box.height}},
                                        .style = Style::filled(colors.background)});
            put_label(scene, std::move(t));
        }
        return std::move(sheet.scene);
    });
}

// --- Sources of networks ---------------------------------------------------------

auto network_of(const Graph& g) -> Result<Network> {
    if (g.vertex_count() > kMaxNodes || g.edge_count() > kMaxEdges) {
        return make_error<Network>(MathError::not_implemented);
    }
    Network out{.nodes = {}, .edges = {}, .directed = g.is_directed()};
    for (std::size_t v = 0; v < g.vertex_count(); ++v) {
        out.nodes.push_back({std::format("{}", v), Shape::circle});
    }
    const bool weighted = std::ranges::any_of(g.edges(), [](const auto& e) { return e.weight != 1; });
    for (const auto& e : g.edges()) {
        out.edges.push_back({e.from, e.to, weighted ? std::format("{}", e.weight) : std::string{}});
    }
    return out;
}

auto expression_tree(const Expr& e) -> Result<Network> {
    if (e.size() > kMaxNodes) {
        return make_error<Network>(MathError::not_implemented);
    }
    Network out;
    std::vector<std::pair<Expr, std::optional<std::size_t>>> pending{{e, std::nullopt}};
    // Breadth first keeps the children of a node in their order.
    for (std::size_t i = 0; i < pending.size(); ++i) {
        const auto [expr, parent] = pending[i];
        if (out.nodes.size() >= kMaxNodes) {
            return make_error<Network>(MathError::not_implemented);
        }
        const std::size_t self = out.nodes.size();
        std::string label;
        Shape shape = Shape::circle;
        std::vector<Expr> children;
        std::visit(
            [&](const auto& node) {
                using T = std::decay_t<decltype(node)>;
                if constexpr (std::is_same_v<T, SymbolNode>) {
                    label = node.name;
                    shape = Shape::plain;
                } else if constexpr (std::is_same_v<T, ConstantNode>) {
                    label = expr.to_string();
                    shape = Shape::plain;
                } else if constexpr (std::is_same_v<T, AddNode>) {
                    label = "+";
                    children = node.terms;
                } else if constexpr (std::is_same_v<T, MulNode>) {
                    label = "*";
                    children = node.factors;
                } else if constexpr (std::is_same_v<T, PowerNode>) {
                    label = "^";
                    children = {node.base, node.exponent};
                } else {
                    label = node.name;
                    shape = Shape::rounded;
                    children = node.args;
                }
            },
            expr.node().value);
        out.nodes.push_back({std::move(label), shape});
        if (parent) {
            out.edges.push_back({*parent, self});
        }
        for (Expr& child : children) {
            pending.emplace_back(std::move(child), self);
        }
    }
    out.directed = false;
    return out;
}

// --- Text forms ------------------------------------------------------------------

auto to_dot(const Network& n) -> Result<std::string> {
    if (const auto bad = valid(n)) {
        return make_error<std::string>(*bad);
    }
    constexpr std::array<std::string_view, 7> shapes{"box",    "box, style=rounded", "ellipse", "circle",
                                                     "doublecircle", "diamond",      "plaintext"};
    std::string out = n.directed ? "digraph {\n" : "graph {\n";
    for (std::size_t i = 0; i < n.nodes.size(); ++i) {
        out += std::format("  n{} [label=\"{}\", shape={}];\n", i, dot_text(n.nodes[i].label),
                           shapes.at(static_cast<std::size_t>(n.nodes[i].shape)));
    }
    for (const Edge& e : n.edges) {
        out += std::format("  n{} {} n{}", e.from, n.directed ? "->" : "--", e.to);
        std::string attributes;
        if (!e.label.empty()) {
            attributes = std::format("label=\"{}\"", dot_text(e.label));
        }
        if (e.dash != Dash::solid) {
            attributes += attributes.empty() ? "" : ", ";
            attributes += e.dash == Dash::dashed ? "style=dashed" : "style=dotted";
        }
        if (n.directed && !e.arrow) {
            attributes += attributes.empty() ? "dir=none" : ", dir=none";
        }
        out += attributes.empty() ? ";\n" : " [" + attributes + "];\n";
    }
    out += "}\n";
    return out;
}

auto to_mermaid(const Network& n) -> Result<std::string> {
    if (const auto bad = valid(n)) {
        return make_error<std::string>(*bad);
    }
    constexpr std::array<std::pair<std::string_view, std::string_view>, 7> brackets{
        {{"[", "]"}, {"(", ")"}, {"([", "])"}, {"((", "))"}, {"(((", ")))"}, {"{", "}"}, {"[", "]"}}};
    std::string out = "flowchart TD\n";
    for (std::size_t i = 0; i < n.nodes.size(); ++i) {
        const auto& [open, close] = brackets.at(static_cast<std::size_t>(n.nodes[i].shape));
        out += std::format("  n{}{}\"{}\"{}\n", i, open, mermaid_text(n.nodes[i].label), close);
    }
    for (const Edge& e : n.edges) {
        const bool pointed = n.directed && e.arrow;
        const std::string_view arrow = e.dash != Dash::solid ? (pointed ? "-.->" : "-.-") : (pointed ? "-->" : "---");
        out += std::format("  n{} {}", e.from, arrow);
        if (!e.label.empty()) {
            out += std::format("|\"{}\"|", mermaid_text(e.label));
        }
        out += std::format(" n{}\n", e.to);
    }
    return out;
}

}  // namespace nimblecas::diagram
