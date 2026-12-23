// The order in which faces, lines and dots are painted so that the near ones cover the far ones.
// @author Olumuyiwa Oluwasanmi
//
// Two pieces that cover each other on the page are compared there: the depth of a flat face is linear
// on the page, so the sign of the difference at the corners of the common part decides. Where it
// changes the faces cross, and one is cut along the line of equal depth. The comparisons make a graph,
// whose topological order is the order of painting; a ring in it is opened by cutting a piece along a
// side of its neighbour (the idea of Newell, Newell and Sancha).

module nimblecas.space_plot;

import std;
import nimblecas.core;

#pragma STDC FP_CONTRACT OFF

namespace nimblecas::space_plot {

namespace {

constexpr double kTouch = 0.05;   // pixels of depth within which faces count as touching
constexpr double kInset = 0.02;   // an overlap narrower than this on the page is none
constexpr double kSmall = 1e-3;   // square pixels, an area that nobody sees

auto depth_at(const Piece& p, double x, double y) -> double {
    return std::clamp(p.a * x + p.b * y + p.c, p.low, p.high);
}

struct Spot2 {
    double x;
    double y;
};

// A line on the page: a x + b y + c, in pixels from it, positive inside of a polygon.
struct Rim {
    double a;
    double b;
    double c;
    [[nodiscard]] auto at(double x, double y) const -> double { return a * x + b * y + c; }
};

auto rim_of(const Corner& from, const Corner& to) -> std::optional<Rim> {
    const double dx = to.x - from.x;
    const double dy = to.y - from.y;
    const double size = std::sqrt(dx * dx + dy * dy);
    if (!(size > 1e-9)) {
        return std::nullopt;
    }
    return Rim{-dy / size, dx / size, (dy * from.x - dx * from.y) / size};
}

auto rims_of(const Piece& p) -> std::vector<Rim> {
    std::vector<Rim> out;
    if (p.corners.size() < 2) {
        return out;
    }
    if (p.corners.size() == 2) {
        if (const auto rim = rim_of(p.corners[0], p.corners[1])) {
            out.push_back(*rim);
        }
        return out;
    }
    Corner before = p.corners.back();
    for (const Corner& c : p.corners) {
        if (const auto rim = rim_of(before, c)) {
            out.push_back(*rim);
        }
        before = c;
    }
    return out;
}

// What two pieces a and b are to each other.
enum class Relation : std::uint8_t { apart, first_behind, first_before, crossing };
struct Finding {
    Relation relation{Relation::apart};
    Rim cut{0.0, 0.0, 0.0};  // of equal depth, for a crossing
    double at{0.0};          // the place on a line, 0 to 1
};

// From the differences of depth, first minus second: `most` and `least` over the common part.
auto by_depth(double least, double most, double tolerance, const Piece& first, const Piece& second) -> Finding {
    const double m = most > -least ? most : least;
    if (std::abs(m) <= tolerance) {
        if (first.layer != second.layer) {  // of two that touch, the later layer is seen
            return {first.layer < second.layer ? Relation::first_behind : Relation::first_before, {}, 0.0};
        }
        if (std::abs(m) <= 1e-6) {
            return {};
        }
    }
    return {m > 0.0 ? Relation::first_before : Relation::first_behind, {}, 0.0};
}

auto faces_meet(const Piece& first, const Piece& second, bool cutting) -> Finding {
    std::vector<Spot2> common;
    for (const Corner& c : first.corners) {
        common.push_back({c.x, c.y});
    }
    for (const Rim& rim : rims_of(second)) {
        std::vector<Spot2> kept;
        Spot2 before = common.back();
        double was = rim.at(before.x, before.y) - kInset;
        for (const Spot2& s : common) {
            const double is = rim.at(s.x, s.y) - kInset;
            if ((was < 0.0) != (is < 0.0)) {
                const double t = was / (was - is);
                kept.push_back({std::lerp(before.x, s.x, t), std::lerp(before.y, s.y, t)});
            }
            if (is >= 0.0) {
                kept.push_back(s);
            }
            before = s;
            was = is;
        }
        common = std::move(kept);
        if (common.size() < 3) {
            return {};
        }
    }
    double area = 0.0;
    double least = std::numeric_limits<double>::infinity();
    double most = -least;
    Spot2 before = common.back();
    for (const Spot2& s : common) {
        area += before.x * s.y - s.x * before.y;
        const double d = depth_at(first, s.x, s.y) - depth_at(second, s.x, s.y);
        least = std::min(least, d);
        most = std::max(most, d);
        before = s;
    }
    if (std::abs(area) < 2.0 * kSmall) {
        return {};
    }
    if (cutting && least < -kTouch && most > kTouch) {
        return {Relation::crossing, {first.a - second.a, first.b - second.b, first.c - second.c}, 0.0};
    }
    return by_depth(least, most, kTouch, first, second);
}

// The part of a line that a face covers on the page, as places on the line.
auto covered(const Piece& line, const Piece& face) -> std::optional<std::pair<double, double>> {
    const Corner& p = line.corners[0];
    const Corner& q = line.corners[1];
    double from = 0.0;
    double to = 1.0;
    for (const Rim& rim : rims_of(face)) {
        const double a = rim.at(p.x, p.y) - kInset;
        const double b = rim.at(q.x, q.y) - kInset;
        if (a < 0.0 && b < 0.0) {
            return std::nullopt;
        }
        if (a < 0.0) {
            from = std::max(from, a / (a - b));
        } else if (b < 0.0) {
            to = std::min(to, a / (a - b));
        }
    }
    const double long_part = (to - from) * (std::abs(q.x - p.x) + std::abs(q.y - p.y));
    return long_part > kTouch ? std::optional{std::pair{from, to}} : std::nullopt;
}

// How far in front of a face a line or a dot counts as on it: its own place is known to about half a
// pixel across, which is more in depth on a steep face.
auto lift(const Piece& face) -> double {
    return 0.5 + std::min(3.0, 0.05 * (std::abs(face.a) + std::abs(face.b)));
}

auto line_and_face(const Piece& line, const Piece& face, bool cutting) -> Finding {
    const auto part = covered(line, face);
    if (!part) {
        return {};
    }
    const auto difference = [&](double t) {
        const Corner& p = line.corners[0];
        const Corner& q = line.corners[1];
        return std::lerp(p.q, q.q, t) - depth_at(face, std::lerp(p.x, q.x, t), std::lerp(p.y, q.y, t));
    };
    const double a = difference(part->first);
    const double b = difference(part->second);
    const double slack = lift(face);
    if (std::min(a, b) >= -slack) {
        return {Relation::first_before, {}, 0.0};
    }
    if (!cutting || std::max(a, b) <= slack) {
        return {a + b > 0.0 ? Relation::first_before : Relation::first_behind, {}, 0.0};
    }
    return {Relation::crossing, {}, std::lerp(part->first, part->second, a / (a - b))};
}

auto dot_and_face(const Piece& mark, const Piece& face) -> Finding {
    const Corner& c = mark.corners.front();
    double x = c.x;
    double y = c.y;
    // The nearest place of the face, going to each side that the centre is outside of.
    for (const Rim& rim : rims_of(face)) {
        const double d = rim.at(x, y);
        if (d < -mark.radius) {
            return {};
        }
        if (d < 0.0) {
            x -= rim.a * d;
            y -= rim.b * d;
        }
    }
    if (std::hypot(x - c.x, y - c.y) > mark.radius) {
        return {};
    }
    return {c.q - depth_at(face, x, y) >= -lift(face) ? Relation::first_before : Relation::first_behind, {}, 0.0};
}

// Lines and dots among themselves.
auto thin_pieces(const Piece& first, const Piece& second) -> Finding {
    const auto nearest = [](const Piece& line, const Corner& c) {
        const Corner& p = line.corners[0];
        const Corner& q = line.corners[1];
        const double dx = q.x - p.x;
        const double dy = q.y - p.y;
        const double t = std::clamp(((c.x - p.x) * dx + (c.y - p.y) * dy) / std::max(dx * dx + dy * dy, 1e-12), 0.0, 1.0);
        return Corner{.x = p.x + t * dx, .y = p.y + t * dy, .q = std::lerp(p.q, q.q, t), .value = 0.0, .normal = {}};
    };
    Corner a = first.corners.front();
    Corner b = second.corners.front();
    if (first.corners.size() == 2 && second.corners.size() == 2) {
        const Corner& p = first.corners[0];
        const Corner& q = first.corners[1];
        const Corner& r = second.corners[0];
        const Corner& s = second.corners[1];
        const double dx = q.x - p.x;
        const double dy = q.y - p.y;
        const double ex = s.x - r.x;
        const double ey = s.y - r.y;
        const double turn = dx * ey - dy * ex;
        if (std::abs(turn) < 1e-9) {
            return {};
        }
        const double t = ((r.x - p.x) * ey - (r.y - p.y) * ex) / turn;
        const double u = ((r.x - p.x) * dy - (r.y - p.y) * dx) / turn;
        if (!(t > 0.0 && t < 1.0 && u > 0.0 && u < 1.0)) {
            return {};
        }
        a.q = std::lerp(p.q, q.q, t);
        b.q = std::lerp(r.q, s.q, u);
        a.x = b.x;
        a.y = b.y;
    } else if (first.corners.size() == 2) {
        a = nearest(first, b);
    } else if (second.corners.size() == 2) {
        b = nearest(second, a);
    }
    if (std::hypot(a.x - b.x, a.y - b.y) > first.radius + second.radius) {
        return {};
    }
    const double d = a.q - b.q;
    if (std::abs(d) <= 0.5) {
        // A dot marks a place of its own line; else the later one is seen.
        const bool dot_first = first.corners.size() == 1 && second.corners.size() == 2;
        const bool dot_second = second.corners.size() == 1 && first.corners.size() == 2;
        if (dot_first || dot_second) {
            return {dot_first ? Relation::first_before : Relation::first_behind, {}, 0.0};
        }
        return {first.order < second.order ? Relation::first_behind : Relation::first_before, {}, 0.0};
    }
    return {d > 0.0 ? Relation::first_before : Relation::first_behind, {}, 0.0};
}

auto swapped(Finding f) -> Finding {
    if (f.relation == Relation::first_behind || f.relation == Relation::first_before) {
        f.relation = f.relation == Relation::first_behind ? Relation::first_before : Relation::first_behind;
    }
    return f;
}

auto compare(const Piece& first, const Piece& second, bool cutting) -> Finding {
    const bool face = first.corners.size() > 2;
    const bool other = second.corners.size() > 2;
    if (face && other) {
        return faces_meet(first, second, cutting);
    }
    if (!face && !other) {
        return thin_pieces(first, second);
    }
    if (face) {
        return swapped(compare(second, first, cutting));
    }
    return first.corners.size() == 2 ? line_and_face(first, second, cutting) : dot_and_face(first, second);
}

struct Bounds {
    double left;
    double top;
    double right;
    double bottom;
};

auto bounds_of(const Piece& p) -> Bounds {
    Bounds out{1e300, 1e300, -1e300, -1e300};
    for (const Corner& c : p.corners) {
        out = {std::min(out.left, c.x - p.radius), std::min(out.top, c.y - p.radius),
               std::max(out.right, c.x + p.radius), std::max(out.bottom, c.y + p.radius)};
    }
    return out;
}

// A line cut at a place.
auto split_line(const Piece& line, double t) -> std::array<Piece, 2> {
    const Corner& p = line.corners[0];
    const Corner& q = line.corners[1];
    Corner middle = p;
    middle.x = std::lerp(p.x, q.x, t);
    middle.y = std::lerp(p.y, q.y, t);
    middle.q = std::lerp(p.q, q.q, t);
    middle.value = std::lerp(p.value, q.value, t);
    Piece before = line;
    before.corners = {p, middle};
    Piece after = line;
    after.corners = {middle, q};
    finish(before);
    finish(after);
    return {std::move(before), std::move(after)};
}

auto visible_size(const Piece& p) -> double {
    if (p.corners.size() == 2) {
        return std::hypot(p.corners[0].x - p.corners[1].x, p.corners[0].y - p.corners[1].y) * 0.1;
    }
    return page_area(p);
}

class Arranger {
public:
    Arranger(std::vector<Piece> pieces, double width, double height) : width_(width), height_(height) {
        const double side = std::clamp(std::sqrt(static_cast<double>(pieces.size())), 4.0, 96.0);
        columns_ = static_cast<std::size_t>(side);
        cells_.resize(columns_ * columns_);
        pieces_.reserve(pieces.size() * 2);
        for (Piece& p : pieces) {
            add(std::move(p));
        }
        limit_ = 4 * pieces_.size() + 20'000;
    }

    auto run() -> Result<std::vector<Piece>> {
        // Pieces made by a cut are put at the end of the list and so are compared like the others.
        for (std::size_t i = 0; i < pieces_.size(); ++i) {
            if (alive_[i]) {
                meet_others(i);
            }
            if (pieces_.size() > limit_) {
                return make_error<std::vector<Piece>>(MathError::not_implemented);
            }
        }
        for (const auto& [far, near] : links_) {
            if (alive_[far] && alive_[near]) {
                link(far, near);
            }
        }
        links_.clear();
        return painted();
    }

private:
    double width_;
    double height_;
    std::size_t columns_{0};
    std::size_t limit_{0};
    std::vector<Piece> pieces_;
    std::vector<bool> alive_;
    std::vector<std::vector<std::size_t>> cells_;  // the pieces already compared with one another
    std::vector<std::pair<std::size_t, std::size_t>> links_;
    std::vector<std::vector<std::size_t>> behind_;  // what must be painted before a piece
    std::vector<std::vector<std::size_t>> before_;  // and after it
    std::vector<std::size_t> waiting_;              // how many of behind_ are not painted yet
    std::vector<std::size_t> stamp_;

    // The nearer goes later; equal ones in the order they were made. Rounded, so that a last bit does
    // not decide.
    using Key = std::pair<std::int64_t, std::size_t>;
    std::set<Key> ready_;

    auto add(Piece p) -> std::size_t {
        const std::size_t n = pieces_.size();
        p.order = n;
        pieces_.push_back(std::move(p));
        alive_.push_back(true);
        behind_.emplace_back();
        before_.emplace_back();
        waiting_.push_back(0);
        stamp_.push_back(n);
        return n;
    }

    template <class Visit>
    auto visit_cells(const Piece& p, Visit visit) -> void {
        const Bounds b = bounds_of(p);
        const auto cell = [this](double v, double extent) {
            const auto n = static_cast<double>(columns_);
            return static_cast<std::size_t>(std::clamp(std::floor(v / extent * n), 0.0, n - 1.0));
        };
        const std::size_t right = cell(b.right, width_);
        const std::size_t bottom = cell(b.bottom, height_);
        for (std::size_t row = cell(b.top, height_); row <= bottom; ++row) {
            for (std::size_t column = cell(b.left, width_); column <= right; ++column) {
                const std::size_t index = row * columns_ + column;
                if (!visit(cells_[index])) {
                    return;
                }
            }
        }
    }

    auto meet_others(std::size_t i) -> void {
        const Bounds mine = bounds_of(pieces_[i]);
        visit_cells(pieces_[i], [&](const std::vector<std::size_t>& cell) {
            for (const std::size_t j : cell) {
                if (!alive_[j] || stamp_[j] == i) {
                    continue;
                }
                stamp_[j] = i;
                const Bounds other = bounds_of(pieces_[j]);
                if (other.left > mine.right || other.right < mine.left || other.top > mine.bottom ||
                    other.bottom < mine.top) {
                    continue;
                }
                meet(i, j);
                if (!alive_[i]) {
                    return false;
                }
            }
            return true;
        });
        if (alive_[i]) {
            visit_cells(pieces_[i], [i](std::vector<std::size_t>& cell) {
                cell.push_back(i);
                return true;
            });
        }
    }

    // Compares a piece with one that came before; a crossing cuts the smaller of them.
    auto meet(std::size_t i, std::size_t j) -> void {
        Finding found = compare(pieces_[i], pieces_[j], true);
        if (found.relation == Relation::crossing) {
            if (cut_apart(i, j, found)) {
                return;
            }
            found = compare(pieces_[i], pieces_[j], false);
        }
        if (found.relation == Relation::first_behind) {
            links_.emplace_back(i, j);
        } else if (found.relation == Relation::first_before) {
            links_.emplace_back(j, i);
        }
    }

    auto cut_apart(std::size_t i, std::size_t j, const Finding& found) -> bool {
        const bool line_i = pieces_[i].corners.size() == 2;
        const bool line_j = pieces_[j].corners.size() == 2;
        const std::size_t victim = line_i   ? i
                                   : line_j ? j
                                   : page_area(pieces_[i]) <= page_area(pieces_[j]) ? i
                                                                                    : j;
        const std::size_t spare = victim == i ? j : i;
        for (const std::size_t one : {victim, spare}) {
            const bool line = pieces_[one].corners.size() == 2;
            if (line != (line_i || line_j)) {
                continue;
            }
            std::array<Piece, 2> parts = line ? split_line(pieces_[one], found.at)
                                              : split(pieces_[one], found.cut.a, found.cut.b, found.cut.c);
            if (std::ranges::all_of(parts, [](const Piece& p) { return visible_size(p) > kSmall; })) {
                alive_[one] = false;
                for (Piece& p : parts) {
                    add(std::move(p));
                }
                return true;
            }
        }
        return false;
    }

    auto link(std::size_t far, std::size_t near) -> void {
        behind_[near].push_back(far);
        before_[far].push_back(near);
        ++waiting_[near];
    }

    [[nodiscard]] auto key_of(std::size_t i) const -> Key {
        const Piece& p = pieces_[i];
        return {static_cast<std::int64_t>(std::floor((0.5 * p.low + 0.5 * p.high) * 100.0 + 0.50003)), i};
    }

    auto release(std::size_t i) -> void {
        for (const std::size_t next : before_[i]) {
            if (alive_[next] && --waiting_[next] == 0) {
                ready_.insert(key_of(next));
            }
        }
    }

    auto painted() -> Result<std::vector<Piece>> {
        std::vector<Piece> out;
        std::vector<bool> done(pieces_.size(), false);
        std::set<Key> left;
        for (std::size_t i = 0; i < pieces_.size(); ++i) {
            if (alive_[i]) {
                left.insert(key_of(i));
                if (waiting_[i] == 0) {
                    ready_.insert(key_of(i));
                }
            }
        }
        while (!left.empty()) {
            if (ready_.empty()) {
                const auto made = open_ring(left.begin()->second, done);
                if (!made) {  // a ring that no cut opens: the farthest of it goes first
                    const std::size_t i = left.begin()->second;
                    waiting_[i] = 0;
                    ready_.insert(key_of(i));
                    continue;
                }
                left.erase(key_of(made->first));
                done.resize(pieces_.size(), false);
                for (std::size_t i = made->second; i < pieces_.size(); ++i) {
                    left.insert(key_of(i));
                    if (waiting_[i] == 0) {
                        ready_.insert(key_of(i));
                    }
                }
                if (pieces_.size() > limit_) {
                    return make_error<std::vector<Piece>>(MathError::not_implemented);
                }
                continue;
            }
            const Key first = *ready_.begin();
            ready_.erase(ready_.begin());
            const std::size_t i = first.second;
            if (done[i]) {
                continue;
            }
            done[i] = true;
            left.erase(first);
            out.push_back(pieces_[i]);
            release(i);
        }
        return out;
    }

    // Cuts one piece of a ring of pieces that wait for each other. The piece, and the first of the new
    // ones.
    auto open_ring(std::size_t start, const std::vector<bool>& done)
        -> std::optional<std::pair<std::size_t, std::size_t>> {
        std::vector<std::size_t> way;
        std::unordered_map<std::size_t, std::size_t> place;
        std::size_t at = start;
        while (!place.contains(at)) {
            place.emplace(at, way.size());
            way.push_back(at);
            const auto next = std::ranges::find_if(behind_[at], [&](std::size_t p) { return alive_[p] && !done[p]; });
            if (next == behind_[at].end()) {
                return std::nullopt;
            }
            at = *next;
        }
        way.erase(way.begin(), std::next(way.begin(), static_cast<std::ptrdiff_t>(place.at(at))));
        std::size_t before = way.back();
        for (const std::size_t one : way) {
            for (const auto& [piece, neighbour] : {std::pair{one, before}, std::pair{before, one}}) {
                if (auto parts = separated(pieces_[piece], pieces_[neighbour])) {
                    return std::pair{piece, replace(piece, std::move(*parts), done)};
                }
            }
            before = one;
        }
        return std::nullopt;
    }

    // The parts of a piece beside and on its neighbour, along the first side that parts it.
    static auto separated(const Piece& piece, const Piece& neighbour) -> std::optional<std::array<Piece, 2>> {
        const auto good = [](const std::array<Piece, 2>& parts) {
            return std::ranges::all_of(parts, [](const Piece& p) { return visible_size(p) > 0.02; });
        };
        if (piece.corners.size() == 2 && neighbour.corners.size() > 2) {
            if (const auto part = covered(piece, neighbour)) {
                for (const double t : {part->first, part->second}) {
                    if (t > 0.0 && t < 1.0) {
                        if (auto parts = split_line(piece, t); good(parts)) {
                            return parts;
                        }
                    }
                }
            }
        } else if (piece.corners.size() > 2) {
            for (const Rim& rim : rims_of(neighbour)) {
                if (auto parts = split(piece, rim.a, rim.b, rim.c); good(parts)) {
                    return parts;
                }
            }
        }
        return std::nullopt;
    }

    auto replace(std::size_t piece, std::array<Piece, 2> parts, const std::vector<bool>& done) -> std::size_t {
        alive_[piece] = false;
        const std::size_t first = pieces_.size();
        std::vector<std::size_t> neighbours = behind_[piece];
        neighbours.insert(neighbours.end(), before_[piece].begin(), before_[piece].end());
        for (Piece& p : parts) {
            const std::size_t made = add(std::move(p));
            for (const std::size_t other : neighbours) {
                if (!alive_[other] || done[other]) {
                    continue;
                }
                const Finding found = compare(pieces_[made], pieces_[other], false);
                if (found.relation == Relation::first_behind) {
                    link(made, other);
                } else if (found.relation == Relation::first_before) {
                    link(other, made);
                }
            }
        }
        release(piece);
        return first;
    }
};

}  // namespace

auto page_area(const Piece& p) -> double {
    double twice = 0.0;
    if (p.corners.size() > 2) {
        const Corner& o = p.corners.front();
        Corner before = p.corners.back();
        for (const Corner& c : p.corners) {
            twice += (before.x - o.x) * (c.y - o.y) - (c.x - o.x) * (before.y - o.y);
            before = c;
        }
    }
    return 0.5 * twice;
}

auto finish(Piece& p) -> void {
    p.low = std::ranges::min(p.corners, {}, &Corner::q).q;
    p.high = std::ranges::max(p.corners, {}, &Corner::q).q;
    if (p.corners.size() < 3) {
        return;
    }
    if (page_area(p) < 0.0) {
        // Turned round, the side after a corner is the one that was before it.
        std::ranges::reverse(p.corners);
        const bool first = p.corners.front().side;
        for (std::size_t i = 0; i + 1 < p.corners.size(); ++i) {
            p.corners[i].side = p.corners.at(i + 1).side;
        }
        p.corners.back().side = first;
    }
    // Newell's normal of the polygon (x, y, q).
    const Corner& o = p.corners.front();
    Vec3 n;
    Corner before = p.corners.back();
    for (const Corner& c : p.corners) {
        n = n + cross({before.x - o.x, before.y - o.y, before.q - o.q}, {c.x - o.x, c.y - o.y, c.q - o.q});
        before = c;
    }
    if (!(std::abs(n.z) > 1e-12)) {
        p.a = p.b = 0.0;
        p.c = 0.5 * p.low + 0.5 * p.high;
        return;
    }
    p.a = -n.x / n.z;
    p.b = -n.y / n.z;
    double x = 0.0;
    double y = 0.0;
    double q = 0.0;
    const double part = 1.0 / static_cast<double>(p.corners.size());
    for (const Corner& c : p.corners) {
        x += c.x * part;
        y += c.y * part;
        q += c.q * part;
    }
    p.c = q - p.a * x - p.b * y;
}

auto split(const Piece& piece, double a, double b, double c) -> std::array<Piece, 2> {
    std::array<Piece, 2> out{piece, piece};
    for (Piece& p : out) {
        p.corners.clear();
    }
    const auto depth = [&](const Corner& k) { return a * k.x + b * k.y + c; };
    for (const double sign : {-1.0, 1.0}) {
        Piece& part = sign < 0.0 ? out[0] : out[1];
        const std::size_t n = piece.corners.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Corner& here = piece.corners[i];
            const Corner& next = piece.corners.at((i + 1) % n);
            const double g = sign * depth(here);
            const double h = sign * depth(next);
            if (g >= 0.0) {
                part.corners.push_back(here);
                if (g == 0.0 && h < 0.0) {
                    part.corners.back().side = false;
                }
            }
            if ((g > 0.0 && h < 0.0) || (g < 0.0 && h > 0.0)) {
                const double t = g / (g - h);
                const auto between = [t](double u, double v) { return std::lerp(u, v, t); };
                part.corners.push_back({.x = between(here.x, next.x),
                                        .y = between(here.y, next.y),
                                        .q = between(here.q, next.q),
                                        .value = between(here.value, next.value),
                                        .normal = {between(here.normal.x, next.normal.x),
                                                   between(here.normal.y, next.normal.y),
                                                   between(here.normal.z, next.normal.z)},
                                        .side = h > 0.0 && here.side});
            }
        }
    }
    for (Piece& p : out) {
        if (p.corners.size() < 3) {
            p.corners.assign(1, piece.corners.front());  // nothing on this side: a piece without an area
        }
        p.a = piece.a;
        p.b = piece.b;
        p.c = piece.c;
        p.low = std::ranges::min(p.corners, {}, &Corner::q).q;
        p.high = std::ranges::max(p.corners, {}, &Corner::q).q;
    }
    return out;
}

auto arrange(std::vector<Piece> pieces, double width, double height) -> Result<std::vector<Piece>> {
    return Arranger(std::move(pieces), width, height).run();
}

}  // namespace nimblecas::space_plot
