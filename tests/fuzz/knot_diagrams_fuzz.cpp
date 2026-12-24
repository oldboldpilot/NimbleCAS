// Fuzz tests for nimblecas.knot_diagrams (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A drawing is read back as a planar diagram code, and that is the link that was drawn: the same writhe, components, Jones polynomial and
// signature. A mirror image, a crossing that is not there or a wrong upper line would change them.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.knots;
import nimblecas.knot_diagrams;
import nimblecas.scene_fuzz;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::knot_diagrams;
using graphics::Point;
using topology::Link;

namespace {

// Reads a drawing as a person does: the lines are followed, and where one is broken it passes below. The result is a planar diagram code.
auto read_back(const LinkDrawing& drawing) -> std::expected<std::vector<topology::PdCrossing>, std::string> {
    struct Meeting {
        std::size_t line;
        double place;     // along it
        std::size_t other;
        double other_place;
        Point at;
        Point way;        // of the first line
        Point other_way;
    };
    const auto cross = [](Point a, Point b) { return a.x * b.y - a.y * b.x; };
    const auto minus = [](Point a, Point b) { return Point{a.x - b.x, a.y - b.y}; };
    std::vector<Meeting> meetings;
    const auto& lines = drawing.components;
    for (std::size_t l = 0; l < lines.size(); ++l) {
        for (std::size_t m = l; m < lines.size(); ++m) {
            for (std::size_t i = 0; i < lines[l].size(); ++i) {
                for (std::size_t j = l == m ? i + 2 : 0; j < lines[m].size(); ++j) {
                    if (l == m && i == 0 && j + 1 == lines[m].size()) {
                        continue;  // neighbours
                    }
                    const Point a = lines[l][i];
                    const Point u = minus(lines[l][(i + 1) % lines[l].size()], a);
                    const Point c = lines[m][j];
                    const Point v = minus(lines[m][(j + 1) % lines[m].size()], c);
                    const double d = cross(u, v);
                    const double s = cross(minus(c, a), v) / d;
                    const double t = cross(minus(c, a), u) / d;
                    if (s >= 0.0 && s < 1.0 && t >= 0.0 && t < 1.0) {
                        meetings.push_back({l, static_cast<double>(i) + s, m, static_cast<double>(j) + t, {a.x + s * u.x, a.y + s * u.y}, u, v});
                    }
                }
            }
        }
    }
    if (meetings.size() != drawing.crossings.size()) {
        return std::unexpected(std::format("{} crossings drawn, not {}", meetings.size(), drawing.crossings.size()));
    }
    // The edges are numbered along the lines, from one crossing to the next.
    std::map<std::pair<std::size_t, double>, std::size_t> after;  // (line, place) -> the number of the edge that begins there
    for (const Meeting& m : meetings) {
        after.emplace(std::pair{m.line, m.place}, 0);
        after.emplace(std::pair{m.other, m.other_place}, 0);
    }
    std::size_t number = 0;
    for (auto& [key, edge] : after) {
        edge = ++number;
    }
    const auto before = [&](std::size_t line, double place) {
        auto it = after.find({line, place});
        if (it != after.begin() && std::prev(it)->first.first == line) {
            return std::prev(it)->second;
        }
        return std::prev(after.upper_bound({line, std::numeric_limits<double>::infinity()}))->second;
    };
    std::vector<topology::PdCrossing> code;
    for (const Meeting& m : meetings) {
        // An arc that goes on through this place is the upper one: only a lower one has no point here.
        const auto goes_through = [&](std::size_t line, Point way) {
            const double size = std::hypot(way.x, way.y);
            return std::ranges::any_of(drawing.arcs, [&](const auto& arc) {
                for (std::size_t i = 0; arc.first == line && i + 1 < arc.second.size(); ++i) {
                    const Point a = arc.second[i];
                    const Point u = minus(arc.second.at(i + 1), a);
                    const double part = std::hypot(u.x, u.y);
                    const Point w = minus(m.at, a);
                    const double along = part > 0.0 ? (w.x * u.x + w.y * u.y) / part : -1.0;
                    const bool same_way = part > 0.0 && std::abs(cross(u, way)) < 0.02 * part * size;
                    if (same_way && along >= -1e-6 && along <= part + 1e-6 && std::abs(cross(w, u)) < 1e-6 * part) {
                        return true;
                    }
                }
                return false;
            });
        };
        const bool first_above = goes_through(m.line, m.way);
        if (first_above == goes_through(m.other, m.other_way)) {
            return std::unexpected("a crossing without an upper and a lower line");
        }
        const auto low = first_above ? std::pair{m.other, m.other_place} : std::pair{m.line, m.place};
        const auto high = first_above ? std::pair{m.line, m.place} : std::pair{m.other, m.other_place};
        const Point low_way = first_above ? m.other_way : m.way;
        const Point high_way = first_above ? m.way : m.other_way;
        // On the page y points down. Counterclockwise from the incoming lower end comes what lies to the right of the lower way.
        const bool from_right = cross(low_way, high_way) < 0.0;
        const std::size_t in = before(high.first, high.second);
        const std::size_t out = after.at(high);
        code.push_back({before(low.first, low.second), from_right ? in : out, after.at(low), from_right ? out : in});
    }
    return code;
}

// A closed braid, so any link; with curls, parts that lie apart and loops without crossings.
auto any_link(fuzz::Source& s, std::size_t most) -> Result<Link> {
    const std::size_t strands = 1 + s.below(5);
    std::vector<int> word(strands > 1 ? s.below(most + 1) : 0);
    std::ranges::generate(word, [&] {
        const int g = 1 + static_cast<int>(s.below(strands - 1));
        return s.chance(0.5) ? g : -g;
    });
    return Link::from_braid(word, strands);
}

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    return any_link(s, s.chance(0.05) ? 24 : 10)
        .and_then([](const Link& link) { return place_link(link).transform([&](const LinkDrawing& d) { return std::pair{link, d}; }); })
        .transform([](const auto& both) -> fuzz::Verdict {
            const auto& [link, drawing] = both;
            const auto code = read_back(drawing);
            if (!code) {
                return code.error();
            }
            const auto again = Link::from_pd(*code, link.free_loops());
            if (!again) {
                return "the drawing is no diagram";
            }
            if (again->crossings() != link.crossings() || again->components() != link.components() || again->writhe() != link.writhe()) {
                return std::format("writhe {}, not {}; components {}, not {}", again->writhe(), link.writhe(), again->components(), link.components());
            }
            const bool same = link.components() == 0 || link.crossings() > 14 || (topology::jones_polynomial(*again) == topology::jones_polynomial(link) && topology::signature(*again) == topology::signature(link));
            return same ? fuzz::pass() : fuzz::Verdict{"another link"};
        })
        .value_or("refused");
}

// The lines keep a distance where they do not cross, and everything is on the page.
auto has_room(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    return any_link(s, 10)
        .and_then(place_link)
        .transform([](const LinkDrawing& d) -> fuzz::Verdict {
            for (const auto& line : d.components) {
                for (const Point& p : line) {
                    if (!(p.x >= 0.0 && p.x <= d.width && p.y >= 0.0 && p.y <= d.height)) {
                        return "a point off the page";
                    }
                }
            }
            for (std::size_t i = 0; i < d.crossings.size(); ++i) {
                for (std::size_t j = i + 1; j < d.crossings.size(); ++j) {
                    if (std::hypot(d.crossings[i].x - d.crossings[j].x, d.crossings[i].y - d.crossings[j].y) < 18.0) {
                        return "two crossings on each other";
                    }
                }
            }
            return fuzz::pass();
        })
        .value_or("refused");
}

auto draws(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto link = any_link(s, 12);
    LinkOptions options;
    options.title = scene_fuzz::any_words(s);
    options.dark = s.chance(0.5);
    options.arrows = s.chance(0.7);
    options.crossings = s.chance(0.5);
    return scene_fuzz::sound_scene(link.and_then([&](const Link& l) { return knot_diagram(l, options); }));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.knot_diagrams", 100)
        .law("place_link", reads_back, seeds)
        .law("place_link_has_room", has_room, seeds)
        .law("knot_diagram", draws, seeds)
        .run();
}
