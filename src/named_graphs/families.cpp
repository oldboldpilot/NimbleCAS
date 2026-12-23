// NimbleCAS families of graphs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.named_graphs;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.table_field;

namespace nimblecas::named_graphs {
namespace {

using Pair = std::pair<Vertex, Vertex>;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> {
    return condition ? Result<void>{} : std::unexpected(error);
}
auto small_enough(bool condition) -> Result<void> { return require(condition, MathError::not_implemented); }

constexpr std::size_t kMost = Graph::kMaxVertices;

// The product and the sum, or 2^30 if they are larger.
constexpr std::size_t kHuge = std::size_t{1} << 30;
auto times(std::size_t a, std::size_t b) -> std::size_t { return a != 0 && b > kHuge / a ? kHuge : a * b; }
auto plus(std::size_t a, std::size_t b) -> std::size_t { return std::min(std::min(a, kHuge) + std::min(b, kHuge), kHuge); }
auto power(std::size_t base, std::size_t k) -> std::size_t {
    std::size_t out = 1;
    for (std::size_t i = 0; i < k && out < kHuge && base > 1; ++i) {
        out = times(out, base);
    }
    return base == 0 && k > 0 ? 0 : out;
}
auto sum_of(std::span<const std::size_t> all) -> std::size_t { return std::ranges::fold_left(all, std::size_t{0}, plus); }

// Collects the pairs of a simple graph: loops and repetitions do not count.
class Pairs {
public:
    auto add(Vertex u, Vertex v) -> void {
        if (u != v) {
            all_.push_back({std::min(u, v), std::max(u, v)});
        }
    }
    [[nodiscard]] auto graph(std::size_t n) -> Result<Graph> {
        std::ranges::sort(all_);
        const auto rest = std::ranges::unique(all_);
        all_.erase(rest.begin(), rest.end());
        return small_enough(n <= kMost && all_.size() <= Graph::kMaxEdges).and_then([&] {
            std::vector<Edge> edges;
            for (const auto& [u, v] : all_) {
                edges.push_back({u, v});
            }
            return Graph::make(n, std::move(edges));
        });
    }

private:
    std::vector<Pair> all_;
};

// n vertices, and the pairs that `fill` adds, about `edges` of them.
template <class F>
auto build(std::size_t n, std::size_t edges, F fill) -> Result<Graph> {
    return small_enough(n <= kMost && edges <= 4 * Graph::kMaxEdges).and_then([&] {
        Pairs pairs;
        fill(pairs);
        return pairs.graph(n);
    });
}

auto add_ring(Pairs& p, std::size_t first, std::size_t n) -> void {
    for (std::size_t i = 0; i < n; ++i) {
        p.add(first + i, first + (i + 1) % n);
    }
}
auto add_path(Pairs& p, std::size_t from, std::size_t first, std::size_t n) -> void {
    for (std::size_t i = 0; i < n; ++i) {
        p.add(i == 0 ? from : first + i - 1, first + i);
    }
}
auto add_clique(Pairs& p, std::size_t first, std::size_t n) -> void {
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            p.add(first + i, first + j);
        }
    }
}
auto pairs_among(std::size_t n) -> std::size_t { return n == 0 ? 0 : times(n, n - 1) / 2; }

// The numbers below 2^n with k bits, ascending; at most 4096.
auto subsets(std::size_t n, std::size_t k) -> Result<std::vector<std::uint64_t>> {
    std::vector<std::uint64_t> sets;
    if (n > 62) {
        return std::unexpected(MathError::not_implemented);
    }
    for (std::uint64_t s = (std::uint64_t{1} << k) - 1; s < std::uint64_t{1} << n;) {
        sets.push_back(s);
        if (sets.size() > 4096) {
            return std::unexpected(MathError::not_implemented);
        }
        const std::uint64_t low = s & (0 - s);  // Gosper
        const std::uint64_t ripple = s + low;
        s = ripple | (((s ^ ripple) >> 2U) / low);
    }
    return sets;
}

}  // namespace

auto empty_graph(std::size_t n) -> Result<Graph> {
    return small_enough(n <= kMost).and_then([&] { return Graph::make(n, {}); });
}
auto star_graph(std::size_t leaves) -> Result<Graph> {
    return build(plus(leaves, 1), leaves, [&](Pairs& p) {
        for (std::size_t i = 1; i <= leaves; ++i) {
            p.add(0, i);
        }
    });
}
auto wheel_graph(std::size_t rim) -> Result<Graph> {
    return require(rim >= 3).and_then([&] {
        return build(plus(rim, 1), times(rim, 2), [&](Pairs& p) {
            add_ring(p, 0, rim);
            for (std::size_t i = 0; i < rim; ++i) {
                p.add(i, rim);
            }
        });
    });
}
auto fan_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 1).and_then([&] {
        return build(plus(n, 1), times(n, 2), [&](Pairs& p) {
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n);
                p.add(i, std::min(i + 1, n - 1));
            }
        });
    });
}
auto gear_graph(std::size_t rim) -> Result<Graph> {
    return require(rim >= 3).and_then([&] {
        const std::size_t n = times(rim, 2);
        return build(plus(n, 1), times(rim, 3), [&](Pairs& p) {
            add_ring(p, 0, n);
            for (std::size_t i = 0; i < n; i += 2) {
                p.add(i, n);
            }
        });
    });
}
auto helm_graph(std::size_t rim) -> Result<Graph> {
    return require(rim >= 3).and_then([&] {
        const std::size_t hub = times(rim, 2);
        return build(plus(hub, 1), times(rim, 3), [&](Pairs& p) {
            add_ring(p, 0, rim);
            for (std::size_t i = 0; i < rim; ++i) {
                p.add(i, rim + i);
                p.add(i, hub);
            }
        });
    });
}
auto sunlet_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 3).and_then([&] {
        return build(times(n, 2), times(n, 2), [&](Pairs& p) {
            add_ring(p, 0, n);
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n + i);
            }
        });
    });
}
auto sun_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 3).and_then([&] {
        return build(times(n, 2), plus(pairs_among(n), times(n, 2)), [&](Pairs& p) {
            add_clique(p, 0, n);
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n + i);
                p.add((i + 1) % n, n + i);
            }
        });
    });
}

auto complete_multipartite_graph(std::span<const std::size_t> parts) -> Result<Graph> {
    const std::size_t n = sum_of(parts);
    const std::size_t inside = std::ranges::fold_left(parts, std::size_t{0}, [](std::size_t s, std::size_t k) { return plus(s, pairs_among(k)); });
    const std::size_t all = pairs_among(n);
    return build(n, n > kMost ? kHuge : all - std::min(all, inside), [&](Pairs& p) {
        std::size_t first = 0;
        for (const std::size_t size : parts) {
            for (std::size_t u = 0; u < first; ++u) {
                for (std::size_t i = 0; i < size; ++i) {
                    p.add(u, first + i);
                }
            }
            first += size;
        }
    });
}
auto complete_bipartite_graph(std::size_t a, std::size_t b) -> Result<Graph> {
    const std::vector<std::size_t> parts{a, b};
    return complete_multipartite_graph(parts);
}
auto cocktail_party_graph(std::size_t pairs) -> Result<Graph> {
    return small_enough(pairs <= kMost).and_then([&] { return complete_multipartite_graph(std::vector<std::size_t>(pairs, 2)); });
}
auto crown_graph(std::size_t n) -> Result<Graph> {
    return build(times(n, 2), times(n, n), [&](Pairs& p) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (i != j) {
                    p.add(i, n + j);
                }
            }
        }
    });
}
auto windmill_graph(std::size_t k, std::size_t n) -> Result<Graph> {
    return require(k >= 2).and_then([&] {
        return build(plus(times(k - 1, n), 1), times(pairs_among(k), n), [&](Pairs& p) {
            for (std::size_t copy = 0; copy < n; ++copy) {
                const std::size_t first = 1 + copy * (k - 1);
                add_clique(p, first, k - 1);
                for (std::size_t i = 0; i + 1 < k; ++i) {
                    p.add(0, first + i);
                }
            }
        });
    });
}
auto book_graph(std::size_t pages) -> Result<Graph> {
    return build(plus(times(pages, 2), 2), plus(times(pages, 3), 1), [&](Pairs& p) {
        p.add(0, 1);
        for (std::size_t i = 1; i <= pages; ++i) {
            p.add(0, 2 * i);
            p.add(2 * i, 2 * i + 1);
            p.add(2 * i + 1, 1);
        }
    });
}
auto lollipop_graph(std::size_t m, std::size_t n) -> Result<Graph> {
    return require(m >= 1).and_then([&] {
        return build(plus(m, n), plus(pairs_among(m), n), [&](Pairs& p) {
            add_clique(p, 0, m);
            add_path(p, m - 1, m, n);
        });
    });
}
auto tadpole_graph(std::size_t m, std::size_t n) -> Result<Graph> {
    return require(m >= 3).and_then([&] {
        return build(plus(m, n), plus(m, n), [&](Pairs& p) {
            add_ring(p, 0, m);
            add_path(p, m - 1, m, n);
        });
    });
}
auto barbell_graph(std::size_t m, std::size_t n) -> Result<Graph> {
    return require(m >= 1).and_then([&] {
        return build(plus(times(m, 2), n), plus(times(pairs_among(m), 2), plus(n, 1)), [&](Pairs& p) {
            add_clique(p, 0, m);
            add_path(p, m - 1, m, n + 1);
            add_clique(p, m + n, m);
        });
    });
}

auto complete_tree(std::size_t arity, std::size_t height) -> Result<Graph> {
    std::size_t n = 1;
    std::size_t level = 1;
    for (std::size_t h = 0; h < height && arity > 0 && n <= kMost; ++h) {
        level = times(level, arity);
        n = plus(n, level);
    }
    return build(n, n, [&](Pairs& p) {
        for (std::size_t v = 1; v < n; ++v) {
            p.add((v - 1) / arity, v);
        }
    });
}
auto binomial_tree(std::size_t k) -> Result<Graph> {
    const std::size_t n = power(2, k);
    return build(n, n, [&](Pairs& p) {
        for (std::size_t v = 1; v < n; ++v) {
            p.add(v & (v - 1), v);
        }
    });
}
auto spider_graph(std::span<const std::size_t> legs) -> Result<Graph> {
    const std::size_t n = plus(sum_of(legs), 1);
    return build(n, n, [&](Pairs& p) {
        std::size_t first = 1;
        for (const std::size_t leg : legs) {
            add_path(p, 0, first, leg);
            first += leg;
        }
    });
}
auto caterpillar_graph(std::span<const std::size_t> leaves) -> Result<Graph> {
    const std::size_t n = plus(sum_of(leaves), leaves.size());
    return build(n, n, [&](Pairs& p) {
        std::size_t next = leaves.size();
        for (std::size_t i = 0; i < leaves.size(); ++i) {
            p.add(i, std::min(i + 1, leaves.size() - 1));
            for (std::size_t k = 0; k < leaves[i]; ++k) {
                p.add(i, next++);
            }
        }
    });
}

auto ladder_graph(std::size_t n) -> Result<Graph> {
    return build(times(n, 2), times(n, 3), [&](Pairs& p) {
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t j = std::min(i + 1, n - 1);
            p.add(i, n + i);
            p.add(i, j);
            p.add(n + i, n + j);
        }
    });
}
auto prism_graph(std::size_t n) -> Result<Graph> { return generalized_petersen_graph(n, 1); }
auto moebius_ladder_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 2).and_then([&] {
        return build(times(n, 2), times(n, 3), [&](Pairs& p) {
            add_ring(p, 0, 2 * n);
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n + i);
            }
        });
    });
}
auto antiprism_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 3).and_then([&] {
        return build(times(n, 2), times(n, 4), [&](Pairs& p) {
            add_ring(p, 0, n);
            add_ring(p, n, n);
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n + i);
                p.add(i, n + (i + 1) % n);
            }
        });
    });
}
auto generalized_petersen_graph(std::size_t n, std::size_t k) -> Result<Graph> {
    return require(n >= 3 && k > 0 && k < n).and_then([&] {
        return build(times(n, 2), times(n, 3), [&](Pairs& p) {
            add_ring(p, 0, n);
            for (std::size_t i = 0; i < n; ++i) {
                p.add(i, n + i);
                p.add(n + i, n + (i + k) % n);
            }
        });
    });
}
auto harary_graph(std::size_t k, std::size_t n) -> Result<Graph> {
    return require(k >= 2 && k < n).and_then([&] {
        return build(n, times(n, k), [&](Pairs& p) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t d = 1; d <= k / 2; ++d) {
                    p.add(i, (i + d) % n);
                }
            }
            if (k % 2 == 1) {
                // The diameters, or for odd n almost: one vertex is in two of them.
                for (std::size_t i = 0; i < (n + 1) / 2; ++i) {
                    p.add(i, (i + n / 2) % n);
                }
            }
        });
    });
}
auto andrasfai_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 1).and_then([&] {
        const std::size_t size = times(n, 3) - 1;
        return build(size, times(size, n), [&](Pairs& p) {
            for (std::size_t i = 0; i < size; ++i) {
                for (std::size_t d = 1; d < size; d += 3) {
                    p.add(i, (i + d) % size);
                }
            }
        });
    });
}
auto lcf_graph(std::size_t n, std::span<const std::int64_t> shifts) -> Result<Graph> {
    const auto size = static_cast<std::int64_t>(std::min(n, kHuge));
    const auto onward = [size](std::int64_t s) { return static_cast<std::size_t>((s % size + size) % size); };
    return require(n >= 3 && !shifts.empty())
        .and_then([&] { return require(std::ranges::all_of(shifts, [&](std::int64_t s) { return onward(s) > 1 && onward(s) + 1 < n; })); })
        .and_then([&] {
            return build(n, times(n, 2), [&](Pairs& p) {
                add_ring(p, 0, n);
                for (std::size_t i = 0; i < n; ++i) {
                    const std::size_t k = i % shifts.size();
                    p.add(i, (i + onward(shifts[k])) % n);
                }
            });
        });
}
auto lattice_graph(std::span<const std::size_t> sides, bool periodic) -> Result<Graph> {
    // One empty side empties the box whatever the others are.
    const std::size_t n = std::ranges::contains(sides, std::size_t{0}) ? 0 : std::ranges::fold_left(sides, std::size_t{1}, times);
    return require(!sides.empty()).and_then([&] {
        return build(n, times(n, static_cast<std::size_t>(std::ranges::count_if(sides, [](std::size_t s) { return s > 1; }))), [&](Pairs& p) {
            std::size_t stride = n;
            for (const std::size_t side : sides) {
                stride /= std::max<std::size_t>(side, 1);
                for (std::size_t v = 0; v < n; ++v) {
                    const std::size_t at = v / stride % side;
                    if (at + 1 < side) {
                        p.add(v, v + stride);
                    } else if (periodic && side > 2) {
                        p.add(v, v - at * stride);
                    }
                }
            }
        });
    });
}
auto triangular_grid_graph(std::size_t n) -> Result<Graph> {
    return small_enough(n <= kMost).and_then([&] {
        const std::size_t size = (n + 1) * (n + 2) / 2;
        return build(size, times(size, 3), [&](Pairs& p) {
            std::size_t first = 0;
            for (std::size_t row = 0; row < n; ++row) {
                const std::size_t below = first + row + 1;
                for (std::size_t i = 0; i <= row; ++i) {
                    p.add(first + i, below + i);
                    p.add(first + i, below + i + 1);
                    p.add(below + i, below + i + 1);
                }
                first = below;
            }
        });
    });
}
auto hexagonal_grid_graph(std::size_t rows, std::size_t columns) -> Result<Graph> {
    return require(rows >= 1 && columns >= 1).and_then([&] {
        const std::size_t width = plus(times(columns, 2), 2);
        const std::size_t all = times(plus(rows, 1), width);
        return build(all, times(all, 2), [&](Pairs& p) {
            // A wall of bricks; two of its corners have one neighbour and are left out: the last one of the
            // first row, and one of the last row.
            const std::size_t first = width - 1;
            const std::size_t second = rows % 2 == 1 ? all - 1 : all - width;
            const auto name = [&](std::size_t v) { return v - (v > first ? 1 : 0) - (v > second ? 1 : 0); };
            const auto add = [&](std::size_t u, std::size_t v) {
                if (u != first && v != first && u != second && v != second) {
                    p.add(name(u), name(v));
                }
            };
            for (std::size_t v = 0; v < all; ++v) {
                const std::size_t row = v / width;
                const std::size_t column = v % width;
                if (column + 1 < width) {
                    add(v, v + 1);
                }
                if (row < rows && (row + column) % 2 == 0) {
                    add(v, v + width);
                }
            }
        }).and_then([&](const Graph& g) {
            // The vertices left out are the last ones by now.
            return Graph::make(all - 2, {std::from_range, g.edges()});
        });
    });
}
auto chess_graph(ChessPiece piece, std::size_t rows, std::size_t columns) -> Result<Graph> {
    const std::size_t n = times(rows, columns);
    const bool far = piece == ChessPiece::queen || piece == ChessPiece::rook || piece == ChessPiece::bishop;
    return build(n, times(n, far && n > 0 ? plus(rows, columns) : 4), [&](Pairs& p) {
        using Step = std::pair<std::int64_t, std::int64_t>;
        std::vector<Step> steps;
        if (piece == ChessPiece::knight) {
            steps = {{1, 2}, {2, 1}, {2, -1}, {1, -2}};
        } else {
            if (piece != ChessPiece::bishop) {
                steps = {{0, 1}, {1, 0}};
            }
            if (piece != ChessPiece::rook) {
                steps.push_back({1, 1});
                steps.push_back({1, -1});
            }
        }
        const auto height = static_cast<std::int64_t>(rows);
        const auto width = static_cast<std::int64_t>(columns);
        for (std::int64_t r = 0; r < height; ++r) {
            for (std::int64_t c = 0; c < width; ++c) {
                for (const auto& [dr, dc] : steps) {
                    for (std::int64_t k = 1; k == 1 || far; ++k) {
                        const std::int64_t row = r + k * dr;
                        const std::int64_t column = c + k * dc;
                        if (row >= height || column < 0 || column >= width) {
                            break;
                        }
                        p.add(static_cast<std::size_t>(r * width + c), static_cast<std::size_t>(row * width + column));
                    }
                }
            }
        }
    });
}

auto hamming_graph(std::size_t length, std::size_t letters) -> Result<Graph> {
    const std::size_t n = power(letters, length);
    return require(length >= 1 && letters >= 1).and_then([&] {
        return build(n, n == 1 ? 0 : times(n, times(length, letters - 1)) / 2, [&](Pairs& p) {
            for (std::size_t v = 0; v < n && letters > 1; ++v) {
                for (std::size_t stride = 1; stride < n; stride *= letters) {
                    const std::size_t letter = v / stride % letters;
                    for (std::size_t more = 1; letter + more < letters; ++more) {
                        p.add(v, v + more * stride);
                    }
                }
            }
        });
    });
}
auto folded_cube_graph(std::size_t d) -> Result<Graph> {
    const std::size_t n = d < 1 ? 0 : power(2, d - 1);
    return require(d >= 2).and_then([&] {
        return build(n, times(n, d), [&](Pairs& p) {
            for (std::size_t v = 0; v < n; ++v) {
                p.add(v, n - 1 - v);
                for (std::size_t bit = 1; bit < n; bit *= 2) {
                    p.add(v, v ^ bit);
                }
            }
        });
    });
}
auto halved_cube_graph(std::size_t d) -> Result<Graph> {
    const std::size_t n = d < 1 ? 0 : power(2, d - 1);
    return require(d >= 1).and_then([&] {
        return build(n, times(n, d < 1 ? 0 : pairs_among(d)), [&](Pairs& p) {
            // Two changes among the d bits; one of them may be in the bit left out.
            for (std::size_t v = 0; v < n; ++v) {
                for (std::size_t a = 1; a < n; a *= 2) {
                    p.add(v, v ^ a);
                    for (std::size_t b = 2 * a; b < n; b *= 2) {
                        p.add(v, v ^ a ^ b);
                    }
                }
            }
        });
    });
}
auto fibonacci_cube_graph(std::size_t d) -> Result<Graph> {
    return small_enough(d <= 28).and_then([&] {
        std::vector<std::size_t> words{0};
        for (std::size_t bit = 1; bit < power(2, d); bit *= 2) {
            const std::size_t old = words.size();
            for (std::size_t i = 0; i < old; ++i) {
                if ((words[i] & bit / 2) == 0) {
                    words.push_back(words[i] | bit);
                }
            }
        }
        return build(words.size(), times(words.size(), d), [&](Pairs& p) {
            for (std::size_t i = 0; i < words.size(); ++i) {
                for (std::size_t rest = words[i]; rest != 0; rest &= rest - 1) {
                    const std::size_t less = words[i] & ~(rest & (0 - rest));
                    p.add(static_cast<std::size_t>(std::ranges::distance(words.begin(), std::ranges::lower_bound(words, less))), i);
                }
            }
        });
    });
}
auto cube_connected_cycles_graph(std::size_t d) -> Result<Graph> {
    return require(d >= 3).and_then([&] {
        const std::size_t corners = power(2, d);
        return build(times(corners, d), times(corners, times(d, 2)), [&](Pairs& p) {
            for (std::size_t v = 0; v < corners; ++v) {
                add_ring(p, v * d, d);
                for (std::size_t i = 0; i < d; ++i) {
                    p.add(v * d + i, (v ^ (std::size_t{1} << i)) * d + i);
                }
            }
        });
    });
}
auto butterfly_graph(std::size_t d, bool wrapped) -> Result<Graph> {
    return require(d >= (wrapped ? 3 : 1)).and_then([&] {
        const std::size_t rows = power(2, d);
        const std::size_t levels = wrapped ? d : plus(d, 1);
        return build(times(levels, rows), times(times(d, rows), 2), [&](Pairs& p) {
            for (std::size_t level = 0; level < d; ++level) {
                const std::size_t next = (level + 1) % levels * rows;
                for (std::size_t row = 0; row < rows; ++row) {
                    p.add(level * rows + row, next + row);
                    p.add(level * rows + row, next + (row ^ (std::size_t{1} << level)));
                }
            }
        });
    });
}
auto de_bruijn_graph(std::size_t letters, std::size_t length) -> Result<Graph> {
    const std::size_t n = power(letters, length);
    return require(letters >= 1 && length >= 1).and_then([&] { return small_enough(n <= kMost && times(n, letters) <= Graph::kMaxEdges); }).and_then([&] {
        std::vector<Edge> edges;
        for (std::size_t v = 0; v < n; ++v) {
            for (std::size_t letter = 0; letter < letters; ++letter) {
                edges.push_back({v, (v * letters + letter) % n});
            }
        }
        return Graph::make(n, std::move(edges), Directedness::directed);
    });
}
auto kautz_graph(std::size_t degree, std::size_t length) -> Result<Graph> {
    const std::size_t n = times(plus(degree, 1), power(degree, length == 0 ? 0 : length - 1));
    return require(degree >= 1 && length >= 1).and_then([&] { return small_enough(n <= kMost && times(n, degree) <= Graph::kMaxEdges && times(n, length) <= 16 * kMost); }).and_then([&] {
        std::vector<std::vector<std::size_t>> words;
        for (std::size_t letter = 0; letter <= degree; ++letter) {
            words.push_back({letter});
        }
        for (std::size_t k = 1; k < length; ++k) {
            std::vector<std::vector<std::size_t>> longer;
            for (const auto& word : words) {
                for (std::size_t letter = 0; letter <= degree; ++letter) {
                    if (letter != word.back()) {
                        longer.push_back(word);
                        longer.back().push_back(letter);
                    }
                }
            }
            words = std::move(longer);
        }
        std::vector<Edge> edges;
        for (std::size_t v = 0; v < words.size(); ++v) {
            for (std::size_t letter = 0; letter <= degree; ++letter) {
                if (letter != words[v].back()) {
                    std::vector<std::size_t> next(std::from_range, words[v] | std::views::drop(1));
                    next.push_back(letter);
                    edges.push_back({v, static_cast<std::size_t>(std::ranges::distance(words.begin(), std::ranges::lower_bound(words, next)))});
                }
            }
        }
        return Graph::make(words.size(), std::move(edges), Directedness::directed);
    });
}
auto subset_graph(std::size_t n, std::size_t k, std::size_t common) -> Result<Graph> {
    return require(k >= 1 && k <= n && common < k).and_then([&] { return subsets(n, k); }).and_then([&](const std::vector<std::uint64_t>& sets) -> Result<Graph> {
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < sets.size(); ++i) {
            for (std::size_t j = i + 1; j < sets.size(); ++j) {
                if (std::cmp_equal(std::popcount(sets[i] & sets[j]), common)) {
                    edges.push_back({i, j});
                }
            }
            if (edges.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
        }
        return Graph::make(sets.size(), std::move(edges));
    });
}
auto johnson_graph(std::size_t n, std::size_t k) -> Result<Graph> {
    return require(k >= 1).and_then([&] { return subset_graph(n, k, k - 1); });
}
auto odd_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 2).and_then([&] { return small_enough(n <= 31); }).and_then([&] { return subset_graph(2 * n - 1, n - 1, 0); });
}
auto hanoi_graph(std::size_t disks, std::size_t pegs) -> Result<Graph> {
    const std::size_t n = power(pegs, disks);
    return require(pegs >= 3).and_then([&] {
        return build(n, times(n, times(pegs, pegs)) / 4, [&](Pairs& p) {
            for (std::size_t v = 0; v < n; ++v) {
                // The top disk of each peg, `disks` if it is empty.
                std::vector<std::size_t> top(pegs, disks);
                std::vector<std::size_t> stride(pegs, 0);
                std::size_t unit = 1;
                for (std::size_t disk = 0; disk < disks; ++disk) {
                    const std::size_t peg = v / unit % pegs;
                    if (top[peg] == disks) {
                        top[peg] = disk;
                        stride[peg] = unit;
                    }
                    unit *= pegs;
                }
                for (std::size_t from = 0; from < pegs; ++from) {
                    for (std::size_t to = from + 1; to < pegs; ++to) {
                        // The smaller of two tops can move. Moves to a lower peg are the same edges backwards.
                        if (top[from] < top[to]) {
                            p.add(v, v + (to - from) * stride[from]);
                        }
                    }
                }
            }
        });
    });
}
auto sudoku_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 1).and_then([&] { return small_enough(n <= 8); }).and_then([&] {
        const std::size_t side = n * n;
        return build(side * side, 0, [&](Pairs& p) {
            for (std::size_t a = 0; a < side * side; ++a) {
                for (std::size_t b = a + 1; b < side * side; ++b) {
                    const bool row = a / side == b / side;
                    const bool column = a % side == b % side;
                    const bool box = a / side / n == b / side / n && a % side / n == b % side / n;
                    if (row || column || box) {
                        p.add(a, b);
                    }
                }
            }
        });
    });
}

auto paley_graph(std::uint64_t q) -> Result<Graph> {
    return require(q % 2 == 1 && q > 1).and_then([&] { return small_enough(q <= 1024); }).and_then([&] { return gf::TableField::make(q); }).and_then([](const gf::TableField& field) {
        const std::uint32_t size = field.order();
        std::set<std::uint32_t> squares;
        for (std::uint32_t a = 1; a < size; ++a) {
            squares.insert(field.multiply(a, a));
        }
        const bool directed = size % 4 == 3;
        std::vector<Edge> edges;
        for (std::uint32_t a = 0; a < size; ++a) {
            for (std::uint32_t b = directed ? 0 : a + 1; b < size; ++b) {
                if (squares.contains(field.subtract(b, a))) {
                    edges.push_back({a, b});
                }
            }
        }
        return Graph::make(size, std::move(edges), directed ? Directedness::directed : Directedness::undirected);
    });
}
auto transitive_tournament(std::size_t n) -> Result<Graph> {
    return complete_graph(n).and_then([n](const Graph& g) { return Graph::make(n, {std::from_range, g.edges()}, Directedness::directed); });
}
auto permutation_graph(std::span<const std::size_t> order) -> Result<Graph> {
    const std::set<std::size_t> different(std::from_range, order);
    return require(different.size() == order.size() && (order.empty() || *different.rbegin() < order.size())).and_then([&] { return small_enough(order.size() <= 65536); }).and_then([&]() -> Result<Graph> {
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < order.size(); ++i) {
            for (std::size_t j = i + 1; j < order.size(); ++j) {
                if (order[i] > order[j]) {
                    edges.push_back({i, j});
                }
            }
            if (edges.size() > Graph::kMaxEdges) {
                return std::unexpected(MathError::not_implemented);
            }
        }
        return Graph::make(order.size(), std::move(edges));
    });
}
auto interval_graph(std::span<const std::pair<std::int64_t, std::int64_t>> intervals) -> Result<Graph> {
    return require(std::ranges::all_of(intervals, [](const auto& i) { return i.first <= i.second; })).and_then([&]() -> Result<Graph> {
        std::vector<std::size_t> order(std::from_range, std::views::iota(std::size_t{0}, intervals.size()));
        std::ranges::sort(order, {}, [&](std::size_t i) { return intervals[i]; });
        Pairs pairs;
        std::size_t count = 0;
        for (auto i = order.begin(); i != order.end(); ++i) {
            for (auto j = std::next(i); j != order.end() && intervals[*j].first <= intervals[*i].second; ++j) {
                pairs.add(*i, *j);
                if (++count > Graph::kMaxEdges) {
                    return std::unexpected(MathError::not_implemented);
                }
            }
        }
        return pairs.graph(intervals.size());
    });
}
auto threshold_graph(const std::vector<bool>& joined) -> Result<Graph> {
    std::size_t edges = 0;
    for (std::size_t v = 0; v < joined.size(); ++v) {
        edges += joined[v] ? v : 0;
    }
    return build(joined.size(), edges, [&](Pairs& p) {
        for (std::size_t v = 0; v < joined.size(); ++v) {
            for (std::size_t u = 0; u < v && joined[v]; ++u) {
                p.add(u, v);
            }
        }
    });
}
auto dipole_graph(std::size_t n) -> Result<Graph> {
    return small_enough(n <= Graph::kMaxEdges).and_then([&] { return Graph::make(2, std::vector<Edge>(n, Edge{0, 1})); });
}
auto bouquet_graph(std::size_t n) -> Result<Graph> {
    return small_enough(n <= Graph::kMaxEdges).and_then([&] { return Graph::make(1, std::vector<Edge>(n, Edge{0, 0})); });
}
auto flower_snark_graph(std::size_t n) -> Result<Graph> {
    return require(n >= 3 && n % 2 == 1).and_then([&] {
        return build(times(n, 4), times(n, 6), [&](Pairs& p) {
            // Stars with the centre 4 i; one leaf of each in a cycle, the others in one of twice the length.
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t here = 4 * i;
                const std::size_t next = 4 * ((i + 1) % n);
                const bool last = i + 1 == n;
                for (std::size_t leaf = 1; leaf < 4; ++leaf) {
                    p.add(here, here + leaf);
                }
                p.add(here + 1, next + 1);
                p.add(here + 2, next + (last ? 3 : 2));
                p.add(here + 3, next + (last ? 2 : 3));
            }
        });
    });
}

}  // namespace nimblecas::named_graphs
