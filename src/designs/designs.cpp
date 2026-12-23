// Block designs, finite geometries, difference sets and Hadamard matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.designs;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.table_field;

namespace nimblecas::designs {

namespace {

constexpr std::uint64_t kMostIncidences = std::uint64_t{1} << 20;
constexpr std::uint64_t kMostSets = std::uint64_t{1} << 22;

auto is_design(const Design& d) -> bool {
    return std::ranges::all_of(d.blocks, [&](const Block& b) { return (b.empty() || b.back() < d.points) && std::ranges::adjacent_find(b, std::greater_equal{}) == b.end(); });
}
auto numbers(std::size_t n) -> Block { return std::views::iota(std::size_t{0}, n) | std::ranges::to<Block>(); }
// C(n, t), or more than the bound.
auto choose(std::uint64_t n, std::uint64_t t, std::uint64_t bound) -> std::uint64_t {
    std::uint64_t c = 1;
    for (std::uint64_t i = 1; i <= std::min(t, n - t) && c <= bound; ++i) {
        c = c * (n - i + 1) / i;  // n and c are small enough: see the callers
    }
    return c;
}
auto small_power(std::uint64_t b, std::size_t e, std::uint64_t bound) -> std::optional<std::uint64_t> {
    std::uint64_t out = 1;
    for (; e > 0; --e) {
        if (b != 0 && out > bound / b) {
            return std::nullopt;
        }
        out *= b;
    }
    return out;
}

}  // namespace

// ---- Properties --------------------------------------------------------------------------------

auto balance(const Design& d, std::size_t t) -> Result<std::optional<std::uint64_t>> {
    using Out = std::optional<std::uint64_t>;
    if (!is_design(d) || t > d.points) {
        return make_error<Out>(MathError::domain_error);
    }
    if (t == 0) {
        return Out{d.blocks.size()};
    }
    // All sets of t points of the blocks, with their numbers. The count of sets is known before.
    std::uint64_t total = d.points > kMostSets ? kMostSets + 1 : choose(d.points, t, kMostSets);
    const std::uint64_t sets = total;
    total = 0;
    for (const Block& b : d.blocks) {
        total += b.size() < t ? 0 : b.size() > kMostSets ? kMostSets + 1 : choose(b.size(), t, kMostSets);
        if (std::max(sets, total) > kMostSets) {
            return make_error<Out>(MathError::overflow);
        }
    }
    if (sets > kMostSets) {
        return make_error<Out>(MathError::overflow);
    }
    std::map<Block, std::uint64_t> count;
    for (const Block& b : d.blocks) {
        if (b.size() < t) {
            continue;
        }
        Block places = numbers(t);
        while (true) {
            ++count[places | std::views::transform([&](std::size_t i) { return b.at(i); }) | std::ranges::to<Block>()];
            std::size_t i = t;
            while (i > 0 && places.at(i - 1) == b.size() - t + i - 1) {
                --i;
            }
            if (i == 0) {
                break;
            }
            ++places.at(i - 1);
            for (; i < t; ++i) {
                places[i] = places.at(i - 1) + 1;
            }
        }
    }
    if (count.empty()) {
        return Out{0};
    }
    const std::uint64_t first = count.begin()->second;
    const bool same = count.size() == sets && std::ranges::all_of(count | std::views::values, [&](std::uint64_t c) { return c == first; });
    return same ? Out{first} : Out{};
}
auto block_size(const Design& d) -> std::optional<std::size_t> {
    const bool same = !d.blocks.empty() && std::ranges::all_of(d.blocks, [&](const Block& b) { return b.size() == d.blocks.front().size(); });
    return same ? std::optional{d.blocks.front().size()} : std::nullopt;
}
auto dual(const Design& d) -> Result<Design> {
    if (!is_design(d) || d.points > kMostIncidences) {
        return make_error<Design>(is_design(d) ? MathError::overflow : MathError::domain_error);
    }
    Design out{.points = d.blocks.size(), .blocks = std::vector<Block>(d.points)};
    for (std::size_t i = 0; i < d.blocks.size(); ++i) {
        std::ranges::for_each(d.blocks[i], [&](std::size_t p) { out.blocks.at(p).push_back(i); });
    }
    return out;
}
auto complement(const Design& d) -> Result<Design> {
    if (!is_design(d)) {
        return make_error<Design>(MathError::domain_error);
    }
    if (!d.blocks.empty() && d.points > (std::uint64_t{1} << 26) / d.blocks.size()) {
        return make_error<Design>(MathError::overflow);
    }
    Design out{.points = d.points, .blocks = {}};
    for (const Block& b : d.blocks) {
        out.blocks.emplace_back();
        std::ranges::set_difference(std::views::iota(std::size_t{0}, d.points), b, std::back_inserter(out.blocks.back()));
    }
    return out;
}
namespace {
auto around(const Design& d, std::size_t point, bool with) -> Result<Design> {
    if (!is_design(d) || point >= d.points) {
        return make_error<Design>(MathError::domain_error);
    }
    Design out{.points = d.points - 1, .blocks = {}};
    for (const Block& b : d.blocks) {
        if (std::ranges::binary_search(b, point) == with) {
            out.blocks.push_back(b | std::views::filter([&](std::size_t p) { return p != point; }) | std::views::transform([&](std::size_t p) { return p > point ? p - 1 : p; }) | std::ranges::to<Block>());
        }
    }
    return out;
}
// Whether a x^2 + b y^2 = z^2 has a solution other than 0 in the p-adic numbers, for a and b not 0.
auto hilbert(std::int64_t a, std::int64_t b, std::int64_t p) -> bool {
    std::int64_t alpha = 0;
    std::int64_t beta = 0;
    for (; a % p == 0; a /= p) {
        ++alpha;
    }
    for (; b % p == 0; b /= p) {
        ++beta;
    }
    const auto mod = [](std::int64_t x, std::int64_t m) { return (x % m + m) % m; };
    if (p == 2) {
        const auto half = [&](std::int64_t u) { return mod(u, 4) == 3 ? 1 : 0; };                       // (u - 1) / 2
        const auto eighth = [&](std::int64_t u) { return mod(u, 8) == 3 || mod(u, 8) == 5 ? 1 : 0; };  // (u^2 - 1) / 8
        return (half(a) * half(b) + alpha * eighth(b) + beta * eighth(a)) % 2 == 0;
    }
    // Euler's criterion for the parts without p, which is below 2^31.
    const auto is_square = [&](std::int64_t u) {
        std::int64_t power = 1;
        std::int64_t base = mod(u, p);
        for (std::int64_t e = (p - 1) / 2; e > 0; e /= 2) {
            power = e % 2 == 1 ? power * base % p : power;
            base = base * base % p;
        }
        return power == 1;
    };
    bool sign = alpha % 2 == 1 && beta % 2 == 1 && p % 4 == 3;
    sign = sign != (beta % 2 == 1 && !is_square(a));
    sign = sign != (alpha % 2 == 1 && !is_square(b));
    return !sign;
}
}  // namespace
auto derived(const Design& d, std::size_t point) -> Result<Design> { return around(d, point, true); }
auto residual(const Design& d, std::size_t point) -> Result<Design> { return around(d, point, false); }

auto symmetric_design_possible(std::uint64_t v, std::uint64_t k, std::uint64_t lambda) -> Result<bool> {
    if (v <= k || k <= lambda || lambda == 0) {
        return make_error<bool>(MathError::domain_error);
    }
    if (v > std::uint64_t{1} << 31) {
        return make_error<bool>(MathError::overflow);
    }
    if (lambda * (v - 1) != k * (k - 1)) {
        return false;
    }
    const auto n = static_cast<std::int64_t>(k - lambda);
    if (v % 2 == 0) {
        // The determinant of the incidence matrix is an integer.
        const auto root = static_cast<std::int64_t>(std::sqrt(static_cast<double>(n)) + 0.5);
        return root * root == n;
    }
    // x^2 = n y^2 + (-1)^((v-1)/2) lambda z^2 must have a solution: one for each prime is enough. The
    // real numbers have one, as n > 0.
    const std::int64_t signed_lambda = v % 4 == 1 ? static_cast<std::int64_t>(lambda) : -static_cast<std::int64_t>(lambda);
    return integers::factor(BigInt::from_i64(2 * n)).and_then([&](const auto& first) {
        return integers::factor(BigInt::from_u64(lambda)).and_then([&](const auto& second) {
            const auto solvable = [&](const auto& power) { return hilbert(n, signed_lambda, static_cast<std::int64_t>(power.prime.limbs().front())); };
            return first.complete() && second.complete() ? Result<bool>{std::ranges::all_of(first.primes, solvable) && std::ranges::all_of(second.primes, solvable)}
                                                         : make_error<bool>(MathError::not_converged);
        });
    });
}

// ---- Finite geometries -------------------------------------------------------------------------

namespace {

using Vector = std::vector<std::uint32_t>;

auto lexicographic(const Vector& x, std::uint64_t q) -> std::uint64_t {
    return std::ranges::fold_left(x, std::uint64_t{0}, [&](std::uint64_t sum, std::uint32_t c) { return sum * q + c; });
}
// The bases in reduced echelon form of all subspaces of dimension k of the space of dimension n.
auto subspaces(std::size_t n, std::uint32_t q, std::size_t k) -> std::vector<std::vector<Vector>> {
    std::vector<std::vector<Vector>> out;
    // Which columns have the leading ones, then all values of the free places.
    for (std::uint64_t mask = 0; mask < std::uint64_t{1} << n; ++mask) {
        if (static_cast<std::size_t>(std::popcount(mask)) != k) {
            continue;
        }
        std::vector<std::size_t> leading;
        for (std::size_t c = 0; c < n; ++c) {
            if ((mask >> (n - 1 - c) & 1) != 0) {
                leading.push_back(c);
            }
        }
        std::vector<Vector> basis(k, Vector(n));
        std::vector<std::pair<std::size_t, std::size_t>> open;
        for (std::size_t row = 0; row < k; ++row) {
            basis[row].at(leading[row]) = 1;
            for (std::size_t c = leading[row] + 1; c < n; ++c) {
                if (!std::ranges::contains(leading, c)) {
                    open.emplace_back(row, c);
                }
            }
        }
        while (true) {
            out.push_back(basis);
            std::size_t i = open.size();
            for (; i > 0; --i) {
                std::uint32_t& x = basis.at(open.at(i - 1).first).at(open.at(i - 1).second);
                if (++x < q) {
                    break;
                }
                x = 0;
            }
            if (i == 0) {
                break;
            }
        }
    }
    return out;
}
// All combinations of the basis.
auto span_of(const gf::TableField& f, const std::vector<Vector>& basis, std::size_t n) -> std::vector<Vector> {
    std::vector<Vector> out{Vector(n)};
    for (const Vector& b : basis) {
        std::vector<Vector> more;
        for (const Vector& x : out) {
            for (std::uint32_t c = 0; c < f.order(); ++c) {
                more.push_back(std::views::zip_transform([&](std::uint32_t s, std::uint32_t t) { return f.add(s, f.multiply(c, t)); }, x, b) | std::ranges::to<Vector>());
            }
        }
        out = std::move(more);
    }
    return out;
}
// The number of subspaces, or nothing above the bound; q^n is at most 2^20.
auto count_subspaces(std::size_t n, std::uint64_t q, std::size_t k) -> std::optional<std::uint64_t> {
    // By the rule of Pascal: [n, k] = [n-1, k-1] + q^k [n-1, k].
    std::vector<std::uint64_t> row{1};
    for (std::size_t m = 1; m <= n; ++m) {
        std::vector<std::uint64_t> next(m + 1, 1);
        std::uint64_t power = q;
        for (std::size_t j = 1; j < m; ++j) {
            next[j] = std::min(kMostIncidences + 1, row.at(j - 1) + power * row.at(j));
            power = std::min(kMostIncidences + 1, power * q);
        }
        row = std::move(next);
    }
    return row.at(k) > kMostIncidences ? std::nullopt : std::optional{row.at(k)};
}

}  // namespace

auto projective_geometry(std::size_t n, std::uint64_t q, std::size_t k) -> Result<Design> {
    return gf::TableField::make(q).and_then([&](const gf::TableField& f) {
        if (k > n) {
            return make_error<Design>(MathError::domain_error);
        }
        const auto vectors = n < 20 ? small_power(q, n + 1, kMostIncidences) : std::nullopt;
        const auto count = vectors ? count_subspaces(n + 1, q, k + 1) : std::nullopt;
        const auto each = small_power(q, k + 1, kMostIncidences);
        if (!count || !each || *count > kMostIncidences * (q - 1) / *each) {
            return make_error<Design>(MathError::overflow);
        }
        // The numbers of the vectors that are points.
        const auto is_point = [](const Vector& x) {
            const auto first = std::ranges::find_if(x, [](std::uint32_t c) { return c != 0; });
            return first != x.end() && *first == 1;
        };
        std::map<std::uint64_t, std::size_t> number;
        for (std::uint64_t place = 1; place < *vectors; place *= q) {
            for (std::uint64_t rest = 0; rest < place; ++rest) {
                number.emplace(place + rest, number.size());
            }
        }
        Design out{.points = number.size(), .blocks = {}};
        for (const auto& basis : subspaces(n + 1, f.order(), k + 1)) {
            out.blocks.push_back(span_of(f, basis, n + 1) | std::views::filter(is_point) | std::views::transform([&](const Vector& x) { return number.at(lexicographic(x, q)); }) | std::ranges::to<Block>());
            std::ranges::sort(out.blocks.back());
        }
        return Result<Design>{std::move(out)};
    });
}
auto affine_geometry(std::size_t n, std::uint64_t q, std::size_t k) -> Result<Design> {
    return gf::TableField::make(q).and_then([&](const gf::TableField& f) {
        if (k > n) {
            return make_error<Design>(MathError::domain_error);
        }
        const auto vectors = n <= 20 ? small_power(q, n, kMostIncidences) : std::nullopt;
        const auto count = vectors ? count_subspaces(n, q, k) : std::nullopt;
        if (!count || *count > kMostIncidences / *vectors) {
            return make_error<Design>(MathError::overflow);
        }
        Design out{.points = static_cast<std::size_t>(*vectors), .blocks = {}};
        const auto all = [&] {
            std::vector<Vector> units;
            for (std::size_t i = 0; i < n; ++i) {
                units.emplace_back(n);
                units.back()[i] = 1;
            }
            return span_of(f, units, n);  // in lexicographic order
        }();
        for (const auto& basis : subspaces(n, f.order(), k)) {
            const auto flat = span_of(f, basis, n);
            std::vector<bool> seen(all.size());
            for (std::size_t start = 0; start < all.size(); ++start) {
                if (seen[start]) {
                    continue;
                }
                Block b;
                for (const Vector& x : flat) {
                    const auto shifted = std::views::zip_transform([&](std::uint32_t s, std::uint32_t t) { return f.add(s, t); }, all[start], x) | std::ranges::to<Vector>();
                    b.push_back(static_cast<std::size_t>(lexicographic(shifted, q)));
                    seen.at(b.back()) = true;
                }
                std::ranges::sort(b);
                out.blocks.push_back(std::move(b));
            }
        }
        return Result<Design>{std::move(out)};
    });
}

// ---- Difference sets ---------------------------------------------------------------------------

namespace {
auto is_subset(std::uint64_t v, std::span<const std::uint64_t> set) -> bool {
    return v > 0 && std::ranges::all_of(set, [&](std::uint64_t x) { return x < v; }) && std::set<std::uint64_t>(set.begin(), set.end()).size() == set.size();
}
}  // namespace

auto difference_count(std::uint64_t v, std::span<const std::uint64_t> set) -> Result<std::optional<std::uint64_t>> {
    using Out = std::optional<std::uint64_t>;
    if (!is_subset(v, set)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (set.size() > 4096) {
        return make_error<Out>(MathError::overflow);
    }
    if (v == 1) {
        return Out{0};
    }
    std::unordered_map<std::uint64_t, std::uint64_t> count;
    for (const std::uint64_t a : set) {
        for (const std::uint64_t b : set) {
            if (a != b) {
                const std::uint64_t difference = a > b ? a - b : a + (v - b);
                ++count[difference];
            }
        }
    }
    if (count.empty()) {
        return Out{0};
    }
    const std::uint64_t first = count.begin()->second;
    return count.size() == v - 1 && std::ranges::all_of(count | std::views::values, [&](std::uint64_t c) { return c == first; }) ? Out{first} : Out{};
}
auto develop(std::uint64_t v, std::span<const std::vector<std::uint64_t>> base) -> Result<Design> {
    std::uint64_t size = 1;
    for (const auto& b : base) {
        if (!is_subset(v, b)) {
            return make_error<Design>(MathError::domain_error);
        }
        size += b.size() + 1;
    }
    if (v == 0 || v > kMostIncidences / size) {
        return make_error<Design>(v == 0 ? MathError::domain_error : MathError::overflow);
    }
    Design out{.points = static_cast<std::size_t>(v), .blocks = {}};
    for (const auto& b : base) {
        for (std::uint64_t shift = 0; shift < v; ++shift) {
            out.blocks.push_back(b | std::views::transform([&](std::uint64_t x) { return static_cast<std::size_t>((x + shift) % v); }) | std::ranges::to<Block>());
            std::ranges::sort(out.blocks.back());
        }
    }
    return out;
}
auto singer_difference_set(std::size_t n, std::uint64_t q) -> Result<std::vector<std::uint64_t>> {
    using Set = std::vector<std::uint64_t>;
    return gf::TableField::make(q).and_then([&](const gf::TableField& small) {
        if (n == 0) {
            return make_error<Set>(MathError::domain_error);
        }
        const auto order = small_power(q, n + 1, 65536);
        if (!order) {
            return make_error<Set>(MathError::overflow);
        }
        return gf::TableField::make(*order).transform([&](const gf::TableField& f) {
            // The hyperplane of the elements whose trace x + x^q + ... + x^(q^n) is 0.
            Set out;
            for (std::uint64_t e = 0; e < (*order - 1) / (q - 1); ++e) {
                std::uint32_t trace = 0;
                std::uint64_t power = e;
                for (std::size_t i = 0; i <= n; ++i) {
                    trace = f.add(trace, f.exponential(static_cast<std::int64_t>(power)));
                    power = power * small.order() % (*order - 1);
                }
                if (trace == 0) {
                    out.push_back(e);
                }
            }
            return out;
        });
    });
}
auto paley_difference_set(std::uint64_t p) -> Result<std::vector<std::uint64_t>> {
    using Set = std::vector<std::uint64_t>;
    if (p > kMostIncidences) {
        return make_error<Set>(MathError::overflow);
    }
    bool prime = p % 4 == 3;
    for (std::uint64_t d = 3; prime && d * d <= p; d += 2) {
        prime = p % d != 0;
    }
    if (!prime) {
        return make_error<Set>(MathError::domain_error);
    }
    std::set<std::uint64_t> squares;
    for (std::uint64_t x = 1; x <= p / 2; ++x) {
        squares.insert(x * x % p);
    }
    return squares | std::ranges::to<Set>();
}
auto find_difference_set(std::uint64_t v, std::uint64_t k, std::uint64_t lambda, std::uint64_t budget) -> Result<std::optional<std::vector<std::uint64_t>>> {
    using Set = std::vector<std::uint64_t>;
    using Out = std::optional<Set>;
    if (k == 0 || k > v) {
        return make_error<Out>(MathError::domain_error);
    }
    if (v > kMostIncidences || k > 4096) {
        return make_error<Out>(MathError::overflow);
    }
    if (lambda == 0) {
        return k == 1 ? Out{Set{0}} : Out{};
    }
    if (lambda > v || lambda * (v - 1) != k * (k - 1)) {
        return Out{};
    }
    std::vector<std::uint64_t> count(static_cast<std::size_t>(v));
    Set chosen{0};
    // Adds the differences of x and the chosen elements, or takes them away again.
    const auto change = [&](std::uint64_t x, bool add) {
        bool fits = true;
        for (const std::uint64_t y : chosen) {
            for (const std::uint64_t d : {x - y, v - (x - y)}) {
                auto& c = count.at(static_cast<std::size_t>(d));
                c = add ? c + 1 : c - 1;
                fits = fits && c <= lambda;
            }
        }
        return fits;
    };
    std::uint64_t next = 1;
    while (chosen.size() < k) {
        if (budget-- == 0) {
            return make_error<Out>(MathError::overflow);
        }
        // Element 1 is there, and the others need room behind the next one.
        if (next + (k - chosen.size()) <= v && (chosen.size() != 1 || next == 1)) {
            if (change(next, true)) {
                chosen.push_back(next);
            } else {
                change(next, false);
            }
            ++next;
        } else if (chosen.size() == 1) {
            return Out{};
        } else {
            const std::uint64_t last = chosen.back();
            chosen.pop_back();
            change(last, false);
            next = last + 1;
        }
    }
    return Out{std::move(chosen)};
}

// ---- Systems of triples ------------------------------------------------------------------------

auto steiner_triple_system(std::size_t v) -> Result<Design> {
    if (v % 6 != 1 && v % 6 != 3) {
        return make_error<Design>(MathError::domain_error);
    }
    if (v > 1500) {
        return make_error<Design>(MathError::overflow);
    }
    Design out{.points = v, .blocks = {}};
    const auto add = [&](std::size_t a, std::size_t b, std::size_t c) {
        out.blocks.push_back({a, b, c});
        std::ranges::sort(out.blocks.back());
    };
    // Three copies of the numbers below n, with a commutative product in which x x = x, or for an even
    // n which has x x = x for the lower half and (x + n/2)(x + n/2) = x.
    const std::size_t n = v / 3;
    const auto point = [&](std::size_t x, std::size_t copy) { return x + n * (copy % 3); };
    if (v % 6 == 3) {
        for (std::size_t x = 0; x < n; ++x) {
            add(point(x, 0), point(x, 1), point(x, 2));
            for (std::size_t y = 0; y < x; ++y) {
                for (std::size_t copy = 0; copy < 3; ++copy) {
                    add(point(x, copy), point(y, copy), point((x + y) * ((n + 1) / 2) % n, copy + 1));
                }
            }
        }
        return out;
    }
    const auto times = [&](std::size_t x, std::size_t y) {
        const std::size_t s = (x + y) % n;
        return s % 2 == 0 ? s / 2 : (s - 1) / 2 + n / 2;
    };
    for (std::size_t x = 0; x < n; ++x) {
        if (x < n / 2) {
            add(point(x, 0), point(x, 1), point(x, 2));
        } else {
            for (std::size_t copy = 0; copy < 3; ++copy) {
                add(v - 1, point(x, copy), point(x - n / 2, copy + 1));
            }
        }
        for (std::size_t y = 0; y < x; ++y) {
            for (std::size_t copy = 0; copy < 3; ++copy) {
                add(point(x, copy), point(y, copy), point(times(x, y), copy + 1));
            }
        }
    }
    return out;
}

// ---- Hadamard matrices -------------------------------------------------------------------------

auto is_hadamard(const SignMatrix& h) -> bool {
    for (std::size_t i = 0; i < h.size(); ++i) {
        if (h[i].size() != h.size() || std::ranges::any_of(h[i], [](std::int8_t x) { return x != 1 && x != -1; })) {
            return false;
        }
        for (std::size_t j = 0; j < i; ++j) {
            if (std::ranges::fold_left(std::views::zip_transform([](std::int8_t a, std::int8_t b) { return a * b; }, h[i], h[j]), 0, std::plus{}) != 0) {
                return false;
            }
        }
    }
    return !h.empty();
}
namespace {
// The matrix of the characters of differences in the field with q elements: 0, 1 for squares, -1.
auto characters(const gf::TableField& f) -> SignMatrix {
    SignMatrix out(f.order(), std::vector<std::int8_t>(f.order()));
    for (std::uint32_t a = 0; a < f.order(); ++a) {
        for (std::uint32_t b = 0; b < f.order(); ++b) {
            if (a != b) {
                out[a][b] = *f.logarithm(f.subtract(a, b)) % 2 == 0 ? 1 : -1;  // a - b is not 0
            }
        }
    }
    return out;
}
auto product(const SignMatrix& a, const SignMatrix& b) -> SignMatrix {
    SignMatrix out;
    for (const auto& row : a) {
        for (const auto& other : b) {
            out.emplace_back();
            for (const std::int8_t x : row) {
                out.back().append_range(other | std::views::transform([&](std::int8_t y) { return static_cast<std::int8_t>(x * y); }));
            }
        }
    }
    return out;
}
// Order q + 1 for q mod 4 = 3 and 2 q + 2 for q mod 4 = 1.
auto paley(std::size_t n) -> std::optional<SignMatrix> {
    const auto bordered = [](const gf::TableField& f) {
        const std::int8_t corner = f.order() % 4 == 3 ? std::int8_t{-1} : std::int8_t{1};
        SignMatrix c{std::vector<std::int8_t>(f.order() + 1, 1)};
        c.front().front() = 0;
        for (const auto& row : characters(f)) {
            c.push_back({corner});
            c.back().append_range(row);
        }
        return c;
    };
    if (const auto f = gf::TableField::make(n - 1); f && n % 4 == 0) {
        // A skew matrix C with C C^T = q: C + 1.
        SignMatrix c = bordered(*f);
        for (std::size_t i = 0; i < n; ++i) {
            c.at(i).at(i) = 1;
        }
        return c;
    }
    if (const auto f = gf::TableField::make(n / 2 - 1); f && n % 8 == 4) {
        // A symmetric one: (C + 1, C - 1; C - 1, -C - 1).
        const SignMatrix c = bordered(*f);
        SignMatrix out(n, std::vector<std::int8_t>(n));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const std::size_t half = n / 2;
                const int unit = i % half == j % half ? 1 : 0;
                const int x = c.at(i % half).at(j % half);
                out[i][j] = static_cast<std::int8_t>(i < half && j < half ? x + unit : i >= half && j >= half ? -x - unit : x - unit);
            }
        }
        return out;
    }
    return std::nullopt;
}
auto build(std::size_t n) -> std::optional<SignMatrix> {
    if (n == 1) {
        return SignMatrix{{1}};
    }
    if (n == 2) {
        return SignMatrix{{1, 1}, {1, -1}};
    }
    if (n % 4 != 0) {
        return std::nullopt;
    }
    if (auto direct = paley(n)) {
        return direct;
    }
    for (std::size_t d = 2; d * d <= n; d = d == 2 ? 4 : d + 4) {
        if (n % d == 0) {
            const auto a = build(d);
            const auto b = a ? build(n / d) : std::nullopt;
            if (b) {
                return product(*a, *b);
            }
        }
    }
    return std::nullopt;
}
}  // namespace
auto hadamard_matrix(std::size_t n) -> Result<SignMatrix> {
    if (n == 0 || (n > 2 && n % 4 != 0)) {
        return make_error<SignMatrix>(MathError::domain_error);
    }
    if (n > 2048) {
        return make_error<SignMatrix>(MathError::overflow);
    }
    auto h = build(n);
    if (!h) {
        return make_error<SignMatrix>(MathError::not_implemented);
    }
    // Rows and columns change their signs to begin with 1.
    const auto top = h->front();
    for (auto& row : *h) {
        const int sign = row.front() * top.front();
        for (auto&& [x, t] : std::views::zip(row, top)) {
            x = static_cast<std::int8_t>(x * t * sign);
        }
    }
    return *h;
}
auto hadamard_design(const SignMatrix& h) -> Result<Design> {
    const auto starts_with_one = [](const auto& row) { return row.front() == 1; };
    if (h.size() < 8 || !is_hadamard(h) || !std::ranges::all_of(h, starts_with_one) || std::ranges::contains(h.front(), -1)) {
        return make_error<Design>(MathError::domain_error);
    }
    Design out{.points = h.size() - 1, .blocks = {}};
    for (const auto& row : h | std::views::drop(1)) {
        out.blocks.push_back(numbers(out.points) | std::views::filter([&](std::size_t i) { return row.at(i + 1) == 1; }) | std::ranges::to<Block>());
    }
    return out;
}

}  // namespace nimblecas::designs
