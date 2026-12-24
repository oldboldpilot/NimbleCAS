// Branch and prune with the Krawczyk operator, and Smith's discs.
// @author Olumuyiwa Oluwasanmi

module nimblecas.certified_roots;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.interval_arithmetic;
import nimblecas.matrix_functions;

namespace nimblecas {

namespace {

constexpr std::size_t kMostVariables = 20;
constexpr std::size_t kMostDegree = 200;

using Complex = std::complex<double>;

auto valid(const RootSearchOptions& options) -> bool {
    return options.width >= 1e-15 && options.width <= 1.0 && options.max_boxes > 0;
}
auto finite(const RootBox& box) -> bool {
    return std::ranges::all_of(box, [](const RealEnclosure& x) { return x.is_finite() && std::isfinite(x.width()); });
}

// The values over a box and the matrix of derivatives, by rows.
struct Linearized {
    RootBox value;
    std::vector<RootBox> slope;
};
auto linearize(const EnclosedSystem& system, const RootBox& box) -> Result<Linearized> {
    std::vector<EnclosedJet> variables;
    for (const auto& x : box) {
        variables.push_back(EnclosedJet::variable(x, variables.size(), box.size()));
    }
    const auto values = system(variables);
    if (values.size() != box.size()) {
        return make_error<Linearized>(MathError::domain_error);
    }
    Linearized result;
    for (const auto& f : values) {
        if (!f.gradient.empty() && f.gradient.size() != box.size()) {
            return make_error<Linearized>(MathError::domain_error);
        }
        result.value.push_back(f.value);
        result.slope.push_back(f.gradient.empty() ? RootBox(box.size()) : f.gradient);
    }
    return result;
}

// An approximate inverse of the matrix of the middles, or nothing.
auto approximate_inverse(const std::vector<RootBox>& slope) -> std::optional<std::vector<std::vector<double>>> {
    const std::size_t n = slope.size();
    ZMatrix middle = ZMatrix::zero(n, n);
    std::ranges::transform(slope | std::views::join, middle.data.begin(),
                           [](const RealEnclosure& x) { return Complex{x.middle()}; });
    if (!std::ranges::all_of(slope | std::views::join, &RealEnclosure::is_finite)) {
        return std::nullopt;
    }
    const auto inverse = dense_solve(middle, ZMatrix::identity(n));
    if (!inverse || !inverse->is_finite()) {
        return std::nullopt;
    }
    std::vector<std::vector<double>> rows(n);
    auto entry = inverse->data.begin();
    for (auto& row : rows) {
        for (std::size_t k = 0; k < n; ++k) {
            row.push_back((entry++)->real());
        }
    }
    return rows;
}
auto dot(const auto& a, const auto& b) -> RealEnclosure {
    RealEnclosure total;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        total = total + RealEnclosure{x} * y;
    }
    return total;
}

enum class Finding : std::uint8_t { none, unique, open };
struct Examined {
    Finding finding;
    RootBox box;  // that holds every zero of the box given
};

// K = m - Y f(m) + (1 - Y J) (x - m), with J the derivatives over the box x and Y near the inverse of J. It holds every
// zero of x; when it lies inside x there is exactly one, and it is simple.
auto krawczyk(const EnclosedSystem& system, const RootBox& box) -> Result<Examined> {
    return linearize(system, box).and_then([&](auto over) -> Result<Examined> {
        if (std::ranges::any_of(over.value, [](const RealEnclosure& v) { return !v.contains(0.0); })) {
            return Examined{Finding::none, {}};
        }
        RootBox middle;
        RootBox offset;
        for (const auto& x : box) {
            middle.emplace_back(x.middle());
            offset.push_back(x - middle.back());
        }
        return linearize(system, middle).transform([&](const Linearized& at) {
            // The mean value form often excludes zeros where the values over the box do not.
            for (const auto& [value, row] : std::views::zip(at.value, over.slope)) {
                if (!(value + dot(row, offset)).contains(0.0)) {
                    return Examined{Finding::none, {}};
                }
            }
            const auto inverse = approximate_inverse(over.slope);
            if (!inverse) {
                return Examined{Finding::open, box};
            }
            RootBox common;
            bool inside = true;
            for (std::size_t i = 0; i < box.size(); ++i) {
                const auto& y = inverse->at(i);
                RootBox rest(box.size());
                for (const auto& [y_k, row] : std::views::zip(y, over.slope)) {
                    for (const auto& [r, slope] : std::views::zip(rest, row)) {
                        r = r - RealEnclosure{y_k} * slope;
                    }
                }
                rest[i] = rest[i] + 1.0;
                const auto image = middle[i] - dot(y, at.value) + dot(rest, offset);
                const auto part = common_part(image, box[i]);
                if (!part) {
                    return Examined{Finding::none, {}};
                }
                inside = inside && image.is_finite() && box[i].contains_inside(image);
                common.push_back(*part);
            }
            return Examined{inside ? Finding::unique : Finding::open, std::move(common)};
        });
    });
}

// The width of the widest side in units of what the options allow, and its index.
struct Side {
    double excess;
    std::size_t index;
};
auto widest(const RootBox& box, const RootSearchOptions& options) -> Side {
    Side side{0.0, 0};
    for (const auto& [i, x] : std::views::enumerate(box)) {
        const double excess = x.width() / (options.width * std::max(1.0, x.magnitude()));
        if (excess > side.excess) {
            side = {excess, static_cast<std::size_t>(i)};
        }
    }
    return side;
}

// A box with exactly one zero in `region`, and that zero in `core`.
struct Proof {
    RootBox region;
    RootBox core;
};
auto touching(const RootBox& a, const RootBox& b) -> bool {
    return std::ranges::all_of(std::views::zip(a, b), [](const auto& pair) {
        return common_part(std::get<0>(pair), std::get<1>(pair)).has_value();
    });
}
auto larger(const RootBox& box, const RootSearchOptions& options) -> RootBox {
    return box | std::views::transform([&](const RealEnclosure& x) {
               const double margin = options.width * std::max(1.0, x.magnitude());
               return x + RealEnclosure{-margin, margin};
           }) |
           std::ranges::to<std::vector>();
}
auto within(const RootBox& inner, const RootBox& outer) -> bool {
    return std::ranges::all_of(std::views::zip(inner, outer),
                               [](const auto& pair) { return std::get<1>(pair).contains(std::get<0>(pair)); });
}
// Iterates while the box shrinks; it stays an enclosure of the one zero.
auto tighten(const EnclosedSystem& system, RootBox region, RootBox core) -> Proof {
    for (int step = 0; step < 60; ++step) {
        const auto next = krawczyk(system, core);
        if (!next || next->finding == Finding::none || next->box == core) {
            break;
        }
        core = next->box;
    }
    return {std::move(region), std::move(core)};
}

auto sorted(std::vector<RootBox> boxes) -> std::vector<RootBox> {
    std::ranges::sort(boxes, [](const RootBox& a, const RootBox& b) {
        return std::ranges::lexicographical_compare(a, b, {}, &RealEnclosure::lower, &RealEnclosure::lower);
    });
    return boxes;
}
// Boxes that touch become one.
auto united(std::vector<RootBox> boxes) -> std::vector<RootBox> {
    std::vector<RootBox> result;
    for (auto box : sorted(std::move(boxes))) {
        const auto touches = [&](const RootBox& other) { return touching(box, other); };
        for (auto it = std::ranges::find_if(result, touches); it != result.end(); it = std::ranges::find_if(result, touches)) {
            std::ranges::transform(box, *it, box.begin(), joined);
            result.erase(it);
        }
        result.push_back(std::move(box));
    }
    return sorted(std::move(result));
}

}  // namespace

auto enclose_solutions(const EnclosedSystem& system, const RootBox& box, const RootSearchOptions& options)
    -> Result<EnclosedRoots> {
    if (!valid(options) || box.empty() || box.size() > kMostVariables || !finite(box) || !system) {
        return make_error<EnclosedRoots>(MathError::domain_error);
    }
    std::vector<RootBox> open{box};
    std::vector<Proof> proofs;
    std::vector<RootBox> undecided;
    const auto record = [&](Proof proof) {
        // The same zero is found twice when it lies on the side that two boxes share.
        const bool known = std::ranges::any_of(proofs, [&](const Proof& p) {
            return within(proof.core, p.region) || within(p.core, proof.region);
        });
        if (known) {
            return;
        }
        // Two that touch are the same if there is only one zero around both.
        for (const Proof& p : proofs) {
            if (touching(p.core, proof.core)) {
                RootBox both(proof.core.size());
                std::ranges::transform(p.core, proof.core, both.begin(), joined);
                const auto around_both = krawczyk(system, larger(both, options));
                if (!around_both || around_both->finding != Finding::unique) {
                    undecided.push_back(std::move(both));
                }
                return;
            }
        }
        proofs.push_back(std::move(proof));
    };
    return try_for_each(std::views::iota(0UZ) | std::views::take_while([&](std::size_t examined) { return !open.empty(); }), [&](std::size_t examined) -> Result<void> {
        if (examined >= options.max_boxes) {
            return make_error<void>(MathError::not_converged);
        }
        const RootBox current = std::move(open.back());
        open.pop_back();
        if (std::ranges::any_of(proofs, [&](const Proof& p) { return within(current, p.region); })) {
            return {};
        }
        return krawczyk(system, current).and_then([&](const auto& result) -> Result<void> {
            if (result.finding == Finding::none) {
                return {};
            }
            if (result.finding == Finding::unique) {
                record(tighten(system, current, result.box));
                return {};
            }
            const Side before = widest(current, options);
            const Side after = widest(result.box, options);
            if (after.excess > 1.0) {
                if (after.excess <= 0.7 * before.excess) {
                    open.push_back(result.box);
                    return {};
                }
                // Not in the middle, where a zero of a symmetric problem would lie on the common side.
                const auto& side = result.box.at(after.index);
                const double cut = side.lower() + 0.4871 * (side.upper() - side.lower());
                for (const auto& part : {RealEnclosure{side.lower(), cut}, RealEnclosure{cut, side.upper()}}) {
                    RootBox half = result.box;
                    half.at(after.index) = part;
                    open.push_back(std::move(half));
                }
                return {};
            }
            // A zero on the side of a small box, or next to it, is found in a larger one around it.
            const RootBox region = larger(result.box, options);
            const auto again = krawczyk(system, region);
            if (again && again->finding == Finding::unique) {
                Proof proof = tighten(system, region, again->box);
                if (touching(proof.core, box)) {
                    record(std::move(proof));
                }
            } else if (!again || again->finding == Finding::open) {
                undecided.push_back(result.box);
            }
            return {};
        });
    }).and_then([&]() -> Result<EnclosedRoots> {
        EnclosedRoots roots;
        for (auto& proof : proofs) {
            roots.proved.push_back(std::move(proof.core));
        }
        roots.proved = sorted(std::move(roots.proved));
        roots.undecided = united(std::move(undecided));
        return std::move(roots);
    });
}

auto enclose_roots(const EnclosedFunction& f, const RealEnclosure& range, const RootSearchOptions& options)
    -> Result<EnclosedRoots> {
    if (!f) {
        return make_error<EnclosedRoots>(MathError::domain_error);
    }
    return enclose_solutions([&f](std::span<const EnclosedJet> x) { return std::vector{f(x.front())}; }, {range}, options);
}

namespace {

struct EnclosedComplex {
    RealEnclosure re;
    RealEnclosure im;
};
auto operator+(const EnclosedComplex& a, const EnclosedComplex& b) -> EnclosedComplex {
    return {a.re + b.re, a.im + b.im};
}
auto operator*(const EnclosedComplex& a, const EnclosedComplex& b) -> EnclosedComplex {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
auto exactly(Complex z) -> EnclosedComplex { return {z.real(), z.imag()}; }
auto size_of(const EnclosedComplex& z) -> RealEnclosure {
    return enclose_sqrt(enclose_square(z.re) + enclose_square(z.im));
}
auto distance(Complex a, Complex b) -> RealEnclosure {
    return size_of(exactly(a) + EnclosedComplex{-RealEnclosure{b.real()}, -RealEnclosure{b.imag()}});
}

// Approximate zeros by the iteration of Aberth and Ehrlich. Nothing depends on their accuracy but the radii.
auto approximate_zeros(std::span<const Complex> c) -> std::vector<Complex> {
    const std::size_t n = c.size() - 1;
    // On circles with the radii of the Newton polygon of the |c_k|, so that zeros of very different sizes start well.
    std::vector<std::size_t> corners;
    const auto height = [&](std::size_t k) { return std::log(std::abs(c[k])); };
    const auto slope = [&](std::size_t i, std::size_t j) {
        return (height(j) - height(i)) / (static_cast<double>(j) - static_cast<double>(i));
    };
    for (std::size_t k = 0; k <= n; ++k) {
        if (c[k] == Complex{}) {
            continue;
        }
        while (corners.size() >= 2 && slope(*std::prev(corners.end(), 2), corners.back()) <= slope(corners.back(), k)) {
            corners.pop_back();
        }
        corners.push_back(k);
    }
    std::vector<Complex> z(corners.front(), Complex{});
    for (const auto [i, j] : corners | std::views::adjacent<2>) {
        const double radius = std::exp(-slope(i, j));
        const double count = static_cast<double>(j - i);
        for (std::size_t k = 0; k < j - i; ++k) {
            z.push_back(std::polar(radius, 2.0 * std::numbers::pi * static_cast<double>(k) / count + 0.7 + static_cast<double>(i)));
        }
    }
    for (int step = 0; step < 200; ++step) {
        double change = 0.0;
        for (std::size_t i = corners.front(); i < n; ++i) {
            // Horner's rule in z, or in 1/z where |z| > 1, which cannot overflow then.
            const bool outside = std::abs(z[i]) > 1.0;
            const Complex x = outside ? 1.0 / z[i] : z[i];
            Complex p{};
            Complex d{};
            const auto horner = [&](Complex coefficient) {
                d = d * x + p;
                p = p * x + coefficient;
            };
            if (outside) {
                std::ranges::for_each(c, horner);
            } else {
                std::ranges::for_each(c | std::views::reverse, horner);
            }
            // p'/p in z: of z^n q(1/z) it is (n - x q'/q) x.
            const Complex log_slope = outside ? (static_cast<double>(n) - x * d / p) * x : d / p;
            Complex others{};
            for (std::size_t k = 0; k < n; ++k) {
                if (k != i && z[k] != z[i]) {
                    others += 1.0 / (z[i] - z[k]);
                }
            }
            const Complex delta = 1.0 / (log_slope - others);
            if (p == Complex{} || !std::isfinite(std::abs(delta))) {
                continue;
            }
            z[i] -= delta;
            change = std::max(change, std::abs(delta) / std::abs(z[i]));
        }
        if (change < 1e-15) {
            break;
        }
    }
    return z;
}

// Two discs in the smallest disc around both.
auto around(const RootDisc& a, const RootDisc& b) -> RootDisc {
    const double apart = distance(a.centre, b.centre).upper();
    if (apart + b.radius <= a.radius) {
        return {a.centre, a.radius, a.count + b.count};
    }
    if (apart + a.radius <= b.radius) {
        return {b.centre, b.radius, a.count + b.count};
    }
    const double radius = 0.5 * (apart + a.radius + b.radius);
    const Complex centre = a.centre + (b.centre - a.centre) * ((radius - a.radius) / apart);
    // The centre is rounded: take the radius that covers both from where it is.
    const auto reach = [&](const RootDisc& disc) { return (distance(centre, disc.centre) + disc.radius).upper(); };
    return {centre, std::max(reach(a), reach(b)), a.count + b.count};
}

}  // namespace

auto polynomial_root_discs(std::span<const Complex> coefficients) -> Result<std::vector<RootDisc>> {
    auto c = coefficients;
    while (!c.empty() && c.back() == Complex{}) {
        c = c.first(c.size() - 1);
    }
    if (c.empty() || c.size() > kMostDegree + 1 ||
        !std::ranges::all_of(c, [](Complex z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); })) {
        return make_error<std::vector<RootDisc>>(MathError::domain_error);
    }
    const std::size_t n = c.size() - 1;
    if (n == 0) {
        return std::vector<RootDisc>{};
    }
    // A zero at 0 is exact, with its multiplicity.
    const auto at_zero = static_cast<std::size_t>(std::ranges::find_if(c, [](Complex z) { return z != Complex{}; }) - c.begin());
    c = c.subspan(at_zero);
    std::vector<RootDisc> discs;
    if (at_zero > 0) {
        discs.push_back({{}, 0.0, at_zero});
    }
    const std::size_t degree = c.size() - 1;
    auto z = degree > 0 ? approximate_zeros(c) : std::vector<Complex>{};
    if (!std::ranges::all_of(z, [](Complex z_i) { return std::isfinite(std::abs(z_i)); })) {
        return make_error<std::vector<RootDisc>>(MathError::overflow);
    }
    // Smith: the zeros lie in the union of the discs around any distinct z_i with the radii
    // n |p(z_i)| / |c_n prod (z_i - z_k)|, and a union of m discs that meets no other holds m of them.
    for (std::size_t i = 0; i < z.size(); ++i) {
        while (std::ranges::count(z, z[i]) > 1) {
            z[i] += Complex{std::max(std::abs(z[i]) * 1e-13, 1e-300), 0.0};
        }
    }
    for (const Complex& z_i : z) {
        EnclosedComplex p{};
        for (const Complex& c_k : c | std::views::reverse) {
            p = p * exactly(z_i) + exactly(c_k);
        }
        // One factor at a time, in an order that keeps the product in range.
        RealEnclosure radius = RealEnclosure{static_cast<double>(degree)} * size_of(p) / size_of(exactly(c.back()));
        for (const Complex& z_k : z) {
            if (z_k != z_i) {
                radius = radius / distance(z_i, z_k);
            }
        }
        if (!std::isfinite(radius.upper())) {
            return make_error<std::vector<RootDisc>>(MathError::overflow);
        }
        discs.push_back({z_i, radius.upper(), 1});
    }
    // Discs that meet are united, until none do.
    std::vector<RootDisc> apart;
    for (RootDisc disc : discs) {
        const auto meets = [&](const RootDisc& other) {
            return !(distance(disc.centre, other.centre).lower() > (RealEnclosure{disc.radius} + other.radius).upper());
        };
        for (auto it = std::ranges::find_if(apart, meets); it != apart.end(); it = std::ranges::find_if(apart, meets)) {
            disc = around(disc, *it);
            apart.erase(it);
        }
        apart.push_back(disc);
    }
    if (!std::ranges::all_of(apart, [](const RootDisc& d) { return std::isfinite(d.radius); })) {
        return make_error<std::vector<RootDisc>>(MathError::overflow);
    }
    std::ranges::sort(apart, {}, [](const RootDisc& d) { return std::pair{d.centre.real(), d.centre.imag()}; });
    return apart;
}

}  // namespace nimblecas
