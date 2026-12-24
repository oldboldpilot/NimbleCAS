// Fuzz tests for nimblecas.robust_control (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed. The plants have 1 to 3 states, two inputs w, one control, two outputs z and one
// measurement, with entries that are quarters.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_matrix;
import nimblecas.linear_systems;
import nimblecas.robust_control;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::design;
using fuzz::Verdict;

namespace {

using Complex = std::complex<double>;
using Blocks = std::vector<UncertaintyBlock>;
constexpr double kInf = std::numeric_limits<double>::infinity();

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto size(std::size_t lo, std::size_t hi) -> std::size_t { return lo + below(hi - lo + 1); }
    auto quarters() -> double { return (static_cast<double>(below(17)) - 8.0) / 4.0; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    auto number() -> Complex {
        const double re = between(-1, 1);
        return {re, between(-1, 1)};
    }
    std::mt19937_64 engine;
};

auto quarters(Random& r, std::size_t rows, std::size_t cols) -> RealMatrix {
    RealMatrix m(rows, cols);
    std::ranges::generate(m.entries(), [&] { return r.quarters(); });
    return m;
}
auto numbers(Random& r, std::size_t rows, std::size_t cols) -> DenseMatrix {
    DenseMatrix m(rows, cols);
    std::ranges::generate(m.entries(), [&] { return r.number(); });
    return m;
}
auto system_of(RealMatrix a, RealMatrix b, RealMatrix c, RealMatrix d, double dt) -> Result<lti::StateSpace> {
    return lti::make_state_space(std::move(a), std::move(b), std::move(c), std::move(d), dt);
}
// A random system with its poles moved into the region of stability.
auto stable(Random& r, std::size_t n, std::size_t inputs, std::size_t outputs, double dt) -> Result<lti::StateSpace> {
    const double margin = r.between(0.05, 1.0);
    RealMatrix a = quarters(r, n, n);
    RealMatrix b = quarters(r, n, inputs);
    RealMatrix c = quarters(r, outputs, n);
    RealMatrix d = quarters(r, outputs, inputs);
    return lti::eigenvalues(a).and_then([&](const std::vector<Complex>& all) {
        const double right = std::ranges::max(all | std::views::transform([](Complex z) { return z.real(); }));
        const double radius = std::ranges::max(all | std::views::transform([](Complex z) { return std::abs(z); }));
        if (dt > 0.0) {
            std::ranges::transform(a.entries(), a.entries().begin(), [&](double v) { return v / (radius + margin); });
        }
        for (std::size_t i = 0; i < n && dt == 0.0; ++i) {
            a(i, i) -= right + margin;
        }
        return system_of(a, b, c, d, dt);
    });
}

auto random_plant(Random& r, bool removable) -> Result<ControlledPlant> {
    const std::size_t n = r.size(1, 3);
    const double dt = r.below(2) == 0 ? 0.0 : 0.5;
    RealMatrix a = quarters(r, n, n);
    RealMatrix b = quarters(r, n, 3);
    RealMatrix c = quarters(r, 3, n);
    RealMatrix d = quarters(r, 3, 3);
    if (removable && dt == 0.0) {
        // D11 = D12 g D21, which a constant feedback takes away.
        const double g = r.quarters();
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                d(i, j) = g * d.at(i, 2) * d.at(2, j);
            }
        }
    }
    return system_of(a, b, c, d, dt).transform([](const lti::StateSpace& s) { return ControlledPlant{.system = s}; });
}

auto message(MathError e) -> Verdict { return std::format("an error: {}", to_string_view(e)); }
// The verdict of a railway; `skipped` errors are cases that have no answer.
auto verdict(const Result<Verdict>& r, std::initializer_list<MathError> skipped = {MathError::domain_error}) -> Verdict {
    return r.or_else([&](MathError e) -> Result<Verdict> { return std::ranges::find(skipped, e) != skipped.end() ? fuzz::pass() : message(e); }).value_or(fuzz::pass());
}
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }

// --- Synthesis ------------------------------------------------------------------------------

// The closed loop has the response P11 + P12 K (1 - P22 K)^-1 P21 at any frequency.
auto loop_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto plant = random_plant(r, false);
    const double omega = r.between(0.0, 5.0);
    const std::size_t order = r.size(1, 2);
    return verdict(plant.and_then([&](const ControlledPlant& p) {
        RealMatrix a = quarters(r, order, order);
        RealMatrix b = quarters(r, order, 1);
        RealMatrix c = quarters(r, 1, order);
        return system_of(a, b, c, quarters(r, 1, 1), p.system.dt).and_then([&](const lti::StateSpace& k) {
            return close_loop(p, k).and_then([&](const lti::StateSpace& closed) {
                return zip_results(lti::frequency_response(p.system, omega), lti::frequency_response(k, omega), lti::frequency_response(closed, omega))
                    .transform(unpacked([&](const std::vector<Complex>& g, const std::vector<Complex>& f, const std::vector<Complex>& have) -> Verdict {
                        const DenseMatrix all(3, 3, g);
                        const DenseMatrix loop(2, 2, have);
                        const Complex through = f.front() / (1.0 - all.at(2, 2) * f.front());
                        const double size = 1.0 + std::abs(through);
                        double scale = 1.0;
                        double miss = 0.0;
                        for (std::size_t i = 0; i < 2; ++i) {
                            for (std::size_t j = 0; j < 2; ++j) {
                                const Complex want = all.at(i, j) + all.at(i, 2) * through * all.at(2, j);
                                scale = std::max(scale, std::abs(want) + size * std::abs(all.at(i, 2)) * std::abs(all.at(2, j)));
                                miss = std::max(miss, std::abs(want - loop.at(i, j)));
                            }
                        }
                        // Close to a pole or to 1 = P22 K the last digits go.
                        return holds(miss <= 1e-6 * scale * size, std::format("the loops differ by {} of {}", miss, scale));
                    }));
            });
        });
    }), {MathError::domain_error, MathError::division_by_zero});
}

// The controller with its matrices changed a little.
auto nudged(Random& r, const lti::StateSpace& k, double by) -> lti::StateSpace {
    lti::StateSpace out = k;
    for (RealMatrix& m : std::array{std::ref(out.a), std::ref(out.b), std::ref(out.c)}) {
        std::ranges::transform(m.entries(), m.entries().begin(), [&](double v) { return v * (1.0 + by * r.between(-1, 1)); });
    }
    return out;
}

// No controller near the one given has a smaller H2 norm, and the closed loop has the norm stated.
auto h2_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto plant = random_plant(r, true);
    const auto norm_with = [](const ControlledPlant& p, const lti::StateSpace& k) {
        return close_loop(p, k).and_then([](lti::StateSpace s) {
            // A direct term that rounding leaves in continuous time.
            const double left = std::ranges::max(s.d.entries() | std::views::transform([](double v) { return std::abs(v); }));
            s.d = s.dt > 0.0 || left > 1e-9 ? s.d : RealMatrix(s.d.rows(), s.d.cols());
            return lti::h2_norm(s);
        });
    };
    return verdict(plant.and_then([&](const ControlledPlant& p) {
        return h2_controller(p).and_then([&](const ControllerDesign& best) {
            return norm_with(p, best.controller).transform([&](double own) -> Verdict {
                if (!(std::abs(own - best.norm) <= 1e-6 * (1.0 + best.norm))) {
                    return std::format("the closed loop has the norm {}, not {}", own, best.norm);
                }
                for (const double by : {1e-3, 1e-2, 0.1}) {
                    const double other = norm_with(p, nudged(r, best.controller, by)).value_or(kInf);
                    if (other < best.norm * (1.0 - 1e-7) - 1e-9) {
                        return std::format("a controller has the norm {}, less than {}", other, best.norm);
                    }
                }
                return fuzz::pass();
            });
        });
    }), {MathError::domain_error, MathError::not_converged});
}

// The least level: a controller below it does not exist, that is hinf_controller_at refuses and neither the
// best H2 controller nor a neighbour of the central one has a smaller norm.
auto hinf_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto plant = random_plant(r, true);
    return verdict(plant.and_then([&](const ControlledPlant& p) {
        const auto norm_with = [&](const lti::StateSpace& k) {
            return close_loop(p, k).and_then([](const lti::StateSpace& s) { return lti::hinf_norm(s); }).transform([](const lti::HinfNorm& h) { return h.norm; }).value_or(kInf);
        };
        return hinf_controller(p, 1e-6).transform([&](const ControllerDesign& best) -> Verdict {
            const double own = norm_with(best.controller);
            if (!(own <= best.level * (1.0 + 1e-5) + 1e-9) || !(std::abs(own - best.norm) <= 1e-5 * (1.0 + own))) {
                return std::format("norm {} stated as {}, level {}", own, best.norm, best.level);
            }
            const double least = best.level * (1.0 - 1e-4) - 1e-9;
            if (least > 0.0 && hinf_controller_at(p, best.level * 0.99).has_value()) {
                return std::format("a controller below the least level {}", best.level);
            }
            const double quadratic = h2_controller(p).transform([&](const ControllerDesign& d) { return norm_with(d.controller); }).value_or(kInf);
            const double near = norm_with(nudged(r, best.controller, 0.05));
            return holds(quadratic >= least && near >= least, std::format("norms {} and {} below the least level {}", quadratic, near, best.level));
        });
    }), {MathError::domain_error, MathError::not_converged});
}

// With a level above the least one there is a controller, and its norm is below the level.
auto level_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto plant = random_plant(r, false);
    const double factor = r.between(1.05, 5.0);
    return verdict(plant.and_then([&](const ControlledPlant& p) {
        return hinf_controller(p, 1e-3).transform([&](const ControllerDesign& best) -> Verdict {
            const double level = best.level * factor;
            return hinf_controller_at(p, level).transform([&](const ControllerDesign& d) { return holds(d.norm < level && d.level == level, std::format("norm {} at the level {}", d.norm, level)); })
                .or_else([&](MathError) -> Result<Verdict> { return Verdict{std::format("nothing at the level {} but at {}", level, best.level)}; })
                .value_or(fuzz::pass());
        });
    }), {MathError::domain_error, MathError::not_converged});
}

// --- mu ------------------------------------------------------------------------------------------

auto random_blocks(Random& r, std::size_t rows, bool with_real) -> Blocks {
    Blocks out;
    std::size_t left = rows;
    while (left > 0) {
        const std::size_t size = r.size(1, left);
        const auto kind = with_real ? r.below(3) : 1 + r.below(2);
        out.push_back({.kind = kind == 0 ? Uncertainty::real_repeated : kind == 1 ? Uncertainty::complex_repeated : Uncertainty::full, .size = size});
        left -= size;
    }
    return out;
}
// The largest and the smallest one, through the real matrix of twice the size.
auto singular_values(const DenseMatrix& a) -> std::pair<double, double> {
    const std::size_t n = a.rows();
    RealMatrix e(2 * n, 2 * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            e(i, j) = e(n + i, n + j) = a.at(i, j).real();
            e(n + i, j) = a.at(i, j).imag();
            e(i, n + j) = -a.at(i, j).imag();
        }
    }
    return lti::thin_svd(e).transform([](const lti::SingularValues& v) { return std::pair{v.s.front(), v.s.back()}; }).value_or(std::pair{kInf, kInf});
}
auto largest_gain(const DenseMatrix& m) -> double { return singular_values(m).first; }

// Bounds in order, below the largest singular value; a factor of modulus 1 or a real one comes out.
auto mu_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    const DenseMatrix m = numbers(r, n, n);
    const Blocks blocks = random_blocks(r, n, true);
    const double factor = r.between(-3, 3);
    DenseMatrix scaled = m;
    std::ranges::transform(m.entries(), scaled.entries().begin(), [&](Complex z) { return factor * z; });
    return verdict(zip_results(mu(m, blocks), mu(scaled, blocks)).transform(unpacked([&](const MuResult& a, const MuResult& b) -> Verdict {
        const double gain = largest_gain(m);
        if (!(a.lower <= a.upper * (1.0 + 1e-9) && a.upper <= gain * (1.0 + 1e-6))) {
            return std::format("bounds {} and {} with the largest singular value {}", a.lower, a.upper, gain);
        }
        if (!(std::abs(b.upper - std::abs(factor) * a.upper) <= 1e-4 * (1.0 + gain))) {
            return std::format("the upper bound {} times {} against {}", a.upper, factor, b.upper);
        }
        // 1 - m delta has a kernel, and delta the size 1 / lower.
        if (a.lower > 0.0) {
            const double size = singular_values(a.perturbation).first;
            const double least = singular_values(DenseMatrix::identity(n).plus(m.times(a.perturbation), -1.0)).second;
            if (!(std::abs(size * a.lower - 1.0) <= 1e-9) || !(least <= 1e-8 * (1.0 + gain * size))) {
                return std::format("a perturbation of the size {} for {} leaves {}", size, a.lower, least);
            }
        }
        return fuzz::pass();
    })), {});
}

// m = u v*: 1 - m delta is singular when the sum of v_b* delta_b u_b over the blocks b is 1, so mu is the sum
// of |u_b| |v_b| over the full blocks and of |v_b* u_b| over the repeated numbers.
auto dyad_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 5);
    const DenseMatrix u = numbers(r, n, 1);
    const DenseMatrix v = numbers(r, n, 1);
    const Blocks blocks = random_blocks(r, n, false);
    double want = 0.0;
    std::size_t at = 0;
    for (const UncertaintyBlock& b : blocks) {
        double uu = 0.0;
        double vv = 0.0;
        Complex vu;
        for (std::size_t i = at; i < at + b.size; ++i) {
            uu += std::norm(u.at(i, 0));
            vv += std::norm(v.at(i, 0));
            vu += std::conj(v.at(i, 0)) * u.at(i, 0);
        }
        want += b.kind == Uncertainty::full ? std::sqrt(uu * vv) : std::abs(vu);
        at += b.size;
    }
    DenseMatrix m(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m(i, j) = u.at(i, 0) * std::conj(v.at(j, 0));
        }
    }
    const bool numbers_repeated = std::ranges::any_of(blocks, [](const UncertaintyBlock& b) { return b.kind == Uncertainty::complex_repeated && b.size > 1; });
    return verdict(mu(m, blocks).transform([&](const MuResult& have) {
        return holds(have.lower <= want * (1.0 + 1e-9) && have.upper >= want * (1.0 - 1e-9) && (numbers_repeated || have.upper <= want + 1e-4 * (1.0 + want)),
                     std::format("bounds {} and {} for {}", have.lower, have.upper, want));
    }), {});
}

// A diagonal m with numbers on the diagonal of delta: the largest entry, and of those with a real number
// the largest that is real.
auto diagonal_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 4);
    DenseMatrix m(n, n);
    Blocks blocks;
    double want = 0.0;
    double most = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        const bool real = r.below(2) == 0;
        const bool on_axis = r.below(2) == 0;
        const Complex z = on_axis ? Complex{r.between(-2, 2), 0.0} : Complex{r.between(-2, 2), r.between(0.1, 2)};
        m(i, i) = z;
        blocks.push_back({.kind = real ? Uncertainty::real_repeated : Uncertainty::complex_repeated, .size = 1});
        want = std::max(want, !real || on_axis ? std::abs(z) : 0.0);
        most = std::max(most, std::abs(z));
    }
    return verdict(mu(m, blocks).transform([&](const MuResult& have) {
        return holds(std::abs(have.upper - want) <= 1e-4 * (1.0 + most) && std::abs(have.lower - want) <= 1e-6 * (1.0 + most), std::format("bounds {} and {} for {}", have.lower, have.upper, want));
    }), {});
}

// Over a range: with one full block the H-infinity norm, and mu at any frequency is below the upper bound.
auto range_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.size(1, 3);
    const std::size_t rows = r.size(1, 3);
    const double dt = r.below(2) == 0 ? 0.0 : 0.5;
    const auto system = stable(r, n, rows, rows, dt);
    const Blocks one{{.kind = Uncertainty::full, .size = rows}};
    const Blocks blocks = random_blocks(r, rows, true);
    const double high = dt > 0.0 ? std::numbers::pi / dt : kInf;
    const double low = r.below(2) == 0 ? 0.0 : r.between(0.0, 2.0);
    return verdict(system.and_then([&](const lti::StateSpace& s) {
        const auto whole = zip_results(mu_over_range(s, one, 0.0, high, 0.01), lti::hinf_norm(s)).transform(unpacked([](const MuPeak& p, const lti::HinfNorm& h) {
            return holds(p.lower <= h.norm * (1.0 + 1e-6) && p.upper >= h.norm * (1.0 - 1e-6) && p.upper <= h.norm * (1.0 + 0.011), std::format("a norm {} between {} and {}", h.norm, p.lower, p.upper));
        }));
        return zip_results(whole, mu_over_range(s, blocks, low, high, 0.05)).and_then(unpacked([&](const Verdict& before, const MuPeak& p) {
            const double omega = std::min(high, low + std::pow(10.0, r.between(-2, 2)));
            return lti::frequency_response(s, omega).and_then([&](const std::vector<Complex>& g) { return mu(DenseMatrix(rows, rows, g), blocks); }).transform([&](const MuResult& here) -> Verdict {
                return before ? before : holds(here.lower <= p.upper * (1.0 + 1e-9) && p.lower <= p.upper * (1.0 + 1e-9) && p.frequency >= low && p.frequency <= high,
                                               std::format("{} at {} above the bound {} (lower one {} at {})", here.lower, omega, p.upper, p.lower, p.frequency));
            });
        }));
    }), {MathError::not_converged});
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.robust_control", 60)
        .function("close_loop", loop_law, seed)
        .function("h2_controller", h2_law, seed)
        .function("hinf_controller", hinf_law, seed)
        .function("hinf_controller_at", level_law, seed)
        .function("mu", mu_law, seed)
        .law("mu of a product of two vectors", dyad_law, seed)
        .law("mu of a diagonal matrix", diagonal_law, seed)
        .function("mu_over_range", range_law, seed)
        .run();
}
