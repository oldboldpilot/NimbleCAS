// Fuzz tests for nimblecas.gpu (Code Policy Rule 76): the device against the CPU.
// @author Olumuyiwa Oluwasanmi
//
// Built and run only with -DNIMBLECAS_CUDA=ON on a machine with a CUDA device.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.gpu;
import nimblecas.control;
import nimblecas.fft;
import nimblecas.futures;
import nimblecas.krylov;
import nimblecas.krylov.iteration;
import nimblecas.logic_index;
import nimblecas.optstrat;
import nimblecas.pricing;
import nimblecas.qmc;
import nimblecas.ratpoly;
import nimblecas.sde;
import nimblecas.search;
import nimblecas.special;
import nimblecas.wavelets;

using namespace nimblecas;

namespace {

using fuzz::Domain;
using fuzz::pass;
using fuzz::skip;
using fuzz::Source;
using fuzz::Verdict;
using Vector = std::vector<double>;

auto whole(int lo, int hi) -> Domain<int> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}

auto uniform(Source& s, double lo, double hi) -> double { return std::lerp(lo, hi, s.unit()); }

auto uniform_vector(Source& s, std::size_t n, double lo, double hi) -> Vector {
    Vector v(n);
    std::ranges::generate(v, [&] { return uniform(s, lo, hi); });
    return v;
}

auto near(double device, double cpu, double tolerance) -> bool {
    return device == cpu || std::abs(device - cpu) <= tolerance ||
           (std::isnan(device) && std::isnan(cpu));
}

// Element by element, each within its own bound.
auto same(const Vector& device, const Vector& cpu, auto tolerance) -> Verdict {
    if (device.size() != cpu.size()) {
        return std::format("{} values on the device, {} on the CPU", device.size(), cpu.size());
    }
    for (std::size_t i = 0; i < cpu.size(); ++i) {
        if (!near(device[i], cpu[i], tolerance(i))) {
            return std::format("element {}: {:.17g} on the device, {:.17g} on the CPU", i,
                               device[i], cpu[i]);
        }
    }
    return pass();
}
auto same(const Vector& device, const Vector& cpu, double tolerance) -> Verdict {
    return same(device, cpu, [tolerance](std::size_t) { return tolerance; });
}

template <class T>
auto failed(const Result<T>& r) -> Verdict {
    return std::format("the device call failed with error {}", static_cast<int>(r.error()));
}

// Both refuse for the same reason; nothing if at least one of them has a value.
template <class T, class U>
auto refusals(const Result<T>& device, const Result<U>& cpu) -> std::optional<Verdict> {
    if (device && cpu) {
        return std::nullopt;
    }
    if (!device && !cpu && device.error() == cpu.error()) {
        return Verdict{pass()};
    }
    return Verdict{std::format("device {}, CPU {}",
                               device ? -1 : static_cast<int>(device.error()),
                               cpu ? -1 : static_cast<int>(cpu.error()))};
}

// --- Regular numeric kernels --------------------------------------------------

// Horner's rule is within 2n eps of the exact value, relative to the sum of |c_k x^k|.
auto horner(const Vector& c, double x) -> double {
    return std::ranges::fold_right(c, 0.0, [x](double ck, double acc) { return acc * x + ck; });
}
auto horner_bound(const Vector& c, double x) -> double {
    const double size = std::ranges::fold_right(
        c, 0.0, [x](double ck, double acc) { return acc * std::abs(x) + std::abs(ck); });
    return 1e-15 * static_cast<double>(c.size() + 1) * size;
}
auto poly_eval(const Vector& c, const Vector& x) -> Verdict {
    const auto device = gpu::poly_eval(c, x);
    Vector cpu(x.size());
    std::ranges::transform(x, cpu.begin(), [&](double t) { return horner(c, t); });
    return device ? same(*device, cpu, [&](std::size_t i) { return horner_bound(c, x[i]); })
                  : failed(device);
}
auto qmc_poly_integrate(const Vector& c, const Vector& x) -> Verdict {
    const auto device = gpu::qmc_poly_integrate(c, x);
    double sum = 0.0;
    double bound = 0.0;
    for (const double t : x) {
        sum += horner(c, t);
        bound += 300.0 * horner_bound(c, t);
    }
    const auto n = static_cast<double>(x.size());
    return device ? same({*device}, {sum / n}, bound / n) : failed(device);
}

auto index_probe_batch(const std::vector<std::int64_t>& clauses,
                       const std::vector<std::int64_t>& goals) -> Verdict {
    const std::vector<std::uint64_t> c(clauses.begin(), clauses.end());
    const std::vector<std::uint64_t> g(goals.begin(), goals.end());
    std::vector<std::uint64_t> cpu(g.size() * logic_index::probe_row_words(c.size()));
    const auto device = gpu::index_probe_batch(c, g);
    if (!logic_index::index_probe_batch(c, g, cpu) || !device) {
        return "a probe failed";
    }
    return *device == cpu ? pass() : "the masks differ";
}

struct Offsets {
    std::vector<int> flat;
    std::vector<int> offsets{0};
    auto add(const std::string& word) -> void {
        flat.insert(flat.end(), word.begin(), word.end());
        offsets.push_back(static_cast<int>(flat.size()));
    }
};
auto words(std::size_t longest) -> Domain<std::string> {
    return {.draw = [longest](Source& s) {
        std::string word(s.below(longest + 1), 'a');
        std::ranges::generate(word, [&] { return static_cast<char>('a' + s.below(3)); });
        return word;
    }};
}
auto edit_distance_batch(const std::vector<std::string>& a, const std::vector<std::string>& b)
    -> Verdict {
    Offsets fa;
    Offsets fb;
    std::vector<std::int64_t> cpu;
    for (const auto& [u, v] : std::views::zip(a, b)) {
        fa.add(u);
        fb.add(v);
        cpu.push_back(edit_distance(u, v).value_or(-1));
    }
    const auto device = gpu::edit_distance_batch(fa.flat, fa.offsets, fb.flat, fb.offsets);
    if (!device) {
        return failed(device);
    }
    return std::ranges::equal(*device, cpu) ? pass() : "the distances differ";
}

// Any row offsets and neighbours near the valid range; most graphs are valid.
struct Graph {
    std::vector<int> rows;
    std::vector<int> cols;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}", fuzz::show(rows), fuzz::show(cols));
    }
    [[nodiscard]] auto valid() const -> bool {
        const auto n = static_cast<int>(rows.size()) - 1;
        return rows.front() >= 0 && std::ranges::is_sorted(rows) &&
               rows.back() <= static_cast<int>(cols.size()) &&
               std::ranges::all_of(cols, [n](int c) { return c >= 0 && c < n; });
    }
};
auto graphs() -> Domain<Graph> {
    return {.draw = [](Source& s) {
        const auto n = 1 + s.below(300);
        const auto degree = 1 + s.below(4);
        Graph g{.rows = {0}, .cols = {}};
        for (std::uint64_t v = 0; v < n; ++v) {
            for (auto e = s.below(degree + 1); e > 0; --e) {
                // Mostly the next vertices, so that the paths are long.
                const auto w = s.chance(0.9) ? std::min(v + 1 + s.below(3), n - 1) : s.below(n);
                g.cols.push_back(static_cast<int>(w));
            }
            g.rows.push_back(static_cast<int>(g.cols.size()));
        }
        if (s.chance(0.2)) {
            auto& broken = g.cols.empty() || s.chance(0.5) ? g.rows : g.cols;
            broken[s.below(broken.size())] += static_cast<int>(s.below(2 * n + 3)) - 1 -
                                              static_cast<int>(n);
        }
        return g;
    }};
}
auto bfs_distances(const Graph& g, int source) -> Verdict {
    const auto device = gpu::bfs(g.rows, g.cols, source);
    if (!g.valid()) {
        return !device && device == std::unexpected(MathError::gpu_error) ? pass()
                                                                 : "a malformed graph is accepted";
    }
    const std::size_t n = g.rows.size() - 1;
    std::vector<int> cpu(n, -1);
    std::queue<std::size_t> open;
    if (source >= 0 && static_cast<std::size_t>(source) < n) {
        cpu.at(source) = 0;
        open.push(source);
    }
    for (; !open.empty(); open.pop()) {
        const std::size_t v = open.front();
        const auto begin = static_cast<std::size_t>(g.rows[v]);
        const auto end = static_cast<std::size_t>(g.rows.at(v + 1));
        for (const int w : std::span{g.cols}.subspan(begin, end - begin)) {
            const auto next = static_cast<std::size_t>(w);
            if (cpu[next] < 0) {
                cpu[next] = cpu[v] + 1;
                open.push(next);
            }
        }
    }
    if (!device) {
        return failed(device);
    }
    return *device == cpu ? pass() : "the distances differ";
}

auto count_queens(unsigned full, unsigned columns, unsigned left, unsigned right) -> std::uint64_t {
    if (columns == full) {
        return 1;
    }
    std::uint64_t count = 0;
    for (unsigned open = full & ~(columns | left | right); open != 0; open &= open - 1) {
        const unsigned queen = open & (~open + 1);
        count += count_queens(full, columns | queen, (left | queen) << 1, (right | queen) >> 1);
    }
    return count;
}
auto nqueens_count(int n) -> Verdict {
    const auto device = gpu::nqueens_count(n);
    if (n > 31) {
        return device ? "a board of more than 31 columns is accepted" : pass();
    }
    const std::uint64_t cpu = n > 0 ? count_queens((1U << n) - 1U, 0, 0, 0) : 0;
    return device && *device == cpu ? pass() : std::format("the CPU counts {}", cpu);
}

// --- Batches of blocks --------------------------------------------------------

struct Blocks {
    Vector data;
    int batch;
    int length;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}, {}", fuzz::show(data), batch, length);
    }
    [[nodiscard]] auto block(std::size_t b) const -> std::span<const double> {
        const auto n = static_cast<std::size_t>(length);
        return std::span{data}.subspan(b * n, n);
    }
};
// `batch` blocks of n doubles, n from `lengths`; sometimes the size does not fit the shape.
auto blocks(Domain<int> lengths) -> Domain<Blocks> {
    return {.draw = [lengths](Source& s) {
        const int batch = 1 + static_cast<int>(s.below(9));
        const int length = lengths.draw(s);
        auto size = static_cast<std::size_t>(batch) * static_cast<std::size_t>(length);
        size += s.chance(0.05) ? 1 : 0;
        return Blocks{uniform_vector(s, size, -10.0, 10.0), batch, length};
    }};
}
auto fits(const Blocks& x) -> bool {
    return x.data.size() ==
           static_cast<std::size_t>(x.batch) * static_cast<std::size_t>(x.length);
}
// `transform` of each block, one after the other.
auto by_block(const Blocks& x, auto transform) -> Result<Vector> {
    if (!fits(x)) {
        return make_error<Vector>(MathError::domain_error);
    }
    Vector out;
    for (std::size_t b = 0; b < static_cast<std::size_t>(x.batch); ++b) {
        const auto block = transform(x.block(b));
        if (!block) {
            return make_error<Vector>(block.error());
        }
        out.insert(out.end(), block->begin(), block->end());
    }
    return out;
}
auto compare(const Result<Vector>& device, const Result<Vector>& cpu, double tolerance)
    -> Verdict {
    if (const auto verdict = refusals(device, cpu)) {
        return *verdict;
    }
    return same(*device, *cpu, tolerance);
}

auto approx_then_detail(const auto& level) -> Result<Vector> {
    if (!level) {
        return make_error<Vector>(level.error());
    }
    Vector out = level->approx;
    out.insert(out.end(), level->detail.begin(), level->detail.end());
    return out;
}
auto haar_dwt_batch(const Blocks& x) -> Verdict {
    const auto cpu = by_block(x, [](std::span<const double> block) -> Result<Vector> {
        if (block.size() % 2 != 0) {
            return make_error<Vector>(MathError::domain_error);
        }
        const std::size_t half = block.size() / 2;
        Vector out(block.size());
        for (std::size_t i = 0; i < half; ++i) {
            const auto pair = block.subspan(2 * i, 2);
            out[i] = (pair.front() + pair.back()) / std::numbers::sqrt2;
            std::span{out}.subspan(half)[i] = (pair.front() - pair.back()) / std::numbers::sqrt2;
        }
        return out;
    });
    return compare(gpu::haar_dwt_batch(x.data, x.batch, x.length), cpu, 1e-14);
}
struct Bank {
    wavelets::Family family;
    int order;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("family {}, order {}", static_cast<int>(family), order);
    }
};
auto banks() -> Domain<Bank> {
    using enum wavelets::Family;
    return fuzz::mapped(whole(0, 29), [](int k) {
        return Bank{std::array{daubechies, symlet, coiflet}.at(k % 3), 1 + k / 3};
    });
}
auto dwt_batch(const Blocks& x, Bank bank) -> Verdict {
    const auto filters = wavelets::orthogonal_filters(bank.family, bank.order);
    if (!filters) {
        return skip();
    }
    const auto cpu = by_block(x, [&](std::span<const double> block) {
        return approx_then_detail(wavelets::dwt(block, *filters));
    });
    return compare(gpu::dwt_batch(x.data, x.batch, x.length, *filters), cpu, 1e-12);
}
auto swt_batch(const Blocks& x, Bank bank) -> Verdict {
    const auto filters = wavelets::orthogonal_filters(bank.family, bank.order);
    if (!filters) {
        return skip();
    }
    const auto cpu = by_block(x, [&](std::span<const double> block) {
        return approx_then_detail(wavelets::swt(block, *filters));
    });
    return compare(gpu::swt_batch(x.data, x.batch, x.length, *filters), cpu, 1e-12);
}

struct Signals {
    Vector data;
    int batch;
    int length;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}, {}", fuzz::show(data), batch, length);
    }
};
auto signals() -> Domain<Signals> {
    return {.draw = [](Source& s) {
        const int batch = 1 + static_cast<int>(s.below(4));
        const int length = 1 << s.below(9);
        const auto size = static_cast<std::size_t>(2 * batch * length);
        return Signals{uniform_vector(s, size, -1.0, 1.0), batch, length};
    }};
}
auto fft_batch(const Signals& x) -> Verdict {
    const auto device = gpu::fft_batch(x.data, x.batch, x.length);
    if (!device) {
        return failed(device);
    }
    const auto doubles = static_cast<std::size_t>(2 * x.length);
    Vector cpu;
    for (std::size_t b = 0; b < static_cast<std::size_t>(x.batch); ++b) {
        std::vector<std::complex<double>> signal;
        const auto block = std::span{x.data}.subspan(b * doubles, doubles);
        for (auto rest = block; !rest.empty(); rest = rest.subspan(2)) {
            signal.emplace_back(rest.front(), rest[1]);
        }
        const auto transformed = fft(signal);
        if (!transformed) {
            return "the CPU transform failed";
        }
        for (const auto& z : *transformed) {
            cpu.insert(cpu.end(), {z.real(), z.imag()});
        }
    }
    return same(*device, cpu, 1e-14 * static_cast<double>(doubles));
}

struct Products {
    Vector a;
    Vector b;
    std::array<int, 4> shape;  // batch, m, k, n
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}, {}", fuzz::show(a), fuzz::show(b), fuzz::show(shape));
    }
};
auto products() -> Domain<Products> {
    return {.draw = [](Source& s) {
        std::array<int, 4> shape{};
        std::ranges::generate(shape, [&] { return 1 + static_cast<int>(s.below(12)); });
        const auto [batch, m, k, n] = shape;
        return Products{uniform_vector(s, static_cast<std::size_t>(batch * m * k), -5.0, 5.0),
                        uniform_vector(s, static_cast<std::size_t>(batch * k * n), -5.0, 5.0),
                        shape};
    }};
}
auto batched_matmul(const Products& p) -> Verdict {
    const auto [batch, m, k, n] = p.shape;
    const auto device = gpu::batched_matmul(p.a, p.b, batch, m, k, n);
    if (!device) {
        return failed(device);
    }
    const std::mdspan a{p.a.data(), batch, m, k};
    const std::mdspan b{p.b.data(), batch, k, n};
    Vector cpu;
    for (int q = 0; q < batch; ++q) {
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) {
                double sum = 0.0;
                for (int l = 0; l < k; ++l) {
                    sum += a[q, i, l] * b[q, l, j];
                }
                cpu.push_back(sum);
            }
        }
    }
    return same(*device, cpu, 1e-12);
}

// --- Sparse solvers -----------------------------------------------------------

// Strictly diagonally dominant with margin 1, so |x - x*|_inf <= |b - A x|_inf.
struct System {
    std::vector<int> rows{0};
    std::vector<int> cols;
    Vector values;
    Vector b;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{}, {}, {}, {}", fuzz::show(rows), fuzz::show(cols),
                           fuzz::show(values), fuzz::show(b));
    }
};
auto systems(bool symmetric) -> Domain<System> {
    return {.draw = [symmetric](Source& s) {
        const std::size_t n = 1 + s.below(40);
        std::vector<std::map<int, double>> a(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (auto e = s.below(4); e > 0; --e) {
                const std::size_t j = s.below(n);
                if (j != i) {
                    const double v = uniform(s, -3.0, 3.0);
                    a[i][static_cast<int>(j)] = v;
                    if (symmetric) {
                        a[j][static_cast<int>(i)] = v;
                    }
                }
            }
        }
        System out;
        for (std::size_t i = 0; i < n; ++i) {
            double row = 1.0 + s.unit();
            for (const double v : a[i] | std::views::values) {
                row += std::abs(v);
            }
            a[i][static_cast<int>(i)] = row;
            for (const auto& [j, v] : a[i]) {
                out.cols.push_back(j);
                out.values.push_back(v);
            }
            out.rows.push_back(static_cast<int>(out.cols.size()));
        }
        out.b = s.chance(0.05) ? Vector(n) : uniform_vector(s, n, -100.0, 100.0);
        return out;
    }};
}
auto norm(const Vector& v) -> double {
    return std::sqrt(std::ranges::fold_left(v, 0.0, [](double s, double t) { return s + t * t; }));
}
// The device's residual is the one the CPU computes, it meets the tolerance, and the solution is
// that of the CPU solver to what both residuals allow.
auto solves(const System& s, const gpu::CgCsrResult& device, const Result<IterativeResult>& cpu)
    -> Verdict {
    constexpr double kTolerance = 1e-10;
    if (!device.converged || !cpu || !cpu->converged) {
        return std::format("converged: device {}, CPU {}", device.converged,
                           cpu && cpu->converged);
    }
    Vector product(s.b.size());
    csr_matvec(s.rows, s.cols, s.values, s.b.size())(device.x, product);
    Vector r(s.b.size());
    std::ranges::transform(s.b, product, r.begin(), std::minus{});
    const double rounding = 1e-13 * norm(s.b);
    const double allowed = kTolerance * norm(s.b) + rounding;
    if (norm(r) > allowed || !near(device.residual, norm(r), rounding)) {
        return std::format("residual {} (reported {}), allowed {}", norm(r), device.residual,
                           allowed);
    }
    return same(device.x, cpu->x, 2.0 * allowed);
}
auto on_cpu(const System& s, auto solver) -> Result<IterativeResult> {
    return solver(csr_matvec(s.rows, s.cols, s.values, s.b.size()), s.b);
}
auto cg_on_cpu(const System& s) -> Result<IterativeResult> {
    return on_cpu(s, [](const auto& a, const Vector& b) { return cg(a, b); });
}
auto cg_csr(const System& s) -> Verdict {
    const auto device = gpu::cg_csr(s.rows, s.cols, s.values, s.b);
    return device ? solves(s, *device, cg_on_cpu(s)) : failed(device);
}
auto bicgstab_csr(const System& s) -> Verdict {
    const auto device = gpu::bicgstab_csr(s.rows, s.cols, s.values, s.b);
    const auto cpu =
        on_cpu(s, [](const auto& a, const Vector& b) { return bicgstab(a, b); });
    return device ? solves(s, *device, cpu) : failed(device);
}
auto gmres_csr(const System& s, int restart) -> Verdict {
    const auto device = gpu::gmres_csr(s.rows, s.cols, s.values, s.b, 1000, 1e-10, restart);
    const auto cpu = on_cpu(s, [restart](const auto& a, const Vector& b) {
        return gmres(a, b, 1e-10, 1000, static_cast<std::size_t>(restart));
    });
    return device ? solves(s, *device, cpu) : failed(device);
}
auto batched_cg_csr(const std::vector<System>& batch) -> Verdict {
    std::vector<gpu::CsrSystem> views;
    for (const auto& s : batch) {
        views.push_back({s.rows, s.cols, s.values, s.b});
    }
    const auto device = gpu::batched_cg_csr(views);
    if (!device || device->size() != batch.size()) {
        return "the batch failed";
    }
    for (const auto& [s, solution] : std::views::zip(batch, *device)) {
        if (auto verdict = solves(s, solution, cg_on_cpu(s))) {
            return verdict;
        }
    }
    return pass();
}

// A right-hand side at the edge of the range of a double: its norm, taken as it stands, is 0 or
// infinite. Brought back to size, device and CPU solve it like any other.
auto extreme_right_sides(const System& s, double scale) -> Verdict {
    System far = s;
    for (double& v : far.b) {
        v *= scale;
    }
    const auto check = [&](const Result<gpu::CgCsrResult>& device,
                           const Result<IterativeResult>& cpu) -> Verdict {
        if (!device) {
            return failed(device);
        }
        if (!cpu) {
            return "the CPU refused what the device solved";
        }
        gpu::CgCsrResult near_device = *device;
        IterativeResult near_cpu = *cpu;
        for (double& v : near_device.x) {
            v /= scale;
        }
        for (double& v : near_cpu.x) {
            v /= scale;
        }
        near_device.residual /= scale;
        near_cpu.residual /= scale;
        return solves(s, near_device, near_cpu);
    };
    if (auto verdict = check(gpu::cg_csr(far.rows, far.cols, far.values, far.b), cg_on_cpu(far))) {
        return verdict;
    }
    const auto stabilised =
        on_cpu(far, [](const auto& a, const Vector& b) { return bicgstab(a, b); });
    if (auto verdict =
            check(gpu::bicgstab_csr(far.rows, far.cols, far.values, far.b), stabilised)) {
        return verdict;
    }
    const auto restarted =
        on_cpu(far, [](const auto& a, const Vector& b) { return gmres(a, b, 1e-10, 1000, 30); });
    if (auto verdict = check(gpu::gmres_csr(far.rows, far.cols, far.values, far.b), restarted)) {
        return verdict;
    }
    const std::vector<gpu::CsrSystem> views{{far.rows, far.cols, far.values, far.b}};
    const auto batch = gpu::batched_cg_csr(views);
    if (!batch || batch->size() != 1) {
        return "the batch failed";
    }
    return check(batch->front(), cg_on_cpu(far));
}

// --- Finance ------------------------------------------------------------------

struct Option : gpu::BsOption {
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}, {}, {}, {}}}", spot, strike, rate, dividend,
                           volatility, time, is_call);
    }
    [[nodiscard]] auto spec() const -> pricing::OptionSpec {
        return pricing::OptionSpec{}
            .with_spot(spot)
            .with_strike(strike)
            .with_rate(rate)
            .with_dividend(dividend)
            .with_volatility(volatility)
            .with_expiry(time)
            .with_type(is_call ? pricing::OptionType::call : pricing::OptionType::put);
    }
};
auto options() -> Domain<Option> {
    return {.draw = [](Source& s) {
        Option o;
        o.spot = uniform(s, 1.0, 200.0);
        o.strike = o.spot * uniform(s, 0.5, 2.0);
        o.rate = uniform(s, -0.05, 0.2);
        o.dividend = uniform(s, 0.0, 0.1);
        o.volatility = uniform(s, 0.05, 0.9);
        o.time = uniform(s, 0.05, 3.0);
        o.is_call = s.chance(0.5);
        return o;
    }};
}
auto portfolios(std::size_t largest) -> Domain<std::vector<Option>> {
    return fuzz::vectors_of(options(), 1, largest);
}
auto for_device(const std::vector<Option>& options) -> std::vector<gpu::BsOption> {
    return {options.begin(), options.end()};
}
// A batch result against the CPU's result for each option, both as lists of doubles.
auto compare_options(const std::vector<Option>& options, const auto& device, auto cpu_price,
                     auto fields, double relative) -> Verdict {
    if (!device || device->size() != options.size()) {
        return "the batch failed";
    }
    for (const auto& [option, value] : std::views::zip(options, *device)) {
        const auto cpu = cpu_price(option.spec());
        if (!cpu) {
            return "the CPU refuses an option that the device prices";
        }
        const Vector expected = fields(*cpu);
        auto verdict = same(fields(value), expected, [&](std::size_t i) {
            return relative * (option.spot + option.strike + std::abs(expected[i]));
        });
        if (verdict) {
            return verdict;
        }
    }
    return pass();
}
auto price_only(double price) -> Vector { return {price}; }
auto estimate(const pricing::McResult& r) -> Vector { return {r.price, r.std_error}; }

auto black_scholes_batch(const std::vector<Option>& o) -> Verdict {
    return compare_options(o, gpu::black_scholes_batch(for_device(o)),
                           pricing::black_scholes_price, price_only, 1e-13);
}
auto black_scholes_batch_graphed(const std::vector<Option>& o, int replays) -> Verdict {
    return compare_options(o, gpu::black_scholes_batch_graphed(for_device(o), replays),
                           pricing::black_scholes_price, price_only, 1e-13);
}
auto black_scholes_greeks_batch(const std::vector<Option>& o) -> Verdict {
    return compare_options(
        o, gpu::black_scholes_greeks_batch(for_device(o)), pricing::black_scholes_greeks,
        [](const pricing::Greeks& g) {
            return Vector{g.price, g.delta, g.gamma, g.vega, g.theta, g.rho};
        },
        1e-12);
}
auto black_scholes_extended_greeks_batch(const std::vector<Option>& o) -> Verdict {
    return compare_options(
        o, gpu::black_scholes_extended_greeks_batch(for_device(o)),
        pricing::black_scholes_extended_greeks,
        [](const pricing::ExtendedGreeks& g) {
            return Vector{g.vanna,  g.charm,      g.vomma,      g.veta,    g.speed, g.zomma, g.color,
                          g.lambda, g.dual_delta, g.dual_gamma, g.epsilon, g.vera,  g.ultima};
        },
        1e-9);
}
// The draws are those of the CPU, so the estimates agree far below their standard error.
auto monte_carlo_european_batch(const std::vector<Option>& o, int paths, int seed) -> Verdict {
    const auto n = static_cast<std::uint64_t>(paths);
    const auto key = static_cast<std::uint64_t>(seed);
    return compare_options(
        o, gpu::monte_carlo_european_batch(for_device(o), n, key),
        [&](const pricing::OptionSpec& spec) { return pricing::monte_carlo_european(spec, n, key); },
        estimate, 1e-7);
}
auto monte_carlo_asian_batch(const std::vector<Option>& o, int paths, int steps, int seed)
    -> Verdict {
    const auto n = static_cast<std::uint64_t>(paths);
    const auto key = static_cast<std::uint64_t>(seed);
    return compare_options(
        o, gpu::monte_carlo_asian_batch(for_device(o), n, steps, key),
        [&](const pricing::OptionSpec& spec) {
            return pricing::monte_carlo_asian(spec, n, steps, key, false);
        },
        estimate, 1e-7);
}
auto barrier_option_mc_batch(const std::vector<Option>& o, double level, bool knock_in, int paths,
                             int steps) -> Verdict {
    const double barrier = level * o.front().spot;
    const auto n = static_cast<std::uint64_t>(paths);
    return compare_options(
        o, gpu::barrier_option_mc_batch(for_device(o), barrier, knock_in, n, steps, 7),
        [&](const pricing::OptionSpec& spec) {
            return pricing::barrier_option_mc(spec, barrier, knock_in, n, steps, 7);
        },
        estimate, 1e-7);
}
// A path at the edge of the exercise region may be exercised on one side only, which moves the
// estimate by a small part of its standard error.
auto longstaff_schwartz_american_batch(const std::vector<Option>& o, int paths, int steps,
                                       int seed) -> Verdict {
    const auto n = static_cast<std::uint64_t>(paths);
    const auto key = static_cast<std::uint64_t>(seed);
    const auto device = gpu::longstaff_schwartz_american_batch(for_device(o), n, steps, key);
    if (!device) {
        return failed(device);
    }
    for (const auto& [option, value] : std::views::zip(o, *device)) {
        const auto cpu = pricing::longstaff_schwartz_american(option.spec(), n, steps, key);
        if (!cpu) {
            return "the CPU refuses an option that the device prices";
        }
        if (auto verdict = same({value.price}, {cpu->price},
                                0.2 * cpu->std_error + 1e-7 * (option.spot + option.strike))) {
            return verdict;
        }
    }
    return pass();
}

struct Leg : optstrat::StrategyLeg {
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}}}", static_cast<int>(kind), strike, quantity, premium);
    }
};
auto legs() -> Domain<std::vector<Leg>> {
    using enum optstrat::LegKind;
    return fuzz::vectors_of(Domain<Leg>{.draw = [](Source& s) {
        Leg leg;
        leg.kind = std::array{call, put, underlying}.at(s.below(3));
        leg.strike = uniform(s, 1.0, 200.0);
        leg.quantity = uniform(s, -5.0, 5.0);
        leg.premium = uniform(s, 0.0, 20.0);
        return leg;
    }}, 0, 6);
}
auto strategy_grid(const std::vector<Leg>& legs, const Vector& prices, bool net) -> Verdict {
    const std::vector<optstrat::StrategyLeg> plain(legs.begin(), legs.end());
    auto strategy = optstrat::OptionStrategy::create();
    for (const auto& leg : plain) {
        std::ignore = strategy.with_leg(leg);
    }
    const auto device = net ? gpu::strategy_pnl_grid(plain, prices)
                            : gpu::strategy_payoff_grid(plain, prices);
    Vector cpu(prices.size());
    std::ranges::transform(prices, cpu.begin(), [&](double s) {
        return net ? strategy.pnl_at(s) : strategy.payoff_at(s);
    });
    return device ? same(*device, cpu, 1e-11) : failed(device);
}
auto futures_pnl_grid(const Vector& terms, const Vector& prices) -> Verdict {
    std::vector<futures::FuturesLeg> legs;
    auto strategy = futures::FuturesStrategy::create();
    for (const double t : terms) {
        futures::FuturesLeg leg;
        leg.entry_price = 100.0 + t;
        leg.quantity = t / 10.0;
        leg.contract_size = 50.0;
        legs.push_back(leg);
        std::ignore = strategy.with_leg(leg);
    }
    const auto device = gpu::futures_pnl_grid(legs, prices);
    Vector cpu(prices.size());
    std::ranges::transform(prices, cpu.begin(),
                           [&](double p) { return strategy.pnl_at_uniform(p); });
    return device ? same(*device, cpu, 1e-9) : failed(device);
}

// --- Control, quasi-Monte Carlo, special functions, SDEs ------------------------

auto rational_poly(const std::vector<std::int64_t>& c) -> RationalPoly {
    std::vector<Rational> coefficients;
    std::ranges::transform(c, std::back_inserter(coefficients), Rational::from_int);
    return RationalPoly::from_coeffs(std::move(coefficients));
}
auto frequency_response(const std::vector<std::int64_t>& num, const std::vector<std::int64_t>& den,
                        const Vector& omegas, auto device_sweep, auto cpu_sweep, auto fields,
                        double tolerance) -> Verdict {
    const auto tf = TransferFunction::make(rational_poly(num), rational_poly(den));
    if (!tf) {
        return skip();
    }
    const auto device = device_sweep(*tf, omegas);
    if (!device) {
        return failed(device);
    }
    const auto cpu = cpu_sweep(*tf, omegas);
    for (const auto& [d, c] : std::views::zip(*device, cpu)) {
        const Vector expected = fields(c);
        if (auto verdict = same(fields(d), expected, [&](std::size_t i) {
                return tolerance * (1.0 + std::abs(expected[i]));
            })) {
            return verdict;
        }
    }
    return device->size() == cpu.size() ? pass() : "the number of points differs";
}
auto bode_sweep(const std::vector<std::int64_t>& num, const std::vector<std::int64_t>& den,
                const Vector& omegas) -> Verdict {
    return frequency_response(num, den, omegas, gpu::bode_sweep, bode,
                              [](const BodePoint& p) {
                                  // -180 and 180 degrees are one phase.
                                  const double turn = p.phase_deg * std::numbers::pi / 180.0;
                                  return Vector{p.omega, p.magnitude_db, std::cos(turn),
                                                std::sin(turn)};
                              },
                              1e-9);
}
auto nyquist_sweep(const std::vector<std::int64_t>& num, const std::vector<std::int64_t>& den,
                   const Vector& omegas) -> Verdict {
    return frequency_response(num, den, omegas, gpu::nyquist_sweep, nyquist,
                              [](const NyquistPoint& p) { return Vector{p.omega, p.re, p.im}; },
                              1e-9);
}

auto discrepancy(const Vector& coordinates, int dimension) -> Verdict {
    const auto d = static_cast<std::size_t>(dimension);
    std::vector<Vector> points;
    for (std::span<const double> rest = coordinates; rest.size() >= d; rest = rest.subspan(d)) {
        const auto point = rest.first(d);
        points.emplace_back(point.begin(), point.end());
    }
    const auto device = gpu::l2_star_discrepancy(points, d);
    const auto cpu = nimblecas::l2_star_discrepancy(points, d);
    if (const auto verdict = refusals(device, cpu)) {
        return *verdict;
    }
    // The square is a difference of terms near 1, so the squares agree to rounding.
    return same({*device * *device}, {*cpu * *cpu}, 1e-13);
}
auto point_batch(auto device_batch, auto cpu_point, std::int64_t first, int count, int dimension,
                 double tolerance) -> Verdict {
    const auto n0 = static_cast<std::uint64_t>(first);
    const auto d = static_cast<std::size_t>(dimension);
    const auto device = device_batch(n0, static_cast<std::size_t>(count), d);
    Vector cpu;
    for (std::uint64_t i = 0; i < static_cast<std::uint64_t>(count); ++i) {
        const auto point = cpu_point(n0 + i, d);
        if (!point) {
            return !device && device.error() == point.error() ? pass()
                                                              : "only the CPU refuses the points";
        }
        cpu.insert(cpu.end(), point->begin(), point->end());
    }
    return device ? same(*device, cpu, tolerance) : failed(device);
}
auto sobol_batch(std::int64_t first, int count, int dimension) -> Verdict {
    return point_batch(gpu::sobol_batch, sobol_point, first, count, dimension, 0.0);
}
auto halton_batch(std::int64_t first, int count, int dimension) -> Verdict {
    return point_batch(gpu::halton_batch, halton_point, first, count, dimension, 1e-14);
}

// One refused argument refuses the batch, so each argument is also evaluated alone.
auto special_batch(const Vector& x, auto device_batch, auto cpu_function, double tolerance)
    -> Verdict {
    Vector accepted;
    Vector cpu;
    for (const double t : x) {
        const auto value = cpu_function(t);
        const auto alone = device_batch(Vector{t});
        if (const auto verdict = refusals(alone, value)) {
            if (*verdict) {
                return std::format("at {}: {}", fuzz::show_real(t), **verdict);
            }
            continue;
        }
        accepted.push_back(t);
        cpu.push_back(*value);
    }
    const auto device = device_batch(accepted);
    return device ? same(*device, cpu,
                         [&](std::size_t i) { return tolerance * (1e-3 + std::abs(cpu[i])); })
                  : failed(device);
}
auto lambert_w0_batch(const Vector& x) -> Verdict {
    // Near the branch point -1/e the function magnifies a rounding error to its square root.
    return special_batch(x, gpu::lambert_w0_batch, lambert_w0, 1e-7);
}
auto dawson_batch(const Vector& x) -> Verdict {
    return special_batch(x, gpu::dawson_batch, dawson, 1e-13);
}
auto erfi_batch(const Vector& x) -> Verdict {
    return special_batch(x, gpu::erfi_batch, erfi, 1e-13);
}
auto dilog_batch(const Vector& x) -> Verdict {
    return special_batch(x, gpu::dilog_batch, dilog, 1e-12);
}

auto schemes() -> Domain<int> { return whole(0, 2); }
// X_T of each path on the CPU, for the drift and diffusion of the model.
auto terminal_values(const auto& a, const auto& b, const auto& slope, double x0, double T,
                     std::uint64_t steps, std::uint64_t paths, std::uint64_t seed, int scheme)
    -> Result<Vector> {
    if (paths == 0) {
        return make_error<Vector>(MathError::domain_error);
    }
    if (scheme < 2) {
        return simulate_terminal(a, b, slope, x0, T, steps, paths, seed, scheme == 1);
    }
    Vector out;
    for (std::uint64_t p = 0; p < paths; ++p) {
        const auto path = weak_platen_rk2(a, b, x0, T, steps, seed ^ p);
        if (!path) {
            return make_error<Vector>(path.error());
        }
        out.push_back(path->values.back());
    }
    return out;
}
auto sde_gbm_terminal_batch(double x0, double mu, double sigma, int steps, int paths, int scheme)
    -> Verdict {
    constexpr double kT = 1.5;
    constexpr std::uint64_t kSeed = 99;
    const auto cpu = terminal_values([mu](double x) { return mu * x; },
                                     [sigma](double x) { return sigma * x; },
                                     [sigma](double) { return sigma; }, x0, kT,
                                     static_cast<std::uint64_t>(steps),
                                     static_cast<std::uint64_t>(paths), kSeed, scheme);
    return compare(gpu::sde_gbm_terminal_batch(x0, mu, sigma, kT, static_cast<std::uint64_t>(steps),
                                               static_cast<std::uint64_t>(paths), kSeed,
                                               static_cast<gpu::SdeGpuScheme>(scheme)),
                   cpu, 1e-8);
}
auto sde_ou_terminal_batch(double x0, double kappa, double theta, double sigma, int steps,
                           int paths, int scheme) -> Verdict {
    constexpr double kT = 1.5;
    constexpr std::uint64_t kSeed = 99;
    const auto cpu = terminal_values([=](double x) { return kappa * (theta - x); },
                                     [sigma](double) { return sigma; },
                                     [](double) { return 0.0; }, x0, kT,
                                     static_cast<std::uint64_t>(steps),
                                     static_cast<std::uint64_t>(paths), kSeed, scheme);
    return compare(gpu::sde_ou_terminal_batch(
                       x0, kappa, theta, sigma, kT, static_cast<std::uint64_t>(steps),
                       static_cast<std::uint64_t>(paths), kSeed,
                       static_cast<gpu::SdeGpuScheme>(scheme)),
                   cpu, 1e-8);
}

// --- Curve fits ---------------------------------------------------------------

struct Samples {
    gpu::FitModel model;
    Vector t;
    Vector y;
    Vector start;
    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("model {}, {}, {}, {}", static_cast<int>(model), fuzz::show(t),
                           fuzz::show(y), fuzz::show(start));
    }
    [[nodiscard]] auto distance(const Vector& theta) const -> double {
        Vector r;
        for (const auto& [ti, yi] : std::views::zip(t, y)) {
            r.push_back(value(ti, theta) - yi);
        }
        return norm(r);
    }
    [[nodiscard]] auto value(double x, const Vector& theta) const -> double {
        return model == gpu::FitModel::polynomial
                   ? horner(theta, x)
                   : theta.at(0) * std::exp(theta.at(1) * x) + theta.at(2);
    }
};
// Samples of a curve of the family, with noise, and a start away from it.
auto samples() -> Domain<Samples> {
    return {.draw = [](Source& s) {
        using enum gpu::FitModel;
        Samples out{s.chance(0.5) ? polynomial : exponential, {}, {}, {}};
        const std::size_t m = out.model == polynomial ? 1 + s.below(4) : 3;
        out.t = uniform_vector(s, m + 5 + s.below(40), -1.0, 1.0);
        const Vector truth = uniform_vector(s, m, -1.0, 1.0);
        const double noise = s.chance(0.3) ? 0.0 : 0.01;
        for (const double t : out.t) {
            out.y.push_back(out.value(t, truth) + noise * uniform(s, -1.0, 1.0));
        }
        out.start = uniform_vector(s, m, -1.0, 1.0);
        return out;
    }};
}
// The reported distance is that of the parameters, it does not exceed that of the start, and for
// a polynomial, whose best fit is unique, it is the least one: the gradient vanishes.
auto fits_the_samples(const std::vector<Samples>& batch, const auto& device) -> Verdict {
    if (!device || device->size() != batch.size()) {
        return "the batch failed";
    }
    for (const auto& [s, fit] : std::views::zip(batch, *device)) {
        const double distance = s.distance(fit.theta);
        if (!near(fit.residual_norm, distance, 1e-12)) {
            return std::format("distance {}, reported {}", distance, fit.residual_norm);
        }
        if (distance > s.distance(s.start) * (1.0 + 1e-12)) {
            return "the fit is worse than its start";
        }
        if (s.model == gpu::FitModel::polynomial) {
            for (std::size_t j = 0; j < fit.theta.size(); ++j) {
                double gradient = 0.0;
                for (const auto& [t, y] : std::views::zip(s.t, s.y)) {
                    gradient += (s.value(t, fit.theta) - y) * std::pow(t, static_cast<double>(j));
                }
                if (std::abs(gradient) > 1e-6) {
                    return std::format("gradient {} of parameter {}", gradient, j);
                }
            }
        }
    }
    return pass();
}
auto problems(const std::vector<Samples>& batch) -> std::vector<gpu::CurveFitProblem> {
    std::vector<gpu::CurveFitProblem> out;
    for (const auto& s : batch) {
        out.push_back({s.model, s.t, s.y, s.start});
    }
    return out;
}
auto batched_curve_fit_lm(const std::vector<Samples>& batch, bool analytic, double lambda0)
    -> Verdict {
    const auto options =
        gpu::LmFitOptions{}.with_analytic_jacobian(analytic).with_lambda0(lambda0);
    return fits_the_samples(batch, gpu::batched_curve_fit_lm(problems(batch), options));
}
auto batched_lm_curvefit(const std::vector<Samples>& batch, double fd_step) -> Verdict {
    const auto options = gpu::LmFitOptions{}.with_analytic_jacobian(false).with_fd_step(fd_step);
    return fits_the_samples(batch, gpu::batched_lm_curvefit(problems(batch), options));
}
auto iteration_limit(const std::vector<Samples>& batch, int limit) -> Verdict {
    const auto device =
        gpu::batched_curve_fit_lm(problems(batch), gpu::LmFitOptions{}.with_max_iter(limit));
    if (limit < 0) {
        return !device && device == std::unexpected(MathError::domain_error) ? pass()
                                                                    : "a negative limit is accepted";
    }
    if (!device) {
        return failed(device);
    }
    return std::ranges::all_of(*device, [limit](const auto& f) { return f.iterations <= limit; })
               ? pass()
               : "more iterations than the limit";
}
auto loose_tolerance(const std::vector<Samples>& batch, double tolerance) -> Verdict {
    const auto device =
        gpu::batched_curve_fit_lm(problems(batch), gpu::LmFitOptions{}.with_tol(tolerance));
    if (!(tolerance >= 0.0) || std::isinf(tolerance)) {
        return !device && device == std::unexpected(MathError::domain_error) ? pass()
                                                                    : "the tolerance is accepted";
    }
    if (!device) {
        return failed(device);
    }
    for (const auto& [s, fit] : std::views::zip(batch, *device)) {
        if (s.distance(s.start) < tolerance && (!fit.converged || fit.iterations != 0)) {
            return "a start within the tolerance is not accepted";
        }
    }
    return pass();
}

// --- Devices ------------------------------------------------------------------

auto partition_across_devices(int items, int limit) -> Verdict {
    const auto shards = gpu::partition_across_devices(static_cast<std::size_t>(items), limit);
    if (limit < 0) {
        return shards ? "a negative number of devices is accepted" : pass();
    }
    if (!shards || (limit > 0 && std::ssize(*shards) > limit)) {
        return "no shards, or too many";
    }
    std::size_t next = 0;
    for (const auto& shard : *shards) {
        if (shard.begin != next || shard.end < shard.begin) {
            return "the shards are not consecutive";
        }
        next = shard.end;
    }
    return next == static_cast<std::size_t>(items) ? pass() : "the shards do not cover the items";
}
auto is_power_of_two(int v) -> Verdict {
    const bool expected = std::ranges::any_of(std::views::iota(0, 31),
                                              [v](int k) { return v == 1 << k; });
    return gpu::is_power_of_two(v) == expected ? pass() : "wrong";
}

}  // namespace

auto main() -> int {
    if (!gpu::available()) {
        std::println("fuzz: nimblecas.gpu: skipped, nothing was run: no CUDA device is visible");
        return 77;
    }
    const auto coefficients = fuzz::vectors_of(fuzz::reals(-5.0, 5.0), 0, 12);
    const auto points = fuzz::vectors_of(fuzz::reals(-2.0, 2.0), 1, 700);
    const auto keys = fuzz::vectors_of(fuzz::integers(0, 9), 0, 300);
    const auto polynomials = fuzz::vectors_of(fuzz::integers(-9, 9), 1, 6);
    const auto frequencies = fuzz::vectors_of(fuzz::magnitudes(-2.0, 2.0), 0, 300);
    const auto prices = fuzz::vectors_of(fuzz::reals(0.0, 300.0), 0, 600);
    const auto arguments = [](double lo, double hi) {
        return fuzz::vectors_of(fuzz::mixed(fuzz::reals(lo, hi), fuzz::any_real(), 0.1), 0, 12);
    };
    const auto batches = fuzz::vectors_of(samples(), 1, 6);
    return fuzz::Suite("fuzz: nimblecas.gpu", 150)
        .function("poly_eval", poly_eval, coefficients, points)
        .function("qmc_poly_integrate", qmc_poly_integrate, coefficients, points)
        .function("index_probe_batch", index_probe_batch, keys, keys)
        .function("edit_distance_batch", edit_distance_batch, fuzz::vectors_of(words(40), 8, 8),
                  fuzz::vectors_of(words(40), 8, 8))
        .function("bfs", bfs_distances, graphs(), whole(-1, 300))
        .function("nqueens_count", nqueens_count,
                  fuzz::mixed(whole(-1, 11), whole(32, 40), 0.1))
        .function("haar_dwt_batch", haar_dwt_batch, blocks(whole(1, 130)))
        .function("dwt_batch", dwt_batch, blocks(whole(1, 130)), banks())
        .function("swt_batch", swt_batch, blocks(whole(1, 130)), banks())
        .function("fft_batch", fft_batch, signals())
        .function("batched_matmul", batched_matmul, products())
        .function("cg_csr", cg_csr, systems(true))
        .function("bicgstab_csr", bicgstab_csr, systems(false))
        .function("gmres_csr", gmres_csr, systems(false), whole(5, 50))
        .function("batched_cg_csr", batched_cg_csr, fuzz::vectors_of(systems(true), 1, 6))
        .law("extreme_right_sides", extreme_right_sides, systems(true),
             fuzz::one_of(std::vector{1e-200, 1e200}))
        .function("black_scholes_batch", black_scholes_batch, portfolios(300))
        .function("black_scholes_batch_graphed", black_scholes_batch_graphed, portfolios(300),
                  whole(-1, 3))
        .function("black_scholes_greeks_batch", black_scholes_greeks_batch, portfolios(300))
        .function("black_scholes_extended_greeks_batch", black_scholes_extended_greeks_batch,
                  portfolios(300))
        .function("monte_carlo_european_batch", monte_carlo_european_batch, portfolios(4),
                  whole(2, 10000), whole(0, 1000))
        .function("monte_carlo_asian_batch", monte_carlo_asian_batch, portfolios(4), whole(2, 5000),
                  whole(1, 12), whole(0, 1000))
        .function("barrier_option_mc_batch", barrier_option_mc_batch, portfolios(4),
                  fuzz::reals(0.5, 1.6), fuzz::one_of(std::vector{true, false}), whole(2, 5000),
                  whole(1, 12))
        .function("longstaff_schwartz_american_batch", longstaff_schwartz_american_batch,
                  portfolios(3), whole(100, 5000), whole(1, 12), whole(0, 1000))
        .function("strategy_payoff_grid",
                  [](const std::vector<Leg>& l, const Vector& s) { return strategy_grid(l, s, false); },
                  legs(), prices)
        .function("strategy_pnl_grid",
                  [](const std::vector<Leg>& l, const Vector& s) { return strategy_grid(l, s, true); },
                  legs(), prices)
        .function("futures_pnl_grid", futures_pnl_grid,
                  fuzz::vectors_of(fuzz::reals(-50.0, 50.0), 0, 6), prices)
        .function("bode_sweep", bode_sweep, polynomials, polynomials, frequencies)
        .function("nyquist_sweep", nyquist_sweep, polynomials, polynomials, frequencies)
        .function("l2_star_discrepancy", discrepancy,
                  fuzz::vectors_of(fuzz::reals(0.0, 1.0), 0, 600), whole(1, 5))
        .function("sobol_batch", sobol_batch, fuzz::integers(0, 0xFFFFFFFF), whole(1, 300),
                  whole(0, 9))
        .function("halton_batch", halton_batch, fuzz::integers(0, 1'000'000'000), whole(1, 300),
                  whole(1, 12))
        .function("lambert_w0_batch", lambert_w0_batch, arguments(-0.4, 20.0))
        .function("dawson_batch", dawson_batch, arguments(-20.0, 20.0))
        .function("erfi_batch", erfi_batch, arguments(-6.0, 6.0))
        .function("dilog_batch", dilog_batch, arguments(-20.0, 1.2))
        .function("sde_gbm_terminal_batch", sde_gbm_terminal_batch, fuzz::reals(-5.0, 5.0),
                  fuzz::reals(-1.0, 1.0), fuzz::reals(-1.0, 1.0), whole(0, 60), whole(0, 500),
                  schemes())
        .function("sde_ou_terminal_batch", sde_ou_terminal_batch, fuzz::reals(-5.0, 5.0),
                  fuzz::reals(0.0, 3.0), fuzz::reals(-5.0, 5.0), fuzz::reals(-1.0, 1.0),
                  whole(0, 60), whole(0, 500), schemes())
        .function("batched_curve_fit_lm", batched_curve_fit_lm, batches,
                  fuzz::one_of(std::vector{true, false}), fuzz::magnitudes(-6.0, 1.0))
        .function("batched_lm_curvefit", batched_lm_curvefit, batches, fuzz::magnitudes(-8.0, -6.0))
        .function("LmFitOptions::with_max_iter", iteration_limit, batches, whole(-1, 5))
        .function("LmFitOptions::with_tol", loose_tolerance, batches, fuzz::any_real())
        .excluded("LmFitOptions::with_analytic_jacobian", "drawn by batched_curve_fit_lm")
        .excluded("LmFitOptions::with_lambda0", "drawn by batched_curve_fit_lm")
        .excluded("LmFitOptions::with_fd_step", "drawn by batched_lm_curvefit")
        .function("partition_across_devices", partition_across_devices, whole(0, 1000),
                  whole(-1, 9))
        .function("is_power_of_two", is_power_of_two)
        .excluded("device_count", "no arguments: a property of the machine")
        .excluded("available", "no arguments: a property of the machine")
        .excluded("cuda_available", "no arguments: a property of the machine")
        .excluded("multi_gpu_available", "no arguments: a property of the machine")
        .run();
}
