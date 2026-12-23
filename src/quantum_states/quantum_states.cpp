// The implementation of nimblecas.quantum_states.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quantum_states;

import std;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.core;
import nimblecas.gamma_matrices;
import nimblecas.ratpoly;

namespace nimblecas {

namespace {

using cd = std::complex<double>;
using Out = Result<StateMatrix>;
constexpr double tolerance = 1e-9;
constexpr std::size_t largest = 512;
constexpr cd i_unit{0.0, 1.0};

template <class T = StateMatrix>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto finite(cd z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

// The binary operations on matrices that are known to fit.
auto plus(StateMatrix a, const StateMatrix& b, cd factor = 1.0) -> StateMatrix {
    for (std::size_t i = 0; i < a.dimension(); ++i) {
        for (auto&& [x, y] : std::views::zip(a.row(i), b.row(i))) {
            x += factor * y;
        }
    }
    return a;
}
auto times(const StateMatrix& a, const StateMatrix& b) -> StateMatrix {
    StateMatrix out(a.dimension());
    for (std::size_t i = 0; i < a.dimension(); ++i) {
        const auto to = out.row(i);
        for (const auto& [k, x] : std::views::zip(std::views::iota(std::size_t{0}), a.row(i))) {
            if (x == 0.0) {
                continue;
            }
            for (auto&& [sum, y] : std::views::zip(to, b.row(k))) {
                sum += x * y;
            }
        }
    }
    return out;
}
auto difference(const StateMatrix& a, const StateMatrix& b) -> double { return plus(a, b, -1.0).size(); }
auto good(const StateMatrix& a) -> bool {
    if (a.dimension() == 0) {
        return false;
    }
    for (std::size_t i = 0; i < a.dimension(); ++i) {
        if (!std::ranges::all_of(a.row(i), finite)) {
            return false;
        }
    }
    return true;
}
auto hermitian(const StateMatrix& a) -> bool { return good(a) && difference(a, a.adjoint()) <= tolerance * std::max(1e-300, a.size()); }
auto sum_of_squares(std::span<const cd> v) -> double {
    return std::transform_reduce(v.begin(), v.end(), 0.0, std::plus{}, [](cd z) { return std::norm(z); });
}
auto log2_term(double p) -> double { return p <= 0 ? 0.0 : p * std::log2(p); }
auto entropy_of(const std::vector<double>& p) -> double {
    return std::max(0.0, -std::transform_reduce(p.begin(), p.end(), 0.0, std::plus{}, log2_term));
}

// V diag(f) V+.
auto assemble(const HermitianSpectrum& s, const std::vector<cd>& f) -> StateMatrix {
    StateMatrix left(s.vectors.dimension());
    for (std::size_t i = 0; i < left.dimension(); ++i) {
        for (auto&& [to, v, x] : std::views::zip(left.row(i), s.vectors.row(i), f)) {
            to = v * x;
        }
    }
    return times(left, s.vectors.adjoint());
}
auto spectrum_of_state(const StateMatrix& rho) -> std::optional<HermitianSpectrum> {
    if (!hermitian(rho) || std::abs(rho.trace() - 1.0) > tolerance) {
        return std::nullopt;
    }
    auto s = hermitian_spectrum(rho);
    if (!s || s->values.front() < -tolerance) {
        return std::nullopt;
    }
    for (double& p : s->values) {
        // What rounding makes of 0 must not reach a square root, which would raise 1e-17 to 3e-9.
        p = p < 1e-15 ? 0.0 : p;
    }
    return *std::move(s);
}
// The singular values of `a`, by rotations that make its rows orthogonal (Hestenes). Square roots of the
// eigenvalues of A A+ would lose half of the digits.
auto singular_values(StateMatrix a) -> Result<std::vector<double>> {
    const std::size_t n = a.dimension();
    // A row below 1e-16 of the whole is rounding, and has no direction that could be orthogonal.
    double negligible = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        negligible += 1e-32 * sum_of_squares(a.row(i));
    }
    bool done = false;
    for (int sweep = 0; sweep < 60 && !done; ++sweep) {
        done = true;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                cd overlap = 0.0;
                for (const auto& [u, w] : std::views::zip(a.row(p), a.row(q))) {
                    overlap += u * std::conj(w);
                }
                const double alpha = sum_of_squares(a.row(p));
                const double beta = sum_of_squares(a.row(q));
                const double size = std::abs(overlap);
                if (std::min(alpha, beta) <= negligible || size <= 1e-15 * std::sqrt(alpha) * std::sqrt(beta)) {
                    continue;
                }
                done = false;
                const double theta = (beta - alpha) / (2 * size);
                const double t = (theta < 0 ? -1.0 : 1.0) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1 / std::hypot(t, 1.0);
                const cd phase = overlap / size;
                for (auto&& [u, w] : std::views::zip(a.row(p), a.row(q))) {
                    const cd old = u;
                    u = c * (old - t * phase * w);
                    w = c * (t * old + phase * w);
                }
            }
        }
    }
    if (!done) {
        return make_error<std::vector<double>>(MathError::not_converged);
    }
    std::vector<double> out;
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(std::sqrt(sum_of_squares(a.row(i))));
    }
    return out;
}
auto root_of(const HermitianSpectrum& s) -> StateMatrix {
    std::vector<cd> f;
    std::ranges::transform(s.values, std::back_inserter(f), [](double p) { return cd{std::sqrt(p)}; });
    return assemble(s, f);
}
auto channel_dimension(const Channel& kraus) -> std::optional<std::size_t> {
    if (kraus.empty() || !std::ranges::all_of(kraus, [&](const StateMatrix& k) { return good(k) && k.dimension() == kraus.front().dimension(); })) {
        return std::nullopt;
    }
    const std::size_t n = kraus.front().dimension();
    StateMatrix sum(n);
    for (const StateMatrix& k : kraus) {
        sum = plus(std::move(sum), times(k.adjoint(), k));
    }
    return difference(sum, StateMatrix::identity(n)) <= tolerance ? std::optional{n} : std::nullopt;
}

// The parts of the generator that do not depend on the state: K = -i H - sum L+ L / 2, so that the
// generator is K rho + rho K+ + sum L rho L+.
struct Generator {
    StateMatrix k;
    std::vector<StateMatrix> jumps;
    std::vector<StateMatrix> adjoints;

    auto operator()(const StateMatrix& rho) const -> StateMatrix {
        StateMatrix out = plus(times(k, rho), times(rho, k.adjoint()));
        for (const auto& [l, a] : std::views::zip(jumps, adjoints)) {
            out = plus(std::move(out), times(times(l, rho), a));
        }
        return out;
    }
    // A bound for its norm as a map, for the norm of the rows.
    auto bound() const -> double {
        const auto norm = [](const StateMatrix& a) {
            double most = 0.0;
            for (std::size_t i = 0; i < a.dimension(); ++i) {
                most = std::max(most, std::transform_reduce(a.row(i).begin(), a.row(i).end(), 0.0, std::plus{}, [](cd z) { return std::abs(z); }));
            }
            return most;
        };
        double sum = norm(k) + norm(k.adjoint());
        for (const auto& [l, a] : std::views::zip(jumps, adjoints)) {
            sum += norm(l) * norm(a);
        }
        return sum;
    }
};
auto generator(const StateMatrix& h, std::span<const StateMatrix> jumps) -> std::optional<Generator> {
    if (!hermitian(h) || !std::ranges::all_of(jumps, [&](const StateMatrix& l) { return good(l) && l.dimension() == h.dimension(); })) {
        return std::nullopt;
    }
    Generator out{.k = h.scaled(-i_unit), .jumps = {jumps.begin(), jumps.end()}, .adjoints = {}};
    for (const StateMatrix& l : jumps) {
        out.adjoints.push_back(l.adjoint());
        out.k = plus(std::move(out.k), times(out.adjoints.back(), l), -0.5);
    }
    return out;
}

}  // namespace

// --- StateMatrix -------------------------------------------------------------

auto StateMatrix::from_rows(const std::vector<std::vector<Scalar>>& rows) -> Result<StateMatrix> {
    if (rows.size() > largest) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    StateMatrix out(rows.size());
    for (const auto& [i, row] : std::views::zip(std::views::iota(std::size_t{0}), rows)) {
        if (row.size() != rows.size() || !std::ranges::all_of(row, finite)) {
            return domain();
        }
        std::ranges::copy(row, out.row(i).begin());
    }
    return out;
}
auto StateMatrix::identity(std::size_t dimension) -> StateMatrix {
    StateMatrix out(dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        out.set(i, i, 1.0);
    }
    return out;
}
auto StateMatrix::outer(std::span<const Scalar> a, std::span<const Scalar> b) -> Result<StateMatrix> {
    if (a.size() != b.size() || !std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite)) {
        return domain();
    }
    if (a.size() > largest) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    StateMatrix out(a.size());
    for (const auto& [i, x] : std::views::zip(std::views::iota(std::size_t{0}), a)) {
        std::ranges::transform(b, out.row(i).begin(), [x](Scalar y) { return x * std::conj(y); });
    }
    return out;
}
auto StateMatrix::at(std::size_t i, std::size_t j) const -> Scalar {
    return row(i)[j];
}
auto StateMatrix::set(std::size_t i, std::size_t j, Scalar value) -> void {
    row(i)[j] = value;
}
auto StateMatrix::trace() const -> Scalar {
    Scalar sum = 0.0;
    for (std::size_t i = 0; i < n_; ++i) {
        sum += at(i, i);
    }
    return sum;
}
auto StateMatrix::adjoint() const -> StateMatrix {
    StateMatrix out(n_);
    for (std::size_t i = 0; i < n_; ++i) {
        for (const auto& [j, x] : std::views::zip(std::views::iota(std::size_t{0}), row(i))) {
            out.set(j, i, std::conj(x));
        }
    }
    return out;
}
auto StateMatrix::scaled(Scalar factor) const -> StateMatrix {
    StateMatrix out = *this;
    for (Scalar& x : out.entries_) {
        x *= factor;
    }
    return out;
}
auto StateMatrix::size() const -> double {
    return std::transform_reduce(entries_.begin(), entries_.end(), 0.0, [](double a, double b) { return a < b || std::isnan(b) ? b : a; },
                                 [](Scalar z) { return std::abs(z); });
}
auto add(const StateMatrix& a, const StateMatrix& b) -> Out { return a.dimension() == b.dimension() ? Out{plus(a, b)} : domain(); }
auto multiply(const StateMatrix& a, const StateMatrix& b) -> Out { return a.dimension() == b.dimension() ? Out{times(a, b)} : domain(); }
auto tensor_product(const StateMatrix& a, const StateMatrix& b) -> Out {
    if (a.dimension() * b.dimension() > largest) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    StateMatrix out(a.dimension() * b.dimension());
    for (std::size_t i = 0; i < out.dimension(); ++i) {
        const auto to = out.row(i);
        auto place = to.begin();
        for (const cd x : a.row(i / b.dimension())) {
            place = std::ranges::transform(b.row(i % b.dimension()), place, [x](cd y) { return x * y; }).out;
        }
    }
    return out;
}
auto state_commutator(const StateMatrix& a, const StateMatrix& b) -> Out {
    return a.dimension() == b.dimension() ? Out{plus(times(a, b), times(b, a), -1.0)} : domain();
}

auto hermitian_spectrum(const StateMatrix& a) -> Result<HermitianSpectrum> {
    if (!hermitian(a)) {
        return domain<HermitianSpectrum>();
    }
    const std::size_t n = a.dimension();
    // Jacobi rotations. The rows of `v` are the conjugated eigenvectors while it runs.
    StateMatrix m = plus(a, a.adjoint()).scaled(0.5);
    StateMatrix v = StateMatrix::identity(n);
    const double scale = m.size();
    bool done = n == 1 || scale == 0.0;
    for (int sweep = 0; sweep < 60 && !done; ++sweep) {
        done = true;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const cd off = m.at(p, q);
                const double size = std::abs(off);
                if (size <= 2.5e-16 * scale) {  // the rounding of an entry
                    continue;
                }
                done = false;
                // The rotation for the real matrix that is left when the phase of `off` is taken out.
                const double theta = (m.at(q, q).real() - m.at(p, p).real()) / (2 * size);
                const double t = (theta < 0 ? -1.0 : 1.0) / (std::abs(theta) + std::hypot(theta, 1.0));
                const double c = 1 / std::hypot(t, 1.0);
                const double s = t * c;
                const cd phase = off / size;
                const auto rotate = [&](StateMatrix& x) {
                    for (auto&& [u, w] : std::views::zip(x.row(p), x.row(q))) {
                        const cd old = u;
                        u = c * old - s * phase * w;
                        w = s * old + c * phase * w;
                    }
                };
                rotate(m);  // U m
                for (std::size_t i = 0; i < n; ++i) {  // times U+
                    const cd u = m.at(i, p);
                    const cd w = m.at(i, q);
                    m.set(i, p, c * u - s * std::conj(phase) * w);
                    m.set(i, q, s * u + c * std::conj(phase) * w);
                }
                m.set(p, q, 0.0);
                m.set(q, p, 0.0);
                rotate(v);
            }
        }
    }
    if (!done) {
        return make_error<HermitianSpectrum>(MathError::not_converged);
    }
    std::vector<std::pair<double, std::size_t>> order;
    for (std::size_t i = 0; i < n; ++i) {
        order.emplace_back(m.at(i, i).real(), i);
    }
    std::ranges::sort(order);
    HermitianSpectrum out{.values = {}, .vectors = StateMatrix(n)};
    for (const auto& [column, entry] : std::views::zip(std::views::iota(std::size_t{0}), order)) {
        out.values.push_back(entry.first);
        for (const auto& [i, x] : std::views::zip(std::views::iota(std::size_t{0}), v.row(entry.second))) {
            out.vectors.set(i, column, std::conj(x));
        }
    }
    return out;
}
auto hermitian_function(const StateMatrix& a, const std::function<cd(double)>& f) -> Out {
    if (!f) {
        return domain();
    }
    return hermitian_spectrum(a).and_then([&](const HermitianSpectrum& s) -> Out {
        std::vector<cd> values;
        std::ranges::transform(s.values, std::back_inserter(values), f);
        return std::ranges::all_of(values, finite) ? Out{assemble(s, values)} : domain();
    });
}

namespace {

// The error that lindblad_steady_state may have.
constexpr double steady_state_accuracy = 1e-7;

auto largest_row_sum(const StateMatrix& a) -> double {
    double out = 0.0;
    for (std::size_t i = 0; i < a.dimension(); ++i) {
        out = std::max(out, std::transform_reduce(a.row(i).begin(), a.row(i).end(), 0.0, std::plus{}, [](cd z) { return std::abs(z); }));
    }
    return out;
}
// Gauss-Jordan elimination with row exchanges; nothing when a pivot is 0.
auto inverse(const StateMatrix& a) -> std::optional<StateMatrix> {
    const std::size_t n = a.dimension();
    std::vector<std::vector<cd>> rows;
    for (std::size_t i = 0; i < n; ++i) {
        std::vector<cd> row(a.row(i).begin(), a.row(i).end());
        row.resize(2 * n);
        row.at(n + i) = 1.0;
        rows.push_back(std::move(row));
    }
    for (std::size_t k = 0; k < n; ++k) {
        const auto size_at_k = [k](const std::vector<cd>& row) { return std::abs(row.at(k)); };
        const auto best = std::ranges::max_element(rows | std::views::drop(k), {}, size_at_k);
        std::ranges::swap(rows.at(k), *best);
        const std::vector<cd>& head = rows.at(k);
        const cd pivot = head.at(k);
        if (!(std::abs(pivot) > 0)) {
            return std::nullopt;
        }
        for (const auto& [i, row] : std::views::zip(std::views::iota(std::size_t{0}), rows)) {
            const cd factor = row.at(k) / pivot;
            if (i == k || factor == 0.0) {
                continue;
            }
            for (const auto& [x, y] : std::views::zip(row, head) | std::views::drop(k)) {
                x -= factor * y;
            }
        }
    }
    StateMatrix out(n);
    for (const auto& [i, row] : std::views::zip(std::views::iota(std::size_t{0}), rows)) {
        for (const auto& [j, x] : std::views::zip(std::views::iota(std::size_t{0}), row | std::views::drop(n))) {
            out.set(i, j, x / row.at(i));
        }
    }
    return out;
}

}  // namespace

// --- States ------------------------------------------------------------------

auto is_density_matrix(const StateMatrix& rho) -> bool { return spectrum_of_state(rho).has_value(); }
auto pure_state(std::span<const cd> psi) -> Out {
    // The squares of the entries can overflow or underflow where the state is well defined.
    double largest_part = 0.0;
    for (const cd z : psi) {
        if (!finite(z)) {
            return domain();
        }
        largest_part = std::max({largest_part, std::abs(z.real()), std::abs(z.imag())});
    }
    if (largest_part == 0.0) {
        return domain();
    }
    std::vector<cd> unit;
    std::ranges::transform(psi, std::back_inserter(unit), [&](cd z) { return cd{z.real() / largest_part, z.imag() / largest_part}; });
    const double norm = sum_of_squares(unit);
    return StateMatrix::outer(unit, unit).transform([&](const StateMatrix& m) { return m.scaled(1 / norm); });
}
auto thermal_state(const StateMatrix& hamiltonian, double temperature) -> Out {
    if (!(temperature > 0) || !std::isfinite(temperature)) {
        return domain();
    }
    return hermitian_spectrum(hamiltonian).transform([&](const HermitianSpectrum& s) {
        std::vector<cd> weights;
        std::ranges::transform(s.values, std::back_inserter(weights), [&](double e) { return cd{std::exp(-(e - s.values.front()) / temperature)}; });
        const cd z = std::ranges::fold_left(weights, cd{0.0}, std::plus{});
        return assemble(s, weights).scaled(1.0 / z);
    });
}
auto expectation(const StateMatrix& rho, const StateMatrix& a) -> Result<cd> {
    return multiply(rho, a).transform([](const StateMatrix& m) { return m.trace(); });
}
auto purity(const StateMatrix& rho) -> Result<double> {
    const auto s = spectrum_of_state(rho);
    return s ? Result<double>{std::transform_reduce(s->values.begin(), s->values.end(), 0.0, std::plus{}, [](double p) { return p * p; })} : domain<double>();
}
auto von_neumann_entropy(const StateMatrix& rho) -> Result<double> {
    const auto s = spectrum_of_state(rho);
    return s ? Result<double>{entropy_of(s->values)} : domain<double>();
}
auto relative_entropy(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double> {
    const auto r = spectrum_of_state(rho);
    const auto s = spectrum_of_state(sigma);
    if (!r || !s || rho.dimension() != sigma.dimension()) {
        return domain<double>();
    }
    // sum_j <j|rho|j> log s_j over the eigenvectors of sigma.
    const StateMatrix inside = times(times(s->vectors.adjoint(), rho), s->vectors);
    double cross = 0.0;
    for (const auto& [j, q] : std::views::zip(std::views::iota(std::size_t{0}), s->values)) {
        const double weight = inside.at(j, j).real();
        if (q <= 1e-14) {
            if (weight > 1e-12) {
                return domain<double>();
            }
            continue;
        }
        cross += weight * std::log2(q);
    }
    return std::max(0.0, -entropy_of(r->values) - cross);
}
auto fidelity(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double> {
    const auto r = spectrum_of_state(rho);
    const auto s = spectrum_of_state(sigma);
    if (!r || !s || rho.dimension() != sigma.dimension()) {
        return domain<double>();
    }
    return singular_values(times(root_of(*r), root_of(*s))).transform([](const std::vector<double>& p) {
        const double norm = std::ranges::fold_left(p, 0.0, std::plus{});
        return std::min(1.0, norm * norm);
    });
}
auto trace_distance(const StateMatrix& rho, const StateMatrix& sigma) -> Result<double> {
    if (rho.dimension() != sigma.dimension() || !is_density_matrix(rho) || !is_density_matrix(sigma)) {
        return domain<double>();
    }
    const StateMatrix d = plus(rho, sigma, -1.0);
    if (d.size() == 0.0) {
        return 0.0;
    }
    // Hermitian by construction, also where rounding is as large as the difference.
    return hermitian_spectrum(plus(d, d.adjoint()).scaled(0.5)).transform([](const HermitianSpectrum& s) {
        return std::transform_reduce(s.values.begin(), s.values.end(), 0.0, std::plus{}, [](double x) { return std::abs(x); }) / 2;
    });
}

// --- Two parts ---------------------------------------------------------------

auto partial_trace(const StateMatrix& rho, std::size_t da, std::size_t db, bool keep_first) -> Out {
    if (da == 0 || db == 0 || da > largest || db > largest || da * db != rho.dimension()) {
        return domain();
    }
    StateMatrix out(keep_first ? da : db);
    for (std::size_t i = 0; i < out.dimension(); ++i) {
        for (std::size_t j = 0; j < out.dimension(); ++j) {
            cd sum = 0.0;
            for (std::size_t k = 0; k < (keep_first ? db : da); ++k) {
                sum += keep_first ? rho.at(i * db + k, j * db + k) : rho.at(k * db + i, k * db + j);
            }
            out.set(i, j, sum);
        }
    }
    return out;
}
auto partial_transpose(const StateMatrix& rho, std::size_t da, std::size_t db) -> Out {
    if (da == 0 || db == 0 || da > largest || db > largest || da * db != rho.dimension()) {
        return domain();
    }
    StateMatrix out(rho.dimension());
    for (std::size_t i = 0; i < rho.dimension(); ++i) {
        for (std::size_t j = 0; j < rho.dimension(); ++j) {
            out.set(i / db * db + j % db, j / db * db + i % db, rho.at(i, j));
        }
    }
    return out;
}
auto negativity(const StateMatrix& rho, std::size_t da, std::size_t db) -> Result<double> {
    if (!is_density_matrix(rho)) {
        return domain<double>();
    }
    return partial_transpose(rho, da, db).and_then(hermitian_spectrum).transform([](const HermitianSpectrum& s) {
        return std::transform_reduce(s.values.begin(), s.values.end(), 0.0, std::plus{}, [](double x) { return std::max(0.0, -x); });
    });
}
auto mutual_information(const StateMatrix& rho, std::size_t da, std::size_t db) -> Result<double> {
    const auto a = partial_trace(rho, da, db, true).and_then(von_neumann_entropy);
    const auto b = partial_trace(rho, da, db, false).and_then(von_neumann_entropy);
    const auto both = von_neumann_entropy(rho);
    return a && b && both ? Result<double>{std::max(0.0, *a + *b - *both)} : domain<double>();
}
auto concurrence(const StateMatrix& rho) -> Result<double> {
    const auto s = spectrum_of_state(rho);
    if (!s || rho.dimension() != 4) {
        return domain<double>();
    }
    // sqrt(rho) (Y x Y) rho* (Y x Y) sqrt(rho) = A A+ with A = sqrt(rho) (Y x Y) sqrt(rho)*.
    const StateMatrix root = root_of(*s);
    StateMatrix flipped(4);
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            flipped.set(3 - i, j, (i == 0 || i == 3 ? -1.0 : 1.0) * std::conj(root.at(i, j)));
        }
    }
    const StateMatrix a = times(root, flipped);
    return singular_values(a).transform([](const std::vector<double>& p) {
        return std::clamp(2 * std::ranges::max(p) - std::ranges::fold_left(p, 0.0, std::plus{}), 0.0, 1.0);
    });
}
auto entanglement_of_formation(const StateMatrix& rho) -> Result<double> {
    return concurrence(rho).transform([](double c) {
        // (1 - sqrt(1 - c^2)) / 2 without cancellation.
        const double low = c * c / 2 / (1 + std::sqrt((1 - c) * (1 + c)));
        return entropy_of({low, 1 - low});
    });
}
auto schmidt_coefficients(std::span<const cd> psi, std::size_t da, std::size_t db) -> Result<std::vector<double>> {
    if (da == 0 || db == 0 || da > largest || db > largest || da * db != psi.size()) {
        return domain<std::vector<double>>();
    }
    return pure_state(psi).and_then([&](const StateMatrix& rho) { return partial_trace(rho, da, db, da <= db); })
        .and_then(hermitian_spectrum)
        .transform([](const HermitianSpectrum& s) {
            std::vector<double> out;
            std::ranges::transform(s.values | std::views::reverse, std::back_inserter(out), [](double p) { return std::sqrt(std::max(0.0, p)); });
            return out;
        });
}

// --- Channels ----------------------------------------------------------------

auto apply_channel(const Channel& kraus, const StateMatrix& rho) -> Out {
    const auto n = channel_dimension(kraus);
    if (!n || *n != rho.dimension()) {
        return domain();
    }
    StateMatrix out(*n);
    for (const StateMatrix& k : kraus) {
        out = plus(std::move(out), times(times(k, rho), k.adjoint()));
    }
    return out;
}
namespace {
auto channel_of(std::initializer_list<std::vector<std::vector<cd>>> operators) -> Result<Channel> {
    return try_transform(operators, StateMatrix::from_rows);
}
}  // namespace
auto depolarizing_channel(double p) -> Result<Channel> {
    if (!(p >= 0 && p <= 1)) {
        return domain<Channel>();
    }
    const double a = std::sqrt(1 - 0.75 * p);
    const double b = std::sqrt(p) / 2;
    return channel_of({{{a, 0}, {0, a}}, {{0, b}, {b, 0}}, {{0, -b * i_unit}, {b * i_unit, 0}}, {{b, 0}, {0, -b}}});
}
auto amplitude_damping_channel(double p) -> Result<Channel> {
    if (!(p >= 0 && p <= 1)) {
        return domain<Channel>();
    }
    return channel_of({{{1, 0}, {0, std::sqrt(1 - p)}}, {{0, std::sqrt(p)}, {0, 0}}});
}
auto phase_damping_channel(double p) -> Result<Channel> {
    if (!(p >= 0 && p <= 1)) {
        return domain<Channel>();
    }
    return channel_of({{{1, 0}, {0, std::sqrt(1 - p)}}, {{0, 0}, {0, std::sqrt(p)}}});
}
auto choi_matrix(const Channel& kraus) -> Out {
    const auto n = channel_dimension(kraus);
    if (!n) {
        return domain();
    }
    if (*n * *n > largest) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    // The sum of |K>><<K| for the vectors with the entries K_ai at (i, a).
    StateMatrix out(*n * *n);
    return try_for_each(kraus, [&](const StateMatrix& k) {
        std::vector<cd> v;
        for (std::size_t i = 0; i < *n; ++i) {
            for (std::size_t a = 0; a < *n; ++a) {
                v.push_back(k.at(a, i));
            }
        }
        return StateMatrix::outer(v, v).transform([&](const StateMatrix& product) { out = plus(std::move(out), product); });
    }).transform([&] { return std::move(out); });
}

// --- Dynamics ----------------------------------------------------------------

auto evolve_state(const StateMatrix& hamiltonian, const StateMatrix& rho, double time) -> Out {
    if (!std::isfinite(time) || rho.dimension() != hamiltonian.dimension() || !good(rho)) {
        return domain();
    }
    return hermitian_function(hamiltonian, [time](double e) { return std::polar(1.0, -e * time); }).transform([&](const StateMatrix& u) {
        return times(times(u, rho), u.adjoint());
    });
}
auto lindblad_generator(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps, const StateMatrix& rho) -> Out {
    const auto g = generator(hamiltonian, jumps);
    return g && good(rho) && rho.dimension() == hamiltonian.dimension() ? Out{std::invoke(*g, rho)} : domain();
}
auto lindblad_evolve(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps, const StateMatrix& rho, double time) -> Out {
    const auto g = generator(hamiltonian, jumps);
    if (!g || !is_density_matrix(rho) || rho.dimension() != hamiltonian.dimension() || !std::isfinite(time) || time < 0) {
        return domain();
    }
    const double steps = std::ceil(g->bound() * time);
    if (!(steps <= 1e6)) {
        return make_error<StateMatrix>(MathError::not_converged);
    }
    StateMatrix state = rho;
    const double h = steps == 0 ? 0.0 : time / steps;
    for (double s = 0; s < steps; ++s) {
        // The norm of h times the generator is at most 1: the terms fall like 1 / k!.
        StateMatrix term = state;
        for (int k = 1; k <= 20; ++k) {
            term = std::invoke(*g, term).scaled(h / k);
            state = plus(std::move(state), term);
        }
        // The trace is conserved up to rounding, which is taken out so that it does not add up.
        state = plus(state, state.adjoint()).scaled(0.5 / state.trace().real());
    }
    return state;
}
auto lindblad_steady_state(const StateMatrix& hamiltonian, std::span<const StateMatrix> jumps) -> Out {
    const auto g = generator(hamiltonian, jumps);
    const std::size_t n = hamiltonian.dimension();
    if (!g) {
        return domain();
    }
    if (n > 16) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    // The generator as a matrix M on vectors of n^2 numbers.
    const std::size_t size = n * n;
    StateMatrix m(size);
    for (std::size_t column = 0; column < size; ++column) {
        StateMatrix unit(n);
        unit.set(column / n, column % n, 1.0);
        const StateMatrix image = std::invoke(*g, unit);
        for (std::size_t i = 0; i < size; ++i) {
            m.set(i, column, image.at(i / n, i % n));
        }
    }
    // The trace of an image is 0, so the row of the trace is a left null vector of M. Adding
    // scale |1><1|, where |1> is the unit matrix as a vector, therefore gives a matrix that is
    // regular exactly when the steady state is unique, and that maps it to scale |1>. This keeps
    // the condition of M itself, where M+ M would square it.
    const double norm = largest_row_sum(m);
    const double scale = norm > 0 ? norm / static_cast<double>(n) : 1.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const std::size_t row = i * (n + 1);
            const std::size_t column = j * (n + 1);
            m.set(row, column, m.at(row, column) + scale);
        }
    }
    const auto inverted = inverse(m);
    // The entries of M carry rounding errors, which the condition number magnifies.
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    if (!inverted || !(epsilon * largest_row_sum(m) * largest_row_sum(*inverted) <= steady_state_accuracy)) {
        return domain();
    }
    StateMatrix rho(n);
    for (std::size_t i = 0; i < size; ++i) {
        cd value = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            value += inverted->at(i, j * (n + 1));
        }
        rho.set(i / n, i % n, value);
    }
    const cd trace = rho.trace();
    if (std::abs(trace) < 1e-9) {
        return make_error<StateMatrix>(MathError::not_converged);
    }
    rho = rho.scaled(1.0 / trace);
    rho = plus(rho, rho.adjoint()).scaled(0.5);
    return is_density_matrix(rho) ? Out{rho} : make_error<StateMatrix>(MathError::not_converged);
}

// --- Second quantization -----------------------------------------------------

auto fermion_annihilation(std::int64_t modes, std::int64_t k) -> Out {
    if (modes < 1 || k < 0 || k >= modes) {
        return domain();
    }
    if (modes > 9) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    const std::size_t states = std::size_t{1} << static_cast<unsigned>(modes);
    const std::size_t bit = std::size_t{1} << static_cast<unsigned>(modes - 1 - k);
    StateMatrix out(states);
    for (std::size_t s = 0; s < states; ++s) {
        if ((s & bit) != 0) {
            // The sign counts the occupied modes before k, which are the bits above.
            out.set(s ^ bit, s, std::popcount(s / bit / 2) % 2 == 0 ? 1.0 : -1.0);
        }
    }
    return out;
}
auto boson_annihilation(std::int64_t levels) -> Out {
    if (levels < 1) {
        return domain();
    }
    if (levels > static_cast<std::int64_t>(largest)) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    StateMatrix out(static_cast<std::size_t>(levels));
    for (std::size_t n = 1; n < out.dimension(); ++n) {
        out.set(n - 1, n, std::sqrt(static_cast<double>(n)));
    }
    return out;
}
auto fermion_quadratic(const StateMatrix& h) -> Out {
    if (!hermitian(h)) {
        return domain();
    }
    const auto modes = static_cast<std::int64_t>(h.dimension());
    if (modes > 9) {
        return make_error<StateMatrix>(MathError::overflow);
    }
    const auto annihilation = [modes](std::int64_t k) { return fermion_annihilation(modes, k); };
    return try_transform(std::views::iota(std::int64_t{0}, modes), annihilation).transform([&](const std::vector<StateMatrix>& c) {
        StateMatrix out(std::size_t{1} << static_cast<unsigned>(modes));
        for (const auto& [i, ci] : std::views::zip(std::views::iota(std::size_t{0}), c)) {
            const StateMatrix create = ci.adjoint();
            for (const auto& [x, cj] : std::views::zip(h.row(i), c)) {
                if (x != 0.0) {
                    out = plus(std::move(out), times(create, cj), x);
                }
            }
        }
        return out;
    });
}

// --- Dirac -------------------------------------------------------------------

auto dirac_gamma(std::int64_t mu) -> Out {
    if (mu < 0 || mu == 4 || mu > 5) {
        return domain();
    }
    return space_time_gammas(SpinorBasis::dirac).transform([&](const std::array<ComplexMatrix, 5>& all) {
        const ComplexMatrix& g = all[static_cast<std::size_t>(std::min<std::int64_t>(mu, 4))];
        StateMatrix out(g.rows());
        for (std::size_t i = 0; i < g.rows(); ++i) {
            for (std::size_t j = 0; j < g.cols(); ++j) {
                // Whole numbers.
                out.set(i, j, {static_cast<double>(g.at(i, j).real().numerator()), static_cast<double>(g.at(i, j).imag().numerator())});
            }
        }
        return out;
    });
}
auto dirac_spinor(double mass, const std::array<double, 3>& momentum, bool up) -> Result<std::array<cd, 4>> {
    using Spinor = std::array<cd, 4>;
    const auto [x, y, z] = momentum;
    const double energy = std::hypot(mass, std::hypot(x, y, z));
    if (!(mass > 0) || !std::isfinite(energy)) {
        return domain<Spinor>();
    }
    // sqrt(E + m) (chi, sigma.p / (E + m) chi).
    const double n = std::sqrt(energy + mass);
    return up ? Spinor{n, 0.0, z / n, cd{x, y} / n} : Spinor{0.0, n, cd{x, -y} / n, -z / n};
}
auto dirac_hydrogen_level(double z, std::int64_t n, std::int64_t k, double alpha) -> Result<double> {
    if (!(z > 0) || !(alpha > 0) || n < 1 || k < 1 || k > n || !(z * alpha < static_cast<double>(k))) {
        return domain<double>();
    }
    const double g = z * alpha;
    const auto kd = static_cast<double>(k);
    const double root = std::sqrt((kd - g) * (kd + g));
    const double ratio = g / (static_cast<double>(n) - kd + root);
    // (1 + ratio^2)^(-1/2) - 1 without cancellation.
    const double w = std::sqrt(1 + ratio * ratio);
    return -ratio * ratio / (w * (1 + w));
}

}  // namespace nimblecas
