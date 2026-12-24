// Iterative methods of nimblecas.eigensolve.
// @author Olumuyiwa Oluwasanmi

module nimblecas.eigensolve;

import std;
import nimblecas.core;

namespace nimblecas {

using namespace eigen_detail;

namespace {

// The problem as the methods use it: checked products, the inner product and the norm estimates.
// An operator that returns the wrong size or a non-finite value leaves `failed` set, and the
// method that meets it gives up.
struct Kernel {
    const EigenProblem& p;
    std::mt19937_64 random;
    double a_norm = 0.0;  // the largest |A x| / |x| seen
    double b_norm = 0.0;
    double floor = 0.0;  // the residual that the rounding of a shifted solve leaves
    std::optional<MathError> failed;
    std::optional<double> inverse_mass_root;

    Kernel(const EigenProblem& problem, const EigenOptions& options) : p(problem), random(options.seed) {
        // The norms that residuals are measured against must be those of the operators, not of
        // the few (perhaps tiny) eigenvalues wanted: start them from two random vectors.
        for (int i = 0; i < 2 && p.apply && p.size > 0; ++i) {
            const ComplexVector x = random_vector();
            a(x);
            b(x);
        }
    }

    auto checked(ComplexVector y) -> ComplexVector {
        if (y.size() != p.size || !finite(y)) {
            failed = MathError::domain_error;
            return ComplexVector(p.size);
        }
        return y;
    }
    auto a(std::span<const ComplexDouble> x) -> ComplexVector {
        ComplexVector y = checked(p.apply(x));
        const double n = norm2(x);
        a_norm = n > 0.0 ? std::max(a_norm, norm2(y) / n) : a_norm;
        return y;
    }
    auto b(std::span<const ComplexDouble> x) -> ComplexVector {
        ComplexVector y = p.mass ? checked(p.mass(x)) : ComplexVector(x.begin(), x.end());
        const double n = norm2(x);
        b_norm = n > 0.0 ? std::max(b_norm, norm2(y) / n) : b_norm;
        return y;
    }
    auto solve(ComplexDouble shift, std::span<const ComplexDouble> r) -> ComplexVector {
        floor = std::max(floor, 64.0 * kEps * std::abs(shift) * (p.mass ? b_norm : 1.0));
        auto x = p.solve(shift, r);
        if (!x) {
            failed = x.error();
            return ComplexVector(p.size);
        }
        return checked(std::move(*x));
    }
    auto mass_solve(std::span<const ComplexDouble> r) -> ComplexVector { return checked(p.mass_solve(r)); }

    [[nodiscard]] auto weighted() const -> bool { return p.hermitian && static_cast<bool>(p.mass); }
    // The image of x under the matrix of the inner product.
    auto metric(std::span<const ComplexDouble> x) -> ComplexVector {
        return weighted() ? b(x) : ComplexVector(x.begin(), x.end());
    }
    auto uniform() -> double { return static_cast<double>(random() >> 11) * 0x1p-52 - 1.0; }
    auto random_vector() -> ComplexVector {
        ComplexVector x(p.size);
        for (ComplexDouble& z : x) {
            z = uniform();  // real, so that a real problem stays real
        }
        return x;
    }
};

// Vectors orthonormal in the inner product of the kernel, with their images under its matrix.
struct Basis {
    std::vector<ComplexVector> v;
    std::vector<ComplexVector> mv;

    [[nodiscard]] auto size() const -> std::size_t { return v.size(); }
    // Removes from w its components along the basis, twice, and returns the coefficients.
    auto project(ComplexVector& w) const -> ComplexVector {
        ComplexVector h(v.size());
        for (int pass = 0; pass < 2; ++pass) {
            for (std::size_t i = 0; i < v.size(); ++i) {
                const ComplexDouble c = dot(mv[i], w);
                axpy(-c, v[i], w);
                h[i] += c;
            }
        }
        return h;
    }
    // Adds the direction of w that is new; false if there is none.
    auto extend(Kernel& k, ComplexVector w) -> bool {
        const double before = norm2(w);
        project(w);
        const double after = norm2(w);
        if (!(after > 1e-10 * before) || !std::isfinite(after)) {
            return false;
        }
        scale(w, 1.0 / after);
        project(w);  // a direction that was mostly cancelled is orthogonal only after this
        ComplexVector m = k.metric(w);
        const double length = std::sqrt(std::max(0.0, dot(w, m).real()));
        if (!(length > 0.0) || !std::isfinite(length)) {
            return false;
        }
        scale(w, 1.0 / length);
        scale(m, 1.0 / length);
        v.push_back(std::move(w));
        mv.push_back(std::move(m));
        return true;
    }
    auto extend_randomly(Kernel& k) -> bool {
        for (int attempt = 0; attempt < 3 && v.size() < k.p.size; ++attempt) {
            if (extend(k, k.random_vector())) {
                return true;
            }
        }
        return false;
    }
};

// Sum of c_i v_i.
auto combine(std::span<const ComplexVector> v, std::span<const ComplexDouble> c, std::size_t n) -> ComplexVector {
    ComplexVector x(n);
    for (const auto [vi, ci] : std::views::zip(v, c)) {
        axpy(ci, vi, x);
    }
    return x;
}

// The basis v q_j for the first `count` columns of q.
auto rotate(const std::vector<ComplexVector>& v, const DenseMatrix& q, std::size_t count, std::size_t n)
    -> std::vector<ComplexVector> {
    std::vector<ComplexVector> out(count, ComplexVector(n));
    for (std::size_t j = 0; j < count; ++j) {
        for (std::size_t i = 0; i < v.size(); ++i) {
            axpy(q(i, j), v[i], out[j]);
        }
    }
    return out;
}

// Smaller is more wanted.
auto key(const EigenTarget& target, ComplexDouble z) -> double {
    if (!finite(z)) {
        return std::numeric_limits<double>::infinity();
    }
    switch (target.which) {
        case Which::largest_magnitude: return -std::abs(z);
        case Which::largest_real: return -z.real();
        case Which::smallest_real: return z.real();
        case Which::nearest: return std::abs(z - target.shift);
    }
    return 0.0;
}
auto preferred(const EigenTarget& target, ComplexDouble x, ComplexDouble y) -> bool {
    const double a = key(target, x);
    const double b = key(target, y);
    return a < b || (a == b && x.imag() > y.imag());
}

// The Schur form of a small matrix, the wanted eigenvalues first. For a Hermitian matrix it is
// its eigendecomposition. `value` maps an eigenvalue of h to one of the problem.
template <class Value>
auto ritz(DenseMatrix h, bool hermitian, const EigenTarget& target, const Value& value) -> Result<Schur> {
    const std::size_t n = h.rows();
    const auto before = [&](ComplexDouble x, ComplexDouble y) { return preferred(target, value(x), value(y)); };
    if (!hermitian) {
        auto s = schur_decomposition(h);
        if (s) {
            reorder(*s, before);
        }
        return s;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            const ComplexDouble mean = 0.5 * (h(i, j) + std::conj(h(j, i)));
            h(i, j) = mean;
            h(j, i) = std::conj(mean);
        }
    }
    auto e = jacobi_eigen(h);
    if (!e) {
        return make_error<Schur>(e.error());
    }
    std::ranges::stable_sort(e->pairs, before, &EigenPair::value);
    Schur s{.q = DenseMatrix(n, n), .t = DenseMatrix(n, n)};
    for (std::size_t j = 0; j < n; ++j) {
        s.t(j, j) = e->pairs[j].value;
        for (std::size_t i = 0; i < n; ++i) {
            s.q(i, j) = e->pairs[j].vector[i];
        }
    }
    return s;
}

struct Candidate {
    EigenPair pair;
    bool converged = false;
};

// The pair of x, its residual from the operators, and whether it meets the tolerance. For a
// Hermitian problem the value is the Rayleigh quotient, whatever `value` says.
auto examine(Kernel& k, ComplexVector x, ComplexDouble value, double tolerance) -> Candidate {
    const double length = norm2(x);
    if (!(length > 0.0) || !std::isfinite(length)) {
        return {};
    }
    scale(x, 1.0 / length);
    const ComplexVector ax = k.a(x);
    const ComplexVector bx = k.b(x);
    if (k.p.hermitian) {
        value = dot(x, ax).real() / dot(x, bx).real();
    }
    if (!finite(value)) {
        return {};
    }
    ComplexVector r = ax;
    axpy(-value, bx, r);
    const double residual = norm2(r);
    // Beyond the largest double both sides are infinite, and the comparison says nothing.
    const double allowed = tolerance * (k.a_norm + std::abs(value) * (k.p.mass ? k.b_norm : 1.0)) + k.floor;
    const bool converged = !k.failed && std::isfinite(allowed) && residual <= allowed;
    return {{.value = value, .vector = std::move(x), .residual = residual}, converged};
}

// The interval proved by the residual: |lambda - value| <= |r|_{B^-1} / |x|_B.
auto enclose(Kernel& k, EigenPair& pair) -> void {
    if (!k.p.hermitian || (k.p.mass && !k.p.mass_solve)) {
        return;
    }
    const ComplexVector ax = k.a(pair.vector);
    const ComplexVector bx = k.b(pair.vector);
    const double rounding = 16.0 * std::sqrt(static_cast<double>(k.p.size)) * kEps *
                            (norm2(ax) + std::abs(pair.value) * norm2(bx));
    double radius = pair.residual + rounding;
    if (k.p.mass) {
        if (!k.inverse_mass_root) {
            // The norm of B^{-1/2}, by power iteration: it scales the rounding error.
            ComplexVector x = k.random_vector();
            double top = 0.0;
            for (int i = 0; i < 40; ++i) {
                scale(x, 1.0 / norm2(x));
                x = k.mass_solve(x);
                top = std::max(top, norm2(x));
            }
            k.inverse_mass_root = std::sqrt(top);
        }
        ComplexVector r = ax;
        axpy(-pair.value, bx, r);
        const double weighted = std::sqrt(std::max(0.0, dot(r, k.mass_solve(r)).real()));
        radius = (weighted + 2.0 * *k.inverse_mass_root * rounding) / std::sqrt(dot(pair.vector, bx).real());
    }
    if (!k.failed && std::isfinite(radius)) {
        pair.enclosure = EigenInterval{pair.value.real() - radius, pair.value.real() + radius};
    }
}

auto finished(Kernel& k, std::vector<EigenPair> pairs, std::size_t iterations) -> Result<EigenSpectrum> {
    for (EigenPair& pair : pairs) {
        enclose(k, pair);
    }
    if (k.failed) {
        return make_error<EigenSpectrum>(*k.failed);
    }
    return EigenSpectrum{.pairs = std::move(pairs), .iterations = iterations};
}

// What every method requires of its arguments, including a test of claimed symmetry.
auto validate(const EigenProblem& p, std::size_t wanted, EigenTarget target, const EigenOptions& o,
              bool needs_solve) -> std::optional<MathError> {
    if (p.size == 0 || !p.apply || wanted == 0 || wanted > p.size || !(o.tolerance > 0.0 && o.tolerance < 1.0) ||
        o.max_iterations == 0 || !finite(target.shift) || (needs_solve && !p.solve) ||
        (p.hermitian && target.which == Which::nearest && target.shift.imag() != 0.0)) {
        return MathError::domain_error;
    }
    if (!p.hermitian) {
        return std::nullopt;
    }
    Kernel k(p, o);
    const auto symmetric = [&](const auto& op) {
        const ComplexVector x = k.random_vector();
        const ComplexVector y = k.random_vector();
        const ComplexVector fx = op(x);
        const ComplexVector fy = op(y);
        const double size = norm2(fx) * norm2(y) + norm2(fy) * norm2(x);
        return std::abs(dot(y, fx) - std::conj(dot(x, fy))) <= 1e-10 * size;
    };
    if (!symmetric([&](const ComplexVector& x) { return k.a(x); })) {
        return MathError::domain_error;
    }
    if (p.mass) {
        const ComplexVector x = k.random_vector();
        if (!symmetric([&](const ComplexVector& v) { return k.b(v); }) || !(dot(x, k.b(x)).real() > 0.0)) {
            return MathError::domain_error;
        }
    }
    return k.failed;
}

// The operator of a Krylov method and the map from its eigenvalues back to the problem's.
struct Transform {
    bool invert;
    ComplexDouble shift;

    static auto of(const EigenTarget& target) -> Transform {
        return {target.which == Which::nearest, target.shift};
    }
    [[nodiscard]] auto usable(const EigenProblem& p) const -> bool {
        return invert ? static_cast<bool>(p.solve) : !p.mass || static_cast<bool>(p.mass_solve);
    }
    auto apply(Kernel& k, const ComplexVector& v) const -> ComplexVector {
        if (invert) {
            return k.solve(shift, k.b(v));
        }
        return k.p.mass ? k.mass_solve(k.a(v)) : k.a(v);
    }
    [[nodiscard]] auto value(ComplexDouble nu) const -> ComplexDouble { return invert ? shift + 1.0 / nu : nu; }
};

auto orthogonal(Kernel& k, const std::vector<EigenPair>& pairs) -> bool {
    Basis seen;
    return std::ranges::all_of(pairs, [&](const EigenPair& pair) {
        ComplexVector w = pair.vector;
        const double before = norm2(w);
        seen.project(w);
        return norm2(w) > 0.7 * before && seen.extend(k, pair.vector);
    });
}

// Krylov-Schur: the decomposition OP V = V H + v b^T, expanded to m columns and contracted to the
// Schur vectors of the wanted eigenvalues.
auto krylov(Kernel& k, std::size_t wanted, EigenTarget target, const EigenOptions& options)
    -> Result<std::vector<EigenPair>> {
    using Out = std::vector<EigenPair>;
    const std::size_t n = k.p.size;
    const Transform t = Transform::of(target);
    const std::size_t m = std::min(
        n, options.subspace != 0 ? std::max(options.subspace, wanted + 2)
                                 : std::max(2 * wanted + 10, std::size_t{24}));
    if (m > kMaxDenseSize) {
        return make_error<Out>(MathError::not_implemented);
    }
    Basis basis;
    DenseMatrix h(m, m);
    ComplexVector b(m);
    Basis first;
    if (!first.extend_randomly(k)) {
        return make_error<Out>(k.failed.value_or(MathError::not_converged));
    }
    std::optional<ComplexVector> next = first.v.front();
    std::optional<std::vector<double>> locked;  // keys of the pairs a fresh start must not beat
    for (std::size_t restart = 0; restart < options.max_iterations; ++restart) {
        while (basis.size() < m && next) {
            const std::size_t p = basis.size();
            basis.mv.push_back(k.metric(*next));
            basis.v.push_back(std::move(*next));
            next.reset();
            for (std::size_t j = 0; j < p; ++j) {
                h(p, j) = b[j];
            }
            ComplexVector w = t.apply(k, basis.v.back());
            const double before = norm2(w);
            const ComplexVector c = basis.project(w);
            for (std::size_t i = 0; i <= p; ++i) {
                h(i, p) = c[i];
            }
            std::ranges::fill(b, 0.0);
            const ComplexVector mw = k.metric(w);
            const double beta = std::sqrt(std::max(0.0, dot(w, mw).real()));
            if (p + 1 < n && beta > 64.0 * kEps * before) {
                b[p] = beta;
                scale(w, 1.0 / beta);
                // A direction that was mostly cancelled is orthogonal only after this.
                basis.project(w);
                scale(w, 1.0 / std::sqrt(dot(w, k.metric(w)).real()));
                next = std::move(w);
            } else if (basis.size() < n) {
                // An invariant subspace: go on with a fresh direction.
                Basis copy = basis;
                if (copy.extend_randomly(k)) {
                    next = std::move(copy.v.back());
                }
            }
        }
        if (k.failed) {
            return make_error<Out>(*k.failed);
        }
        const std::size_t p = basis.size();
        DenseMatrix square_part(p, p);
        for (std::size_t i = 0; i < p; ++i) {
            std::ranges::copy(h.row(i).first(p), square_part.row(i).begin());
        }
        const auto s = ritz(std::move(square_part), k.p.hermitian, target,
                            [&](ComplexDouble nu) { return t.value(nu); });
        if (!s) {
            return make_error<Out>(s.error());
        }
        basis.v = rotate(basis.v, s->q, p, n);
        basis.mv = rotate(basis.mv, s->q, p, n);
        ComplexVector turned(m);
        for (std::size_t j = 0; j < p; ++j) {
            for (std::size_t i = 0; i < p; ++i) {
                turned[j] += b[i] * s->q(i, j);
            }
        }
        Out pairs;
        for (std::size_t j = 0; j < std::min(p, wanted + 1); ++j) {
            const ComplexVector y = triangular_eigenvector(s->t, j);
            Candidate c = examine(k, combine(basis.v, y, n), t.value(s->t(j, j)), options.tolerance);
            if (!c.converged) {
                break;
            }
            pairs.push_back(std::move(c.pair));
        }
        const std::size_t converged = pairs.size();
        std::size_t keep = std::min(p - 1, converged + std::max<std::size_t>(1, (p - converged) / 2));
        if (converged >= wanted) {
            std::vector<double> keys;
            for (std::size_t j = 0; j < wanted; ++j) {
                keys.push_back(key(target, pairs[j].value));
            }
            const double slack = std::sqrt(options.tolerance) * 1e-2;
            const bool unbeaten =
                locked && converged > wanted &&
                std::ranges::equal(keys, *locked, [&](double now, double then) {
                    return now >= then - slack * (1.0 + std::abs(then));
                });
            if (p == n || unbeaten) {
                pairs.resize(wanted);
                std::ranges::stable_sort(pairs, [&](ComplexDouble x, ComplexDouble y) { return preferred(target, x, y); },
                                         &EigenPair::value);
                if (k.p.hermitian && !orthogonal(k, pairs)) {
                    return make_error<Out>(MathError::not_converged);
                }
                return pairs;
            }
            if (!locked || converged > wanted) {
                // Keep what was found and look again from a new random vector: a multiple
                // eigenvalue shows only one copy to one start vector.
                locked = keys;
                keep = wanted;
                next.reset();
            }
        }
        if (p == n && converged < wanted && !next) {
            keep = converged;  // rounding left the full space inaccurate: rebuild the rest
        }
        basis.v.resize(keep);
        basis.mv.resize(keep);
        h = DenseMatrix(m, m);
        std::ranges::fill(b, 0.0);
        for (std::size_t i = 0; i < keep; ++i) {
            std::ranges::copy(s->t.row(i).first(keep), h.row(i).begin());
            b[i] = i < converged || !next ? ComplexDouble{} : turned[i];
        }
        if (!next) {
            Basis copy = basis;
            if (copy.extend_randomly(k)) {
                next = std::move(copy.v.back());
            }
        }
    }
    return make_error<Out>(k.failed.value_or(MathError::not_converged));
}

auto run_krylov(const EigenProblem& problem, std::size_t wanted, EigenTarget target, const EigenOptions& options)
    -> Result<EigenSpectrum> {
    if (const auto error = validate(problem, wanted, target, options, target.which == Which::nearest)) {
        return make_error<EigenSpectrum>(*error);
    }
    if (!Transform::of(target).usable(problem)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    Kernel k(problem, options);
    auto pairs = krylov(k, wanted, target, options);
    if (!pairs) {
        return make_error<EigenSpectrum>(pairs.error());
    }
    return finished(k, std::move(*pairs), 0);
}

// Lanczos without restarts. Orthogonality is kept only against Ritz vectors that have converged,
// which is where rounding destroys it.
auto selective_lanczos(Kernel& k, std::size_t wanted, EigenTarget target, const EigenOptions& options)
    -> Result<EigenSpectrum> {
    const std::size_t n = k.p.size;
    const Transform t = Transform::of(target);
    const std::size_t limit = std::min(n, options.subspace != 0 ? options.subspace : options.max_iterations);
    Basis start;
    if (!start.extend_randomly(k)) {
        return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
    }
    std::vector<ComplexVector> q{start.v.front()};
    std::vector<ComplexVector> mq{start.mv.front()};
    std::vector<double> alpha;
    std::vector<double> beta;
    Basis settled;  // converged Ritz vectors
    double previous = 0.0;
    for (std::size_t j = 0; j < limit; ++j) {
        ComplexVector w = t.apply(k, q[j]);
        const double before = norm2(w);
        alpha.push_back(dot(mq[j], w).real());
        axpy(-alpha.back(), q[j], w);
        if (j > 0) {
            axpy(-previous, q.at(j - 1), w);
        }
        settled.project(w);
        ComplexVector mw = k.metric(w);
        double b = std::sqrt(std::max(0.0, dot(w, mw).real()));
        const bool broke = !(b > 64.0 * kEps * before);
        if (k.failed) {
            return make_error<EigenSpectrum>(*k.failed);
        }
        if (j + 1 >= wanted && ((j + 1) % 5 == 0 || broke || j + 1 == limit)) {
            const auto small = divide_and_conquer(alpha, beta);
            if (!small) {
                return make_error<EigenSpectrum>(small.error());
            }
            double size = 0.0;
            for (const auto& pair : small->pairs) {
                size = std::max(size, std::abs(pair.value));
            }
            std::vector<std::size_t> order(alpha.size());
            std::iota(order.begin(), order.end(), std::size_t{0});
            std::ranges::stable_sort(order, {}, [&](std::size_t i) {
                return key(target, t.value(small->pairs[i].value));
            });
            std::vector<EigenPair> found;
            Basis distinct;
            for (std::size_t i = 0; i < order.size() && found.size() < wanted; ++i) {
                const auto& pair = small->pairs[order[i]];
                Candidate c = examine(k, combine(q, pair.vector, n), t.value(pair.value), options.tolerance);
                if (!c.converged) {
                    break;
                }
                // A second copy of a Ritz pair already taken is rounding, not an eigenvalue.
                ComplexVector w_new = c.pair.vector;
                distinct.project(w_new);
                if (norm2(w_new) > 0.7 && distinct.extend(k, c.pair.vector)) {
                    found.push_back(std::move(c.pair));
                }
            }
            if (found.size() == wanted) {
                return finished(k, std::move(found), j + 1);
            }
            settled = {};
            for (const auto& pair : small->pairs) {
                if (b * std::abs(pair.vector.back()) <= std::sqrt(kEps) * size) {
                    settled.extend(k, combine(q, pair.vector, n));
                }
            }
            // Both vectors of the recurrence are purged, or the loss comes straight back.
            settled.project(q[j]);
            mq[j] = k.metric(q[j]);
            const double length = std::sqrt(std::max(0.0, dot(q[j], mq[j]).real()));
            if (length > 0.5) {
                scale(q[j], 1.0 / length);
                scale(mq[j], 1.0 / length);
            }
            settled.project(w);
            mw = k.metric(w);
            b = std::sqrt(std::max(0.0, dot(w, mw).real()));
        }
        if (j + 1 == limit) {
            break;
        }
        if (broke) {
            Basis all{q, mq};
            if (!all.extend_randomly(k)) {
                break;
            }
            w = all.v.back();
            mw = all.mv.back();
            beta.push_back(0.0);
            previous = 0.0;
        } else {
            scale(w, 1.0 / b);
            scale(mw, 1.0 / b);
            beta.push_back(b);
            previous = b;
        }
        q.push_back(std::move(w));
        mq.push_back(std::move(mw));
    }
    return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
}

// One step function iterated on one vector until the residual is small.
template <class Step>
auto iterate(Kernel& k, ComplexVector x, const Step& step, const EigenOptions& options) -> Result<EigenPair> {
    for (std::size_t it = 0; it < options.max_iterations; ++it) {
        const double length = norm2(x);
        if (!(length > 0.0) || !std::isfinite(length)) {
            break;
        }
        scale(x, 1.0 / length);
        const ComplexVector ax = k.a(x);
        const ComplexVector bx = k.b(x);
        const ComplexDouble denominator = dot(x, bx);
        const ComplexDouble value = denominator == ComplexDouble{} ? ComplexDouble{} : dot(x, ax) / denominator;
        Candidate c = examine(k, x, value, options.tolerance);
        if (c.converged) {
            enclose(k, c.pair);
            return k.failed ? make_error<EigenPair>(*k.failed) : Result<EigenPair>{std::move(c.pair)};
        }
        x = step(x, c.pair.value);
        if (k.failed) {
            return make_error<EigenPair>(*k.failed);
        }
    }
    return make_error<EigenPair>(k.failed.value_or(MathError::not_converged));
}

// A few steps of GMRES from zero.
template <class Map>
auto gmres_steps(const Map& op, const ComplexVector& rhs, std::size_t steps) -> ComplexVector {
    const double size = norm2(rhs);
    if (!(size > 0.0)) {
        return ComplexVector(rhs.size());
    }
    std::vector<ComplexVector> v{rhs};
    scale(v.front(), 1.0 / size);
    std::vector<ComplexVector> r;  // columns of the triangular factor
    std::vector<std::pair<ComplexDouble, ComplexDouble>> rotations;
    ComplexVector g{size};
    for (std::size_t j = 0; j < steps; ++j) {
        ComplexVector w = op(v[j]);
        ComplexVector h(j + 2);
        for (std::size_t i = 0; i <= j; ++i) {
            h[i] = dot(v[i], w);
            axpy(-h[i], v[i], w);
        }
        const double next = norm2(w);
        h.back() = next;
        for (std::size_t i = 0; i < rotations.size(); ++i) {
            const auto [c, s] = rotations[i];
            const ComplexDouble x = h[i];
            const ComplexDouble y = h.at(i + 1);
            h[i] = c * x + s * y;
            h.at(i + 1) = -std::conj(s) * x + std::conj(c) * y;
        }
        const double length = std::hypot(std::abs(h[j]), next);
        if (!(length > 1e-14 * size)) {
            break;
        }
        const ComplexDouble c = std::conj(h[j]) / length;
        const ComplexDouble s = next / length;
        rotations.emplace_back(c, s);
        h[j] = length;
        h.resize(j + 1);
        g.push_back(-std::conj(s) * g[j]);
        g[j] *= c;
        r.push_back(std::move(h));
        if (!(next > 1e-14 * size)) {
            break;
        }
        scale(w, 1.0 / next);
        v.push_back(std::move(w));
    }
    ComplexVector y(r.size());
    for (std::size_t i = r.size(); i-- > 0;) {
        ComplexDouble sum = g[i];
        for (std::size_t j = i + 1; j < r.size(); ++j) {
            sum -= r[j][i] * y[j];
        }
        y[i] = sum / r[i][i];
    }
    return combine(v, y, rhs.size());
}

}  // namespace

auto power_iteration(const EigenProblem& problem, const EigenOptions& options) -> Result<EigenPair> {
    if (const auto error = validate(problem, 1, {}, options, false)) {
        return make_error<EigenPair>(*error);
    }
    if (problem.mass && !problem.mass_solve) {
        return make_error<EigenPair>(MathError::domain_error);
    }
    Kernel k(problem, options);
    const Transform t{false, {}};
    return iterate(k, k.random_vector(), [&](const ComplexVector& x, ComplexDouble) { return t.apply(k, x); }, options);
}

auto inverse_iteration(const EigenProblem& problem, ComplexDouble shift, const EigenOptions& options)
    -> Result<EigenPair> {
    if (const auto error = validate(problem, 1, {Which::nearest, shift}, options, true)) {
        return make_error<EigenPair>(*error);
    }
    Kernel k(problem, options);
    const Transform t{true, shift};
    return iterate(k, k.random_vector(), [&](const ComplexVector& x, ComplexDouble) { return t.apply(k, x); }, options);
}

auto rayleigh_quotient_iteration(const EigenProblem& problem, std::span<const ComplexDouble> start,
                                 const EigenOptions& options) -> Result<EigenPair> {
    if (const auto error = validate(problem, 1, {}, options, true)) {
        return make_error<EigenPair>(*error);
    }
    if (start.size() != problem.size || !finite(start) || !(norm2(start) > 0.0)) {
        return make_error<EigenPair>(MathError::domain_error);
    }
    Kernel k(problem, options);
    const auto step = [&](const ComplexVector& x, ComplexDouble value) {
        const ComplexVector bx = k.b(x);
        auto y = problem.solve(value, bx);
        if (!y) {
            // The quotient is an eigenvalue to working precision: move off it.
            y = problem.solve(value + std::sqrt(kEps) * (k.a_norm + std::abs(value)), bx);
        }
        if (!y) {
            k.failed = y.error();
            return ComplexVector(problem.size);
        }
        return k.checked(std::move(*y));
    };
    return iterate(k, ComplexVector(start.begin(), start.end()), step, options);
}

auto subspace_iteration(const EigenProblem& problem, std::size_t k_wanted, EigenTarget target,
                        const EigenOptions& options) -> Result<EigenSpectrum> {
    const bool invert = target.which == Which::nearest;
    if (const auto error = validate(problem, k_wanted, target, options, invert)) {
        return make_error<EigenSpectrum>(*error);
    }
    const Transform t = Transform::of(target);
    if (!t.usable(problem) || (!invert && target.which != Which::largest_magnitude)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    Kernel k(problem, options);
    const std::size_t n = problem.size;
    const std::size_t block =
        std::min(n, std::max(options.subspace, k_wanted + std::max<std::size_t>(4, k_wanted)));
    Basis x;
    while (x.size() < block && x.extend_randomly(k)) {
    }
    std::vector<ComplexVector> y;
    for (const auto& v : x.v) {
        y.push_back(t.apply(k, v));
    }
    for (std::size_t it = 1; it <= options.max_iterations; ++it) {
        Basis next;
        for (auto& w : y) {
            next.extend(k, std::move(w));
        }
        while (next.size() < block && next.extend_randomly(k)) {
        }
        std::vector<ComplexVector> image;
        for (const auto& v : next.v) {
            image.push_back(t.apply(k, v));
        }
        const std::size_t p = next.size();
        if (p < k_wanted || k.failed) {
            break;
        }
        DenseMatrix h(p, p);
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                h(i, j) = dot(next.mv[i], image[j]);
            }
        }
        const auto s = ritz(std::move(h), problem.hermitian, target, [&](ComplexDouble nu) { return t.value(nu); });
        if (!s) {
            return make_error<EigenSpectrum>(s.error());
        }
        next.v = rotate(next.v, s->q, p, n);
        std::vector<EigenPair> found;
        for (std::size_t j = 0; j < k_wanted; ++j) {
            const ComplexVector c = triangular_eigenvector(s->t, j);
            Candidate candidate = examine(k, combine(next.v, c, n), t.value(s->t(j, j)), options.tolerance);
            if (!candidate.converged) {
                break;
            }
            found.push_back(std::move(candidate.pair));
        }
        if (found.size() == k_wanted && (!problem.hermitian || orthogonal(k, found))) {
            return finished(k, std::move(found), it);
        }
        y = rotate(image, s->q, p, n);
    }
    return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
}

auto lanczos(const EigenProblem& problem, std::size_t k_wanted, EigenTarget target, const EigenOptions& options,
             Reorthogonalization reorthogonalization) -> Result<EigenSpectrum> {
    if (!problem.hermitian) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    if (reorthogonalization == Reorthogonalization::full) {
        return run_krylov(problem, k_wanted, target, options);
    }
    if (const auto error = validate(problem, k_wanted, target, options, target.which == Which::nearest)) {
        return make_error<EigenSpectrum>(*error);
    }
    if (!Transform::of(target).usable(problem)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    Kernel k(problem, options);
    return selective_lanczos(k, k_wanted, target, options);
}

auto krylov_schur(const EigenProblem& problem, std::size_t k, EigenTarget target, const EigenOptions& options)
    -> Result<EigenSpectrum> {
    return run_krylov(problem, k, target, options);
}

auto jacobi_davidson(const EigenProblem& problem, std::size_t k_wanted, EigenTarget target,
                     const EigenOptions& options, const Preconditioner& preconditioner) -> Result<EigenSpectrum> {
    if (const auto error = validate(problem, k_wanted, target, options, false)) {
        return make_error<EigenSpectrum>(*error);
    }
    if (problem.mass && !problem.hermitian) {
        return make_error<EigenSpectrum>(MathError::not_implemented);
    }
    Kernel k(problem, options);
    const std::size_t n = problem.size;
    const std::size_t largest = std::max(options.subspace, std::size_t{20});
    Basis locked;
    Basis search;
    std::vector<ComplexVector> image;  // A times the search basis
    const auto grow = [&](ComplexVector w) {
        // Against both sets twice, and again after normalizing: what is left after cancellation
        // is otherwise far from orthogonal to the locked vectors.
        const double before = norm2(w);
        for (int pass = 0; pass < 2; ++pass) {
            locked.project(w);
            search.project(w);
        }
        const double after = norm2(w);
        if (!(after > 1e-10 * before) || !std::isfinite(after)) {
            return false;
        }
        scale(w, 1.0 / after);
        locked.project(w);
        if (!search.extend(k, std::move(w))) {
            return false;
        }
        image.push_back(k.a(search.v.back()));
        return true;
    };
    const auto grow_randomly = [&] {
        for (int attempt = 0; attempt < 3 && locked.size() + search.size() < n; ++attempt) {
            if (grow(k.random_vector())) {
                return true;
            }
        }
        return false;
    };
    // A search space of several dimensions, grown as a Krylov space from random vectors, shows
    // the wanted end of the spectrum before the correction equation homes in on one value.
    const auto fill = [&] {
        grow_randomly();
        while (search.size() < std::min<std::size_t>(10, n - locked.size()) && !k.failed) {
            if (search.size() == 0 || !grow(ComplexVector(image.back()))) {
                if (!grow_randomly()) {
                    break;
                }
            }
        }
    };
    std::vector<double> keys;  // of the locked pairs
    // Done when the two pairs locked last did not displace any of the wanted ones.
    const auto done = [&] {
        if (keys.size() == n) {
            return true;
        }
        if (keys.size() < k_wanted + 2) {
            return false;
        }
        std::vector<double> earlier(keys.begin(), keys.end() - 2);
        std::ranges::sort(earlier);
        const double worst = earlier.at(k_wanted - 1);
        return std::ranges::all_of(std::span(keys).last(2),
                                   [&](double late) { return late >= worst - 1e-6 * (1.0 + std::abs(worst)); });
    };
    std::size_t it = 0;
    for (; it < options.max_iterations && !done() && !k.failed; ++it) {
        if (search.size() == 0) {
            fill();
            if (search.size() == 0) {
                break;
            }
        }
        const std::size_t p = search.size();
        DenseMatrix h(p, p);
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                h(i, j) = dot(search.v[i], image[j]);
            }
        }
        const auto s = ritz(std::move(h), problem.hermitian, target, std::identity{});
        if (!s) {
            return make_error<EigenSpectrum>(s.error());
        }
        const ComplexDouble theta = s->t(0, 0);
        search.v = rotate(search.v, s->q, p, n);
        search.mv = rotate(search.mv, s->q, p, n);
        image = rotate(image, s->q, p, n);
        const ComplexVector u = search.v.front();
        const ComplexVector mu = search.mv.front();
        ComplexVector r = image.front();
        axpy(-theta, k.b(u), r);
        for (std::size_t i = 0; i < locked.size(); ++i) {
            axpy(-dot(locked.v[i], r), locked.mv[i], r);
        }
        const double size = norm2(r) / norm2(u);
        const double scale_of = k.a_norm + std::abs(theta) * (problem.mass ? k.b_norm : 1.0);
        const auto drop_first = [&](std::size_t keep) {
            search.v = {search.v.begin() + 1, search.v.begin() + static_cast<std::ptrdiff_t>(keep)};
            search.mv = {search.mv.begin() + 1, search.mv.begin() + static_cast<std::ptrdiff_t>(keep)};
            image = {image.begin() + 1, image.begin() + static_cast<std::ptrdiff_t>(keep)};
        };
        // Later pairs are built on these, so they are asked for more than the tolerance.
        const double asked = std::max(0.05 * options.tolerance, 64.0 * kEps) * scale_of;
        if (std::isfinite(asked) && size <= asked) {
            locked.v.push_back(u);
            locked.mv.push_back(mu);
            keys.push_back(key(target, theta));
            drop_first(p);
            fill();  // directions that owe nothing to the pairs found so far
            continue;
        }
        if (p >= largest) {
            const std::size_t keep = largest / 2;
            search.v.resize(keep);
            search.mv.resize(keep);
            image.resize(keep);
        }
        // The correction equation, restricted to what is orthogonal to the locked vectors and u.
        Basis fixed = locked;
        fixed.v.push_back(u);
        fixed.mv.push_back(mu);
        const auto right = [&](ComplexVector x) {
            fixed.project(x);
            return x;
        };
        const bool far = size > 0.1 * scale_of && target.which == Which::nearest;
        const ComplexDouble shift = far ? target.shift : theta;
        const auto conditioned = [&](const ComplexVector& z) {
            return right(preconditioner ? k.checked(preconditioner(z)) : z);
        };
        const auto op = [&](const ComplexVector& z) {
            const ComplexVector x = conditioned(z);
            ComplexVector y = k.a(x);
            axpy(-shift, k.b(x), y);
            for (std::size_t i = 0; i < fixed.size(); ++i) {
                axpy(-dot(fixed.v[i], y), fixed.mv[i], y);
            }
            return y;
        };
        ComplexVector rhs = r;
        scale(rhs, -1.0);
        for (std::size_t i = 0; i < fixed.size(); ++i) {
            axpy(-dot(fixed.v[i], rhs), fixed.mv[i], rhs);
        }
        if (!grow(conditioned(gmres_steps(op, rhs, std::min<std::size_t>(10, n)))) && !grow(r) &&
            !grow_randomly() && locked.size() + search.size() >= n) {
            // The basis spans everything that is left: its Ritz pairs are as good as they get.
            if (p == search.size()) {
                locked.v.push_back(u);
                locked.mv.push_back(mu);
                keys.push_back(key(target, theta));
                drop_first(p);
            }
        }
    }
    if (!done()) {
        return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
    }
    // The eigenpairs of the problem on the locked subspace.
    const std::size_t held = locked.size();
    std::vector<ComplexVector> av;
    for (const auto& v : locked.v) {
        av.push_back(k.a(v));
    }
    DenseMatrix h(held, held);
    for (std::size_t i = 0; i < held; ++i) {
        for (std::size_t j = 0; j < held; ++j) {
            h(i, j) = dot(locked.v[i], av[j]);
        }
    }
    const auto s = ritz(std::move(h), problem.hermitian, target, std::identity{});
    if (!s) {
        return make_error<EigenSpectrum>(s.error());
    }
    std::vector<EigenPair> pairs;
    for (std::size_t j = 0; j < k_wanted; ++j) {
        const ComplexVector y = triangular_eigenvector(s->t, j);
        ComplexVector z(held);
        for (std::size_t i = 0; i < held; ++i) {
            for (std::size_t q = 0; q < held; ++q) {
                z[i] += s->q(i, q) * y[q];
            }
        }
        Candidate c = examine(k, combine(locked.v, z, n), s->t(j, j), options.tolerance);
        if (!c.converged) {
            return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
        }
        pairs.push_back(std::move(c.pair));
    }
    return finished(k, std::move(pairs), it);
}

auto lobpcg(const EigenProblem& problem, std::size_t k_wanted, EigenTarget target, const EigenOptions& options,
            const Preconditioner& preconditioner) -> Result<EigenSpectrum> {
    if (const auto error = validate(problem, k_wanted, target, options, false)) {
        return make_error<EigenSpectrum>(*error);
    }
    if (!problem.hermitian || (target.which != Which::smallest_real && target.which != Which::largest_real)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    Kernel k(problem, options);
    const std::size_t n = problem.size;
    // Guard vectors beyond those wanted: a cluster wider than the block converges very slowly.
    const std::size_t block = std::min(n, std::max(options.subspace, 2 * k_wanted + 8));
    Basis x;
    while (x.size() < block && x.extend_randomly(k)) {
    }
    std::vector<ComplexVector> directions;  // the search directions W
    std::vector<ComplexVector> momentum;    // the previous step P
    for (std::size_t it = 1; it <= options.max_iterations && !k.failed; ++it) {
        Basis s = x;
        for (const auto& w : directions) {
            s.extend(k, w);
        }
        for (const auto& w : momentum) {
            s.extend(k, w);
        }
        const std::size_t p = s.size();
        if (p < k_wanted) {
            break;
        }
        std::vector<ComplexVector> image;
        for (const auto& v : s.v) {
            image.push_back(k.a(v));
        }
        DenseMatrix h(p, p);
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < p; ++j) {
                h(i, j) = dot(s.v[i], image[j]);
            }
        }
        const auto r = ritz(std::move(h), true, target, std::identity{});
        if (!r) {
            return make_error<EigenSpectrum>(r.error());
        }
        const std::size_t held = x.size();
        const std::size_t kept = std::min(block, p);
        Basis next;
        next.v = rotate(s.v, r->q, kept, n);
        next.mv = rotate(s.mv, r->q, kept, n);
        momentum.clear();
        for (std::size_t j = 0; j < kept && p > held; ++j) {
            ComplexVector step(n);
            for (std::size_t i = held; i < p; ++i) {
                axpy(r->q(i, j), s.v[i], step);
            }
            momentum.push_back(std::move(step));
        }
        x = std::move(next);
        std::vector<EigenPair> found;
        directions.clear();
        bool leading = true;
        for (std::size_t j = 0; j < kept; ++j) {
            Candidate c = examine(k, x.v[j], r->t(j, j), options.tolerance);
            leading = leading && c.converged;
            if (c.converged) {
                if (leading && j < k_wanted) {
                    found.push_back(std::move(c.pair));
                }
                continue;
            }
            ComplexVector residual = k.a(x.v[j]);
            axpy(-c.pair.value * norm2(x.v[j]), k.b(c.pair.vector), residual);
            directions.push_back(preconditioner ? k.checked(preconditioner(residual)) : std::move(residual));
        }
        if (found.size() == k_wanted && orthogonal(k, found)) {
            return finished(k, std::move(found), it);
        }
    }
    return make_error<EigenSpectrum>(k.failed.value_or(MathError::not_converged));
}

auto golub_kahan_svd(const LinearMap& apply, const LinearMap& adjoint_map, std::size_t rows, std::size_t cols,
                     std::size_t k_wanted, const EigenOptions& options)
    -> Result<std::vector<SingularTriplet>> {
    using Out = std::vector<SingularTriplet>;
    const std::size_t small = std::min(rows, cols);
    if (!apply || !adjoint_map || small == 0 || k_wanted == 0 || k_wanted > small ||
        !(options.tolerance > 0.0 && options.tolerance < 1.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    // Work with the operator whose domain is the smaller space, so that it can be exhausted.
    const bool swapped = cols > rows;
    const LinearMap& forward = swapped ? adjoint_map : apply;
    const LinearMap& backward = swapped ? apply : adjoint_map;
    const std::size_t m = swapped ? cols : rows;
    const std::size_t n = small;
    const EigenProblem left_space{.size = m, .apply = forward};
    const EigenProblem right_space{.size = n, .apply = forward};
    Kernel left(left_space, options);
    Kernel right(right_space, options);
    right.random.seed(options.seed + 1);
    bool failed = false;
    const auto call = [&](const LinearMap& f, const ComplexVector& x, std::size_t size) {
        ComplexVector y = f(x);
        if (y.size() != size || !finite(y)) {
            failed = true;
            return ComplexVector(size);
        }
        return y;
    };
    // The adjoint is checked against the operator.
    {
        const ComplexVector x = right.random_vector();
        const ComplexVector y = left.random_vector();
        const ComplexVector ax = call(forward, x, m);
        const ComplexVector ay = call(backward, y, n);
        if (failed || std::abs(dot(y, ax) - dot(ay, x)) >
                          1e-10 * (norm2(ax) * norm2(y) + norm2(ay) * norm2(x))) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    Basis found_u;
    Basis found_v;
    Out out;
    double top = 0.0;
    const auto kth = [&] {
        std::vector<double> values;
        for (const auto& triplet : out) {
            values.push_back(triplet.value);
        }
        std::ranges::sort(values, std::greater{});
        return values.at(k_wanted - 1);
    };
    while (out.size() < n) {
        Basis v = found_v;
        Basis u = found_u;
        const std::size_t done = out.size();
        if (!v.extend_randomly(right)) {
            break;
        }
        std::vector<double> alpha;
        std::vector<double> beta;
        std::optional<SingularTriplet> next;
        for (std::size_t j = 0; j < n - done && !next && !failed; ++j) {
            ComplexVector w = call(forward, v.v.at(done + j), m);
            const double before = norm2(w);
            u.project(w);
            double a = norm2(w);
            top = std::max(top, before);
            if (a > 64.0 * kEps * top && u.extend(left, std::move(w))) {
                alpha.push_back(a);
            } else {
                alpha.push_back(0.0);
                if (!u.extend_randomly(left)) {
                    break;
                }
            }
            ComplexVector z = call(backward, u.v.at(done + j), n);
            v.project(z);
            const double b = norm2(z);
            const bool grew = b > 64.0 * kEps * top && v.size() < n && v.extend(right, std::move(z));
            beta.push_back(grew ? b : 0.0);
            if (!grew && v.size() < n) {
                v.extend_randomly(right);
            }
            if ((j + 1) % 4 != 0 && grew && j + 1 < n - done) {
                continue;
            }
            const std::size_t size = j + 1;
            DenseMatrix bidiagonal(size, size);
            for (std::size_t i = 0; i < size; ++i) {
                bidiagonal(i, i) = alpha[i];
                if (i + 1 < size) {
                    bidiagonal(i, i + 1) = beta[i];
                }
            }
            const auto s = jacobi_svd(bidiagonal);
            if (!s) {
                return make_error<Out>(s.error());
            }
            ComplexVector p(size);
            ComplexVector q(size);
            for (std::size_t i = 0; i < size; ++i) {
                p[i] = s->u(i, 0);
                q[i] = s->v(i, 0);
            }
            const std::span<const ComplexVector> us = std::span(u.v).subspan(done);
            const std::span<const ComplexVector> vs = std::span(v.v).subspan(done);
            SingularTriplet t{.value = s->values.front(), .u = combine(us, p, m), .v = combine(vs, q, n),
                              .residual = 0.0};
            if (t.value <= 64.0 * kEps * top) {
                // A zero singular value: u is any unit vector orthogonal to the range.
                Basis complement = found_u;
                if (!complement.extend_randomly(left)) {
                    continue;
                }
                t.u = complement.v.back();
                t.v = v.v[done];
            }
            ComplexVector r1 = call(forward, t.v, m);
            axpy(-t.value, t.u, r1);
            ComplexVector r2 = call(backward, t.u, n);
            axpy(-t.value, t.v, r2);
            t.residual = std::hypot(norm2(r1), norm2(r2));
            // Later triplets inherit the errors of the deflated ones: ask a hundredth of the
            // tolerance while the space can still grow.
            const double asked =
                j + 1 == n - done ? options.tolerance : std::max(0.01 * options.tolerance, 64.0 * kEps);
            if (t.residual <= asked * top && std::abs(norm2(t.u) - 1.0) < 1e-8) {
                next = std::move(t);
            }
        }
        if (failed) {
            return make_error<Out>(MathError::domain_error);
        }
        if (!next || !found_u.extend(left, next->u) || !found_v.extend(right, next->v)) {
            return make_error<Out>(MathError::not_converged);
        }
        const double value = next->value;
        const bool beaten_nothing = out.size() >= k_wanted && value <= kth() + options.tolerance * top;
        out.push_back(std::move(*next));
        if (beaten_nothing) {
            break;
        }
    }
    if (out.size() < k_wanted) {
        return make_error<Out>(MathError::not_converged);
    }
    std::ranges::stable_sort(out, std::greater{}, &SingularTriplet::value);
    out.resize(k_wanted);
    if (swapped) {
        for (auto& t : out) {
            std::swap(t.u, t.v);
        }
    }
    return out;
}

auto spectrum_slice(const EigenProblem& problem, const InertiaCounter& count_below, double lower,
                    double upper, const EigenOptions& options) -> Result<EigenSpectrum> {
    if (const auto error = validate(problem, 1, {}, options, true)) {
        return make_error<EigenSpectrum>(*error);
    }
    if (!problem.hermitian || !count_below || !std::isfinite(upper - lower) || !(lower < upper)) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const auto at_lower = count_below(lower);
    const auto at_upper = count_below(upper);
    if (!at_lower || !at_upper) {
        return make_error<EigenSpectrum>(at_lower ? at_upper.error() : at_lower.error());
    }
    if (*at_upper < *at_lower || *at_upper > problem.size) {
        return make_error<EigenSpectrum>(MathError::domain_error);
    }
    const std::size_t total = *at_upper - *at_lower;
    struct Slice {
        double a, b;
        std::size_t below_a, below_b;
    };
    std::vector<Slice> slices{{lower, upper, *at_lower, *at_upper}};
    Kernel k(problem, options);
    std::vector<EigenPair> pairs;
    while (!slices.empty()) {
        const Slice s = slices.back();
        slices.pop_back();
        const std::size_t count = s.below_b - s.below_a;
        if (count == 0) {
            continue;
        }
        const double width = s.b - s.a;
        const bool divisible = width > 1e-7 * (1.0 + std::abs(s.a) + std::abs(s.b));
        const auto halve = [&]() -> Result<bool> {
            // A cut that falls on an eigenvalue has no count: cut elsewhere.
            for (const double fraction : {0.5, 0.4632, 0.5479, 0.4127, 0.5891}) {
                const double middle = s.a + fraction * width;
                const auto below_middle = count_below(middle);
                if (below_middle) {
                    if (*below_middle < s.below_a || *below_middle > s.below_b) {
                        return make_error<bool>(MathError::domain_error);
                    }
                    slices.push_back({middle, s.b, *below_middle, s.below_b});
                    slices.push_back({s.a, middle, s.below_a, *below_middle});
                    return true;
                }
                if (below_middle.error() != MathError::undefined_value) {
                    return make_error<bool>(below_middle.error());
                }
            }
            return false;
        };
        if (count > 8 && divisible) {
            const auto cut = halve();
            if (!cut) {
                return make_error<EigenSpectrum>(cut.error());
            }
            if (*cut) {
                continue;
            }
        }
        // The eigenvalues nearest the centre of an interval holding `count` of them are those.
        const EigenTarget centre{Which::nearest, s.a + 0.5137 * width};
        auto found = krylov(k, count, centre, options);
        const double slack = 100.0 * options.tolerance * (1.0 + std::abs(s.a) + std::abs(s.b));
        const bool inside = found && std::ranges::all_of(*found, [&](const EigenPair& pair) {
                                return pair.value.real() >= s.a - slack && pair.value.real() <= s.b + slack;
                            });
        if (!inside) {
            const auto cut = divisible ? halve() : Result<bool>{false};
            if (cut && *cut) {
                continue;
            }
            return make_error<EigenSpectrum>(found ? MathError::not_converged : found.error());
        }
        pairs.append_range(std::move(*found));
    }
    std::ranges::stable_sort(pairs, {}, [](const EigenPair& pair) { return pair.value.real(); });
    if (pairs.size() != total || !orthogonal(k, pairs)) {
        return make_error<EigenSpectrum>(MathError::not_converged);
    }
    auto out = finished(k, std::move(pairs), 0);
    if (out) {
        out->complete = true;
    }
    return out;
}

}  // namespace nimblecas
