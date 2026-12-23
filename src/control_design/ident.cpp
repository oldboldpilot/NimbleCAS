// Identification: ARX, ARMAX, subspace and frequency response fitting.
// @author Olumuyiwa Oluwasanmi

module nimblecas.control_design;

import std;
import nimblecas.core;
import nimblecas.linear_systems;

namespace nimblecas::design {

namespace {

using namespace detail;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> {
    return make_error<T>(e);
}

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

struct Orders {
    std::size_t na, nb, nc, delay;
};

// The value of the signal i steps before k, zero before the start.
auto lagged(std::span<const double> v, std::size_t k, std::size_t i) -> double {
    return i <= k ? v.subspan(k - i).front() : 0.0;
}

auto solve_columns(const RealMatrix& phi, const RealMatrix& target)
    -> std::optional<std::vector<double>> {
    // Columns scaled to unit length, so that the rank test does not depend on units.
    auto scaled_phi = phi;
    std::vector<double> length(phi.cols, 0.0);
    for (std::size_t j = 0; j < phi.cols; ++j) {
        for (std::size_t i = 0; i < phi.rows; ++i) {
            length[j] = std::hypot(length[j], phi.at(i, j));
        }
        if (!(length[j] > 0.0)) {
            return std::nullopt;
        }
        for (std::size_t i = 0; i < phi.rows; ++i) {
            scaled_phi.ref(i, j) /= length[j];
        }
    }
    auto x = least_squares(scaled_phi, target);
    if (!x) {
        return std::nullopt;
    }
    std::vector<double> out;
    for (std::size_t j = 0; j < phi.cols; ++j) {
        out.push_back(x->at(j, 0) / length[j]);
    }
    return out;
}

struct Errors {
    std::vector<double> e;
    RealMatrix psi;  // the negated derivatives of e by theta = a, b, c
};

auto errors(std::span<const double> u, std::span<const double> y, const Orders& o,
            std::span<const double> theta) -> Errors {
    const std::size_t count = o.na + o.nb + o.nc;
    const auto a = theta.first(o.na);
    const auto b = theta.subspan(o.na, o.nb);
    const auto c = theta.last(o.nc);
    Errors out{.e = std::vector<double>(y.size(), 0.0), .psi = lti::zeros(y.size(), count)};
    for (std::size_t k = 0; k < y.size(); ++k) {
        std::vector<double> row;
        for (std::size_t i = 1; i <= o.na; ++i) {
            row.push_back(-lagged(y, k, i));
        }
        for (std::size_t i = 0; i < o.nb; ++i) {
            row.push_back(lagged(u, k, o.delay + i));
        }
        for (std::size_t i = 1; i <= o.nc; ++i) {
            row.push_back(lagged(out.e, k, i));
        }
        double predicted = 0.0;
        auto value = row.begin();
        for (const double t : theta) {
            predicted += t * *value++;
        }
        out.e[k] = y.subspan(k).front() - predicted;
        std::size_t i = 0;
        for (const double v : row) {
            out.psi.ref(k, i++) = v;
        }
        // psi_k = phi_k - c1 psi_(k-1) - ...
        std::size_t back = 1;
        for (const double cj : c) {
            if (back <= k) {
                for (std::size_t j = 0; j < count; ++j) {
                    out.psi.ref(k, j) -= cj * out.psi.at(k - back, j);
                }
            }
            ++back;
        }
    }
    return out;
}

auto squares(const std::vector<double>& e, std::size_t from) -> double {
    double sum = 0.0;
    for (const double v : std::span(e).subspan(from)) {
        sum += v * v;
    }
    return sum;
}

// All roots of z^nc + c1 z^(nc-1) + ... inside the unit circle.
auto invertible(std::span<const double> c) -> bool {
    if (c.empty()) {
        return true;
    }
    auto companion = lti::zeros(c.size(), c.size());
    std::size_t j = 0;
    for (const double v : c) {
        companion.ref(0, j++) = -v;
    }
    for (std::size_t i = 1; i < c.size(); ++i) {
        companion.ref(i, i - 1) = 1.0;
    }
    const auto e = lti::eigenvalues(companion);
    return e && std::ranges::all_of(*e, [](Complex z) { return std::abs(z) < 0.999; });
}

auto identify(std::span<const double> u, std::span<const double> y, const Orders& o)
    -> Result<PolynomialModel> {
    const std::size_t count = o.na + o.nb + o.nc;
    const std::size_t skip = std::max({o.na, o.delay + o.nb, std::size_t{1}}) - 1 + 1;
    if (u.size() != y.size() || o.nb == 0 || o.na > 20 || o.nb > 20 || o.nc > 10 || o.delay > 1000 ||
        y.size() < skip + 2 * count + 1 || !finite(u) || !finite(y)) {
        return fail<PolynomialModel>();
    }
    // Least squares for a and b.
    const Orders plain{o.na, o.nb, 0, o.delay};
    const std::size_t rows = y.size() - skip;
    const auto zero_theta = std::vector<double>(o.na + o.nb, 0.0);
    const auto base = errors(u, y, plain, zero_theta);
    auto target = lti::zeros(rows, 1);
    for (std::size_t k = 0; k < rows; ++k) {
        target.ref(k, 0) = y.subspan(skip + k).front();
    }
    auto theta = solve_columns(part(base.psi, skip, 0, rows, o.na + o.nb), target);
    if (!theta) {
        return fail<PolynomialModel>();  // the input does not excite these orders
    }
    theta->resize(count, 0.0);
    // Gauss-Newton on the prediction errors, with c kept invertible.
    if (o.nc > 0) {
        auto now = errors(u, y, o, *theta);
        double cost = squares(now.e, skip);
        for (int it = 0; it < 100; ++it) {
            auto rhs = lti::zeros(rows, 1);
            for (std::size_t k = 0; k < rows; ++k) {
                rhs.ref(k, 0) = now.e.at(skip + k);
            }
            const auto step = solve_columns(part(now.psi, skip, 0, rows, count), rhs);
            if (!step) {
                break;
            }
            bool moved = false;
            for (double length = 1.0; length > 1e-6 && !moved; length *= 0.5) {
                auto next = *theta;
                std::ranges::transform(next, *step, next.begin(),
                                       [length](double t, double d) { return t + length * d; });
                if (!invertible(std::span(next).last(o.nc))) {
                    continue;
                }
                auto trial = errors(u, y, o, next);
                const double value = squares(trial.e, skip);
                if (value < cost) {
                    moved = cost - value > 1e-14 * cost;
                    cost = value;
                    now = std::move(trial);
                    *theta = std::move(next);
                    break;
                }
            }
            if (!moved) {
                break;
            }
        }
    }
    const auto last = errors(u, y, o, *theta);
    const auto t = std::span<const double>(*theta);
    PolynomialModel out;
    out.a.assign_range(t.first(o.na));
    out.b.assign_range(t.subspan(o.na, o.nb));
    out.c.assign_range(t.last(o.nc));
    out.residual_variance = squares(last.e, skip) / static_cast<double>(rows);
    return out;
}

// Orthonormalizes the rows of m in order: m = l q, l lower triangular. Returns l.
auto lower_factor(RealMatrix m) -> RealMatrix {
    auto l = lti::zeros(m.rows, m.rows);
    double size = norm(m);
    for (std::size_t i = 0; i < m.rows; ++i) {
        for (int twice = 0; twice < 2; ++twice) {
            for (std::size_t k = 0; k < i; ++k) {
                double dot = 0.0;
                for (std::size_t j = 0; j < m.cols; ++j) {
                    dot += m.at(i, j) * m.at(k, j);
                }
                for (std::size_t j = 0; j < m.cols; ++j) {
                    m.ref(i, j) -= dot * m.at(k, j);
                }
                l.ref(i, k) += dot;
            }
        }
        double length = 0.0;
        for (std::size_t j = 0; j < m.cols; ++j) {
            length = std::hypot(length, m.at(i, j));
        }
        const bool fresh = length > 1e-12 * size;
        l.ref(i, i) = fresh ? length : 0.0;
        for (std::size_t j = 0; j < m.cols; ++j) {
            m.ref(i, j) = fresh ? m.at(i, j) / length : 0.0;
        }
    }
    return l;
}

}  // namespace

auto arx(std::span<const double> u, std::span<const double> y, std::size_t na, std::size_t nb,
         std::size_t delay) -> Result<PolynomialModel> {
    return identify(u, y, {na, nb, 0, delay});
}

auto armax(std::span<const double> u, std::span<const double> y, std::size_t na, std::size_t nb,
           std::size_t nc, std::size_t delay) -> Result<PolynomialModel> {
    return identify(u, y, {na, nb, nc, delay});
}

auto subspace_identify(const RealMatrix& u, const RealMatrix& y, std::size_t order,
                       std::size_t block_rows, double dt) -> Result<SubspaceModel> {
    const std::size_t samples = u.rows;
    const std::size_t m = u.cols;
    const std::size_t p = y.cols;
    const std::size_t s = block_rows;
    if (m == 0 || p == 0 || m > 8 || p > 8 || order == 0 || s <= order || s > 50 || !(dt > 0.0) ||
        !std::isfinite(dt) || y.rows != samples || !good(u, samples, m) || !good(y, samples, p) ||
        samples < 2 * s + 2 * s * (m + p) || samples > 20000) {
        return fail<SubspaceModel>();
    }
    const std::size_t columns = samples - 2 * s + 1;
    // [future u; past u; past y; future y], a column for each starting time
    const std::size_t uf = s * m;
    const std::size_t past = s * (m + p);
    auto h = lti::zeros(uf + past + s * p, columns);
    for (std::size_t c = 0; c < columns; ++c) {
        for (std::size_t i = 0; i < s; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                h.ref(i * m + j, c) = u.at(s + i + c, j);
                h.ref(uf + i * m + j, c) = u.at(i + c, j);
            }
            for (std::size_t j = 0; j < p; ++j) {
                h.ref(uf + s * m + i * p + j, c) = y.at(i + c, j);
                h.ref(uf + past + i * p + j, c) = y.at(s + i + c, j);
            }
        }
    }
    const auto l = lower_factor(std::move(h));
    const auto d = lti::thin_svd(part(l, uf + past, uf, s * p, past));
    if (!d) {
        return fail<SubspaceModel>(d.error());
    }
    if (order > d->s.size() || !(d->s.at(order - 1) > 1e-10 * d->s.front())) {
        return fail<SubspaceModel>();  // the data do not show that many states
    }
    auto observer = part(d->u, 0, 0, s * p, order);
    for (std::size_t j = 0; j < order; ++j) {
        const double root = std::sqrt(d->s.at(j));
        for (std::size_t i = 0; i < s * p; ++i) {
            observer.ref(i, j) *= root;
        }
    }
    const auto c = part(observer, 0, 0, p, order);
    const auto a = least_squares(part(observer, 0, 0, (s - 1) * p, order),
                                 part(observer, p, 0, (s - 1) * p, order));
    if (!a) {
        return fail<SubspaceModel>(MathError::not_converged);
    }
    // y is linear in x0, b and d once a and c are known: one column of the regressor each.
    const std::size_t unknowns = order + order * m + p * m;
    auto phi = lti::zeros(samples * p, unknowns);
    for (std::size_t q = 0; q < order + order * m; ++q) {
        auto x = lti::zeros(order, 1);
        if (q < order) {
            x.ref(q, 0) = 1.0;
        }
        for (std::size_t k = 0; k < samples; ++k) {
            const auto out = mm(c, x);
            for (std::size_t i = 0; i < p; ++i) {
                phi.ref(k * p + i, q) = out.at(i, 0);
            }
            x = mm(*a, x);
            if (q >= order) {
                const std::size_t which = q - order;
                x.ref(which / m, 0) += u.at(k, which % m);
            }
        }
    }
    for (std::size_t k = 0; k < samples; ++k) {
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = 0; j < m; ++j) {
                phi.ref(k * p + i, order + order * m + i * m + j) = u.at(k, j);
            }
        }
    }
    const RealMatrix target{.rows = samples * p, .cols = 1, .values = y.values};
    const auto solved = solve_columns(phi, target);
    if (!solved) {
        return fail<SubspaceModel>(MathError::not_converged);
    }
    auto b = lti::zeros(order, m);
    auto through = lti::zeros(p, m);
    const auto found = std::span<const double>(*solved);
    std::ranges::copy(found.subspan(order, order * m), b.values.begin());
    std::ranges::copy(found.subspan(order + order * m), through.values.begin());
    auto system = lti::make_state_space(*a, std::move(b), c, std::move(through), dt);
    if (!system) {
        return fail<SubspaceModel>(system.error());
    }
    return SubspaceModel{.system = std::move(*system), .singular_values = d->s};
}

auto fit_frequency_response(std::span<const double> omegas, std::span<const Complex> values,
                            std::size_t num_degree, std::size_t den_degree)
    -> Result<TransferFunction> {
    const std::size_t count = num_degree + 1 + den_degree;
    if (omegas.size() != values.size() || den_degree > 12 || num_degree > den_degree ||
        2 * omegas.size() < count || !finite(omegas) ||
        !std::ranges::all_of(values, [](Complex z) {
            return std::isfinite(z.real()) && std::isfinite(z.imag());
        })) {
        return fail<TransferFunction>();
    }
    double unit = 0.0;
    for (const double w : omegas) {
        unit = std::max(unit, std::abs(w));
    }
    if (!(unit > 0.0)) {
        return fail<TransferFunction>();
    }
    std::vector<double> weight(omegas.size(), 1.0);
    std::vector<double> solution;
    for (int it = 0; it < 20; ++it) {
        auto phi = lti::zeros(2 * omegas.size(), count);
        auto target = lti::zeros(2 * omegas.size(), 1);
        auto h = values.begin();
        auto factor = weight.begin();
        std::size_t row = 0;
        for (const double w : omegas) {
            const Complex s{0.0, w / unit};
            Complex power = 1.0;
            std::vector<Complex> line(count);
            for (std::size_t k = 0; k <= den_degree; ++k) {
                if (k <= num_degree) {
                    line.at(k) = power;
                }
                if (k < den_degree) {
                    line.at(num_degree + 1 + k) = -*h * power;
                } else {
                    target.ref(row, 0) = (*h * power).real() * *factor;
                    target.ref(row + 1, 0) = (*h * power).imag() * *factor;
                }
                power *= s;
            }
            std::size_t j = 0;
            for (const Complex& z : line) {
                phi.ref(row, j) = z.real() * *factor;
                phi.ref(row + 1, j) = z.imag() * *factor;
                ++j;
            }
            row += 2;
            ++h;
            ++factor;
        }
        const auto solved = solve_columns(phi, target);
        if (!solved) {
            return fail<TransferFunction>();
        }
        solution = *solved;
        auto w = weight.begin();
        for (const double omega : omegas) {
            const Complex s{0.0, omega / unit};
            Complex d = 1.0;  // monic
            for (std::size_t k = den_degree; k-- > 0;) {
                d = d * s + solution.at(num_degree + 1 + k);
            }
            *w++ = 1.0 / std::max(std::abs(d), 1e-8);
        }
    }
    // back from s / unit
    std::vector<double> num;
    std::vector<double> den;
    for (std::size_t k = 0; k <= num_degree; ++k) {
        num.push_back(solution.at(k) * std::pow(unit, static_cast<double>(den_degree - k)));
    }
    for (std::size_t k = 0; k < den_degree; ++k) {
        den.push_back(solution.at(num_degree + 1 + k) *
                      std::pow(unit, static_cast<double>(den_degree - k)));
    }
    den.push_back(1.0);
    while (num.size() > 1 && num.back() == 0.0) {
        num.pop_back();
    }
    return lti::make_transfer(std::move(num), std::move(den));
}

}  // namespace nimblecas::design
