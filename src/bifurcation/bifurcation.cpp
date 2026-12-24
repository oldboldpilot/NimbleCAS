// @author Olumuyiwa Oluwasanmi

module nimblecas.bifurcation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.odesolve;
import nimblecas.centre_manifold;
import nimblecas.floquet;
import nimblecas.tape;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
using Vec = std::vector<double>;
using CVec = std::vector<Complex>;
using Values = std::unordered_map<std::string, double>;
// A shooting guess that is nowhere near an orbit must fail in bounded time.
constexpr std::size_t kOrbitSteps = 1'000;
constexpr double kEscape = 1e6;

// --- Small linear algebra ---------------------------------------------------------

template <class T>
struct Mat {
    std::size_t rows = 0;
    std::size_t cols = 0;
    std::vector<T> v;
    Mat() = default;
    Mat(std::size_t r, std::size_t c) : rows(r), cols(c), v(r * c) {}
    [[nodiscard]] auto at(std::size_t i, std::size_t j) -> T& { return v.at(i * cols + j); }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> const T& { return v.at(i * cols + j); }
};

template <class T>
struct Solution {
    std::vector<T> x;
    T phase;  // of the determinant
};

template <class T>
auto gauss(Mat<T> a, std::vector<T> b) -> Result<Solution<T>> {
    const std::size_t n = a.rows;
    T phase{1};
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (std::abs(a.at(i, k)) > std::abs(a.at(best, k))) {
                best = i;
            }
        }
        if (best != k) {
            phase = -phase;
            std::swap(b.at(k), b.at(best));
            for (std::size_t j = 0; j < n; ++j) {
                std::swap(a.at(k, j), a.at(best, j));
            }
        }
        const T pivot = a.at(k, k);
        const double size = std::abs(pivot);
        if (!(size > 0.0) || !std::isfinite(size)) {
            return make_error<Solution<T>>(MathError::not_converged);
        }
        phase *= pivot / size;
        for (std::size_t i = k + 1; i < n; ++i) {
            const T factor = a.at(i, k) / pivot;
            for (std::size_t j = k; j < n; ++j) {
                a.at(i, j) -= factor * a.at(k, j);
            }
            b.at(i) -= factor * b.at(k);
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) {
            b.at(i) -= a.at(i, j) * b.at(j);
        }
        b.at(i) /= a.at(i, i);
        if (!std::isfinite(std::abs(b.at(i)))) {
            return make_error<Solution<T>>(MathError::not_converged);
        }
    }
    return Solution<T>{std::move(b), phase};
}

template <class T>
auto linear(Mat<T> a, std::vector<T> b) -> Result<std::vector<T>> {
    return gauss(std::move(a), std::move(b)).transform([](Solution<T> s) { return std::move(s.x); });
}

template <class T>
auto length(const std::vector<T>& v) -> double {
    double sum = 0.0;
    for (const T& x : v) {
        sum += std::norm(x);
    }
    return std::sqrt(sum);
}

auto dot(const CVec& a, const CVec& b) -> Complex {  // <a, b>, the first conjugated
    Complex sum{};
    for (std::size_t i = 0; i < a.size(); ++i) {
        sum += std::conj(a[i]) * b[i];
    }
    return sum;
}

auto complex_of(const Vec& v) -> CVec {
    CVec out;
    std::ranges::transform(v, std::back_inserter(out), [](double x) { return Complex{x, 0.0}; });
    return out;
}
auto moduli(const CVec& v) -> CVec {
    CVec out;
    std::ranges::transform(v, std::back_inserter(out), [](Complex z) { return Complex{std::abs(z), 0.0}; });
    return out;
}
auto moduli(Vec v) -> Vec {
    std::ranges::transform(v, v.begin(), [](double x) { return std::abs(x); });
    return v;
}
auto conjugate(CVec v) -> CVec {
    for (Complex& z : v) {
        z = std::conj(z);
    }
    return v;
}
auto times(const Mat<double>& a, const CVec& x) -> CVec {
    CVec out(a.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out[i] += a.at(i, j) * x.at(j);
        }
    }
    return out;
}
auto shifted(const Mat<double>& a, Complex diagonal, double sign) -> Mat<Complex> {  // diagonal I + sign A
    Mat<Complex> m(a.rows, a.cols);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            m.at(i, j) = sign * a.at(i, j) + (i == j ? diagonal : Complex{});
        }
    }
    return m;
}
auto transposed(const Mat<double>& a) -> Mat<double> {
    Mat<double> out(a.cols, a.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        for (std::size_t j = 0; j < a.cols; ++j) {
            out.at(j, i) = a.at(i, j);
        }
    }
    return out;
}

// A unit eigenvector by inverse iteration.
auto eigenvector(const Mat<double>& a, Complex value) -> Result<CVec> {
    double size = 0.0;
    for (const double x : a.v) {
        size = std::max(size, std::abs(x));
    }
    size = size > 0.0 ? size : 1.0;
    const Mat<Complex> m = shifted(a, -value - Complex{1e-10 * size, 0.0}, 1.0);
    CVec v(a.rows);
    for (std::size_t i = 0; i < a.rows; ++i) {
        v[i] = Complex{1.0 + 0.13 * static_cast<double>(i), 0.0};
    }
    const auto sweep = [&m](CVec x) {
        return linear(m, std::move(x)).and_then([](CVec y) -> Result<CVec> {
            const double size_y = length(y);
            if (!(size_y > 0.0) || !std::isfinite(size_y)) {
                return make_error<CVec>(MathError::not_converged);
            }
            for (Complex& z : y) {
                z /= size_y;
            }
            return y;
        });
    };
    return sweep(std::move(v)).and_then(sweep).and_then(sweep);
}

// Turn a complex multiple of a real vector into the real one.
auto realified(CVec v) -> CVec {
    const auto largest = std::ranges::max_element(v, {}, [](Complex z) { return std::abs(z); });
    const Complex phase = std::conj(*largest) / std::abs(*largest);
    for (Complex& z : v) {
        z = Complex{(z * phase).real(), 0.0};
    }
    return v;
}

auto eigenvalues(const Mat<double>& a) -> Result<CVec> { return floquet_multipliers(a.v, a.rows); }

// --- The system and its derivatives -----------------------------------------------

template <class T, class F>
auto collect(std::size_t count, F&& make) -> Result<std::vector<T>> {
    std::vector<T> out;
    out.reserve(count);
    return try_for_each(std::views::iota(0UZ, count), [&](std::size_t i) -> Result<void> {
        return make(i).transform([&](auto item) { out.push_back(std::move(item)); });
    }).and_then([&]() -> Result<std::vector<T>> { return std::move(out); });
}

struct Model {
    std::size_t n = 0;
    std::size_t which = 0;
    SystemKind kind = SystemKind::flow;
    SymbolicSystem system;
    std::vector<Expr> jacobian;   // n n
    std::vector<Expr> by_p;       // n
    std::vector<Expr> second;     // n n n, filled by deepen
    std::vector<Expr> third;      // n n n n
    std::vector<Expr> mixed;      // n n: d jacobian / d parameter
    std::vector<Expr> by_pp;      // n
    // The field, and the field followed by the Jacobian, over the state and then the parameters.
    // Empty when an expression has a function that no program knows.
    std::shared_ptr<const tape::Tape> field = {};
    std::shared_ptr<const tape::Tape> field_and_jacobian = {};

    [[nodiscard]] auto bindings(const Vec& x, const Vec& p) const -> Values {
        Values values;
        for (std::size_t i = 0; i < n; ++i) {
            values[system.state.at(i)] = x.at(i);
        }
        for (std::size_t i = 0; i < p.size(); ++i) {
            values[system.parameters.at(i)] = p.at(i);
        }
        return values;
    }
};

auto evaluate(const std::vector<Expr>& expressions, const Values& at) -> Result<Vec> {
    return collect<double>(expressions.size(), [&](std::size_t i) { return eval_double(expressions[i], at); });
}

auto derivatives(const std::vector<Expr>& of, const std::vector<std::string>& by) -> Result<std::vector<Expr>> {
    std::vector<Expr> out;
    return try_for_each(of, [&](const Expr& e) -> Result<void> {
        return try_for_each(by, [&](const std::string& name) -> Result<void> {
            return differentiate(e, name).transform([&](auto d) { out.push_back(std::move(d)); });
        });
    }).and_then([&]() -> Result<std::vector<Expr>> { return std::move(out); });
}

// Adds the programs, which an integration evaluates some hundred times as fast as the trees.
auto with_programs(Model m) -> Model {
    std::vector<std::string> inputs = m.system.state;
    inputs.append_range(m.system.parameters);
    std::vector<Expr> outputs = m.system.equations;
    outputs.append_range(m.jacobian);
    // Only both together: the Jacobian keeps an unknown derivative, the sign of a function that is
    // not to be integrated.
    if (auto both = tape::Tape::compile(outputs, inputs)) {
        if (auto field = tape::Tape::compile(m.system.equations, inputs)) {
            m.field = std::make_shared<const tape::Tape>(*std::move(field));
            m.field_and_jacobian = std::make_shared<const tape::Tape>(*std::move(both));
        }
    }
    return m;
}

auto build(const SymbolicSystem& system, std::size_t which, SystemKind kind, std::size_t x_size,
           std::size_t p_size) -> Result<Model> {
    const std::size_t n = system.state.size();
    if (n == 0 || system.equations.size() != n || x_size != n || p_size != system.parameters.size() ||
        which >= p_size) {
        return make_error<Model>(MathError::domain_error);
    }
    if (n > max_bifurcation_dimension) {
        return make_error<Model>(MathError::not_implemented);
    }
    Model m{.n = n, .which = which, .kind = kind, .system = system};
    const std::vector<std::string> parameter{system.parameters[which]};
    return derivatives(system.equations, system.state)
        .and_then([&](std::vector<Expr> j) {
            m.jacobian = std::move(j);
            return derivatives(system.equations, parameter);
        })
        .transform([&](std::vector<Expr> d) {
            m.by_p = std::move(d);
            return with_programs(std::move(m));
        });
}

// Second derivatives and, if asked, third.
auto deepen(Model m, bool cubic) -> Result<Model> {
    const std::vector<std::string> parameter{m.system.parameters[m.which]};
    return derivatives(m.jacobian, m.system.state)
        .and_then([&](std::vector<Expr> h) {
            m.second = std::move(h);
            return derivatives(m.jacobian, parameter);
        })
        .and_then([&](std::vector<Expr> d) {
            m.mixed = std::move(d);
            return derivatives(m.by_p, parameter);
        })
        .and_then([&](std::vector<Expr> d) {
            m.by_pp = std::move(d);
            return cubic ? derivatives(m.second, m.system.state) : Result<std::vector<Expr>>{std::vector<Expr>{}};
        })
        .transform([&](std::vector<Expr> t) {
            m.third = std::move(t);
            return std::move(m);
        });
}

struct Local {
    Vec residual;    // f, or f - x for a map
    Mat<double> a;   // df/dx
    Mat<double> g;   // the Jacobian of the residual: a, or a - I
    Vec fp;
};

auto local(const Model& m, const Vec& x, const Vec& p) -> Result<Local> {
    const Values at = m.bindings(x, p);
    Local out;
    return evaluate(m.system.equations, at)
        .and_then([&](Vec f) {
            out.residual = std::move(f);
            return evaluate(m.jacobian, at);
        })
        .and_then([&](Vec j) {
            out.a = Mat<double>(m.n, m.n);
            out.a.v = std::move(j);
            return evaluate(m.by_p, at);
        })
        .transform([&](Vec fp) {
            out.fp = std::move(fp);
            out.g = out.a;
            if (m.kind == SystemKind::map) {
                for (std::size_t i = 0; i < m.n; ++i) {
                    out.residual.at(i) -= x.at(i);
                    out.g.at(i, i) -= 1.0;
                }
            }
            return std::move(out);
        });
}

// --- Normal forms ------------------------------------------------------------------

struct Tensors {
    std::size_t n;
    Vec second;
    Vec third;

    [[nodiscard]] auto b(const CVec& u, const CVec& v) const -> CVec {
        CVec out(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t k = 0; k < n; ++k) {
                    out[i] += second.at((i * n + j) * n + k) * u[j] * v[k];
                }
            }
        }
        return out;
    }
    [[nodiscard]] auto c(const CVec& u, const CVec& v, const CVec& w) const -> CVec {
        CVec out(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t k = 0; k < n; ++k) {
                    for (std::size_t l = 0; l < n; ++l) {
                        out[i] += third.at(((i * n + j) * n + k) * n + l) * u[j] * v[k] * w[l];
                    }
                }
            }
        }
        return out;
    }
    // With every entry replaced by its modulus: applied to moduli, a bound of what may cancel in the sums above.
    [[nodiscard]] auto sizes() const -> Tensors { return {n, moduli(second), moduli(third)}; }
};

auto sum_of(CVec a, const CVec& b, double factor = 1.0) -> CVec {
    for (std::size_t i = 0; i < a.size(); ++i) {
        a[i] += factor * b[i];
    }
    return a;
}

// Solve g h = r - <p, r> q with <p, h> = 0, g singular with null vectors q and p.
auto bordered(const Mat<double>& g, const CVec& q, const CVec& p, const CVec& r) -> Result<Vec> {
    const std::size_t n = g.rows;
    Mat<double> a(n + 1, n + 1);
    Vec b(n + 1);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            a.at(i, j) = g.at(i, j);
        }
        a.at(i, n) = q[i].real();
        a.at(n, i) = p[i].real();
        b.at(i) = r[i].real();
    }
    return linear(std::move(a), std::move(b)).transform([n](Vec x) {
        x.resize(n);
        return x;
    });
}

struct NullPair {
    CVec q;
    CVec p;  // <p, q> = 1
};

auto critical_pair(const Mat<double>& a, Complex value, bool real) -> Result<NullPair> {
    return eigenvector(a, value).and_then([&](CVec q) {
        return eigenvector(transposed(a), std::conj(value)).and_then([&, q](CVec p) -> Result<NullPair> {
            CVec right = real ? realified(q) : q;
            if (real) {
                p = realified(p);
            }
            const double size = length(right);
            for (Complex& z : right) {
                z /= size;
            }
            const Complex overlap = dot(p, right);
            if (!(std::abs(overlap) > 1e-7)) {
                return make_error<NullPair>(MathError::domain_error);
            }
            for (Complex& z : p) {
                z /= std::conj(overlap);
            }
            return NullPair{std::move(right), std::move(p)};
        });
    });
}

// 0 if the value is rounding beside the terms of size `scale` that make it up. The coefficients depend on the units of
// the state, so there is no absolute measure.
auto sign_of_coefficient(double value, double scale) -> int {
    return std::abs(value) <= 1e-7 * scale ? 0 : (value > 0 ? 1 : -1);
}

struct Branching {  // at a zero eigenvalue
    NullPair null;
    double fold_b;      // <p, f_par>
    Vec z;              // g z = -f_par
    double alpha;       // <p, B(q,q)>
    double beta;        // <p, B(q,z) + g_par q>
    double gamma;
    double cubic;       // <p, C(q,q,q) + 3 B(q,h)> / 6
    // Which of them are more than an error of position, about 1e-5 of the state and the parameter, would make.
    bool has_fold_b;
    bool has_alpha;
    bool has_beta;
    int cubic_sign;
};

struct Place {
    double state;  // 1 + |x|
    double parameter;
};

auto branching(const Model& m, const Local& at, const Tensors& t, const Mat<double>& mixed, const Vec& fpp,
               const Place& place) -> Result<Branching> {
    return critical_pair(at.g, 0.0, true).and_then([&](NullPair null) {
        const CVec fp = complex_of(at.fp);
        const CVec bqq = t.b(null.q, null.q);
        CVec minus(fp.size());
        for (std::size_t i = 0; i < fp.size(); ++i) {
            minus[i] = -fp[i];
        }
        return bordered(at.g, null.q, null.p, minus).and_then([&, bqq, null](const Vec& z) {
            CVec negated = bqq;
            for (Complex& x : negated) {
                x = -x;
            }
            return bordered(at.g, null.q, null.p, negated).transform([&, z](const Vec& h) {
                const CVec zc = complex_of(z);
                Branching out{.null = null, .fold_b = dot(null.p, fp).real(), .z = z};
                out.alpha = dot(null.p, bqq).real();
                out.beta = dot(null.p, sum_of(t.b(null.q, zc), times(mixed, null.q))).real();
                out.gamma = dot(null.p, sum_of(sum_of(t.b(zc, zc), times(mixed, zc), 2.0), complex_of(fpp))).real();
                out.cubic = m.third.empty() ? 0.0
                                            : dot(null.p, sum_of(t.c(null.q, null.q, null.q),
                                                                 t.b(null.q, complex_of(h)), 3.0)).real() / 6.0;
                const Tensors size = t.sizes();
                const CVec q = moduli(null.q);
                const double p = length(null.p);
                Mat<double> mixed_size = mixed;
                mixed_size.v = moduli(mixed.v);
                const double quadratic = p * length(size.b(q, q));
                const double cubic = t.third.empty() ? 0.0 : p * length(size.c(q, q, q));
                const double cross = p * length(times(mixed_size, q));
                out.has_fold_b = std::abs(out.fold_b) > 1e-5 * (p * length(fp) + cross * place.state +
                                                               p * length(fpp) * place.parameter);
                out.has_alpha = std::abs(out.alpha) > 1e-5 * (quadratic + cubic * place.state);
                out.has_beta = std::abs(out.beta) > 1e-5 * (cross + p * length(size.b(q, moduli(zc))));
                out.cubic_sign = sign_of_coefficient(
                    out.cubic, (cubic + 3.0 * p * length(size.b(q, moduli(complex_of(h))))) / 6.0);
                return out;
            });
        });
    });
}

struct Data {
    Model model;
    Values at_values;
    Local at;
    Tensors tensors;
    Mat<double> mixed;
    Vec fpp;
    CVec values;
    double scale;  // of the Jacobian
    Place place;
};

// The size a part of the Jacobian may be compared with. At a bifurcation the Jacobian itself may vanish, so the higher
// derivatives count too, up to 1.
auto scale_of(const Mat<double>& a, const Tensors& t, const Mat<double>& mixed, const Place& place) -> double {
    const auto top = [](const Vec& v) {
        return std::ranges::fold_left(v, 0.0, [](double most, double x) { return std::max(most, std::abs(x)); });
    };
    const double higher = std::max({top(t.second) * place.state, top(t.third) * place.state * place.state,
                                    top(mixed.v) * place.parameter});
    const double scale = std::max(top(a.v), std::min(1.0, higher));
    return scale > 0.0 ? scale : 1.0;
}

auto gather(const Model& shallow, const Vec& x, const Vec& p) -> Result<Data> {
    return deepen(shallow, true).and_then([&](Model m) {
        const Values at = m.bindings(x, p);
        return local(m, x, p).and_then([&](Local here) {
            return evaluate(m.second, at).and_then([&](Vec second) {
                return evaluate(m.third, at).and_then([&](Vec third) {
                    return evaluate(m.mixed, at).and_then([&](Vec mixed) {
                        return evaluate(m.by_pp, at).and_then([&](Vec fpp) {
                            return eigenvalues(here.a).transform([&](CVec values) {
                                Data d{.model = m, .at_values = at, .at = here, .tensors = {m.n, second, third},
                                       .mixed = Mat<double>(m.n, m.n), .fpp = fpp, .values = values, .scale = 1.0,
                                       .place = {1.0 + length(x), 1.0 + std::abs(p.at(m.which))}};
                                d.mixed.v = mixed;
                                d.scale = scale_of(here.a, d.tensors, d.mixed, d.place);
                                return d;
                            });
                        });
                    });
                });
            });
        });
    });
}

// The derivatives of orders 1 to `top` of the right-hand sides, once for each monomial (variables
// are taken in nondecreasing order), with the factorials that make them Taylor coefficients.
struct Derivative {
    std::size_t component;
    std::vector<unsigned> exponents;
    Expr expression;
    double factorials;
};

auto derivative_table(const Model& m, std::size_t top) -> Result<std::vector<Derivative>> {
    using Out = std::vector<Derivative>;
    Out out;
    std::vector<unsigned> exponents(m.n, 0U);
    const auto walk = [&](this const auto& self, std::size_t component, const Expr& e, std::size_t from,
                          std::size_t depth, double factorials) -> Result<void> {
        return try_for_each(std::views::iota(from, m.n), [&](std::size_t v) {
            return differentiate(e, m.system.state.at(v)).and_then([&](const Expr& derivative) -> Result<void> {
                // A vanishing derivative adds nothing, and neither do its own derivatives.
                if (derivative == Expr::integer(0)) {
                    return {};
                }
                ++exponents.at(v);
                const double f = factorials * exponents.at(v);
                out.push_back({component, exponents, derivative, f});
                return (depth + 1 < top ? self(component, derivative, v, depth + 1, f) : Result<void>{}).transform([&] { --exponents.at(v); });
            });
        });
    };
    return try_for_each(std::views::iota(0UZ, m.n), [&](std::size_t i) -> Result<void> {
        return walk(i, m.system.equations[i], 0, 0, 1.0);
    }).and_then([&]() -> Result<std::vector<Derivative>> { return std::move(out); });
}

auto taylor_terms(const std::vector<Derivative>& table, const Values& at) -> Result<std::vector<TaylorTerm>> {
    return collect<TaylorTerm>(table.size(), [&](std::size_t k) {
        const Derivative& d = table[k];
        return eval_double(d.expression, at).transform([&](double value) {
            return TaylorTerm{d.component, d.exponents, value / d.factorials};
        });
    });
}

auto second_lyapunov(const Data& d, double omega) -> Result<double> {
    return derivative_table(d.model, 5)
        .and_then([&](const std::vector<Derivative>& table) { return taylor_terms(table, d.at_values); })
        .and_then([&](const std::vector<TaylorTerm>& terms) {
            return numeric_reduction(terms, d.model.n, {.order = 5});
        })
        .and_then([](const NumericReduction& r) { return hopf_coefficients(r); })
        .transform([omega](const std::vector<Complex>& c) { return c.at(1).real() / omega; });
}

// A bound of <p, C(q,q,q) + factor B(q,h) + B(q,k)> without cancellation.
auto cubic_size(const Data& d, const NullPair& n, const CVec& h, double factor, const CVec& k) -> double {
    const Tensors size = d.tensors.sizes();
    const CVec q = moduli(n.q);
    return length(n.p) * length(sum_of(sum_of(size.c(q, q, q), size.b(q, moduli(h)), factor), size.b(q, moduli(k))));
}

struct FirstLyapunov {
    NormalForm form;
    double size;  // of the terms that add up to the coefficient
};

auto first_lyapunov(const Data& d, Complex value) -> Result<FirstLyapunov> {
    const double omega = std::abs(value.imag());
    return critical_pair(d.at.a, Complex{0.0, omega}, false).and_then([&](const NullPair& n) {
        const CVec qc = conjugate(n.q);
        return linear(shifted(d.at.a, 0.0, 1.0), d.tensors.b(n.q, qc)).and_then([&](const CVec& first) {
            return linear(shifted(d.at.a, Complex{0.0, 2.0 * omega}, -1.0), d.tensors.b(n.q, n.q))
                .transform([&](const CVec& second) {
                    const Complex sum = dot(n.p, d.tensors.c(n.q, n.q, qc)) -
                                        2.0 * dot(n.p, d.tensors.b(n.q, first)) +
                                        dot(n.p, d.tensors.b(qc, second));
                    const double l1 = sum.real() / (2.0 * omega);
                    const double size = cubic_size(d, n, first, 2.0, second) / (2.0 * omega);
                    return FirstLyapunov{{BifurcationType::hopf, l1, 0.0, omega, sign_of_coefficient(l1, size)}, size};
                });
        });
    });
}

// The sign of the second coefficient, whose terms are of the size of the square of the first one's.
auto second_sign(double l2, const Data& d, double first_size) -> int {
    return sign_of_coefficient(l2, std::min(d.scale, first_size * first_size));
}

auto flip_form(const Data& d) -> Result<NormalForm> {
    return critical_pair(d.at.a, -1.0, true).and_then([&](const NullPair& n) {
        return linear(shifted(d.at.a, 1.0, -1.0), d.tensors.b(n.q, n.q)).transform([&](const CVec& h) {
            const double c = dot(n.p, sum_of(d.tensors.c(n.q, n.q, n.q), d.tensors.b(n.q, h), 3.0)).real() / 6.0;
            const double size = cubic_size(d, n, h, 2.0, h) / 6.0;
            return NormalForm{BifurcationType::flip, c, 0.0, std::numbers::pi, -sign_of_coefficient(c, size)};
        });
    });
}

auto torus_form(const Data& d, Complex value) -> Result<NormalForm> {
    const double theta = std::abs(std::arg(value));
    // The strong resonances have normal forms of their own.
    constexpr std::array resonances{BifurcationType::resonance_1_1, BifurcationType::resonance_1_2,
                                    BifurcationType::resonance_1_3, BifurcationType::resonance_1_4};
    for (std::size_t k = 0; k < resonances.size(); ++k) {
        if (std::abs(std::polar(1.0, static_cast<double>(k + 1) * theta) - 1.0) < 1e-4) {
            return NormalForm{resonances.at(k), 0.0, 0.0, theta, 0};
        }
    }
    const Complex mu = std::polar(1.0, theta);
    return critical_pair(d.at.a, mu, false).and_then([&](const NullPair& n) {
        const CVec qc = conjugate(n.q);
        return linear(shifted(d.at.a, 1.0, -1.0), d.tensors.b(n.q, qc)).and_then([&](const CVec& first) {
            return linear(shifted(d.at.a, mu * mu, -1.0), d.tensors.b(n.q, n.q))
                .transform([&](const CVec& second) {
                    const CVec sum = sum_of(sum_of(d.tensors.c(n.q, n.q, qc), d.tensors.b(n.q, first), 2.0),
                                            d.tensors.b(qc, second));
                    const double re = 0.5 * (std::conj(mu) * dot(n.p, sum)).real();
                    return NormalForm{BifurcationType::neimark_sacker, re, 0.0, theta,
                                      sign_of_coefficient(re, 0.5 * cubic_size(d, n, first, 2.0, second))};
                });
        });
    });
}

// Null vectors of a matrix with a one-dimensional kernel, by bordering it with a generic vector;
// then the generalized ones: {q0, q1, p0, p1}.
auto jordan_chain(const Mat<double>& a) -> Result<std::array<CVec, 4>> {
    const std::size_t n = a.rows;
    const auto border = [n](const Mat<double>& m) {
        Mat<double> out(n + 1, n + 1);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                out.at(i, j) = m.at(i, j);
            }
            out.at(i, n) = out.at(n, i) = 1.0 + 0.37 * static_cast<double>(i);
        }
        return out;
    };
    const auto with_last = [n](const Vec& head, double last) {
        Vec out = head;
        out.push_back(last);
        return out;
    };
    const auto solved = [](const Mat<double>& m, Vec rhs) {
        return linear(m, std::move(rhs)).transform([](Vec x) {
            x.pop_back();
            return x;
        });
    };
    const Mat<double> right = border(a);
    const Mat<double> left = border(transposed(a));
    const Vec zero(n, 0.0);
    return solved(right, with_last(zero, 1.0)).and_then([&](Vec q0) {
        const double size = length(q0);
        for (double& x : q0) {
            x /= size;
        }
        return solved(right, with_last(q0, 0.0)).and_then([&, q0](const Vec& q1) {
            return solved(left, with_last(zero, 1.0)).and_then([&, q0, q1](Vec p1) -> Result<std::array<CVec, 4>> {
                const double overlap = std::inner_product(p1.begin(), p1.end(), q1.begin(), 0.0);
                if (!(std::abs(overlap) > 1e-8)) {
                    return make_error<std::array<CVec, 4>>(MathError::domain_error);
                }
                for (double& x : p1) {
                    x /= overlap;
                }
                return solved(left, with_last(p1, 0.0)).transform([&](Vec p0) {
                    const double along = std::inner_product(p0.begin(), p0.end(), q1.begin(), 0.0);
                    for (std::size_t i = 0; i < n; ++i) {
                        p0[i] -= along * p1[i];
                    }
                    return std::array<CVec, 4>{complex_of(q0), complex_of(q1), complex_of(p0), complex_of(p1)};
                });
            });
        });
    });
}

// The double zero: A q0 = 0, A q1 = q0, A^T p1 = 0, A^T p0 = p1, <p_i, q_j> = delta_ij.
auto takens_form(const Data& d) -> Result<NormalForm> {
    return jordan_chain(d.at.a).and_then([&](const std::array<CVec, 4>& v) -> Result<NormalForm> {
        const auto& [q0, q1, p0, p1] = v;
        const CVec bqq = d.tensors.b(q0, q0);
        const double first = 0.5 * dot(p1, bqq).real();
        const double second = dot(p0, bqq).real() + dot(p1, d.tensors.b(q0, q1)).real();
        return NormalForm{BifurcationType::bogdanov_takens, first, second, 0.0, 0};
    });
}

auto classify(const Data& d) -> Result<NormalForm> {
    const double near = 1e-5 * d.scale;
    const bool map = d.model.kind == SystemKind::map;
    std::size_t zeros = 0;
    for (const Complex& z : d.values) {
        if (std::abs(map ? z - 1.0 : z) < 30.0 * near) {
            ++zeros;
        }
    }
    if (!map && zeros == 2) {
        return takens_form(d);
    }
    if (map) {
        // A double multiplier splits like the square root of the rounding, so the window is wide.
        const auto near_to = [&](Complex at) {
            return std::ranges::count_if(d.values, [&](Complex z) { return std::abs(z - at) < 1e-3; });
        };
        if (near_to(1.0) == 2) {
            return NormalForm{BifurcationType::resonance_1_1, 0.0, 0.0, 0.0, 0};
        }
        if (near_to(-1.0) == 2) {
            return NormalForm{BifurcationType::resonance_1_2, 0.0, 0.0, std::numbers::pi, 0};
        }
    }
    if (zeros == 1) {
        return branching(d.model, d.at, d.tensors, d.mixed, d.fpp, d.place).transform([&](const Branching& b) {
            if (b.has_fold_b) {
                return b.has_alpha ? NormalForm{BifurcationType::fold, 0.5 * b.alpha, b.fold_b, 0.0, 0}
                                   : NormalForm{BifurcationType::cusp, b.cubic, b.fold_b, 0.0, b.cubic_sign};
            }
            if (b.has_alpha) {
                const auto type = b.beta * b.beta - b.alpha * b.gamma > 0.0 ? BifurcationType::transcritical
                                                                           : BifurcationType::branch_point;
                return NormalForm{type, b.alpha, b.beta, 0.0, 0};
            }
            if (b.has_beta && b.cubic_sign != 0) {
                return NormalForm{BifurcationType::pitchfork, b.cubic, b.beta, 0.0, b.cubic_sign};
            }
            return NormalForm{BifurcationType::branch_point, b.alpha, b.beta, 0.0, 0};
        });
    }
    for (const Complex& z : d.values) {
        if (!map && std::abs(z.real()) < near && z.imag() > 30.0 * near) {
            return first_lyapunov(d, z).and_then([&](const FirstLyapunov& first) -> Result<NormalForm> {
                const NormalForm form = first.form;
                if (form.criticality != 0) {
                    return form;
                }
                return second_lyapunov(d, form.frequency).transform([&](double l2) {
                    const int sign = second_sign(l2, d, first.size);
                    return sign == 0 ? form
                                     : NormalForm{BifurcationType::bautin, l2, 0.0, form.frequency, sign};
                });
            });
        }
        if (map && std::abs(z + 1.0) < near) {
            return flip_form(d);
        }
        if (map && std::abs(std::abs(z) - 1.0) < near && z.imag() > near) {
            return torus_form(d, z);
        }
    }
    return make_error<NormalForm>(MathError::domain_error);
}

auto normal_form(const Model& m, const Vec& x, const Vec& p) -> Result<NormalForm> {
    return gather(m, x, p).and_then([&](const Data& d) -> Result<NormalForm> {
        if (length(d.at.residual) > 1e-6 * (1.0 + length(x)) * d.scale) {
            return make_error<NormalForm>(MathError::domain_error);
        }
        return classify(d);
    });
}

// --- Continuation ------------------------------------------------------------------

struct State {
    Vec x;
    Vec p;
};

auto joined(const Vec& x, double parameter) -> Vec {
    Vec u = x;
    u.push_back(parameter);
    return u;
}
auto split(const Vec& u, const Vec& parameters, std::size_t which) -> State {
    State s{Vec(u.begin(), std::prev(u.end())), parameters};
    s.p.at(which) = u.back();
    return s;
}

// Newton's method on residual(x, p) = 0 together with normal . (u - anchor) = 0, u = (x, p_which).
auto correct(const Model& m, const Vec& parameters, const Vec& anchor, const Vec& normal) -> Result<Vec> {
    Vec u = anchor;
    const std::size_t n = m.n;
    // One step: what the iteration has settled on, or nothing yet.
    const auto step = [&](const Local& here) -> Result<std::optional<Vec>> {
        Mat<double> j(n + 1, n + 1);
        Vec r(n + 1);
        double off = 0.0;
        for (std::size_t i = 0; i <= n; ++i) {
            off += normal.at(i) * (u.at(i) - anchor.at(i));
            j.at(n, i) = normal.at(i);
        }
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < n; ++k) {
                j.at(i, k) = here.g.at(i, k);
            }
            j.at(i, n) = here.fp.at(i);
            r.at(i) = -here.residual.at(i);
        }
        r.at(n) = -off;
        // At a branch point the matrix is singular; a zero residual is still a solution.
        return linear(std::move(j), std::move(r)).transform([](Vec change) { return std::optional{std::move(change)}; }).or_else([&](MathError e) {
            return length(here.residual) < 1e-10 ? Result<std::optional<Vec>>{std::nullopt} : make_error<std::optional<Vec>>(e);
        }).and_then([&](const std::optional<Vec>& change) -> Result<std::optional<Vec>> {
            if (!change) {
                return std::optional{u};
            }
            std::ranges::transform(u, *change, u.begin(), std::plus{});
            if (length(*change) <= 1e-10 * (1.0 + length(u))) {
                return std::optional{u};
            }
            return length(u) < 1e12 ? Result<std::optional<Vec>>{std::nullopt} : make_error<std::optional<Vec>>(MathError::not_converged);
        });
    };
    return try_find_first(std::views::iota(0, 20), [&](int) {
        const State s = split(u, parameters, m.which);
        return local(m, s.x, s.p).and_then(step);
    }).and_then([](std::optional<Vec> found) { return found ? Result<Vec>{*std::move(found)} : make_error<Vec>(MathError::not_converged); });
}

struct Sample {
    Vec u;
    Vec tangent;
    CVec values;
    double det_bordered;  // sign
    std::array<double, 4> test;  // fold, branch, hopf or torus, flip
};

auto pair_product(const CVec& values, bool map) -> double {
    Complex product{1.0, 0.0};
    for (std::size_t i = 0; i < values.size(); ++i) {
        for (std::size_t j = i + 1; j < values.size(); ++j) {
            const Complex factor = map ? values[i] * values[j] - 1.0 : values[i] + values[j];
            product *= factor / (1.0 + std::abs(factor));
        }
    }
    return product.real();
}

auto sample(const Model& m, const Vec& parameters, const Vec& u, const Vec& orientation) -> Result<Sample> {
    const State s = split(u, parameters, m.which);
    const std::size_t n = m.n;
    return local(m, s.x, s.p).and_then([&](const Local& here) {
        Mat<double> j(n + 1, n + 1);
        Vec rhs(n + 1, 0.0);
        rhs.at(n) = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < n; ++k) {
                j.at(i, k) = here.g.at(i, k);
            }
            j.at(i, n) = here.fp.at(i);
        }
        for (std::size_t i = 0; i <= n; ++i) {
            j.at(n, i) = orientation.at(i);
        }
        return gauss(j, rhs).and_then([&](Solution<double> solved) {
            const double size = length(solved.x);
            for (double& x : solved.x) {
                x /= size;
            }
            Mat<double> bordered_matrix = j;
            for (std::size_t i = 0; i <= n; ++i) {
                bordered_matrix.at(n, i) = solved.x.at(i);
            }
            return gauss(bordered_matrix, rhs).and_then([&](const Solution<double>& det) {
                return eigenvalues(here.a).transform([&](CVec values) {
                    double flip = 1.0;
                    for (const Complex& z : values) {
                        flip *= z.imag() == 0.0 && z.real() < -1.0 ? -1.0 : 1.0;
                    }
                    const bool map = m.kind == SystemKind::map;
                    Sample out{u, solved.x, values, det.phase,
                               {solved.x.back(), det.phase, n >= 2 ? pair_product(values, map) : 1.0,
                                map ? flip : 1.0}};
                    return out;
                });
            });
        });
    });
}

auto stable_values(const CVec& values, bool map) -> bool {
    return std::ranges::all_of(values, [map](Complex z) { return map ? std::abs(z) < 1.0 : z.real() < 0.0; });
}

// The point where test function `index` vanishes between `from` and its successor at arclength h.
auto locate(const Model& m, const Vec& parameters, const Sample& from, const Sample& to, std::size_t index)
    -> std::optional<Vec> {
    double low = 0.0;
    double high = 1.0;
    const Vec chord = [&] {
        Vec d = to.u;
        std::ranges::transform(d, from.u, d.begin(), std::minus{});
        return d;
    }();
    const double size = length(chord);
    if (!(size > 0.0)) {
        return std::nullopt;
    }
    Vec normal = chord;
    for (double& x : normal) {
        x /= size;
    }
    const auto on_chord = [&](double share) {
        Vec at = from.u;
        std::ranges::transform(at, chord, at.begin(), [share](double a, double c) { return a + share * c; });
        return at;
    };
    Vec best = on_chord(0.5);
    for (int iteration = 0; iteration < 48; ++iteration) {
        const double middle = 0.5 * (low + high);
        const Vec guess = on_chord(middle);
        const auto u = correct(m, parameters, guess, normal);
        if (!u) {
            break;
        }
        const auto here = sample(m, parameters, *u, from.tangent);
        best = *u;
        if (!here) {
            break;  // exactly on the singular point
        }
        if ((here->test.at(index) > 0.0) == (from.test.at(index) > 0.0)) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return best;
}

auto valid(const ContinuationOptions& o) -> bool {
    return o.step > 0.0 && o.min_step > 0.0 && o.max_step >= o.min_step && std::isfinite(o.max_step) &&
           o.max_points >= 1 && o.max_points <= 100'000 && o.parameter_low <= o.parameter_high &&
           (o.direction == 1 || o.direction == -1);
}

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

}  // namespace

auto to_string(BifurcationType type) -> std::string_view {
    switch (type) {
        case BifurcationType::fold: return "fold";
        case BifurcationType::transcritical: return "transcritical";
        case BifurcationType::pitchfork: return "pitchfork";
        case BifurcationType::branch_point: return "branch point";
        case BifurcationType::hopf: return "Hopf";
        case BifurcationType::flip: return "flip";
        case BifurcationType::neimark_sacker: return "Neimark-Sacker";
        case BifurcationType::cusp: return "cusp";
        case BifurcationType::bogdanov_takens: return "Bogdanov-Takens";
        case BifurcationType::bautin: return "Bautin";
        case BifurcationType::resonance_1_1: return "1:1 resonance";
        case BifurcationType::resonance_1_2: return "1:2 resonance";
        case BifurcationType::resonance_1_3: return "1:3 resonance";
        case BifurcationType::resonance_1_4: return "1:4 resonance";
    }
    return "unknown";
}

auto analyze_bifurcation(const SymbolicSystem& system, std::span<const double> x,
                         std::span<const double> parameters, std::size_t which, SystemKind kind)
    -> Result<NormalForm> {
    if (!all_finite(x) || !all_finite(parameters)) {
        return make_error<NormalForm>(MathError::domain_error);
    }
    return build(system, which, kind, x.size(), parameters.size()).and_then([&](const Model& m) {
        return normal_form(m, Vec(x.begin(), x.end()), Vec(parameters.begin(), parameters.end()));
    });
}

auto continue_equilibria(const SymbolicSystem& system, std::span<const double> x0,
                         std::span<const double> parameters, std::size_t which,
                         const ContinuationOptions& options) -> Result<ContinuationBranch> {
    using Out = ContinuationBranch;
    if (!all_finite(x0) || !all_finite(parameters) || !valid(options)) {
        return make_error<Out>(MathError::domain_error);
    }
    return build(system, which, options.kind, x0.size(), parameters.size()).and_then([&](const Model& m) -> Result<Out> {
        const std::size_t n = m.n;
        const bool map = options.kind == SystemKind::map;
        const Vec base(parameters.begin(), parameters.end());
        Vec along(n + 1, 0.0);
        along.back() = static_cast<double>(options.direction);
        const Vec start = joined(Vec(x0.begin(), x0.end()), base[which]);
        return correct(m, base, start, along).and_then([&](const Vec& u) {
            return sample(m, base, u, along).or_else([&](MathError) {
                Vec other(n + 1, 0.0);  // the start is a fold: orient along the first state
                other.front() = 1.0;
                return sample(m, base, u, other);
            });
        }).and_then([&](const Sample& start_sample) -> Result<Out> {
            const auto point = [&](const Sample& s) {
                return BranchPoint{Vec(s.u.begin(), std::prev(s.u.end())), s.u.back(), s.values, stable_values(s.values, map)};
            };
            Out out{{point(start_sample)}, {}, ContinuationStop::max_points};
            Sample current = start_sample;
            double step = std::min(options.step, options.max_step);
            bool done = false;
            return try_repeat([&] { return !done && out.points.size() < options.max_points; }, [&]() -> Result<void> {
                const double slope = current.tangent.back();
                const double reach = options.arclength ? step : step / std::max(std::abs(slope), 1e-300);
                Vec guess = current.u;
                for (std::size_t i = 0; i <= n; ++i) {
                    guess[i] += reach * current.tangent[i];
                }
                Vec normal = current.tangent;
                if (!options.arclength) {
                    std::ranges::fill(normal, 0.0);
                    normal.back() = 1.0;
                }
                std::optional<Sample> next;
                if (std::isfinite(reach) && reach < 1e3 * step) {
                    const auto u = correct(m, base, guess, normal);
                    if (u) {
                        Vec moved = *u;
                        std::ranges::transform(moved, guess, moved.begin(), std::minus{});
                        if (auto s = sample(m, base, *u, current.tangent);
                            s && length(moved) <= 0.5 * reach &&
                            std::inner_product(s->tangent.begin(), s->tangent.end(), current.tangent.begin(), 0.0) > 0.9) {
                            next = std::move(*s);
                        }
                    }
                }
                if (!next) {
                    step *= 0.5;
                    if (step < options.min_step) {
                        out.stop = ContinuationStop::step_failed;
                        done = true;
                    return {};
                    }
                    return {};
                }
                const double parameter = next->u.back();
                if (parameter < options.parameter_low || parameter > options.parameter_high) {
                    out.stop = ContinuationStop::left_range;
                    done = true;
                    return {};
                }
                const auto changed = [&](std::size_t k) { return (current.test.at(k) > 0.0) != (next->test.at(k) > 0.0); };
                return try_for_each(std::views::iota(0UZ, 4UZ), [&](std::size_t k) -> Result<void> {
                    // On the side branch of a pitchfork the parameter turns where the branches cross.
                    if (!changed(k) || (k == 0 && changed(1))) {
                        return {};
                    }
                    const auto u = locate(m, base, current, *next, k);
                    if (!u) {
                        return {};
                    }
                    const State s = split(*u, base, which);
                    const auto form = normal_form(m, s.x, s.p);
                    if (form) {
                        out.bifurcations.push_back({*form, s.x, s.p[which]});
                    } else if (k != 2 || form.error() == MathError::not_implemented) {
                        // Located, but with no coefficients: a neutral saddle is the one false alarm.
                        constexpr std::array kinds{BifurcationType::fold, BifurcationType::branch_point,
                                                   BifurcationType::neimark_sacker, BifurcationType::flip};
                        out.bifurcations.push_back({{kinds.at(k), 0.0, 0.0, 0.0, 0}, s.x, s.p[which]});
                    }
                    return {};
                }).transform([&] {
                    current = std::move(*next);
                    out.points.push_back(point(current));
                    step = std::min(options.max_step, step * 1.3);
                });
            }).and_then([&]() -> Result<Out> { return std::move(out); });
        });
    });
}

auto switch_branch(const SymbolicSystem& system, std::span<const double> x,
                   std::span<const double> parameters, std::size_t which, double distance,
                   SystemKind kind) -> Result<std::vector<SwitchedPoint>> {
    using Out = std::vector<SwitchedPoint>;
    if (!all_finite(x) || !all_finite(parameters) || !(distance > 0.0) || !std::isfinite(distance)) {
        return make_error<Out>(MathError::domain_error);
    }
    const Vec state(x.begin(), x.end());
    const Vec base(parameters.begin(), parameters.end());
    return build(system, which, kind, x.size(), parameters.size()).and_then([&](const Model& shallow) {
        return gather(shallow, state, base).and_then([&](const Data& d) {
            return branching(d.model, d.at, d.tensors, d.mixed, d.fpp, d.place).and_then([&](const Branching& b) -> Result<Out> {
                if (b.has_fold_b || length(d.at.residual) > 1e-6 * d.scale) {
                    return make_error<Out>(MathError::domain_error);
                }
                // The roots (s, mu) of alpha s^2 + 2 beta s mu + gamma mu^2 = 0.
                std::vector<std::pair<double, double>> roots;
                if (!b.has_alpha) {
                    roots = {{1.0, 0.0}, {-b.gamma, 2.0 * b.beta}};
                } else {
                    const double disc = b.beta * b.beta - b.alpha * b.gamma;
                    if (!(disc > 0.0)) {
                        return make_error<Out>(MathError::domain_error);
                    }
                    roots = {{(-b.beta + std::sqrt(disc)) / b.alpha, 1.0}, {(-b.beta - std::sqrt(disc)) / b.alpha, 1.0}};
                }
                Vec best;
                for (const auto& [s, mu] : roots) {
                    Vec direction(d.model.n + 1);
                    for (std::size_t i = 0; i < d.model.n; ++i) {
                        direction[i] = mu * b.z[i] + s * b.null.q[i].real();
                    }
                    direction.back() = mu;
                    const double size = length(direction);
                    if (!(size > 0.0)) {
                        continue;
                    }
                    for (double& v : direction) {
                        v /= size;
                    }
                    if (best.empty() || std::abs(direction.back()) < std::abs(best.back())) {
                        best = std::move(direction);
                    }
                }
                if (best.empty()) {
                    return make_error<Out>(MathError::domain_error);
                }
                const Vec origin = joined(state, base[which]);
                Out out;
                return try_for_each(std::array{1.0, -1.0}, [&](const double side) -> Result<void> {
                    Vec guess = origin;
                    for (std::size_t i = 0; i < guess.size(); ++i) {
                        guess[i] += side * distance * best[i];
                    }
                    return correct(d.model, base, guess, best).transform([&](const auto& u) { out.push_back({Vec(u.begin(), std::prev(u.end())), u.back()}); });
                }).and_then([&]() -> Result<Out> { return std::move(out); });
            });
        });
    });
}

auto locate_codimension_two(const SymbolicSystem& system, std::span<const double> x,
                            std::span<const double> parameters, std::size_t first, std::size_t second,
                            BifurcationType type) -> Result<CodimensionTwo> {
    using Out = CodimensionTwo;
    const bool cusp = type == BifurcationType::cusp;
    const bool bautin = type == BifurcationType::bautin;
    if (!all_finite(x) || !all_finite(parameters) || first == second || second >= parameters.size() ||
        (!cusp && !bautin && type != BifurcationType::bogdanov_takens) || (!cusp && x.size() < 2)) {
        return make_error<Out>(MathError::domain_error);
    }
    return build(system, first, SystemKind::flow, x.size(), parameters.size())
                           .and_then([](Model m) { return deepen(std::move(m), true); }).and_then([&](const Model& m) -> Result<Out> {
        const std::size_t n = m.n;
        const auto parameters_at = [&](const Vec& u) {
            Vec p(parameters.begin(), parameters.end());
            p[first] = u.at(n);
            p[second] = u.at(n + 1);
            return p;
        };
        const auto determinant = [](const Mat<double>& a) -> double {
            const auto solved = gauss(a, Vec(a.rows, 0.0));
            if (!solved) {
                return 0.0;
            }
            double value = solved->phase;
            Mat<double> work = a;
            for (std::size_t k = 0; k < a.rows; ++k) {
                std::size_t best = k;
                for (std::size_t i = k + 1; i < a.rows; ++i) {
                    best = std::abs(work.at(i, k)) > std::abs(work.at(best, k)) ? i : best;
                }
                for (std::size_t j = 0; j < a.rows; ++j) {
                    std::swap(work.at(k, j), work.at(best, j));
                }
                value *= std::abs(work.at(k, k));
                for (std::size_t i = k + 1; i < a.rows; ++i) {
                    const double factor = work.at(i, k) / work.at(k, k);
                    for (std::size_t j = k; j < a.rows; ++j) {
                        work.at(i, j) -= factor * work.at(k, j);
                    }
                }
            }
            return value;
        };
        const auto equations = [&](const Vec& u) -> Result<Vec> {
            const Vec state(u.begin(), u.begin() + static_cast<std::ptrdiff_t>(n));
            const Vec p = parameters_at(u);
            const Values at = m.bindings(state, p);
            return local(m, state, p).and_then([&](const Local& here) -> Result<Vec> {
                Vec out = here.residual;
                if (bautin) {
                    // Zero real part of the oscillating pair, and zero first Lyapunov coefficient.
                    return gather(m, state, p).and_then([&](const Data& d) -> Result<Vec> {
                        const auto pair = std::ranges::min_element(d.values, {}, [](Complex z) {
                            return z.imag() > 1e-6 ? std::abs(z.real()) : std::numeric_limits<double>::max();
                        });
                        if (!(pair->imag() > 1e-6)) {
                            return make_error<Vec>(MathError::not_converged);
                        }
                        out.push_back(pair->real());
                        return first_lyapunov(d, *pair).transform([&](const FirstLyapunov& first_form) {
                            out.push_back(first_form.form.a);
                            return out;
                        });
                    });
                }
                out.push_back(determinant(here.a));
                if (!cusp) {
                    // The sum of the principal minors of order n - 1.
                    double minors = 0.0;
                    for (std::size_t skip = 0; skip < n; ++skip) {
                        Mat<double> minor(n - 1, n - 1);
                        for (std::size_t i = 0; i + 1 < n; ++i) {
                            for (std::size_t j = 0; j + 1 < n; ++j) {
                                minor.at(i, j) = here.a.at(i < skip ? i : i + 1, j < skip ? j : j + 1);
                            }
                        }
                        minors += determinant(minor);
                    }
                    out.push_back(minors);
                    return out;
                }
                return evaluate(m.second, at).and_then([&](const Vec& second_derivatives) {
                    return critical_pair(here.a, 0.0, true).transform([&](const NullPair& null) {
                        const Tensors t{n, second_derivatives, {}};
                        out.push_back(0.5 * dot(null.p, t.b(null.q, null.q)).real());
                        return out;
                    });
                });
            });
        };
        Vec u(x.begin(), x.end());
        u.push_back(parameters[first]);
        u.push_back(parameters[second]);
        bool converged = false;
        int iteration = 0;
        bool done = false;
        return try_repeat([&] { return !done && iteration < 40 && !converged; }, [&]() -> Result<void> {
            return equations(u).and_then([&](const auto& value) -> Result<void> {
                Mat<double> jacobian(n + 2, n + 2);
                return try_for_each(std::views::iota(0UZ, n + 2), [&](std::size_t j) -> Result<void> {
                    const double h = 6e-6 * (1.0 + std::abs(u[j]));
                    Vec high = u;
                    Vec low = u;
                    high[j] += h;
                    low[j] -= h;
                    return zip_results(equations(high), equations(low)).and_then(unpacked([&](const auto& a, const auto& b) -> Result<void> {
                        for (std::size_t i = 0; i < n + 2; ++i) {
                            jacobian.at(i, j) = (a.at(i) - b.at(i)) / (high[j] - low[j]);
                        }
                        return {};
                    }));
                }).and_then([&] { return linear(std::move(jacobian), value); }).and_then([&](const auto& step) -> Result<void> {
                    std::ranges::transform(u, step, u.begin(), std::minus{});
                    converged = length(step) <= 1e-9 * (1.0 + length(u));
                    if (!(length(u) < 1e9)) {
                        done = true;
                        return {};
                    }
                    ++iteration;
                    return {};
                });
            });
        }).and_then([&]() -> Result<Out> {
            if (!converged) {
                return make_error<Out>(MathError::not_converged);
            }
            const Vec state(u.begin(), u.begin() + static_cast<std::ptrdiff_t>(n));
            const Vec p = parameters_at(u);
            return gather(m, state, p).and_then([&](const Data& d) -> Result<Out> {
                if (bautin) {
                    const auto omega = std::ranges::max(d.values, {}, [&](Complex z) {
                        return std::abs(z.real()) < 1e-5 * d.scale ? z.imag() : 0.0;
                    }).imag();
                    return first_lyapunov(d, Complex{0.0, omega}).and_then([&](const FirstLyapunov& first_form) {
                        return second_lyapunov(d, omega).transform([&](double l2) {
                            return Out{{BifurcationType::bautin, l2, 0.0, omega, second_sign(l2, d, first_form.size)}, state, p};
                        });
                    });
                }
                const auto form = cusp ? branching(d.model, d.at, d.tensors, d.mixed, d.fpp, d.place).transform([&](const Branching& b) {
                                             return NormalForm{BifurcationType::cusp, b.cubic, b.fold_b, 0.0, b.cubic_sign};
                                         })
                                       : takens_form(d);
                return form.transform([&](const NormalForm& f) { return Out{f, state, p}; });
            });
        });
    });
}

// --- Periodic orbits -------------------------------------------------------------

namespace {

// The field and its Jacobian at fixed parameters.
class FixedField {
public:
    FixedField(const Model& m, const Vec& p) : model_(m), values_(m.bindings(Vec(m.n, 0.0), p)), input_(m.n, 0.0) {
        input_.append_range(p);
    }

    [[nodiscard]] auto slope(std::span<const double> y, std::span<double> out) -> Result<void> {
        return move_to(y).and_then([&] { return run(model_.field, out).or_else([&](MathError) {
            return walk(model_.system.equations, out);
        }); });
    }
    [[nodiscard]] auto jacobian(std::span<const double> y, std::span<double> out) -> Result<void> {
        Vec slope(model_.n);
        return slope_and_jacobian(y, slope, out);
    }
    [[nodiscard]] auto slope_and_jacobian(std::span<const double> y, std::span<double> slope, std::span<double> jacobian)
        -> Result<void> {
        both_.resize(slope.size() + jacobian.size());
        return move_to(y).and_then([&] {
            return run(model_.field_and_jacobian, both_)
                .transform([&] {
                    std::ranges::copy(std::span<const double>{both_}.first(slope.size()), slope.begin());
                    std::ranges::copy(std::span<const double>{both_}.subspan(slope.size()), jacobian.begin());
                })
                .or_else([&](MathError) {
                    return walk(model_.system.equations, slope).and_then([&] { return walk(model_.jacobian, jacobian); });
                });
        });
    }

private:
    [[nodiscard]] auto move_to(std::span<const double> y) -> Result<void> {
        for (std::size_t i = 0; i < model_.n; ++i) {
            if (!(std::abs(y[i]) < kEscape)) {
                return make_error<void>(MathError::overflow);
            }
            input_[i] = y[i];
        }
        return {};
    }
    [[nodiscard]] auto run(const std::shared_ptr<const tape::Tape>& program, std::span<double> out) -> Result<void> {
        return program ? program->run(input_, work_, out) : make_error<void>(MathError::not_implemented);
    }
    // The trees themselves: where there is no program, and for the error where one fails.
    [[nodiscard]] auto walk(const std::vector<Expr>& expressions, std::span<double> out) -> Result<void> {
        for (std::size_t i = 0; i < model_.n; ++i) {
            values_[model_.system.state[i]] = input_[i];
        }
        return evaluate(expressions, values_).transform([out](const Vec& v) { std::ranges::copy(v, out.begin()); });
    }

    Model model_;
    Values values_;
    Vec input_;
    Vec work_;
    Vec both_;
};

auto compiled(const Model& m, const Vec& p) -> std::pair<OdeRhs, OdeJacobian> {
    const auto field = std::make_shared<FixedField>(m, p);
    return {[field](double, std::span<const double> y, std::span<double> out) { return field->slope(y, out); },
            [field](double, std::span<const double> y, std::span<double> out) { return field->jacobian(y, out); }};
}

struct Flowed {
    Vec end;
    Mat<double> monodromy;
};

auto flow_of(const Model& m, const Vec& p, const Vec& x, double period) -> Result<Flowed> {
    const std::size_t n = m.n;
    FixedField field(m, p);
    Vec y0 = x;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            y0.push_back(i == j ? 1.0 : 0.0);
        }
    }
    Vec j(n * n);
    const OdeRhs augmented = [&](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        return field.slope_and_jacobian(y.first(n), d.first(n), j).transform([&] {
            for (std::size_t i = 0; i < n; ++i) {
                const auto row = std::span<const double>{j}.subspan(i * n, n);
                const auto out = d.subspan(n + i * n, n);
                std::ranges::fill(out, 0.0);
                for (std::size_t k = 0; k < n; ++k) {
                    const auto v = y.subspan(n + k * n, n);
                    for (std::size_t c = 0; c < n; ++c) {
                        out[c] += row[k] * v[c];
                    }
                }
            }
        });
    };
    const OdeOptions options{.method = OdeMethod::dop853, .relative = 1e-11, .absolute = 1e-13, .max_steps = kOrbitSteps, .continuous = false};
    return solve_ivp(augmented, 0.0, y0, period, options).and_then([n](const OdeSolution& solution) -> Result<Flowed> {
        const auto end = solution.final_state();
        if (!all_finite(end)) {
            return make_error<Flowed>(MathError::overflow);
        }
        Flowed out{Vec(end.begin(), end.begin() + static_cast<std::ptrdiff_t>(n)), Mat<double>(n, n)};
        out.monodromy.v.assign(end.begin() + static_cast<std::ptrdiff_t>(n), end.end());
        return out;
    });
}

struct OrbitSample {
    Vec u;  // point, period, parameter
    Vec tangent;
    CVec multipliers;
    Vec slope;  // f at the point, the phase condition
};

struct Shooting {
    const Model& m;
    const Vec& base;

    [[nodiscard]] auto parameters(double value) const -> Vec {
        Vec p = base;
        p[m.which] = value;
        return p;
    }
    // The residual's derivative, n + 1 rows by n + 2, with the residual in `residual`.
    [[nodiscard]] auto derivative(const Vec& u, const Vec& phase_point, const Vec& phase, Vec& residual,
                                  Mat<double>& monodromy) const -> Result<Mat<double>> {
        const std::size_t n = m.n;
        const Vec x(u.begin(), u.begin() + static_cast<std::ptrdiff_t>(n));
        const double period = u[n];
        const std::size_t last = n + 1;
        const double parameter = u[last];
        if (!(period > 0.0) || !all_finite(u)) {
            return make_error<Mat<double>>(MathError::not_converged);
        }
        const double h = 1e-6 * (1.0 + std::abs(parameter));
        const auto run = [&](double value) { return flow_of(m, parameters(value), x, period); };
        return run(parameter).and_then([&](const Flowed& here) {
            return run(parameter + h).and_then([&](const Flowed& high) {
                return run(parameter - h).and_then([&](const Flowed& low) {
                    Vec end_slope(n);
                    return compiled(m, parameters(parameter)).first(0.0, here.end, end_slope).transform([&] {
                        Mat<double> j(n + 2, n + 2);  // the last row is left for the caller
                        residual.assign(n + 2, 0.0);
                        monodromy = here.monodromy;
                        for (std::size_t i = 0; i < n; ++i) {
                            for (std::size_t k = 0; k < n; ++k) {
                                j.at(i, k) = monodromy.at(i, k) - (i == k ? 1.0 : 0.0);
                            }
                            j.at(i, n) = end_slope[i];
                            j.at(i, n + 1) = (high.end[i] - low.end[i]) / (2.0 * h);
                            residual[i] = here.end[i] - x[i];
                            j.at(n, i) = phase[i];
                            residual[n] += phase[i] * (x[i] - phase_point[i]);
                        }
                        return j;
                    });
                });
            });
        });
    }

    // Newton with the extra equation normal . (u - anchor) = 0, then the tangent and multipliers.
    [[nodiscard]] auto correct(const Vec& anchor, const Vec& normal, const Vec& phase_point, const Vec& phase,
                               const Vec& orientation) const -> Result<OrbitSample> {
        const std::size_t n = m.n;
        Vec u = anchor;
        double previous = std::numeric_limits<double>::infinity();
        for (int iteration = 0; iteration < 8; ++iteration) {
            Vec residual;
            Mat<double> monodromy;
            auto j = derivative(u, phase_point, phase, residual, monodromy);
            if (!j) {
                return make_error<OrbitSample>(j.error());
            }
            for (std::size_t i = 0; i < n + 2; ++i) {
                const std::size_t last = n + 1;
                j->at(last, i) = normal[i];
                residual[last] += normal[i] * (u[i] - anchor[i]);
            }
            if (length(residual) <= 1e-8 * (1.0 + length(u))) {
                return finish(u, *j, monodromy, orientation);
            }
            // A guess Newton cannot use costs three integrations an iteration: give it up early.
            const double size = length(residual);
            if (iteration > 2 && size > 0.6 * previous) {
                break;
            }
            previous = size;
            const auto step = linear(*j, residual);
            if (!step) {
                return make_error<OrbitSample>(step.error());
            }
            std::ranges::transform(u, *step, u.begin(), std::minus{});
        }
        return make_error<OrbitSample>(MathError::not_converged);
    }

    [[nodiscard]] auto finish(const Vec& u, Mat<double> j, const Mat<double>& monodromy,
                              const Vec& orientation) const -> Result<OrbitSample> {
        const std::size_t n = m.n;
        const std::size_t last = n + 1;
        Vec rhs(n + 2, 0.0);
        rhs[last] = 1.0;
        for (std::size_t i = 0; i < n + 2; ++i) {
            j.at(last, i) = orientation[i];
        }
        return linear(std::move(j), std::move(rhs)).and_then([&](Vec tangent) {
            const double size = length(tangent);
            for (double& v : tangent) {
                v /= size;
            }
            return eigenvalues(monodromy).and_then([&](CVec values) {
                const auto trivial = std::ranges::min_element(values, {}, [](Complex z) { return std::abs(z - 1.0); });
                values.erase(trivial);
                Vec slope(n);
                const Vec x(u.begin(), u.begin() + static_cast<std::ptrdiff_t>(n));
                return compiled(m, parameters(u.back())).first(0.0, x, slope).transform([&] {
                    const double speed = length(slope);
                    for (double& v : slope) {
                        v /= speed;
                    }
                    return OrbitSample{u, tangent, values, slope};
                });
            });
        });
    }
};

// Fold, flip, torus, and a real multiplier crossing 1.
auto orbit_tests(const OrbitSample& s) -> std::array<int, 4> {
    int below = 0;
    int above = 0;
    int torus = 0;
    for (const Complex& z : s.multipliers) {
        below += z.imag() == 0.0 && z.real() < -1.0 ? 1 : 0;
        above += z.imag() == 0.0 && z.real() > 1.0 ? 1 : 0;
        torus += z.imag() != 0.0 && std::abs(z) > 1.0 ? 1 : 0;
    }
    return {s.tangent.back() > 0.0 ? 1 : 0, below % 2, torus, above % 2};
}

}  // namespace

auto periodic_orbit_from_hopf(const SymbolicSystem& system, std::span<const double> x,
                              std::span<const double> parameters, std::size_t which, double offset)
    -> Result<PeriodicOrbit> {
    using Out = PeriodicOrbit;
    if (!all_finite(x) || !all_finite(parameters) || !std::isfinite(offset) || offset == 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    const Vec state(x.begin(), x.end());
    const Vec base(parameters.begin(), parameters.end());
    return build(system, which, SystemKind::flow, x.size(), parameters.size()).and_then([&](const Model& m) -> Result<Out> {
        return normal_form(m, state, base).and_then([&](const NormalForm& form) -> Result<Out> {
            if (form.type != BifurcationType::hopf || form.criticality == 0) {
                return make_error<Out>(MathError::domain_error);
            }
            Vec p = base;
            p[which] += offset;
            Vec along(m.n + 1, 0.0);
            along.back() = 1.0;
            return correct(m, p, joined(state, p[which]), along).and_then([&](const Vec& u) {
                const Vec equilibrium(u.begin(), std::prev(u.end()));
                return local(m, equilibrium, p).and_then([&](const Local& here) {
                    return eigenvalues(here.a).and_then([&](const CVec& values) {
                        const auto pair = std::ranges::min_element(values, {}, [&](Complex z) {
                            return std::abs(z - Complex{0.0, form.frequency});
                        });
                        const double radius = -pair->real() / (form.a * form.frequency);
                        if (!(radius > 0.0) || !(pair->imag() > 0.0)) {
                            return make_error<Out>(MathError::domain_error);
                        }
                        // The normal form is local: a predicted orbit this large is outside it.
                    if (!(2.0 * std::sqrt(radius) <= 1.0 + length(equilibrium))) {
                        return make_error<Out>(MathError::domain_error);
                    }
                    const Complex value = *pair;
                        return eigenvector(here.a, value).and_then([&](const CVec& q) {
                            Vec guess = equilibrium;
                            for (std::size_t i = 0; i < m.n; ++i) {
                                guess[i] += 2.0 * std::sqrt(radius) * q[i].real();
                            }
                            const auto [rhs, jacobian] = compiled(m, p);
                            return find_periodic_orbit(rhs, guess, 2.0 * std::numbers::pi / value.imag(),
                                                       {.max_newton = 6, .integration = {.max_steps = kOrbitSteps},
                                                    .jacobian = jacobian});
                        });
                    });
                });
            });
        });
    });
}

// --- Jets for the Poincare map ---------------------------------------------------

namespace {

// Polynomials in the coordinates of the section, up to degree 3, as coefficient vectors.
struct Jets {
    std::vector<std::vector<unsigned>> monomials;  // the constant first, then by degree
    std::vector<std::array<std::size_t, 3>> products;  // (i, j, k): monomial i times j is k

    explicit Jets(std::size_t variables) {
        monomials.emplace_back(variables, 0U);
        for (std::size_t first = 0, degree = 1; degree <= 3; ++degree) {
            const std::size_t last = monomials.size();
            for (std::size_t at = first; at < last; ++at) {
                for (std::size_t v = 0; v < variables; ++v) {
                    auto next = monomials[at];
                    ++next[v];
                    if (!std::ranges::contains(monomials, next)) {
                        monomials.push_back(next);
                    }
                }
            }
            first = last;
        }
        for (std::size_t i = 0; i < monomials.size(); ++i) {
            for (std::size_t j = 0; j < monomials.size(); ++j) {
                auto sum = monomials[i];
                std::ranges::transform(sum, monomials[j], sum.begin(), std::plus{});
                const auto at = std::ranges::find(monomials, sum);
                if (at != monomials.end()) {
                    products.push_back({i, j, static_cast<std::size_t>(at - monomials.begin())});
                }
            }
        }
    }
    [[nodiscard]] auto size() const -> std::size_t { return monomials.size(); }
    [[nodiscard]] auto times(const Vec& a, const Vec& b) const -> Vec {
        Vec out(size(), 0.0);
        for (const auto& [i, j, k] : products) {
            out[k] += a[i] * b[j];
        }
        return out;
    }
};

// sum_terms c * prod (increment_v)^e_v + the constant value, by component.
auto field_of_jets(const Jets& jets, const std::vector<TaylorTerm>& terms, const Vec& constant,
                   const std::vector<Vec>& increment) -> std::vector<Vec> {
    std::vector<Vec> out(constant.size(), Vec(jets.size(), 0.0));
    for (std::size_t i = 0; i < constant.size(); ++i) {
        out[i][0] = constant[i];
    }
    for (const TaylorTerm& term : terms) {
        Vec product(jets.size(), 0.0);
        product[0] = term.coefficient;
        for (std::size_t v = 0; v < increment.size(); ++v) {
            for (unsigned k = 0; k < term.exponents[v]; ++k) {
                product = jets.times(product, increment[v]);
            }
        }
        std::ranges::transform(out[term.component], product, out[term.component].begin(), std::plus{});
    }
    return out;
}

// The field as a jet at the jet x.
auto field_at(const Model& m, const Jets& jets, const std::vector<Derivative>& table, const Vec& p,
              const std::vector<Vec>& x) -> Result<std::vector<Vec>> {
    Vec base(m.n);
    std::vector<Vec> increment = x;
    for (std::size_t i = 0; i < m.n; ++i) {
        base[i] = x[i][0];
        increment[i][0] = 0.0;
    }
    const Values at = m.bindings(base, p);
    return evaluate(m.system.equations, at).and_then([&](const Vec& constant) {
        return taylor_terms(table, at).transform([&](const std::vector<TaylorTerm>& terms) {
            return field_of_jets(jets, terms, constant, increment);
        });
    });
}

// Orthonormal vectors spanning the complement of the unit vector `normal`.
auto complement(const Vec& normal) -> std::vector<Vec> {
    std::vector<Vec> out;
    const std::size_t n = normal.size();
    const auto skip = static_cast<std::size_t>(
        std::ranges::max_element(normal, {}, [](double v) { return std::abs(v); }) - normal.begin());
    for (std::size_t k = 0; k < n; ++k) {
        if (k == skip) {
            continue;
        }
        Vec v(n, 0.0);
        v[k] = 1.0;
        const auto remove = [&](const Vec& u) {
            const double along = std::inner_product(v.begin(), v.end(), u.begin(), 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                v[i] -= along * u[i];
            }
        };
        remove(normal);
        std::ranges::for_each(out, remove);
        const double size = length(v);
        for (double& c : v) {
            c /= size;
        }
        out.push_back(std::move(v));
    }
    return out;
}

// The Poincare map's Taylor terms of degree 1 to 3 at the orbit through `point`.
auto poincare_terms(const Model& m, const Vec& p, const Vec& point, double period)
    -> Result<std::vector<TaylorTerm>> {
    using Out = std::vector<TaylorTerm>;
    const std::size_t n = m.n;
    const std::size_t dims = n - 1;
    const Jets jets(dims);
    const std::size_t width = jets.size();
    Vec normal(n);
    return evaluate(m.system.equations, m.bindings(point, p)).and_then([&](const auto& slope) -> Result<Out> {
        normal = slope;
        const double speed = length(normal);
        if (!(speed > 0.0)) {
            return make_error<Out>(MathError::domain_error);
        }
        for (double& v : normal) {
            v /= speed;
        }
        const std::vector<Vec> section = complement(normal);
        return derivative_table(m, 3).and_then([&](const auto& made) -> Result<Out> {
            const std::vector<Derivative>& table = made;
            Vec y0(n * width, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                const std::size_t first = i * width;
                y0.at(first) = point[i];
                for (std::size_t v = 0; v < dims; ++v) {
                    const std::size_t linear = first + 1 + v;
                    y0.at(linear) = section[v][i];
                }
            }
            const auto unpack = [n, width](std::span<const double> y) {
                std::vector<Vec> x(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const auto part = y.subspan(i * width, width);
                    x[i].assign(part.begin(), part.end());
                }
                return x;
            };
            const OdeRhs rhs = [&](double, std::span<const double> y, std::span<double> d) -> Result<void> {
                return field_at(m, jets, table, p, unpack(y)).transform([&](const std::vector<Vec>& f) {
                    for (std::size_t i = 0; i < n; ++i) {
                        std::ranges::copy(f[i], d.subspan(i * width, width).begin());
                    }
                });
            };
            const OdeOptions options{.method = OdeMethod::dop853, .relative = 1e-11, .absolute = 1e-12,
                                     .max_steps = kOrbitSteps, .continuous = false};
            return solve_ivp(rhs, 0.0, y0, period, options).and_then([&](const auto& run) -> Result<Out> {
                const std::vector<Vec> x = unpack(run.final_state());
                // The time to the section, tau(delta): x(T + tau) = x + y1 tau + y2 tau^2 + y3 tau^3.
                return field_at(m, jets, table, p, x).and_then([&](const std::vector<Vec>& y1) -> Result<Out> {
                    // y2 = Df y1 / 2 and y3 = (Df y2 + D2f(y1, y1) / 2) / 3 at x, both read off the field along
                    // x + s y1 + s^2 y2 by differences in s.
                    const auto along = [&](const std::vector<Vec>& second, double h) {
                        std::vector<Vec> moved = x;
                        for (std::size_t i = 0; i < n; ++i) {
                            for (std::size_t k = 0; k < width; ++k) {
                                moved[i][k] += h * y1[i][k] + h * h * second[i][k];
                            }
                        }
                        return field_at(m, jets, table, p, moved);
                    };
                    const double h = 1e-4;
                    const std::vector<Vec> none(n, Vec(width, 0.0));
                    return along(none, h).and_then([&](const std::vector<Vec>& up) {
                        return along(none, -h).and_then([&](const std::vector<Vec>& down) {
                            std::vector<Vec> y2 = none;
                            for (std::size_t i = 0; i < n; ++i) {
                                for (std::size_t k = 0; k < width; ++k) {
                                    y2[i][k] = (up[i][k] - down[i][k]) / (4.0 * h);
                                }
                            }
                            return along(y2, h).and_then([&](const std::vector<Vec>& high) {
                                return along(y2, -h).transform([&](const std::vector<Vec>& low) {
                                    std::vector<Vec> y3 = none;
                                    for (std::size_t i = 0; i < n; ++i) {
                                        for (std::size_t k = 0; k < width; ++k) {
                                            // f(x + s y1 + s^2 y2) = y1 + 2 y2 s + 3 y3 s^2 + ...
                                            y3[i][k] = (high[i][k] - 2.0 * y1[i][k] + low[i][k]) / (6.0 * h * h);
                                        }
                                    }
                                    const auto height = [&](const std::vector<Vec>& v, bool offset) {
                                        Vec out(width, 0.0);
                                        for (std::size_t i = 0; i < n; ++i) {
                                            for (std::size_t k = 0; k < width; ++k) {
                                                out[k] += normal[i] * v[i][k];
                                            }
                                            out[0] -= offset ? normal[i] * point[i] : 0.0;
                                        }
                                        return out;
                                    };
                                    const Vec g0 = height(x, true);
                                    const Vec g1 = height(y1, false);
                                    const Vec g2 = height(y2, false);
                                    const Vec g3 = height(y3, false);
                                    Vec tau(width, 0.0);
                                    for (int iteration = 0; iteration < 8; ++iteration) {
                                        const Vec squared = jets.times(tau, tau);
                                        Vec value = g0;
                                        const Vec a = jets.times(g1, tau);
                                        const Vec b = jets.times(g2, squared);
                                        const Vec c = jets.times(g3, jets.times(squared, tau));
                                        for (std::size_t k = 0; k < width; ++k) {
                                            value[k] += a[k] + b[k] + c[k];
                                            tau[k] -= value[k] / g1[0];
                                        }
                                    }
                                    const Vec squared = jets.times(tau, tau);
                                    const Vec cubed = jets.times(squared, tau);
                                    Out out;
                                    std::vector<Vec> landed = x;
                                    for (std::size_t i = 0; i < n; ++i) {
                                        const Vec a = jets.times(y1[i], tau);
                                        const Vec b = jets.times(y2[i], squared);
                                        const Vec c = jets.times(y3[i], cubed);
                                        for (std::size_t k = 0; k < width; ++k) {
                                            landed[i][k] += a[k] + b[k] + c[k];
                                        }
                                        landed[i][0] -= point[i];
                                    }
                                    for (std::size_t v = 0; v < dims; ++v) {
                                        for (std::size_t k = 1; k < width; ++k) {
                                            double value = 0.0;
                                            for (std::size_t i = 0; i < n; ++i) {
                                                value += section[v][i] * landed[i][k];
                                            }
                                            out.push_back({v, jets.monomials[k], value});
                                        }
                                    }
                                    return out;
                                });
                            });
                        });
                    });
                });
            });
        });
    });
}

// A map given by its Taylor terms, as the data the normal forms of maps are computed from.
auto map_data(std::size_t n, const std::vector<TaylorTerm>& terms) -> Result<Data> {
    Local at{Vec(n, 0.0), Mat<double>(n, n), Mat<double>(n, n), Vec(n, 0.0)};
    Tensors tensors{n, Vec(n * n * n, 0.0), Vec(n * n * n * n, 0.0)};
    for (const TaylorTerm& term : terms) {
        std::vector<std::size_t> indices;
        double factorials = 1.0;
        for (std::size_t v = 0; v < n; ++v) {
            for (unsigned k = 1; k <= term.exponents[v]; ++k) {
                indices.push_back(v);
                factorials *= k;
            }
        }
        const double derivative = term.coefficient * factorials;
        do {
            std::size_t flat = term.component;
            for (const std::size_t i : indices) {
                flat = flat * n + i;
            }
            if (indices.size() == 1) {
                at.a.at(term.component, indices.front()) = derivative;
            } else if (indices.size() == 2) {
                tensors.second.at(flat) = derivative;
            } else {
                tensors.third.at(flat) = derivative;
            }
        } while (std::ranges::next_permutation(indices).found);
    }
    at.g = at.a;
    for (std::size_t i = 0; i < n; ++i) {
        at.g.at(i, i) -= 1.0;
    }
    return eigenvalues(at.a).transform([&](CVec values) {
        double scale = 1.0;
        for (const double a : at.a.v) {
            scale = std::max(scale, std::abs(a));
        }
        Model model;
        model.n = n;
        model.kind = SystemKind::map;
        return Data{.model = model, .at_values = {}, .at = at, .tensors = tensors,
                    .mixed = Mat<double>(n, n), .fpp = Vec(n, 0.0), .values = values, .scale = scale, .place = {1.0, 1.0}};
    });
}

}  // namespace

auto orbit_normal_form(const SymbolicSystem& system, std::span<const double> point, double period,
                       std::span<const double> parameters, std::size_t which, BifurcationType type)
    -> Result<NormalForm> {
    using Out = NormalForm;
    const bool fold = type == BifurcationType::fold;
    const bool flip = type == BifurcationType::flip;
    if (!all_finite(point) || !all_finite(parameters) || !(period > 0.0) || !std::isfinite(period) ||
        point.size() < 2 || (!fold && !flip && type != BifurcationType::neimark_sacker)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (point.size() > 6) {
        return make_error<Out>(MathError::not_implemented);
    }
    return build(system, which, SystemKind::flow, point.size(), parameters.size()).and_then([&](const Model& m) {
        const Vec start(point.begin(), point.end());
        const Vec p(parameters.begin(), parameters.end());
        // The expansion is costly: first see, cheaply, that this is a periodic orbit.
        return flow_of(m, p, start, period)
            .and_then([&](const Flowed& once) -> Result<std::vector<TaylorTerm>> {
                Vec gap = once.end;
                std::ranges::transform(gap, start, gap.begin(), std::minus{});
                if (!(length(gap) <= 1e-3 * (1.0 + length(start)))) {
                    return make_error<std::vector<TaylorTerm>>(MathError::domain_error);
                }
                // The multipliers of the flow are those of the Poincare map and one more equal
                // to 1, so the critical one can be looked for before the costly expansion.
                return eigenvalues(once.monodromy).and_then([&](const CVec& values) -> Result<std::vector<TaylorTerm>> {
                    const auto near = [&](Complex z) {
                        if (fold) {
                            return std::abs(z - 1.0) < 2e-2;
                        }
                        return flip ? std::abs(z + 1.0) < 2e-2
                                    : z.imag() > 1e-6 && std::abs(std::abs(z) - 1.0) < 2e-2;
                    };
                    if (std::ranges::count_if(values, near) < (fold ? 2 : 1)) {
                        return make_error<std::vector<TaylorTerm>>(MathError::domain_error);
                    }
                    if (std::ranges::any_of(values, [](Complex z) { return std::abs(z) > 1e6; })) {
                        return make_error<std::vector<TaylorTerm>>(MathError::not_implemented);
                    }
                    return poincare_terms(m, p, start, period);
                });
            })
            .and_then([&](const std::vector<TaylorTerm>& terms) { return map_data(m.n - 1, terms); })
            .and_then([&](const Data& d) -> Result<Out> {
                const Complex wanted = fold ? Complex{1.0, 0.0} : Complex{-1.0, 0.0};
                const auto nearest = std::ranges::min_element(d.values, {}, [&](Complex z) {
                    if (fold || flip) {
                        return std::abs(z - wanted);
                    }
                    return z.imag() > 1e-6 ? std::abs(std::abs(z) - 1.0) : std::numeric_limits<double>::max();
                });
                const Complex value = *nearest;
                const double off = fold || flip ? std::abs(value - wanted) : std::abs(std::abs(value) - 1.0);
                if (!(off < 1e-2) || (!fold && !flip && !(value.imag() > 1e-6))) {
                    return make_error<Out>(MathError::domain_error);
                }
                if (flip) {
                    return flip_form(d);
                }
                if (!fold) {
                    return torus_form(d, value);
                }
                return critical_pair(d.at.a, value, true).transform([&](const NullPair& null) {
                    const double a = 0.5 * dot(null.p, d.tensors.b(null.q, null.q)).real();
                    return NormalForm{BifurcationType::fold, a, 0.0, 0.0, 0};
                });
            });
    });
}

auto switch_to_doubled_orbit(const SymbolicSystem& system, std::span<const double> point, double period,
                             std::span<const double> parameters, std::size_t which, double amplitude)
    -> Result<DoubledOrbit> {
    using Out = DoubledOrbit;
    if (!all_finite(point) || !all_finite(parameters) || !(period > 0.0) || !std::isfinite(period) ||
        !std::isfinite(amplitude) || amplitude == 0.0 || point.size() < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    return build(system, which, SystemKind::flow, point.size(), parameters.size()).and_then([&](const Model& m) {
        const std::size_t n = m.n;
        const Vec base(parameters.begin(), parameters.end());
        const Vec x(point.begin(), point.end());
        // A far guess is not a small branch next to this orbit, and shooting from it is costly.
        if (std::abs(amplitude) > 1.0 + length(x)) {
            return make_error<Out>(MathError::domain_error);
        }
        return flow_of(m, base, x, period).and_then([&](const Flowed& once) {
            return eigenvalues(once.monodromy).and_then([&](const CVec& values) -> Result<Out> {
                const auto critical = std::ranges::min_element(values, {}, [](Complex z) { return std::abs(z + 1.0); });
                if (!(std::abs(*critical + 1.0) < 1e-2)) {
                    return make_error<Out>(MathError::domain_error);
                }
                return eigenvector(once.monodromy, *critical).and_then([&](CVec q) {
                    q = realified(std::move(q));
                    const Shooting shooting{m, base};
                    // The orbit at distance `size` along q, by Newton from `guess`.
                    const auto solve = [&](double size, const Vec& guess) -> Result<OrbitSample> {
                        Vec anchor = x;
                        Vec normal(n + 2, 0.0);
                        for (std::size_t i = 0; i < n; ++i) {
                            anchor[i] += size * q[i].real();
                            normal[i] = q[i].real();
                        }
                        Vec phase(n);
                        return compiled(m, base).first(0.0, anchor, phase).and_then([&] {
                            // Keep the guess's distance along q at `size`.
                            Vec from = guess;
                            double along = 0.0;
                            for (std::size_t i = 0; i < n; ++i) {
                                along += normal[i] * (from[i] - anchor[i]);
                            }
                            for (std::size_t i = 0; i < n; ++i) {
                                from[i] -= along * normal[i];
                            }
                            return shooting.correct(from, normal, anchor, phase, normal);
                        });
                    };
                    const auto plain = [&](double size) {
                        Vec guess = x;
                        for (std::size_t i = 0; i < n; ++i) {
                            guess[i] += size * q[i].real();
                        }
                        guess.push_back(2.0 * period);
                        guess.push_back(base[which]);
                        return guess;
                    };
                    // A large step can leave the reach of Newton's method (a subcritical orbit seen
                    // from the parameter of the doubling even blows up): predict from half the
                    // amplitude, the offset growing with it and the parameter with its square.
                    return solve(amplitude, plain(amplitude))
                        .or_else([&](MathError) {
                            return solve(0.5 * amplitude, plain(0.5 * amplitude)).and_then([&](const OrbitSample& half) {
                                Vec guess = half.u;
                                for (std::size_t i = 0; i < n; ++i) {
                                    guess[i] = x[i] + 2.0 * (half.u[i] - x[i]);
                                }
                                guess.back() = base[which] + 4.0 * (half.u.back() - base[which]);
                                return solve(amplitude, guess);
                            });
                        })
                        .transform([&](const OrbitSample& s) {
                            return DoubledOrbit{Vec(s.u.begin(), s.u.begin() + static_cast<std::ptrdiff_t>(n)), s.u[n],
                                                s.u.back()};
                        });
                });
            });
        });
    });
}

auto continue_periodic_orbits(const SymbolicSystem& system, std::span<const double> point, double period,
                              std::span<const double> parameters, std::size_t which,
                              const ContinuationOptions& options) -> Result<OrbitBranch> {
    using Out = OrbitBranch;
    if (!all_finite(point) || !all_finite(parameters) || !(period > 0.0) || !std::isfinite(period) ||
        !valid(options) || options.kind != SystemKind::flow || point.size() < 2) {
        return make_error<Out>(MathError::domain_error);
    }
    return build(system, which, SystemKind::flow, point.size(), parameters.size()).and_then([&](const Model& m) -> Result<Out> {
        const std::size_t n = m.n;
        const Vec base(parameters.begin(), parameters.end());
        const Shooting shooting{m, base};
        Vec along(n + 2, 0.0);
        along.back() = static_cast<double>(options.direction);
        Vec start(point.begin(), point.end());
        Vec phase(n);
        return compiled(m, base).first(0.0, start, phase).and_then([&] {
            const Vec phase_point = start;
        start.push_back(period);
        start.push_back(base[which]);
        Vec fixed(n + 2, 0.0);
        fixed.back() = 1.0;
            return shooting.correct(start, fixed, phase_point, phase, along).and_then([&](const OrbitSample& start_sample) -> Result<Out> {
                const auto orbit_point = [n](const OrbitSample& s) {
                    return OrbitPoint{Vec(s.u.begin(), s.u.begin() + static_cast<std::ptrdiff_t>(n)), s.u[n], s.u.back(),
                                      s.multipliers,
                                      std::ranges::all_of(s.multipliers, [](Complex z) { return std::abs(z) < 1.0; })};
                };
                Out out{{orbit_point(start_sample)}, {}, ContinuationStop::max_points};
                OrbitSample current = start_sample;
                double step = std::min(options.step, options.max_step);
                while (out.points.size() < options.max_points) {
                    const Vec here(current.u.begin(), current.u.begin() + static_cast<std::ptrdiff_t>(n));
                    const auto at = [&](double distance) {
                        Vec guess = current.u;
                        for (std::size_t i = 0; i < n + 2; ++i) {
                            guess[i] += distance * current.tangent[i];
                        }
                        Vec normal = current.tangent;
                        if (!options.arclength) {
                            std::ranges::fill(normal, 0.0);
                            normal.back() = 1.0;
                        }
                        return shooting.correct(guess, normal, here, current.slope, current.tangent);
                    };
                    const double reach = options.arclength ? step
                                                           : step / std::max(std::abs(current.tangent.back()), 1e-3);
                    auto next = at(reach);
                    const bool accepted = next && std::inner_product(next->tangent.begin(), next->tangent.end(),
                                                                     current.tangent.begin(), 0.0) > 0.8;
                    if (!accepted) {
                        step *= 0.5;
                        if (step < options.min_step) {
                            out.stop = ContinuationStop::step_failed;
                            break;
                        }
                        continue;
                    }
                    if (next->u.back() < options.parameter_low || next->u.back() > options.parameter_high) {
                        out.stop = ContinuationStop::left_range;
                        break;
                    }
                    const auto before = orbit_tests(current);
                    const auto after = orbit_tests(*next);
                    constexpr std::array kinds{BifurcationType::fold, BifurcationType::flip, BifurcationType::neimark_sacker,
                                               BifurcationType::branch_point};
                    for (std::size_t k = 0; k < 4; ++k) {
                        if (before.at(k) == after.at(k) || (k == 3 && before[0] != after[0])) {
                            continue;
                        }
                        double low = 0.0;
                        double high = reach;
                        Vec best = next->u;
                        for (int iteration = 0; iteration < 14; ++iteration) {
                            const double middle = 0.5 * (low + high);
                            const auto s = at(middle);
                            if (!s) {
                                break;
                            }
                            best = s->u;
                            (orbit_tests(*s).at(k) == before.at(k) ? low : high) = middle;
                        }
                        out.bifurcations.push_back(
                            {kinds.at(k), Vec(best.begin(), best.begin() + static_cast<std::ptrdiff_t>(n)), best[n], best.back()});
                    }
                    current = std::move(*next);
                    out.points.push_back(orbit_point(current));
                    step = std::min(options.max_step, step * 1.3);
                }
                return out;
            });
        });
    });
}

}  // namespace nimblecas
