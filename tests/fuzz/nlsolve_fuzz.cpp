// Fuzz tests for nimblecas.nlsolve.
// @author Olumuyiwa Oluwasanmi
//
// Systems are built from a known solution; the reported residual and evaluation count are
// recomputed, and convergence is believed only if the residual bears it out.

import std;
import nimblecas.core;
import nimblecas.nlsolve;
import nimblecas.fuzz;

using namespace nimblecas;
namespace nl = nimblecas::nlsolve;

namespace {

using Ints = std::vector<std::int64_t>;
using Vec = std::vector<double>;

[[nodiscard]] auto at(const Ints& v, std::size_t i) -> double {
    return v.empty() ? 0.0 : static_cast<double>(v.at(i % v.size()));
}

// F(x) = M (x - x*) with M diagonally dominant, so x* is the only zero.
struct Linear {
    std::vector<Vec> m;
    Vec root;

    [[nodiscard]] auto value(std::span<const double> x) const -> Vec {
        Vec out;
        for (const Vec& row : m) {
            double sum = 0.0;
            for (std::size_t j = 0; j < row.size(); ++j) {
                sum += row.at(j) * (x.subspan(j).front() - root.at(j));
            }
            out.push_back(sum);
        }
        return out;
    }
    [[nodiscard]] auto flat() const -> Vec { return std::views::join(m) | std::ranges::to<Vec>(); }
};

[[nodiscard]] auto linear(const Ints& v, std::size_t n) -> Linear {
    Linear out;
    std::size_t k = 0;
    for (std::size_t i = 0; i < n; ++i) {
        Vec row;
        double off = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            row.push_back(std::fmod(at(v, k++), 3.0));
            off += std::abs(row.back());
        }
        row.at(i) = off + 1.0;
        out.m.push_back(row);
        out.root.push_back(std::fmod(at(v, k++), 9.0));
    }
    return out;
}

[[nodiscard]] auto norm(const Vec& v) -> double {
    double sum = 0.0;
    for (const double e : v) {
        sum += e * e;
    }
    return std::sqrt(sum);
}

struct Run {
    Result<nl::SolveResult> result;
    std::size_t calls;
};

// Which solver, by number.
[[nodiscard]] auto solve(std::int64_t which, const nl::ResidualFn& f, const nl::JacobianFn& j,
                         const Vec& x0, const nl::Options& o, std::size_t size)
    -> Result<nl::SolveResult> {
    switch (which) {
        case 0: return nl::newton(f, x0, o);
        case 1: return nl::newton(f, j, x0, o);
        case 2: return nl::chord(f, x0, o);
        case 3: return nl::chord(f, j, x0, o);
        case 4: return nl::shamanskii(f, x0, size, o);
        case 5: return nl::shamanskii(f, j, x0, size, o);
        case 6: return nl::broyden(f, x0, o, nl::BroydenVariant::good);
        case 7: return nl::broyden(f, x0, o, nl::BroydenVariant::bad);
        case 8: return nl::newton_krylov(f, x0, o, size);
        case 9: return nl::levenberg_marquardt(f, x0, o);
        default: return nl::levenberg_marquardt(f, j, x0, o);
    }
}

auto linear_systems(const Ints& v, std::int64_t dim, std::int64_t which, std::size_t size)
    -> fuzz::Verdict {
    const Linear sys = linear(v, static_cast<std::size_t>(dim));
    std::size_t calls = 0;
    const nl::ResidualFn f = [&](std::span<const double> x) {
        ++calls;
        return sys.value(x);
    };
    const nl::JacobianFn j = [&](std::span<const double>) { return sys.flat(); };
    const Vec x0(sys.root.size(), 0.0);
    nl::Options o;
    o.tol = 1e-8;
    const auto r = solve(which, f, j, x0, o, size);
    if (!r) {
        return "refused";
    }
    const std::size_t used = calls;
    if (r->function_evals != used) {
        return std::format("reports {} evaluations of {}", r->function_evals, used);
    }
    if (std::abs(norm(sys.value(r->x)) - r->residual_norm) > 1e-9 * (1.0 + r->residual_norm)) {
        return "the residual is not that of x";
    }
    if (!r->converged) {
        return std::format("did not converge, residual {}", r->residual_norm);
    }
    for (std::size_t i = 0; i < sys.root.size(); ++i) {
        if (std::abs(r->x.at(i) - sys.root.at(i)) > 1e-6) {
            return "converged away from the only zero";
        }
    }
    return fuzz::pass();
}

// g(x) = x/4 + c has the fixed point 4c/3.
auto fixed_point(std::int64_t c, std::int64_t dim, std::size_t window) -> fuzz::Verdict {
    const nl::ResidualFn g = [c](std::span<const double> x) {
        Vec out;
        for (const double e : x) {
            out.push_back(0.25 * e + static_cast<double>(c));
        }
        return out;
    };
    const Vec x0(static_cast<std::size_t>(dim), 0.0);
    const auto r = nl::anderson(g, x0, window);
    if (!r || !r->converged) {
        return "no fixed point";
    }
    const double want = 4.0 * static_cast<double>(c) / 3.0;
    return std::ranges::all_of(r->x, [&](double e) { return std::abs(e - want) < 1e-8; })
               ? fuzz::pass()
               : fuzz::Verdict{"wrong fixed point"};
}

// Every start reaches the same zero; sharding changes nothing.
auto multistart(const Ints& v, std::int64_t starts, std::size_t shards) -> fuzz::Verdict {
    const Linear sys = linear(v, 2);
    const nl::ResidualFn f = [&](std::span<const double> x) { return sys.value(x); };
    std::vector<Vec> from;
    for (std::int64_t i = 0; i < starts; ++i) {
        from.push_back({at(v, static_cast<std::size_t>(i)), static_cast<double>(i)});
    }
    const auto all = nl::parallel_multistart(f, from);
    std::vector<nl::MultistartResult> parts;
    for (std::size_t s = 0; s < shards; ++s) {
        parts.push_back(nl::multistart_shard(f, from, s, shards));
    }
    const auto joined = nl::reduce_multistart(parts);
    if (starts == 0) {
        return !all && !joined ? fuzz::pass() : fuzz::Verdict{"an answer from no start"};
    }
    return all && joined && all->x == joined->x && all->converged &&
                   all->residual_norm == joined->residual_norm
               ? fuzz::pass()
               : fuzz::Verdict{"sharded and unsharded differ"};
}

[[nodiscard]] auto shown(const Result<nl::SolveResult>& r) {
    return r.transform([](const nl::SolveResult& s) {
        return std::tuple{s.x, s.residual_norm, s.iterations, s.converged, s.function_evals};
    });
}

[[nodiscard]] auto options_of(const std::vector<double>& v, std::size_t iterations,
                              std::size_t backtrack) -> nl::Options {
    nl::Options o;
    o.tol = v.at(0);
    o.fd_step = v.at(1);
    o.armijo_alpha = v.at(2);
    o.armijo_reduction = v.at(3);
    o.max_iter = iterations;
    o.max_backtrack = backtrack;
    return o;
}

}  // namespace

auto main() -> int {
    constexpr auto kHuge = std::numeric_limits<std::size_t>::max();
    const auto ints = fuzz::vectors_of(fuzz::integers(-20, 20), 1, 20);
    const auto dims = fuzz::integers(1, 4);
    const auto whiches = fuzz::integers(0, 10);
    const auto sizes = fuzz::one_of(std::vector<std::size_t>{0, 1, 2, 5, 30, kHuge - 1, kHuge});
    const auto counts = fuzz::integers(0, 4);
    const auto shards = fuzz::one_of(std::vector<std::size_t>{1, 2, 3, 7});
    const auto numbers = fuzz::one_of(std::vector<double>{
        1e-8, 1e-4, 0.5, 0.0, -1.0, 2.0, std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()});
    const auto settings = fuzz::vectors_of(numbers, 4, 4);
    const auto limits = fuzz::one_of(std::vector<std::size_t>{0, 1, 20, 100, kHuge});
    const auto points = fuzz::vectors_of(numbers, 0, 3);

    // A system that may have no zero, with whatever options and start.
    const auto one = [](std::int64_t which) {
        return [which](const std::vector<double>& s, std::size_t it, std::size_t bt,
                       const std::vector<double>& x0) {
            const nl::ResidualFn f = [](std::span<const double> x) {
                Vec out;
                for (const double e : x) {
                    out.push_back(e * e - 2.0);
                }
                return out;
            };
            const nl::JacobianFn j = [](std::span<const double> x) {
                Vec out(x.size() * x.size(), 0.0);
                for (std::size_t i = 0; i < x.size(); ++i) {
                    out.at(i * x.size() + i) = 2.0 * x.subspan(i).front();
                }
                return out;
            };
            return shown(solve(which, f, j, x0, options_of(s, it, bt), 3));
        };
    };
    const auto starts = fuzz::vectors_of(numbers, 1, 3);

    // The same bits as newton on a system of one equation, with and without the derivative.
    const auto one_unknown = [](double c, double x0, const std::vector<double>& s, std::size_t it, std::size_t bt) -> fuzz::Verdict {
        const auto f = [c](double x) { return x * x * x - 2.0 * x + c; };
        const auto d = [](double x) { return 3.0 * x * x - 2.0; };
        const nl::ResidualFn system = [&](std::span<const double> x) { return Vec{f(x.front())}; };
        const nl::JacobianFn jacobian = [&](std::span<const double> x) { return Vec{d(x.front())}; };
        const auto agree = [](const Result<nl::ScalarResult>& p, const Result<nl::SolveResult>& q) {
            return p && q ? p->x == q->x.front() && p->residual == q->residual_norm && p->iterations == q->iterations && p->converged == q->converged
                          : !p && !q && p.error() == q.error();
        };
        for (const nl::Options& o : {nl::Options{}, options_of(s, it, bt), nl::Options{.central_diff = true, .line_search = false}}) {
            if (!agree(nl::newton_scalar(f, d, x0, o), nl::newton(system, jacobian, Vec{x0}, o)) ||
                !agree(nl::newton_scalar(f, std::function<double(double)>{}, x0, o), nl::newton(system, Vec{x0}, o))) {
                return "not the iterates of newton";
            }
        }
        return fuzz::pass();
    };

    return fuzz::Suite("fuzz: nimblecas.nlsolve", 100)
        .function("finite_difference_jacobian",
                  [](const std::vector<double>& x, double step, bool central) {
                      const nl::ResidualFn f = [](std::span<const double> p) {
                          return Vec(p.begin(), p.end());
                      };
                      return nl::finite_difference_jacobian(f, x, step, central);
                  },
                  points, numbers, fuzz::Arbitrary<bool>::make())
        .function("newton",
                  [one](const std::vector<double>& s, std::size_t it, std::size_t bt,
                        const std::vector<double>& x0, bool analytic) {
                      return one(analytic ? 1 : 0)(s, it, bt, x0);
                  },
                  settings, limits, limits, starts, fuzz::Arbitrary<bool>::make())
        .function("chord",
                  [one](const std::vector<double>& s, std::size_t it, std::size_t bt,
                        const std::vector<double>& x0, bool analytic) {
                      return one(analytic ? 3 : 2)(s, it, bt, x0);
                  },
                  settings, limits, limits, starts, fuzz::Arbitrary<bool>::make())
        .function("shamanskii",
                  [one](const std::vector<double>& s, std::size_t it, std::size_t bt,
                        const std::vector<double>& x0, bool analytic) {
                      return one(analytic ? 5 : 4)(s, it, bt, x0);
                  },
                  settings, limits, limits, starts, fuzz::Arbitrary<bool>::make())
        .function("broyden", one(6), settings, limits, limits, starts)
        .function("newton_scalar", one_unknown, fuzz::mixed(fuzz::reals(-3.0, 3.0), numbers, 0.2), fuzz::mixed(fuzz::reals(-3.0, 3.0), numbers, 0.2), settings, limits, limits)
        .function("newton_krylov", one(8), settings, limits, limits, starts)
        .function("levenberg_marquardt",
                  [one](const std::vector<double>& s, std::size_t it, std::size_t bt,
                        const std::vector<double>& x0, bool analytic) {
                      return one(analytic ? 10 : 9)(s, it, bt, x0);
                  },
                  settings, limits, limits, starts, fuzz::Arbitrary<bool>::make())
        .function("anderson",
                  [](std::int64_t c, std::int64_t n, std::size_t window) {
                      const nl::ResidualFn g = [c](std::span<const double> x) {
                          Vec out;
                          for (const double e : x) {
                              out.push_back(0.5 * e + static_cast<double>(c));
                          }
                          return out;
                      };
                      return shown(
                          nl::anderson(g, Vec(static_cast<std::size_t>(n), 0.0), window));
                  },
                  dims, dims, sizes)
        .function("default_solver",
                  [](std::int64_t c) {
                      const nl::ResidualFn f = [c](std::span<const double> x) {
                          return Vec{x.front() - static_cast<double>(c)};
                      };
                      return shown(nl::default_solver()(f, Vec{0.0}, nl::Options{}));
                  },
                  dims)
        .function("parallel_multistart",
                  [](const std::vector<double>& x) {
                      const nl::ResidualFn f = [](std::span<const double> p) {
                          return Vec{p.front() * p.front() - 2.0};
                      };
                      std::vector<Vec> from;
                      for (const double e : x) {
                          from.push_back({e});
                      }
                      return shown(nl::parallel_multistart(f, from));
                  },
                  points)
        .function("multistart_shard",
                  [](const std::vector<double>& x, std::size_t index, std::size_t count) {
                      const nl::ResidualFn f = [](std::span<const double> p) {
                          return Vec{p.front() * p.front() - 2.0};
                      };
                      std::vector<Vec> from;
                      for (const double e : x) {
                          from.push_back({e});
                      }
                      const auto r = nl::multistart_shard(f, from, index, count);
                      return std::tuple{r.valid, r.start_index, r.result.x, r.result.converged};
                  },
                  points, sizes, sizes)
        .function("reduce_multistart",
                  [](std::int64_t n) {
                      std::vector<nl::MultistartResult> parts(static_cast<std::size_t>(n));
                      if (parts.size() > 1) {
                          parts.back().valid = true;
                          parts.back().start_index = parts.size();
                      }
                      return shown(nl::reduce_multistart(parts));
                  },
                  counts)
        .law("linear_systems", linear_systems, ints, dims, whiches, sizes)
        .law("fixed_point", fixed_point, fuzz::integers(-50, 50), dims, sizes)
        .law("multistart", multistart, ints, counts, shards)
        .run();
}
