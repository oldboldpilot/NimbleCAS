// H2 and H-infinity controllers for plants with any direct terms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.robust_control;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.dense_matrix;
import nimblecas.linear_systems;
import nimblecas.control_design;

namespace nimblecas::design {
namespace {

using lti::StateSpace;

[[nodiscard]] auto part(const RealMatrix& a, std::size_t row, std::size_t col, std::size_t rows, std::size_t cols) -> RealMatrix {
    RealMatrix out(rows, cols);
    for (std::size_t i = 0; i < rows; ++i) {
        std::ranges::copy(a.row(row + i).subspan(col, cols), out.row(i).begin());
    }
    return out;
}
auto put(RealMatrix& into, std::size_t row, std::size_t col, const RealMatrix& a) -> void {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        std::ranges::copy(a.row(i), into.row(row + i).subspan(col).begin());
    }
}
[[nodiscard]] auto stacked(const RealMatrix& above, const RealMatrix& below) -> RealMatrix {
    RealMatrix out(above.rows() + below.rows(), std::max(above.cols(), below.cols()));
    put(out, 0, 0, above);
    put(out, above.rows(), 0, below);
    return out;
}
[[nodiscard]] auto beside(const RealMatrix& left, const RealMatrix& right) -> RealMatrix {
    RealMatrix out(std::max(left.rows(), right.rows()), left.cols() + right.cols());
    put(out, 0, 0, left);
    put(out, 0, left.cols(), right);
    return out;
}
[[nodiscard]] auto symmetric(const RealMatrix& a) -> RealMatrix { return a.plus(a.transposed()).scaled(0.5); }
[[nodiscard]] auto one(std::size_t n) -> RealMatrix { return RealMatrix::identity(n); }
[[nodiscard]] auto inverse(const RealMatrix& a) -> Result<RealMatrix> {
    return a.rows() == 0 ? Result<RealMatrix>{a} : lti::solve(a, one(a.rows()));
}
// The largest singular value; 0 for a matrix without entries.
[[nodiscard]] auto size_of(const RealMatrix& a) -> Result<double> {
    return a.entries().empty() ? Result<double>{0.0} : lti::thin_svd(a).transform([](const lti::SingularValues& s) { return s.s.front(); });
}
[[nodiscard]] auto check(bool holds, MathError otherwise = MathError::domain_error) -> Result<void> {
    return holds ? Result<void>{} : make_error<void>(otherwise);
}

struct Parts {
    RealMatrix a, b1, b2, c1, c2, d11, d12, d21, d22;
    double dt = 0.0;
};
[[nodiscard]] auto parts_of(const ControlledPlant& p) -> Result<Parts> {
    const StateSpace& s = p.system;
    const auto none = [](const std::vector<double>& delays) { return std::ranges::all_of(delays, [](double d) { return d == 0.0; }); };
    return lti::validate(s).and_then([&]() -> Result<Parts> {
        const std::size_t n = s.a.rows();
        const std::size_t outputs = s.c.rows();
        const std::size_t inputs = s.b.cols();
        if (n == 0 || p.controls == 0 || p.measurements == 0 || p.controls >= inputs || p.measurements >= outputs || !none(s.input_delay) ||
            !none(s.output_delay)) {
            return make_error<Parts>(MathError::domain_error);
        }
        const std::size_t w = inputs - p.controls;
        const std::size_t z = outputs - p.measurements;
        return Parts{.a = s.a, .b1 = part(s.b, 0, 0, n, w), .b2 = part(s.b, 0, w, n, p.controls),
                     .c1 = part(s.c, 0, 0, z, n), .c2 = part(s.c, z, 0, p.measurements, n),
                     .d11 = part(s.d, 0, 0, z, w), .d12 = part(s.d, 0, w, z, p.controls),
                     .d21 = part(s.d, z, 0, p.measurements, w), .d22 = part(s.d, z, w, p.measurements, p.controls), .dt = s.dt};
    });
}

// With m = (1 - Dk D22)^-1: u = m (Ck xk + Dk C2 x + Dk D21 w), and y = C2 x + D21 w + D22 u.
[[nodiscard]] auto closed(const Parts& p, const StateSpace& k) -> Result<StateSpace> {
    if (k.b.cols() != p.c2.rows() || k.c.rows() != p.b2.cols() || k.dt != p.dt) {
        return make_error<StateSpace>(MathError::domain_error);
    }
    return inverse(one(p.b2.cols()).plus(k.d.times(p.d22), -1.0)).and_then([&](const RealMatrix& m) {
        const RealMatrix by_x = m.times(k.d).times(p.c2);  // u from the states of the plant, of the controller, and w
        const RealMatrix by_k = m.times(k.c);
        const RealMatrix by_w = m.times(k.d).times(p.d21);
        const RealMatrix a = stacked(beside(p.a.plus(p.b2.times(by_x)), p.b2.times(by_k)),
                                     beside(k.b.times(p.c2.plus(p.d22.times(by_x))), k.a.plus(k.b.times(p.d22).times(by_k))));
        const RealMatrix b = stacked(p.b1.plus(p.b2.times(by_w)), k.b.times(p.d21.plus(p.d22.times(by_w))));
        const RealMatrix c = beside(p.c1.plus(p.d12.times(by_x)), p.d12.times(by_k));
        return lti::make_state_space(a, b, c, p.d11.plus(p.d12.times(by_w)), p.dt);
    });
}

// The controller that sees y where `k` was made for y - D22 u.
[[nodiscard]] auto with_direct_term(const StateSpace& k, const RealMatrix& d22) -> Result<StateSpace> {
    return inverse(one(k.c.rows()).plus(k.d.times(d22))).and_then([&](const RealMatrix& m) {
        const RealMatrix back = k.b.times(d22).times(m);
        return lti::make_state_space(k.a.plus(back.times(k.c), -1.0), k.b.plus(back.times(k.d), -1.0), m.times(k.c), m.times(k.d), k.dt);
    });
}

[[nodiscard]] auto stable(const StateSpace& s) -> Result<bool> {
    return lti::eigenvalues(s.a).transform([&](const std::vector<lti::Complex>& poles) {
        return std::ranges::all_of(poles, [&](lti::Complex z) { return s.dt > 0.0 ? std::abs(z) < 1.0 - 1e-10 : z.real() < -1e-10 * std::abs(z); });
    });
}
// The design with the loop closed around the plant as it was given, stable, and its norm by `norm`.
[[nodiscard]] auto finished(const Parts& given, const StateSpace& controller, double level, const auto& norm) -> Result<ControllerDesign> {
    return closed(given, controller).and_then([&](const StateSpace& loop) {
        return stable(loop)
            .and_then([](bool holds) { return check(holds, MathError::not_converged); })
            .and_then([&] { return norm(loop); })
            .transform([&](double value) { return ControllerDesign{.controller = controller, .closed_loop = loop, .norm = value, .level = level}; });
    });
}

// --- H2 ----------------------------------------------------------------------------------------

// The constant feedback g that makes D11 + D12 g D21 zero; domain_error when none does.
[[nodiscard]] auto cancelling_feedback(const Parts& p) -> Result<RealMatrix> {
    const RealMatrix l = p.d12.transposed();
    const RealMatrix r = p.d21.transposed();
    return zip_results(lti::solve(l.times(p.d12), l.times(p.d11)), inverse(p.d21.times(r)), size_of(p.d11))
        .and_then(unpacked([&](const RealMatrix& left, const RealMatrix& right, double size) {
            const RealMatrix g = left.times(r).times(right).scaled(-1.0);
            return size_of(p.d11.plus(p.d12.times(g).times(p.d21))).and_then([&](double rest) {
                return check(rest <= 1e-10 * size).transform([&] { return g; });
            });
        }));
}
[[nodiscard]] auto h2_continuous(const Parts& p) -> Result<StateSpace> {
    return cancelling_feedback(p).and_then([&](const RealMatrix& g) {
        // The plant with that feedback in place, whose own controller has no direct term.
        const RealMatrix a = p.a.plus(p.b2.times(g).times(p.c2));
        const RealMatrix b1 = p.b1.plus(p.b2.times(g).times(p.d21));
        const RealMatrix c1 = p.c1.plus(p.d12.times(g).times(p.c2));
        return zip_results(care(a, p.b2, symmetric(c1.transposed().times(c1)), symmetric(p.d12.transposed().times(p.d12)), c1.transposed().times(p.d12)),
                           care(a.transposed(), p.c2.transposed(), symmetric(b1.times(b1.transposed())), symmetric(p.d21.times(p.d21.transposed())),
                                b1.times(p.d21.transposed())))
            .and_then(unpacked([&](const RiccatiSolution& control, const RiccatiSolution& filter) {
                const RealMatrix l = filter.gain.transposed();
                return lti::make_state_space(a.plus(p.b2.times(control.gain), -1.0).plus(l.times(p.c2), -1.0), l, control.gain.scaled(-1.0), g);
            }));
    });
}
// Chen and Francis, Optimal Sampled-Data Control Systems, chapter 6: u uses the measurement of the same step.
[[nodiscard]] auto h2_discrete(const Parts& p) -> Result<StateSpace> {
    const RealMatrix r = symmetric(p.d12.transposed().times(p.d12));
    const RealMatrix v = symmetric(p.d21.times(p.d21.transposed()));
    const RealMatrix cross = p.b1.times(p.d21.transposed());
    return zip_results(dare(p.a, p.b2, symmetric(p.c1.transposed().times(p.c1)), r, p.c1.transposed().times(p.d12)),
                       dare(p.a.transposed(), p.c2.transposed(), symmetric(p.b1.times(p.b1.transposed())), v, cross))
        .and_then(unpacked([&](const RiccatiSolution& control, const RiccatiSolution& filter) {
            const RealMatrix f = control.gain.scaled(-1.0);
            const RealMatrix l = filter.gain.transposed().scaled(-1.0);
            const RealMatrix bx = p.b2.transposed().times(control.x);
            const RealMatrix yc = filter.x.times(p.c2.transposed());
            return zip_results(lti::solve(symmetric(r.plus(bx.times(p.b2))), bx.times(p.b1).plus(p.d12.transposed().times(p.d11)).scaled(-1.0)),
                               inverse(symmetric(v.plus(p.c2.times(yc)))))
                .and_then(unpacked([&](const RealMatrix& f0, const RealMatrix& w) {
                    const RealMatrix l0 = f.times(yc).plus(f0.times(p.d21.transposed())).times(w);
                    const RealMatrix heard = l.plus(p.b2.times(l0), -1.0);  // l - B2 l0
                    return lti::make_state_space(p.a.plus(p.b2.times(f)).plus(heard.times(p.c2)), heard.scaled(-1.0), f.plus(l0.times(p.c2), -1.0), l0, p.dt);
                }));
        }));
}
[[nodiscard]] auto h2_of(const Parts& p) -> Result<ControllerDesign> {
    // With the direct term from w to z that rounding leaves in continuous time the norm would be infinite.
    const auto norm = [](StateSpace loop) {
        if (loop.dt == 0.0) {
            loop.d = RealMatrix(loop.d.rows(), loop.d.cols());
        }
        return lti::h2_norm(loop);
    };
    return (p.dt > 0.0 ? h2_discrete(p) : h2_continuous(p))
        .and_then([&](const StateSpace& k) { return with_direct_term(k, p.d22); })
        .and_then([&](const StateSpace& k) { return finished(p, k, 0.0, norm); });
}

// --- H-infinity ----------------------------------------------------------------------------------

// A plant in the units of Glover and Doyle: D12 = [0; 1] and D21 = [0 1] after rotations of z and w and
// changes of the units of u and y, D22 left out.
struct Normalized {
    Parts plant;
    RealMatrix u_units;  // u = u_units u'
    RealMatrix y_units;  // y' = y_units y
};
// Orthogonal, its last columns those of `u`, which are orthonormal.
[[nodiscard]] auto completed(const RealMatrix& u) -> Result<RealMatrix> {
    const std::size_t rest = u.rows() - u.cols();
    return rest == 0 ? Result<RealMatrix>{u} : lti::thin_svd(one(u.rows()).plus(u.times(u.transposed()), -1.0)).transform([&](const lti::SingularValues& s) {
        return beside(part(s.u, 0, 0, u.rows(), rest), u);
    });
}
[[nodiscard]] auto full_rank(const lti::SingularValues& s, std::size_t rank) -> Result<void> {
    return check(s.s.size() == rank && s.s.back() > 1e-11 * s.s.front());
}
[[nodiscard]] auto normalized(const Parts& p) -> Result<Normalized> {
    const auto divided = [](RealMatrix m, const std::vector<double>& s) {  // columns by s
        for (std::size_t i = 0; i < m.rows(); ++i) {
            std::ranges::transform(m.row(i), s, m.row(i).begin(), std::divides{});
        }
        return m;
    };
    // D12 = u s v', D21' = u s v'.
    return zip_results(lti::thin_svd(p.d12), lti::thin_svd(p.d21.transposed())).and_then(unpacked([&](const lti::SingularValues& d12, const lti::SingularValues& d21) {
        return full_rank(d12, p.d12.cols())
            .and_then([&] { return full_rank(d21, p.d21.rows()); })
            .and_then([&] { return zip_results(completed(d12.u), completed(d21.u)); })
            .transform(unpacked([&](const RealMatrix& z, const RealMatrix& w) {
                const RealMatrix u_units = divided(d12.v, d12.s);
                const RealMatrix y_units = divided(d21.v, d21.s).transposed();
                const std::size_t m2 = p.d12.cols();
                const std::size_t p2 = p.d21.rows();
                return Normalized{.plant = {.a = p.a, .b1 = p.b1.times(w), .b2 = p.b2.times(u_units), .c1 = z.transposed().times(p.c1), .c2 = y_units.times(p.c2),
                                            .d11 = z.transposed().times(p.d11).times(w), .d12 = stacked(RealMatrix(z.rows() - m2, m2), one(m2)),
                                            .d21 = beside(RealMatrix(p2, w.rows() - p2), one(p2)), .d22 = {}, .dt = 0.0},
                                  .u_units = u_units, .y_units = y_units};
            }));
    }));
}
// Below this no controller reaches: the part of D11 that u and y do not touch.
[[nodiscard]] auto least_level(const Parts& p) -> Result<double> {
    const std::size_t z = p.d11.rows() - p.b2.cols();
    const std::size_t w = p.d11.cols() - p.c2.rows();
    return zip_results(size_of(part(p.d11, 0, 0, z, p.d11.cols())), size_of(part(p.d11, 0, 0, p.d11.rows(), w))).transform(unpacked([](double a, double b) { return std::max(a, b); }));
}
// The matrix sign method for a' x + x a - x g x + q = 0, x positive semidefinite; 0 when nothing drives it.
[[nodiscard]] auto positive_riccati(const RealMatrix& a, const RealMatrix& g, const RealMatrix& q) -> Result<RealMatrix> {
    return riccati(a, symmetric(g), symmetric(q)).and_then([](const RealMatrix& x) {
        return lti::eigenvalues(symmetric(x)).and_then([&](const std::vector<lti::Complex>& e) {
            const double low = std::ranges::min(e | std::views::transform([](lti::Complex z) { return z.real(); }));
            const double high = std::ranges::max(e | std::views::transform([](lti::Complex z) { return std::abs(z); }));
            return check(low >= -1e-9 * high).transform([&] { return x; });
        });
    });
}
// Glover and Doyle (1988); Zhou, Doyle and Glover, Robust and Optimal Control, theorem 17.1. p is normalized.
[[nodiscard]] auto central(const Parts& p, double level) -> Result<StateSpace> {
    const std::size_t n = p.a.rows();
    const std::size_t m2 = p.b2.cols();
    const std::size_t p2 = p.c2.rows();
    const std::size_t m1 = p.b1.cols();
    const std::size_t p1 = p.c1.rows();
    const double g2 = level * level;
    const RealMatrix b = beside(p.b1, p.b2);
    const RealMatrix c = stacked(p.c1, p.c2);
    const RealMatrix row = beside(p.d11, p.d12);
    const RealMatrix col = stacked(p.d11, p.d21);
    RealMatrix r = row.transposed().times(row);
    for (std::size_t i = 0; i < m1; ++i) { r(i, i) -= g2; }
    RealMatrix s = col.times(col.transposed());
    for (std::size_t i = 0; i < p1; ++i) { s(i, i) -= g2; }
    const RealMatrix row_c = row.transposed().times(p.c1);   // D1.' C1
    const RealMatrix col_b = col.times(p.b1.transposed());   // D.1 B1'
    const auto solution = [&](const RealMatrix& a, const RealMatrix& in, const RealMatrix& weight, const RealMatrix& mixed, const RealMatrix& out) {
        // in the Hamiltonian matrix [a - in w mixed, -in w in'; -(out' out - mixed' w mixed), .], w = weight^-1
        return zip_results(lti::solve(weight, mixed), lti::solve(weight, in.transposed())).and_then(unpacked([&](const RealMatrix& wm, const RealMatrix& wi) {
            return positive_riccati(a.plus(in.times(wm), -1.0), in.times(wi), out.transposed().times(out).plus(mixed.transposed().times(wm), -1.0));
        }));
    };
    const RealMatrix d1111 = part(p.d11, 0, 0, p1 - m2, m1 - p2);
    const RealMatrix d1112 = part(p.d11, 0, m1 - p2, p1 - m2, p2);
    const RealMatrix d1121 = part(p.d11, p1 - m2, 0, m2, m1 - p2);
    const RealMatrix d1122 = part(p.d11, p1 - m2, m1 - p2, m2, p2);
    // -D1121 D1111' (g^2 - D1111 D1111')^-1 D1112 - D1122
    const auto direct = d1111.entries().empty()
                            ? Result<RealMatrix>{d1122.scaled(-1.0)}
                            : lti::solve(one(p1 - m2).scaled(g2).plus(d1111.times(d1111.transposed()), -1.0), d1112).transform([&](const RealMatrix& x) {
                                  return d1121.times(d1111.transposed()).times(x).plus(d1122).scaled(-1.0);
                              });
    return zip_results(solution(p.a, b, r, row_c, p.c1), solution(p.a.transposed(), c.transposed(), s, col_b, p.b1.transposed()), direct)
        .and_then(unpacked([&](const RealMatrix& x, const RealMatrix& y, const RealMatrix& d) {
            const auto coupled = lti::eigenvalues(x.times(y)).and_then([&](const std::vector<lti::Complex>& e) {
                return check(std::ranges::all_of(e, [g2](lti::Complex z) { return std::abs(z) < g2 * (1.0 - 1e-10); }));
            });
            return coupled
                .and_then([&] {
                    return zip_results(lti::solve(r, row_c.plus(b.transposed().times(x)).scaled(-1.0)), lti::solve(s, col_b.plus(c.times(y)).scaled(-1.0)),
                                       inverse(one(n).plus(y.times(x), -1.0 / g2)));
                })
                .and_then(unpacked([&](const RealMatrix& f, const RealMatrix& l_turned, const RealMatrix& z) {
                    const RealMatrix l = l_turned.transposed();
                    const RealMatrix f12 = part(f, m1 - p2, 0, p2, n);
                    const RealMatrix f2 = part(f, m1, 0, m2, n);
                    const RealMatrix l12 = part(l, 0, p1 - m2, n, m2);
                    const RealMatrix l2 = part(l, 0, p1, n, p2);
                    const RealMatrix heard = p.c2.plus(f12);
                    const RealMatrix bk = z.times(p.b2.plus(l12).times(d).plus(l2, -1.0));
                    return lti::make_state_space(p.a.plus(b.times(f)).plus(bk.times(heard), -1.0), bk, f2.plus(d.times(heard), -1.0), d);
                }));
        }));
}

// A plant ready for designs at many levels: continuous and normalized.
struct Prepared {
    Parts given;
    Normalized normal;
    double least = 0.0;
};
[[nodiscard]] auto prepared(const ControlledPlant& plant) -> Result<Prepared> {
    return parts_of(plant).and_then([&](const Parts& given) {
        const auto continuous = given.dt > 0.0 ? lti::d2c(plant.system).and_then([&](const StateSpace& s) {
            return parts_of({.system = s, .controls = plant.controls, .measurements = plant.measurements});
        }) : Result<Parts>{given};
        return continuous.and_then([&](const Parts& p) {
            return normalized(p).and_then([&](Normalized normal) {
                normal.plant.d22 = p.d22;
                return least_level(normal.plant).transform([&](double least) { return Prepared{.given = given, .normal = normal, .least = least}; });
            });
        });
    });
}
[[nodiscard]] auto design_at(const Prepared& p, double level) -> Result<ControllerDesign> {
    const auto norm = [&](const StateSpace& loop) {
        return lti::hinf_norm(loop).and_then([&](const lti::HinfNorm& h) { return check(h.norm <= level * (1.0 + 1e-6), MathError::not_converged).transform([&] { return h.norm; }); });
    };
    return check(level > p.least * (1.0 + 1e-12) && std::isfinite(level))
        .and_then([&] { return central(p.normal.plant, level); })
        .and_then([&](const StateSpace& k) {
            return lti::make_state_space(k.a, k.b.times(p.normal.y_units), p.normal.u_units.times(k.c), p.normal.u_units.times(k.d).times(p.normal.y_units));
        })
        .and_then([&](const StateSpace& k) { return with_direct_term(k, p.normal.plant.d22); })
        .and_then([&](const StateSpace& k) { return p.given.dt > 0.0 ? lti::c2d(k, p.given.dt, lti::Discretization::tustin) : Result<StateSpace>{k}; })
        .and_then([&](const StateSpace& k) { return finished(p.given, k, level, norm); });
}

}  // namespace

auto close_loop(const ControlledPlant& plant, const StateSpace& controller) -> Result<StateSpace> {
    return zip_results(parts_of(plant), lti::validate(controller).transform([] { return true; })).and_then(unpacked([&](const Parts& p, bool) { return closed(p, controller); }));
}

auto h2_controller(const ControlledPlant& plant) -> Result<ControllerDesign> { return parts_of(plant).and_then(h2_of); }

auto hinf_controller_at(const ControlledPlant& plant, double level) -> Result<ControllerDesign> {
    return check(level > 0.0).and_then([&] { return prepared(plant); }).and_then([&](const Prepared& p) { return design_at(p, level); });
}

auto hinf_controller(const ControlledPlant& plant, double tolerance) -> Result<ControllerDesign> {
    const auto search = [&](const Prepared& p) -> Result<ControllerDesign> {
        double low = p.least;
        double high = std::max({low * 2.0, 1e-8});
        auto best = design_at(p, high);
        for (int k = 0; k < 60 && !best; ++k) {
            low = high;
            high *= 4.0;
            best = design_at(p, high);
        }
        if (!best) {
            return best;
        }
        for (int k = 0; k < 80 && high - low > tolerance * high; ++k) {
            const double middle = low > 0.0 && high > 4.0 * low ? std::sqrt(low * high) : std::midpoint(low, high);
            if (auto next = design_at(p, middle)) {
                best = std::move(next);
                high = middle;
            } else {
                low = middle;
            }
        }
        return best;
    };
    return check(tolerance >= 1e-10 && tolerance <= 1.0).and_then([&] { return prepared(plant); }).and_then(search);
}

}  // namespace nimblecas::design
