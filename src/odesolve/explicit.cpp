// The explicit Runge-Kutta methods of nimblecas.odesolve and the Butcher tableaux.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

using odesolve_detail::Dense;
using odesolve_detail::Grid;
using odesolve_detail::Segment;
using odesolve_detail::Stepper;
using odesolve_detail::Stiffness;
using odesolve_detail::System;
using odesolve_detail::Vector;

struct Sparse {
    std::size_t row;
    std::size_t col;
    double value;
};

// The coefficients of DOP853 (Hairer, Norsett and Wanner, Solving Ordinary Differential Equations
// I, and the code dop853), in the digits of SciPy's dop853_coefficients.
constexpr std::array<Sparse, 82> kDopA{{
    {1, 0, 0.05260015195876773},
    {2, 0, 0.0197250569845379},
    {2, 1, 0.0591751709536137},
    {3, 0, 0.02958758547680685},
    {3, 2, 0.08876275643042054},
    {4, 0, 0.2413651341592667},
    {4, 2, -0.8845494793282861},
    {4, 3, 0.924834003261792},
    {5, 0, 0.037037037037037035},
    {5, 3, 0.17082860872947386},
    {5, 4, 0.12546768756682242},
    {6, 0, 0.037109375},
    {6, 3, 0.17025221101954405},
    {6, 4, 0.06021653898045596},
    {6, 5, -0.017578125},
    {7, 0, 0.03709200011850479},
    {7, 3, 0.17038392571223998},
    {7, 4, 0.10726203044637328},
    {7, 5, -0.015319437748624402},
    {7, 6, 0.008273789163814023},
    {8, 0, 0.6241109587160757},
    {8, 3, -3.3608926294469414},
    {8, 4, -0.868219346841726},
    {8, 5, 27.59209969944671},
    {8, 6, 20.154067550477894},
    {8, 7, -43.48988418106996},
    {9, 0, 0.47766253643826434},
    {9, 3, -2.4881146199716677},
    {9, 4, -0.590290826836843},
    {9, 5, 21.230051448181193},
    {9, 6, 15.279233632882423},
    {9, 7, -33.28821096898486},
    {9, 8, -0.020331201708508627},
    {10, 0, -0.9371424300859873},
    {10, 3, 5.186372428844064},
    {10, 4, 1.0914373489967295},
    {10, 5, -8.149787010746927},
    {10, 6, -18.52006565999696},
    {10, 7, 22.739487099350505},
    {10, 8, 2.4936055526796523},
    {10, 9, -3.0467644718982196},
    {11, 0, 2.273310147516538},
    {11, 3, -10.53449546673725},
    {11, 4, -2.0008720582248625},
    {11, 5, -17.9589318631188},
    {11, 6, 27.94888452941996},
    {11, 7, -2.8589982771350235},
    {11, 8, -8.87285693353063},
    {11, 9, 12.360567175794303},
    {11, 10, 0.6433927460157636},
    {12, 0, 0.054293734116568765},
    {12, 5, 4.450312892752409},
    {12, 6, 1.8915178993145003},
    {12, 7, -5.801203960010585},
    {12, 8, 0.3111643669578199},
    {12, 9, -0.1521609496625161},
    {12, 10, 0.20136540080403034},
    {12, 11, 0.04471061572777259},
    {13, 0, 0.056167502283047954},
    {13, 6, 0.25350021021662483},
    {13, 7, -0.2462390374708025},
    {13, 8, -0.12419142326381637},
    {13, 9, 0.15329179827876568},
    {13, 10, 0.00820105229563469},
    {13, 11, 0.007567897660545699},
    {13, 12, -0.008298},
    {14, 0, 0.03183464816350214},
    {14, 5, 0.028300909672366776},
    {14, 6, 0.053541988307438566},
    {14, 7, -0.05492374857139099},
    {14, 10, -0.00010834732869724932},
    {14, 11, 0.0003825710908356584},
    {14, 12, -0.00034046500868740456},
    {14, 13, 0.1413124436746325},
    {15, 0, -0.42889630158379194},
    {15, 5, -4.697621415361164},
    {15, 6, 7.683421196062599},
    {15, 7, 4.06898981839711},
    {15, 8, 0.3567271874552811},
    {15, 12, -0.0013990241651590145},
    {15, 13, 2.9475147891527724},
    {15, 14, -9.15095847217987},
}};
constexpr std::array<Sparse, 48> kDopD{{
    {0, 0, -8.428938276109013},
    {0, 5, 0.5667149535193777},
    {0, 6, -3.0689499459498917},
    {0, 7, 2.38466765651207},
    {0, 8, 2.117034582445028},
    {0, 9, -0.871391583777973},
    {0, 10, 2.2404374302607883},
    {0, 11, 0.6315787787694688},
    {0, 12, -0.08899033645133331},
    {0, 13, 18.148505520854727},
    {0, 14, -9.194632392478356},
    {0, 15, -4.436036387594894},
    {1, 0, 10.427508642579134},
    {1, 5, 242.28349177525817},
    {1, 6, 165.20045171727028},
    {1, 7, -374.5467547226902},
    {1, 8, -22.113666853125306},
    {1, 9, 7.733432668472264},
    {1, 10, -30.674084731089398},
    {1, 11, -9.332130526430229},
    {1, 12, 15.697238121770845},
    {1, 13, -31.139403219565178},
    {1, 14, -9.35292435884448},
    {1, 15, 35.81684148639408},
    {2, 0, 19.985053242002433},
    {2, 5, -387.0373087493518},
    {2, 6, -189.17813819516758},
    {2, 7, 527.8081592054236},
    {2, 8, -11.57390253995963},
    {2, 9, 6.8812326946963},
    {2, 10, -1.0006050966910838},
    {2, 11, 0.7777137798053443},
    {2, 12, -2.778205752353508},
    {2, 13, -60.19669523126412},
    {2, 14, 84.32040550667716},
    {2, 15, 11.99229113618279},
    {3, 0, -25.69393346270375},
    {3, 5, -154.18974869023643},
    {3, 6, -231.5293791760455},
    {3, 7, 357.6391179106141},
    {3, 8, 93.40532418362432},
    {3, 9, -37.45832313645163},
    {3, 10, 104.0996495089623},
    {3, 11, 29.8402934266605},
    {3, 12, -43.53345659001114},
    {3, 13, 96.32455395918828},
    {3, 14, -39.17726167561544},
    {3, 15, -149.72683625798564},
}};
constexpr std::array<double, 16> kDopC{
    0.0, 0.05260015195876773, 0.0789002279381516, 0.1183503419072274, 0.2816496580927726, 0.3333333333333333, 0.25, 0.3076923076923077, 0.6512820512820513, 0.6, 0.8571428571428571, 1.0, 1.0, 0.1, 0.2, 0.7777777777777778};
constexpr std::array<double, 12> kDopE3{
    -0.18980075407240762, 0.0, 0.0, 0.0, 0.0, 4.450312892752409, 1.8915178993145003, -5.801203960010585, -0.4226823213237919, -0.1521609496625161, 0.20136540080403034, 0.02265179219836082};
constexpr std::array<double, 12> kDopE5{
    0.01312004499419488, 0.0, 0.0, 0.0, 0.0, -1.2251564463762044, -0.4957589496572502, 1.6643771824549864, -0.35032884874997366, 0.3341791187130175, 0.08192320648511571, -0.022355307863886294};

// --- Tableaux ----------------------------------------------------------------

using Q = TableauEntry;

auto empty_tableau(std::size_t stages, std::size_t degree) -> ButcherTableau {
    ButcherTableau t;
    t.stages = stages;
    t.degree = degree;
    t.c.assign(stages, {});
    t.a.assign(stages * stages, {});
    t.b.assign(stages, {});
    t.dense.assign(stages * degree, {});
    return t;
}
auto set_row(std::vector<Q>& to, std::size_t width, std::size_t row, std::initializer_list<Q> values)
    -> void {
    std::ranges::copy(values, std::span<Q>{to}.subspan(row * width, width).begin());
}

auto dormand_prince() -> ButcherTableau {
    ButcherTableau t = empty_tableau(7, 4);
    t.c = {{0}, {1, 5}, {3, 10}, {4, 5}, {8, 9}, {1}, {1}};
    set_row(t.a, 7, 1, {{1, 5}});
    set_row(t.a, 7, 2, {{3, 40}, {9, 40}});
    set_row(t.a, 7, 3, {{44, 45}, {-56, 15}, {32, 9}});
    set_row(t.a, 7, 4, {{19372, 6561}, {-25360, 2187}, {64448, 6561}, {-212, 729}});
    set_row(t.a, 7, 5, {{9017, 3168}, {-355, 33}, {46732, 5247}, {49, 176}, {-5103, 18656}});
    set_row(t.a, 7, 6, {{35, 384}, {0}, {500, 1113}, {125, 192}, {-2187, 6784}, {11, 84}});
    t.b = {{35, 384}, {0}, {500, 1113}, {125, 192}, {-2187, 6784}, {11, 84}, {0}};
    t.b_embedded = {{5179, 57600}, {0},          {7571, 16695}, {393, 640},
                    {-92097, 339200}, {187, 2100}, {1, 40}};
    // Shampine's continuous extension.
    set_row(t.dense, 4, 0,
            {{1}, {-8048581381.0, 2820520608.0}, {8663915743.0, 2820520608.0},
             {-12715105075.0, 11282082432.0}});
    set_row(t.dense, 4, 2,
            {{0}, {131558114200.0, 32700410799.0}, {-68118460800.0, 10900136933.0},
             {87487479700.0, 32700410799.0}});
    set_row(t.dense, 4, 3,
            {{0}, {-1754552775.0, 470086768.0}, {14199869525.0, 1410260304.0},
             {-10690763975.0, 1880347072.0}});
    set_row(t.dense, 4, 4,
            {{0}, {127303824393.0, 49829197408.0}, {-318862633887.0, 49829197408.0},
             {701980252875.0, 199316789632.0}});
    set_row(t.dense, 4, 5,
            {{0}, {-282668133.0, 205662961.0}, {2019193451.0, 616988883.0},
             {-1453857185.0, 822651844.0}});
    set_row(t.dense, 4, 6,
            {{0}, {40617522.0, 29380423.0}, {-110615467.0, 29380423.0}, {69997945.0, 29380423.0}});
    t.order = 5;
    t.embedded_order = 4;
    t.dense_order = 4;
    return t;
}

auto classical() -> ButcherTableau {
    ButcherTableau t = empty_tableau(5, 3);
    t.c = {{0}, {1, 2}, {1, 2}, {1}, {1}};
    set_row(t.a, 5, 1, {{1, 2}});
    set_row(t.a, 5, 2, {{0}, {1, 2}});
    set_row(t.a, 5, 3, {{0}, {0}, {1}});
    set_row(t.a, 5, 4, {{1, 6}, {1, 3}, {1, 3}, {1, 6}});
    t.b = {{1, 6}, {1, 3}, {1, 3}, {1, 6}, {0}};
    // The cubic Hermite: f(t0) = k_0, f(t1) = k_4.
    set_row(t.dense, 3, 0, {{1}, {-3, 2}, {2, 3}});
    set_row(t.dense, 3, 1, {{0}, {1}, {-2, 3}});
    set_row(t.dense, 3, 2, {{0}, {1}, {-2, 3}});
    set_row(t.dense, 3, 3, {{0}, {1, 2}, {-1, 3}});
    set_row(t.dense, 3, 4, {{0}, {-1}, {1}});
    t.order = 4;
    t.dense_order = 3;
    return t;
}

constexpr std::size_t kDopStages = 16;
constexpr std::size_t kDopDegree = 7;

auto dop853() -> ButcherTableau {
    ButcherTableau t = empty_tableau(kDopStages, kDopDegree);
    std::ranges::transform(kDopC, t.c.begin(), [](double v) { return Q{v}; });
    Dense<double> a(kDopStages, kDopStages);
    for (const Sparse& e : kDopA) {
        a[e.row, e.col] = e.value;
        t.a.at(e.row * kDopStages + e.col) = {e.value};
    }
    // The solution is the argument of the stage at t + h, row 12.
    const auto b = a.row(12);
    std::ranges::transform(b, t.b.begin(), [](double v) { return Q{v}; });
    t.b_embedded = t.b;
    t.b_embedded_low = t.b;
    for (std::size_t i = 0; i < kDopE5.size(); ++i) {
        t.b_embedded.at(i) = {b[i] - kDopE5.at(i)};
        t.b_embedded_low.at(i) = {b[i] - kDopE3.at(i)};
    }
    // The continuous output y + s (F0 + (1-s)(F1 + s (F2 + (1-s)(F3 + ...)))), with each F a sum
    // of stages, multiplied out to powers of s.
    Dense<double> d(4, kDopStages);
    for (const Sparse& e : kDopD) {
        d[e.row, e.col] = e.value;
    }
    for (std::size_t stage = 0; stage < kDopStages; ++stage) {
        std::array<double, 7> f{};
        const double bi = b[stage];
        const double first = stage == 0 ? 1.0 : 0.0;
        const double end = stage == 12 ? 1.0 : 0.0;
        f.at(0) = bi;
        f.at(1) = first - bi;
        f.at(2) = 2.0 * bi - first - end;
        for (std::size_t k = 0; k < 4; ++k) {
            f.at(k + 3) = d[k, stage];
        }
        std::array<double, kDopDegree + 1> p{};  // coefficients of s^0 .. s^7
        for (std::size_t k = f.size(); k-- > 0;) {
            p.at(0) += f.at(k);
            // Multiply by s for an even k, by 1 - s for an odd one.
            std::array<double, kDopDegree + 1> next{};
            for (std::size_t j = 0; j < kDopDegree; ++j) {
                if (k % 2 == 0) {
                    next.at(j + 1) += p.at(j);
                } else {
                    next.at(j) += p.at(j);
                    next.at(j + 1) -= p.at(j);
                }
            }
            p = next;
        }
        for (std::size_t k = 0; k < kDopDegree; ++k) {
            t.dense.at(stage * kDopDegree + k) = {p.at(k + 1)};
        }
    }
    t.order = 8;
    t.embedded_order = 5;
    t.embedded_low_order = 3;
    t.dense_order = 7;
    return t;
}

// Collocation at the nodes c: a_ij is the integral from 0 to c_i of the Lagrange polynomial of
// c_j, b_j the integral to 1, and the continuous output is the collocation polynomial.
auto collocation_tableau(std::span<const double> c, int order) -> ButcherTableau {
    const std::size_t s = c.size();
    ButcherTableau t = empty_tableau(s, s);
    std::ranges::transform(c, t.c.begin(), [](double v) { return Q{v}; });
    for (std::size_t j = 0; j < s; ++j) {
        Vector p{1.0};  // the Lagrange polynomial of node j, ascending powers
        for (std::size_t m = 0; m < s; ++m) {
            if (m == j) {
                continue;
            }
            Vector next(p.size() + 1, 0.0);
            const double scale = 1.0 / (c[j] - c[m]);
            for (std::size_t k = 0; k < p.size(); ++k) {
                next.at(k) -= p.at(k) * c[m] * scale;
                next.at(k + 1) += p.at(k) * scale;
            }
            p = std::move(next);
        }
        for (std::size_t k = 0; k < s; ++k) {
            p.at(k) /= static_cast<double>(k + 1);  // now the coefficient of x^(k+1) of the integral
            t.dense.at(j * s + k) = {p.at(k)};
        }
        const auto integral = [&p](double x) {
            double value = 0.0;
            for (std::size_t k = p.size(); k-- > 0;) {
                value = (value + p.at(k)) * x;
            }
            return value;
        };
        for (std::size_t i = 0; i < s; ++i) {
            t.a.at(i * s + j) = {integral(c[i])};
        }
        t.b.at(j) = {integral(1.0)};
    }
    t.order = order;
    t.dense_order = static_cast<int>(s);
    return t;
}

// --- The stepper -------------------------------------------------------------

struct Method {
    ButcherTableau tableau;
    std::size_t main = 0;  // the stages before the one at t + h, whose argument is the solution
    std::size_t control_order = 0;  // the error is O(h^control_order); 0 for a fixed step
};

auto method_of(OdeMethod method) -> Method {
    switch (method) {
        case OdeMethod::dop853: return {dop853(), 12, 8};
        case OdeMethod::rk4: return {classical(), 4, 0};
        default: return {dormand_prince(), 6, 5};
    }
}

class ExplicitStepper final : public Stepper {
public:
    ExplicitStepper(System& system, Method method, std::shared_ptr<Stiffness> stiffness,
                    std::shared_ptr<double> next_step)
        : system_(system),
          method_(std::move(method)),
          stiffness_(std::move(stiffness)),
          next_(std::move(next_step)),
          k_(method_.tableau.stages, system.n),
          a_(method_.tableau.stages, method_.tableau.stages),
          dense_(method_.tableau.stages, method_.tableau.degree) {
        const ButcherTableau& t = method_.tableau;
        for (std::size_t i = 0; i < t.stages; ++i) {
            for (std::size_t j = 0; j < t.stages; ++j) {
                a_[i, j] = t.a.at(i * t.stages + j).value();
            }
            for (std::size_t j = 0; j < t.degree; ++j) {
                dense_[i, j] = t.dense.at(i * t.degree + j).value();
            }
            c_.push_back(t.c.at(i).value());
        }
        for (std::size_t i = 0; i < method_.main; ++i) {
            const double b = t.b.at(i).value();
            e_.push_back(t.b_embedded.empty() ? 0.0 : b - t.b_embedded.at(i).value());
            e_low_.push_back(t.b_embedded_low.empty() ? 0.0 : b - t.b_embedded_low.at(i).value());
        }
        // The stage at t + h enters the error estimate of dormand_prince54.
        const double b_end = t.b_embedded.empty() ? 0.0 : -t.b_embedded.at(method_.main).value();
        e_.push_back(b_end);
        e_low_.push_back(0.0);
    }

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        t_ = t;
        end_ = t_end;
        y_.assign(y.begin(), y.end());
        error_before_ = 1e-4;
        if (auto ok = system_.rhs_at(t, y_, k_.row(0)); !ok) {
            return ok;
        }
        if (method_.control_order == 0) {
            const auto grid = Grid::over(t, t_end, system_.options.initial_step);
            if (!grid) {
                return std::unexpected(grid.error());
            }
            grid_ = *grid;
            return {};
        }
        if (next_ && *next_ > 0.0) {
            h_ = *next_;
            return {};
        }
        const Vector f0(k_.row(0).begin(), k_.row(0).end());
        const auto h = system_.first_step(t, y_, f0, static_cast<int>(method_.control_order), t_end);
        if (!h) {
            return std::unexpected(h.error());
        }
        h_ = *h;
        return {};
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        const bool fixed = method_.control_order == 0;
        const double direction = end_ >= t_ ? 1.0 : -1.0;
        bool rejected = false;
        bool broken = false;  // the last rejection was a value that was not finite
        while (true) {
            if (auto ok = system_.attempt(); !ok) {
                return std::unexpected(ok.error());
            }
            double t1 = 0.0;
            if (fixed) {
                t1 = grid_.node(grid_.taken + 1);
            } else {
                const double size = system_.limit(h_);
                const bool last = size * 1.01 >= std::abs(end_ - t_);
                t1 = last ? end_ : t_ + direction * size;
                if (!last) {
                    if (auto ok = system_.resolve(t_, size); !ok) {
                        return std::unexpected(broken ? MathError::undefined_value : ok.error());
                    }
                }
            }
            const double h = t1 - t_;
            Segment segment{.t0 = t_, .t1 = t1, .y1 = Vector(system_.n), .polynomial = {}};
            const auto finite = stages(t_, h, segment.y1);
            if (!finite) {
                return std::unexpected(finite.error());
            }
            double error = 0.0;
            if (*finite && !fixed) {
                error = estimate(h, segment.y1);
            }
            if (!*finite || !std::isfinite(error)) {
                if (fixed) {
                    return make_error<Segment>(MathError::undefined_value);
                }
                ++system_.statistics.rejected;
                h_ = 0.25 * std::abs(h);
                rejected = broken = true;
                continue;
            }
            const double q = static_cast<double>(method_.control_order);
            if (error > 1.0) {
                ++system_.statistics.rejected;
                h_ = std::abs(h) * std::max(0.2, 0.9 * std::pow(error, -1.0 / q));
                rejected = true;
                broken = false;
                continue;
            }
            // The stages that only the continuous output uses.
            const auto extra = more_stages(t_, h);
            if (!extra) {
                return std::unexpected(extra.error());
            }
            if (!*extra) {
                if (fixed) {
                    return make_error<Segment>(MathError::undefined_value);
                }
                ++system_.statistics.rejected;
                h_ = 0.25 * std::abs(h);
                rejected = broken = true;
                continue;
            }
            if (!fixed) {
                const double beta = 0.2 / q;
                double factor = error == 0.0 ? 10.0
                                             : 0.9 * std::pow(error, 0.75 * beta - 1.0 / q) *
                                                   std::pow(error_before_, beta);
                factor = std::clamp(factor, 0.2, rejected ? 1.0 : 10.0);
                h_ = std::abs(h) * factor;
                error_before_ = std::max(error, 1e-4);
                if (next_) {
                    *next_ = h_;
                }
            }
            segment.polynomial = output(h);
            if (stiffness_) {
                probe(h, segment.y1);
            }
            ++system_.statistics.steps;
            ++grid_.taken;
            t_ = t1;
            y_ = segment.y1;
            std::ranges::copy(k_.row(method_.main), k_.row(0).begin());
            return segment;
        }
    }

private:
    // y + h sum of the first `count` stages weighted by the row of a.
    auto argument(std::size_t stage, std::size_t count, double h, Vector& out) const -> void {
        out = y_;
        for (std::size_t j = 0; j < count; ++j) {
            const double weight = h * a_[stage, j];
            if (weight == 0.0) {
                continue;
            }
            std::ranges::transform(out, k_.row(j), out.begin(),
                                   [weight](double y, double k) { return y + weight * k; });
        }
    }

    // false: something was not finite.
    [[nodiscard]] auto stages(double t, double h, Vector& y1) -> Result<bool> {
        Vector z;
        for (std::size_t i = 1; i <= method_.main; ++i) {
            argument(i, i, h, z);
            if (!odesolve_detail::all_finite(z)) {
                return false;
            }
            if (i == method_.main) {
                y1 = z;
            }
            const auto ok = system_.rhs(i == method_.main ? t + h : t + c_[i] * h, z, k_.row(i));
            if (!ok || !*ok) {
                return ok;
            }
        }
        return true;
    }
    [[nodiscard]] auto more_stages(double t, double h) -> Result<bool> {
        Vector z;
        for (std::size_t i = method_.main + 1; i < method_.tableau.stages; ++i) {
            argument(i, i, h, z);
            if (!odesolve_detail::all_finite(z)) {
                return false;
            }
            const auto ok = system_.rhs(t + c_[i] * h, z, k_.row(i));
            if (!ok || !*ok) {
                return ok;
            }
        }
        return true;
    }

    [[nodiscard]] auto estimate(double h, const Vector& y1) const -> double {
        Vector high(system_.n, 0.0);
        Vector low(system_.n, 0.0);
        for (std::size_t j = 0; j <= method_.main; ++j) {
            const auto k = k_.row(j);
            for (std::size_t i = 0; i < system_.n; ++i) {
                high[i] += h * e_[j] * k[i];
                low[i] += h * e_low_[j] * k[i];
            }
        }
        const double five = system_.error_norm(high, y_, y1);
        if (method_.tableau.b_embedded_low.empty()) {
            return five;
        }
        // dop853: the fifth order estimate, damped by the third order one.
        const double three = system_.error_norm(low, y_, y1);
        if (five == 0.0) {
            return 0.0;
        }
        return five * (five / std::hypot(five, 0.1 * three));
    }

    [[nodiscard]] auto output(double h) const -> Dense<double> {
        const std::size_t degree = method_.tableau.degree;
        Dense<double> p(degree + 1, system_.n);
        std::ranges::copy(y_, p.row(0).begin());
        for (std::size_t j = 0; j < method_.tableau.stages; ++j) {
            const auto k = k_.row(j);
            for (std::size_t m = 0; m < degree; ++m) {
                const double weight = h * dense_[j, m];
                if (weight == 0.0) {
                    continue;
                }
                auto row = p.row(m + 1);
                std::ranges::transform(row, k, row.begin(),
                                       [weight](double a, double b) { return a + weight * b; });
            }
        }
        return p;
    }

    // h times an estimate of the largest eigenvalue, from the two stages at t + h (Hairer and
    // Wanner, Solving Ordinary Differential Equations II, section IV.2).
    auto probe(double h, const Vector& y1) -> void {
        Vector z;
        argument(method_.main - 1, method_.main - 1, h, z);
        double top = 0.0;
        double bottom = 0.0;
        const auto last = k_.row(method_.main);
        const auto before = k_.row(method_.main - 1);
        for (std::size_t i = 0; i < system_.n; ++i) {
            top = std::hypot(top, last[i] - before[i]);
            bottom = std::hypot(bottom, y1[i] - z[i]);
        }
        stiffness_->step_times_eigenvalue = bottom > 0.0 ? std::abs(h) * top / bottom : 0.0;
    }

    System& system_;
    Method method_;
    std::shared_ptr<Stiffness> stiffness_;
    std::shared_ptr<double> next_;
    Dense<double> k_;
    Dense<double> a_;
    Dense<double> dense_;
    Vector c_;
    Vector e_;
    Vector e_low_;
    Vector y_;
    double t_ = 0.0;
    double end_ = 0.0;
    double h_ = 0.0;
    double error_before_ = 1e-4;
    Grid grid_;
};

}  // namespace

auto odesolve_detail::make_explicit(System& system, OdeMethod method) -> std::unique_ptr<Stepper> {
    return std::make_unique<ExplicitStepper>(system, method_of(method), std::shared_ptr<Stiffness>{},
                                             std::shared_ptr<double>{});
}

auto odesolve_detail::make_probed_explicit(System& system) -> Probed {
    auto stiffness = std::make_shared<Stiffness>();
    auto next = std::make_shared<double>(0.0);
    return {std::make_unique<ExplicitStepper>(system, method_of(OdeMethod::dormand_prince54), stiffness, next),
            stiffness, next};
}

auto butcher_tableau(OdeMethod method) -> Result<ButcherTableau> {
    const double r3 = std::sqrt(3.0);
    const double r6 = std::sqrt(6.0);
    const double r15 = std::sqrt(15.0);
    switch (method) {
        case OdeMethod::dormand_prince54: return dormand_prince();
        case OdeMethod::dop853: return dop853();
        case OdeMethod::rk4: return classical();
        case OdeMethod::implicit_midpoint: return collocation_tableau(Vector{0.5}, 2);
        case OdeMethod::gauss4:
            return collocation_tableau(Vector{0.5 - r3 / 6.0, 0.5 + r3 / 6.0}, 4);
        case OdeMethod::gauss6:
            return collocation_tableau(Vector{0.5 - r15 / 10.0, 0.5, 0.5 + r15 / 10.0}, 6);
        case OdeMethod::radau5:
            return collocation_tableau(Vector{(4.0 - r6) / 10.0, (4.0 + r6) / 10.0, 1.0}, 5);
        default: return make_error<ButcherTableau>(MathError::domain_error);
    }
}

}  // namespace nimblecas
