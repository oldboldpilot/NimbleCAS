// Known-answer tests for nimblecas.matrix_functions.
// @author Olumuyiwa Oluwasanmi
//
// Numeric references were computed with mpmath at 40 digits (expm, sqrtm, logm, cosm, sinm; the
// Frechet derivative and condition number by central differences at h = 1e-15; phi functions from
// their definition; the propagator by mpmath.odefun). Closed forms are hand derivations.

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.matexp;
import nimblecas.matrix_functions;
import nimblecas.matrix_functions.symbolic;
import nimblecas.matrix_functions.lie;
import nimblecas.bigrational;
import nimblecas.bigint;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;

namespace {

using C = std::complex<double>;

auto matrix(const std::vector<std::vector<std::int64_t>>& rows) -> Matrix {
    std::vector<std::vector<Rational>> r;
    for (const auto& row : rows) {
        r.emplace_back();
        for (const auto v : row) {
            r.back().push_back(Rational::from_int(v));
        }
    }
    return *Matrix::from_rows(std::move(r));
}

auto dense(std::size_t n, std::vector<double> v) -> ZMatrix {
    return *ZMatrix::from_real(n, v.size() / n, v);
}

auto near(const ZMatrix& a, const std::vector<double>& b, double tol) -> bool {
    if (a.entries().size() != b.size()) {
        return false;
    }
    for (std::size_t k = 0; k < b.size(); ++k) {
        if (!(std::abs(a.entries()[k] - b.at(k)) <= tol * std::max(1.0, std::abs(b.at(k))))) {
            return false;
        }
    }
    return true;
}

auto close(const ZMatrix& a, const ZMatrix& b, double tol) -> bool {
    return a.entries().size() == b.entries().size() && a.minus(b).frobenius() <= tol * (1.0 + b.frobenius());
}

// Entry (i, j) of the expression matrix at t, against an expected value.
auto entry_is(const std::vector<std::vector<Expr>>& m, std::size_t i, std::size_t j, double t,
              double expected) -> bool {
    const auto v = eval_double(m.at(i).at(j), "t", t);
    return v && std::abs(*v - expected) <= 1e-12 * std::max(1.0, std::abs(expected));
}

auto check_solves(TestContext& t, const Matrix& a, std::string_view what) -> void {
    const auto f = exponential_form(a);
    if (!f) {
        t.expect(false, what);
        return;
    }
    const auto at_zero = value_at_zero(*f);
    t.expect(at_zero && *at_zero == Matrix::identity(a.rows()), what);
    // d/dt F = A F, coefficient by coefficient.
    const auto d = derivative_form(*f);
    t.expect(d.has_value(), what);
    ExponentialForm product = *f;
    for (auto& term : product.terms) {
        term.coefficient = *a.multiply(term.coefficient);
    }
    std::erase_if(product.terms, [&](const ExponentialTerm& term) {
        return term.coefficient == Matrix::zero(a.rows(), a.cols());
    });
    t.expect(d && *d == product, what);
}

const Matrix kRotation = matrix({{0, 1}, {-1, 0}});
const Matrix kComplexJordan =
    matrix({{0, 1, 1, 0}, {-1, 0, 0, 1}, {0, 0, 0, 1}, {0, 0, -1, 0}});

const std::vector<double> kA{1, 5, 0, -2, 1, 3, 0, 0.5, -1};
const std::vector<double> kB{4, 1, 2, 1, 3, 0, 0, 1, 5};

}  // namespace

auto main() -> int {
    nimblecas::testing::TestSuite suite("matrix_functions");

    suite.test("exact closed forms", [](TestContext& t) {
        const double x = 0.7;
        const auto rot = exponential_form(kRotation);
        t.expect(rot.has_value(), "rotation");
        const auto e = form_to_expr(*rot, "t");
        t.expect(e && entry_is(*e, 0, 0, x, std::cos(x)) && entry_is(*e, 0, 1, x, std::sin(x)) &&
                     entry_is(*e, 1, 0, x, -std::sin(x)),
                 "rotation entries");

        const auto jordan = exponential_form(matrix({{2, 1}, {0, 2}}));
        const auto je = form_to_expr(*jordan, "t");
        t.expect(je && entry_is(*je, 0, 0, x, std::exp(2 * x)) &&
                     entry_is(*je, 0, 1, x, x * std::exp(2 * x)) && entry_is(*je, 1, 0, x, 0.0),
                 "jordan block");

        const auto sym = form_to_expr(*exponential_form(matrix({{1, 2}, {2, 1}})), "t");
        t.expect(sym && entry_is(*sym, 0, 1, x, (std::exp(3 * x) - std::exp(-x)) / 2),
                 "distinct rational");

        const double w = std::sqrt(2.0);
        const auto irr = form_to_expr(*exponential_form(matrix({{0, 2}, {1, 0}})), "t");
        t.expect(irr && entry_is(*irr, 0, 0, x, std::cosh(w * x)) &&
                     entry_is(*irr, 0, 1, x, w * std::sinh(w * x)) &&
                     entry_is(*irr, 1, 0, x, std::sinh(w * x) / w),
                 "quadratic irrational");

        const auto cj = form_to_expr(*exponential_form(kComplexJordan), "t");
        t.expect(cj && entry_is(*cj, 0, 2, x, x * std::cos(x)) &&
                     entry_is(*cj, 0, 3, x, x * std::sin(x)) &&
                     entry_is(*cj, 2, 2, x, std::cos(x)),
                 "repeated complex pair");

        check_solves(t, kRotation, "rotation solves");
        check_solves(t, kComplexJordan, "complex jordan solves");
        check_solves(t, matrix({{0, 2}, {1, 0}}), "irrational solves");
        check_solves(t, matrix({{3, 1, 0}, {-4, -1, 0}, {0, 0, 1}}), "defective solves");
        check_solves(t, matrix({{1, 1, 0}, {0, 0, 2}, {0, -3, 1}}), "mixed solves");

        const Matrix nil = matrix({{0, 1, 2}, {0, 0, 3}, {0, 0, 0}});
        const auto nf = exponential_form(nil);
        const auto taylor = matrix_exp_taylor(nil, 4);
        Matrix sum = Matrix::zero(3, 3);
        for (const auto& term : nf->terms) {
            sum = *sum.add(term.coefficient);  // t = 1, alpha = 0
        }
        t.expect(taylor && sum == *taylor, "nilpotent agrees with matexp");

        t.expect_eq(exponential_form(matrix({{0, 0, 2}, {1, 0, 0}, {0, 1, 0}})),
                    std::unexpected(MathError::not_implemented), "cubic factor");
        // Found by fuzzing: a factorizer that searched divisors did not return on these.
        check_solves(t, matrix({{1, -3037000500}, {-4, -506166750}}), "large coefficients");
        t.expect_eq(exponential_form(matrix({{5, -10, -9, -7}, {-3, -6, -4, 211},
                                             {2, -25, 12, 2}, {1, 8, 0, 12}}))
                        ,
                    std::unexpected(MathError::not_implemented), "irreducible quartic with large coefficients");
        t.expect_eq(exponential_form(Matrix::zero(2, 3)), std::unexpected(MathError::domain_error),
                    "not square");
    });

    suite.test("spectral decomposition", [](TestContext& t) {
        const auto parts = spectral_decomposition(matrix({{3, 1, 0}, {-4, -1, 0}, {0, 0, 5}}));
        t.expect(parts && parts->size() == 2, "two components");
        Matrix sum = Matrix::zero(3, 3);
        for (const auto& c : *parts) {
            sum = *sum.add(c.projector);
            t.expect(*c.projector.multiply(c.projector) == c.projector, "idempotent");
        }
        t.expect(sum == Matrix::identity(3), "projectors sum to I");
        const auto repeated = spectral_decomposition(kComplexJordan);
        t.expect(repeated && repeated->size() == 1 && repeated->front().index == 2 &&
                     repeated->front().beta == Rational::from_int(-1),
                 "one quadratic component of index 2");
    });

    suite.test("affine system", [](TestContext& t) {
        // x' = x + y' ...: x1' = x2, x2' = -x1 + 1, x(0) = 0: x1 = 1 - cos t, x2 = sin t.
        const auto f = affine_solution_form(kRotation, matrix({{0}, {1}}), matrix({{0}, {0}}));
        t.expect(f.has_value(), "form");
        const auto v = evaluate_form(*f, 1.3);
        t.expect(v && std::abs(v->at(0) - (1 - std::cos(1.3))) < 1e-14 &&
                     std::abs(v->at(1) - std::sin(1.3)) < 1e-14,
                 "values");
        // x' = 2 with A = 0: x = x0 + 2 t.
        const auto g = affine_solution_form(matrix({{0}}), matrix({{2}}), matrix({{7}}));
        const auto w = evaluate_form(*g, 3.0);
        t.expect(w && w->at(0) == 13.0, "resonant forcing");
    });

    suite.test("primary matrix function", [](TestContext& t) {
        const SymbolicDerivatives exp_t = [](std::size_t, const Expr& z) -> Result<Expr> {
            return Expr::apply("exp", {Expr::product({Expr::symbol("t"), z})});
        };
        // With f = exp(t z) and j-th derivative t^j exp(t z) this is exp(tA).
        const SymbolicDerivatives exact = [&](std::size_t j, const Expr& z) -> Result<Expr> {
            return Expr::product({Expr::power(Expr::symbol("t"),
                                              Expr::integer(static_cast<std::int64_t>(j))),
                                  *exp_t(0, z)});
        };
        for (const Matrix& a : {matrix({{2, 1}, {0, 2}}), matrix({{0, 2}, {1, 0}}),
                                matrix({{3, 1, 0}, {-4, -1, 0}, {0, 0, 5}})}) {
            const auto f = primary_matrix_function(a, exact);
            const auto v = evaluate_form(*exponential_form(a), 0.4);
            bool same = f.has_value() && v.has_value();
            for (std::size_t i = 0; same && i < a.rows(); ++i) {
                for (std::size_t j = 0; j < a.cols(); ++j) {
                    same = same && entry_is(*f, i, j, 0.4, v->at(i * a.cols() + j));
                }
            }
            t.expect(same, "agrees with the exponential form");
        }
        t.expect_eq(primary_matrix_function(kRotation, exp_t), std::unexpected(MathError::not_implemented),
                    "complex pair");
    });

    suite.test("baker-campbell-hausdorff", [](TestContext& t) {
        const auto s = bch_series(4);
        t.expect(s && s->size() == 4, "four degrees");
        const auto q = [](std::int64_t n, std::int64_t d) {
            return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
        };
        // Degree 2 is [X,Y]/2, degree 3 is ([X,[X,Y]] - [Y,[X,Y]])/12, degree 4 -[Y,[X,[X,Y]]]/24.
        t.expect(s->at(1) == std::vector<LieTerm>{{"XY", q(1, 2)}}, "degree 2");
        t.expect(s->at(2) == std::vector<LieTerm>({{"XXY", q(1, 12)}, {"YXY", q(-1, 12)}}),
                 "degree 3");
        // Degree 4 on matrices, since the bracket words are not a basis.
        const Matrix x = matrix({{1, 2}, {0, -1}});
        const Matrix y = matrix({{0, 1}, {3, 1}});
        const auto br = [](const Matrix& a, const Matrix& b) {
            return *a.multiply(b)->subtract(*b.multiply(a));
        };
        const auto terms = bch_matrices(x, y, 4);
        t.expect(terms && terms->at(3) == *br(y, br(x, br(x, y))).scale(*Rational::make(-1, 24)),
                 "degree 4");
        // Heisenberg: log(e^X e^Y) = X + Y + [X,Y]/2 and higher terms vanish.
        const Matrix h = matrix({{0, 1, 0}, {0, 0, 0}, {0, 0, 0}});
        const Matrix k = matrix({{0, 0, 0}, {0, 0, 1}, {0, 0, 0}});
        const auto n = bch_matrices(h, k, 6);
        t.expect(n && n->at(1) == *br(h, k).scale(*Rational::make(1, 2)) &&
                     n->at(2) == Matrix::zero(3, 3) && n->at(5) == Matrix::zero(3, 3),
                 "heisenberg");
        t.expect_eq(bch_series(0), std::unexpected(MathError::domain_error), "degree 0");
    });

    suite.test("numeric exponential", [](TestContext& t) {
        const ZMatrix a = dense(3, kA);
        const auto e = expm_pade13(a);
        t.expect(e && near(e->value,
                           {-3.2771572917709701, 0.4475350086587077, 3.7849514085757046,
                            -0.17901400346348308, -2.8986621509133996, -1.2454595582350572,
                            -0.25233009390504698, -0.20757659303917621, 0.45494516029377496},
                           1e-13),
                 "expm");
        const auto big = expm_pade13(dense(2, {-49, 24, -64, 31}));
        // Eigenvalues -1 and -17 with eigenvectors (1, 2) and (3, 4).
        const double p = std::exp(-1.0);
        const double q = std::exp(-17.0);
        t.expect(big && near(big->value,
                             {-2 * p + 3 * q, 1.5 * p - 1.5 * q, -4 * p + 4 * q, 3 * p - 2 * q},
                             1e-12),
                 "Moler and Van Loan's matrix");
        t.expect_eq(expm_pade13(dense(1, {1000.0})), std::unexpected(MathError::overflow), "overflow");

        const ZMatrix v = dense(3, {1, -1, 2});
        const auto action = expm_action(a, v, 1.0);
        t.expect(action && close(*action, e->value.times(v), 1e-13), "action");

        const auto l = exp_frechet(a, dense(3, {0, 1, 0, 1, 0, 0, 0, 0, 2}));
        t.expect(l && near(*l,
                           {-0.2309967655291973, 2.8194317248673807, 5.662862523876896,
                            -1.0024628875225141, 0.25959045868697821, 1.1895865004469633,
                            -0.20089310252492685, 0.19826441674116055, 1.1498176326249936},
                           1e-12),
                 "frechet");
        const auto cond = exp_condition(a);
        t.expect(cond && std::abs(*cond - 7.713215479648057) < 1e-11, "condition");

        const auto phi = phi_functions(a, 2);
        t.expect(phi && phi->size() == 3 && close(phi->at(0), e->value, 1e-13), "phi0");
        t.expect(phi && near(phi->at(1),
                             {-0.48102974428274441, 1.8980637737441128, 1.9092399126566339,
                              -0.75922550949764513, -0.29010575301708103, 0.37514229918381415,
                              -0.12728266084377559, 0.062523716530635692, 0.73262598929813212},
                             1e-13),
                 "phi1");
        t.expect(phi && near(phi->at(2),
                             {0.16022344795503988, 0.82062659611889215, 0.55263987570004257,
                              -0.32825063844755686, 0.21548743552504414, 0.27132000739131826,
                              -0.036842658380002838, 0.045220001231886377, 0.40303401439752701},
                             1e-13),
                 "phi2");
    });

    suite.test("roots, logarithm, trigonometric", [](TestContext& t) {
        const ZMatrix a = dense(3, kA);
        const ZMatrix b = dense(3, kB);
        const auto r = principal_sqrt(b);
        t.expect(r && near(*r,
                           {1.9858397662994538, 0.23757193138864401, 0.47514386277728803,
                            0.27000598607250907, 1.7158337802269448, -0.032434054683865053,
                            -0.016217027341932526, 0.25378895873057654, 2.2396287250300304},
                           1e-13),
                 "sqrt");
        const auto l = principal_log(b);
        t.expect(l && near(*l,
                           {1.3587335438931653, 0.22697189138010983, 0.45394378276021966,
                            0.29327061907000141, 1.0654629248231639, -0.066298727689891582,
                            -0.033149363844945791, 0.26012125522505562, 1.6188547991182209},
                           1e-13),
                 "log");
        const auto cube = principal_root(b, 3);
        t.expect(cube && close(cube->times(*cube).times(*cube), b, 1e-13), "cube root");
        const auto c = matrix_cos(a);
        t.expect(c && near(*c,
                           {5.5546858049167567, -14.082499824844951, -11.519748587535363,
                            5.6329999299379804, 4.4027109461632204, -3.8416004598928253,
                            0.76798323916902421, -0.64026674331547088, -0.71605447226513811},
                           1e-13),
                 "cos");
        const auto s = matrix_sin(a);
        t.expect(s && near(*s,
                           {9.286864708466265, 7.8888306875226346, -6.7452608883225833,
                            -3.1555322750090538, 8.6123386196340067, 7.431402767842614,
                            0.44968405922150555, 1.238567127973769, -0.83877048447612485},
                           1e-13),
                 "sin");

        // sign of a triangular matrix with diagonal (2, -3): [[1, 2 b/5], [0, -1]] for b = 5.
        const auto sign = matrix_sign(dense(2, {2, 5, 0, -3}));
        t.expect(sign && near(*sign, {1, 2, 0, -1}, 1e-14), "sign");

        // Outside the domain.
        const ZMatrix jordan = dense(2, {-1, 1, 0, -1});
        const ZMatrix hidden = dense(3, {-3, 1, 0, -4, 1, 0, 0, 0, 2});  // defective -1
        t.expect_eq(principal_log(jordan), std::unexpected(MathError::domain_error), "log on the cut");
        t.expect_eq(principal_sqrt(hidden), std::unexpected(MathError::domain_error),
                    "sqrt of a defective negative eigenvalue");
        t.expect_eq(principal_sqrt(dense(2, {0, 1, 0, 0})), std::unexpected(MathError::domain_error),
                    "nilpotent has no square root");
        t.expect_eq(principal_log(dense(2, {1, 1, 1, 1})), std::unexpected(MathError::domain_error),
                    "singular");
        t.expect_eq(matrix_sign(kRotation.rows() == 2 ? dense(2, {0, 1, -1, 0}) : jordan),
                    std::unexpected(MathError::domain_error), "sign on the axis");
        // Distinct eigenvalues -1 +- i/100 are off the cut.
        const ZMatrix pair = dense(2, {-1, 0.01, -0.01, -1});
        const auto pr = principal_sqrt(pair);
        t.expect(pr && close(pr->times(*pr), pair, 1e-13), "pair near the cut");
    });

    suite.test("schur, hermitian eigen", [](TestContext& t) {
        const ZMatrix a = dense(4, {0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0});
        const auto s = complex_schur(a);
        t.expect(s && close(s->q.times(s->t).times(s->q.adjoint()), a, 1e-14), "cyclic matrix");
        t.expect(s && close(s->q.adjoint().times(s->q), ZMatrix::identity(4), 1e-14), "unitary");
        const std::vector<bool> select{false, false, true, true};
        const auto r = reorder_schur(*s, select);
        t.expect(r && std::abs(r->t(0, 0) - s->t(2, 2)) < 1e-14 &&
                     std::abs(r->t(1, 1) - s->t(3, 3)) < 1e-14 &&
                     close(r->q.times(r->t).times(r->q.adjoint()), a, 1e-14),
                 "reordered");
        const auto h = hermitian_eigen(dense(2, {2, 1, 1, 2}));
        t.expect(h && std::abs(h->values.at(0) - 1) < 1e-15 && std::abs(h->values.at(1) - 3) < 1e-15,
                 "eigenvalues");
        t.expect_eq(hermitian_eigen(dense(2, {1, 2, 0, 1})), std::unexpected(MathError::domain_error),
                    "not Hermitian");
    });

    suite.test("schur-parlett", [](TestContext& t) {
        const ComplexDerivatives exp = [](C z, std::size_t) -> Result<C> { return std::exp(z); };
        for (const ZMatrix& a : {dense(3, kA), dense(3, {1, 1, 0, 0, 1, 1, 0, 0, 1}),
                                 dense(4, {3, 1, 0, 2, 0, 1, 5, 0, 0, 0, 3, 1, 0, 0, 0, 3.05})}) {
            const auto f = schur_parlett(a, exp);
            const auto e = expm_pade13(a);
            t.expect(f && e && close(*f, e->value, 1e-12), "exp");
        }
        const ComplexDerivatives reciprocal = [](C z, std::size_t k) -> Result<C> {
            C v = 1.0 / z;
            for (std::size_t i = 1; i <= k; ++i) {
                v *= -static_cast<double>(i) / z;
            }
            return v;
        };
        const ZMatrix b = dense(3, kB);
        const auto inv = schur_parlett(b, reciprocal);
        t.expect(inv && close(inv->times(b), ZMatrix::identity(3), 1e-13), "inverse");
    });

    suite.test("schur-parlett, lacunary functions", [](TestContext& t) {
        // Found in review: vanishing derivatives at the block mean ended the series early.
        const auto power = [](std::size_t p) -> ComplexDerivatives {
            return [p](C z, std::size_t k) -> Result<C> {
                if (k > p) {
                    return C{};
                }
                C v = std::pow(z, static_cast<double>(p - k));
                if (p == k) {
                    v = 1.0;
                }
                for (std::size_t i = 0; i < k; ++i) {
                    v *= static_cast<double>(p - i);
                }
                return v;
            };
        };
        ZMatrix d(33, 33);
        for (std::size_t i = 0; i < 33; ++i) {
            d(i, i) = (static_cast<double>(i) - 16.0) / 16.0;
        }
        const ComplexDerivatives forty = power(40);
        const auto one_plus = schur_parlett(d, [&](C z, std::size_t k) -> Result<C> {
            return forty(z, k).transform([k](C v) { return k == 0 ? v + 1.0 : v; });
        });
        t.expect(one_plus && std::abs(one_plus->operator()(32, 32) - 2.0) < 1e-12 &&
                     std::abs(one_plus->operator()(16, 16) - 1.0) < 1e-12,
                 "1 + z^40");
        const auto seventh = schur_parlett(dense(2, {0.04, 1000, 0, -0.04}), power(7));
        t.expect(seventh && std::abs(seventh->operator()(0, 1) - 4.096e-6) < 1e-18, "z^7");
        // cos z minus its Taylor polynomial of degree 6, by the rest of the series.
        const ComplexDerivatives tail = [](C z, std::size_t k) -> Result<C> {
            C sum{};
            for (std::size_t j = 8; j <= std::max<std::size_t>(k, 8) + 30; j += 2) {
                if (j < k) {
                    continue;
                }
                C term = j / 2 % 2 == 0 ? 1.0 : -1.0;
                for (std::size_t i = 1; i <= j - k; ++i) {
                    term *= z / static_cast<double>(i);
                }
                sum += term;
            }
            return sum;
        };
        const auto rest = schur_parlett(dense(2, {0.05, 1, 0, -0.05}), tail);
        t.expect(rest && std::abs(rest->operator()(0, 0) - 9.688e-16) < 1e-19 &&
                     std::abs(rest->operator()(1, 1) - 9.688e-16) < 1e-19 && std::abs(rest->operator()(0, 1)) < 1e-25,
                 "cosine tail");
    });

    suite.test("exponential action, columns of different size", [](TestContext& t) {
        // Found in review: a stopping test on the whole block lost the small column.
        const auto y = expm_action(dense(3, {0, 0, 0, 0, 1, 0, 0, 0, -1}),
                                   *ZMatrix::from_real(3, 2, std::vector<double>{1, 0, 0, 1e-20, 0, 0}),
                                   1.0);
        t.expect(y && std::abs(y->operator()(1, 1) - 1e-20 * std::numbers::e) < 1e-34, "small column");
    });

    suite.test("eigenvalues on the excluded set", [](TestContext& t) {
        // Found in review: similar to diag(5, +-3i, 1 +- 2i), and sign returned I.
        const ZMatrix a = dense(5, {-1710, 979,  375,  132,  55,   -3085, 1768, 679,  238,
                                    99,    850,  -490, -191, -66,  -26,   -1990, 1136, 432,
                                    155,   62,   462,  -266, -104, -34,   -15});
        const auto sign = matrix_sign(a);
        t.expect(!sign && sign == std::unexpected(MathError::domain_error), "sign");
    });

    suite.test("magnus", [](TestContext& t) {
        const MatrixOfTime a = [](double s) -> Result<ZMatrix> {
            return ZMatrix::from_real(2, 2, std::vector<double>{0, 1, -s, -0.5});
        };
        const std::vector<double> exact{0.85692963173215001, 0.72316718987999737,
                                        -0.3989244368970027, 0.37114085442989759};
        const auto error = [&](std::size_t steps, int order) {
            const auto y = magnus_propagator(a, 0.0, 1.0, steps, order);
            return y ? y->minus(dense(2, exact)).frobenius() : 1.0;
        };
        t.expect(error(64, 4) < 1e-8 && error(32, 6) < 1e-11, "accuracy");
        const double r4 = error(4, 4) / error(8, 4);
        const double r6 = error(4, 6) / error(8, 6);
        t.expect(r4 > 12 && r4 < 20, "order 4");
        t.expect(r6 > 48 && r6 < 80, "order 6");
        t.expect_eq(magnus_propagator(a, 0.0, 1.0, 4, 5), std::unexpected(MathError::domain_error), "order 5");
    });

    return suite.run();
}
