// Known-answer tests for nimblecas.multivariate.
// @author Olumuyiwa Oluwasanmi
//
// References: NumPy eigenvalues and SciPy 1.16 distributions for components, T^2, MANOVA,
// canonical correlations and discriminant posteriors; scipy.optimize on the maximum likelihood
// discrepancy for factor analysis; scipy.cluster.hierarchy.linkage for the dendrograms. The
// factor analysis data were simulated once from two factors.

import std;
import nimblecas.core;
import nimblecas.multivariate;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto close(const Result<double>& a, double b, double tolerance = 1e-9) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tolerance * std::abs(b) + 1e-12; }).value_or(false);
}

auto matrix(std::vector<Values> rows) -> RealMatrix { return RealMatrix::from_rows(rows).transform([&](const auto& value) -> RealMatrix { return value; }).value_or(RealMatrix{}); }

const std::vector<Values> kFlowers{
    {4.0, 2.0, 0.60}, {4.2, 2.1, 0.59}, {3.9, 2.0, 0.58}, {4.3, 2.1, 0.62}, {4.1, 2.2, 0.63},
    {5.1, 3.0, 0.91}, {5.3, 2.9, 0.95}, {5.0, 3.2, 0.88}, {5.2, 3.1, 0.99}, {4.9, 2.8, 0.86}};

auto flowers(std::size_t from, std::size_t count) -> RealMatrix {
    const auto first = kFlowers.begin() + static_cast<std::ptrdiff_t>(from);
    return matrix({first, first + static_cast<std::ptrdiff_t>(count)});
}

const std::vector<Values> kPoints{{0, 0},   {1, 0.2},   {0.1, 1.3}, {5, 5},    {6, 5.5},
                                  {5.2, 6.4}, {10, 0}, {10.5, 1.1}, {2.5, 2.4}};

const std::vector<Values> kSimulated{
    {-0.571,0.342,-0.417,-0.132,0.315,-0.419},
    {-0.029,0.016,0.169,1.561,0.091,0.332},
    {0.115,1.070,-0.423,1.653,1.757,1.998},
    {1.329,1.215,0.586,1.650,2.078,1.448},
    {-1.754,-1.449,-2.128,-0.661,-0.430,-0.383},
    {-0.562,-1.068,0.423,1.367,0.185,0.507},
    {-1.935,-1.144,-2.524,1.666,0.488,1.228},
    {0.995,0.373,0.517,-0.404,-1.528,-0.858},
    {-1.091,-1.913,0.154,-0.396,-0.576,0.225},
    {-0.378,0.121,1.314,1.097,-1.141,-2.188},
    {1.391,2.199,1.080,-0.082,0.296,-0.395},
    {0.784,1.093,0.883,0.435,-0.321,0.645},
    {1.398,2.295,3.123,0.332,-1.033,0.468},
    {1.396,1.473,1.613,-1.189,-1.321,0.609},
    {-0.649,0.300,-0.376,-0.217,-0.065,0.075},
    {1.712,0.776,1.330,0.685,0.681,1.651},
    {-0.393,-0.737,-0.774,-0.576,0.221,-0.964},
    {0.942,0.412,0.109,-1.301,-0.316,0.212},
    {-1.607,0.026,0.562,0.492,0.688,1.972},
    {2.754,1.413,1.688,-0.043,-0.280,-1.486},
    {-0.170,-1.039,-0.391,-1.073,-0.198,-1.043},
    {-1.548,-0.662,0.111,0.097,1.346,0.251},
    {0.534,1.545,0.018,0.692,-0.349,0.524},
    {-0.239,-0.185,0.998,0.237,0.108,-0.205},
    {0.319,-0.985,-0.847,-1.300,-1.664,-1.431},
    {-0.443,-0.422,-0.467,1.029,0.800,0.928},
    {-0.717,-1.007,-1.624,-0.665,-1.823,-0.895},
    {-0.404,0.195,0.076,-0.858,0.118,-0.975},
    {1.127,0.538,1.163,1.282,0.374,1.733},
    {-0.061,-0.147,0.917,1.656,0.173,0.517},
    {-0.045,0.742,1.249,1.370,0.780,0.056},
    {-1.721,-1.050,-0.956,0.627,-0.310,1.461},
    {-0.459,-0.441,0.194,-1.220,0.048,-0.122},
    {0.916,1.649,1.029,-0.134,0.516,0.977},
    {1.000,0.138,-0.433,0.553,0.354,0.284},
    {0.697,2.235,-0.952,-0.281,1.295,0.030},
    {-0.026,-0.620,0.942,-0.139,0.741,0.556},
    {-0.954,0.493,-1.171,1.269,1.492,0.867},
    {1.121,1.773,0.723,1.522,1.154,1.226},
    {0.329,-0.221,0.231,-0.363,-0.871,0.434},
    {-0.302,0.284,1.242,-0.042,0.475,-0.753},
    {-0.751,-1.239,-0.629,-0.073,0.360,1.338},
    {0.108,0.682,0.114,1.146,0.535,-0.429},
    {-0.567,0.601,-0.022,0.455,1.910,0.160},
    {-0.849,-1.393,-1.227,-0.979,0.755,-0.865},
    {-1.089,-1.149,-0.774,-2.036,-0.743,-0.313},
    {0.272,0.663,-0.706,-0.165,1.640,1.496},
    {-0.524,0.373,0.196,0.838,0.586,0.019},
    {1.554,1.449,1.135,-0.717,-1.950,-0.124},
    {-0.537,0.244,0.615,-0.045,-0.456,-0.071},
    {-0.939,-1.547,-0.398,0.866,0.719,1.259},
    {-1.894,-0.741,-1.821,-0.107,-0.300,0.386},
    {-0.423,0.243,-0.701,1.531,2.100,0.848},
    {0.655,0.098,1.404,-0.606,-1.698,0.647},
    {0.267,-0.412,-0.270,-1.375,-0.512,-1.094},
    {0.484,0.240,-1.297,-0.878,-0.376,-1.502},
    {-0.169,-0.170,-0.660,-0.488,0.224,0.961},
    {-0.097,-0.684,0.004,-0.671,0.162,-1.023},
    {-1.606,-2.443,-2.195,-0.345,0.288,-1.636},
    {-1.312,-0.658,-0.565,0.280,0.853,0.226},
    {1.755,0.941,-0.242,-2.736,-1.294,-0.001},
    {0.206,0.590,-0.254,-0.894,0.446,0.030},
    {-0.644,-1.513,-0.551,-0.049,0.948,-0.340},
    {-0.680,-1.054,0.394,-1.443,-1.780,-1.945},
    {-0.695,0.584,-1.485,-0.648,0.352,0.771},
    {0.031,0.283,0.489,-0.391,-0.829,0.564},
    {0.648,1.515,-0.261,1.218,-0.367,-0.579},
    {-0.802,-1.501,-0.531,-1.256,0.710,-0.589},
    {-0.549,-0.055,0.541,-0.891,0.005,1.266},
    {1.968,1.459,0.874,0.713,-0.900,-1.840},
    {-1.177,-1.548,0.486,-0.616,-1.215,-1.531},
    {0.192,-0.023,-0.180,1.813,1.714,1.490},
    {-0.082,0.657,1.139,-0.853,1.979,0.195},
    {1.036,0.025,0.637,0.189,0.105,0.796},
    {2.360,1.191,1.513,0.278,0.172,-0.065},
    {0.580,0.583,-0.191,-0.514,1.287,-0.003},
    {0.633,-0.119,1.288,0.202,-0.927,-0.125},
    {1.295,2.431,1.933,-0.373,0.860,0.618},
    {0.244,0.085,-0.490,-1.019,-0.157,-0.536},
    {-1.038,0.719,-0.552,0.089,-0.053,0.782},
    {1.343,1.118,1.429,-0.145,0.311,0.338},
    {1.120,1.424,-0.478,2.580,-0.073,0.987},
    {0.414,0.707,0.317,-1.015,-0.150,1.139},
    {0.156,-0.113,-1.224,0.728,0.327,-0.599},
    {0.614,0.803,-0.126,0.960,1.105,1.369},
    {0.776,0.149,-0.180,-0.008,-0.682,-1.118},
    {1.155,0.752,0.794,1.989,0.554,1.796},
    {0.015,-0.231,0.136,-0.531,-1.626,-0.302},
    {-0.512,0.637,0.227,0.662,0.903,1.769},
    {-1.151,-1.178,-0.932,-0.045,0.175,0.322},
    {1.028,0.970,-0.024,-1.509,-1.771,-0.576},
    {1.926,1.977,0.402,-0.334,0.952,0.990},
    {-1.084,0.209,-0.229,0.901,0.399,0.714},
    {-1.234,-1.871,-1.285,-0.998,0.208,-1.407},
    {0.982,1.677,2.010,0.331,0.165,-1.329},
    {1.362,1.156,1.276,-1.148,-0.055,0.544},
    {0.486,0.878,1.551,0.169,0.794,1.020},
    {-1.834,-1.684,-1.881,0.059,-0.729,-1.323},
    {0.484,-0.483,0.327,-0.270,-0.740,-0.562},
    {-0.807,-0.571,-1.987,-0.609,1.217,0.263},
    {-1.486,-1.613,-0.596,-1.992,-0.841,-1.074},
    {-0.394,-1.026,0.059,1.791,0.048,1.413},
    {0.010,0.184,-0.270,0.026,0.043,1.075},
    {1.811,1.933,1.768,0.727,-0.271,-0.592},
    {-0.917,-0.868,-0.843,-2.040,-1.265,-2.132},
    {0.050,-0.425,-0.031,0.908,0.733,1.603},
    {-0.229,-0.896,0.930,1.310,1.425,0.624},
    {-0.152,-0.209,-1.176,-0.125,0.586,-0.333},
    {0.420,-1.297,-0.648,0.367,-0.640,-1.143},
    {-1.742,-1.742,0.028,-1.127,-0.709,-1.580},
    {-0.052,-0.529,-1.077,-1.183,-0.607,0.171},
    {-0.874,-0.331,0.848,-0.012,-0.392,0.999},
    {0.109,0.461,0.427,2.146,2.433,1.494},
    {1.198,-0.028,0.032,-0.324,-0.754,0.372},
    {0.697,0.407,0.754,0.072,-0.836,-0.482},
    {-0.950,-0.572,-0.273,1.376,1.194,1.935},
    {-0.124,-1.315,0.349,-1.800,-2.433,-1.715},
    {1.211,0.674,1.245,-0.154,0.103,-0.422},
    {1.523,0.879,1.486,-1.343,-0.182,0.912},
    {-0.790,-0.623,-0.258,0.648,0.524,0.451},
    {-1.012,-0.247,-1.331,0.675,-0.947,-0.666},
    {1.309,1.864,0.625,-1.004,0.413,0.372},
    {-0.524,-0.608,-0.505,0.159,0.579,-1.064},
    {1.773,0.515,0.275,-0.136,-0.454,1.529},
    {1.047,0.421,0.241,0.255,0.192,1.024},
    {1.837,2.736,1.572,-0.096,0.473,-1.235},
    {-1.212,-0.221,-0.528,0.515,0.829,-0.174},
    {-0.413,-1.006,-1.545,0.965,-0.434,-0.429},
    {0.746,0.962,-0.134,0.658,0.788,0.019},
    {-0.335,-0.440,-0.350,0.329,0.477,1.270},
    {-1.619,-3.165,-1.213,-1.606,-1.615,-0.464},
    {1.093,0.936,1.791,-0.761,-1.089,0.181},
    {-0.081,-0.484,-1.684,-1.407,-0.934,0.654},
    {0.928,1.003,1.301,0.040,0.495,0.632},
    {-1.477,-0.804,-0.338,-0.201,1.072,0.781},
    {0.701,-0.058,0.361,1.512,1.121,-0.077},
    {-0.463,0.659,-0.302,1.574,3.078,0.915},
    {0.338,-0.244,-0.165,0.847,-0.156,-0.881},
    {-0.858,-0.442,0.176,-0.669,0.360,-0.606},
    {0.941,0.943,1.022,-0.370,-0.292,0.420},
    {0.415,1.087,1.188,1.199,0.390,0.431},
    {1.278,0.831,0.882,1.032,0.775,-0.047},
    {-0.197,-1.627,0.332,-1.849,-1.167,-2.012},
    {0.230,0.645,0.977,-0.149,1.147,0.397},
    {-0.197,0.504,-0.048,0.277,-0.124,0.527},
    {-0.416,-0.562,-1.056,-0.665,0.008,0.653},
    {-0.868,0.307,-0.545,0.339,1.390,-0.134},
    {0.309,0.622,-0.170,-0.442,1.402,-0.094},
    {-1.092,-0.666,-1.031,-0.319,0.151,-2.224},
    {1.907,0.633,0.281,0.822,0.330,-0.415},
    {-0.568,-0.948,-0.869,0.173,0.398,1.006},
    {1.331,1.504,1.736,0.892,0.203,0.644},
    {1.419,0.871,0.880,0.936,0.971,1.171},
    {0.477,0.492,-0.107,0.164,0.820,1.138},
    {-0.308,-0.304,-0.991,1.483,1.475,-0.432},
    {0.549,0.908,1.527,0.967,0.492,1.855},
    {-2.626,-1.915,-2.141,-0.247,-0.876,-0.181},
    {1.301,0.957,0.957,-0.395,0.780,0.388},
    {0.858,-0.369,0.627,-0.037,0.765,0.685},
    {0.026,0.449,1.163,-0.082,0.039,-0.878},
    {-0.425,-0.539,0.094,1.501,1.022,0.580},
    {0.663,1.292,0.736,-0.916,-1.160,0.053},
    {-0.319,1.033,0.099,-0.443,-0.206,1.366},
    {0.523,1.055,0.931,0.127,-0.358,-0.733},
    {-0.966,-0.999,-0.229,-0.067,1.498,-0.265},
    {-0.802,-1.368,-0.739,-0.559,-0.283,0.129},
    {-0.151,-0.305,0.897,0.233,-0.129,1.206},
    {-0.622,-2.178,-0.926,1.005,1.165,-0.117},
    {-0.911,-1.746,-1.337,0.345,0.392,0.610},
    {-0.968,-1.530,-0.233,-1.568,-1.028,0.263},
    {0.631,1.047,0.124,-0.401,-0.340,0.038},
    {-0.850,-0.699,-0.109,0.292,-0.212,0.098},
    {0.828,-0.226,-0.764,0.974,0.923,0.131},
    {0.140,-0.324,-0.865,1.047,-0.294,1.356},
    {-0.925,-0.486,0.835,0.681,-0.501,0.421},
    {-0.904,-0.496,0.034,1.717,0.432,1.038},
    {0.949,0.356,0.749,2.029,0.855,1.379},
    {0.341,-0.458,0.847,0.773,1.046,0.933},
    {0.577,0.288,0.022,-0.750,-0.825,0.718},
    {1.393,0.461,1.241,-0.071,0.290,-0.152},
    {-1.327,-0.534,-0.429,-0.366,-0.419,-0.938},
    {-0.158,-0.079,0.270,0.671,1.384,1.421},
    {2.875,2.650,1.944,-0.218,-1.367,0.460},
    {0.632,0.497,-2.007,-2.266,-1.841,-2.165},
    {0.275,0.194,-0.213,-0.001,-1.136,-0.708},
    {-1.353,-0.190,-1.817,0.399,1.110,0.220},
    {-1.053,-1.661,-0.806,0.210,1.448,0.126},
    {0.750,-0.128,0.048,-0.052,-0.451,0.385},
    {1.085,2.103,2.399,0.444,2.077,1.153},
    {-1.033,-1.446,-0.590,-1.911,-1.490,-1.697},
    {0.678,1.010,0.957,0.269,-0.426,-1.240},
    {-0.902,-0.930,-0.605,0.504,-0.316,-0.553},
    {-1.094,0.218,-0.103,-0.545,0.196,-0.893},
    {0.521,1.866,1.170,0.955,0.824,0.916},
    {1.689,2.999,1.343,1.727,0.824,0.926},
    {-0.441,-0.316,1.694,1.824,0.458,0.774},
    {1.468,0.649,2.262,0.093,-0.007,-1.438},
    {-0.435,-0.766,0.387,-0.018,0.854,0.340},
    {0.158,1.564,1.825,2.127,0.857,1.688},
    {0.676,0.503,0.530,0.723,-0.267,0.534}};

auto merges_match(const Result<std::vector<ClusterMerge>>& got,
                  const std::vector<ClusterMerge>& expected) -> bool {
    if (!got || got->size() != expected.size()) {
        return false;
    }
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const auto& g = (*got)[i];
        const auto& e = expected[i];
        if (g.first != e.first || g.second != e.second || g.size != e.size ||
            !close(g.distance, e.distance)) {
            return false;
        }
    }
    return true;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.multivariate")
        .test("principal_components",
              [](TestContext& t) {
                  t.with(covariance_summary(matrix({{1, 2}, {3, 4}, {5, 9}})), "covariance_summary gives a value", [&](const auto& s) {
                      t.expect(s.means == Values{3, 5} && s.covariance.at(0, 0) == 4 &&
                                   s.covariance.at(0, 1) == 7 && s.covariance.at(1, 1) == 13,
                               "covariance by hand");
                  });
                  t.with(principal_components(flowers(0, 10)), "principal_components gives a value", [&](const auto& p) {
                      t.expect(close(p.variances[0], 0.5639313499747354) &&
                                   close(p.variances[1], 0.013479087519134013, 1e-8) &&
                                   close(p.variances[2], 0.0007328958394636984, 1e-7),
                               "eigenvalues");
                      t.expect(close(real_variance(p.scores.column(0)), p.variances[0]),
                               "score variance");
                  });
                  t.with(principal_components(flowers(0, 10), true), "principal_components gives a value", [&](const auto& r) {
                      t.expect(close(r.variances[0], 2.930877178818843) &&
                                   close(r.variances[1], 0.052237798596474816, 1e-8),
                               "correlation eigenvalues");
                  });
                  t.expect(!principal_components(matrix({{1, 1}, {1, 2}}), true),
                           "constant variable");
              })
        .test("factor_analysis",
              [](TestContext& t) {
                  const auto f = factor_analysis(matrix(kSimulated), 2);
                  if (!f) {
                      t.expect(false, to_string_view(f.error()));
                      return;
                  }
                  const Values psi{0.1724314660968525,  0.24639476476585992, 0.49113226903140433,
                                   0.47868258467741426, 0.4073818298613686,  0.5807490924612109};
                  for (std::size_t i = 0; i < psi.size(); ++i) {
                      t.expect(close(f->uniquenesses[i], psi[i], 1e-5), "uniqueness");
                  }
                  t.expect(close(f->discrepancy, 0.02045690425166491, 1e-7) && f->df == 4 &&
                               close(f->chi_square, 3.9856868450327125, 1e-7) &&
                               close(f->p_value, 0.40794639028313184, 1e-7),
                           "fit statistics");
                  t.with(factor_analysis(matrix(kSimulated), 2, true), "factor_analysis gives a value", [&](const auto& turned) {
                      for (std::size_t i = 0; i < 6; ++i) {
                          const auto row = turned.loadings.row(i);
                          t.expect(close(row[0] * row[0] + row[1] * row[1], 1.0 - psi[i], 1e-5),
                                   "communality survives rotation");
                      }
                      // The data came from two nearly separate factors.
                      t.expect(std::abs(turned.loadings.at(0, 0)) > 0.8 &&
                                   std::abs(turned.loadings.at(0, 1)) < 0.3,
                               "simple structure");
                  });
                  t.expect(!factor_analysis(matrix(kSimulated), 4), "too many factors");
                  // Rotating a rotated simple structure back.
                  const double c = std::cos(0.4);
                  const double s = std::sin(0.4);
                  t.with(varimax(matrix({{c, -s}, {c, -s}, {s, c}, {s, c}})), "varimax gives a value", [&](const auto& v) {
                      t.expect(close(std::abs(v.at(0, 0)), 1.0) && std::abs(v.at(0, 1)) < 1e-9 &&
                                   close(std::abs(v.at(2, 1)), 1.0),
                               "varimax");
                  });
              })
        .test("canonical_correlation",
              [](TestContext& t) {
                  const auto y = matrix({{4.1, -1.25}, {4.01, -1.73}, {3.66, -0.0}, {4.06, 1.21},
                                         {4.51, 0.76}, {4.66, 0.22}, {5.12, -0.32}, {4.9, 0.29},
                                         {5.27, -0.24}, {5.07, 0.82}});
                  t.with(canonical_correlation(flowers(0, 10), y), "canonical_correlation gives a value", [&](const auto& c) {
                      t.expect(close(c.correlations[0], 0.9236416783447975) &&
                                   close(c.correlations[1], 0.15886211513291768, 1e-8),
                               "correlations");
                      t.expect(close(c.wilks_lambda[0], 0.14317906157069424) &&
                                   close(c.p_values[0], 0.07682646403742567, 1e-8) &&
                                   close(c.p_values[1], 0.9261831556923856, 1e-8),
                               "Rao's F");
                  });
              })
        .test("discriminants",
              [](TestContext& t) {
                  const std::vector<std::size_t> labels{0, 0, 0, 0, 0, 1, 1, 1, 1, 1};
                  const auto points = matrix({{4.5, 2.5, 0.75}, {4.2, 2.0, 0.6}});
                  const auto l = fit_discriminant(flowers(0, 10), labels, DiscriminantKind::linear);
                  const auto q =
                      fit_discriminant(flowers(0, 10), labels, DiscriminantKind::quadratic);
                  if (!l || !q) {
                      t.expect(false, "fit");
                      return;
                  }
                  t.with(classify_discriminant(*l, points), "classify_discriminant gives a value", [&](const auto& a) {
                      t.expect(close(a.probabilities.at(0, 0), 0.9806040949117446) &&
                                   close(a.probabilities.at(1, 1), 6.387674606670294e-21, 1e-7),
                               "linear");
                  });
                  t.with(classify_discriminant(*q, points), "classify_discriminant gives a value", [&](const auto& b) {
                      t.expect(close(b.probabilities.at(0, 0), 3.284570672988443e-06, 1e-7) &&
                                   b.labels == std::vector<std::size_t>{1, 0},
                               "quadratic");
                  });
                  t.expect(!fit_discriminant(flowers(0, 10), std::vector<std::size_t>(10, 0),
                                             DiscriminantKind::linear),
                           "one class");
              })
        .test("hotelling_and_manova",
              [](TestContext& t) {
                  t.with(hotelling_one_sample(flowers(0, 10), Values{4.5, 2.5, 0.75}), "hotelling_one_sample gives a value", [&](const auto& one) {
                      t.expect(close(one.t_square, 3.8496461654380103) &&
                                   close(one.f, 0.9980564132617064) &&
                                   close(one.p_value, 0.4478271650091774),
                               "one sample");
                  });
                  t.with(hotelling_two_sample(flowers(0, 5), flowers(5, 5)), "hotelling_two_sample gives a value", [&](const auto& two) {
                      t.expect(close(two.t_square, 217.63586865936986) &&
                                   close(two.p_value, 9.619189386541706e-05, 1e-8),
                               "two samples");
                  });
                  const std::vector<RealMatrix> g{
                      matrix({{2.04, -2.56, 0.42}, {-0.57, -0.45, -0.22}, {-2.02, -0.23, -0.87},
                              {3.32, 0.23, -0.35}, {-0.28, -0.67, -1.06}, {-0.39, 0.48, -0.24},
                              {0.96, -0.2, 0.02}}),
                      matrix({{2.15, 1.15, 0.09}, {0.42, 1.14, 2.54}, {0.33, 0.36, 1.6},
                              {-0.29, 0.31, 1.48}, {1.18, 0.69, 1.27}, {-2.23, 1.62, -0.36},
                              {-1.07, 0.88, 1.3}, {0.16, -0.48, 0.63}}),
                      matrix({{0.95, 2.41, 1.75}, {1.19, 2.11, 0.79}, {0.07, 1.58, 1.58},
                              {0.79, 0.22, 1.23}, {-1.49, 1.69, 1.49}, {-0.64, 1.06, 0.04}}),
                      matrix({{0.96, -1.83, -0.71}, {0.91, 1.36, -1.96}, {-0.3, 0.53, -0.41},
                              {1.79, -0.99, 0.55}, {-0.85, 1.61, 0.18}, {-0.17, -1.52, 1.88},
                              {0.95, 0.95, 1.34}})};
                  t.with(manova(g), "manova gives a value", [&](const auto& m) {
                      t.expect(close(m.eigenvalues[0], 1.4641324278139403) &&
                                   close(m.wilks.statistic, 0.39056135585382495) &&
                                   close(m.wilks.f, 2.8131260802307847) &&
                                   close(m.wilks.df2, 53.69282499378075) &&
                                   close(m.wilks.p_value, 0.008787957550287898),
                               "Wilks");
                      t.expect(close(m.pillai.statistic, 0.6318414448248091) &&
                                   close(m.pillai.p_value, 0.03720563661077457),
                               "Pillai");
                      t.expect(close(m.hotelling_lawley.statistic, 1.503145941056591) &&
                                   close(m.hotelling_lawley.p_value, 0.0016685444413770832),
                               "Hotelling-Lawley");
                      t.expect(close(m.roy.f, 11.713059422511522) &&
                                   close(m.roy.p_value, 6.356942881749247e-05),
                               "Roy");
                  });
              })
        .test("levels_and_correlations_near_one",
              [](TestContext& t) {
                  // y = x + 1e-8 e with e orthogonal to x: 1 - r^2 = 1e-16 |e|^2 / (|x|^2 + ...).
                  t.with(RealMatrix::from_rows({{-2}, {-1}, {0}, {1}, {2}}), "from_rows gives a value", [&](const auto& x) {
                      RealMatrix y = x;
                      y.set(0, 0, -2 + 0x1p-27);
                      y.set(1, 0, -1 - 0x1p-26);
                      y.set(3, 0, 1 + 0x1p-26);
                      y.set(4, 0, 2 - 0x1p-27);
                      const auto c = canonical_correlation(x, y);
                      t.expect(c && std::abs(c->wilks_lambda.front() / 0x1p-54 - 1.0) < 1e-7,
                               "1 - r^2 = 2^-54");
                  });
                  const double level = 0x1p50;
                  const auto up = [level](std::vector<double> v) {
                      RealMatrix m(v.size(), 1);
                      for (std::size_t i = 0; i < v.size(); ++i) {
                          m.set(i, 0, v.at(i) + level);
                      }
                      return m;
                  };
                  // By hand: means 3 and 5 + 1/3, pooled variance (10 + 14 / 3) / 6.
                  const auto h = hotelling_two_sample(up({1, 2, 3, 4, 5}), up({4, 5, 7}));
                  const double expected = 15.0 / 8.0 * (49.0 / 9.0) / ((10.0 + 14.0 / 3.0) / 6.0);
                  t.expect(h && close(h->t_square, expected), "T^2 at a level of 2^50");
                  const auto s = covariance_summary(up({4, 5, 7}));
                  t.expect(s && close(s->covariance.at(0, 0), 7.0 / 3.0), "variance at that level");
              })
        .test("dbscan_scales",
              [](TestContext& t) {
                  t.with(RealMatrix::from_rows({{0}, {1e-170}, {3e-170}, {1}}), "from_rows gives a value", [&](const auto& d) {
                      t.expect(dbscan(d, 1.5e-170, 2) == std::vector<int>{0, 0, -1, -1}, "tiny eps");
                  });
                  t.with(RealMatrix::from_rows({{0}, {1e200}, {3e200}}), "from_rows gives a value", [&](const auto& w) {
                      t.expect(dbscan(w, 1.5e200, 2) == std::vector<int>{0, 0, -1}, "huge eps");
                  });
              })
        .test("linkages",
              [](TestContext& t) {
                  const auto x = matrix(kPoints);
                  const auto check = [&](Linkage l, const std::vector<ClusterMerge>& e,
                                         std::string_view name) {
                      t.expect(merges_match(hierarchical_clustering(x, l), e), name);
                  };
                  check(Linkage::single,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {5, 10, 1.2041594578792296, 3}, {6, 7, 1.2083045973594573, 2},
                         {2, 9, 1.3038404810405297, 3}, {8, 13, 2.640075756488817, 4},
                         {11, 14, 3.606937759374287, 7}, {12, 15, 6.293647591023825, 9}},
                        "single");
                  check(Linkage::complete,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {6, 7, 1.2083045973594573, 2}, {5, 10, 1.4142135623730956, 3},
                         {2, 9, 1.4212670403551897, 3}, {8, 13, 3.4655446902326914, 4},
                         {11, 12, 8.0, 5}, {14, 15, 10.557461816175325, 9}},
                        "complete");
                  check(Linkage::average,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {6, 7, 1.2083045973594573, 2}, {5, 10, 1.3091865101261626, 3},
                         {2, 9, 1.3625537606978597, 3}, {8, 13, 2.9227752792867925, 4},
                         {12, 14, 6.515247642108727, 7}, {11, 15, 8.419421216664926, 9}},
                        "average");
                  check(Linkage::weighted,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {6, 7, 1.2083045973594573, 2}, {5, 10, 1.3091865101261626, 3},
                         {2, 9, 1.3625537606978597, 3}, {8, 13, 2.8521003985872984, 4},
                         {12, 14, 5.861456097907054, 7}, {11, 15, 8.112231154551182, 9}},
                        "weighted");
                  check(Linkage::centroid,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {5, 10, 1.1884864324004716, 3}, {6, 7, 1.2083045973594573, 2},
                         {2, 9, 1.2649110640673518, 3}, {8, 13, 2.85676584814211, 4},
                         {11, 14, 6.47688732682949, 7}, {12, 15, 7.806466445668419, 9}},
                        "centroid");
                  check(Linkage::median,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {5, 10, 1.1884864324004716, 3}, {6, 7, 1.2083045973594573, 2},
                         {2, 9, 1.2649110640673518, 3}, {8, 13, 2.7802877548915683, 4},
                         {11, 14, 5.820491817707505, 7}, {12, 15, 7.557084838084062, 9}},
                        "median");
                  check(Linkage::ward,
                        {{0, 1, 1.019803902718557, 2}, {3, 4, 1.118033988749895, 2},
                         {6, 7, 1.2083045973594573, 2}, {5, 10, 1.3723459233492605, 3},
                         {2, 9, 1.460593486680443, 3}, {8, 13, 3.4988093212786926, 4},
                         {11, 12, 10.884423120527183, 5}, {14, 15, 14.661245210114695, 9}},
                        "ward");
                  t.with(hierarchical_clustering(x, Linkage::average), "hierarchical_clustering gives a value", [&](const auto& merges) {
                      t.expect(cut_dendrogram(merges, 3) ==
                                   std::vector<std::size_t>{0, 0, 0, 1, 1, 1, 2, 2, 0},
                               "three clusters");
                      t.expect(!cut_dendrogram(merges, 10), "too many");
                  });
              })
        .test("kmeans_mixture_dbscan_silhouette",
              [](TestContext& t) {
                  const auto x = matrix({{0, 0}, {0, 1}, {1, 0}, {1, 1}, {10, 10}, {10, 11},
                                         {11, 10}, {11, 11}});
                  t.with(k_means(x, 2, 5), "k_means gives a value", [&](const auto& k) {
                      // Each square has inertia 4 (1/4 + 1/4) = 2.
                      t.expect(close(k.inertia, 4.0) && k.labels[0] == k.labels[3] &&
                                   k.labels[4] == k.labels[7] && k.labels[0] != k.labels[4],
                               "k-means");
                      t.expect_that(k_means(x, 2, 5), [&](const auto& value) { return value.labels == k.labels; }, "reproducible");
                  });
                  t.expect(!k_means(x, 9, 1), "k too large");
                  t.with(gaussian_mixture(x, 2, 3), "gaussian_mixture gives a value", [&](const auto& g) {
                      // Two well separated squares: means at the centres, variance 1/4.
                      const std::size_t low = g.means.at(0, 0) < g.means.at(1, 0) ? 0 : 1;
                      t.expect(close(g.means.at(low, 0), 0.5) && close(g.weights[low], 0.5) &&
                                   close(g.covariances[low].at(0, 0), 0.25) &&
                                   std::abs(g.covariances[low].at(0, 1)) < 1e-9,
                               "mixture");
                      // 8 [log(1/2) - log(2 pi) - log(1/4) - 1]
                      const double ll = 8.0 * (std::log(2.0) - std::log(2.0 * std::numbers::pi) - 1.0);
                      t.expect(close(g.log_likelihood, ll) && close(g.bic, -2 * ll + 11 * std::log(8.0)),
                               "likelihood");
                  });
                  const auto labels = dbscan(
                      matrix({{0, 0}, {0, 1}, {1, 0}, {5, 5}, {5, 6}, {6, 5}, {20, 20}}), 1.5, 3);
                  t.expect(labels == std::vector<int>{0, 0, 0, 1, 1, 1, -1}, "dbscan");
                  const auto s = silhouette(matrix({{0}, {1}, {4}, {5}, {100}}),
                                            std::vector<int>{0, 0, 1, 1, -1});
                  // a = 1; b = 4.5 for the outer points and 3.5 for the inner ones.
                  t.expect(s && close(s->values[0], 3.5 / 4.5) && close(s->values[1], 2.5 / 3.5) &&
                               close(s->mean, (3.5 / 4.5 + 2.5 / 3.5) / 2),
                           "silhouette");
              })
        .test("classical_scaling",
              [](TestContext& t) {
                  // A 3 by 4 rectangle is recovered exactly.
                  const auto d = matrix(
                      {{0, 3, 5, 4}, {3, 0, 4, 5}, {5, 4, 0, 3}, {4, 5, 3, 0}});
                  t.with(classical_scaling(d, 2), "classical_scaling gives a value", [&](const auto& s) {
                      t.expect(close(s.eigenvalues[0], 16.0) && close(s.eigenvalues[1], 9.0) &&
                                   s.stress < 1e-12,
                               "rectangle");
                  });
                  t.expect(!classical_scaling(d, 3), "no third dimension");
                  t.expect(!classical_scaling(matrix({{0, 1}, {2, 0}}), 1), "not symmetric");
              })
        .run();
}
