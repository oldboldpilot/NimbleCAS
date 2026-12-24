// Tests for the modules that read arguments from text: function_arguments, space_arguments, color_arguments and so on. What each gives is
// known from the text itself.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.charts;
import nimblecas.finance;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.linear_systems;
import nimblecas.polyhedra;
import nimblecas.root_sums;
import nimblecas.space_plot;
import nimblecas.statbase;
import nimblecas.tensor_algebra;
import nimblecas.units;
import nimblecas.function_arguments;
import nimblecas.space_arguments;
import nimblecas.color_arguments;
import nimblecas.chart_arguments;
import nimblecas.graph_arguments;
import nimblecas.unit_arguments;
import nimblecas.matrix_arguments;
import nimblecas.system_arguments;
import nimblecas.date_arguments;
import nimblecas.tensor_arguments;
import nimblecas.root_arguments;
import nimblecas.solid_arguments;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto value_of(std::string_view text) -> Value { return Library{}.evaluate(text).value_or(Value{}); }

template <class T>
auto reads(std::string_view text) -> std::optional<T> { return Conversion<T>::from(value_of(text)); }

// Whether the text is read, and the predicate holds for what it gives.
template <class T>
auto gives(TestContext& t, std::string_view text, const std::function<bool(const T&)>& predicate) -> void {
    const auto read = reads<T>(text);
    t.expect(read && predicate(*read), std::string{text});
}
template <class T>
auto refuses(TestContext& t, std::string_view text) -> void { t.expect(!reads<T>(text), std::format("{} is refused", text)); }

auto functions(TestContext& t) -> void {
    using Plane = std::function<double(double, double)>;
    gives<std::function<double(double)>>(t, "q^2 + 1", [](const auto& f) { return f(3.0) == 10.0; });
    gives<std::function<double(double)>>(t, "1/q", [](const auto& f) { return std::isnan(f(0.0)) && f(4.0) == 0.25; });
    refuses<std::function<double(double)>>(t, "p + q");
    gives<Plane>(t, "phi - 2*theta", [](const Plane& f) { return f(1.0, 5.0) == 3.0; });  // theta comes first
    gives<Plane>(t, "{x0: 0, x1: 1, y0: 0, y1: 1, columns: 2, rows: 2, values: [0, 1, 10, 11]}", [](const Plane& f) { return f(0.5, 0.5) == 5.5 && std::isnan(f(2.0, 0.0)); });
    refuses<Plane>(t, "x + v");
    gives<std::function<bool(double, double)>>(t, "\"0 < x < y or y < -1\"", [](const auto& f) { return f(1.0, 2.0) && f(3.0, -2.0) && !f(2.0, 1.0); });
    gives<std::function<bool(std::complex<double>)>>(t, "\"abs(z) <= 1\"", [](const auto& f) { return f({0.0, 1.0}) && !f({1.0, 1.0}); });
    gives<std::function<std::complex<double>(std::complex<double>)>>(t, "i*z", [](const auto& f) { return f({2.0, 3.0}) == std::complex<double>{-3.0, 2.0}; });
    gives<std::function<std::complex<double>(double)>>(t, "3 + i*t", [](const auto& f) { return f(4.0) == std::complex<double>{3.0, 4.0}; });
    t.expect(!point_functions(value_of("x"), 1, 4) && !point_functions(value_of("[x, y]"), 3, 2), "four variables, and a list that is too short");
    t.expect(point_condition(value_of("\"r < 1\""), 1).has_value(), "a condition on one variable");
}
auto figures(TestContext& t) -> void {
    using space_plot::Vec3;
    gives<space_plot::Scalar3>(t, "x + 10*y + 100*z", [](const auto& f) { return f(Vec3{1.0, 2.0, 3.0}) == 321.0; });
    gives<space_plot::VectorField3>(t, "[z, x, y]", [](const auto& f) { return f(Vec3{1.0, 2.0, 3.0}) == Vec3{3.0, 1.0, 2.0}; });
    gives<space_plot::Curve3>(t, "[t, 2, t^2]", [](const auto& f) { return f(3.0) == Vec3{3.0, 2.0, 9.0}; });
    gives<space_plot::Patch3>(t, "[u, v, u*v]", [](const auto& f) { return f(2.0, 5.0) == Vec3{2.0, 5.0, 10.0}; });
    gives<std::function<bool(Vec3)>>(t, "\"x + y < z\"", [](const auto& f) { return f(Vec3{1.0, 1.0, 3.0}) && !f(Vec3{1.0, 1.0, 2.0}); });
    gives<graphics::Color>(t, "\"#0A1b2C\"", [](const auto& c) { return c == graphics::Color{10, 27, 44, 255}; });
    gives<graphics::Color>(t, "[1, 2, 3, 4]", [](const auto& c) { return c == graphics::Color{1, 2, 3, 4}; });
    refuses<graphics::Color>(t, "[1, 2, 300]");
    gives<charts::Interval>(t, "[0, infinity]", [](const auto& i) { return i.low == 0.0 && std::isinf(i.high) && i.with_low && !i.with_high; });
    refuses<charts::Interval>(t, "[0, 1, 2]");
}
auto objects(TestContext& t) -> void {
    gives<Graph>(t, "{edges: [[0, 1], [1, 2, 5]]}", [](const Graph& g) { return g.to_string() == "undirected n=3 {0-1:1, 1-2:5}"; });
    gives<Graph>(t, "[[0, 2], [0, 0]]", [](const Graph& g) { return g.to_string() == "directed n=2 {0-1:2}"; });
    refuses<Graph>(t, "{edges: [[0, 1]], vertices: 1}");
    gives<units::Quantity>(t, "\"3/2 m\"", [](const auto& q) { return q.number.to_string() == "3/2" && q.unit.to_string() == "m"; });
    refuses<units::Unit>(t, "\"no such unit\"");
    gives<RealMatrix>(t, "[[1, 1/2], [0, -3]]", [](const RealMatrix& m) { return m.rows() == 2 && m.at(0, 1) == 0.5 && m.at(1, 1) == -3.0; });
    refuses<RealMatrix>(t, "[[1, 2], [3]]");
    gives<lti::RealMatrix>(t, "[[1, 2]]", [](const auto& m) { return m.rows == 1 && m.cols == 2 && m.at(0, 1) == 2.0; });
    gives<lti::TransferFunction>(t, "(s + 1)/((s - 9/4)*(s + 1))", [](const auto& g) { return g.den.size() == 2 && g.den.at(0) == -2.25 * g.num.at(0); });
    gives<lti::TransferFunction>(t, "{num: [1], den: [2, 1], delay: 1/2}", [](const auto& g) { return g.den == std::vector{2.0, 1.0} && g.delay == 0.5 && g.dt == 0.0; });
    refuses<lti::TransferFunction>(t, "1/(x + 1)");
    gives<finance::Date>(t, "[1900, 1, 1]", [](const auto& d) { return d.serial == 1; });
    refuses<finance::Date>(t, "\"2025-02-29\"");
    gives<Tensor>(t, "{coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}", [](const Tensor& a) { return a.rank() == 2 && a.components().size() == 4 && a.components().back().to_string() == "4"; });
    refuses<Tensor>(t, "{coordinates: [t, x], positions: [up], components: [1, 2, 3]}");
    gives<RootSum>(t, "sqrt(8)", [](const RootSum& r) { return r.multiply(r) == RootSum::from_int(8); });
    refuses<RootSum>(t, "sqrt(-1)");
    gives<geometry::Polyhedron>(t, "octahedron", [](const auto& p) { return p.corners.size() == 6 && p.faces.size() == 8; });
    refuses<geometry::Polyhedron>(t, "{corners: [[0, 0, 0]], faces: [[0, 1, 2]]}");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.*_arguments").test("functions", functions).test("figures", figures).test("objects", objects).run();
}
