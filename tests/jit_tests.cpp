// Tests for nimblecas.jit: Flat Polish Notation bytecode compiler & evaluator.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.jit;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::MathError;
using nimblecas::jit::FlatPolishProgram;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

auto main() -> int {
    return TestSuite("nimblecas.jit")
        .test("compile_and_eval_multivariate_expr",
              [](TestContext& t) {
                  const Expr x = Expr::symbol("x");
                  const Expr y = Expr::symbol("y");
                  // f(x, y) = sin(x) + x^2 * y - 1
                  const Expr f = Expr::sum({
                      Expr::apply("sin", {x}),
                      Expr::product({Expr::power(x, Expr::integer(2)), y}),
                      Expr::integer(-1),
                  });
                  const std::array<std::string_view, 2> vars{"x", "y"};
                  auto prog = FlatPolishProgram::compile(f, vars);
                  t.expect(prog.has_value(), "compile succeeds");
                  if (!prog) return;

                  const std::array<double, 2> pt{1.0, 2.5};
                  auto val = prog->eval(pt);
                  const double expected = std::sin(1.0) + 1.0 * 2.5 - 1.0;
                  t.expect(val.has_value() && std::abs(*val - expected) < 1e-12,
                           "eval matches sin(1) + 2.5 - 1");

                  const std::vector<double> cx{0.0, 1.0, 2.0};
                  const std::vector<double> cy{3.0, 2.5, -1.0};
                  const std::array<std::span<const double>, 2> cols{cx, cy};
                  auto batch = prog->eval_batch(cols);
                  t.expect(batch.has_value() && batch->size() == 3, "eval_batch size == 3");
                  if (batch) {
                      t.expect(std::abs((*batch)[0] - (-1.0)) < 1e-12, "batch[0] == -1");
                      t.expect(std::abs((*batch)[1] - expected) < 1e-12, "batch[1] matches");
                  }
              })
        .test("domain_and_unbound_errors",
              [](TestContext& t) {
                  const Expr x = Expr::symbol("x");
                  const std::array<std::string_view, 1> vars{"x"};
                  auto prog = FlatPolishProgram::compile(Expr::apply("sqrt", {x}), vars);
                  t.expect(prog.has_value(), "sqrt compiles");
                  if (prog) {
                      const std::array<double, 1> neg{-1.0};
                      auto bad = prog->eval(neg);
                      t.expect(!bad.has_value() && bad == std::unexpected(MathError::domain_error),
                               "sqrt(-1) -> domain_error");
                  }
                  const std::array<std::string_view, 0> empty_vars{};
                  auto unbound = FlatPolishProgram::compile(x, empty_vars);
                  t.expect(!unbound.has_value() && unbound == std::unexpected(MathError::domain_error),
                           "unbound symbol -> domain_error");
              })
        .test("partitioned_batch_and_gpu_code_emission",
              [](TestContext& t) {
                  const Expr x = Expr::symbol("x");
                  const Expr y = Expr::symbol("y");
                  const Expr f = Expr::sum({Expr::apply("cos", {x}), Expr::product({x, y})});
                  const std::array<std::string_view, 2> vars{"x", "y"};
                  t.with(FlatPolishProgram::compile(f, vars), "compile gives a value", [&](auto prog) {
                      std::vector<double> cx(64);
                      std::vector<double> cy(64);
                      for (std::size_t i = 0; i < 64; ++i) {
                          cx[i] = 0.1 * static_cast<double>(i);
                          cy[i] = -0.25 * static_cast<double>(i);
                      }
                      const std::array<std::span<const double>, 2> cols{cx, cy};
                      t.with(zip_results(prog.eval_batch(cols), prog.eval_batch_partitioned(cols, 4)), "eval_batch and eval_batch_partitioned give values", [&](auto made) {
                          auto& [ref, part] = made;
                          t.expect(ref == part, "partitioned batch is bit-identical to serial eval_batch");
                      });

                      auto cuda = prog.to_cuda_source("eval_f");
                      t.expect(cuda.has_value() &&
                                   cuda->find("__global__ void eval_f") != std::string::npos &&
                                   cuda->find("cos(") != std::string::npos,
                               "emits CUDA kernel source");
                      auto triton = prog.to_triton_source("eval_f_triton");
                      t.expect(triton.has_value() &&
                                   triton->find("@triton.jit") != std::string::npos &&
                                   triton->find("libdevice.cos(") != std::string::npos,
                               "emits Triton kernel source");
                  });
              })
        .test("kernel_names_and_stack",
              [](TestContext& t) {
                  const std::array<std::string_view, 1> vars{"x"};
                  // Each power keeps its base waiting for the exponent.
                  Expr deep = Expr::symbol("x");
                  for (int i = 0; i < 100; ++i) {
                      deep = Expr::power(Expr::real(1.25), Expr::apply("sin", {deep}));
                  }
                  const auto prog = FlatPolishProgram::compile(deep, vars);
                  t.expect(prog.has_value(), "compiles");
                  if (!prog) return;
                  const auto source = prog->to_cuda_source();
                  t.expect(source && source->contains("double sp[101];"), "a stack for 101 operands");
                  for (const std::string_view bad : {"", "2f", "f g", "f();", "while", "lambda", "main", "tl", "f__g", "_F"}) {
                      t.expect(prog->to_cuda_source(bad) == std::unexpected(MathError::domain_error) &&
                                   prog->to_triton_source(bad) == std::unexpected(MathError::domain_error),
                               "no name for a kernel");
                  }
                  t.expect(prog->to_cuda_source("f_2") && prog->to_triton_source("_f"), "good names");
              })
        .test("constants_that_are_not_finite",
              [](TestContext& t) {
                  const std::array<std::string_view, 0> none{};
                  const double inf = std::numeric_limits<double>::infinity();
                  t.expect(!FlatPolishProgram::compile(Expr::apply("exp", {Expr::real(-inf)}), none), "refused");
              })
        .test("more_workers_than_threads",
              [](TestContext& t) {
                  const std::array<std::string_view, 1> vars{"x"};
                  const auto prog = FlatPolishProgram::compile(Expr::apply("sqrt", {Expr::symbol("x")}), vars);
                  t.expect(prog.has_value(), "compiles");
                  if (!prog) return;
                  const auto x = std::views::iota(0, 200'000) |
                                 std::views::transform([](int i) { return static_cast<double>(i); }) |
                                 std::ranges::to<std::vector>();
                  const std::array<std::span<const double>, 1> columns{x};
                  t.expect(prog->eval_batch_partitioned(columns, x.size()) == prog->eval_batch(columns), "the same values");
              })
        .run();
}
