// Tests for nimblecas.plugin: DI container, lazy factories, typed resolution, and
// runtime dynamic shared-library loading.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.plugin;
import nimblecas.port.special;
import nimblecas.port.sde;
import nimblecas.port.distributed;
import nimblecas.port.dsp;
import nimblecas.port.kalman;
import nimblecas.port.mvpoly;
import nimblecas.port.sched;
import nimblecas.testing;

using nimblecas::DynamicPlugin;
using nimblecas::IPlugin;
using nimblecas::MathError;
using nimblecas::PluginInfo;
using nimblecas::PluginRegistry;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

class DummyPlugin final : public IPlugin {
public:
    explicit DummyPlugin(std::string name, int tag)
        : name_(std::move(name)), tag_(tag) {}

    [[nodiscard]] auto info() const -> PluginInfo override {
        return PluginInfo{.name = name_, .version = "1.0.0", .capabilities = {"test"}};
    }

    [[nodiscard]] auto tag() const noexcept -> int { return tag_; }

private:
    std::string name_;
    int tag_;
};

class OtherPlugin final : public IPlugin {
public:
    [[nodiscard]] auto info() const -> PluginInfo override {
        return PluginInfo{.name = "other", .version = "1.0.0", .capabilities = {}};
    }
};

// The smallest executor that honours the distributed port: it reverses each payload, and a task
// runs only after every task it depends on.
class ReversingExecutor final : public nimblecas::ports::IDistributedExecutorPlugin {
public:
    [[nodiscard]] auto info() const -> PluginInfo override {
        return PluginInfo{.name = "reversing", .version = "1.0.0", .capabilities = {}};
    }
    [[nodiscard]] auto backend_name() const -> std::string_view override { return "in-process"; }
    [[nodiscard]] auto is_available() const -> bool override { return true; }
    [[nodiscard]] auto submit_batch(
        const std::vector<nimblecas::ports::DistributedTaskSpec>& tasks) const
        -> nimblecas::Result<std::vector<nimblecas::ports::DistributedTaskOutput>> override {
        std::set<std::string> done;
        std::vector<nimblecas::ports::DistributedTaskOutput> out;
        for (const auto& task : tasks) {
            if (!std::ranges::all_of(task.dependencies,
                                     [&](const auto& id) { return done.contains(id); })) {
                return nimblecas::make_error<std::vector<nimblecas::ports::DistributedTaskOutput>>(
                    MathError::domain_error);
            }
            done.insert(task.id);
            out.push_back({.id = task.id,
                           .succeeded = true,
                           .result_payload = {task.payload.rbegin(), task.payload.rend()},
                           .error_message = {}});
        }
        return out;
    }
};

auto distributed_port_resolves_and_runs(TestContext& t) -> void {
    PluginRegistry reg;
    const std::string key{nimblecas::ports::kDistributedPluginKey};
    t.expect(reg.register_instance(key, std::make_shared<ReversingExecutor>()).has_value(),
             "the executor registers under the port's key");
    const auto executor = reg.resolve_as<nimblecas::ports::IDistributedExecutorPlugin>(key);
    t.expect(executor.has_value(), "it resolves through the port");
    if (!executor) {
        return;
    }
    t.expect((*executor)->is_available() && (*executor)->backend_name() == "in-process",
             "its properties are visible through the port");
    const auto out = (*executor)->submit_batch({{.id = "a", .kind = "k", .payload = "abc", .dependencies = {}},
                                                {.id = "b", .kind = "k", .payload = "xy", .dependencies = {"a"}}});
    t.expect(out && out->size() == 2 && out->front().result_payload == "cba" &&
                 out->back().result_payload == "yx" && out->back().succeeded,
             "a batch comes back in order");
    const auto bad = (*executor)->submit_batch({{.id = "b", .kind = "k", .payload = "", .dependencies = {"a"}}});
    t.expect(!bad && bad == std::unexpected(MathError::domain_error), "an error crosses the port");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.plugin")
        .test("distributed_port_resolves_and_runs", distributed_port_resolves_and_runs)
        .test("di_register_and_resolve_instance",
              [](TestContext& t) {
                  PluginRegistry reg;
                  auto ok = reg.register_instance("dummy", std::make_shared<DummyPlugin>("dummy", 42));
                  t.expect(ok.has_value(), "register_instance succeeds");

                  auto res = reg.resolve_as<DummyPlugin>("dummy");
                  t.expect(res.has_value(), "resolve_as<DummyPlugin> succeeds");
                  if (res) {
                      t.expect_eq((*res)->tag(), 42, "resolved tag == 42");
                      t.expect((*res)->info().name == "dummy", "info().name == dummy");
                  }

                  auto wrong_type = reg.resolve_as<OtherPlugin>("dummy");
                  t.expect(!wrong_type.has_value() && wrong_type == std::unexpected(MathError::domain_error),
                           "resolve_as wrong type -> domain_error");

                  auto missing = reg.resolve("nonexistent");
                  t.expect(!missing.has_value() && missing == std::unexpected(MathError::not_implemented),
                           "resolve missing -> not_implemented");
              })
        .test("di_lazy_factory_invoked_once",
              [](TestContext& t) {
                  PluginRegistry reg;
                  int calls = 0;
                  auto ok = reg.register_factory("lazy", [&]() -> nimblecas::Result<std::shared_ptr<IPlugin>> {
                      ++calls;
                      return std::static_pointer_cast<IPlugin>(
                          std::make_shared<DummyPlugin>("lazy", 99));
                  });
                  t.expect(ok.has_value(), "register_factory succeeds");
                  t.expect_eq(calls, 0, "factory not invoked before resolve");

                  auto r1 = reg.resolve_as<DummyPlugin>("lazy");
                  auto r2 = reg.resolve_as<DummyPlugin>("lazy");
                  t.expect(r1.has_value() && r2.has_value(), "both resolves succeed");
                  t.expect_eq(calls, 1, "factory invoked exactly once and cached");
              })
        .test("dynamic_shared_library_plugin_loads_and_registers",
              [](TestContext& t) {
                  PluginRegistry reg;
                  auto loaded = reg.load_plugin(NIMBLECAS_SAMPLE_PLUGIN_PATH);
                  t.expect(loaded.has_value(), "PluginRegistry::load_plugin succeeds on sample shared plugin");
                  if (loaded) {
                      auto p = reg.resolve("sample.math");
                      t.expect(p.has_value(), "dynamically registered sample.math resolves");
                      if (p) {
                          t.expect((*p)->info().version == "2.1.0", "version == 2.1.0");
                      }
                  }

                  auto bad = reg.load_plugin("/nonexistent/libmissing_plugin.so");
                  t.expect(!bad.has_value() && bad == std::unexpected(MathError::not_implemented),
                           "missing library -> not_implemented");
              })
        .test("special_plugin_via_thin_port",
              [](TestContext& t) {
                  PluginRegistry reg;
                  auto loaded = reg.load_plugin(NIMBLECAS_SPECIAL_PLUGIN_PATH);
                  t.expect(loaded.has_value(), "load_plugin succeeds on nimblecas_special_plugin");
                  if (!loaded) return;

                  auto svc = reg.resolve_as<nimblecas::ports::ISpecialEvalPlugin>(
                      nimblecas::ports::kSpecialPluginKey);
                  t.expect(svc.has_value(), "resolve_as<ISpecialEvalPlugin> succeeds");
                  if (!svc) return;

                  auto w = (*svc)->eval_lambert_w(0, std::numbers::e);
                  t.expect(w.has_value() && std::abs(*w - 1.0) < 1e-12,
                           "lambert_w(0, e) == 1 via DI port");

                  const double dilog_half_expected =
                      (std::numbers::pi * std::numbers::pi) / 12.0 -
                      0.5 * std::numbers::ln2 * std::numbers::ln2;
                  auto d = (*svc)->eval_dilog(0.5);
                  t.expect(d.has_value() && std::abs(*d - dilog_half_expected) < 1e-12,
                           "dilog(0.5) == pi^2/12 - 0.5*ln(2)^2 via DI port");

                  auto daw = (*svc)->eval_dawson(0.0);
                  t.expect(daw.has_value() && *daw == 0.0, "dawson(0) == 0 via DI port");

                  auto unk = (*svc)->eval_unary("not_a_real_fn", 1.0);
                  t.expect(!unk.has_value() && unk == std::unexpected(MathError::not_implemented),
                           "unknown special fn -> not_implemented");
              })
        .test("sde_plugin_via_thin_port",
              [](TestContext& t) {
                  PluginRegistry reg;
                  auto loaded = reg.load_plugin(NIMBLECAS_SDE_PLUGIN_PATH);
                  t.expect(loaded.has_value(), "load_plugin succeeds on nimblecas_sde_plugin");
                  if (!loaded) return;

                  auto svc = reg.resolve_as<nimblecas::ports::ISdePlugin>(
                      nimblecas::ports::kSdePluginKey);
                  t.expect(svc.has_value(), "resolve_as<ISdePlugin> succeeds");
                  if (!svc) return;

                  auto gbm1 = (*svc)->simulate_gbm_terminal(100.0, 0.05, 0.2, 1.0, 16, 64, 12345ULL);
                  auto gbm2 = (*svc)->simulate_gbm_terminal(100.0, 0.05, 0.2, 1.0, 16, 64, 12345ULL);
                  t.expect(gbm1.has_value() && gbm2.has_value(), "GBM simulation succeeds via DI port");
                  if (gbm1 && gbm2) {
                      t.expect_eq(gbm1->paths_completed, std::size_t{64}, "64 GBM paths");
                      t.expect(gbm1->mean_terminal == gbm2->mean_terminal, "seeded GBM is deterministic");
                      t.expect(gbm1->variance_terminal > 0.0, "GBM variance > 0");
                  }

                  auto ou = (*svc)->simulate_ou_terminal(0.0, 1.5, 1.0, 0.2, 1.0, 16, 32, 777ULL);
                  t.expect(ou.has_value(), "OU simulation succeeds via DI port");
                  if (ou) {
                      t.expect_eq(ou->paths_completed, std::size_t{32}, "32 OU paths");
                  }
              })
        .test("plugin_handle_outlives_registry_and_reloads_safely",
              [](TestContext& t) {
                  std::shared_ptr<nimblecas::ports::ISpecialEvalPlugin> held;
                  {
                      PluginRegistry reg;
                      auto loaded = reg.load_plugin(NIMBLECAS_SPECIAL_PLUGIN_PATH);
                      t.expect(loaded.has_value(), "load_plugin succeeds");
                      if (!loaded) return;
                      auto svc = reg.resolve_as<nimblecas::ports::ISpecialEvalPlugin>(
                          nimblecas::ports::kSpecialPluginKey);
                      t.expect(svc.has_value(), "resolve_as succeeds");
                      if (!svc) return;
                      held = *svc;
                      reg.clear();
                  }
                  // Registry is cleared & destroyed; `held` must keep the DLL alive cleanly.
                  auto w = held->eval_lambert_w(0, std::numbers::e);
                  t.expect(w.has_value() && std::abs(*w - 1.0) < 1e-12,
                           "held plugin still valid after registry destruction");
                  held.reset();

                  // Reload and unload multiple times.
                  for (int i = 0; i < 3; ++i) {
                      PluginRegistry reg;
                      auto loaded = reg.load_plugin(NIMBLECAS_SPECIAL_PLUGIN_PATH);
                      t.expect(loaded.has_value(), "reload iteration succeeds");
                  }

                  // Direct DynamicPlugin RAII: destroying DynamicPlugin forces cleanup of its
                  // registered entries in `reg` before FreeLibrary/dlclose runs.
                  PluginRegistry reg;
                  {
                      auto dyn = DynamicPlugin::load(NIMBLECAS_SAMPLE_PLUGIN_PATH, reg);
                      t.expect(dyn.has_value() && reg.contains("sample.math"),
                               "DynamicPlugin::load registers sample.math");
                  }
                  t.expect(!reg.contains("sample.math"),
                           "~DynamicPlugin unregisters its entries before unloading library");
              })
        .test("a_library_in_memory_is_loaded_again",
              [](TestContext& t) {
                  PluginRegistry first;
                  PluginRegistry second;
                  t.expect(first.load_plugin(NIMBLECAS_SAMPLE_PLUGIN_PATH).has_value(), "first");
                  // Its constructors do not run a second time.
                  t.expect(second.load_plugin(NIMBLECAS_SAMPLE_PLUGIN_PATH).has_value(), "second");
                  t.expect(second.resolve("sample.math").has_value(), "the service is there");
                  first.clear();
                  t.expect(second.resolve("sample.math").has_value(), "and stays");
              })
        .test("a_replaced_service_survives_the_unloading_of_the_earlier_one",
              [](TestContext& t) {
                  PluginRegistry reg;
                  {
                      const auto plugin = DynamicPlugin::load(NIMBLECAS_SAMPLE_PLUGIN_PATH, reg);
                      t.expect(plugin.has_value(), "loaded");
                      t.expect(reg.register_instance("sample.math", std::make_shared<DummyPlugin>("own", 1)).has_value(),
                               "replaced");
                  }
                  t.expect(reg.resolve_as<DummyPlugin>("sample.math").has_value(), "still the replacement");
              })
        .test("a_library_without_services_is_refused",
              [](TestContext& t) {
                  PluginRegistry reg;
                  t.expect(reg.load_plugin(NIMBLECAS_LIBRARY_WITHOUT_SERVICES) == std::unexpected(MathError::not_implemented),
                           "not_implemented");
                  t.expect(reg.list_keys().empty(), "nothing registered");
                  const nimblecas::PluginRegistration stray{"stray", std::in_place_type<OtherPlugin>};
                  t.expect(!reg.contains("stray"), "a registration outside a load has no effect");
              })
        .test("many_threads_load_and_unload_one_library",
              [](TestContext& t) {
                  std::atomic<int> bad{0};
                  {
                      std::vector<std::jthread> threads;
                      for (int i = 0; i < 8; ++i) {
                          threads.emplace_back([&bad] {
                              for (int round = 0; round < 50; ++round) {
                                  PluginRegistry reg;
                                  if (!reg.load_plugin(NIMBLECAS_SAMPLE_PLUGIN_PATH) || !reg.resolve("sample.math")) {
                                      ++bad;
                                  }
                              }
                          });
                      }
                  }
                  t.expect_eq(bad.load(), 0, "every load finds the service");
              })
        .test("dsp_kalman_mvpoly_plugins_via_thin_ports",
              [](TestContext& t) {
                  PluginRegistry reg;
                  t.expect(reg.load_plugin(NIMBLECAS_DSP_PLUGIN_PATH).has_value(),
                           "load_plugin succeeds on nimblecas_dsp_plugin");
                  t.expect(reg.load_plugin(NIMBLECAS_KALMAN_PLUGIN_PATH).has_value(),
                           "load_plugin succeeds on nimblecas_kalman_plugin");
                  t.expect(reg.load_plugin(NIMBLECAS_MVPOLY_PLUGIN_PATH).has_value(),
                           "load_plugin succeeds on nimblecas_mvpoly_plugin");

                  auto dsp = reg.resolve_as<nimblecas::ports::IDspPlugin>(
                      nimblecas::ports::kDspPluginKey);
                  t.expect(dsp.has_value(), "resolve IDspPlugin succeeds");
                  if (dsp) {
                      auto bw = (*dsp)->butterworth_dc_nyquist_mag(4, 0.5);
                      t.expect(bw.has_value() && std::abs(bw->first - 1.0) < 1e-12 &&
                                   bw->second < 1e-4,
                               "Butterworth DC=1 & Nyquist attenuated via DI port");
                  }

                  auto kf = reg.resolve_as<nimblecas::ports::IKalmanPlugin>(
                      nimblecas::ports::kKalmanPluginKey);
                  t.expect(kf.has_value(), "resolve IKalmanPlugin succeeds");
                  if (kf) {
                      auto res = (*kf)->scalar_predict_update(0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 2.0);
                      t.expect(res.has_value() && std::abs(res->first - 1.0) < 1e-12 &&
                                   std::abs(res->second - 0.5) < 1e-12,
                               "scalar Kalman predict/update exact via DI port");
                  }

                  auto mv = reg.resolve_as<nimblecas::ports::IMvPolyPlugin>(
                      nimblecas::ports::kMvPolyPluginKey);
                  t.expect(mv.has_value(), "resolve IMvPolyPlugin succeeds");
                  if (mv) {
                      auto sq = (*mv)->eval_binomial_square(3, 4);
                      t.expect(sq.has_value() && *sq == 49, "(3+4)^2 == 49 via DI port");
                  }

                  t.expect(reg.load_plugin(NIMBLECAS_SCHED_PLUGIN_PATH).has_value(),
                           "load_plugin succeeds on nimblecas_sched_plugin");
                  auto sch = reg.resolve_as<nimblecas::ports::ISchedulerPlugin>(
                      nimblecas::ports::kSchedPluginKey);
                  t.expect(sch.has_value(), "resolve ISchedulerPlugin succeeds");
                  if (sch) {
                      auto dev = (*sch)->select_device(50, 20, 30);
                      t.expect(dev.has_value() && *dev == 1,
                               "SMT hetero selector picks GPU (1) via DI port");
                  }
              })
        .run();
}
