# `nimblecas.plugin` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/plugin/plugin.cppm` · Tests: `tests/plugin_tests.cpp`, `tests/port_linear_solver_tests.cpp`

Thread-safe Dependency Injection (DI) container and dynamic shared-library plugin loader
for NimbleCAS. Decouples modules behind typed C++23 interfaces (`IPlugin`) and dynamically
linked shared libraries (`-DNIMBLECAS_SHARED_PLUGINS=ON`, default `ON` on Linux/macOS).
`nimblecas.plugin` itself is a shared library in every build, also where the other modules are
static, because a program and its plugins must see the same list of announcements.

```cpp
import nimblecas.plugin;
```

Depends on [`core`](core.md).

## API

| Symbol | Role |
| :--- | :--- |
| `IPlugin` | Base interface for DI-managed plugin services (`info() -> PluginInfo`). |
| `PluginRegistry` | Thread-safe DI container (`register_instance`, `register_factory`, `resolve`, `resolve_as<T>`, `load_plugin`, `contains`, `list_keys`, `clear`). |
| `PluginRegistration` | Announces a service. A plugin library has one at namespace scope for each service. Its constructor runs while the system loads the library. In a program, or in a library that is linked, it registers the service in the global registry before `main`. |
| `PluginRegistration::Announcement` | The key and factory of one registration. |
| `PluginFactory` | `std::function<Result<std::shared_ptr<IPlugin>>()>`: makes a service on the first request for it. Must not use the registry. |
| `DynamicPlugin` | RAII handle for a loaded `.so`/`.dylib`/`.dll` plugin. Withdraws its services and unloads the library when destroyed. |
| `global_plugin_registry()` | The `PluginRegistry` of the process, which `service` uses. |
| `service<Port>()` | The implementation of a port: the one registered under `Port::kKey`, otherwise the one of NimbleCAS, whose library is loaded on the first request. |
| `provide_service(key, library)` | Makes sure that the global registry has the key: loads the plugin library of this name unless the key is there. |
| `ServicePort` | The concept of a port for `service`: it derives from `IPlugin` and has the constants `kKey` and `kLibrary`. |

## Using a service

A module that needs an implementation imports its port and asks for the service. It compiles against the port alone, so
a change of the implementation, also of its interface, does not compile it again.

```cpp
import nimblecas.plugin;
import nimblecas.port.linear_solver;

using nimblecas::ports::ILinearSolver;
const auto x = nimblecas::service<ILinearSolver>().and_then(
    [&](const std::shared_ptr<ILinearSolver>& linear) { return linear->solve(a, b); });
```

- Ask once per task and keep the pointer. A request takes about 0.1 microseconds.
- To use another implementation, register it under the key of the port: `global_plugin_registry().register_instance(...)`.
  Later requests get it.
- The library is searched for in the folder that the environment variable `NIMBLECAS_PLUGIN_DIR` names, then in the
  folder `plugins` beside the library of `nimblecas.plugin`, on Windows beside the program. A program that is
  installed elsewhere has to take these files along. Without them the result is `not_implemented`.
- In CMake, `nimblecas_use_service(<target> <port target> <plugin target>)` links the port and builds the plugin with
  the target.

## Plugin registration and lifetime

A plugin announces its services by holding a `PluginRegistration` for each at namespace scope:

```cpp
class MyPlugin final : public nimblecas::IPlugin {
public:
    [[nodiscard]] auto info() const -> nimblecas::PluginInfo override {
        return nimblecas::PluginInfo{.name = "my.service", .version = "1.0.0"};
    }
};

const nimblecas::PluginRegistration registration{
    "my.service", std::in_place_type<MyPlugin>};
```

`PluginRegistration` has two constructors: one takes a key and a `PluginFactory`, and one (shown above) takes a key and `std::in_place_type<T>` to register a default-constructed T.

`DynamicPlugin::load(path, registry)` loads the library and registers every service it announced. It returns `domain_error` for an empty path, an announcement with an empty key, or an announcement with no factory. It returns `not_implemented` when the library cannot be loaded or announces no services. A library that is already in memory can be loaded again, into the same or another registry.

When a `DynamicPlugin` is destroyed it withdraws its own services from the registry and unloads the library. A service registered later under the same key stays. Loading and unloading from several threads is allowed. A key registered again replaces the earlier entry.

`PluginRegistry::clear` destroys the services first, then unloads the libraries. A library stays in memory while a service resolved from the registry is still held.

| Name | Meaning |
| :--- | :--- |
| `DynamicPlugin::path()` | The path the library was loaded from. |
| `DynamicPlugin::is_loaded()` | True while the handle holds an open library. |
| `PluginRegistry::unregister(key)` | Removes the service registered under `key`. |

`DynamicPlugin` is move-only.

## Thin DI Ports & Decoupled Plugins

Following the `sensen` port-interface / shared-plugin decoupling pattern (`cmake/NimblecasPlugin.cmake`):

- **`nimblecas_add_port(<target> SOURCES ... [ALLOWED_IMPORTS ...])`**: defines a thin C++23 port interface module (`src/ports/*.cppm`) and enforces configure-time import hygiene (`nimblecas_check_port_imports`) so ports may only import `std`, `nimblecas.core`, `nimblecas.plugin`, and explicitly allowlisted leaf value-type modules. Heavy/unstable hubs are rejected at configure time, preventing cascading rebuilds.
- **`nimblecas_add_plugin(<target> SOURCES ... LIBS ...)`**: builds a `SHARED` plugin library (`.so`/`.dylib` under `build/plugins/`, `.dll` beside the programs) that links the heavy implementation, implements the thin port interface, and announces its services with static `PluginRegistration` objects.

| Port Module | Source | Key Interface | Plugin Implementation |
| :--- | :--- | :--- | :--- |
| `nimblecas.port.special` | `src/ports/port_special.cppm` | `ISpecialEvalPlugin` | `src/plugins/special_plugin.cpp` (`nimblecas_special_plugin`) |
| `nimblecas.port.sde` | `src/ports/port_sde.cppm` | `ISdePlugin` | `src/plugins/sde_plugin.cpp` (`nimblecas_sde_plugin`) |
| `nimblecas.port.distributed` | `src/ports/port_distributed.cppm` | `IDistributedExecutorPlugin` | — (interface for distributed backends) |
| `nimblecas.port.dsp` | `src/ports/port_dsp.cppm` | `IDspPlugin` | `src/plugins/dsp_plugin.cpp` (`nimblecas_dsp_plugin`) |
| `nimblecas.port.kalman` | `src/ports/port_kalman.cppm` | `IKalmanPlugin` | `src/plugins/kalman_plugin.cpp` (`nimblecas_kalman_plugin`) |
| `nimblecas.port.mvpoly` | `src/ports/port_mvpoly.cppm` | `IMvPolyPlugin` | `src/plugins/mvpoly_plugin.cpp` (`nimblecas_mvpoly_plugin`) |
| `nimblecas.port.sched` | `src/ports/port_sched.cppm` | `ISchedulerPlugin` | `src/plugins/sched_plugin.cpp` (`nimblecas_sched_plugin`) |
| `nimblecas.port.linear_solver` | `src/ports/port_linear_solver.cppm` | `ILinearSolver` | `src/plugins/linear_solver_plugin.cpp` (`nimblecas_linear_solver_plugin`) |

Each port's virtual functions, as declared in its `src/ports/port_*.cppm`:

| Port interface | Virtual functions |
| :--- | :--- |
| `ISpecialEvalPlugin` | `supports`, `eval_unary`, `eval_binary`, `eval_lambert_w`, `eval_dawson`, `eval_erfi`, `eval_dilog` |
| `ISdePlugin` | `supported_schemes`, `simulate_gbm_terminal`, `simulate_ou_terminal` |
| `IDistributedExecutorPlugin` | `backend_name`, `is_available`, `submit_batch` |
| `IDspPlugin` | `design_fir_lowpass`, `filter_fir`, `butterworth_dc_nyquist_mag` |
| `IKalmanPlugin` | `scalar_predict_update` |
| `IMvPolyPlugin` | `eval_binomial_square` |
| `ISchedulerPlugin` | `select_device` |
| `ILinearSolver` | `solve` |

`nlsolve`, `optimize`, `portfolio`, `pdenum`, `spectral`, `yieldcurve`, `compsense` and `riskextra` solve their linear systems
through `nimblecas.port.linear_solver`.

## Port data types

The ports pass these plain structs. Each is declared in its port module.

| Struct | Module | Fields |
| :--- | :--- | :--- |
| `DistributedTaskSpec` | `src/ports/port_distributed.cppm` | `id`, `kind`, `payload` (all `string`), `dependencies` (`vector<string>`). |
| `DistributedTaskOutput` | `src/ports/port_distributed.cppm` | `id` (`string`), `succeeded` (`bool`, default false), `result_payload` and `error_message` (`string`). |
| `LinearSolution` | `src/ports/port_linear_solver.cppm` | `x`, and `smallest_pivot` relative to the largest entry of its row. `unless_singular()` gives `x`, or `domain_error` when that pivot is at most 8 n times the machine epsilon. A singular matrix that is also close to losing a second rank can pass. |
| `SdeSimSummary` | `src/ports/port_sde.cppm` | `mean_terminal` and `variance_terminal` (`double`, default 0.0), `paths_completed` (`size_t`), `terminal_samples` (`vector<double>`). |

`IDistributedExecutorPlugin::submit_batch(tasks)` takes a `vector<DistributedTaskSpec>` and returns `Result<vector<DistributedTaskOutput>>`. `ISdePlugin::simulate_gbm_terminal` returns `Result<SdeSimSummary>`.

## Error model

| Condition | Error |
| :--- | :--- |
| Empty key, empty path on load, null instance/factory, or type mismatch on `resolve_as<T>` | `MathError::domain_error` |
| Unregistered key, library cannot be loaded, or library announces no services | `MathError::not_implemented` |

## See also

- [Documentation hub](../Index.md)
