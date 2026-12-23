# `nimblecas.plugin` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/plugin/plugin.cppm`

Thread-safe Dependency Injection (DI) container and dynamic shared-library plugin loader
for NimbleCAS. Decouples modules behind typed C++23 interfaces (`IPlugin`) and dynamically
linked shared libraries (`-DNIMBLECAS_SHARED_PLUGINS=ON`, default `ON` on Linux/macOS) so
downstream consumers and tests do not suffer cascading static-library rebuilds.

```cpp
import nimblecas.plugin;
```

Depends on [`core`](core.md).

## API

| Symbol | Role |
| :--- | :--- |
| `IPlugin` | Base interface for DI-managed plugin services (`info() -> PluginInfo`). |
| `PluginRegistry` | Thread-safe DI container (`register_instance`, `register_factory`, `resolve`, `resolve_as<T>`, `load_plugin`, `contains`, `list_keys`, `clear`). |
| `DynamicPlugin` | RAII handle for `.so`/`.dylib`/`.dll` plugins exporting `nimblecas_register_plugin(PluginRegistry&)`. |
| `PluginRegistration` | A constant at namespace scope of a plugin library, one for each service: its key, and how to make it. It announces the service while the system loads the library. |
| `global_plugin_registry()` | Process-wide `PluginRegistry` singleton. |

## Dynamic plugin handle

| Name | Meaning |
| :--- | :--- |
| `DynamicPlugin::load(library_path, registry)` | Opens the library and calls its `nimblecas_register_plugin` entry point with `registry`. Domain error for an empty path. Not implemented when the library cannot be opened or has no entry point. |
| `DynamicPlugin::path()` | The path the library was loaded from. |
| `DynamicPlugin::is_loaded()` | True while the handle holds an open library. |
| `NativeLibraryCloser` | The deleter that closes an OS library handle (`FreeLibrary` on Windows, `dlclose` elsewhere). |
| `NativeLibrary` | The `unique_ptr` type that holds the OS handle. |
| `PluginRegistry::unregister(key)` | Removes the service registered under `key`. |

The handle is move-only. The registry keeps the library open for its own lifetime, so the plugin's code stays valid while its services are registered.

## Thin DI Ports & Decoupled Plugins

Following the `sensen` port-interface / shared-plugin decoupling pattern (`cmake/NimblecasPlugin.cmake`):

- **`nimblecas_add_port(<target> SOURCES ... [ALLOWED_IMPORTS ...])`**: defines a thin C++23 port interface module (`src/ports/*.cppm`) and enforces configure-time import hygiene (`nimblecas_check_port_imports`) so ports may only import `std`, `nimblecas.core`, `nimblecas.plugin`, and explicitly allowlisted leaf value-type modules. Heavy/unstable hubs are rejected at configure time, preventing cascading rebuilds.
- **`nimblecas_add_plugin(<target> SOURCES ... LIBS ...)`**: builds a `SHARED` plugin library (`.so`/`.dylib`/`.dll` under `build/plugins/`) that links the heavy implementation, implements the thin port interface, and exports `nimblecas_register_plugin(PluginRegistry&)`.

| Port Module | Source | Key Interface | Plugin Implementation |
| :--- | :--- | :--- | :--- |
| `nimblecas.port.special` | `src/ports/port_special.cppm` | `ISpecialEvalPlugin` | `src/plugins/special_plugin.cpp` (`nimblecas_special_plugin`) |
| `nimblecas.port.sde` | `src/ports/port_sde.cppm` | `ISdePlugin` | `src/plugins/sde_plugin.cpp` (`nimblecas_sde_plugin`) |
| `nimblecas.port.distributed` | `src/ports/port_distributed.cppm` | `IDistributedExecutorPlugin` | — (interface for distributed backends) |
| `nimblecas.port.dsp` | `src/ports/port_dsp.cppm` | `IDspPlugin` | `src/plugins/dsp_plugin.cpp` (`nimblecas_dsp_plugin`) |
| `nimblecas.port.kalman` | `src/ports/port_kalman.cppm` | `IKalmanPlugin` | `src/plugins/kalman_plugin.cpp` (`nimblecas_kalman_plugin`) |
| `nimblecas.port.mvpoly` | `src/ports/port_mvpoly.cppm` | `IMvPolyPlugin` | `src/plugins/mvpoly_plugin.cpp` (`nimblecas_mvpoly_plugin`) |
| `nimblecas.port.sched` | `src/ports/port_sched.cppm` | `ISchedulerPlugin` | `src/plugins/sched_plugin.cpp` (`nimblecas_sched_plugin`) |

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

## Port data types

The ports pass these plain structs. Each is declared in its port module.

| Struct | Module | Fields |
| :--- | :--- | :--- |
| `DistributedTaskSpec` | `src/ports/port_distributed.cppm` | `id`, `kind`, `payload` (all `string`), `dependencies` (`vector<string>`). |
| `DistributedTaskOutput` | `src/ports/port_distributed.cppm` | `id` (`string`), `succeeded` (`bool`, default false), `result_payload` and `error_message` (`string`). |
| `SdeSimSummary` | `src/ports/port_sde.cppm` | `mean_terminal` and `variance_terminal` (`double`, default 0.0), `paths_completed` (`size_t`), `terminal_samples` (`vector<double>`). |

`IDistributedExecutorPlugin::submit_batch(tasks)` takes a `vector<DistributedTaskSpec>` and returns `Result<vector<DistributedTaskOutput>>`. `ISdePlugin::simulate_gbm_terminal` returns `Result<SdeSimSummary>`.

## Error model

| Condition | Error |
| :--- | :--- |
| Empty key, null instance/factory, or type mismatch on `resolve_as<T>` | `MathError::domain_error` |
| Unregistered key, missing library, or missing `nimblecas_register_plugin` symbol | `MathError::not_implemented` |
| Plugin entrypoint returns non-zero | `MathError::domain_error` |

## See also

- [Documentation hub](../Index.md)
