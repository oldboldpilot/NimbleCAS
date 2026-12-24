// NimbleCAS Dependency Injection (DI) & Dynamic Plugin Registry.
// @author Olumuyiwa Oluwasanmi
//
// Decouples NimbleCAS modules behind typed C++23 interfaces and dynamically linked
// plugin shared libraries (.so / .dll) so downstream consumers and tests do not suffer
// cascading static-library rebuilds when an implementation changes.
//
// A plugin announces its services itself: it holds a static PluginRegistration for each, whose
// constructor runs while the system loads the library. No symbol is looked up by name. This module
// is therefore always a shared library: a program and its plugins must see one and the same list
// of announcements, and with a static library each would have its own.
//
// All fallible operations return Result<T>: MathError::not_implemented when a service is absent,
// or a library cannot be loaded or announces none, MathError::domain_error for invalid arguments.

export module nimblecas.plugin;

import std;
import nimblecas.core;

export namespace nimblecas {

// Metadata describing a registered DI plugin.
struct PluginInfo {
    std::string name;
    std::string version{"1.0.0"};
    std::vector<std::string> capabilities;
};

// Base interface for any DI-managed NimbleCAS plugin service.
class IPlugin {
public:
    virtual ~IPlugin() = default;
    [[nodiscard]] virtual auto info() const -> PluginInfo = 0;
};

// Thread-safe Dependency Injection container for NimbleCAS module services.
// Services can be registered eagerly (instance) or lazily (factory) and resolved
// by interface type or capability name without compile-time coupling to concrete
// downstream implementations.
class PluginRegistry;

// Makes a service, on the first request for it.
using PluginFactory = std::function<Result<std::shared_ptr<IPlugin>>()>;

// A service that a plugin library offers. A plugin has one of these for each service, as a constant
// at namespace scope. In a library that DynamicPlugin::load is loading it goes to the registry given there. In a
// program or a library that is linked it goes to the global registry before main.
class PluginRegistration {
public:
    PluginRegistration(std::string key, PluginFactory factory);
    // The service is a default-constructed T.
    template <typename T>
        requires std::derived_from<T, IPlugin>
    PluginRegistration(std::string key, std::in_place_type_t<T>)
        : PluginRegistration(std::move(key),
                             [] { return Result<std::shared_ptr<IPlugin>>{std::make_shared<T>()}; }) {}
    PluginRegistration(const PluginRegistration&) = delete;
    auto operator=(const PluginRegistration&) -> PluginRegistration& = delete;
    ~PluginRegistration() = default;

    struct Announcement {
        std::string key;
        PluginFactory factory;
    };

private:
    // Goes away with the library.
    std::shared_ptr<const Announcement> announcement_;
};

// RAII handle for a dynamically loaded plugin shared library (.so / .dylib / .dll).
class DynamicPlugin {
public:
    [[nodiscard]] static auto load(const std::filesystem::path& library_path,
                                   PluginRegistry& registry) -> Result<DynamicPlugin>;

    DynamicPlugin(DynamicPlugin&& other) noexcept;
    auto operator=(DynamicPlugin&& other) noexcept -> DynamicPlugin&;
    DynamicPlugin(const DynamicPlugin&) = delete;
    auto operator=(const DynamicPlugin&) -> DynamicPlugin& = delete;
    ~DynamicPlugin();

    [[nodiscard]] auto path() const noexcept -> const std::filesystem::path& { return path_; }
    [[nodiscard]] auto is_loaded() const noexcept -> bool { return static_cast<bool>(library_); }

private:
    friend class PluginRegistry;

    explicit DynamicPlugin(std::filesystem::path path, std::shared_ptr<void> library) noexcept
        : path_(std::move(path)), library_(std::move(library)) {}

    auto release() noexcept -> void;

    std::filesystem::path path_;
    std::shared_ptr<void> library_;  // the system's own handle; its deleter unloads the library
    // Valid only while owner_alive_ has not expired.
    std::optional<std::reference_wrapper<PluginRegistry>> owner_;
    std::weak_ptr<bool> owner_alive_;
    std::vector<std::pair<std::string, std::uint64_t>> registered_;  // keys and their tickets
};

class PluginRegistry {
public:
    using Factory = PluginFactory;

    PluginRegistry() = default;
    PluginRegistry(const PluginRegistry&) = delete;
    auto operator=(const PluginRegistry&) -> PluginRegistry& = delete;
    PluginRegistry(PluginRegistry&&) = delete;
    auto operator=(PluginRegistry&&) -> PluginRegistry& = delete;
    ~PluginRegistry() = default;

    // Load a dynamic plugin library and keep its OS handle alive for the lifetime of
    // this registry (destroyed AFTER all registered plugin instances).
    [[nodiscard]] auto load_plugin(const std::filesystem::path& library_path) -> Result<void>;

    // Register a singleton service instance under `key`.
    [[nodiscard]] auto register_instance(std::string key, std::shared_ptr<IPlugin> instance)
        -> Result<void>;

    // Register a lazy factory for `key` (invoked on first resolve, cached thereafter). It must not
    // use the registry.
    [[nodiscard]] auto register_factory(std::string key, Factory factory) -> Result<void>;

    // Resolve a registered service by `key`.
    [[nodiscard]] auto resolve(std::string_view key) -> Result<std::shared_ptr<IPlugin>>;

    // Typed convenience resolver: checks dynamic_pointer_cast<T>.
    template <typename T>
        requires std::derived_from<T, IPlugin>
    [[nodiscard]] auto resolve_as(std::string_view key) -> Result<std::shared_ptr<T>> {
        return resolve(key).and_then([](const std::shared_ptr<IPlugin>& base) -> Result<std::shared_ptr<T>> {
            auto typed = std::dynamic_pointer_cast<T>(base);
            return typed ? Result<std::shared_ptr<T>>{std::move(typed)} : make_error<std::shared_ptr<T>>(MathError::domain_error);
        });
    }

    [[nodiscard]] auto contains(std::string_view key) const -> bool;
    [[nodiscard]] auto list_keys() const -> std::vector<std::string>;
    auto unregister(std::string_view key) -> void;
    auto clear() -> void;

private:
    friend class DynamicPlugin;

    struct Entry {
        std::shared_ptr<IPlugin> instance;
        Factory factory;
        std::uint64_t ticket = 0;  // tells the entries that one key has had apart
    };

    // Replaces an earlier entry of the key.
    auto enter(std::string key, Entry entry) -> std::uint64_t;
    // Removes the entry of the key if it is still the one with this ticket.
    auto withdraw(const std::string& key, std::uint64_t ticket) -> void;

    mutable std::shared_mutex mutex_;
    // Declared BEFORE `entries_` so OS library handles are unloaded AFTER all plugin
    // instances (and their vtables) have been destroyed.
    std::vector<std::shared_ptr<DynamicPlugin>> loaded_libraries_;
    std::unordered_map<std::string, Entry> entries_;
    std::uint64_t last_ticket_ = 0;
    std::shared_ptr<bool> alive_token_{std::make_shared<bool>(true)};
};

// The registry of the process, which service() uses.
[[nodiscard]] auto global_plugin_registry() -> PluginRegistry&;

// Makes sure that the global registry has `key`: loads the plugin library of this name, without "lib" and suffix, unless
// the key is there already. The library is searched for in the folder that the environment variable
// NIMBLECAS_PLUGIN_DIR names, then where the system searches for libraries, which includes the folder `plugins`
// beside nimblecas.plugin, and on Windows the folder of the program. not_implemented when no library offers the key.
[[nodiscard]] auto provide_service(std::string_view key, std::string_view library) -> Result<void>;

// A port that names its service, and the library with the implementation of NimbleCAS.
template <typename Port>
concept ServicePort = std::derived_from<Port, IPlugin> && requires {
    { Port::kKey } -> std::convertible_to<std::string_view>;
    { Port::kLibrary } -> std::convertible_to<std::string_view>;
};
// The implementation of a port: the one registered under its key, otherwise the one of NimbleCAS, whose library is loaded
// on the first request. Ask once per task, not in an inner loop.
template <ServicePort Port>
[[nodiscard]] auto service() -> Result<std::shared_ptr<Port>> {
    const auto resolve = [] { return global_plugin_registry().template resolve_as<Port>(Port::kKey); };
    return resolve().or_else([&](MathError error) -> Result<std::shared_ptr<Port>> {
        return error == MathError::not_implemented ? provide_service(Port::kKey, Port::kLibrary).and_then(resolve)
                                                   : make_error<std::shared_ptr<Port>>(error);
    });
}

}  // namespace nimblecas
