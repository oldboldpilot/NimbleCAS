// NimbleCAS Dependency Injection (DI) & Dynamic Plugin Registry.
// @author Olumuyiwa Oluwasanmi
//
// Decouples NimbleCAS modules behind typed C++23 interfaces and dynamically linked
// plugin shared libraries (.so / .dll) so downstream consumers and tests do not suffer
// cascading static-library rebuilds when an implementation changes.
//
// All fallible operations return Result<T> (MathError::not_implemented when a service
// or symbol is absent, MathError::domain_error for invalid arguments/paths,
// MathError::invalid_operation when a dynamic library fails to load). Nothing throws.

module;
#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#else
#  include <dlfcn.h>
#endif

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
    [[nodiscard]] auto is_loaded() const noexcept -> bool { return handle_ != nullptr; }

private:
    friend class PluginRegistry;

    explicit DynamicPlugin(std::filesystem::path path, void* handle) noexcept
        : path_(std::move(path)), handle_(handle) {}

    void release() noexcept;

    std::filesystem::path path_;
    void* handle_{nullptr};
    PluginRegistry* owner_{nullptr};
    std::weak_ptr<bool> owner_alive_;
    std::vector<std::string> registered_keys_;
};

class PluginRegistry {
public:
    using Factory = std::function<Result<std::shared_ptr<IPlugin>>()>;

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

    // Register a lazy factory for `key` (invoked on first resolve, cached thereafter).
    [[nodiscard]] auto register_factory(std::string key, Factory factory) -> Result<void>;

    // Resolve a registered service by `key`.
    [[nodiscard]] auto resolve(std::string_view key) -> Result<std::shared_ptr<IPlugin>>;

    // Typed convenience resolver: checks dynamic_pointer_cast<T>.
    template <typename T>
        requires std::derived_from<T, IPlugin>
    [[nodiscard]] auto resolve_as(std::string_view key) -> Result<std::shared_ptr<T>> {
        auto base = resolve(key);
        if (!base) {
            return make_error<std::shared_ptr<T>>(base.error());
        }
        auto typed = std::dynamic_pointer_cast<T>(*base);
        if (!typed) {
            return make_error<std::shared_ptr<T>>(MathError::domain_error);
        }
        return typed;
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
    };

    mutable std::shared_mutex mutex_;
    // Declared BEFORE `entries_` so OS library handles are unloaded AFTER all plugin
    // instances (and their vtables) have been destroyed.
    std::vector<std::shared_ptr<DynamicPlugin>> loaded_libraries_;
    std::unordered_map<std::string, Entry> entries_;
    std::shared_ptr<bool> alive_token_{std::make_shared<bool>(true)};
};

// Global process-wide DI registry for auto-registered dynamic plugins.
[[nodiscard]] auto global_plugin_registry() -> PluginRegistry&;

// Entrypoint signature exported by dynamically loaded NimbleCAS plugin libraries.
// Returns 0 on success, non-zero on failure.
inline constexpr std::string_view kPluginEntrySymbol = "nimblecas_register_plugin";
using PluginRegisterFn = int (*)(PluginRegistry*);

}  // namespace nimblecas

// ===========================================================================
// Implementation
// ===========================================================================
namespace nimblecas {

auto PluginRegistry::load_plugin(const std::filesystem::path& library_path) -> Result<void> {
    auto loaded = DynamicPlugin::load(library_path, *this);
    if (!loaded) {
        return make_error<void>(loaded.error());
    }
    auto shared_lib = std::make_shared<DynamicPlugin>(std::move(*loaded));
    const std::unique_lock lock(mutex_);
    loaded_libraries_.push_back(std::move(shared_lib));
    return {};
}

auto PluginRegistry::register_instance(std::string key, std::shared_ptr<IPlugin> instance)
    -> Result<void> {
    if (key.empty() || !instance) {
        return make_error<void>(MathError::domain_error);
    }
    const std::unique_lock lock(mutex_);
    entries_[std::move(key)] = Entry{.instance = std::move(instance), .factory = {}};
    return {};
}

auto PluginRegistry::register_factory(std::string key, Factory factory) -> Result<void> {
    if (key.empty() || !factory) {
        return make_error<void>(MathError::domain_error);
    }
    const std::unique_lock lock(mutex_);
    entries_[std::move(key)] = Entry{.instance = {}, .factory = std::move(factory)};
    return {};
}

namespace {

struct PluginKeepaliveDeleter {
    std::vector<std::shared_ptr<DynamicPlugin>> libraries;
    std::shared_ptr<IPlugin> target;

    void operator()(IPlugin*) noexcept {
        // Destroy the plugin instance BEFORE releasing OS library handles.
        target.reset();
        libraries.clear();
    }
};

auto wrap_with_keepalive(std::shared_ptr<IPlugin> inst,
                         std::vector<std::shared_ptr<DynamicPlugin>> libs)
    -> std::shared_ptr<IPlugin> {
    if (libs.empty()) {
        return inst;
    }
    auto* raw = inst.get();
    return std::shared_ptr<IPlugin>(
        raw, PluginKeepaliveDeleter{std::move(libs), std::move(inst)});
}

}  // namespace

auto PluginRegistry::resolve(std::string_view key) -> Result<std::shared_ptr<IPlugin>> {
    {
        const std::shared_lock lock(mutex_);
        const auto it = entries_.find(std::string(key));
        if (it == entries_.end()) {
            return make_error<std::shared_ptr<IPlugin>>(MathError::not_implemented);
        }
        if (it->second.instance) {
            return wrap_with_keepalive(it->second.instance, loaded_libraries_);
        }
    }
    const std::unique_lock lock(mutex_);
    const auto it = entries_.find(std::string(key));
    if (it == entries_.end()) {
        return make_error<std::shared_ptr<IPlugin>>(MathError::not_implemented);
    }
    if (it->second.instance) {
        return wrap_with_keepalive(it->second.instance, loaded_libraries_);
    }
    if (!it->second.factory) {
        return make_error<std::shared_ptr<IPlugin>>(MathError::not_implemented);
    }
    auto built = it->second.factory();
    if (!built) {
        return make_error<std::shared_ptr<IPlugin>>(built.error());
    }
    it->second.instance = *built;
    return wrap_with_keepalive(it->second.instance, loaded_libraries_);
}

auto PluginRegistry::contains(std::string_view key) const -> bool {
    const std::shared_lock lock(mutex_);
    return entries_.contains(std::string(key));
}

auto PluginRegistry::list_keys() const -> std::vector<std::string> {
    const std::shared_lock lock(mutex_);
    std::vector<std::string> keys;
    keys.reserve(entries_.size());
    for (const auto& [k, _] : entries_) {
        keys.push_back(k);
    }
    std::ranges::sort(keys);
    return keys;
}

auto PluginRegistry::unregister(std::string_view key) -> void {
    const std::unique_lock lock(mutex_);
    entries_.erase(std::string(key));
}

auto PluginRegistry::clear() -> void {
    const std::unique_lock lock(mutex_);
    // Destroy instances before releasing OS library handles.
    entries_.clear();
    loaded_libraries_.clear();
}

auto global_plugin_registry() -> PluginRegistry& {
    static PluginRegistry instance;
    return instance;
}

namespace {

void close_native_lib(void* handle) noexcept {
    if (!handle) return;
#if defined(_WIN32)
    ::FreeLibrary(static_cast<HMODULE>(handle));
#else
    ::dlclose(handle);
#endif
}

}  // namespace

void DynamicPlugin::release() noexcept {
    if (owner_ && !owner_alive_.expired()) {
        for (const auto& key : registered_keys_) {
            owner_->unregister(key);
        }
    }
    registered_keys_.clear();
    owner_ = nullptr;
    owner_alive_.reset();
    close_native_lib(handle_);
    handle_ = nullptr;
}

DynamicPlugin::DynamicPlugin(DynamicPlugin&& other) noexcept
    : path_(std::move(other.path_)),
      handle_(std::exchange(other.handle_, nullptr)),
      owner_(std::exchange(other.owner_, nullptr)),
      owner_alive_(std::move(other.owner_alive_)),
      registered_keys_(std::move(other.registered_keys_)) {}

auto DynamicPlugin::operator=(DynamicPlugin&& other) noexcept -> DynamicPlugin& {
    if (this != &other) {
        release();
        path_ = std::move(other.path_);
        handle_ = std::exchange(other.handle_, nullptr);
        owner_ = std::exchange(other.owner_, nullptr);
        owner_alive_ = std::move(other.owner_alive_);
        registered_keys_ = std::move(other.registered_keys_);
    }
    return *this;
}

DynamicPlugin::~DynamicPlugin() {
    release();
}

auto DynamicPlugin::load(const std::filesystem::path& library_path, PluginRegistry& registry)
    -> Result<DynamicPlugin> {
    if (library_path.empty()) {
        return make_error<DynamicPlugin>(MathError::domain_error);
    }
#if defined(_WIN32)
    HMODULE mod = ::LoadLibraryW(library_path.c_str());
    if (!mod) {
        return make_error<DynamicPlugin>(MathError::not_implemented);
    }
    auto sym = reinterpret_cast<PluginRegisterFn>(
        ::GetProcAddress(mod, std::string(kPluginEntrySymbol).c_str()));
    void* raw_handle = static_cast<void*>(mod);
#else
    void* raw_handle = ::dlopen(library_path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!raw_handle) {
        return make_error<DynamicPlugin>(MathError::not_implemented);
    }
    auto sym = reinterpret_cast<PluginRegisterFn>(
        ::dlsym(raw_handle, std::string(kPluginEntrySymbol).c_str()));
#endif
    if (!sym) {
        close_native_lib(raw_handle);
        return make_error<DynamicPlugin>(MathError::not_implemented);
    }
    auto before_keys = registry.list_keys();
    if (sym(&registry) != 0) {
        close_native_lib(raw_handle);
        return make_error<DynamicPlugin>(MathError::domain_error);
    }
    auto after_keys = registry.list_keys();
    DynamicPlugin plugin{library_path, raw_handle};
    plugin.owner_ = &registry;
    plugin.owner_alive_ = registry.alive_token_;
    for (auto& k : after_keys) {
        if (!std::ranges::binary_search(before_keys, k)) {
            plugin.registered_keys_.push_back(std::move(k));
        }
    }
    return plugin;
}

}  // namespace nimblecas
