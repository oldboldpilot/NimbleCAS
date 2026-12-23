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

module;
#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>  // the only declaration of LoadLibraryW
#else
#  include <dlfcn.h>  // the only declaration of dlopen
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

// Makes a service, on the first request for it.
using PluginFactory = std::function<Result<std::shared_ptr<IPlugin>>()>;

// A service that a plugin library offers. A plugin has one of these for each service, as a constant
// at namespace scope. Outside a library that DynamicPlugin::load is loading it has no effect.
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

// Global process-wide DI registry for auto-registered dynamic plugins.
[[nodiscard]] auto global_plugin_registry() -> PluginRegistry&;

}  // namespace nimblecas

// ===========================================================================
// Implementation
// ===========================================================================
namespace nimblecas {

auto PluginRegistry::load_plugin(const std::filesystem::path& library_path) -> Result<void> {
    return DynamicPlugin::load(library_path, *this).transform([&](DynamicPlugin loaded) {
        auto library = std::make_shared<DynamicPlugin>(std::move(loaded));
        const std::unique_lock lock(mutex_);
        loaded_libraries_.push_back(std::move(library));
    });
}

auto PluginRegistry::register_instance(std::string key, std::shared_ptr<IPlugin> instance)
    -> Result<void> {
    if (key.empty() || !instance) {
        return make_error<void>(MathError::domain_error);
    }
    enter(std::move(key), {.instance = std::move(instance), .factory = {}});
    return {};
}

auto PluginRegistry::register_factory(std::string key, Factory factory) -> Result<void> {
    if (key.empty() || !factory) {
        return make_error<void>(MathError::domain_error);
    }
    enter(std::move(key), {.instance = {}, .factory = std::move(factory)});
    return {};
}

auto PluginRegistry::enter(std::string key, Entry entry) -> std::uint64_t {
    const std::unique_lock lock(mutex_);
    entry.ticket = ++last_ticket_;
    entries_[std::move(key)] = std::move(entry);
    return last_ticket_;
}

auto PluginRegistry::withdraw(const std::string& key, std::uint64_t ticket) -> void {
    const std::unique_lock lock(mutex_);
    if (const auto it = entries_.find(key); it != entries_.end() && it->second.ticket == ticket) {
        entries_.erase(it);
    }
}

namespace {

// Members are destroyed in reverse order: the plugin instance BEFORE the OS library handles.
struct PluginKeepalive {
    std::vector<std::shared_ptr<DynamicPlugin>> libraries;
    std::shared_ptr<IPlugin> target;
};

auto wrap_with_keepalive(std::shared_ptr<IPlugin> inst,
                         std::vector<std::shared_ptr<DynamicPlugin>> libs)
    -> std::shared_ptr<IPlugin> {
    if (libs.empty()) {
        return inst;
    }
    const auto keep = std::make_shared<PluginKeepalive>(std::move(libs), std::move(inst));
    return std::shared_ptr<IPlugin>(keep, keep->target.get());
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
    // Destroyed after the lock is released, because an unloaded library withdraws its entries; and in
    // the reverse order, the instances before the libraries that hold their code.
    decltype(loaded_libraries_) libraries;
    decltype(entries_) entries;
    const std::unique_lock lock(mutex_);
    libraries.swap(loaded_libraries_);
    entries.swap(entries_);
}

auto global_plugin_registry() -> PluginRegistry& {
    static PluginRegistry instance;
    return instance;
}

auto DynamicPlugin::release() noexcept -> void {
    if (owner_ && !owner_alive_.expired()) {
        for (const auto& [key, ticket] : registered_) {
            owner_->get().withdraw(key, ticket);
        }
    }
    registered_.clear();
    owner_.reset();
    owner_alive_.reset();
    library_.reset();
}

DynamicPlugin::DynamicPlugin(DynamicPlugin&& other) noexcept
    : path_(std::move(other.path_)),
      library_(std::move(other.library_)),
      owner_(std::exchange(other.owner_, std::nullopt)),
      owner_alive_(std::move(other.owner_alive_)),
      registered_(std::move(other.registered_)) {}

auto DynamicPlugin::operator=(DynamicPlugin&& other) noexcept -> DynamicPlugin& {
    if (this != &other) {
        release();
        path_ = std::move(other.path_);
        library_ = std::move(other.library_);
        owner_ = std::exchange(other.owner_, std::nullopt);
        owner_alive_ = std::move(other.owner_alive_);
        registered_ = std::move(other.registered_);
    }
    return *this;
}

DynamicPlugin::~DynamicPlugin() {
    release();
}

namespace {

using Announcements = std::vector<std::shared_ptr<const PluginRegistration::Announcement>>;

// Where the registrations of a library that this thread is loading go.
thread_local std::optional<std::reference_wrapper<Announcements>> receiving;

// Lets `receiving` name a list for the time of one load; a plugin may load another.
class Receiver {
public:
    explicit Receiver(Announcements& list) : outer_(std::exchange(receiving, list)) {}
    ~Receiver() { receiving = outer_; }
    Receiver(const Receiver&) = delete;
    auto operator=(const Receiver&) -> Receiver& = delete;

private:
    std::optional<std::reference_wrapper<Announcements>> outer_;
};

// The registrations of the libraries loaded so far. A library that is in memory already runs no
// constructors when it is loaded again, so this is where they are found then. One that is unloaded
// takes its registrations with it.
struct Known {
    std::recursive_mutex mutex;
    std::map<std::filesystem::path, std::vector<std::weak_ptr<const PluginRegistration::Announcement>>> libraries;
};

auto known() -> Known& {
    static Known instance;
    return instance;
}

// Empty when the system cannot load the library.
auto open_library(const std::filesystem::path& path) -> std::shared_ptr<void> {
#if defined(_WIN32)
    return std::unique_ptr<HINSTANCE__, decltype(::FreeLibrary)&>{::LoadLibraryW(path.c_str()), ::FreeLibrary};
#else
    return std::unique_ptr<void, decltype(::dlclose)&>{::dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL), ::dlclose};
#endif
}

struct Opened {
    std::shared_ptr<void> library;
    Announcements announcements;  // destroyed before the library is unloaded
};

auto open_and_listen(const std::filesystem::path& path) -> Opened {
    std::error_code ignored;
    const auto name = std::filesystem::weakly_canonical(path, ignored);
    const std::lock_guard lock(known().mutex);
    Opened out;
    {
        const Receiver receiver(out.announcements);
        out.library = open_library(path);
    }
    if (!out.library) {
        return out;
    }
    auto& before = known().libraries[name];
    if (!out.announcements.empty()) {
        before.assign(out.announcements.begin(), out.announcements.end());
        return out;
    }
    for (const auto& earlier : before) {
        if (auto announcement = earlier.lock()) {
            out.announcements.push_back(std::move(announcement));
        }
    }
    return out;
}

}  // namespace

PluginRegistration::PluginRegistration(std::string key, PluginFactory factory)
    : announcement_(std::make_shared<const Announcement>(std::move(key), std::move(factory))) {
    if (receiving) {
        receiving->get().push_back(announcement_);
    }
}

auto DynamicPlugin::load(const std::filesystem::path& library_path, PluginRegistry& registry)
    -> Result<DynamicPlugin> {
    if (library_path.empty()) {
        return make_error<DynamicPlugin>(MathError::domain_error);
    }
    const Opened opened = open_and_listen(library_path);
    if (opened.announcements.empty()) {
        return make_error<DynamicPlugin>(MathError::not_implemented);
    }
    if (std::ranges::any_of(opened.announcements, [](const auto& a) { return a->key.empty() || !a->factory; })) {
        return make_error<DynamicPlugin>(MathError::domain_error);
    }
    DynamicPlugin plugin{library_path, opened.library};
    plugin.owner_ = registry;
    plugin.owner_alive_ = registry.alive_token_;
    for (const auto& announcement : opened.announcements) {
        const auto ticket = registry.enter(announcement->key, {.instance = {}, .factory = announcement->factory});
        plugin.registered_.emplace_back(announcement->key, ticket);
    }
    return plugin;
}

}  // namespace nimblecas
