// Implementation of nimblecas.plugin.
// @author Olumuyiwa Oluwasanmi

module;
#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>  // the only declaration of LoadLibraryW
#else
#  include <dlfcn.h>  // the only declaration of dlopen
#endif

module nimblecas.plugin;

import std;
import nimblecas.core;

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

namespace {

auto file_name_of(std::string_view library) -> std::filesystem::path {
#if defined(_WIN32)
    return std::format("{}.dll", library);
#elif defined(__APPLE__)
    return std::format("lib{}.dylib", library);
#else
    return std::format("lib{}.so", library);
#endif
}

// Where a plugin library may be, in the order of the search.
auto places_of(std::string_view library) -> std::vector<std::filesystem::path> {
    const auto file = file_name_of(library);
    std::vector<std::filesystem::path> out;
    if (const auto folder = environment_variable("NIMBLECAS_PLUGIN_DIR")) {
        out.push_back(std::filesystem::path{*folder} / file);
    }
    // Without a folder: the system uses the run path of this library, or on Windows the folder of the program.
#if defined(__APPLE__)
    out.push_back(std::filesystem::path{"@rpath"} / file);
#else
    out.push_back(file);
#endif
    return out;
}

}  // namespace

auto provide_service(std::string_view key, std::string_view library) -> Result<void> {
    static std::mutex loading;
    const std::lock_guard lock(loading);  // one thread loads, the others find the key
    PluginRegistry& registry = global_plugin_registry();
    const auto offers = [&](const std::filesystem::path& path) { return registry.load_plugin(path) && registry.contains(key); };
    return registry.contains(key) || std::ranges::any_of(places_of(library), offers)
               ? Result<void>{}
               : make_error<void>(MathError::not_implemented);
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
    } else {
        static_cast<void>(global_plugin_registry().register_factory(announcement_->key, announcement_->factory));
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
