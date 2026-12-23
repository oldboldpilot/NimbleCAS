// Processes, ports and queue nodes for the tests that run a cluster on this machine (Linux).
// @author Olumuyiwa Oluwasanmi
//
// Everything goes through the shell, so no address and no operating system header is needed.

export module nimblecas.process_checks;

import std;
import nimblecas.core;

export namespace nimblecas::checks {

// The arguments that this process was started with, the program first.
[[nodiscard]] auto command_line() -> std::vector<std::string>;
// The whole file, or nothing in it when it cannot be read.
[[nodiscard]] auto read_file(const std::filesystem::path& path) -> std::string;
// A path in the temporary directory that no other run uses.
[[nodiscard]] auto unique_directory(std::string_view prefix) -> std::filesystem::path;
// `count` different ports that nothing listens on now. They lie below the range from which the
// kernel serves outgoing connections. Another process may still take one before it is used; the
// node that then cannot bind it says so in its log.
[[nodiscard]] auto free_ports(std::size_t count) -> std::vector<int>;
// The response, head and body, to GET `path` from http://[::1]:port; empty when none came.
[[nodiscard]] auto http_get(int port, std::string_view path) -> std::string;

// A child process. Its owner stops it, at the latest when the object dies.
class Process {
  public:
    // Runs `program` with `arguments`, both outputs in `log`. The child gets this environment
    // without SGEE_* and PORT, and then `variables`, each "NAME=value".
    [[nodiscard]] static auto start(const std::string& program,
                                    const std::vector<std::string>& arguments,
                                    const std::vector<std::string>& variables,
                                    const std::filesystem::path& log) -> Result<Process>;

    Process() = default;
    Process(Process&& other) noexcept = default;
    auto operator=(Process&& other) noexcept -> Process&;
    Process(const Process&) = delete;
    auto operator=(const Process&) -> Process& = delete;
    ~Process();

    // Whether the child was started and has not been stopped or killed through this object.
    [[nodiscard]] auto started() const noexcept -> bool { return status_.valid(); }
    // SIGTERM, and SIGKILL when the child is still there after `grace`. The exit status, 128 more
    // than the signal when one ended it; nothing when there is no child.
    auto stop(std::chrono::milliseconds grace = std::chrono::seconds(10)) -> std::optional<int>;
    // SIGKILL.
    auto kill() -> std::optional<int>;

  private:
    auto send(std::string_view signal) const -> void;

    int id_{0};
    std::future<int> status_;
};

// What a queue node reports on /statusz.
struct NodeStatus {
    bool ok{false};
    bool is_leader{false};
    std::uint64_t current_term{0};
};
[[nodiscard]] auto node_status(int health_port) -> NodeStatus;

struct LeaderInfo {
    int node_index{-1};
    std::uint64_t term{0};
    int health_port{0};
};

struct ClusterNode {
    Process process;
    int cport{0};
    int qport{0};
    int hport{0};
    std::filesystem::path data_dir;
};

// Queue nodes and workers. They stop, workers first, and the directory goes, with the object.
struct Cluster {
    std::filesystem::path base_dir;
    std::vector<ClusterNode> nodes;
    std::vector<Process> workers;

    Cluster() = default;
    Cluster(const Cluster&) = delete;
    auto operator=(const Cluster&) -> Cluster& = delete;
    ~Cluster();

    [[nodiscard]] auto endpoint(std::size_t node) const -> std::string;
    [[nodiscard]] auto endpoints() const -> std::vector<std::string>;
    [[nodiscard]] auto node_log(std::size_t node) const -> std::filesystem::path;
    [[nodiscard]] auto worker_log(std::size_t worker) const -> std::filesystem::path;
    // How many of the started nodes say that they lead, and the last of them.
    [[nodiscard]] auto poll_leader() const -> std::pair<int, LeaderInfo>;
    // Waits until exactly one node leads.
    [[nodiscard]] auto await_leader(std::chrono::milliseconds budget) const
        -> std::optional<LeaderInfo>;
};

struct Certs {
    std::string ca_crt;
    std::string node_crt;
    std::string node_key;
    std::string client_crt;
    std::string client_key;
};
// Runs the script tests/gen_test_certs.sh; nothing when it fails, as without openssl.
[[nodiscard]] auto generate_test_certs(const std::filesystem::path& directory,
                                       const std::string& script) -> std::optional<Certs>;

}  // namespace nimblecas::checks
