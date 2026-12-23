// @author Olumuyiwa Oluwasanmi

module nimblecas.process_checks;

import std;
import nimblecas.core;

namespace nimblecas::checks {

namespace {

// `text`, quoted, as one word of the shell.
auto shell_word(std::string_view text) -> std::string {
    std::string word = "'";
    for (const char c : text) {
        if (c == '\'') {
            word += R"('\'')";
        } else {
            word += c;
        }
    }
    return word + "'";
}

auto shell(const std::string& script) -> bool { return std::system(script.c_str()) == 0; }

// The number on the first line of the file, once the line is complete.
auto number_in(const std::filesystem::path& path) -> std::optional<int> {
    const std::string text = read_file(path);
    int number = 0;
    if (!text.contains('\n') || nimblecas::parse_number(text, number, 10).length == 0) {
        return std::nullopt;
    }
    return number;
}

// The local ports in use, from a table such as /proc/net/tcp6. The second field of each row is
// address:port in hexadecimal.
auto collect_ports(const std::string& table, std::set<int>& used) -> void {
    std::ifstream rows(table);
    std::string row;
    std::getline(rows, row);  // the heading
    while (std::getline(rows, row)) {
        std::istringstream fields(row);
        std::string index;
        std::string local;
        fields >> index >> local;
        int port = 0;
        const auto colon = local.rfind(':');
        if (colon != std::string::npos &&
            nimblecas::parse_number(std::string_view(local).substr(colon + 1), port, 16).length > 0) {
            used.insert(port);
        }
    }
}

}  // namespace

auto command_line() -> std::vector<std::string> {
    std::ifstream file("/proc/self/cmdline", std::ios::binary);
    std::vector<std::string> arguments;
    for (std::string argument; std::getline(file, argument, '\0');) {
        arguments.push_back(argument);
    }
    return arguments;
}

auto read_file(const std::filesystem::path& path) -> std::string {
    std::ifstream file(path, std::ios::binary);
    std::ostringstream text;
    text << file.rdbuf();
    return text.str();
}

auto unique_directory(std::string_view prefix) -> std::filesystem::path {
    std::random_device device;
    std::error_code error;  // with no temporary directory the path is a relative one
    return std::filesystem::temp_directory_path(error) /
           std::format("{}-{:08x}{:08x}", prefix, device(), device());
}

auto free_ports(std::size_t count) -> std::vector<int> {
    std::set<int> used;
    collect_ports("/proc/net/tcp", used);
    collect_ports("/proc/net/tcp6", used);
    std::random_device device;
    std::uniform_int_distribution<int> any_port(20000, 31999);
    std::vector<int> ports;
    while (ports.size() < count) {
        const int port = any_port(device);
        if (used.insert(port).second) {
            ports.push_back(port);
        }
    }
    return ports;
}

auto http_get(int port, std::string_view path) -> std::string {
    const auto answer = unique_directory("nc-http");
    const std::filesystem::path question = answer.string() + ".request";
    std::ofstream(question, std::ios::binary)
        << std::format("GET {} HTTP/1.0\r\nHost: localhost\r\nConnection: close\r\n\r\n", path);
    // cat sends the request in one write. The node reads once and closes: of a request that
    // comes line by line, as from printf, the rest resets the connection and loses the answer.
    const std::string exchange = std::format(
        "exec 3<>/dev/tcp/::1/{} && cat {} >&3 && cat <&3", port, shell_word(question.string()));
    (void)shell(std::format("timeout 5 bash -c {} >{} 2>/dev/null", shell_word(exchange),
                            shell_word(answer.string())));
    std::string text = read_file(answer);
    std::error_code ignored;
    std::filesystem::remove(answer, ignored);
    std::filesystem::remove(question, ignored);
    return text;
}

auto Process::start(const std::string& program, const std::vector<std::string>& arguments,
                    const std::vector<std::string>& variables, const std::filesystem::path& log)
    -> Result<Process> {
    std::error_code unreadable;
    if (!std::filesystem::exists(program, unreadable)) {
        return make_error<Process>(MathError::domain_error);
    }
    const std::string id_file = log.string() + ".pid";
    const std::string status_file = log.string() + ".status";
    std::error_code ignored;
    std::filesystem::remove(id_file, ignored);
    std::filesystem::remove(status_file, ignored);

    std::string script =
        R"(for name in $(env | sed -n 's/^\(SGEE_[A-Za-z0-9_]*\|PORT\)=.*/\1/p'); do unset "$name"; done)";
    for (const auto& variable : variables) {
        script += "; export " + shell_word(variable);
    }
    script += "; " + shell_word(program);
    for (const auto& argument : arguments) {
        script += " " + shell_word(argument);
    }
    // The shell stays to reap the child and to write down how it ended.
    script += std::format(" >{} 2>&1 & child=$!; echo $child >{}; wait $child; echo $? >{}",
                          shell_word(log.string()), shell_word(id_file), shell_word(status_file));

    Process process;
    process.status_ = std::async(std::launch::async, [script, status_file] {
        (void)shell(script);
        return number_in(status_file).value_or(-1);
    });
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < deadline) {
        if (const auto id = number_in(id_file)) {
            process.id_ = *id;
            return process;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    return make_error<Process>(MathError::distributed_error);
}

auto Process::operator=(Process&& other) noexcept -> Process& {
    if (this != &other) {
        stop();
        id_ = std::exchange(other.id_, 0);
        status_ = std::move(other.status_);
    }
    return *this;
}

Process::~Process() { stop(); }

auto Process::send(std::string_view signal) const -> void {
    // An ended child keeps its number until the shell has reaped it and `status_` is ready.
    if (id_ > 0 && status_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
        (void)shell(std::format("kill -{} {} 2>/dev/null", signal, id_));
    }
}

auto Process::stop(std::chrono::milliseconds grace) -> std::optional<int> {
    if (!started()) {
        return std::nullopt;
    }
    send("TERM");
    if (status_.wait_for(grace) != std::future_status::ready) {
        send("KILL");
    }
    return status_.get();
}

auto Process::kill() -> std::optional<int> {
    if (!started()) {
        return std::nullopt;
    }
    send("KILL");
    return status_.get();
}

auto node_status(int health_port) -> NodeStatus {
    const std::string body = http_get(health_port, "/statusz");
    if (body.empty()) {
        return {};
    }
    NodeStatus status{.ok = true, .is_leader = body.contains(R"("is_leader": true)")};
    constexpr std::string_view label = R"("current_term":)";
    if (const auto found = body.find(label); found != std::string::npos) {
        const std::string_view rest = std::string_view(body).substr(found + label.size());
        const auto digit = rest.find_first_of("0123456789");
        if (digit != std::string_view::npos) {
            (void)nimblecas::parse_number(rest.substr(digit), status.current_term, 10);
        }
    }
    return status;
}

Cluster::~Cluster() {
    for (auto& worker : workers | std::views::reverse) {
        worker.stop();
    }
    for (auto& node : nodes) {
        node.process.stop();
    }
    std::error_code ignored;
    std::filesystem::remove_all(base_dir, ignored);
}

auto Cluster::endpoint(std::size_t node) const -> std::string {
    return std::format("[::1]:{}", nodes[node].qport);
}

auto Cluster::endpoints() const -> std::vector<std::string> {
    return nodes |
           std::views::transform([](const ClusterNode& n) { return std::format("[::1]:{}", n.qport); }) |
           std::ranges::to<std::vector>();
}

auto Cluster::node_log(std::size_t node) const -> std::filesystem::path {
    return nodes[node].data_dir / "node.log";
}

auto Cluster::worker_log(std::size_t worker) const -> std::filesystem::path {
    return base_dir / std::format("worker{}.log", worker + 1);
}

auto Cluster::poll_leader() const -> std::pair<int, LeaderInfo> {
    int count = 0;
    LeaderInfo leader;
    int index = 0;
    for (const auto& node : nodes) {
        if (node.process.started()) {
            const NodeStatus status = node_status(node.hport);
            if (status.ok && status.is_leader) {
                ++count;
                leader = {.node_index = index, .term = status.current_term, .health_port = node.hport};
            }
        }
        ++index;
    }
    return {count, leader};
}

auto Cluster::await_leader(std::chrono::milliseconds budget) const -> std::optional<LeaderInfo> {
    const auto deadline = std::chrono::steady_clock::now() + budget;
    while (std::chrono::steady_clock::now() < deadline) {
        const auto [count, leader] = poll_leader();
        if (count == 1) {
            return leader;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }
    return std::nullopt;
}

auto generate_test_certs(const std::filesystem::path& directory, const std::string& script)
    -> std::optional<Certs> {
    std::error_code ignored;
    std::filesystem::create_directories(directory, ignored);
    if (!shell(std::format("bash {} {}", shell_word(script), shell_word(directory.string())))) {
        return std::nullopt;
    }
    Certs certs{.ca_crt = (directory / "ca.crt").string(),
                .node_crt = (directory / "node.crt").string(),
                .node_key = (directory / "node.key").string(),
                .client_crt = (directory / "client.crt").string(),
                .client_key = (directory / "client.key").string()};
    for (const auto& file :
         {certs.ca_crt, certs.node_crt, certs.node_key, certs.client_crt, certs.client_key}) {
        std::error_code unreadable;
        if (!std::filesystem::exists(file, unreadable)) {
            return std::nullopt;
        }
    }
    return certs;
}

}  // namespace nimblecas::checks
