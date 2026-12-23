// A Model Context Protocol server: lets an agent find the functions of NimbleCAS and call them.
// @author Olumuyiwa Oluwasanmi
//
// McpServer turns one JSON-RPC 2.0 message into its reply and does no input or output itself. The
// program tools/nimblecas_mcp.cpp connects it to standard input and output, one message to a line.
//
// The server only computes: no tool reads or writes files, uses the network or starts a program.

export module nimblecas.mcp;

import std;
import nimblecas.library;

export namespace nimblecas {

struct McpOptions {
    std::chrono::milliseconds time_limit{20'000};  // for one tool call
    std::size_t max_message{4'000'000};            // bytes of one request
    std::size_t max_result{400'000};               // bytes of one result; a longer one is an error
    std::size_t max_picture{4'000'000};            // the same for a picture or a rendered document
    // A call past its time limit cannot be stopped: it is abandoned and keeps running. With this
    // many abandoned calls still running, tools that compute refuse further work.
    int max_abandoned{3};
};

class McpServer {
public:
    // `library` must outlive the process, because an abandoned call may still be using it.
    explicit McpServer(const Library& library, McpOptions options = {});

    // The reply to one message, without a line break; nullopt for a notification or a response,
    // which have none. Any input gets an answer: text that is not a request gets a JSON-RPC error.
    [[nodiscard]] auto handle(std::string_view message) -> std::optional<std::string>;

    // Calls that passed their time limit and have not ended.
    [[nodiscard]] auto abandoned() const -> int { return running_->load(); }

private:
    struct Outcome {
        std::string text;
        std::string structured;  // JSON; empty when there is none
        bool failed{false};
        std::string picture{};  // a PNG in base64; empty when there is none
        bool document{false};   // the text is a rendered document, limited as a picture is
    };
    [[nodiscard]] auto evaluate(const std::string& text) -> Outcome;
    [[nodiscard]] auto limited(std::function<Outcome()> work) -> Outcome;
    [[nodiscard]] auto describe(std::string_view name) const -> Outcome;
    [[nodiscard]] auto search(std::string_view query, std::size_t limit) const -> Outcome;

    std::reference_wrapper<const Library> library_;
    McpOptions options_;
    std::shared_ptr<std::atomic<int>> running_{std::make_shared<std::atomic<int>>(0)};
};

// A JSON string literal for the text, with quotes. Bytes that are not valid UTF-8 become U+FFFD.
[[nodiscard]] auto json_string(std::string_view text) -> std::string;

}  // namespace nimblecas
