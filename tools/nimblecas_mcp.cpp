// The NimbleCAS Model Context Protocol server on standard input and output, one JSON message to a line.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.standard_library;
import nimblecas.mcp;

auto main() -> int {
    nimblecas::McpServer server(nimblecas::standard_library());
    std::string line;
    while (std::getline(std::cin, line)) {
        if (line.ends_with('\r')) {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (const auto reply = server.handle(line)) {
            std::cout << *reply << '\n' << std::flush;
        }
    }
    // Not a normal return: an abandoned call may still use objects that a return would destroy.
    std::_Exit(0);
}
