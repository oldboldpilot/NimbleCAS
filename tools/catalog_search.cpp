// Searches the catalogue of NimbleCAS from a shell.
// @author Olumuyiwa Oluwasanmi
//
//     catalog_search < questions        one question to a line; the five best names on a line each,
//                                       separated by tabs
//
// After "similar:" the line is what catalog_similar is asked, and each name has its likeness.
// After a first line "--time", it reports the time to start and the time of a search instead.
// scripts/catalog.py questions compares this output with its own search.

import std;
import nimblecas.catalog;

using namespace nimblecas;

namespace {

auto answers(const std::string& question) -> std::string {
    constexpr std::string_view similar = "similar:";
    std::string line;
    if (question.starts_with(similar)) {
        for (const auto& [entry, likeness] : catalog_similar(std::string_view{question}.substr(similar.size()), 5)) {
            line += std::format("{}{}.{} {:.3f}", line.empty() ? "" : "\t", entry.module_name, entry.name, likeness);
        }
        return line;
    }
    for (const auto& [entry, score] : catalog_search(question, 5)) {
        line += std::format("{}{}.{}", line.empty() ? "" : "\t", entry.module_name, entry.name);
    }
    return line;
}

auto microseconds(const auto& work) -> double {
    const auto begin = std::chrono::steady_clock::now();
    work();
    return std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - begin).count();
}

auto measure(const std::vector<std::string>& questions) -> void {
    const double tables = microseconds([] { static_cast<void>(catalog_entries()); });
    const double index = microseconds([] { static_cast<void>(catalog_search("a", 1)); });
    std::println("start: {:.2f} ms for the declarations, {:.2f} ms for the index", tables / 1000, index / 1000);
    std::vector<double> each;
    for (int round = 0; round < 20; ++round) {
        for (const auto& question : questions) {
            each.push_back(microseconds([&] { static_cast<void>(catalog_search(question, 5)); }));
        }
    }
    if (each.empty()) {
        return;
    }
    std::ranges::sort(each);
    const auto at = [&each](double part) { return each.at(static_cast<std::size_t>(part * static_cast<double>(each.size() - 1))); };
    std::println("search: median {:.0f} us, 99 % below {:.0f} us, longest {:.0f} us, {} searches of {} questions", at(0.5),
                 at(0.99), each.back(), each.size(), questions.size());
}

}  // namespace

auto main() -> int {
    std::vector<std::string> questions;
    for (std::string line; std::getline(std::cin, line);) {
        questions.push_back(line);
    }
    if (!questions.empty() && questions.front() == "--time") {
        questions.erase(questions.begin());
        measure(questions);
        return 0;
    }
    for (const auto& question : questions) {
        std::println("{}", answers(question));
    }
    return 0;
}
