// The implementation of nimblecas.execdoc.
// @author Olumuyiwa Oluwasanmi

module nimblecas.execdoc;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.latex;
import nimblecas.reader;
import nimblecas.graphics;
import nimblecas.library;

namespace nimblecas::execdoc {
namespace {

// --- small text utilities --------------------------------------------------

[[nodiscard]] auto hash_combine(std::size_t seed, std::size_t value) noexcept -> std::size_t {
    return seed ^ (value + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U));
}

[[nodiscard]] auto is_ident_start(char c) noexcept -> bool {
    return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
}

[[nodiscard]] auto is_ident_char(char c) noexcept -> bool {
    return is_ident_start(c) || (c >= '0' && c <= '9');
}

[[nodiscard]] auto is_identifier(std::string_view s) noexcept -> bool {
    if (s.empty() || !is_ident_start(s.front())) {
        return false;
    }
    return std::ranges::all_of(s, [](char c) { return is_ident_char(c); });
}

// Trim ASCII whitespace from both ends, returning a view into `s`.
[[nodiscard]] auto trim(std::string_view s) noexcept -> std::string_view {
    constexpr std::string_view ws = " \t\r\n";
    const auto a = s.find_first_not_of(ws);
    if (a == std::string_view::npos) {
        return {};
    }
    const auto b = s.find_last_not_of(ws);
    return s.substr(a, b - a + 1);
}

// Split into lines on '\n', dropping a trailing '\r' (CRLF tolerant). Views alias `s`.
[[nodiscard]] auto split_lines(std::string_view s) -> std::vector<std::string_view> {
    std::vector<std::string_view> out;
    std::size_t start = 0;
    while (start <= s.size()) {
        const auto nl = s.find('\n', start);
        const auto end = (nl == std::string_view::npos) ? s.size() : nl;
        std::string_view line = s.substr(start, end - start);
        if (!line.empty() && line.back() == '\r') {
            line.remove_suffix(1);
        }
        out.push_back(line);
        if (nl == std::string_view::npos) {
            break;
        }
        start = nl + 1;
    }
    return out;
}

// The set of identifier tokens appearing in `text`. A sound over-approximation of the
// symbols a statement reads (function heads and assignment targets are harmlessly
// included; only names that are actually bound become read-set dependencies).
[[nodiscard]] auto identifiers_in(std::string_view text) -> std::set<std::string> {
    std::set<std::string> out;
    std::size_t i = 0;
    while (i < text.size()) {
        if (is_ident_start(text[i])) {
            const std::size_t begin = i;
            while (i < text.size() && is_ident_char(text[i])) {
                ++i;
            }
            out.emplace(text.substr(begin, i - begin));
        } else {
            ++i;
        }
    }
    return out;
}

// Every free symbol of an expression. The cache read-set is closed over these: a binding stored
// as f = x+1 makes a later use of f depend on x.
auto collect_symbols(const Expr& e, std::set<std::string>& out) -> void {
    const ExprNode& n = e.node();
    if (const auto s = get_ref<SymbolNode>(n.value)) {
        out.insert(s->get().name);
    } else if (const auto a = get_ref<AddNode>(n.value)) {
        for (const Expr& t : a->get().terms) {
            collect_symbols(t, out);
        }
    } else if (const auto m = get_ref<MulNode>(n.value)) {
        for (const Expr& f : m->get().factors) {
            collect_symbols(f, out);
        }
    } else if (const auto p = get_ref<PowerNode>(n.value)) {
        collect_symbols(p->get().base, out);
        collect_symbols(p->get().exponent, out);
    } else if (const auto fn = get_ref<FunctionNode>(n.value)) {
        for (const Expr& arg : fn->get().args) {
            collect_symbols(arg, out);
        }
    }
    // ConstantNode: no symbols.
}

// The same for a value, which may hold expressions in lists and records.
auto collect_symbols(const Value& v, std::set<std::string>& out) -> void {
    if (const auto e = v.get<Expr>()) {
        collect_symbols(*e, out);
    } else if (const auto items = v.get<List>()) {
        for (const Value& item : *items) {
            collect_symbols(item, out);
        }
    } else if (const auto fields = v.get<Record>()) {
        for (const Field& f : *fields) {
            collect_symbols(f.value, out);
        }
    }
}

// Part of the cache key: equal values give equal numbers.
auto value_hash(const Value& v) -> std::size_t {
    const auto e = v.get<Expr>();
    return e ? e->structural_hash() : std::hash<std::string>{}(v.to_string());
}

// Expressions are compared by structure, as they were before values had other kinds.
auto same_value(const Value& a, const Value& b) -> bool {
    const auto x = a.get<Expr>();
    const auto y = b.get<Expr>();
    return x && y ? x->is_equivalent_to(*y) : a == b;
}

// How many brackets a text leaves open; those in quotes do not count.
[[nodiscard]] auto open_brackets(std::string_view text) -> std::ptrdiff_t {
    std::ptrdiff_t open = 0;
    bool quoted = false;
    bool escaped = false;
    for (const char c : text) {
        if (quoted) {
            quoted = escaped || c != '"';
            escaped = !escaped && c == '\\';
        } else if (c == '"') {
            quoted = true;
        } else {
            open += std::string_view{"([{"}.contains(c) ? 1 : std::string_view{")]}"}.contains(c) ? -1 : 0;
        }
    }
    return open;
}

// The statements of a cell source: its trimmed lines, one that leaves a bracket open together with those after it up to
// the one that closes it.
[[nodiscard]] auto split_statements(std::string_view src) -> std::vector<std::string> {
    std::vector<std::string> out;
    std::ptrdiff_t open = 0;
    for (std::string_view line : split_lines(src)) {
        const std::string_view t = trim(line);
        if (t.empty()) {
            continue;
        }
        if (open > 0) {
            out.back() += ' ';
            out.back() += t;
        } else {
            out.emplace_back(t);
        }
        open = open_brackets(out.back());
    }
    return out;
}

// If `stmt` is an assignment `name = rhs`, return (name, rhs); else nullopt. Only the
// first '=' is considered, and it must be a plain assignment (not '=='/'<='/'>='/'!=')
// with an identifier LHS.
[[nodiscard]] auto as_assignment(std::string_view stmt)
    -> std::optional<std::pair<std::string_view, std::string_view>> {
    const auto pos = stmt.find('=');
    if (pos == std::string_view::npos) {
        return std::nullopt;
    }
    if (stmt.substr(pos).starts_with("==")) {
        return std::nullopt;
    }
    const std::string_view before = stmt.substr(0, pos);
    if (before.ends_with('!') || before.ends_with('<') || before.ends_with('>') || before.ends_with('=')) {
        return std::nullopt;  // '!=', '<=', '>='
    }
    const std::string_view lhs = trim(stmt.substr(0, pos));
    const std::string_view rhs = trim(stmt.substr(pos + 1));
    if (!is_identifier(lhs)) {
        return std::nullopt;
    }
    return std::pair{lhs, rhs};
}

// --- document block splitting ----------------------------------------------

enum class RawKind : std::uint8_t { prose, verbatim, cell };

struct RawBlock {
    RawKind kind{RawKind::prose};
    std::string text;  // prose text, verbatim block text, or cell source
};

[[nodiscard]] auto split_blocks(std::string_view md) -> std::vector<RawBlock> {
    std::vector<RawBlock> blocks;
    const std::vector<std::string_view> lines = split_lines(md);
    std::string prose;
    const auto flush_prose = [&] {
        if (!prose.empty()) {
            blocks.push_back(RawBlock{.kind = RawKind::prose, .text = prose});
            prose.clear();
        }
    };

    std::size_t i = 0;
    while (i < lines.size()) {
        const std::string_view t = trim(lines[i]);
        if (t == "```nimblecas") {
            flush_prose();
            ++i;
            std::string body;
            bool first = true;
            while (i < lines.size() && trim(lines[i]) != "```") {
                if (!first) {
                    body += '\n';
                }
                body.append(lines[i]);
                first = false;
                ++i;
            }
            if (i < lines.size()) {
                ++i;  // consume the closing fence
            }
            blocks.push_back(RawBlock{.kind = RawKind::cell, .text = std::move(body)});
        } else if (t.starts_with("```")) {
            flush_prose();
            std::string body(lines[i]);  // include the opening fence verbatim
            ++i;
            while (i < lines.size() && trim(lines[i]) != "```") {
                body += '\n';
                body.append(lines[i]);
                ++i;
            }
            if (i < lines.size()) {
                body += '\n';
                body.append(lines[i]);  // include the closing fence verbatim
                ++i;
            }
            blocks.push_back(RawBlock{.kind = RawKind::verbatim, .text = std::move(body)});
        } else {
            if (!prose.empty()) {
                prose += '\n';
            }
            prose.append(lines[i]);
            ++i;
        }
    }
    flush_prose();
    return blocks;
}

// --- HTML emission ---------------------------------------------------------

constexpr std::size_t kMaxShown = 100'000;  // bytes of a value shown as text

[[nodiscard]] auto html_escape(std::string_view s) -> std::string {
    std::string out;
    out.reserve(s.size());
    for (const char c : s) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            case '\'': out += "&#39;"; break;
            default: out += c; break;
        }
    }
    return out;
}

[[nodiscard]] auto render_cell(const CellResult& cell) -> std::string {
    std::string s = "<section class=\"ncas-cell\" data-from-cache=\"";
    s += cell.from_cache ? "true" : "false";
    s += "\"><pre class=\"ncas-input\"><code>";
    s += html_escape(cell.source);
    s += "</code></pre>";
    if (cell.error) {
        // The MathError message is engine text (no HTML metacharacters), escaped for
        // safety anyway.
        s += "<div class=\"ncas-error\">Error: ";
        s += html_escape(cell.message.empty() ? std::string{to_string_view(*cell.error)} : cell.message);
        s += "</div>";
    } else if (const auto graphic = cell.output ? cell.output->get<Graphic>() : std::nullopt;
               graphic && graphic->scene) {
        // The SVG writer escapes all text and uses no identifiers, so several stand in one page.
        const auto svg = graphics::to_svg(*graphic->scene);
        s += svg ? "<figure class=\"ncas-figure\">" + *svg + "</figure>"
                 : std::string{"<div class=\"ncas-error\">Error: the graphic cannot be drawn</div>"};
    } else if (cell.value) {
        // LaTeX is math for the host typesetter; it must NOT be HTML-escaped (its
        // backslashes/braces are meaningful and it never contains raw HTML specials).
        s += "<div class=\"ncas-output\">\\(";
        s += cell.latex;
        s += "\\)</div>";
    } else if (cell.output) {
        std::string shown = cell.output->to_string();
        if (shown.size() > kMaxShown) {
            shown.resize(kMaxShown);
            shown += " ...";
        }
        s += "<pre class=\"ncas-value\">" + html_escape(shown) + "</pre>";
    } else {
        s += "<div class=\"ncas-output\"></div>";  // empty cell (no statements)
    }
    s += "</section>";
    return s;
}

// --- the shared document driver --------------------------------------------

struct DocBlock {
    RawKind kind{RawKind::prose};
    std::string text;    // prose / verbatim text
    CellResult cell{};   // when kind == cell
};

// Execute every block of `md`, consulting `cache` when non-null. Always succeeds (cell
// errors are captured inside each CellResult); the Result wrapper is kept for API
// symmetry and any future hard-failure surface.
[[nodiscard]] auto execute_document(std::string_view md, std::optional<std::reference_wrapper<DocumentCache>> cache,
                                    std::optional<std::reference_wrapper<const Library>> library)
    -> Result<std::vector<DocBlock>> {
    Session session = library ? Session{library->get()} : Session{};
    const std::uint64_t revision = library ? library->get().revision() : 0;
    std::vector<DocBlock> out;
    for (const RawBlock& b : split_blocks(md)) {
        if (b.kind != RawKind::cell) {
            out.push_back(DocBlock{.kind = b.kind, .text = b.text, .cell = {}});
            continue;
        }
        if (cache) {
            const auto snap = session.referenced_bindings(b.text);
            std::size_t key = std::hash<std::string_view>{}(b.text);
            for (const auto& [name, value] : snap) {
                key = hash_combine(key, std::hash<std::string>{}(name));
                key = hash_combine(key, value_hash(value));
            }
            key = hash_combine(key, static_cast<std::size_t>(revision));
            if (auto hit = cache->get().lookup(key, b.text, snap, revision)) {
                session.apply_bindings(hit->delta);
                CellResult r = hit->result;
                r.from_cache = true;
                out.push_back(DocBlock{.kind = RawKind::cell, .text = {}, .cell = std::move(r)});
                continue;
            }
            auto [cr, delta] = session.execute_cell_tracked(b.text);
            cr.from_cache = false;
            cache->get().store(key, CachedCell{.source = std::string(b.text),
                                         .read_bindings = snap,
                                         .delta = delta,
                                         .result = cr,
                                         .library_revision = revision});
            out.push_back(DocBlock{.kind = RawKind::cell, .text = {}, .cell = std::move(cr)});
        } else {
            auto [cr, delta] = session.execute_cell_tracked(b.text);
            cr.from_cache = false;
            out.push_back(DocBlock{.kind = RawKind::cell, .text = {}, .cell = std::move(cr)});
        }
    }
    return out;
}

[[nodiscard]] auto render_html(const std::vector<DocBlock>& blocks) -> std::string {
    std::string html = "<div class=\"nimblecas-document\">";
    for (const DocBlock& b : blocks) {
        switch (b.kind) {
            case RawKind::prose:
                html += "<div class=\"ncas-prose\">";
                html += html_escape(b.text);
                html += "</div>";
                break;
            case RawKind::verbatim:
                html += "<pre class=\"ncas-verbatim\"><code>";
                html += html_escape(b.text);
                html += "</code></pre>";
                break;
            case RawKind::cell:
                html += render_cell(b.cell);
                break;
        }
    }
    html += "</div>";
    return html;
}

[[nodiscard]] auto cells_of(const std::vector<DocBlock>& blocks) -> std::vector<CellResult> {
    std::vector<CellResult> cells;
    for (const DocBlock& b : blocks) {
        if (b.kind == RawKind::cell) {
            cells.push_back(b.cell);
        }
    }
    return cells;
}

}  // namespace

// --- CachedCell --------------------------------------------------------------

auto CachedCell::matches(std::string_view src, const Bindings& snap, std::uint64_t revision) const -> bool {
    return source == src && library_revision == revision &&
           std::ranges::equal(read_bindings, snap, [](const auto& a, const auto& b) {
               return a.first == b.first && same_value(a.second, b.second);
           });
}

// --- Session ---------------------------------------------------------------

auto Session::value(std::string_view name) const -> std::optional<Value> {
    for (const auto& [n, v] : bindings_) {
        if (n == name) {
            return v;
        }
    }
    return std::nullopt;
}

auto Session::binding(std::string_view name) const -> std::optional<Expr> {
    const auto found = value(name);
    return found ? as_expression(*found) : std::nullopt;
}

auto Session::apply_bindings(const Bindings& delta) -> void {
    for (const auto& [name, value] : delta) {
        const auto found = std::ranges::find(bindings_, name, &Bindings::value_type::first);
        if (found != bindings_.end()) {
            found->second = value;
        } else {
            bindings_.emplace_back(name, value);
        }
    }
}

auto Session::set_binding(std::string name, Value value, Bindings& delta) -> void {
    apply_bindings({{name, value}});
    // In the delta of the cell the last write wins.
    const auto found = std::ranges::find(delta, name, &Bindings::value_type::first);
    if (found != delta.end()) {
        found->second = std::move(value);
    } else {
        delta.emplace_back(std::move(name), std::move(value));
    }
}

auto Session::substitute_bindings(const Expr& e) const -> Expr {
    Expr current = e;
    for (const auto& [name, value] : bindings_) {
        if (const auto expression = as_expression(value)) {
            current = substitute(current, Expr::symbol(name), *expression);
        }
    }
    return current;
}

auto Session::referenced_bindings(std::string_view src) const -> Bindings {
    // The names in the source, closed over the free symbols of the values bound to them.
    std::set<std::string> needed = identifiers_in(src);
    for (bool changed = true; changed;) {
        changed = false;
        for (const auto& [n, v] : bindings_) {
            if (!needed.contains(n)) {
                continue;
            }
            std::set<std::string> symbols;
            collect_symbols(v, symbols);
            for (const auto& s : symbols) {
                if (needed.insert(s).second) {
                    changed = true;
                }
            }
        }
    }
    Bindings out;
    for (const auto& binding : bindings_) {
        if (needed.contains(binding.first)) {
            out.push_back(binding);
        }
    }
    std::ranges::sort(out, {}, &Bindings::value_type::first);
    return out;
}

auto Session::eval_expr(const Expr& e) const -> Result<Expr> {
    // Root-level builtins dispatch to an engine call BEFORE the generic simplify.
    if (const auto fn = get_ref<FunctionNode>(e.node().value)) {
        const FunctionNode& f = fn->get();
        if (f.name == "diff") {
            if (f.args.size() != 2) {
                return make_error<Expr>(MathError::domain_error);  // wrong arity
            }
            const auto symbol = get_ref<SymbolNode>(f.args.back().node().value);
            if (!symbol) {
                return make_error<Expr>(MathError::domain_error);  // 2nd arg not a symbol
            }
            return differentiate(substitute_bindings(f.args.front()), symbol->get().name);
        }
        if (f.name == "simplify") {
            if (f.args.size() != 1) {
                return make_error<Expr>(MathError::domain_error);  // wrong arity
            }
            return simplify(substitute_bindings(f.args.front()));
        }
    }
    return simplify(substitute_bindings(e));
}

// A value that is no expression must not be taken for a free symbol.
auto Session::not_an_expression(const Expr& e) const -> std::optional<CallError> {
    std::set<std::string> used;
    collect_symbols(e, used);
    for (const auto& [name, value] : bindings_) {
        if (used.contains(name) && !as_expression(value)) {
            return CallError{MathError::domain_error,
                             std::format("{} is {} and cannot be part of an expression", name, value.kind())};
        }
    }
    return std::nullopt;
}

auto Session::evaluate(std::string_view text) const -> CallResult<Value> {
    const auto plain = [](MathError code) { return std::unexpected(CallError{code, {}}); };
    const auto parsed = parse(text);
    const auto call = parsed ? get_ref<FunctionNode>(parsed->node().value) : std::nullopt;
    const bool builtin = call && (call->get().name == "diff" || call->get().name == "simplify");
    if (!library_ || builtin) {
        if (!parsed) {
            return plain(parsed.error());
        }
        if (const auto bad = not_an_expression(*parsed)) {
            return std::unexpected(*bad);
        }
        const auto out = eval_expr(*parsed);
        return out ? CallResult<Value>{Value{*out}} : plain(out.error());
    }
    // Each name the statement uses stands for what substitution of the bindings makes of it,
    // as it does without a library.
    Library::Names names;
    for (const auto& [name, value] : referenced_bindings(text)) {
        if (!value.get<Expr>()) {
            names.emplace(name, value);
            continue;
        }
        const Expr substituted = substitute_bindings(Expr::symbol(name));
        if (const auto bad = not_an_expression(substituted)) {
            return std::unexpected(*bad);
        }
        const auto resolved = simplify(substituted);
        if (!resolved) {
            return plain(resolved.error());
        }
        names.emplace(name, Conversion<Expr>::to(*resolved));
    }
    return library_->get().evaluate(text, names);
}

auto Session::run_cell(std::string_view src, Bindings& delta) -> CellResult {
    CellResult cr;
    cr.source = std::string(src);
    for (const std::string& stmt : split_statements(src)) {
        const auto assignment = as_assignment(stmt);
        const auto value = evaluate(assignment ? assignment->second : std::string_view{stmt});
        cr.value.reset();
        cr.latex.clear();
        cr.output.reset();
        if (!value) {
            cr.error = value.error().code;
            cr.message = value.error().message;
            return cr;  // stop the cell; bindings from earlier statements persist
        }
        if (assignment) {
            set_binding(std::string(assignment->first), *value, delta);
        }
        cr.output = *value;
        cr.value = as_expression(*value);
        cr.latex = cr.value ? to_latex(*cr.value) : std::string{};
    }
    return cr;
}

auto Session::execute_cell(std::string_view src) -> Result<CellResult> {
    Bindings delta;
    return run_cell(src, delta);
}

auto Session::execute_cell_tracked(std::string_view src) -> std::pair<CellResult, Bindings> {
    Bindings delta;
    CellResult cr = run_cell(src, delta);
    return {std::move(cr), std::move(delta)};
}

// --- free functions --------------------------------------------------------

auto run_cells(std::string_view markdown) -> Result<std::vector<CellResult>> {
    auto blocks = execute_document(markdown, std::nullopt, std::nullopt);
    if (!blocks) {
        return make_error<std::vector<CellResult>>(blocks.error());
    }
    return cells_of(*blocks);
}

auto run_cells(std::string_view markdown, DocumentCache& cache)
    -> Result<std::vector<CellResult>> {
    auto blocks = execute_document(markdown, cache, std::nullopt);
    if (!blocks) {
        return make_error<std::vector<CellResult>>(blocks.error());
    }
    return cells_of(*blocks);
}

auto run_document(std::string_view markdown) -> Result<std::string> {
    auto blocks = execute_document(markdown, std::nullopt, std::nullopt);
    if (!blocks) {
        return make_error<std::string>(blocks.error());
    }
    return render_html(*blocks);
}

auto run_document(std::string_view markdown, DocumentCache& cache) -> Result<std::string> {
    auto blocks = execute_document(markdown, cache, std::nullopt);
    if (!blocks) {
        return make_error<std::string>(blocks.error());
    }
    return render_html(*blocks);
}

auto run_cells(std::string_view markdown, const Library& library) -> Result<std::vector<CellResult>> {
    return execute_document(markdown, std::nullopt, library).transform(cells_of);
}

auto run_cells(std::string_view markdown, DocumentCache& cache, const Library& library)
    -> Result<std::vector<CellResult>> {
    return execute_document(markdown, cache, library).transform(cells_of);
}

auto run_document(std::string_view markdown, const Library& library) -> Result<std::string> {
    return execute_document(markdown, std::nullopt, library).transform(render_html);
}

auto run_document(std::string_view markdown, DocumentCache& cache, const Library& library)
    -> Result<std::string> {
    return execute_document(markdown, cache, library).transform(render_html);
}

}  // namespace nimblecas::execdoc
