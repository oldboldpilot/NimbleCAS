# `nimblecas.mcp` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mcp/mcp.cppm`, `src/mcp/mcp.cpp`, `src/mcp/reference.cpp`; generated: `src/mcp/pages.cpp`; program: `tools/nimblecas_mcp.cpp`

A Model Context Protocol (MCP) server. It lets an agent find the functions of NimbleCAS and call
them. The protocol is JSON-RPC 2.0: each request is one line of JSON, and each reply is one line.

## Use

Build the target `nimblecas_mcp` and register the program with the client. A client that takes a command
line registers it with the path of the program, for example `/path/to/build/nimblecas_mcp`. A client
with a configuration file uses this form:

```json
{ "mcpServers": { "nimblecas": { "command": "/path/to/build/nimblecas_mcp" } } }
```

The program reads standard input one line at a time, and writes each reply to standard output with
a line break. It calls `McpServer::handle` for each line.

## Tools

| Tool | Argument | Result |
|---|---|---|
| `list_areas` | none | the areas of mathematics and computing that NimbleCAS covers, each with its modules. |
| `list_features` | `of`: an area, a module or a question in words | for an area: its modules with a summary and groups of functions; for a module: each group with its functions and what they are used for, the limits, the tests and the page; for a question: the groups of functions that answer it. |
| `describe_function` | `name`: `function`, `module.function`, `Class::member` or a module | the signature, the description, the kinds of the arguments, what can be given by name, and the reference page. For a module name, everything that the module exports. |
| `find_similar` | `text` (a name, or a C++ declaration with its comment), `limit` (1 to 50, default 8) | declarations that may do the same, most alike first, with a likeness from 0 to 1. From 0.66 on the first may do the same. A name that exists comes first, with 1. |
| `search_functions` | `query` (a question in words), `limit` (1 to 100, default 15) | functions that answer it, best first, found by meaning as [`catalog`](catalog.md) describes; of overloads, one. `callable` says whether `evaluate` can call the function. An out-of-range limit is an error (-32602). |
| `read_reference` | `topic` (a question, a module or the name of a page such as `guides/physics`), `section` (the title of a section or a question about the page, optional) | with no section: the start of the page and the titles of its sections, or all of a short page; with the title of a section: that section, at most 20000 characters; with a section by a question: the section that answers it. With a question as the topic and no section: the section of all pages that answers it, at most about 3000 characters. |
| `evaluate` | `text` | the value of an expression or a call, and whether it is exact (`exact`). A figure of `plot`, `charts`, `field_plots`, `space_plot`, `diagram`, `control_plots` or `draw` is also returned as a PNG image. |
| `run_document` | `markdown` | the document run by [`execdoc`](execdoc.md) with the standard library, as HTML with inline SVG. |

The protocol versions are 2025-06-18, 2025-03-26 and 2024-11-05. A client that asks for another version is given 2025-06-18.

The syntax of the text in `evaluate` is described in [`library`](library.md). What can be called is
described in [`standard_library`](standard_library.md), and the search is described in
[`catalog`](catalog.md). Every figure function is shown in the gallery at [`../guides/gallery.md`](../guides/gallery.md).

## Resources

| Resource | Meaning |
|---|---|
| `nimblecas://module/<name>` | what the module exports, with signatures; `<name>` is as in `import nimblecas.<name>;`. |
| `nimblecas://area/<name>` | the modules of the area with their groups of functions. A space is encoded as `%20`. |
| `nimblecas://reference/<name>` | the whole page as Markdown, where `<name>` is a module such as `fft`, or a guide such as `guides/physics`. |

`resources/list` returns 200 at a time, with `nextCursor` for the next ones, and `resources/templates/list` the three forms above. An unknown URI gets the error `-32002`, a wrong cursor `-32602`.

The pages are compiled into the server, so it reads no file. `python scripts/catalog.py write` writes their list,
`src/mcp/pages.cpp`, when a page comes or goes.

## From a question to a result

To answer a question, an agent follows one of these paths. The answers of the tools that search and list end with a line
`Next:`, which names the next step.

**Path 1: By area or module**
1. `list_areas` returns all areas and their modules.
2. `list_features` with the module returns its functions and what they do.
3. `describe_function` with the function returns its full signature.
4. `evaluate` calls the function.

**Path 2: By search**
1. `search_functions` with the question returns functions that answer it.
2. `describe_function` with the function returns its full signature.
3. `evaluate` calls the function.

**Path 3: By reading**
1. `read_reference` with a question returns the section of all pages that answers it.
2. `list_features` with the module returns its functions.

**Other uses**
- `find_similar` before you write a function: what the library has already.
- `read_reference` with a module name and an optional section: a page or a section of it.

## Guidance for agents

- Search before you conclude that a function is missing.
- Write numbers as text: `1/3` and `0.1` are exact. `"exact": false` means that floating-point
  arithmetic was used.
- An error (`"isError": true`) is an answer: NimbleCAS cannot give a correct value for this input. The
  message names the argument that does not fit.

## Errors and limits

`McpOptions` sets the limits. Its defaults:

| Member | Default | Meaning |
|---|---|---|
| `time_limit` | 20 seconds | the time for one tool call |
| `max_message` | 4000000 bytes | the size of one request; a larger one is refused |
| `max_result` | 400000 bytes | the size of one result; a longer one is an error |
| `max_picture` | 4000000 bytes | the same for a picture (PNG) or a rendered document |
| `max_abandoned` | 3 | the number of abandoned calls that may run at one time |

- A call past its time limit is abandoned, not stopped. It keeps a processor and its memory until it
  ends. While `max_abandoned` abandoned calls are still running, the tools that compute refuse further
  work, and the reply says to restart the server. `abandoned()` gives the number of calls still running.
- The tools only compute. None reads or writes a file, uses the network or starts a program.
- A message that is not JSON, or is not a request, gets a JSON-RPC error: `-32700` for text that is not JSON,
  `-32600` for an invalid request, `-32601` for an unknown method, and `-32602` for bad parameters.
  An unknown resource gets `-32002`.

## Embedding

`McpServer::handle` turns one message into its reply and does no input or output, so another transport
can use it. It returns nothing for a notification or for a response.

```cpp
import nimblecas.standard_library;

McpServer server(standard_library());
const auto reply = server.handle(R"({"jsonrpc":"2.0","id":7,"method":"tools/call","params":{"name":"evaluate","arguments":{"text":"bigcombinatorics.binomial(100, 50)"}}})");
```

The library given to `McpServer` must outlive the process, because an abandoned call may still use it.

## Example

This is the test `tools` in `tests/mcp_tests.cpp`. The call of `evaluate` returns:

```
{"text":"100891344545564193334812497256", "exact":true, "isError":false, ...}
```

`json_string(text)` gives the JSON text of a string, with quotes. Bytes that are not valid UTF-8 become U+FFFD.

## See also

- [`nimblecas.library`](library.md), [`nimblecas.execdoc`](execdoc.md), [`nimblecas.catalog`](catalog.md)
- [Documentation hub](../Index.md)
