# `nimblecas.mcp` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/mcp/mcp.cppm`, `src/mcp/mcp.cpp`; program: `tools/nimblecas_mcp.cpp`

A Model Context Protocol server, so that an agent can find the functions of NimbleCAS and compute with
them.

## Use

Build the target `nimblecas_mcp` and register the program with the client. It speaks JSON-RPC 2.0 on
standard input and output, one message to a line. For Claude Code:

```
claude mcp add nimblecas -- /path/to/build/nimblecas_mcp
```

For a client with a configuration file:

```json
{ "mcpServers": { "nimblecas": { "command": "/path/to/build/nimblecas_mcp" } } }
```

## Tools

| Tool | Argument | Result |
|---|---|---|
| `search_functions` | `query`, `limit` | functions that contain every word, best first, and whether text can call them |
| `describe_function` | `name` | signature, conditions, kinds of arguments, reference page; for a module, everything in it |
| `evaluate` | `text` | the value of an expression or call, and whether it is exact; a plot or diagram also as a PNG image |
| `run_document` | `markdown` | the document executed by [`execdoc`](execdoc.md) with the library, as HTML with inline SVG |

The resources `nimblecas://module/<name>` give the description of each module.

```
search_functions  {"query": "partition count"}
describe_function {"name": "bigcombinatorics.partition_count"}
evaluate          {"text": "bigcombinatorics.partition_count(100)"}   ->  190569292, exact
```

What can be called is described in [`standard_library`](standard_library.md), the syntax in
[`library`](library.md), and the search in [`catalog`](catalog.md). All three are generated from the
interfaces, so a new function appears here without further work.

## Guidance for agents

- Search before you conclude that a function is missing: 3,000 declarations are listed.
- Write numbers as text: `1/3` and `0.1` are exact. `"exact": false` means that floating-point
  arithmetic was used.
- An error (`"isError": true`) is an answer: NimbleCAS cannot give a correct value for this input. The
  message names the argument that does not fit.

## Limits

- `McpOptions` sets the limits: 20 seconds for a call, 4 MB for a request, 400 KB for a result, and
  4 MB for a picture or a rendered document.
- A call past its time limit is abandoned, not stopped: it keeps a processor and its memory until it
  ends. After three such calls the server refuses to compute until one ends or it is restarted.
- Memory is not limited.
- Requests are handled one after another. Cancellation and progress are not supported.
- The tools only compute. None reads or writes a file, uses the network or starts a program.
- Protocol versions: 2025-06-18, 2025-03-26, 2024-11-05.

## Embedding

`McpServer::handle` turns one message into its reply and does no input or output, so another transport
can use it.
