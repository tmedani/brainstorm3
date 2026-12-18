# Assistant tab: developer guide

This page explains how the Assistant tab works and where to make changes. The tab is added in several steps: this guide describes the parts that are already in the code, and is completed with each step.

## Overview

Brainstorm does not contain any AI. It starts a program installed by the user (`claude` or `codex`), displays it, and can give it access to the current Matlab session.

There are two independent choices:

```
   1. DISPLAY: how the user talks to the program

      Terminal  bst_terminal.js  <-- pseudo-terminal ------------- -->  claude         |  codex

   2. CONNECTION: how the program runs code in Brainstorm (optional)

      program  -- HTTP on 127.0.0.1 -->  bst_mcp.m                       ("Brainstorm server")
```

The display does not know how the code is executed, and the servers do not know which display is used.

## Files

| File | Role |
|---|---|
| `toolbox/core/bst_mcp.m` | The Brainstorm server (MCP over HTTP) |
| `java/bst_terminal.js` | The Terminal: controls JediTerm and pty4j |
| `doc/assistant/embedded_terminal.md` | Libraries of the Terminal: list, licenses, distribution |

Changes in the existing Brainstorm code are limited to:

| File | Change |
|---|---|
| `bst_get.m` | `UserAssistantDir` (workspace folder), `MatlabMcpExe` (path of the MathWorks program) |
| `bst_set.m` | `MatlabMcpExe` |

### Why JavaScript?

`bst_terminal.js` does not run in a browser. It is executed by **Nashorn**, the JavaScript engine included in Java 8, and uses standard Java/Swing classes. Advantages: nothing to compile, no new `.jar` in Brainstorm, and the interface runs on the Java threads, so it stays available while Matlab is busy.

Nashorn was removed from Java 15. On these versions, the assistant will open in a system terminal instead.

## What is distributed with Brainstorm

| | In the package? | Reason |
|---|---|---|
| `bst_mcp.m` (Brainstorm server) | Yes, turned off by default | One Matlab file, without library or third-party license |
| `bst_terminal.js` | Yes | Same |
| Terminal libraries | No, downloaded after confirmation | License of pty4j: see [embedded_terminal.md](embedded_terminal.md) |
| MathWorks server, `claude`, `codex` | No, installed by the user | Developed and distributed by others |

The Brainstorm server should stay in the package: it runs inside the Matlab session, uses Brainstorm functions (`bst_progress`, `bst_get`), and functions cannot be added to the compiled version after its compilation. Distributing it as a plugin would require a separate installation, and would probably not work in the compiled version.

**Before an official release:** `bst_mcp.m` lets a connected program execute any code with the rights of the user. The maintainers of Brainstorm should review this file, and test it in the compiled version.

### Session state

Saved with `setappdata(0, ...)`:

| Name | Content |
|---|---|
| `BstMcpServer` | Brainstorm server: socket, timer, key, last result |

## Rules to keep when making changes

**Security**
- Never connect automatically: the user accepts for each session.
- The Brainstorm server can execute any code. Keep all its protections: address 127.0.0.1 only, random key, web pages refused (`Origin`), name of the host checked.
- Pass the key with the environment variables, not on the command line, which is visible to other programs.

**Code**
- Nashorn supports ECMAScript 5 only: no `let`, `const`, `=>` or `` `templates` ``.
- Matlab cannot use the Java objects of the terminal libraries: return only text or standard Swing components. Errors are returned as text: `'ERROR: ...'`.
- `bst_mcp.m`: use only the functions available in the Matlab Runtime (compiled version), and never wait in the timer.

## How to...

| To change | Where |
|---|---|
| The tools of the Brainstorm server | `GetTools` and `CallTool` in `bst_mcp.m` (see below) |

### Add a tool to the Brainstorm server

In `bst_mcp.m`:
1. `GetTools`: add the name, the description and the input arguments. The description is what the AI reads to decide when to use the tool.
2. `CallTool`: add a `case` that returns the text result. If the tool can modify something, call `GetBusyReason` first, as `run_code` does.

## Debugging

```matlab
% Start the Brainstorm server alone, to test it with another MCP client
sServer = bst_mcp('Start')
bst_mcp('Stop')
```

- The code executed by the Brainstorm server is displayed in the Matlab command window.

**Tested:** Windows 11, Matlab R2024a and R2024b, as part of the complete Assistant tab. **Not tested yet:** macOS, Linux, other versions of Matlab, compiled version.
