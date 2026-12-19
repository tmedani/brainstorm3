# Assistant tab: developer guide

This page explains how the Assistant tab works and where to make changes. For how to *use* it, read [assistant_help.txt](assistant_help.txt) first. For the next steps, see the [development plan](development_plan.md).

## Overview

Brainstorm does not contain any AI. It starts a program installed by the user (`claude`, `codex`, `gemini` or `copilot`), displays it, and can give it access to the current Matlab session.

There are two independent choices:

```
   1. DISPLAY: how the user talks to the program

      Chat      bst_chat.js      <-- JSON messages (stdin/stdout) -->  claude -p ...  |  codex app-server  |  gemini --acp, copilot --acp
      Terminal  bst_terminal.js  <-- pseudo-terminal ------------- -->  claude         |  codex             |  gemini, copilot

   2. CONNECTION: how the program runs code in Brainstorm (optional)

      program  -- HTTP on 127.0.0.1 -->  bst_mcp.m                       ("Brainstorm server")
      program  -- stdin/stdout ------->  matlab-mcp-server --> Matlab    ("Matlab MCP Server")
```

The display does not know how the code is executed, and the servers do not know which display is used.

## Programs supported

All the programs are defined in `bst_assistant>GetPrograms`. The identifier (`Cli.Name`) is used in all the functions and in the preferences. `Protocol` selects the backend of the chat.

| Identifier | Program | Protocol (chat) | Free? |
|---|---|---|---|
| `claude` | Claude Code | `claude`: stream-json | No (free with some university licenses) |
| `codex` | Codex | `codex`: app-server | No (free with some university licenses) |
| `codex_local` | Codex with `--oss` and Ollama or LM Studio | `codex`, with `modelProvider` | Yes, and private |
| `gemini` | Gemini CLI | `acp`: Agent Client Protocol | Yes, Google account with a daily limit |
| `copilot` | GitHub Copilot CLI | `acp` | Free for students and teachers |

- `codex_local` is proposed only if `ollama` or `lms` is found (`FindLocalProvider`). In the chat, the model must always be set (`localModel`): otherwise Codex keeps its default cloud model, even with `modelProvider`. `model/list` returns the cloud models: the menu lists the models of Ollama (`/api/tags`) or LM Studio (`/v1/models`), read by `GetModels`.
- `copilot`: VS Code installs a launcher `copilot-shim/copilot` that only displays installation instructions. `FindAllCli` keeps it only if `copilot --version` works.
- Preferences: `AssistantCli` (program selected, `''` = first installed) and `AssistantModel` (one field per program, `''` = default model of the program). The model is passed with `--model` on the command line (`SetModel`), and changed during the conversation from the menu of the chat.
- Preferences `AssistantEffort` and `AssistantMode` (same structure). Lists in `GetEfforts` and `GetModes`; `GetEffort` and `GetMode` return `''` for any value not in these lists, so a modified preference file cannot select a mode without approvals. Command line (`SetModel`): Claude Code `--effort` and `--permission-mode`; Codex terminal `-c model_reasoning_effort=...`, `--ask-for-approval`, `--sandbox`. During the conversation: Claude Code control requests `apply_flag_settings {effortLevel}` (`get_settings` returns the value applied, in `applied.effort`) and `set_permission_mode`; Codex `effort`, `approvalPolicy` and `sandboxPolicy` in each `turn/start`, efforts of each model from `model/list` (`supportedReasoningEfforts`). Codex modes: default `on-request` + workspace write, "Ask first" `untrusted`, "Read only" `never` + read-only sandbox (with `on-request`, Codex asks to write outside the sandbox). Claude Code "Plan only": approving `ExitPlanMode` switches Claude Code to `default`, reported in a `system` message (`permissionMode`), displayed in the menu for this conversation only.

## Files

| File | Role |
|---|---|
| `toolbox/gui/panel_assistant.m` | The tab: toolbar, menus, start/stop, change of view |
| `toolbox/core/bst_assistant.m` | Everything without interface: find the program, build its command line, find a conversation, connect, download the libraries |
| `toolbox/core/bst_mcp.m` | The Brainstorm server (MCP over HTTP) |
| `toolbox/core/bst_skills.m` | The skills: copy to the workspace, menu "Skills", skills added by the user, check of the names used in the guides |
| `java/bst_chat.js` | The Chat: starts the program, reads its messages, draws the bubbles and the approval cards, attaches the files |
| `java/bst_terminal.js` | The Terminal: controls JediTerm and pty4j |
| `doc/assistant/AGENTS.md` | Instructions given to the AI: copied to the workspace every time the assistant starts |
| `doc/assistant/skills/` | Skills: guides opened by the AI only when it needs them. Rules to write them: [README](skills/README.md) |
| `doc/assistant/assistant_help.txt` | User guide, displayed by the Help menus (plain text, ASCII only) |
| `doc/assistant/development_plan.md` | Plan and future development, for the team |
| `doc/assistant/embedded_terminal.md` | Libraries of the Terminal: list, licenses, distribution |

Changes in the existing Brainstorm code are limited to:

| File | Change |
|---|---|
| `bst_get.m` | `UserAssistantDir` (workspace folder), `MatlabMcpExe` (path of the MathWorks program), `AssistantCli`, `AssistantModel`, `AssistantEffort`, `AssistantMode` (program, model, effort and mode selected) |
| `bst_set.m` | `MatlabMcpExe`, `AssistantCli`, `AssistantModel`, `AssistantEffort`, `AssistantMode` |
| `gui_brainstorm.m` | `'Assistant'` in the list of tabs (`panelList`) |
| `gui_hide.m` | Closing the tab calls `panel_assistant('Close')` |

### Why JavaScript?

The two `.js` files do not run in a browser. They are executed by **Nashorn**, the JavaScript engine included in Java 8, and use standard Java/Swing classes. Advantages: nothing to compile, no new `.jar` in Brainstorm, and the interface runs on the Java threads, so it stays available while Matlab is busy.

Nashorn was removed from Java 15. `bst_assistant('IsTerminalSupported')` tests if it is available; otherwise, the assistant opens in a system terminal.

## What happens when the user clicks on "Open the chat"

1. `panel_assistant('Start', 'chat')`
2. `bst_assistant('FindCli')` finds the program: the one selected by the user (`AssistantCli`), or the first installed in the order of `GetPrograms`.
3. `bst_assistant('CreateEngine', 'chat')` loads `java/bst_chat.js`.
4. `bst_assistant('SetView', ...)` sets the arguments for this view; `ConnectCli` adds the MCP server, if the user connected it.
5. `bst_assistant('GetWorkspace')` updates `AGENTS.md` in the workspace, and `bst_skills('Update')` updates the skills.
6. `create()` returns a Swing panel, displayed in the tab. `launch()` starts the program.
7. The program sends messages → `receiveLine()` → `receive()` of the backend → bubbles and cards.

### Changing the view

The program needs different arguments in each view, so it is restarted with the identifier of the conversation: `panel_assistant('Start', view, 1)`. `bst_assistant('FindSession')` finds the file saved by the program, and checks if the user opened another conversation in the terminal.

| | Conversation files | Continue |
|---|---|---|
| `claude` | `~/.claude/projects/<folder>/<id>.jsonl` | `--resume <id>` |
| `codex`, `codex_local` | `~/.codex/sessions/<year>/<month>/<day>/rollout-*-<id>.jsonl` | message `thread/resume` (chat), `codex resume <id>` (terminal) |
| `gemini`, `copilot` | Not read by Brainstorm | Chat restarted (change of model, "Restart"): message `session/load`, if the program supports it. Not continued when changing the view |

### What is distributed with Brainstorm

| | In the package? | Reason |
|---|---|---|
| `bst_mcp.m` (Brainstorm server) | Yes, turned off by default | One Matlab file, without library or third-party license |
| `bst_chat.js`, `bst_terminal.js` | Yes | Same |
| Terminal libraries | No, downloaded after confirmation | License of pty4j: see [embedded_terminal.md](embedded_terminal.md) |
| MathWorks server, `claude`, `codex`, `gemini`, `copilot`, Ollama, LM Studio | No, installed by the user | Developed and distributed by others |

The Brainstorm server should stay in the package: it runs inside the Matlab session, uses Brainstorm functions (`bst_progress`, `bst_get`), and functions cannot be added to the compiled version after its compilation. Distributing it as a plugin would require a separate installation, and would probably not work in the compiled version.

**Before an official release:** `bst_mcp.m` lets a connected program execute any code with the rights of the user. The maintainers of Brainstorm should review this file, and test it in the compiled version.

### Session state

Saved with `setappdata(0, ...)`:

| Name | Content |
|---|---|
| `BstAssistant` | Current assistant: `jEngine`, `jTerm` (displayed component), `jFrame` (separate window), `View`, `CliName` (identifier of the program), `SessionId`, `StartTime` |
| `BstAssistantConnect` | Current connection: `Mode`, `Label`, `Url`, `Key`, `Program` |
| `BstMcpServer` | Brainstorm server: socket, timer, key, last result |
| `BstAssistantLoader` | Java class loader of the terminal libraries: created once per Matlab session |

## Skills

A skill is a folder with a file `SKILL.md`. The AI always sees its description, and reads the rest only when the question needs it.

| Folder | Content |
|---|---|
| `doc/assistant/skills/<name>/` | Skills of Brainstorm, included in the package (and in the compiled version) |
| `<workspace>/skills/<name>/` | Skills of the user |
| `<workspace>/.claude/skills/` | Copy of both, read by Claude Code |
| `<workspace>/.agents/skills/` | Copy of both, read by Codex. Gemini CLI and Copilot CLI: according to their documentation, not tested |

- `bst_skills('Update')` is called every time the assistant starts, and copies only what changed (about 0.2 s).
- The copied folders contain the file `copied_by_brainstorm.txt`. Only these folders are replaced or deleted: the ones added by hand are never modified.
- Same name: the skill of Brainstorm is used. `bst_skills('Install')` refuses a name that already exists.
- A skill can contain programs, or instructions that the user does not want: `bst_skills('Add')` always displays its text and the list of its files before copying it. Keep this step.
- The user explanation is section 9 of `assistant_help.txt`. The menu **Skills > What are skills?** displays only this section (`bst_skills('Help')`): its title must start with `SKILLS`.
- `AGENTS.md` also lists the guides, by topic: without this list, a small model rarely opens them.

## Messages exchanged by the chat

One JSON object per line. Only the main messages are listed here.

| | `claude` (`claudeBackend`) | `codex` (`codexBackend`) | `gemini`, `copilot` (`acpBackend`) |
|---|---|---|---|
| Interface | `claude -p --input-format stream-json --output-format stream-json --permission-prompt-tool stdio` | `codex app-server` (JSON-RPC) | `gemini --acp`, `copilot --acp --stdio` (JSON-RPC 2.0) |
| Start | `system` (`init`) | `initialize`, `thread/start` or `thread/resume` | `initialize`, `session/new` or `session/load` |
| Send a message | `user` | `turn/start` | `session/prompt` |
| Text received | `stream_event`, then `assistant` | `item/agentMessage/delta`, then `item/completed` | `session/update` (`agent_message_chunk`) |
| Actions | `tool_use` | `item/started`, `item/completed` | `session/update` (`tool_call`, `tool_call_update`) |
| Approval | `control_request` (`can_use_tool`) → `control_response` (`allow` or `deny`) | `item/.../requestApproval` → `accept` or `decline`; MCP tools: `mcpServer/elicitation/request` | `session/request_permission` → option `allow_once` or `reject_once` |
| Change the model | `control_request` (`set_model`) | `model` in `turn/start` | `session/set_config_option` (option of category `model`), or `session/set_model` (older versions). Otherwise: restart with `--model` |
| Change the effort | `control_request` (`apply_flag_settings`, `effortLevel`) | `effort` in `turn/start` | Not proposed |
| Change the mode | `control_request` (`set_permission_mode`) | `approvalPolicy` and `sandboxPolicy` in `turn/start` | Not proposed |
| Attached files | `image` and `document` blocks (base64) in `user` | `localImage` in `turn/start` (not with `codex_local`) | `image` in `session/prompt`, if `promptCapabilities.image` |
| Connection to Brainstorm | Command line (`ConnectCli`) | Command line (`ConnectCli`) | `mcpServers` in `session/new` (`GetAcpServers`) |
| Interrupt | `control_request` (`interrupt`) | `turn/interrupt` | `session/cancel`, and `cancelled` for the pending approvals |
| End of the answer | `result` | `turn/completed` | Answer to `session/prompt` (`stopReason`) |

Documentation: [Claude Code](https://code.claude.com/docs), [Codex app-server](https://developers.openai.com/codex/app-server), [Agent Client Protocol](https://agentclientprotocol.com) (version 1), [Gemini CLI](https://geminicli.com/docs/cli/acp-mode/), [Copilot CLI](https://docs.github.com/en/copilot/reference/copilot-cli-reference/acp-server). To get the exact format for your version of Codex: `codex app-server generate-json-schema --out <folder>`.

Names of the default model and effort in the menus (`showDefault`): Claude Code returns them in `get_settings` (`applied.model`, `applied.effort`), before the first message and without using the plan; asked again after each change (`askSettings`). Codex: `model` in the answer to `thread/start`, and `defaultReasoningEffort` in `model/list`. ACP: current model of the session. If the program does not report them, the menus display "Default model" and "Default effort".

Attached files are copied to `<workspace>/attachments/` (`attachFiles`), and always listed at the end of the text of the message, so that every program can open them, also later in the conversation and in the Terminal. Only images and PDF smaller than `MAX_INLINE` are also sent in the message; the other files are read by the program from their name.

The ACP backend does not provide files or terminals to the program (`clientCapabilities.fs` and `terminal` are false): the program uses its own tools, and asks for the approval of the user.

Tested with `claude` 2.1 and `codex` 0.178. **Codex and Copilot CLI describe their interface as experimental**: if the chat stops working after an update, start here. `gemini` and `copilot`: tested only with a simulated ACP program (see "What to check after a change"), not with the real programs yet.

## Rules to keep when making changes

**Security**
- Approval is real: the program waits for the answer. Send "allow" only from a click on **Approve**, never by default, after a delay or because of an error.
- The approval card always displays the complete code (`isFull` in `codeBox`). Do not shorten it.
- Never connect automatically: the user accepts for each session.
- The Brainstorm server can execute any code. Keep all its protections: address 127.0.0.1 only, random key, web pages refused (`Origin`), name of the host checked.
- Pass the key with the environment variables, not on the command line, which is visible to other programs. Exceptions: the chat of `gemini` and `copilot` receives it in the messages (`session/new`, not visible to other programs); the terminal of `copilot` reads it from `<home>/.brainstorm/assistant_mcp_copilot.json`, readable only by the user on Linux/macOS, rewritten every time.
- Do not modify the configuration files of the user (`~/.claude`, `~/.codex`, `~/.gemini`, `~/.copilot`). Gemini CLI reads the settings of the workspace instead (`<workspace>/.gemini/settings.json`, written by `WriteGeminiSettings`): `AGENTS.md` as instructions, and the servers in the terminal.

**Licenses and accounts**
- Run the original program, with the account of the user. Do not read, save or ask for passwords or keys.
- Read the terms of [Anthropic](https://code.claude.com/docs/en/legal-and-compliance), [OpenAI](https://developers.openai.com/codex/app-server), Google (Gemini CLI) and GitHub (Copilot CLI) before changing how the users sign in, or before an official release.
- Free accounts may let the provider use the messages to train its models (example: Gemini CLI with a personal Google account): the user guide must keep saying it.

**Code**
- Change the existing Brainstorm files as little as possible (list in [Files](#files)): write the new code in new functions, in the files of the assistant.
- `bst_chat.js`: modify the interface only from the Swing thread (`onSwing`, or `SwingUtils.invokeLater`).
- Nashorn supports ECMAScript 5 only: no `let`, `const`, `=>` or `` `templates` ``.
- Matlab cannot use the Java objects of the terminal libraries: return only text or standard Swing components. Errors are returned as text: `'ERROR: ...'`.
- `bst_mcp.m`: use only the functions available in the Matlab Runtime (compiled version), and never wait in the timer.

## How to...

| To change | Where |
|---|---|
| The instructions given to the AI | `doc/assistant/AGENTS.md` |
| The skills | `doc/assistant/skills/`, then `bst_skills('Check')` |
| The colors of the chat | `COL`, at the top of `bst_chat.js` |
| The fonts of the chat | `FONT_TEXT` and `FONT_CODE` in `bst_chat.js`. Always create them with `getFont()`: with `new Font()`, the characters missing in the font (example: ✓, Chinese) are displayed as empty squares |
| The look of the buttons, menus and scroll bars | `button()`, `flatMenu()`, `flatScroll()`, `paintRound()` in `bst_chat.js` |
| The starter buttons of the chat | `showWelcome()` in `bst_chat.js` |
| The title and content of an approval card | `describeTool()` in `bst_chat.js` |
| A chat button that calls Matlab | `callMatlab('name')` in `bst_chat.js`, and a `case 'name'` in `panel_assistant>ChatAction` |
| The toolbar or the menus | `CreatePanel`, `ShowOptionsMenu`, `ShowConnectMenu` in `panel_assistant.m`. The default width of the tab is small: check that all the buttons are visible |
| The programs, their labels and arguments | `GetPrograms`, `SetView`, `ConnectCli` in `bst_assistant.m` |
| The models of the menu | `GetModels` in `bst_assistant.m` (first list), and `setModels()` in `bst_chat.js` (list sent by the program) |
| The attached files: limits, types | `MAX_ATTACH`, `MAX_INLINE`, `IMAGE_TYPES`, `attachFiles()` and `send` of each backend in `bst_chat.js` |
| The efforts and modes of the menus | `GetEfforts` and `GetModes` in `bst_assistant.m`; `setEfforts()`, `setModes()` and `layoutOptions()` in `bst_chat.js`. Never add a mode without approvals |
| The versions of the terminal libraries | `GetTerminalLibs` in `bst_assistant.m` (address and SHA-256), and `embedded_terminal.md` |

### Add a tool to the Brainstorm server

In `bst_mcp.m`:
1. `GetTools`: add the name, the description and the input arguments. The description is what the AI reads to decide when to use the tool.
2. `CallTool`: add a `case` that returns the text result. If the tool can modify something, call `GetBusyReason` first, as `run_code` does.

Then add a title for its approval card in `describeTool()` (`bst_chat.js`), and explain the tool in `AGENTS.md`.

### Add another assistant

If the program supports the Agent Client Protocol (`--acp` or similar), no new backend is needed:
1. `bst_assistant.m`: add it in `GetPrograms` with `Protocol = 'acp'`, and its arguments in `SetView` (chat and terminal), `ConnectCli` (terminal only), `SignIn` and `GetModels`.
2. `bst_get.m`: add its identifier in the default value of `AssistantModel`, `AssistantEffort` and `AssistantMode`. Efforts and modes are not proposed for ACP programs (`GetEfforts` and `GetModes` return empty lists: no menu).
3. `assistant_help.txt`: sections 2 and 6.

Otherwise, also write a function like `claudeBackend()` in `bst_chat.js`, with `start`, `send`, `interrupt`, `setModel`, `receive`, `request` and `history` (optional: `setEffort`, `setMode`, `listEfforts`), and select it with `Protocol` in `launch()`.

### Add another connection option

In `bst_assistant.m`: `GetConnectModes` (label and tooltip of the menu), `Connect` and `ConnectCli`.

## Debugging

After changing a `.js` file: stop the assistant and start it again, no need to restart Matlab.

```matlab
% Text of the conversation displayed in the chat
s = getappdata(0, 'BstAssistant');
disp(char(s.jEngine.invokeFunction('getText', {})))

% Attach a file to the next message of the chat
s.jEngine.invokeFunction('attachFiles', {'C:\data\figure.png'});

% Command line used for the chat
Cli = bst_assistant('SetView', bst_assistant('FindCli'), 'chat', char(java.util.UUID.randomUUID()), 0);
disp(strjoin(Cli.Command, ' '))

% Start the Brainstorm server alone, to test it with another MCP client
sServer = bst_mcp('Start')
bst_mcp('Stop')
```

- Errors while processing a message are written on the Java error output, with the prefix `BST> Assistant:`.
- The code executed by the Brainstorm server is displayed in the Matlab command window.

### What to check after a change

Test with a copy of your data, with each program installed (`claude`, `codex`, `codex_local`, `gemini`, `copilot`):

1. **Approve:** nothing happens before the click, and the action is executed after.
2. **Reject:** nothing is executed, and the assistant is informed.
3. **Stop** during an answer, then send another message.
4. Chat → Terminal → Chat: the conversation continues, with all the messages.
5. Connect with each server, and execute `disp(bst_get('Version'))`.
6. Send a message while Matlab is computing: the chat still answers.
7. Close the tab: the program and the server are stopped.
8. Change the model in the menu of the chat, and send a message: the answer uses the new model.
9. "Switch to ..." in the menu of the chat, and "Program: ..." in the arrow menu.
10. Attached files: an image and a PDF with the button, an image with Ctrl+V, files dropped on the chat; the assistant reads them; "remove" before sending; text copied from a document is still pasted as text.
11. Effort and mode menus: change them during a conversation; "Plan only" changes nothing before the plan is approved; "Read only" (Codex) changes nothing.
12. Separate window: move the assistant out and back, with the button and by closing the window; the conversation continues.
13. Skills: ask a question on one of the topics, the action "Use the skill: ..." is displayed (some programs read the file directly: "Read SKILL.md"). Menu "Skills": add a skill, start a new conversation, use it, delete its folder.
14. Narrow tab: all the buttons of the toolbar and the three menus of the chat are visible.

Without the program, the ACP backend can be tested with a simulated program: a small Node.js script that answers `initialize`, `session/new`, `session/load`, `session/prompt` (with a `session/request_permission`) and `session/set_config_option`, launched with `launch()` in place of `gemini --acp`.

**Tested:** Windows 11, Matlab R2024a (`claude`, `codex`) and R2024b (`claude`). Effort and mode menus: Matlab R2024a, `claude` 2.1.351 and `codex` 0.178. Attached files: Matlab R2024a, `claude` (image, PDF, text file) and `codex` (image); drag and drop not tested automatically. Skills: Matlab R2024a, `claude` in the chat, `codex` on the command line; window "Add the skill" tested with a simulated answer. ACP backend: simulated program only. **Not tested yet:** real `gemini` and `copilot`, `codex_local` with Ollama or LM Studio running, macOS, Linux, other versions of Matlab, compiled version, real sign-in procedure from the chat.
