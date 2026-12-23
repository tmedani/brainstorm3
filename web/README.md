# Brainstorm in a web browser

A second interface for Brainstorm, in a web browser. The computation functions, the database and the
files are the same as in the desktop version. This version does not use Java.

    page (React, three.js)  <->  gateway (Node.js)  <->  MATLAB without Java and without windows

- `client`: the page
- `gateway`: connects the page with MATLAB, on this computer only. No other package is necessary.
- `contract/commands.json`: the commands that the page can send. Each one is in `toolbox/web/bst_web_commands.m`.
- `nojava`: replaces the Java classes and some functions. It is in the MATLAB path only for this interface.
- `tests`: tests with the real MATLAB
- `../toolbox/web`: the MATLAB side

## Requirements

- MATLAB R2024a or more recent. R2026b is the main version of the tests.
- Node.js 20.19 or more recent
- Chrome, Edge, Firefox or Safari, with WebGL 2. A graphics card is necessary for smooth 3D figures.

## Start

The first time, build the page:

```bash
cd web/client && npm ci && npm run build
```

Then type `brainstorm web` in MATLAB (or `brainstorm web local` for the local database), or in a terminal:

```bash
node web/gateway/src/main.js
```

`--help` gives the list of the options. A page opens in the web browser. Brainstorm stops with File > Quit, or
10 minutes after the last page is closed (never during a computation). The same Brainstorm can be open in 4 pages: they show
the same figures, time and selected channels.

Do not open the same database with the desktop version and the browser at the same time.

## What is available

Database explorer and its menus, recordings, sources on the cortex, surfaces, figures linked by the time and the
selected channels, processes, preferences, new protocol, new subject, plugins. For the other functions, the page
displays "not available in the browser yet".

Different from the desktop version:
- The zoom in time is centered on the mouse.
- The names of the channels are selected with a click on the name or on the signal.
- `Ctrl` + a letter is `Cmd` + the letter on macOS when the web browser does not use it.

## Safety

- The gateway accepts connections from this computer only (127.0.0.1).
- The page needs a key, different at each start. It is after the `#` in the address: it is never sent to a web site.
  Anyone with this address can use your Brainstorm: do not share it.
- The gateway refuses the requests of the other web sites, and the commands that are not in `commands.json`.

## Messages

Each message is one line of JSON. The large arrays follow the answer, in binary: `{"binary": {type, size, offset}}`.

- Command: `{"id": 1, "command": "tree.get", "params": {}}`
- Answer: `{"id": 1, "ok": true, "result": ..., "bytes": 0}` or `{"id": 1, "ok": false, "error": {message, identifier}}`
- Event, from MATLAB to all the pages: `{"event": "figure", ...}`. The list is in `client/src/api/types.ts`.
- Question of MATLAB: the event `question`. The other commands wait for its answer.

To add a command: `commands.json`, `bst_web_commands.m`, then a test in `tests/api`.

## Tests

```bash
cd web/gateway && npm test
```
```bash
cd web/client && npm test
```

The next tests use the real MATLAB. First, create a small database in a new folder:

```bash
BST_WEB_HOME=/tmp/bst_test matlab -nojvm -batch "cd web/tests/matlab; create_test_database('$PWD')"
```

The tests change this database: give them a copy.

```bash
BST_TEST_HOME=/tmp/bst_copy node --test web/tests/api/api.test.js
```

- `BST_TEST_MATLAB`: MATLAB program (default: `matlab`)
- `BST_TEST_HOME`: folder with the copy of the database
- `BST_TEST_ENGINE`: `chromium`, `firefox` or `webkit`, for `web/tests/e2e/e2e.test.js`. This test needs Playwright.
- `BST_TEST_BROWSER`: other program for the web browser, for example Google Chrome

The tests of the plugins use a local web site: nothing is downloaded, and nothing is sent to the statistics of Brainstorm.

## Icons

The icons are the icons of Brainstorm (`java/brainstorm.jar`), some of them courtesy of Denis Brunet (Cartool).
