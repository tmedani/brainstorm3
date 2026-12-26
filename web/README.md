# Brainstorm in a web browser

A second interface for Brainstorm, in a web browser. The computation functions, the database and the
files are the same as in the desktop version. This version does not use Java.

**For users: read the [user guide](GUIDE.md)**: start, settings, 3D graphics, messages of MATLAB, limits, problems, questions. This file is for developers.

**To change the interface: read the [developer manual](DEVELOP.md)**: nine lessons, from a button in a panel to a new type of control.

    page (React, three.js)  <->  gateway (Node.js)  <->  MATLAB without Java and without windows

- `client`: the page
- `gateway`: connects the page with MATLAB, on this computer only. No other package is necessary.
- `contract/commands.json`: the commands that the page can send. Each one is in `toolbox/web/bst_web_commands.m`.
- `nojava`: replaces the Java classes and some functions. The panels of Brainstorm run on these virtual controls.
- `graphics`: replaces the graphics functions of MATLAB. The figures of Brainstorm run on these virtual figures.
  `nojava` and `graphics` are in the MATLAB path only for this interface.
- `examples`: files of the lessons of the developer manual. They are not in the MATLAB path.
- `tests`: tests with the real MATLAB
- `../toolbox/web`: the MATLAB side

## Requirements

- MATLAB R2024a or more recent. R2026b is the main version of the tests.
- Node.js 20.19 or more recent, with npm (included in the installer of https://nodejs.org)
- An Internet connection for the first start
- Chrome, Edge, Firefox or Safari, with WebGL 2. A graphics card is necessary for smooth 3D figures.

### Remote computer

In a remote desktop without graphics card (VNC), Chrome refuses the 3D figures and Firefox draws them slowly. It is faster to use the web browser of your own computer:

1. On the remote computer: `node web/gateway/src/main.js --no-open --port 8500`. It displays an address with a key: do not share it.
2. On your computer: `ssh -L 8500:127.0.0.1:8500 user@remote`, and then open this address in your web browser.

## Start

Type `brainstorm web` in MATLAB (or `brainstorm web local` for the local database), or in a terminal:

```bash
node web/gateway/src/main.js
```

At the first start, the page is built: this downloads its packages from the Internet, in `web/client/node_modules`. It is built again
when its source code changed, for example after `git pull`. To build it without starting Brainstorm: `node web/gateway/src/build_page.js`.

`--help` gives the list of the options. A page opens in the web browser. Brainstorm stops with File > Quit, or
10 minutes after the last page is closed (never during a computation). The same Brainstorm can be open in 4 pages: they show
the same figures, time and selected channels.

The same database can be open in two windows (desktop and browser), but do not work on the same protocol in both: each window has
its own list of files. Both versions display a warning when the other one is already open; the desktop version also gives a button that opens
the page. The browser version asks before it replaces the work of the other window, the desktop version does not.

## What is available

The figures and the panels are the ones of the desktop version: the same MATLAB code creates them, and the page draws them.
Database explorer and searches, recordings, events, montages, sources, surfaces, MRI viewer, channel display and editor, scouts,
time-frequency, connectivity, statistics, Process1, Process2, pipeline editor, preferences, plugins. The state of the tests is in
[CHANGES.md](CHANGES.md).

Different from the desktop version:
- The zoom in time is centered on the mouse.
- The names of the channels are selected with a click on the name or on the signal.
- `Ctrl` + a letter is `Cmd` + the letter on macOS when the web browser does not use it.

## Safety

- The gateway accepts connections from this computer only (127.0.0.1).
- The page needs a key, different at each start. It is after the `#` in the address: it is never sent to a web site.
  Anyone with this address can use your Brainstorm: do not share it.
- On Linux, the other users of the computer are refused.
- The gateway refuses the requests of the other web sites, and the commands that are not in `commands.json`.

More details in simple words: [SAFETY.md](SAFETY.md).

## Messages

Each message is one line of JSON. The large arrays follow the answer, in binary: `{"binary": {type, size, offset}}`.

- Command: `{"id": 1, "command": "tree.get", "params": {}}`
- Answer: `{"id": 1, "ok": true, "result": ..., "bytes": 0}` or `{"id": 1, "ok": false, "error": {message, identifier}}`
- Event, from MATLAB to all the pages: `{"event": "progress", ...}`. The list is in `client/src/api/types.ts`.
- Figures and panels: the event `draw` contains only what changed since the previous one (`bst_web_draw.m`, `bst_web_panel.m`).
- Closing: `closing`, then `closed`, or `open` when the user canceled.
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

The tests change this database. Create it again before each of the next files: a copy of the folder is not enough,
because the database contains the full path of its files.

```bash
BST_TEST_HOME=/tmp/bst_test node --test web/tests/api/api.test.js
```

| File | Content |
|---|---|
| `tests/api/api.test.js` | Explorer, menus, recordings, sources, links between the figures, processes |
| `tests/api/forms.test.js` | Preferences, new protocol, new subject, read-only protocol |
| `tests/api/plugins.test.js` | Plugins |
| `tests/api/values.test.js` | Values that are not finite, source maps, bad trials, end of the session with changes that are not saved |
| `tests/api/sync.test.js` | The same database in two Brainstorm |
| `tests/api/closing.test.js` | Connection that breaks, files that cannot be written: nothing is lost without a message |
| `tests/api/connection.test.js` | Messages of MATLAB, connection that breaks in the middle of a message |
| `tests/code/java_functions.test.js` | Without MATLAB: the names of the Java functions used by Brainstorm exist in `nojava`. It does not check what they do |
| `tests/lessons.js` | The code of the [developer manual](DEVELOP.md), in a temporary copy of Brainstorm |
| `tests/e2e/e2e.test.js` | The page: explorer, figures, links, two pages |
| `tests/e2e/interface.test.js` | The page: buttons, icons, colors, shortcuts, help, surface options |
| `tests/e2e/first_start.test.js` | The page: first start of a new user, database folder |
| `tests/e2e/mouse.test.js` | The mouse on all the types of figures. `mouse_desktop.json`: values measured in the desktop version |
| `tests/e2e/layout.test.js` | Panels, menus and windows with many elements or in a small page: nothing is hidden |
| `tests/e2e/lists.test.js` | Keys of the lists, long tables, window of the files, colors of a surface |
| `tests/matlab/test_lists.m` | Used by `lists.test.js` |
| `tests/e2e/controls.test.js` | Check lists (projectors), sliders, numbers of the menus, controls of the figures, digitizer |
| `tests/matlab/test_controls.m` | Used by `controls.test.js` |
| `tests/matlab/test_sync.m` | Changes of two Brainstorm in the same files |
| `tests/matlab/test_components.m` | Lists, buttons, arrows, pictures of the web version |
| `tests/matlab/test_figure.m` | Used by `mouse.test.js`: opens one type of figure, displays its limits, colors, camera and time |
| `tests/matlab/test_processes.m` | Runs the processes of the tutorials, to compare the results with the desktop version |
| `tests/matlab/test_open.m` | Brainstorm is already open: messages of the two versions |
| `tests/matlab/test_window.m` | Used by `layout.test.js`: opens one window |
| `tests/matlab/test_nojava.m`, `test_files.m` | Functions of `nojava`, compared with the Java version |

- `BST_TEST_MATLAB`: MATLAB program (default: `matlab`)
- `BST_TEST_HOME`: folder of the database
- `BST_TEST_ENGINE`: `chromium`, `firefox` or `webkit`, for `tests/e2e`. These tests need Playwright. On Linux, Firefox needs a display (`DISPLAY`) for the 3D figures.
- `BST_TEST_BROWSER`: other program for the web browser, for example Google Chrome

The tests of the plugins use a local web site: nothing is downloaded, and nothing is sent to the statistics of Brainstorm.

## Icons

The icons are the icons of Brainstorm (`java/brainstorm.jar`), some of them courtesy of Denis Brunet (Cartool).
