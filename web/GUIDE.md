# Brainstorm in the web browser: user guide

For users of Brainstorm. No knowledge of web programming is necessary. For developers: [README.md](README.md). For the safety: [SAFETY.md](SAFETY.md).

1. [In short](#1-in-short)
2. [How it works](#2-how-it-works)
3. [Start, step by step](#3-start-step-by-step)
4. [The window](#4-the-window)
5. [What you can change, and where](#5-what-you-can-change-and-where)
6. [3D graphics: check, change, improve](#6-3d-graphics-check-change-improve)
7. [See what MATLAB is doing](#7-see-what-matlab-is-doing)
8. [Desktop and browser on the same database](#8-desktop-and-browser-on-the-same-database)
9. [Limits and differences](#9-limits-and-differences)
10. [Problems and solutions](#10-problems-and-solutions)
11. [Questions and answers](#11-questions-and-answers)

## 1. In short

- It is the same Brainstorm, with another window. The functions, the database, the files and the results are the same.
- Everything runs on **your computer**. The web browser only displays. Your data are not sent to a web site by this interface.
- MATLAB is necessary. Java is not.
- It is a first version, for tests. Work with a copy of your database.

## 2. How it works

    web browser (the page)   <->   gateway (small program)   <->   MATLAB, without windows
    draws, mouse, keyboard         carries the messages            Brainstorm: computes, reads and writes the files

When you click on a menu, the page sends the name of the action to MATLAB. The same Brainstorm function as in the desktop version runs.
Then MATLAB sends what changed: lines, colors, texts. The page draws them.

| Part | Language | Folder | Role |
|---|---|---|---|
| Brainstorm | MATLAB | `toolbox` | The same code as in the desktop version |
| MATLAB side | MATLAB | `toolbox/web` | Receives the actions, sends the changes |
| Virtual figures and controls | MATLAB | `web/graphics`, `web/nojava` | Replace the windows of MATLAB and the buttons of Java |
| Gateway | JavaScript (Node.js) | `web/gateway` | Starts MATLAB, carries the messages, checks the key |
| Page | TypeScript, React, CSS | `web/client` | Windows, menus, tree, panels |
| 3D figures | three.js (WebGL) | `web/client/src/graphics` | Draws on the graphics card |

The rotation of a 3D figure is computed in the page: it is smooth, also when MATLAB is far or busy.

## 3. Start, step by step

You need: MATLAB R2024a or more recent, [Node.js](https://nodejs.org) 20.19 or more recent, and a recent Chrome, Edge, Firefox or Safari.

1. Get the code: branch `web-gui`.
2. In MATLAB, go to the folder of Brainstorm and type `brainstorm web`.
   Or, in a terminal: `node web/gateway/src/main.js`.
3. The first time only: the page is built, with an Internet connection.
4. The start screen appears in your web browser. MATLAB starts in 10 to 30 seconds.
5. The first time only: select the folder for the database.
6. To stop: **File > Quit** in the page. It saves your work.

If you close the tab, Brainstorm continues for 10 minutes. Type `brainstorm web` again to open the same session. A long computation is never stopped.

| Option in the terminal | Effect |
|---|---|
| `--matlab <file>` | Other version of MATLAB |
| `--local` | Local database, in the folder `.brainstorm` |
| `--port <number>` | Always the same port, for a remote computer |
| `--no-open` | Does not open the web browser: copy the address yourself |
| `--keep` | Does not stop when all the pages are closed |
| `--log <file>` | Writes all the messages in a file, to report a problem |
| `--new` | Another session, also if one is already open |
| `--help` | All the options |

**On a remote computer**, do not use the web browser of the remote desktop: the 3D is slow. Start with `--no-open --port 8500` on the remote computer, type
`ssh -L 8500:127.0.0.1:8500 user@remote` on yours, and open the address in your own web browser.

## 4. The window

- **Left**: database explorer. Double click, right click, F2, Delete, Ctrl+C, Ctrl+V as in the desktop version. You can drag files to another folder, or to Process1 and Process2.
- **Center**: panels (Record, Filter, Surface, Scout...). The button **+** adds or removes panels.
- **Right**: figures. Move them with their title, change their size with their borders. Double click on the title: full area.
- **Under the explorer and the panels**: files to process.
- **Lines between the parts**: drag them to change the sizes. Also with the keyboard: Tab, then the arrows. The sizes are remembered.
- **When there is not enough place**: each panel and each menu has a scroll bar. For more place for a panel, drag the line on its side.

| Button at the top right | Effect |
|---|---|
| Preferences | Preferences of Brainstorm |
| Window layout | Arrangement of the figures, saved setups, display and 3D graphics |
| Messages of MATLAB | The text that MATLAB displays |
| Half circle | Light or dark colors |
| Red cross | Closes all the figures and clears the memory |

## 5. What you can change, and where

| I want to change | Where | Remembered |
|---|---|---|
| Light or dark colors | Half circle, or Window layout > Display and 3D graphics | In this web browser |
| Size of all the texts | Zoom of the web browser: Ctrl and +, Ctrl and -, Ctrl and 0 | In this web browser |
| Quality and speed of the 3D figures | Window layout > Display and 3D graphics | In this web browser |
| Size of the panels | Drag the lines between them | In this web browser |
| Which panels are visible | Button **+** of the panels | By Brainstorm |
| Arrangement of the figures | Window layout: Tiled, Weighted (more place for the recordings), Full area, None (your own places) | By Brainstorm |
| Your own arrangement, to use it again with other recordings | Window layout > User setups > New setup | By Brainstorm, also for the desktop version |
| Colormaps, contrast | Menu Colormaps, or right click on a figure. Contrast: drag in the color bar | By Brainstorm |
| Background, axes, grid, view of one figure | Right click on the figure > Figure | In this figure |
| Transparency, smoothing, color of a surface | Panel Surface | In this figure |
| Database, filters, memory, plugins | Preferences | By Brainstorm |

With Tiled and Weighted, the figures are arranged again when a figure is opened or closed, also if you moved one. To keep your own places, select None.

"In this web browser" = on this computer, for this web browser only. To return to the first values: select the default values again, or delete the data of the site `127.0.0.1` in the web browser.
They are kept for the address of the page. The port in this address is the same at each start, except when another program uses it.

Four options of the desktop preferences are not displayed, because they have no effect here: smooth graphics, OpenGL, Java look, interface scaling. The window "Display and 3D graphics" and the zoom of the web browser replace them.

## 6. 3D graphics: check, change, improve

### OpenGL and WebGL
Both are languages to give orders to the graphics card.

| | OpenGL | WebGL |
|---|---|---|
| Used by | Programs of the computer | Web browsers |
| Here | Desktop version with MATLAB R2024a | Web version. Also the figures of MATLAB R2026b, in its own windows (measured with `rendererinfo`) |
| Who selects the driver | MATLAB: option "OpenGL rendering" of Brainstorm | The web browser. It uses the best one of your system: normally Direct3D on Windows, Metal on macOS, OpenGL or Vulkan on Linux |
| Can I replace it by the other? | - | No: a web page can only use WebGL. But you can select if the graphics card or the processor draws |

Both use the same data: positions, colors, lights and camera are computed by the same Brainstorm functions. Shadows, transparent layers and smooth edges can be slightly different.

### Check that it works
1. **Window layout > Display and 3D graphics**, then **Test**. The button **Help** of this window explains the settings.
2. The picture is a ball, red at the top and blue at the bottom. The window says "Correct picture", and the number of images per second.
3. "Drawn by" must be **the graphics card**. With "the processor", the figures are correct but slow.

| Images per second | Meaning |
|---|---|
| More than 50 | Very good |
| 20 to 50 | Good |
| Less than 20 | Slow: see below |

More details, for a report: `chrome://gpu` in Chrome, `edge://gpu` in Edge, `about:support` (part "Graphics") in Firefox.

### Make it faster
1. Turn on the graphics card in the web browser, then **close it completely and start it again**:
   - Chrome: Settings > System > "Use graphics acceleration when available"
   - Edge: Settings > System and performance, same option
   - Firefox: Settings > General > Performance: remove "Use recommended performance settings", then "Use hardware acceleration when available"
2. In "Display and 3D graphics", select **Fast**.
3. Install the last driver of the graphics card.
4. Computer with two graphics cards: remove the mark of "ask for the one that uses less energy".
5. Close the figures that you do not use.
6. Remote desktop: use the web browser of your own computer (part 3).

### Make it nicer
Select **Sharp** and "Smooth edges". The pictures that you save (right click > Snapshot) always have the normal quality or better.

## 7. See what MATLAB is doing

| Where | How |
|---|---|
| In the page | Button **Messages of MATLAB** |
| In MATLAB, when you typed `brainstorm web` | The messages appear in the Command Window. To hide them: `bst_web_open('HideMessages')`. To see them again: `bst_web_open('ShowMessages')` |
| In the terminal, when you started with `node` | The messages appear there. Without them: `--quiet` |
| In a file | `--log <file>` |

To type a MATLAB command in the same session: button **+** of the panels > **Command**. It has access to the variables of Brainstorm, as in the desktop version.

The web version uses its **own MATLAB, without windows**. It is not the MATLAB where you typed `brainstorm web`: this one stays free for your work.

## 8. Desktop and browser on the same database

You can have both, but do not work on the same protocol in both at the same time: each one keeps its own list of files.

| Situation | What happens |
|---|---|
| The page is open, and you start the desktop version | Message "Be careful", with a button to open the page |
| The desktop version is open, and you start the web version | Message "Be careful: this database is already open", with the number of the program and the time of its start. Then: Start, or Cancel |
| The web version is open, and you type `brainstorm web` again | The same page opens: there is only one session |
| Another Brainstorm saved the protocol | The web version asks: Reload, Replace, or Later. **The desktop version does not ask** |

If a list of files is not up to date: right click on the protocol > **Reload**. The files stay on the disk.

## 9. Limits and differences

Limits:
- MATLAB must be on the computer where Brainstorm runs. The version without MATLAB ("compiled") has no web interface yet.
- One user. It is not a web site for a laboratory.
- The figures stay inside the page. For a second screen, open a second page: it shows the same figures. Each page keeps its own places until it is loaded again. There is no option "Two screens" or "Full screen": use the key F11.
- Figures cannot be moved with the keyboard. With the keyboard, use the layouts Tiled or Full area.
- Tested on Linux with Chrome (Chromium), Firefox and the engine of Safari, and on one Windows 11 computer with Chrome and Edge (MATLAB R2024a). **Not tested on macOS, and with the real Safari.**
- On Windows, the folders of Brainstorm and of your user cannot have a name like `%TEMP%`: a message is displayed. In "Messages of MATLAB", accents are not displayed correctly.
- Figures saved as `.fig` of MATLAB are not opened. Files `.mff` need Java. The export to Plotly is only in the desktop version.
- "Generate script" writes a file: open it in the editor of MATLAB.
- Two pages of different sizes on the same session: the figures have the size of the page in front.
- Without the graphics card, a surface with many points is slow.

Differences:
- Zoom in time: centered on the mouse.
- Shift + drag in a 3D figure: the object follows the mouse exactly. In the desktop version the step is fixed.
- Double click in a 2D topography: also moves the map to the center.
- On macOS, Cmd replaces Ctrl.
- The numbers on the axes have sometimes another step (about 4 to 10 % of the cases). The curves are the same.

## 10. Problems and solutions

| Problem | Solution |
|---|---|
| "node: command not found", or `brainstorm web` does not find Node.js | Install Node.js 20.19 or more recent, and open a new terminal or start MATLAB again |
| The page is not built the first time | Check the Internet connection, then: `node web/gateway/src/build_page.js` |
| "matlab: command not found" | `--matlab <full path of the program matlab>` |
| The start screen stays a long time | The first start of MATLAB can need one minute. Look at the terminal: a problem of licence is displayed there |
| "This page is not connected to Brainstorm", or "This page is from an old session" | The address is not complete, or Brainstorm was started again. Type `brainstorm web`: it opens the right page |
| "This browser has no 3D graphics (WebGL)" | Part 6, "Make it faster", step 1 |
| 3D figures are black or slow | Part 6: Test. Then update the driver, or use another web browser |
| "MATLAB is working" for a long time | Open "Messages of MATLAB". A window can be behind another one: look for a question in the page |
| MATLAB does not answer anymore | File > Restart MATLAB. The changes of a figure that are not saved are lost |
| A key does not work | Click on the figure or on the explorer first. Some keys are used by the web browser itself |
| A new version of the code, and the page is the old one | Quit, start again, then Ctrl+Shift+R in the page |

To report a problem: what you did, the name of the web browser, the version of MATLAB, and the text of "Messages of MATLAB". **Remove the address of the page (it contains the key) and the names of patients.**

## 11. Questions and answers

**Are my data sent on the Internet?** No. The page, the gateway and MATLAB are on your computer. Brainstorm itself can contact its web site for updates and plugins, as before.

**Are the results the same?** We ran 97 processes of the tutorials in both versions with MATLAB R2024a. 94 give exactly the same values. For two others (positions of the sensors) the difference is less than 0.1 mm: without its main window, the desktop version uses another formula. The last one (ICA Infomax) starts with random numbers.

**Are the figures the same?** We compared all the lines, surfaces, texts, limits and colors of 58 types of figures. 45 are identical. 13 have a small difference, for example the number of marks on an axis. This compares the objects of the figures, not each pixel.

**Can I use my scripts?** Most scripts of computation work without any change: we ran the scripts of three tutorials. A script can need a change if it calls Java directly, or if it opens a window or a type of figure that the web version does not have. In a script without display, use `brainstorm nogui` or `brainstorm server`, as before.

**Can I work without Internet?** Yes, after the first start.

**Can I use a tablet or a telephone?** The page fits on a small screen, but Brainstorm needs a mouse and a keyboard.

**Can I print or save a figure?** Yes: right click > Snapshot, as in the desktop version.

**Can two persons work together?** No. The same session can be open in 4 pages, but it is for one person.

**Is the desktop version changed?** Very little. It starts with `brainstorm`, as before. 24 of its files have small changes, and the list is in [CHANGES.md](CHANGES.md). The only difference that you can see: a message when the page is already open.

**How do I remove it?** Delete the folders `web/client/node_modules` and `web/client/dist`, or go back to the branch `master`. Your database is not changed.

**I am a developer: how do I change the look?** Colors and sizes: `web/client/src/style/style.css`, the variables are at the top. Then `npm run build` in `web/client`, or `npm run dev` to see each change immediately. See [README.md](README.md).
