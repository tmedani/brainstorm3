# Log of the changes: Brainstorm web interface

"Tested" = a test was run. "Read" = checked only in the code. The commits are on the branch `web-gui`.

## 2026-12-29: final round, three independent reviews
Three reviewers on the Fable model read all the web code (Codex was not available). No critical error and no safety problem was found. The desktop version is unchanged, except the file `is_started.txt` (intended, see 2026-12-24).
- **Laptop asleep for more than one minute: MATLAB stopped.** After the sleep, MATLAB did not receive the messages of the page server for more than 60 seconds, and stopped (it saved first, but the figures were closed). Now it sees that it was asleep, and waits again (`bst_web.m`). Tested: the page server and MATLAB frozen 70 seconds; before, MATLAB stopped; now it continues.
- **Windows: "Restart" or a forced stop did not stop the real MATLAB.** `matlab.exe` only starts `MATLAB.exe`. Now the whole group is stopped (`matlab.js`, `taskkill /T`). Seen on Windows; the test on Windows is still to do.
- After a lost connection, a figure could keep its old picture until the object changed again. Corrected (`objects.ts`), unit test that failed before.
- One point at an infinite position made the whole 3D figure empty. Corrected (`scene3d.ts`), unit test that failed before.
- A window could follow the mouse after Alt+Tab during a move (`Windows.tsx`).
- Faster page: the whole page was drawn again two times for each command of MATLAB (`App.tsx`).
- Faster search of the graphics objects (`findobj`, `findall`): 2.6 times faster, the same results (19 kinds of searches compared). On a page of continuous recordings the difference is not measurable.
- Small: the lists of times of the pages do not grow anymore at each reload; a question is closed in the page when MATLAB closes; `--port` with a wrong value is refused; `axis on/off` does not create a title for each axes; `drawnow` does not search the path each time; the desktop start continues if `is_started.txt` cannot be read.
- Checked and not changed: hidden objects do not count for the automatic limits of the axes, as in MATLAB R2026b (tested in the desktop MATLAB). A reviewer said the opposite.
- Tests on Linux, R2026b, with the final code: gateway 41 of 41, page unit tests 104 of 104 (2 new), Java names 2 of 2, commands of MATLAB 52 of 52, page in Chromium 89 of 89, page in WebKit 61 of 61 (e2e, interface, controls, layout), 10 checks in MATLAB. Windows: not repeated, the laptop stopped answering during the test.

## 2026-12-26: corrections after two independent Codex reviews
Two Codex reviewers read all the code and the reports. The errors were in the web interface, not in Brainstorm. The main corrections have a test that failed before.
- **Select active projectors (SSP/ICA)**: the check boxes were not displayed, and each click on a name changed the status of the projector. Now the boxes are displayed, and only a click on a box changes the status, as in the desktop version. **If you used this window in the web interface before this date, check the active projectors of these files.** (`bst_web_panel.m`, `ListBox.tsx`)
- Same correction for the list of files of the guided pipeline for epilepsy.
- Numbers of the menus (contrast, brightness): the first value could not be selected again before the menu was closed. A value out of the limits is refused, with a message. (`Menu.tsx`, `bst_web_menu.m`)
- Digitizer: the two panels could not open without Java (`SwingConstants.m`). A new code test checks the Java constants.
- Check boxes and texts in the figures (rotated optical flow): the page always displays the value of MATLAB. The key Enter runs the action once, not twice. (`bst_web_draw.m`, `Controls.tsx`)
- Filter of the files: after the key Enter, the menus of the events did nothing. (`ComponentView.tsx`)
- Dipoles, sliders ConfVol and Chi-sqr: their direction was the opposite of the desktop version.
- Sliders: an interrupted movement always sends its last value.
- Design: clearer borders of the groups, larger buttons, the help of the 3D graphics has its own scroll bar.
- Manuals: position of the panels and figures (`GUIDE.md`), numbers with limits and possible conflicts (`DEVELOP.md`).
- Tests: new `controls.test.js` (7 tests).

## 2026-12-26: help of the 3D graphics, System info
- Window "Display and 3D graphics": button **Help**. It says what the window is for, and what to do when the 3D figures are slow, empty or strange (`DisplayDialog.tsx`).
- Help > System info: the line "Java version" was empty. Now: "Not used (interface in the web browser)" (`bst_systeminfo.m`). The desktop version keeps its number.
- Tests: `layout.test.js`, now 14 tests, in Chromium, Firefox and WebKit, with R2026b.

## 2026-12-26: tests on Linux that were missing
The code did not change. MATLAB did not start on the test computer on 2026-12-24 (error 5001 of the MathWorks licence service). With the final code:
- Mouse 21 of 21 and first start 1 of 1, in Chromium, Firefox and WebKit, with R2026b.
- Commands of MATLAB, without the plugins (`connection`, `api`, `forms`, `values`, `sync`): 39 of 39 with R2024a, and 39 of 39 with R2026b.
- Lessons of the developer manual (`tests/lessons.js`): 11 of 11 in Chromium (R2024a), Firefox and WebKit (R2026b).

## 2026-12-24: last Codex review, and first tests on Windows
| What | State |
|---|---|
| **Delete could apply to the wrong protocol.** Two pages are open. One page opens another protocol: the other page kept its selected files. If the new protocol has a file with the same name, the key Delete could remove this one, after the usual question | Corrected (`actions.ts`), tested (`actions.test.ts`). The test failed before |
| Two pages open: an action in one page could confirm an action that MATLAB did not receive yet from the other page. The text or the selection then went back | Corrected: one time for each page (`page_time.ts`). Tested (unit tests) |
| **Work of another Brainstorm replaced.** A read-only protocol was changed here and in another Brainstorm, and MATLAB stopped without closing. If the preferences were saved after the change of the other Brainstorm, the next start did not see the conflict | Corrected: `brainstorm.mat` keeps the version of the file on which the changes are based (`bst_web_sync.m`). If this version is not known, the user is asked. Tested on Windows (`test_sync.m`). The test failed before |
| A protocol renamed in another window got its old name again when this window saved the preferences | Corrected, tested (`test_sync.m`). The test failed before |
| Long tables: a screen reader did not receive the correct number and position of the rows | Corrected, tested in 3 browsers. Not tested with a real screen reader |
| Windows: folder with a name like `%TEMP%` | Refused with a clear message. Tested on Windows |

Known limits:
- A protocol that is **detached** in one window is listed again when another open window saves. No file is lost. Close the other windows first.
- Installation in a folder shared by **several computers**: at the first start (or after an update), wait until the first computer has finished to build the page before you start on another one. The second computer waits only 20 minutes, then it can build the page at the same time in the same folder. If the page does not work after that, start again with only one computer.
- Windows: in "Messages of MATLAB", accents and other special characters are not displayed correctly. MATLAB writes them in the old code page of the Windows console. The names in the explorer, in the figures and in the files are correct.
- Conflict with the answer "Later", then MATLAB stops without closing: the list of files of this window is lost. The files stay on the disk: answer "Reload" at the next start. Names or other information changed only in this list can be lost.

### Results
- Without MATLAB: 102 tests of the page, 41 of the gateway, on Linux. All pass.
- Linux, Chromium, Firefox and WebKit: `e2e.test.js` 22, `lists.test.js` 6, `layout.test.js` 13, `interface.test.js` 18. All pass, before the correction of the read-only protocols. The tests of the mouse and of the first start: see 2026-12-26.
- Windows 11, MATLAB R2024a, Node 26: page built, gateway 39 tests (2 are only for Unix). Google Chrome: lists 6, windows and panels 13, mouse 21, first start 1, complete use 19 of 20 (2 are only for Unix). Edge: `interface.test.js` 18. The test that fails: a menu must open in less than 0.5 s. It passed one time (0.38 s) and failed two times on this laptop.
- Windows, commands of MATLAB (`tests/api`): 41 tests pass, 3 are skipped (only for Unix). The tests of the plugins did not run on Windows.
- Windows: the database is displayed 40 to 47 s after the start. The first window "Volume source grid" needs 37 s, because Brainstorm computes an interpolation. The page displays the progress.
- Some of these tests ran before the last corrections. After them, only the tests of the changed parts were repeated.
- Not tested: macOS, the real Safari, other versions of MATLAB on Windows.

## 2026-12-24: corrections after the seventh Codex review
Six reviews: page, figures, functions of MATLAB, gateway, corrections of Brainstorm, documents.

| What | State |
|---|---|
| **Results saved in the wrong subject.** In a process that asks for a subject or a folder, the user can write a new name in the list. The web version ignored this name, and the results went into the subject that was selected before. All the versions before this one have this error | Corrected (`JComboBox.m`). Tested with a real process, R2024a and R2026b (`forms.test.js`), and in the page (`lists.test.js`). The tests failed before |
| Window with a text and other controls: error, because the text is a Java text | Corrected (`JOptionPane.m`), tested (`test_components.m`) |
| A protocol that was renamed or removed in this window was not seen as a change to save, when only the list of the protocols changed | Corrected (`bst_web_sync.m`), tested (`test_sync.m`). The test failed before |
| Surface: the colors on the screen did not change when a surface with values (activity) received fixed colors, or the opposite | Corrected (`scene3d.ts`), tested in 3 browsers. The test failed before |
| List of the events: the arrow keys changed the selected event, but the time of the figures did not move | Corrected (`ListBox.tsx`), tested in 3 browsers. The test failed before |
| Long tables (channel editor): the titles disappeared, the keys moved the selection out of the window, and all the rows were in the page | Corrected (`style.css`, `Table.tsx`), tested in 3 browsers. The test failed before |
| Table: a value was lost if the row went out of the window before Enter | Corrected, tested in 3 browsers |
| Window of the files: the key Enter opens a folder. The keys Page Up, Page Down, Home and End move in the list | Tested in 3 browsers (Enter). The other keys: only read |
| Surface with edges and without faces: a click did not select it. Invisible edges are not selected | Corrected, tested (unit test) |
| Two users of the same installation, first start at the same moment: both built the page in the same folder | Corrected (`build_page.js`), tested with the file of another program (gateway). Two computers with a shared folder: only during the first 20 minutes, see the limits above |
| First start longer than 10 minutes (slow network): a second start did not wait anymore | Corrected: 3 hours, tested (gateway) |
| Option `--home` with a folder relative to the current one: the gateway and MATLAB used two different folders | Corrected, tested (gateway) |
| The packages of the page are a link to another folder: the update would delete the packages of the other folder | Corrected: refused with a message, tested (gateway) |
| Speed: selection of a point in long signals, very long lines in the messages of MATLAB, large selections in the lists | Changed, same results in the unit tests. The gain was not measured in the page |
| The test of the button OK also opened a window that has no result | Test corrected: list of 23 windows written in the test |
| Developer manual: update from the official Brainstorm, new version, way back. Wrong sentences in the documents | Corrected |

## 2026-12-24: developer manual, and the button OK
| What | State |
|---|---|
| **The button OK did nothing in 25 windows of options**, for example "Compute head model", "Compute sources", "BEM surfaces", "Import". The page displayed "This window is not available in the browser yet", and the window stayed open. Cause: `gui_release_dialog.m` calls the Java function `isModal`, and the virtual window did not have it. All the versions before this one have this error. My tests only opened these windows and closed them with Cancel | Corrected (`JDialog.m`). New test: OK in 23 windows: each one closes and returns a result (`layout.test.js`). The test does not check each value. The windows are tested in Chromium, Firefox or WebKit, with R2024a or R2026b, not each one in all of them. The test failed before the correction |
| New test without MATLAB: the names of the Java functions used by Brainstorm exist in the virtual classes. It takes one second. It finds a missing name, not a function with a wrong effect | `tests/code/java_functions.test.js` |
| [Developer manual](DEVELOP.md): nine lessons with complete code, in `examples` | `tests/lessons.js` applies the code of the manual to a copy of Brainstorm and uses it: 11 tests, 3 browsers. The example tab, window and figure were also created with the real Java, R2024a |

## 2026-12-24: second round, everything compared with the desktop version
### New
| What | State |
|---|---|
| Messages of MATLAB: button in the page, and in the Command Window after `brainstorm web` | Tested (page, `test_open.m`) |
| Warning in both directions when the database is already open. The desktop version gives a button to open the page | Tested with the real MATLAB (`test_open.m`) |
| `brainstorm web` a second time opens the same page. Option `--new` for another session | Tested |
| Window "Display and 3D graphics": quality, smooth edges, graphics card, test | Tested |
| Files moved with the mouse in the explorer, and to Process1 and Process2 | Tested |
| Same port at each start: the web browser remembers the colors, the 3D quality and the size of the panels | Tested (gateway) |
| A page of an old session says why it does not work | Text tested. Not tested in a web browser |
| Figures moved and sized with the mouse. Layouts Weighted and None. Setups of the figures: created, applied and deleted by the functions of the desktop version, saved in its preferences | Tested in 3 browsers (`layout.test.js`) |
| [User guide](GUIDE.md) | - |

### Corrections
| What | State |
|---|---|
| **Wrong file deleted.** After F3 (next file) or another command that selects a file, a late answer of MATLAB replaced a newer click of the user in the explorer. The key Delete then deleted the other file, after the usual question. All the versions before this one have this error | Found by the final tests, when the computer was busy. The new test fails in the old version and passes now (`actions.test.ts`, `layout.test.js`, R2024a and R2026b) |
| **Old state displayed again.** After two quick actions in a panel, the answer of MATLAB to the first one displayed the old state: a tab went back, and a text typed at this moment was lost. Now each action has a time, and the page keeps each newer value of the user until MATLAB received it (`sendEvent()` in `components.ts`, `Event()` in `bst_web_panel.m`) | Tested in 3 browsers. The test failed before the correction |
| **Typed text lost in WebKit (Safari).** A message of MATLAB at the moment when a text arrives in a field (paste, dictation, completion) put the old text back, without a message. "Execute" then ran the previous command | Tested in WebKit: 1 to 3 losses in each run before, 0 after. Not tested in the real Safari |
| Gray lines (limits of the filter figure) were as light as the grid | Tested (unit test) |
| **iEEG tab: the lists of the electrodes and of the contacts had no height**, and their box was drawn over the next one, in most sizes of the page. Now each list has four lines at least, and the tab has a scroll bar. My layout test did not see it: it read the menu of the tabs before the answer of MATLAB, and did not open this tab | Tested in 3 browsers (`layout.test.js`, corrected). The nine other tabs have the same heights as before |
| MRI viewer: the buttons of the zoom and of the coordinates had a dark icon on black, without background | Tested (`interface.test.js`) |
| Surface tab with many surfaces: some were hidden and could not be selected. All the panels, menus and windows were checked for the same problem | Tested in 3 browsers (`layout.test.js`) |
| Figures: limits, marks, exponents, fonts, colors, frame, legend, bars, polar and tabs as in MATLAB | 54 types of figures compared with the desktop version, R2024a |
| Mouse: direction of the rotation, zoom, click distance, selection rectangle, position | 21 types of figures with the values of the desktop version (`mouse.test.js`), 3 browsers |
| Directed connectivity graphs, colors of the fibers, DICS figure, windows of SPM, export of movies | Tested |
| Small page: the toolbar was larger than the page | Tested from 320 to 1000 pixels |

### Corrections after the sixth Codex review (22 findings, then a check of the corrections)
| What | State |
|---|---|
| Two starts at the same moment opened two Brainstorm on the same database | Tested (gateway) |
| The key was sent to the program that uses the port of an old session, also on another computer with the same home folder | Tested (gateway, and the desktop version with the real MATLAB) |
| A new link canceled the previous one | Tested (gateway) |
| Two windows open: when one was closed, the warning for the other one disappeared (`is_started.txt`) | Tested with the real MATLAB (`test_open.m`) |
| Another MATLAB with the number of a closed one: Brainstorm did not propose to reload the protocol | Tested with the real MATLAB |
| Names of folders with `$` or quotes | Tested on Linux. On Windows, a name like `%TEMP%` was not protected: see the last review |
| Time axis longer than 10000 s: labels divided by 10000. Data of `surf(axes, Z, C)` | Compared with MATLAB |
| Files dragged from another page: wrong files could be moved, or added to Process1 | Tested (unit test) |
| Windows out of the page when the web browser becomes smaller. Submenus that did not follow their menu. Test of the graphics card interrupted | Windows tested in 3 browsers, the others only read |
| Import window at a zoom of 200 %: two columns were one over the other | Tested. The tests now also check this zoom, and the controls that are covered |
| Wrong sentences in the documents | Corrected |
| Several starts after a start that was killed: two of them could continue at the same time | Tested with 8 programs. The test failed before the correction |
| Brainstorm is open and its source code changed: a second start built the page again under the open one | Corrected, only read |
| `is_started.txt`: a Brainstorm open on another computer (same home folder) disappeared from the file. Now it stays, one week at most. The file is replaced only if it was written completely | Tested with the real MATLAB |
| Another figure opened during a movement: places lost. Figure of a script: layout Weighted stopped. Setups of a larger screen: figures one over the other. Small page: figures too small | Tested |

Not changed: figures are not moved with the keyboard; each page has its own places. On Windows, a new program with the number of a stopped MATLAB is recognized only by its name. Speed of two functions (measured: 0.05 s for 300 signals, 0.03 s for a surface with 300000 points). Wrong arrows between regions: error of Brainstorm itself, see below. Windows: the protection of the files is the one of your user folder.

### Results
- 97 processes of the tutorials in both versions, R2024a: 94 give the same values, 2 differ by less than 0.1 mm (other formula in the server mode of the desktop version), 1 starts with random numbers (Infomax).
- Exports and imports: 251 cases with the same outcome in both versions. Some of them fail in both, because of errors of Brainstorm itself. FEM (small mesh): 30 of 30. Export and import of a protocol: 42 of 42.
- Scripts of the tutorials: connectivity 39 files identical (2 Granger files are missing, their plugin could not be downloaded), simulations 45 files (largest difference 1.1e-15), introduction 229 files with another public recording.
- Figures: 58 types compared with all their objects. 45 are identical, 13 have a small difference: number of marks (7), type of an object with the same look (4), rounding 1e-18 (1), width of an invisible box (1).
- Tests without MATLAB: 95 of the page, 39 of the gateway. With the real MATLAB: 50 (R2024a). All passed.
- Web browser, code of this round, in Chromium, Firefox and WebKit: `e2e.test.js` 22, `interface.test.js` 18, `layout.test.js` 12, `mouse.test.js` 21, `first_start.test.js` 1. All passed.
- Chromium on our computer: with the graphics card, 1 test of the layout failed because Chromium stopped its 3D graphics. It passes with software drawing. In this case the page displays a message and tries again every 10 seconds. The 3D figure has no menu until then. With software drawing on a busy computer, 5 tests of the mouse reached their time limit. They pass with the graphics card.
- Not tested in this round: Windows (tested later, see above), macOS, the real Safari, the official tutorial files (login).

### Differences with the desktop version, on purpose
- Shift + drag in a 3D figure or a 2D map: follows the mouse exactly. The desktop version moves 0.3 mm for each pixel.
- Double click in a 2D map: also moves it to the center.
- A mark exactly at the end of an axis is displayed. MATLAB sometimes omits it.

## 2026-12-23: the real figures and panels in the browser
### New
- MRI viewer, channel display, channel editor, time-frequency, connectivity, statistics, histogram: the real figure code of Brainstorm runs on virtual figures (`web/graphics`). The page draws them and sends the mouse and the keyboard.
- Real panels of Brainstorm (Record, Filter, Surface, Scout, Process1, Process2, pipeline editor, search) on virtual Java controls (`web/nojava`).
- Preferences, new protocol, new subject: the original forms of the desktop. In the preferences, four parts without effect in a browser are hidden: smooth graphics, Java look, OpenGL, interface scaling (use the zoom of the browser).
- The same database open in two windows: question before the start, and before the work of the other window is replaced (`bst_web_sync.m`, `db_save.m`).

### Corrections after the first Codex review (24 findings)
"Tested": an automatic test covers it. "Changed": the code is corrected, there is no automatic test yet.

| No. | Correction | State |
|---|---|---|
| 1 | Quit asks to save, can be canceled, and saves when no page is open | Tested with the real MATLAB |
| 2, 4, 10, 11 | Double-click, transparent surfaces, surfaces that change | Tested (unit tests) |
| 15, 16, 17 | Other users refused (IPv4 and IPv6), small limit before the login, private diagnostic file | Tested (attack test) |
| 3, 5, 7, 8, 9, 12, 13, 14, 18, 22 | Linked figures, connectivity links, axis limits, start of the page, menus, text fields, keyboard | Changed |
| 19, 20, 24 | Labels for screen readers, contrast, small texts | Partly changed |
| 6 | ANOVA file table | No problem: this panel is not used by Brainstorm |
| 21, 23 | Memory in long sessions, double-click on a folder | Open |

### Errors found by the tests of 2026-12-23, corrected
- The options without effect were still visible in the preferences.
- A new subject was possible in a read-only protocol.
- The preferences were not saved when another Brainstorm wrote the same file at the same moment.
- "You also modified it here" was displayed when another folder was only selected.

### Corrections after the second and third Codex reviews
| What | State |
|---|---|
| No lost work when the connection breaks, when the disk is full, or when another window changed a pipeline, montage, search or color map | Tested with the real MATLAB |
| A list that could not be written is never reported as saved | Tested with the real MATLAB |
| MATLAB starts again: the new one waits for the end of the old one | Tested |
| Two pages open; view of the 3D figures after a movement | Tested |
| Manual registration, mask editor, toolbars of the figures, projector list, removal of points | Tested in the page |
| Compressed files `.jnii` and `.bnii`, names in the save window | Tested, same values as with Java |
| Contact grids in the MRI viewer: gradient of colors | Compared with MATLAB on a test surface, not with a real grid |
| Names and units of the fields, keyboard, small pages, high contrast | Tested in part. Not certified for WCAG 2.1 AA |
| Model of an electrode that is not in the list (iEEG tab) | Changed |

Not corrected, on purpose: a lock for two programs on the same database, and safe writing of the files. Both need a change of the desktop version.

### Corrections after the fourth and fifth Codex reviews
| What | State |
|---|---|
| The last save before closing is checked. A protocol that was read-only is still saved the next time. Preferences and pipelines changed alone are saved | Tested with the real MATLAB (`test_sync.m`) |
| Commands sent during a question or during the automatic save are not lost, and the question stays open | Tested |
| The actions of the user are sent in their order | Tested |
| Pictures: never empty when the graphics card stops or when the figure is closed. `print -r300` changes the resolution | Tested (page). Resolution: only the option is tested, not the size of the picture |
| Lists: the selection stays on the same elements after a removal. Buttons pressed by the code change their state (also the options of "Import PET") | Tested with the real MATLAB (`test_components.m`) |
| Arrows with a color (optical flow) | Tested with the real MATLAB (`test_components.m`) |
| New files are displayed during a long script | Tested (page and messages) |
| A message is never sent in the middle of another one: MATLAB calls `drawnow` while it writes. Error of the previous correction, found by the tests | Tested with the real MATLAB |
| Ctrl+C in the terminal stopped MATLAB immediately: the last changes were lost, and the next start was refused. MATLAB now has its own group of processes, and closes as with the button Quit | Tested with the real MATLAB on Linux (`closing.test.js`). Also tested on Windows on 2026-12-24. Not tested on macOS |
| MATLAB interrupted in the middle of a message: the connection is closed, and the next messages are not blocked | Error tested (`test_components.m`), interruption only read |
| Short commands: the explorer is sent only at the end. Before, a folder could close again after a change of view. Error of a previous correction, found by the tests | Tested (`test_components.m` and browsers) |
| 3D figures: when the browser refuses a new 3D drawing after a crash of its graphics, the page said that there are no 3D graphics, and never tried again. Now it tries every 10 seconds | Tested (page, and Chromium with a crash made on purpose) |
| Text that is not validated stays when the other page changes the same field. Units of the Record panel. First letters in the long lists | Units and letters tested, text only read |

### Results of the tests, last code of 2026-12-23
- 50 tests with the real MATLAB (`tests/api`), and `test_sync.m`, `test_components.m`: all pass in R2024a and R2026b. R2025b was tested only with the code before the fourth review.
- 97 tests without MATLAB: 65 of the page, 32 of the gateway. All pass.
- 40 tests in a web browser: all pass in Firefox, WebKit, and Chromium with software drawing. Windows, macOS and the real Safari are not tested. Google Chrome was tested only with the code before the fourth review.
- Seen one time in WebKit, not explained: a new name typed in the explorer was not saved. Not repeated in 1864 attempts. The error of the typed text, corrected on 2026-12-24, is a possible cause (not proved).
- Chromium of the tests with the NVIDIA card of our computer: its graphics part crashes about 121 seconds after its start, also when no figure was open during the first 85 seconds. Not seen with software drawing, in Firefox or in WebKit. The test that is running at this moment can fail: use the option BST_TEST_ARGS of `tests/e2e/open_page.js`.

## Commits of 2026-12-23
| Commit | Change |
|---|---|
| 029622ea | Ctrl+C in the terminal, explorer that stays open |
| e63a9166 | a message is never sent in the middle of another one |
| 996b40f7 | corrections after the fifth review |
| ebabd78d | corrections after the fourth review |
| d6549775 | list position outside of its limits, test of the file path |
| 36846a5b | corrections after the third review |
| 2dbff180 | safety document corrected after the second review |
| 86b0c9bf | labels, keyboard, small pages and high contrast |
| f4ada4b8 | no lost work when the connection breaks or the disk is full, second page, MATLAB restart |
| 9850ccea | toolbars of the figures, mask editor, save window, compression |
| b6500b3f | search in the process menu, clearer file filter, 3D figures after a loss of the graphics card |
| 8e3f8234 | browser tests for the new page, more place for the time value |
| e8923f6a | the real figures and panels of Brainstorm in the browser |

## First version: commits
| Commit | UTC | Change |
|---|---|---|
| 94123364 | 12-23 04:44 | the page is built automatically at the first start and after an update |
| ef9f0685 | 12-23 04:40 | start screen with the Brainstorm logo |
| 4ba869be | 12-23 04:34 | MATLAB says how to build the page when it is missing |
| 5e8eaa31 | 12-23 04:24 | first start, corrections and optimizations of the fourth review |
| 9aeca3e2 | 12-23 02:55 | the page copies the file path to the clipboard |
| 41df303d | 12-23 02:22 | corrections after the third review |
| 1de7c137 | 12-23 01:48 | corrections after the tests of all the menus and browsers |
| b0eb86b3 | 12-23 00:17 | corrections after the second review |
| 1c5be829 | 12-22 23:34 | text of the empty database |
| aef70789 | 12-22 23:15 | tests of the forms |
| 130fd012 | 12-22 23:14 | figures linked as on the desktop, forms, plugins, safe connections |
| dd89ad02 | 12-22 22:37 | real browser tests, message above the process window, dark icons |
| b2661f40 | 12-22 22:09 | page with explorer, menus, figures and processes |
| da14de21 | 12-22 21:53 | gateway between the page and MATLAB |
| 2bfe69c7 | 12-22 21:48 | MATLAB side of the connection with the browser |
| ad54c240 | 12-22 21:36 | run the database tree and its menus without Java |

## Existing Brainstorm files that were changed (24)
All the other code is in new files (`web`, `toolbox/web`).
| File | Why | Effect on the desktop |
|---|---|---|
| brainstorm.m | New command `brainstorm web` | None for the other commands |
| bst_error, bst_progress, java_dialog, java_getfile, view_text | In web mode, the message goes to the page | None: only in web mode |
| db_save | In web mode: detects the changes of another Brainstorm | None: only in web mode |
| bst_get | User folder and fonts without Java | None with Java |
| bst_exit | Does not delete `is_started.txt` if another Brainstorm is open | Only if two are open |
| bst_startup | User folder without Java. Message if the page is already open. The number of the program is added to `is_started.txt` | Message only if the page is open |
| bst_systeminfo | "Java version": "Not used (interface in the web browser)" | None |
| bst_colormaps, panel_protocols, tree_callbacks | Same instruction written in a form that works without Java | Same result expected |
| bst_figures, bst_userstat, figure_3d, figure_connect, figure_timeseries, gui_figure_data, panel_ieeg, panel_surface, process_ft_sourceanalysis_dics, view_contactsheet | `get`/`set` instead of the dot (`hAxes.XTick`) | Same result expected |

"Same result expected": read in the code by the MATLAB reviewer, not measured line by line on the desktop.

## Errors of Brainstorm itself, found and not changed
They are corrected in a separate branch for the Brainstorm team, not in this one. Found later, not in the list below:
- **Important**: `process_spiking_phase_locking.m:217`: wrong omnibus p-value, and the process stops with R2026b.
- `bst_connectivity.m:960`: unknown time-frequency method in a script: an empty file is saved without any message.
- `process_ssmooth.m:119`, `figure_connect.m:2635`: wrong variable names (code read).
- `out_mri_bst.m:107`: errors of the saving are hidden. `panel_scout.m:2812`: scouts lost if the surface file is missing.
- `out_data_snirf.m:92, 95, 103, 120`: wrong channel numbers when the NIRS channels are not first; names compared in a way that stops the export.
- `out_channel_ascii.m:136`: labels of head points that are numbers are written as invisible characters.
- `bst_startup.m:259`: changes of a read-only protocol are lost at the second start. Not corrected in the desktop version.

Repeated on the desktop:
- **Important**: `out_figure_timeseries.m:60`: "Export to database" with a montage. Most montages give an error. With a magnetometer figure and the montage "MEG GRAD2" or "MEG GRAD3", the gradiometer signals are saved under the names of the magnetometers, without a message.
- **Important**: `out_channel_ascii.m:77`: EEG positions of a file with MEG and EEG cannot be exported in most text formats. The MEG sensors are read as NIRS pairs.
- **Important**: `tess_normals.m:45`: the server mode uses another method for the normals. The constrained sources are different.
- `figure_3d.m:4992`, `bst_navigator.m:384`, `panel_channel_editor.m:732`: keys Space, F2, Shift+Escape in some figures.
- `view_noisecov.m:65`: noise covariance "MEG (interactive)" with GRAD and MAG sensors.
- `panel_surface.m:1549`: statistic on the scalp, `Colormap` must be `ColormapType`.
- `view_histogram.m:158`: histogram of complex values.
- `process_bandpass.m:145`: no clear message when both frequencies are 0.
- `channel_add_loc.m:152`: sensor without position. `bst_figures.m:2053`: new cluster in a figure without channels.
- `export_channel.m:192`: three formats of the list are not written. `out_channel_megdraw.m:44`: only one measure of the fiducials.
- `out_fopen_brainamp.m`: channels without position. `out_data_snirf.m`, `out_channel_bids.m`: no NIRS channels.
- `in_mri_nii.m:150`: Analyze volume. `out_tess_obj.m`, `in_tess_wftobj.m`: OBJ surface written by Brainstorm.
- From a script only: `view_fem_tensors.m:144`, `import_femlayers.m:78`, `export_label.m` (field `TessNbVertices`), `process_timefreq.m:97` (PSD without the option `edit`, server mode).

Seen in the web version or read in the code:
- **Important**: `bst_save.m:107`: when a file cannot be written, "Retry" deletes the old file, and "Cancel" returns as if it was saved.
- `panel_process_select.m:3414`: variable `sInputsB` does not exist.
- `panel_surface.m:725`: one 3D view option on a figure without surface.
- `bst_webread.m`: the second download method damages binary files.
- `figure_timefreq.m:708`: figure already closed. `bst_userstat.m:68`: no network.

## How to continue this log
For each change: date, what the user sees, files, how it was tested. Write "not tested" when it is not tested.
