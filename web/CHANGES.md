# Log of the changes: Brainstorm web interface

"Tested" = a test was run. "Read" = checked only in the code. The commits are on the branch `web-gui`.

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

## Existing Brainstorm files that were changed (21)
All the other code is in new files (`web`, `toolbox/web`).
| File | Why | Effect on the desktop |
|---|---|---|
| brainstorm.m | New command `brainstorm web` | None for the other commands |
| bst_error, bst_progress, java_dialog, java_getfile, view_text | In web mode, the message goes to the page | None: only in web mode |
| db_save | In web mode: detects the changes of another Brainstorm | None: only in web mode |
| bst_get, bst_startup | User folder and fonts without Java | None with Java |
| bst_colormaps, panel_protocols, tree_callbacks | Same instruction written in a form that works without Java | Same result expected |
| bst_figures, bst_userstat, figure_3d, figure_connect, figure_timeseries, gui_figure_data, panel_ieeg, panel_surface, view_contactsheet | `get`/`set` instead of the dot (`hAxes.XTick`) | Same result expected |

"Same result expected": read in the code by the MATLAB reviewer, not measured line by line on the desktop.

## Errors of Brainstorm itself, found and not changed
- `panel_process_select.m:3414`: variable `sInputsB` does not exist.
- `out_figure_timeseries.m:188`, `gui_figure_data.m:158`: "Export to database" with a montage.
- `panel_surface.m:725`: one 3D view option on a figure without surface.
- `process_bandpass.m:145`: no clear message when both frequencies are 0.

## How to continue this log
For each change: date, what the user sees, files, how it was tested. Write "not tested" when it is not tested.
