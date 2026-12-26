# Developer manual of the web interface

How to change the interface of Brainstorm in the web browser: add a button, a tab, a window, a menu, a figure, or a new type of control.
The nine lessons contain complete code. A test applies this code to a copy of Brainstorm and uses it in a web browser, so the lessons stay correct:
`node web/tests/lessons.js` (see [Tests](#tests)).

You need to know MATLAB. TypeScript is only necessary for lessons 6 (last part), 7 and 8.

1. [How it works](#how-it-works)
2. [Work loop: change, see, test](#work-loop)
3. [Which file do I change?](#which-file)
4. [Lessons](#lessons)
5. [Table of the controls](#controls)
6. [Find the cause of a problem](#problems)
7. [Rules](#rules)
8. [Tests](#tests)
9. [Update from the official Brainstorm, and new version](#update)
10. [Checklist before a commit](#checklist)
11. [The way out of Java](#java)

<a name="how-it-works"></a>
## 1. How it works

    MATLAB, without Java                                              Web browser
    ------------------------------------------------------------      ---------------------------
    panel_filter.m, figure_topo.m, ...   the code of Brainstorm
          |  gui_component('button', ...), plot(...)
          v
    web/nojava    virtual controls (JButton.m, JList.m, ...)
    web/graphics  virtual figures  (figure.m, line.m, ...)
          |  only what changed
          v
    toolbox/web   bst_web_panel.m, bst_web_draw.m   --- event "draw" --->   web/client: draws the
                  bst_web.m (waits for the messages) <-- command --------   controls and the figures

- **The panels, menus and figures are written in MATLAB**, in `toolbox/`, exactly as before. They call `gui_component`, `java_create`, `plot`, `patch`...
- In the web version, `javax.swing.JButton` is not Java: it is the MATLAB class `web/nojava/+javax/+swing/JButton.m`. It keeps the text, the state and the callbacks of the button.
- `figure`, `line`, `patch`, `set`, `get`... are the MATLAB functions of `web/graphics`. They keep the properties of the figure.
- After each command, `toolbox/web` sends to the page only what changed. The page (React, three.js) draws it.
- When the user clicks, the page sends the number of the control. MATLAB runs the same callback as in the desktop version.

So **most changes need only MATLAB code, and the same code runs in both versions**. You change the page (`web/client`) only for something that does not exist in
Java or in the figures of MATLAB.

`bst_isweb()` is 1 in the web version. Use it only when the two versions must be different.

<a name="work-loop"></a>
## 2. Work loop: change, see, test

First installation: MATLAB R2024a or more recent, Node.js 20.19 or more recent, and a copy of the source code. Then `brainstorm web` in MATLAB, or in a terminal:

```bash
node web/gateway/src/main.js --local --home /tmp/bst_dev
```

`--local --home <folder>` uses another database: your own data are safe while you try your code.

| You changed | To see the change |
|---|---|
| A `.m` file of `toolbox/` | Type `rehash` in the tab "Command", then open the tab, window or figure again. Closing the tab without `rehash` is not enough: MATLAB is always inside a function, and does not look for changed files. |
| A class of `web/nojava`, or a function of `web/graphics` | File > Restart MATLAB |
| `web/client/src` (page: `.ts`, `.tsx`, `.css`, `.svg`) | `cd web/client && npm run build` (about 2 seconds), then reload the page. MATLAB and the figures stay open. |
| `web/contract/commands.json`, `web/gateway` | File > Quit, then start again |

To add the tab "Command": button "+" at the right of the tabs. It runs any MATLAB command. The results are in the messages of MATLAB: button with the prompt `>_`, at the top right.

<a name="which-file"></a>
## 3. Which file do I change?

| Part of the interface | File | Lesson |
|---|---|---|
| Tab at the right of the explorer (Record, Filter, Surface...) | `toolbox/gui/panel_<name>.m` | 1, 2 |
| List of the tabs of the button "+" | `ShowTabMenu` in `toolbox/web/bst_web_main.m`, `CreateWindow` in `toolbox/gui/gui_brainstorm.m` | 2 |
| Window with values, OK and Cancel | `toolbox/*/panel_<name>.m`, opened with `gui_show_dialog` | 2 |
| Simple question, message, list of choices | `java_dialog`, `bst_error`, `java_getfile`: no new file | 4 |
| Right-click menu of the database explorer | `toolbox/tree/tree_callbacks.m` | 4 |
| Double-click in the database explorer | `toolbox/tree/tree_callbacks.m`, `case 'doubleclick'` | |
| Right-click menu and keys of a figure | `toolbox/gui/figure_<type>.m`: `DisplayFigurePopup`, `FigureKeyPressedCallback` | 5 |
| Buttons over a figure | `toolbox/gui/figure_<type>.m`, `bst_javacomponent` | |
| Menu bar: File, Colormaps, Update, Plugins, Help | `Main` in `toolbox/web/bst_web_menu.m` (web), `CreateWindow` in `toolbox/gui/gui_brainstorm.m` (Java) | 6 |
| Icons | `web/client/src/icons`, `web/nojava/+org/+brainstorm/+icon/IconLoader.m` | 6 |
| Form of a process | `toolbox/process/functions/process_<name>.m`: no interface code | 9 |
| Preferences | `toolbox/gui/panel_options.m` | |
| Colors, fonts, spaces | `web/client/src/style/style.css` | 7 |
| Element that exists only in the page | `web/client/src` | 7 |
| New type of control | `web/nojava`, `toolbox/web/bst_web_panel.m`, `web/client/src/swing/ComponentView.tsx` | 8 |

<a name="lessons"></a>
## 4. Lessons

The files of the lessons are in `web/examples`. Each lesson uses the previous ones. In the blocks of code, the lines with `+` are new and the lines with `-` are removed.

### Lesson 1. Add a button to an existing panel

A panel is a function `CreatePanel` that creates controls with `gui_component`, and one function for each action.
This adds a button "Reset" to the toolbar of the tab Filter:

```diff
--- a/toolbox/gui/panel_filter.m
+++ b/toolbox/gui/panel_filter.m
@@ -50,4 +50,6 @@
         jLabelWarning.setForeground(Color(.7, 0, 0));
         jToolbar.add(Box.createHorizontalGlue());
+        % Reset button
+        gui_component('ToolbarButton', jToolbar, [], 'Reset', [], 'Disable all the filters', @(h,ev)bst_call(@SetFilters, 0, [], 0, [], 0, [], 0, 0));
         % Help button
         jButtonHelp = gui_component('ToolbarButton', jToolbar, [], 'Help', [], [], @(h,ev)bst_help('PanelFilter.html'));
```

The arguments of `gui_component` are always in the same order:

```matlab
jControl = gui_component(type, parent, position, text, options, tooltip, callback)
```

- **type**: `'button'`, `'checkbox'`, `'text'`... See the [table of the controls](#controls).
- **parent**: panel, toolbar or menu that contains the control
- **position**: place in a panel created with `gui_river`. `''` = after the previous control, `'br'` = new line, `'p'` = new paragraph, `'tab'` = next column,
  `'hfill'` / `'vfill'` = uses all the width / height, `'right'`, `'center'`, `'left'`. The words can be combined: `'br hfill'`.
- **options**: icon, size, margins, group of radio buttons, or list of values: `{IconLoader.ICON_SAVE, Dimension(25,25)}`
- **callback**: `@(h,ev)bst_call(@MyFunction, ...)`. `bst_call` displays the errors in a window. Without it, the user does not see them.

### Lesson 2. Create a new tab, a window and a figure

```bash
cp web/examples/panel_example.m toolbox/gui/panel_example.m
cp web/examples/panel_example_options.m toolbox/gui/panel_example_options.m
cp web/examples/view_example.m toolbox/gui/view_example.m
```

**The tab: `panel_example.m`.** It contains one control of each common type. The structure is the same for all the tabs:

```matlab
function bstPanelNew = CreatePanel()
    panelName = 'Example';                         % Name of the tab
    ...                                            % Creates the controls
    ctrl = struct('jTextTitle', jTextTitle, ...);  % The controls that the other functions need
    bstPanelNew = BstPanel(panelName, jPanelNew, ctrl);
end
function UpdatePanel()                             % Displays the current state of Brainstorm
    ctrl = bst_get('PanelControls', 'Example');
    if isempty(ctrl)                               % The tab is not open
        return;
    end
    ...
end
```

Two lists contain the names of the tabs, one for each version. Add the new name, and update the tab when it opens:

```diff
--- a/toolbox/gui/gui_brainstorm.m
+++ b/toolbox/gui/gui_brainstorm.m
@@ -667,5 +667,5 @@
         jPopupTab = java_create('javax.swing.JPopupMenu');
         % List possible tabs
-        panelList = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Command', 'Spikes'};
+        panelList = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Command', 'Spikes', 'Example'};
         panelRemove = {};
         % List missing tabs
@@ -1198,4 +1198,6 @@
         case 'Cluster'
             panel_cluster('UpdatePanel');
+        case 'Example'
+            panel_example('UpdatePanel');
     end
     % Select tab
--- a/toolbox/web/bst_web_main.m
+++ b/toolbox/web/bst_web_main.m
@@ -227,5 +227,5 @@
     global GlobalData;
     jPopup = javax.swing.JPopupMenu();
-    panelList   = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Command', 'Spikes'};
+    panelList   = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Command', 'Spikes', 'Example'};
     panelRemove = {};
     for iPanel = 1:length(GlobalData.Program.GUI.panels)
```

**The window: `panel_example_options.m`.** `gui_show_dialog` opens it, waits for the user, and returns the values:

```matlab
values = gui_show_dialog('Options of the plot', @panel_example_options, 1, [], options);
if isempty(values)     % Cancel
    return;
end
```

- `CreatePanel` returns the panel and its name. The arguments after the position (`options`) are the arguments of `CreatePanel`.
- **Cancel** calls `gui_hide(panelName)`: the result is empty.
- **OK** calls `bst_mutex('release', panelName)` and `gui_release_dialog(panelName)`. Then `GetPanelContents` reads the values, and the window closes.

**The figure: `view_example.m`.** Normal MATLAB code: `figure`, `axes`, `plot`, `set(hFig, 'KeyPressFcn', ...)`.
The functions that exist in the web version are the files of `web/graphics`. If a function is missing there, add a file with its name.
Be careful: `plot` resets the properties of the axes (`Tag`, `ButtonDownFcn`...). Set them after `plot`, in the two versions.

Type `rehash`, then "+" > Add: Example.

### Lesson 3. Connect the tab with the figures

Brainstorm calls one function when the user selects another figure, and one when the current time changes. Add your tab there:

```diff
--- a/toolbox/core/bst_figures.m
+++ b/toolbox/core/bst_figures.m
@@ -987,4 +987,8 @@
         end 
     end
+    % Update tab: Example
+    if gui_brainstorm('isTabVisible', 'Example')
+        panel_example('CurrentTimeChangedCallback');
+    end
 end
 
@@ -1088,4 +1092,8 @@
             % Update tab: Display (for raster plots/erpimage)
             panel_display('UpdatePanel', hFig);
+            % Update tab: Example
+            if gui_brainstorm('isTabVisible', 'Example')
+                panel_example('CurrentFigureChanged_Callback', hFig);
+            end
             % Update tab: iEEG (for time series of contacts)
             if gui_brainstorm('isTabVisible', 'iEEG')
```

In the other direction, your tab changes the state of Brainstorm with the existing functions, and all the figures follow:

| Action | Function |
|---|---|
| Current time | `panel_time('SetCurrentTime', time)` |
| Current frequency | `panel_freq('SetCurrentFreq', iFreq, 1)` |
| Selected channels | `bst_figures('SetSelectedRows', names)` |
| Current figure | `bst_figures('GetCurrentFigure')` |
| Data of a figure | `getappdata(hFig, 'TsInfo')`, `gui_figure_data(hFig)` |

Always test `gui_brainstorm('isTabVisible', 'Example')` first: a tab that is closed costs no time.

### Lesson 4. Add an item to the menu of the database explorer

`tree_callbacks.m` contains one `case` for each type of file. In the case of the recordings:

```diff
--- a/toolbox/tree/tree_callbacks.m
+++ b/toolbox/tree/tree_callbacks.m
@@ -1538,4 +1538,6 @@
                 % One data file selected only
                 if (length(bstNodes) == 1)
+                    % Duration of the file
+                    gui_component('MenuItem', jPopup, [], 'Duration', IconLoader.ICON_TS_DISPLAY, [], @(h,ev)bst_call(@ShowDuration, filenameRelative));
                     % RAW continuous files
                     if ~bst_get('ReadOnly') && ~isStat
@@ -4098,4 +4100,10 @@
 
 
+%% ===== DURATION OF A FILE =====
+function ShowDuration(DataFile)
+    DataMat = in_bst_data(DataFile, 'Time');
+    java_dialog('msgbox', sprintf('This file contains %1.3f seconds.', DataMat.Time(end) - DataMat.Time(1)), 'Duration');
+end
+
 %% ===== SIMULATE RECORDINGS OTHER FOLDERS =====
 function SimulateDataOtherStudy(SubjectFilename, iStudy, FilenameRelative)
```

- `filenameRelative` is the file of the selected node, and `bstNodes` the list of all the selected nodes.
- For an action that changes the database, add the item only when `~bst_get('ReadOnly')`.
- Submenu: `jMenu = gui_component('Menu', jPopup, [], 'Name', IconLoader.ICON_...);`, and then use `jMenu` as parent. Line: `AddSeparator(jPopup);`
- To ask a question: `java_dialog('confirm', ...)`, `'question'`, `'input'`, `'checkbox'`, `'radio'`, `'combo'`. To select a file: `java_getfile`. They work in the two versions.

### Lesson 5. Add an item and a key to the menu of a figure

For all the figures with time series:

```diff
--- a/toolbox/gui/figure_timeseries.m
+++ b/toolbox/gui/figure_timeseries.m
@@ -1504,4 +1504,7 @@
                 SetProperty(hFig, 'ShowEventsMode', newMode);
             end
+        % M : Go to the maximum
+        case 'm'
+            GoToMaximum(hFig);
         % CTRL+O : Set resolution
         case 'o'
@@ -2133,4 +2136,12 @@
 
 
+%% ===== GO TO THE MAXIMUM =====
+function GoToMaximum(hFig)
+    FigData = gui_figure_data(hFig);
+    [tmp, iMax] = max(max(abs(cat(1, FigData.F{:})), [], 1));
+    panel_time('SetCurrentTime', FigData.Time(iMax));
+end
+
+
 %% ===== POPUP MENU =====
 function DisplayFigurePopup(hFig, menuTitle, curTime, selChan)
@@ -2196,4 +2207,8 @@
     end
 
+    % ==== GO TO THE MAXIMUM ====
+    jItem = gui_component('MenuItem', jPopup, [], 'Go to the maximum', IconLoader.ICON_FIND_MAX, [], @(h,ev)bst_call(@GoToMaximum, hFig));
+    jItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_M, 0));
+
     % ==== VIDEO TIME ====
     % Get channel with Video time
```

- `setAccelerator` only displays the key next to the item. `FigureKeyPressedCallback` does the action.
- Do not use the keys of the web browser: Tab, F5, F11, F12, and Ctrl with N, T or W. They never arrive in Brainstorm.
- A menu can depend on what is under the mouse. Look at `selChan` in this function.

### Lesson 6. Menu bar, icon, and action of the page

The menu bar exists two times: one for each version.

```diff
--- a/toolbox/gui/gui_brainstorm.m
+++ b/toolbox/gui/gui_brainstorm.m
@@ -188,4 +188,5 @@
         gui_component('MenuItem', jMenuSupport, [], 'Usage statistics', IconLoader.ICON_TS_DISPLAY, [], @(h,ev)bst_userstat, fontSize);
         gui_component('MenuItem', jMenuSupport, [], 'System info', IconLoader.ICON_SCREEN1, [], @(h,ev)bst_systeminfo(1), fontSize);
+        gui_component('MenuItem', jMenuSupport, [], 'Example tab', IconLoader.ICON_TS_DISPLAY, [], @(h,ev)ShowToolTab('Example'), fontSize);
         jMenuSupport.addSeparator();
         % LICENSE
--- a/toolbox/web/bst_web_menu.m
+++ b/toolbox/web/bst_web_menu.m
@@ -281,4 +281,5 @@
             AddItem(jMenu, 'Usage statistics', IconLoader.ICON_TS_DISPLAY, @(h,ev)bst_userstat());
             AddItem(jMenu, 'System info',      IconLoader.ICON_SCREEN1, @(h,ev)view_text(bst_systeminfo(), 'System info'));
+            AddItem(jMenu, 'Example tab',      IconLoader.ICON_EXAMPLE, @(h,ev)gui_brainstorm('ShowToolTab', 'Example'));
             jMenu.addSeparator();
             AddItem(jMenu, 'License',          IconLoader.ICON_EDIT, @(h,ev)bst_web('ShowText', 'License', ReadLicense()));
--- /dev/null
+++ b/web/client/src/icons/iconExample.svg
@@ -0,0 +1,3 @@
+<svg xmlns="http://www.w3.org/2000/svg" width="16" height="16" viewBox="0 0 16 16">
+<rect x="1.5" y="1.5" width="13" height="13" rx="3" fill="#FFFFFF" stroke="#3B4859"/><path d="M4 11 L7 5 L9 9 L12 4" fill="none" stroke="#1D5FD3" stroke-width="1.5"/>
+</svg>
--- a/web/client/src/menu/main_menu.ts
+++ b/web/client/src/menu/main_menu.ts
@@ -23,4 +23,5 @@
     return [...items, { kind: 'separator' },
       { kind: 'item', text: 'Show all figures', icon: 'iconLayoutShowAll', run: showAllFigures },
+      { kind: 'item', text: 'Full screen', icon: 'iconLayoutFullarea', run: () => void document.documentElement.requestFullscreen() },
       { kind: 'separator' },
       { kind: 'item', text: 'Display and 3D graphics...', run: () => setState({ isDisplay: true }) }];
--- a/web/nojava/+org/+brainstorm/+icon/IconLoader.m
+++ b/web/nojava/+org/+brainstorm/+icon/IconLoader.m
@@ -149,4 +149,5 @@
     ICON_DOWNLOAD              = javax.swing.ImageIcon('icon/iconDownload.gif');
     ICON_EDIT                  = javax.swing.ImageIcon('icon/iconEdit.gif');
+    ICON_EXAMPLE               = javax.swing.ImageIcon('icon/iconExample.gif');
     ICON_EXPLORER              = javax.swing.ImageIcon('icon/iconExplorer.gif');
     ICON_TERMINAL              = javax.swing.ImageIcon('icon/iconTerminal.gif');
```

- **Icon**: a drawing of 16x16 points in `web/client/src/icons/<name>.svg`. Another drawing `<name>@2x.svg` is optional, for sharp screens. Its name in MATLAB is
  `IconLoader.ICON_...`. The Java version reads its icons in `brainstorm.jar`: an icon that is only in the page gives an error there. This is why the Java menu uses another icon.
- **Action of the page** ("Full screen"): it does not need MATLAB. It is in `main_menu.ts`.

### Lesson 7. Add an element to the page, with data of MATLAB

This displays the number of recordings in memory in the menu bar. Four parts: the name of the command, the answer of MATLAB, the element, the style.

Limit of this example: the page asks MATLAB again only when a figure opens or closes. If a script loads recordings without a figure, the number is old. For an element that is always correct, MATLAB must send an event (`bst_web('Send', eventName, sEvent)`).

```diff
--- a/toolbox/web/bst_web_commands.m
+++ b/toolbox/web/bst_web_commands.m
@@ -43,4 +43,8 @@
     case 'memory.unload'
         bst_memory('UnloadAll', 'Forced');
+    case 'memory.files'
+        global GlobalData; %#ok<TLEV>
+        names = {GlobalData.DataSet.DataFile};
+        result.names = names(~cellfun(@isempty, names));
 
     % ===== DATABASE EXPLORER =====
--- /dev/null
+++ b/web/client/src/menu/LoadedFiles.tsx
@@ -0,0 +1,20 @@
+import { useEffect, useState } from 'react';
+import { call } from '../api/connection';
+import { toList } from '../api/decode';
+import type { List } from '../api/types';
+import { useStore } from '../state/store';
+
+/** Number of recordings in the memory of MATLAB. The names are in the tooltip */
+export function LoadedFiles() {
+  // This element is drawn again when a figure is opened or closed
+  const figures = useStore((s) => s.figures);
+  const [names, setNames] = useState<string[]>([]);
+  useEffect(() => {
+    let isCurrent = true;
+    call<{ names: List<string> }>('memory.files').then((answer) => isCurrent && setNames(toList(answer.names))).catch(() => {});
+    // An older answer must not replace a newer one
+    return () => void (isCurrent = false);
+  }, [figures]);
+  if (names.length === 0) return null;
+  return <span className="menubar-files" title={names.join('\n')}>{names.length} in memory</span>;
+}
--- a/web/client/src/menu/MenuBar.tsx
+++ b/web/client/src/menu/MenuBar.tsx
@@ -12,4 +12,5 @@
 import { toggleTheme, useTheme } from '../state/theme';
 import { Icon } from '../text/Icon';
+import { LoadedFiles } from './LoadedFiles';
 import { loadMainMenu } from './main_menu';
 import { Menu } from './Menu';
@@ -64,4 +65,5 @@
       </nav>
       {isSlow && <div className="menubar-busy" role="status"><span className="spinner" />MATLAB is working</div>}
+      <LoadedFiles />
       <div className="toolbar">
         <button type="button" className="tool-button" onClick={() => void editPreferences()} title="Edit preferences" aria-label="Edit preferences"><Icon name="iconProperties" /></button>
--- a/web/client/src/style/style.css
+++ b/web/client/src/style/style.css
@@ -404,4 +404,8 @@
 }
 
+.menubar-files {
+  color: var(--green);
+}
+
 .toolbar {
   display: flex;
--- a/web/contract/commands.json
+++ b/web/contract/commands.json
@@ -2,4 +2,5 @@
   "session.info": "Version of Brainstorm and MATLAB",
   "memory.unload": "Close all figures and clear memory",
+  "memory.files": "Names of the recordings in memory",
   "tree.get": "All the nodes of the database explorer",
   "tree.expand": "Read the files of a folder {id}",
```

- `call('name', params)` sends a command and waits for the answer. The gateway refuses the commands that are not in `commands.json`.
- `toList` is necessary: in JSON, MATLAB writes a list of one element as this element alone.
- `useStore((s) => s.figures)`: the element is drawn again when this value changes. The other values are in `state/store.ts`.
- In MATLAB, `bst_web('Send', 'name', struct(...))` sends an event to all the pages. The page reads them in the function `receive` of `state/actions.ts`.
- Use only the colors `var(--...)` that are at the top of `style.css`: each one has a value for the light and for the dark theme.

### Lesson 8. Create a new type of control

The other controls copy the ones of Java. This one does not exist in Java: a button that selects a color. The class is short:

```bash
cp web/examples/ColorField.m web/nojava/+org/+brainstorm/+web/ColorField.m
```

```matlab
classdef ColorField < javax.swing.JComponent
properties
    RGB = [0 0 0];
end
methods
    ...
    function setColor(this, RGB)
        this.RGB = RGB;
        this.touch();        % The page receives the new state of this control
    end
end
end
```

Then the way from MATLAB to the page (`Convert`), the way back (`SetValue`), and the drawing (`ColorView`):

```diff
--- a/toolbox/gui/panel_example.m
+++ b/toolbox/gui/panel_example.m
@@ -68,4 +68,11 @@
     gui_component('label', jPanelMain, 'br', 'Color:');
     jComboColor = gui_component('combobox', jPanelMain, 'tab hfill', [], {{'Automatic', 'Black', 'Blue'}}, 'Color of the signals', @(h,ev)bst_call(@Log, 'Color'));
+    % Color: this control does not exist in Java
+    if bst_isweb()
+        jColor = org.brainstorm.web.ColorField([0 0 1]);
+        jColor.setToolTipText('Another color');
+        java_setcb(jColor, 'ActionPerformedCallback', @(h,ev)Log(sprintf('Color %1.1f %1.1f %1.1f', jColor.getColor())));
+        jPanelMain.add(jColor);
+    end
     % Check box
     jCheckAbs = gui_component('checkbox', jPanelMain, 'br', 'Absolute values', [], 'Plot the absolute values of the signals', @(h,ev)bst_call(@Log, 'Absolute values'));
--- a/toolbox/web/bst_web_panel.m
+++ b/toolbox/web/bst_web_panel.m
@@ -272,4 +272,6 @@
             s.isVertical = (jComp.Orientation == 0);
             s.weight     = jComp.Weight;
+        case 'ColorField'
+            s.rgb = round(255 * jComp.RGB);
         case 'JProgressBar'
             s.value = jComp.Value;
@@ -691,4 +693,7 @@
         case 'javax.swing.JTabbedPane'
             jComp.setSelectedIndex(value);
+        case 'org.brainstorm.web.ColorField'
+            jComp.setColor(double(value(:)') / 255);
+            jComp.fire('ActionPerformedCallback');
         case 'org.brainstorm.tree.BstTree'
             nodes = jComp.getNodes();
--- a/web/client/src/api/types.ts
+++ b/web/client/src/api/types.ts
@@ -191,4 +191,6 @@
   isGlue?: boolean;
   isHorizontal?: boolean;
+  /** ColorField: values between 0 and 255 */
+  rgb?: number[];
 }
 
--- a/web/client/src/style/style.css
+++ b/web/client/src/style/style.css
@@ -1678,4 +1678,10 @@
 }
 
+.ui-color {
+  width: 40px;
+  height: 20px;
+  padding: 1px;
+}
+
 .ui-slider {
   min-width: 24px;
--- a/web/client/src/swing/ComponentView.tsx
+++ b/web/client/src/swing/ComponentView.tsx
@@ -57,4 +57,5 @@
     case 'JTable': return <Table {...props} />;
     case 'JProgressBar': return <progress className="ui-progress" max={(props.c.max ?? 100) - (props.c.min ?? 0)} value={props.c.isIndeterminate ? undefined : (props.c.value ?? 0) - (props.c.min ?? 0)} />;
+    case 'ColorField': return <ColorView {...props} />;
     case 'JSeparator': return <div className="ui-separator" role="separator" />;
     case 'Box': return <span className={props.c.isGlue ? 'ui-glue' : 'ui-strut'} style={getSize(props.c, true)} />;
@@ -327,4 +328,16 @@
 }
 
+function ColorView({ id, c }: ViewProps) {
+  const field = useFieldProps(id, c);
+  const value = `#${(c.rgb ?? [0, 0, 0]).map((v) => v.toString(16).padStart(2, '0')).join('')}`;
+  const send = (text: string) => {
+    const rgb = [1, 3, 5].map((i) => parseInt(text.slice(i, i + 2), 16));
+    // The page displays the new color before the answer of MATLAB
+    components.change(id, { rgb });
+    sendEvent(id, 'change', { value: rgb }, 'color');
+  };
+  return <input type="color" className="ui-color" data-ui={id} value={value} disabled={c.enabled === false} title={getTitle(c)} {...field} onChange={(e) => send(e.target.value)} />;
+}
+
 function ComboView({ id, c }: ViewProps) {
   const field = useFieldProps(id, c);
```

- `this.touch()`: this control changed. `this.touch(true)`: its children also changed.
- `jComp.fire('ActionPerformedCallback')` runs the callback of the control.
- `sendEvent(id, type, params, key)`: with a `key`, only the last value is sent when the user moves fast.
- `useFieldProps` gives the control its name for the screen readers: the label before it.

### Lesson 9. A process with options: no interface code

Brainstorm creates the form of a process from the list of its options. In the source code:

```bash
cp web/examples/process_example.m toolbox/process/functions/process_example.m
```

To try a process without changing Brainstorm, copy it to the folder of `bst_get('UserProcessDir')`.

```matlab
% Number: {value, unit, number of decimals}
sProcess.options.gain.Comment = 'Gain: ';
sProcess.options.gain.Type    = 'value';
sProcess.options.gain.Value   = {2, '', 1};
% The controls of the class "Limit" are enabled only when the check box is selected
sProcess.options.islimit.Type       = 'checkbox';
sProcess.options.islimit.Controller = 'Limit';
sProcess.options.limit.Class        = 'Limit';
```

Types of options:

| Content | Types |
|---|---|
| Numbers, time, frequencies | `value`, `range`, `timewindow`, `baseline`, `poststim`, `freqrange`, `freqsel`, `groupbands` |
| Text | `text`, `textarea`, `label` |
| Choice | `checkbox`, `radio`, `radio_line`, `radio_label`, `radio_linelabel`, `combobox`, `combobox_label`, `list_vertical`, `list_horizontal` |
| Elements of Brainstorm | `channelname`, `subjectname`, `montage`, `cluster`, `scout`, `atlas`, `event` |
| Files, windows | `filename`, `datafile`, `editpref` (opens a window with options), `button` |
| Presentation | `separator` |

They are all in `UpdateProcessOptions` of `toolbox/process/panel_process_select.m`. The processes of `toolbox/process/functions` are good examples.

<a name="controls"></a>
## 5. Table of the controls

| Type for `gui_component` | Control | Read the value | Default callback: when |
|---|---|---|---|
| `button`, `toolbarbutton` | Button | | ActionPerformed: click |
| `toggle`, `toolbartoggle` | Button that stays pressed | `isSelected()` | ActionPerformed: click |
| `checkbox` | Check box | `isSelected()` | ActionPerformed: click |
| `radio` | Radio button. Put `ButtonGroup()` in the options | `isSelected()` | ActionPerformed: click |
| `text`, `texttime` | Text on one line, number | `char(j.getText())` | KeyTyped: each key |
| `textarea`, `textfreq` | Text on several lines | `char(j.getText())` | FocusLost: click on another control |
| `combobox` | List of values: `{{'A', 'B'}}` in the options. With `setEditable(1)`, the user can also write a new value: the index is then -1 | `getSelectedIndex()`, `getSelectedItem()` | ItemStateChanged |
| `spinner` | Number with arrows | `getValue()` | MouseReleased |
| `label` | Text | | MouseClicked |
| `toolbar`, `panel` | Contains other controls. Prefer `gui_river` for a panel | | |
| `menu` | Menu, submenu | | MenuSelected: the menu opens |
| `menuitem`, `checkboxmenuitem`, `radiomenuitem` | Item of a menu | `isSelected()` | ActionPerformed: click |

Without `gui_component` (see `panel_example.m`):
- List: `java_create('javax.swing.JList')` in a `JScrollPane`. Values: `getSelectedIndices()`. Callbacks: `ValueChangedCallback`, `MouseClickedCallback`.
- Slider: `javax.swing.JSlider(min, max, value)`. Value: `getValue()`. Callback: `MouseReleasedCallback`.
- Table: `javax.swing.JTable`, see `panel_channel_editor.m`. Tabs in a window: `JTabbedPane`, see `panel_protocols.m`.
- **Number with limits**: `gui_validate_text(jText, [], [], {min, max, sfreq}, unit, decimals, value, callback)`. `sfreq`: number of possible values in one unit, for example 100 for steps of 0.01. Use it for all the numbers: after the key Enter, or when the user leaves the field, it rounds the value and keeps it between the limits. A text that is not a number is replaced by the previous value.

Other callback: `java_setcb(jControl, 'FocusLostCallback', @(h,ev)...)`.

<a name="problems"></a>
## 6. Find the cause of a problem

| What you see | Cause | What to do |
|---|---|---|
| "This window is not available in the browser yet" | The code uses a Java class or function that is not in `web/nojava` | Read the messages of MATLAB: they give the name and the line. Add the function to the class. `node --test web/tests/code/java_functions.test.js` finds most of them without MATLAB. |
| Nothing happens after a click | Error in a callback without `bst_call` | Read the messages of MATLAB |
| The change has no effect | MATLAB uses the old file | `rehash`, see the [work loop](#work-loop) |
| The value is correct in MATLAB, but not in the page | The class changed a property without `this.touch()` | Add it |
| The callback runs again and again | `UpdatePanel` changes a control, and this runs its callback | Remove the callback during the update: see the list in `UpdatePanel` of `panel_example.m` |
| "Unknown command" | The name is not in `commands.json`, or the gateway did not start again | File > Quit, then start again |
| Error in the page | | Key F12 of the web browser: tabs Console, and Network > `call` (each command and its answer) |

The debugger of MATLAB (`dbstop`, `keyboard`) does not work in this version, because MATLAB has no window. Use `disp` or `fprintf`, and read the messages of MATLAB.
In the tab "Command", `ctrl = bst_get('PanelControls', 'Example'); ctrl.jTextTitle.getText()` gives the state of a control.
For a long problem in a panel, start the Java version: the code is the same, and the debugger works.

`node web/gateway/src/main.js --log messages.txt` writes all the messages in a file.

<a name="rules"></a>
## 7. Rules

1. **Keep the computation separate from the interface.** A computation function can only use `bst_progress`, `bst_report` and `bst_error`. An interface change must not change a result.
2. Write new panels with `gui_component`, `gui_river`, `java_create`, `java_dialog`, `java_getfile`. Then they work in the two versions.
3. Do not call real Java in new code (`java.io`, `java.util`, `java.net`...). There is a MATLAB function for almost everything: `dir`, `containers.Map`, `datestr`, `webread`.
4. The indices of the controls start at 0, the ones of MATLAB at 1. Texts of controls: always `char(...)`.
5. Each button with only an icon needs a tooltip. It is also its name for the screen readers.
6. Use `bst_call` in all the callbacks, and `bst_progress` for an action longer than one second.
7. Large files are never read when a menu opens: the menu must appear immediately.
8. Do not send a file name or a command from the page to MATLAB without a check: see [SAFETY.md](SAFETY.md).
9. Keep the end of line (CRLF or LF) of the existing files.

<a name="tests"></a>
## 8. Tests

| Command | What | Time |
|---|---|---|
| `cd web/client && npm test` | Functions of the page | 5 s |
| `cd web/gateway && npm test` | Gateway | 10 s |
| `node --test web/tests/code/java_functions.test.js` | The names of the Java functions used by Brainstorm exist in `web/nojava`. It does not check what they do: each new window also needs a test in the page | 1 s |
| `node --test web/tests/e2e/<name>.test.js` | Real MATLAB and real web browser. Preparation: [README.md](README.md#tests) | 1 to 5 min each |
| `node web/tests/lessons.js` | The lessons of this manual, in a temporary copy of Brainstorm | 2 min |

A new part of the interface needs a test in `web/tests/e2e`. The easiest way is to copy a test of `lessons.test.js`. Use the texts that the user sees:

```js
await page.getByRole('button', { name: 'Reset' }).click();
await ready();   // MATLAB finished
assert.equal(await tab().getByLabel('Low-pass:').isChecked(), false);
```

After an update from the main Brainstorm: see the [next part](#update). If a lesson does not apply anymore, `lessons.js` gives the name of the file: correct the block of code in this manual.

<a name="update"></a>
## 9. Update from the official Brainstorm, and new version

**Update.** The branch `web-gui` has the complete code of Brainstorm. 24 existing files have small changes, all the other files of the web version are new.

1. Work in a new branch: `git fetch upstream`, `git switch -c update web-gui`, `git merge upstream/master`.
2. Most conflicts are in the 24 changed files. The new files can also be in conflict if the official version adds, renames or deletes a file with the same name. List of the changed files: `git diff --stat --diff-filter=M upstream/master...web-gui -- '*.m'`. Keep the new code of Brainstorm **and** the small change (most of them use `bst_isweb()`).
3. Some functions of Brainstorm have another version in `web/nojava` or `web/graphics`, for the web interface only. If the original function changed, its web version can need the same change. This command displays the functions that changed since the last update (nothing displayed: nothing to do):

   ```bash
   for f in web/nojava/*.m web/graphics/*.m; do git ls-files "toolbox/**/$(basename $f)" "external/**/$(basename $f)"; done | xargs git diff web-gui...upstream/master --stat --
   ```
4. Run `java_functions.test.js`: it gives the names of the Java functions that are missing.
5. Run all the tests, in the three web browsers, with the oldest and the newest MATLAB that you have. Start also the desktop version one time.

**The branch `brainstorm-bugfixes`.** It contains corrections of Brainstorm itself. If the two branches are merged, there are two conflicts:
- `db_save.m`, two places. First: keep the three lines with `bst_web_sync('Saved', ...)`, then the lines of the corrections. Second: keep the `try ... catch` of the corrections, and add `if bst_isweb(), bst_web_sync('Merged', BstMat); end` after the `bst_save` that is inside.
- `figure_connect.m`: keep `current_arrow = RegionArrows(i);` of the corrections, then `HideSecondArrow(current_arrow);` of the web version.

The two branches also protect the work of another Brainstorm in two different ways. Keep both, and test them together: this was not tested yet.
- `brainstorm-bugfixes`: `db_protocol_version.m` compares an identifier written in `protocol.mat` (field `ProtocolVersions` of `brainstorm.mat`).
- `web-gui`: `bst_web_sync.m` compares the date and the size of `protocol.mat` (field `ProtocolsListFiles`), and asks the user.

Then run the tests of the two branches.

**New version for the users.**
1. Copy a test database first. Never test with your only copy of a database.
2. All the tests pass, `npm audit` in `web/client` and `web/gateway` finds nothing, `CHANGES.md` is up to date.
3. Put a tag on the commit: `git tag web-<date>`. The page is built again on the computer of each user, at the first start after an update.
4. **To go back**: File > Quit, `git checkout <previous tag>`, start again. The databases have the same format in the two versions.

There is no compiled version of the web interface: it needs MATLAB.

<a name="checklist"></a>
## 10. Checklist before a commit

- [ ] It works in the web version **and** in the Java version (as long as the two exist).
- [ ] Narrow window (1024x640): no button is hidden. Dark theme: all the texts are readable.
- [ ] It works with the keyboard: Tab, Enter, Escape.
- [ ] No figure open, no file selected, read-only protocol: no error.
- [ ] The messages of MATLAB and the console of the web browser contain no error.
- [ ] There is a test, and `npm test` and `java_functions.test.js` pass.
- [ ] No name, password or personal folder in the code.
- [ ] `CHANGES.md` and `GUIDE.md` are up to date if the user sees the change.

<a name="java"></a>
## 11. The way out of Java

The web version already runs without Java. This is a proposal for the end of the Java version, in four steps. Each step can be stopped or reversed.

1. **Now: two versions, one code.** All the new panels follow the rules above. The web version is tested with each update of Brainstorm.
2. **The web version becomes the default.** `brainstorm` opens the page, `brainstorm java` the old window. Keep the two for at least one release, and collect the problems of the users.
3. **Remove Java.** Before this step, replace what still needs it:
   - Import of `.mff` files (EGI): its library is in Java.
   - Export of a figure to Plotly: only in the Java version.
   - Functions that use Java for something else than the interface, for example files and network in `toolbox/io` and `toolbox/core`. `web/nojava` contains the MATLAB version of the ones that the web version uses.

   Then `web/nojava` and `web/graphics` are always in the path, and the folder `java/`, `CreateWindow` in `gui_brainstorm.m`, `gui_layout.m` and the tests `bst_isweb()` can be removed.
4. **Clean the names, slowly.** `javax.swing.JButton` is then only the name of a MATLAB class. Nothing has to be written again at once. When a panel changes, its code can use simpler names.

What does not depend on Java, and stays: the computation functions, the database, the scripts, the processes, `figure_*.m`, `panel_*.m`.
