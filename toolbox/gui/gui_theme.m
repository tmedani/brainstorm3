function varargout = gui_theme(varargin)
% GUI_THEME: Visual theme of the Brainstorm interface (colors, borders, spacing). Style only.
%
% USAGE:  isOn   = gui_theme('IsEnabled')
%                  gui_theme('SetEnabled', isOn)              % Restart Brainstorm to apply
%         C      = gui_theme('GetColors')                     % Palette (java.awt.Color objects)
%                  gui_theme('Component', jComp, compType)     % Called by gui_component
%         jBord  = gui_theme('TitledBorder', jBorder)         % Called by java_scaled('titledborder')
%                  gui_theme('MainWindow', jFrame, jMenuBar, jTabTools, jTabProcess, jSplitV, jSplitH)
%                  gui_theme('Panel', jPanel)                  % Called by gui_show for docked/floating panels
%                  gui_theme('TabSelection', jTabbedPane)      % Called when tabs or tab colors change
%
% NOTES:
%    - Style only: no callback, label or order of controls is modified, and the controls keep the size
%      given by the look and feel, except for a few deliberate spacing rules (scaled with the interface):
%      tree rows of at least 22 px, a small gap between check boxes / radio buttons and their text,
%      padding around sliders, padded tab titles.
%    - Nothing is changed globally: the Swing look and feel and the UIManager defaults shared with
%      the Matlab desktop are left untouched. Only per-component properties are used.
%    - Colors that Brainstorm sets on purpose (enabled/disabled/warning states) are never replaced:
%      only the look-and-feel defaults (UIResource) are restyled.
%    - Adapts to the look and feel used by Matlab (see GetPlatform): Linux (JGoodies Plastic),
%      Windows (Windows L&F), macOS (Aqua: lighter theme that keeps the native macOS controls).
%    - The style classes of brainstorm.jar (package org.brainstorm.style, source:
%      https://github.com/brainstorm-tools/bst-java) paint the database tree, lists and toolbar buttons.
%      They are off by default and turned on by the first call to this function when the theme is on,
%      before the trees and lists are created. No effect with an older brainstorm.jar.
%    - Turn the theme off: gui_theme('SetEnabled', 0), then restart Brainstorm (preference GuiTheme).
%    - Best effort: styling errors are ignored and never stop the interface from being created; the
%      components styled before an error keep their new style.
%    - Debugging: setappdata(0, 'BstThemePlatform', 'aqua') (or 'windows', 'plastic') applies the rules
%      of another platform.

% @=============================================================================
% This function is part of the Brainstorm software:
% https://neuroimage.usc.edu/brainstorm
%
% Copyright (c) University of Southern California & McGill University
% This software is distributed under the terms of the GNU General Public License
% as published by the Free Software Foundation. Further details on the GPLv3
% license can be found at http://www.gnu.org/copyleft/gpl.html.
%
% FOR RESEARCH PURPOSES ONLY. THE SOFTWARE IS PROVIDED "AS IS," AND THE
% UNIVERSITY OF SOUTHERN CALIFORNIA AND ITS COLLABORATORS DO NOT MAKE ANY
% WARRANTY, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO WARRANTIES OF
% MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, NOR DO THEY ASSUME ANY
% LIABILITY OR RESPONSIBILITY FOR THE USE OF THIS SOFTWARE.
%
% For more information type "brainstorm license" at command prompt.
% =============================================================================@

try
    eval(macro_method);
catch
    % Styling must never break the interface: return the input unchanged when an output is expected
    if (nargout >= 1)
        if (nargin >= 2)
            varargout{1} = varargin{2};
        else
            varargout{1} = [];
        end
    end
end
end


%% ===== ENABLED =====
function isOn = IsEnabled()
    global GlobalData;
    isOn = 1;
    try
        % Never style in headless mode
        if isempty(GlobalData) || ~isfield(GlobalData, 'Program') || ~isfield(GlobalData.Program, 'GuiLevel') || (GlobalData.Program.GuiLevel < 0)
            isOn = 0;
        % User preference
        elseif isfield(GlobalData, 'Preferences') && isfield(GlobalData.Preferences, 'GuiTheme') && strcmpi(GlobalData.Preferences.GuiTheme, 'classic')
            isOn = 0;
        end
    catch
        isOn = 0;
    end
    % Java part of the theme (brainstorm.jar): same state. The first call comes from the menus of the main
    % window (gui_component), before the trees and lists are created.
    SyncJar(isOn);
end

% Turn the style classes of brainstorm.jar on or off (off by default in the jar; no effect with an older jar)
function SyncJar(isOn)
    persistent lastState;
    if ~isempty(lastState) && (lastState == isOn)
        return;
    end
    lastState = isOn;
    try
        if (exist('org.brainstorm.style.BstTheme', 'class') == 8)
            org.brainstorm.style.BstTheme.setEnabled(logical(isOn));
        end
    catch
    end
end

function SetEnabled(isOn) %#ok<DEFNU>
    global GlobalData;
    if isOn
        GlobalData.Preferences.GuiTheme = 'modern';
    else
        GlobalData.Preferences.GuiTheme = 'classic';
    end
    disp('BST> Interface theme changed: restart Brainstorm to apply.');
end


%% ===== PLATFORM =====
% Look and feel family in use, which decides what can be styled safely:
%    'plastic' : JGoodies Plastic (Matlab on Linux)       => full theme
%    'windows' : Windows look and feel (Matlab on Windows) => full theme, native tab and button shapes
%    'aqua'    : macOS Aqua (Matlab on macOS)              => light theme, native macOS controls kept
%    'other'   : any other look and feel (Metal, GTK...)   => same as 'windows'
function lafType = GetPlatform()
    persistent lafClass lafCache;
    try
        curClass = char(javax.swing.UIManager.getLookAndFeel().getClass().getName());
    catch
        curClass = '';
    end
    if isempty(lafCache) || ~strcmp(curClass, lafClass)
        lafClass = curClass;
        cl = lower(curClass);
        if ~isempty(strfind(cl, 'jgoodies'))
            lafCache = 'plastic';
        elseif ~isempty(strfind(cl, 'aqua')) || ~isempty(strfind(cl, 'apple'))
            lafCache = 'aqua';
        elseif ~isempty(strfind(cl, 'windows'))
            lafCache = 'windows';
        else
            lafCache = 'other';
        end
    end
    lafType = lafCache;
    % Debugging: apply the rules of another platform with setappdata(0, 'BstThemePlatform', 'aqua')
    if isappdata(0, 'BstThemePlatform')
        lafType = getappdata(0, 'BstThemePlatform');
    end
end

function isAqua = IsAqua()
    isAqua = strcmp(GetPlatform(), 'aqua');
end


%% ===== PALETTE =====
function C = GetColors()
    persistent Cache;
    if isempty(Cache)
        rgb = @(r,g,b) java.awt.Color(r/255, g/255, b/255);
        Cache.Surface      = rgb(255, 255, 255);   % Header strips, lists, text fields
        Cache.Border       = rgb(214, 218, 224);   % 1px frames and separators
        Cache.BorderStrong = rgb(176, 183, 194);   % Text fields, buttons
        Cache.Text         = rgb( 31,  41,  55);   % Primary text (14.7:1 on white)
        Cache.Accent       = rgb( 13,  82, 204);   % Brainstorm blue (6.8:1 on white, 5.6:1 on panel grey)
    end
    C = Cache;
end


%% ===== HELPERS =====
% Scaled pixel value
function v = px(v)
    try
        v = round(v * bst_get('InterfaceScaling') / 100);
    catch
        v = round(v);
    end
end

% 1px line border. radius>0: rounded corners (JIDE PartialLineBorder, shipped with Matlab on all
% platforms); falls back to the standard Swing border when it is not available
function jBorder = LineBorder(jColor, radius)
    persistent isJide;
    if isempty(isJide)
        isJide = (exist('com.jidesoft.swing.PartialLineBorder', 'class') == 8);
    end
    jBorder = [];
    if (radius > 0) && isJide
        try
            jBorder = com.jidesoft.swing.PartialLineBorder(jColor, 1, true, px(radius));
        catch
            isJide = false;
        end
    end
    if isempty(jBorder)
        jBorder = javax.swing.border.LineBorder(jColor, 1, radius > 0);
    end
end

function jBorder = EmptyBorder(t, l, b, r)
    jBorder = javax.swing.BorderFactory.createEmptyBorder(px(t), px(l), px(b), px(r));
end

function jBorder = Compound(jOuter, jInner)
    jBorder = javax.swing.BorderFactory.createCompoundBorder(jOuter, jInner);
end

% Buttons: the look-and-feel border is a frame + the button margin, and Brainstorm often changes the margin
% after creating the button (setMargin). So only the frame part is fixed here, and the margin is read live
% (Swing MarginBorder, as in the look-and-feel border): a later setMargin resizes the button as before.
function jBorder = FrameKeepInsets(jComp, jOldBorder, jColor, radius)
    jIns = jOldBorder.getBorderInsets(jComp);
    jLine = LineBorder(jColor, radius);
    jLin = jLine.getBorderInsets(jComp);
    jMar = [];
    if isa(jComp, 'javax.swing.AbstractButton')
        jMar = jComp.getMargin();
    end
    if isempty(jMar) || (jMar.top > jIns.top) || (jMar.left > jIns.left) || (jMar.bottom > jIns.bottom) || (jMar.right > jIns.right)
        jMar = java.awt.Insets(0, 0, 0, 0);
        isLive = 0;
    else
        isLive = 1;
    end
    jFixed = javax.swing.BorderFactory.createEmptyBorder(max(jIns.top-jLin.top-jMar.top,0), max(jIns.left-jLin.left-jMar.left,0), ...
        max(jIns.bottom-jLin.bottom-jMar.bottom,0), max(jIns.right-jLin.right-jMar.right,0));
    jBorder = Compound(jLine, jFixed);
    if isLive
        jBorder = Compound(jBorder, javaObject('javax.swing.plaf.basic.BasicBorders$MarginBorder'));
    end
end

% Flat rendering: JGoodies Plastic option (ignored by the other look and feels)
function Flat(jComp)
    jComp.putClientProperty('Plastic.is3D', java.lang.Boolean.FALSE);
end

% Color, border or margin installed by the look and feel (not set explicitly by Brainstorm).
% An empty value is NOT a default: Brainstorm often removes borders on purpose with setBorder([]).
function isDef = IsDefault(jObj)
    isDef = ~isempty(jObj) && isa(jObj, 'javax.swing.plaf.UIResource');
end


%% ===== COMPONENT (called from gui_component) =====
function Component(jComp, compType) %#ok<DEFNU>
    if isempty(jComp) || ~IsEnabled()
        return;
    end
    C = GetColors();
    isAqua = IsAqua();
    try
        switch lower(compType)
            case 'button'
                Flat(jComp);
                % Rounded 1px frame, same total insets as the look-and-feel border (no size change)
                if ~isAqua && IsDefault(jComp.getBorder())
                    jComp.setBorder(FrameKeepInsets(jComp, jComp.getBorder(), C.BorderStrong, 5));
                end
            case {'toggle', 'combobox', 'toolbarbutton', 'toolbartoggle'}
                Flat(jComp);
            case {'text', 'texttime'}
                % macOS: keep the native rounded field and focus ring
                if ~isAqua
                    jComp.setBorder(Compound(LineBorder(C.BorderStrong, 5), EmptyBorder(2, 3, 3, 3)));
                end
            case 'spinner'
                if ~isAqua
                    jComp.setBorder(LineBorder(C.BorderStrong, 5));
                end
            case {'checkbox', 'radio'}
                jComp.setOpaque(0);
                LabelGap(jComp);
            case 'toolbar'
                Flat(jComp);
                jComp.setOpaque(0);
            case {'menuitem', 'radiomenuitem', 'checkboxmenuitem', 'menu'}
                if isAqua
                    % macOS: native menus (often in the system menu bar)
                elseif isa(jComp.getParent(), 'javax.swing.JMenuBar')
                    % Top-level menus: let the menu bar strip show through (selection is still painted)
                    jComp.setOpaque(0);
                else
                    % Drop-down items: more vertical space
                    jComp.setBorder(EmptyBorder(3, 2, 3, 8));
                end
            case 'menubar'
                % Panel toolbars (Record, Scout, iEEG...): white strip with a thin separator line
                Flat(jComp);
                jComp.setOpaque(1);
                jComp.setBackground(C.Surface);
                jComp.setBorder(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border));
        end
    catch
        % Styling must never break the interface
    end
end


%% ===== TITLED BORDER (called from java_scaled) =====
% Section frame: 1px soft line, bold accent title. Remains a javax.swing.border.TitledBorder
% (setTitle is used on it). Disabled sections keep a grey title (painted by Swing).
function jBorder = TitledBorder(jBorder) %#ok<DEFNU>
    if ~IsEnabled() || ~isa(jBorder, 'javax.swing.border.TitledBorder')
        return;
    end
    C = GetColors();
    try
        jBorder.setBorder(LineBorder(C.Border, 8));
        jBorder.setTitleColor(C.Accent);
        jFont = jBorder.getTitleFont();
        if ~isempty(jFont)
            jBorder.setTitleFont(java.awt.Font(jFont.getName(), java.awt.Font.BOLD, jFont.getSize()));
        end
    catch
    end
end


%% ===== TABBED PANE: FLAT TABS =====
% JGoodies Plastic options (Matlab on Linux); ignored by the other look and feels.
function TabbedPane(jTab)
    if isempty(jTab) || ~IsEnabled()
        return;
    end
    try
        jTab.putClientProperty('jgoodies.embeddedTabs', java.lang.Boolean.TRUE);
        jTab.putClientProperty('Plastic.is3D', java.lang.Boolean.FALSE);
    catch
    end
    TabSelection(jTab);
end


%% ===== TAB SELECTION: ACCENT UNDERLINE =====
% Each tab title is displayed by a label that mirrors the tab (same title, icon and state), with an
% accent underline on the selected tab. The tab titles themselves are not modified (used as keys).
% The title painted by the look and feel is made transparent; a color set on purpose on a tab
% (SetToolTabColor, e.g. red "Filter" tab when a filter is active) is kept and shown by the label.
function TabSelection(jTab)
    % macOS: the native selected tab is already clear
    if isempty(jTab) || ~IsEnabled() || IsAqua()
        return;
    end
    C = GetColors();
    jClear = java.awt.Color(0, 0, 0, 0);
    isBottom = (jTab.getTabPlacement() == javax.swing.JTabbedPane.BOTTOM);
    iSel = jTab.getSelectedIndex();
    for i = 0:jTab.getTabCount()-1
        try
            % Get or create the tab label (custom tab components, e.g. "+", are left untouched)
            jLabel = jTab.getTabComponentAt(i);
            isNew = isempty(jLabel);
            if isNew
                jLabel = java_create('javax.swing.JLabel');
                jLabel.putClientProperty('BstThemeTab', java.lang.Boolean.TRUE);
            elseif isempty(jLabel.getClientProperty('BstThemeTab'))
                continue;
            end
            % Tab color: transparent = already handled; black or default = normal (SetToolTabColor
            % uses black to reset a tab); any other color is meaningful and kept
            jFg = jTab.getForegroundAt(i);
            if isempty(jFg) || IsDefault(jFg) || ((jFg.getRed() == 0) && (jFg.getGreen() == 0) && (jFg.getBlue() == 0) && (jFg.getAlpha() == 255))
                jLabel.putClientProperty('BstTabColor', []);
            elseif (jFg.getAlpha() ~= 0)
                jLabel.putClientProperty('BstTabColor', jFg);
            end
            % Mirror the tab
            jLabel.setText(jTab.getTitleAt(i));
            jLabel.setIcon(jTab.getIconAt(i));
            % Larger tab titles (+1 pt)
            jFont = jTab.getFont();
            jLabel.setFont(jFont.deriveFont(single(jFont.getSize2D() + px(1))));
            jLabel.setEnabled(jTab.isEnabledAt(i));
            jColor = jLabel.getClientProperty('BstTabColor');
            if ~isempty(jColor)
                jLabel.setForeground(jColor);
            elseif (i == iSel)
                jLabel.setForeground(C.Accent);
            else
                jLabel.setForeground(C.Text);
            end
            % Underline (above the title for bottom tabs)
            % Bigger tabs, 3px underline (same total height for selected and unselected tabs)
            if (i == iSel)
                if isBottom
                    jLine = javax.swing.BorderFactory.createMatteBorder(px(3), 0, 0, 0, C.Accent);
                    jPad  = EmptyBorder(2, 2, 4, 2);
                else
                    jLine = javax.swing.BorderFactory.createMatteBorder(0, 0, px(3), 0, C.Accent);
                    jPad  = EmptyBorder(4, 2, 2, 2);
                end
                jLabel.setBorder(Compound(jLine, jPad));
            else
                jLabel.setBorder(EmptyBorder(4, 2, 5, 2));
            end
            % Install the label only once it is fully configured, then hide the title painted by the
            % look and feel under it (the title text itself is never changed)
            if isNew
                jTab.setTabComponentAt(i, jLabel);
            end
            jTab.setForegroundAt(i, jClear);
        catch
        end
    end
end


%% ===== SPLIT PANE: FLAT DIVIDERS =====
function SplitPane(jSplit)
    % macOS: the native divider is already flat
    if isempty(jSplit) || ~IsEnabled() || IsAqua()
        return;
    end
    try
        if IsDefault(jSplit.getBorder())
            jSplit.setBorder([]);
        end
        jUI = jSplit.getUI();
        if ismethod(jUI, 'getDivider') && IsDefault(jUI.getDivider().getBorder())
            jUI.getDivider().setBorder(javax.swing.BorderFactory.createEmptyBorder());
        end
    catch
    end
end


%% ===== MAIN WINDOW (called from gui_brainstorm CreateWindow) =====
function MainWindow(jFrame, jMenuBar, jTabTools, jTabProcess, jSplitV, jSplitH) %#ok<DEFNU>
    if ~IsEnabled()
        return;
    end
    C = GetColors();
    % Menu bar: white strip with a separator line (Brainstorm only removes the look-and-feel border
    % of the menu bar, in CreateWindow; the separator is part of the theme)
    try
        if ~isempty(jMenuBar) && ~IsAqua()
            Flat(jMenuBar);
            jMenuBar.setOpaque(1);
            jMenuBar.setBackground(C.Surface);
            jMenuBar.setBorder(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border));
        end
    catch
    end
    % Database explorer header (protocol list + view modes): white strip with a separator line
    try
        jPanelExplorer = jSplitV.getLeftComponent();
        jHeader = jPanelExplorer.getLayout().getLayoutComponent(java.awt.BorderLayout.NORTH);
        if ~isempty(jHeader)
            jHeader.setOpaque(1);
            jHeader.setBackground(C.Surface);
            jHeader.setBorder(Compound(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border), EmptyBorder(2, 2, 1, 2)));
            for i = 0:jHeader.getComponentCount()-1
                jChild = jHeader.getComponent(i);
                if isa(jChild, 'javax.swing.JComboBox')
                    jChild.setBackground(C.Surface);
                end
            end
        end
    catch
    end
    TabbedPane(jTabTools);
    TabbedPane(jTabProcess);
    SplitPane(jSplitV);
    SplitPane(jSplitH);
    Panel(jFrame.getContentPane());
end


%% ===== PANEL TREE (called from gui_show) =====
% Light pass over a panel: scroll pane frames, tree rows, tabbed panes, split panes.
% Only look-and-feel defaults are replaced: borders and colors set by Brainstorm are kept.
function Panel(jRoot)
    if isempty(jRoot) || ~IsEnabled()
        return;
    end
    StylePanelTree(jRoot, GetColors(), 0);
end

% Space after the label of a radio button or checkbox whose margins were set to zero to save
% space, so the label does not touch the next button in the row (deliberate exception to the
% "keep explicit settings" rule: 4 px only, the row still fits). Other margins are not changed.
% Can be called repeatedly.
function LabelGap(jComp)
    if isempty(char(jComp.getText()))
        return;
    end
    jMargin = jComp.getMargin();
    if isempty(jMargin)
        return;
    end
    if (jMargin.right == 0)
        jComp.setMargin(java.awt.Insets(jMargin.top, jMargin.left, jMargin.bottom, px(4)));
    end
end


function StylePanelTree(jComp, C, depth)
    if isempty(jComp) || (depth > 40)
        return;
    end
    try
        % Never touch Matlab's own components (figures, embedded desktop widgets)
        if strncmp(char(jComp.getClass().getName()), 'com.mathworks', 13)
            return;
        end
        if isa(jComp, 'javax.swing.JScrollPane')
            if IsDefault(jComp.getBorder())
                jComp.setBorder(LineBorder(C.Border, 5));
            end
            Flat(jComp.getVerticalScrollBar());
            Flat(jComp.getHorizontalScrollBar());
        elseif isa(jComp, 'javax.swing.JTree')
            % Airier rows (connector lines kept as Brainstorm draws them)
            if (jComp.getRowHeight() > 0) && (jComp.getRowHeight() < px(22))
                jComp.setRowHeight(px(22));
            end
        elseif isa(jComp, 'javax.swing.JRadioButton') || isa(jComp, 'javax.swing.JCheckBox')
            LabelGap(jComp);
        elseif isa(jComp, 'javax.swing.JSlider')
            % Room for the thumb at its minimum position, so it does not touch the label on its left
            if isempty(jComp.getBorder()) || IsDefault(jComp.getBorder())
                jComp.setBorder(EmptyBorder(0, 4, 0, 0));
            end
        elseif isa(jComp, 'javax.swing.JTabbedPane')
            TabbedPane(jComp);
        elseif isa(jComp, 'javax.swing.JSplitPane')
            SplitPane(jComp);
        end
    catch
    end
    % Recurse (not inside trees, lists and tables)
    try
        if isa(jComp, 'java.awt.Container') && ~isa(jComp, 'javax.swing.JTree') && ~isa(jComp, 'javax.swing.JList') && ~isa(jComp, 'javax.swing.JTable')
            for i = 0:jComp.getComponentCount()-1
                StylePanelTree(jComp.getComponent(i), C, depth + 1);
            end
        end
    catch
    end
end
