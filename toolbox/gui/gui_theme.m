function varargout = gui_theme(varargin)
% GUI_THEME: Visual theme of the Brainstorm interface (colors, borders, spacing). Style only.
%
% USAGE:  isOn   = gui_theme('IsEnabled')
%                  gui_theme('SetEnabled', isOn)              % Restart Brainstorm to apply
%                  gui_theme('Init')                           % Called by gui_brainstorm before the main window is created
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
%      a margin around the panels of the main window, padded tab titles.
%    - Nothing is changed globally: the Swing look and feel and the UIManager defaults shared with
%      the Matlab desktop are left untouched. Only per-component properties are used.
%    - Colors that Brainstorm sets on purpose (enabled/disabled/warning states) are never replaced:
%      only the look-and-feel defaults (UIResource) are restyled.
%    - Adapts to the look and feel used by Matlab (see GetPlatform): Linux (JGoodies Plastic),
%      Windows (Windows L&F), macOS (Aqua: lighter theme that keeps the native macOS controls).
%    - Two parts: this function styles the components created from Matlab, and the style classes of
%      brainstorm.jar (package org.brainstorm.style, source: https://github.com/brainstorm-tools/bst-java)
%      paint the database tree, lists, toolbar buttons, rounded borders and segmented tabs. The Java part
%      is off by default; it is turned on by the first call to this function when the theme is on, before
%      the trees and lists are created. With an older brainstorm.jar (no style classes), the same theme
%      falls back to Swing/JIDE borders and tab labels.
%    - Icons: brainstorm.jar keeps the original drawings of the redrawn icons and uses them by default.
%      The new drawings are used only when the theme is on (set by 'Init', before any icon is shown),
%      so turning the theme off also brings back the original icons.
%    - Turn the theme on or off: File > Preferences > "Modern theme (restarts Brainstorm)",
%      or gui_theme('SetEnabled', 0 or 1) and then restart Brainstorm (preference GuiTheme).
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
    % Java part of the theme (brainstorm.jar): same state (also set by 'Init', before the main window is created)
    SyncJar(isOn, 0);
end

% Before the main window is created: pass the theme state to brainstorm.jar, checked against the jar itself
function Init() %#ok<DEFNU>
    global GlobalData;
    if isempty(GlobalData) || ~isfield(GlobalData, 'Program') || ~isfield(GlobalData.Program, 'GuiLevel') || (GlobalData.Program.GuiLevel < 0)
        return;
    end
    isOn = IsEnabled();
    SyncJar(isOn, 1);
end

% Turn the style classes of brainstorm.jar on or off, and choose its new or original icons (the jar starts with
% the style off and the original icons). No effect with an older jar.
%    - isForce=0: only when the state changes (cheap, called for every component)
%    - isForce=1: compare with the state of the jar (e.g. jar classes loaded again)
function SyncJar(isOn, isForce)
    persistent lastState;
    if ~isForce && ~isempty(lastState) && (lastState == isOn)
        return;
    end
    lastState = isOn;
    try
        if (exist('org.brainstorm.style.BstTheme', 'class') == 8) && (org.brainstorm.style.BstTheme.isEnabled() ~= logical(isOn))
            org.brainstorm.style.BstTheme.setEnabled(logical(isOn));
        end
    catch
    end
    % Icons: changed in place on the Swing event thread (jar without original icons: method missing, nothing to do)
    try
        if (org.brainstorm.icon.IconLoader.isClassicIcons() == logical(isOn))
            JarEDT('setClassicIcons', 'org.brainstorm.icon.IconLoader', ~logical(isOn));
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
%    'other'   : any other look and feel (Metal, GTK...)   => same as 'windows' (+ segmented tabs)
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


%% ===== BRAINSTORM.JAR STYLE CLASSES =====
% 1 if brainstorm.jar provides the style package (org.brainstorm.style), 0 with an older jar
function isJar = HasJarStyle()
    persistent isJarCache;
    if isempty(isJarCache)
        isJarCache = (exist('org.brainstorm.style.RoundedBorder', 'class') == 8) && (exist('org.brainstorm.style.BstTheme', 'class') == 8);
        % Share Brainstorm's interface scaling with the jar (sizes given at 100%)
        if isJarCache
            try
                org.brainstorm.style.BstTheme.setInterfaceScaling(bst_get('InterfaceScaling') / 100);
            catch
            end
        end
    end
    isJar = isJarCache;
end

function isTabs = HasJarTabs()
    persistent isTabsCache;
    if isempty(isTabsCache)
        isTabsCache = HasJarStyle() && (exist('org.brainstorm.style.BstTabbedPaneUI', 'class') == 8);
    end
    isTabs = isTabsCache;
end


% 1 if brainstorm.jar can style on/off buttons and check boxes
function isCtrl = HasJarControls()
    persistent isCtrlCache;
    if isempty(isCtrlCache)
        isCtrlCache = HasJarStyle() && (exist('org.brainstorm.style.CheckBoxIcon', 'class') == 8);
    end
    isCtrl = isCtrlCache;
end


%% ===== PALETTE =====
% Color tokens: one accent, neutral cool greys; the semantic red/green set by Brainstorm are kept
function C = GetColors()
    persistent Cache;
    if isempty(Cache)
        rgb = @(r,g,b) java.awt.Color(r/255, g/255, b/255);
        Cache.Canvas       = rgb(250, 251, 252);   % Window and panel background (almost white)
        Cache.Surface      = rgb(255, 255, 255);   % Lists, trees, text fields, menu bar
        Cache.Border       = rgb(214, 218, 224);   % 1px frames and separators
        Cache.BorderStrong = rgb(128, 136, 150);   % Text fields, buttons (3.6:1 on white, 3.4:1 on Canvas)
        Cache.Text         = rgb( 31,  41,  55);   % Primary text (14.7:1 on white)
        Cache.TextTitle    = rgb( 55,  65,  81);   % Section titles (10.0:1 on Canvas)
        Cache.Accent       = rgb( 13,  82, 204);   % Brainstorm blue (6.8:1 on white, 6.6:1 on Canvas)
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

% Rounded line border (radius at 100%). Antialiased org.brainstorm.style.RoundedBorder when available
% (line scaled with the interface: 1 px at 100%, 2 px at 200%), else JIDE PartialLineBorder (shipped with
% Matlab on all platforms), else Swing LineBorder (both 1 px). isThin=1: always a 1 px line (no jar border).
function jBorder = LineBorder(jColor, radius, isThin)
    persistent isJide;
    if isempty(isJide)
        isJide = (exist('com.jidesoft.swing.PartialLineBorder', 'class') == 8);
    end
    if (nargin < 3)
        isThin = 0;
    end
    jBorder = [];
    if (radius > 0) && HasJarStyle() && ~isThin
        try
            jBorder = org.brainstorm.style.RoundedBorder(jColor, radius);
        catch
        end
    end
    if isempty(jBorder) && (radius > 0) && isJide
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

% Static method of brainstorm.jar that changes what is painted (UI delegate, icons): called on the Swing event
% thread (the window may already be painting), when this Matlab version offers javaMethodEDT
function varargout = JarEDT(methodName, className, arg)
    if exist('javaMethodEDT', 'builtin')
        fcn = @javaMethodEDT;
    else
        fcn = @javaMethod;
    end
    if (nargout > 0)
        varargout{1} = fcn(methodName, className, arg);
    else
        fcn(methodName, className, arg);
    end
end

function jBorder = EmptyBorder(t, l, b, r)
    jBorder = javax.swing.BorderFactory.createEmptyBorder(px(t), px(l), px(b), px(r));
end

function jBorder = Compound(jOuter, jInner)
    jBorder = javax.swing.BorderFactory.createCompoundBorder(jOuter, jInner);
end

% Rounded frame that keeps exactly the insets of the border it replaces (no layout change)
% Buttons: the look-and-feel border is a frame + the button margin, and Brainstorm often changes the margin
% after creating the button (setMargin). So only the frame part is fixed here, and the margin is read live
% (Swing MarginBorder, as in the look-and-feel border): a later setMargin resizes the button as before.
function jBorder = FrameKeepInsets(jComp, jOldBorder, jColor, radius)
    jIns = jOldBorder.getBorderInsets(jComp);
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
    jLine = LineBorder(jColor, radius);
    jLin = jLine.getBorderInsets(jComp);   % Line thickness: 1 px, or scaled with the interface (jar RoundedBorder)
    % Line thicker than the room it replaces (high interface scaling): 1 px rounded line instead, so the size is kept
    if (jLin.top + jMar.top > jIns.top) || (jLin.left + jMar.left > jIns.left) || (jLin.bottom + jMar.bottom > jIns.bottom) || (jLin.right + jMar.right > jIns.right)
        jLine = LineBorder(jColor, radius, 1);
        jLin = jLine.getBorderInsets(jComp);
    end
    jFixed = javax.swing.BorderFactory.createEmptyBorder(max(jIns.top-jLin.top-jMar.top,0), max(jIns.left-jLin.left-jMar.left,0), ...
        max(jIns.bottom-jLin.bottom-jMar.bottom,0), max(jIns.right-jLin.right-jMar.right,0));
    jBorder = Compound(jLine, jFixed);
    if isLive
        jBorder = Compound(jBorder, javaObject('javax.swing.plaf.basic.BasicBorders$MarginBorder'));
    end
end

% Card: rounded frame filled with a surface color (the component must not be opaque)
function jBorder = CardBorder(jLine, jFill, radius, pad)
    if HasJarStyle()
        p = px(pad) + 1;
        jBorder = org.brainstorm.style.RoundedBorder(jLine, jFill, radius, 1, java.awt.Insets(p, p, p, p));
    else
        jBorder = Compound(LineBorder(jLine, radius), EmptyBorder(pad, pad, pad, pad));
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

% Background is the look-and-feel panel grey (explicitly copied or default): replace with the canvas
% color. Any other color (white lists, colored warnings, disabled greys...) is kept.
function Canvas(jComp)
    persistent jPanelGrey;
    if IsAqua()
        return;
    end
    if isempty(jPanelGrey)
        jPanelGrey = javax.swing.UIManager.getColor('Panel.background');
    end
    jBg = jComp.getBackground();
    if isempty(jBg) || isempty(jPanelGrey)
        return;
    end
    if IsDefault(jBg) || jBg.equals(jPanelGrey)
        if (jBg.getRGB() == jPanelGrey.getRGB())
            C = GetColors();
            jComp.setBackground(C.Canvas);   % Not a UIResource: kept when Brainstorm calls updateUI()
        end
    end
end


% Combo box (JGoodies Plastic only, brainstorm.jar style classes): the square dark frame painted by the
% combo button becomes a rounded frame with a white fill, with exactly the same insets (no size change)
function ComboFrame(jCombo)
    if ~HasJarStyle() || ~strcmp(GetPlatform(), 'plastic')
        return;
    end
    C = GetColors();
    for i = 0:jCombo.getComponentCount()-1
        jChild = jCombo.getComponent(i);
        jBorder = jChild.getBorder();
        if ~isempty(strfind(char(jChild.getClass().getName()), 'ComboBoxButton')) && isa(jBorder, 'javax.swing.border.CompoundBorder') && isempty(jChild.getClientProperty('BstThemeFrame'))
            jOut = jBorder.getOutsideBorder();
            jIns = jOut.getBorderInsets(jChild);
            jBg = jCombo.getBackground();
            if isempty(jBg) || (jBg.getRGB() == C.Canvas.getRGB()) || IsDefault(jBg)
                jBg = C.Surface;
            end
            % Line: border of the combo button (same insets as its look-and-feel frame)
            jRound = org.brainstorm.style.RoundedBorder(C.BorderStrong, [], 6, 1, java.awt.Insets(jIns.top, jIns.left, jIns.bottom, jIns.right));
            jChild.setBorder(Compound(jRound, jBorder.getInsideBorder()));
            jChild.putClientProperty('BstThemeFrame', java.lang.Boolean.TRUE);
            jChild.setOpaque(0);
            % Fill: border of the combo box itself, painted before its children, with zero insets (no size change)
            if isempty(jCombo.getBorder())
                jCombo.setBorder(org.brainstorm.style.RoundedBorder([], jBg, 6, 1, java.awt.Insets(0, 0, 0, 0)));
                jCombo.setOpaque(0);
            end
        end
    end
end


% White buttons. Only the default look-and-feel grey is replaced (colors set by Brainstorm are kept, e.g. the surface
% color button). Not on Windows and macOS: native buttons, painted by the system.
function ButtonFill(jComp, C)
    if ~any(strcmp(GetPlatform(), {'aqua', 'windows'})) && IsDefault(jComp.getBackground())
        jComp.setBackground(C.Surface);
    end
end


% White check boxes, same size (brainstorm.jar only; native check boxes are kept on Windows and macOS)
function WhiteCheck(jComp)
    if isa(jComp, 'javax.swing.JCheckBox') && HasJarControls() && ~IsAqua()
        JarEDT('styleCheckBox', 'org.brainstorm.style.BstTheme', jComp);
    end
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
            case 'panel'
                Canvas(jComp);
            case 'button'
                Flat(jComp);
                ButtonFill(jComp, C);
                % Rounded 1px frame, same total insets as the look-and-feel border (no size change)
                if ~isAqua && IsDefault(jComp.getBorder())
                    jComp.setBorder(FrameKeepInsets(jComp, jComp.getBorder(), C.BorderStrong, 6));
                end
            case 'combobox'
                Flat(jComp);
                Canvas(jComp);
                ComboFrame(jComp);
            case 'toggle'
                Flat(jComp);
                ButtonFill(jComp, C);
                % Same rounded frame as the buttons (no size change)
                if ~isAqua && IsDefault(jComp.getBorder())
                    jComp.setBorder(FrameKeepInsets(jComp, jComp.getBorder(), C.BorderStrong, 6));
                    % Light blue when on (instead of the look-and-feel dark grey)
                    if HasJarControls()
                        JarEDT('styleToggle', 'org.brainstorm.style.BstTheme', jComp);
                    end
                end
            case {'toolbarbutton', 'toolbartoggle'}
                Flat(jComp);
            case {'text', 'texttime', 'textfreq'}
                % macOS: keep the native rounded field and focus ring
                if ~isAqua
                    jComp.setBorder(Compound(LineBorder(C.BorderStrong, 6), EmptyBorder(2, 3, 3, 3)));
                end
            case 'spinner'
                if ~isAqua
                    jComp.setBorder(LineBorder(C.BorderStrong, 6));
                end
            case {'checkbox', 'radio'}
                jComp.setOpaque(0);
                LabelGap(jComp);
                WhiteCheck(jComp);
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
                % Panel toolbars (Record, Scout, iEEG...): strip on the window background, thin separator line
                Flat(jComp);
                jComp.setOpaque(1);
                jComp.setBackground(C.Canvas);
                jComp.setBorder(Compound(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border), EmptyBorder(0, 2, 0, 2)));
        end
    catch
        % Styling must never break the interface
    end
end


%% ===== TITLED BORDER (called from java_scaled) =====
% Section frame: 1px soft rounded line, bold dark title. Remains a javax.swing.border.TitledBorder
% (setTitle is used on it). Disabled sections keep a grey title (painted by Swing).
function jBorder = TitledBorder(jBorder) %#ok<DEFNU>
    if ~IsEnabled() || ~isa(jBorder, 'javax.swing.border.TitledBorder')
        return;
    end
    C = GetColors();
    try
        jBorder.setBorder(LineBorder(C.Border, 8));
        jBorder.setTitleColor(C.TextTitle);
        jFont = jBorder.getTitleFont();
        if ~isempty(jFont)
            jBorder.setTitleFont(java.awt.Font(jFont.getName(), java.awt.Font.BOLD, jFont.getSize()));
        end
    catch
    end
end


%% ===== TABBED PANE =====
% brainstorm.jar with BstTabbedPaneUI: segmented tabs (rounded track, white pill on the selected tab),
% only on cross-platform looks (the jar keeps the native tabs on Windows and macOS).
% Otherwise: JGoodies Plastic options (flat embedded tabs) + accent underline labels (TabSelection).
function TabbedPane(jTab)
    if isempty(jTab) || ~IsEnabled()
        return;
    end
    try
        Canvas(jTab);
        jTab.putClientProperty('jgoodies.embeddedTabs', java.lang.Boolean.TRUE);
        jTab.putClientProperty('Plastic.is3D', java.lang.Boolean.FALSE);
    catch
    end
    if HasJarTabs() && ~IsAqua() && ~strcmp(GetPlatform(), 'windows')
        try
            isOk = JarEDT('install', 'org.brainstorm.style.BstTabbedPaneUI', jTab);
            if isOk
                return;
            end
        catch
        end
    end
    TabSelection(jTab);
end

function isSeg = IsSegmented(jTab)
    isSeg = 0;
    try
        isSeg = HasJarTabs() && org.brainstorm.style.BstTabbedPaneUI.isInstalled(jTab);
    catch
    end
end


%% ===== TAB SELECTION: ACCENT UNDERLINE =====
% (Fallback when the segmented tabs are not available.)
% Each tab title is displayed by a label that mirrors the tab (same title, icon and state), with an
% accent underline on the selected tab. The tab titles themselves are not modified (used as keys).
% The title painted by the look and feel is made transparent; a color set on purpose on a tab
% (SetToolTabColor, e.g. red "Filter" tab when a filter is active) is kept and shown by the label.
function TabSelection(jTab)
    % macOS: the native selected tab is already clear. Segmented tabs: painted by the jar
    if isempty(jTab) || ~IsEnabled() || IsAqua() || IsSegmented(jTab)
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
        Canvas(jSplit);
        if IsDefault(jSplit.getBorder())
            jSplit.setBorder([]);
        end
        jUI = jSplit.getUI();
        if ismethod(jUI, 'getDivider')
            jDiv = jUI.getDivider();
            if IsDefault(jDiv.getBorder())
                jDiv.setBorder(javax.swing.BorderFactory.createEmptyBorder());
            end
            Canvas(jDiv);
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
    isAqua = IsAqua();
    HasJarStyle();   % Shares the interface scaling with the jar
    % Window background
    try
        if ~isAqua
            jFrame.getContentPane().setBackground(C.Canvas);
            jFrame.getRootPane().setBackground(C.Canvas);
        end
    catch
    end
    % Menu bar: white strip with a separator line (Brainstorm only removes the look-and-feel border
    % of the menu bar, in CreateWindow; the separator is part of the theme)
    try
        if ~isempty(jMenuBar) && ~isAqua
            Flat(jMenuBar);
            jMenuBar.setOpaque(1);
            jMenuBar.setBackground(C.Surface);
            jMenuBar.setBorder(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border));
        end
    catch
    end
    % Margin between the window edges and the three areas (explorer, tools, process)
    try
        if ~isAqua
            if ~isempty(jSplitH) && isequal(jFrame.getContentPane(), jSplitH.getParent())
                jSplitH.setBorder(EmptyBorder(6, 6, 6, 6));
            elseif ~isempty(jSplitV)
                jSplitV.setBorder(EmptyBorder(6, 6, 6, 6));
            end
        end
    catch
    end
    % Database explorer: one white card (rounded frame) holding the header (protocol list + view
    % modes) and the tree. Replaces the empty etched frame; the tree's own frame is removed (no double line)
    try
        jPanelExplorer = jSplitV.getLeftComponent();
        jHeader = jPanelExplorer.getLayout().getLayoutComponent(java.awt.BorderLayout.NORTH);
        if isa(jPanelExplorer.getBorder(), 'javax.swing.border.TitledBorder') && isempty(char(jPanelExplorer.getBorder().getTitle()))
            jPanelExplorer.setOpaque(0);
            jPanelExplorer.setBorder(CardBorder(C.Border, C.Surface, 8, 2));
            jPanelExplorer.putClientProperty('BstThemeCard', java.lang.Boolean.TRUE);
        end
        if ~isempty(jHeader)
            jHeader.setOpaque(0);
            jHeader.setBorder(Compound(javax.swing.BorderFactory.createMatteBorder(0, 0, 1, 0, C.Border), EmptyBorder(1, 1, 2, 1)));
            for i = 0:jHeader.getComponentCount()-1
                jChild = jHeader.getComponent(i);
                if isa(jChild, 'javax.swing.JComboBox')
                    jChild.setBackground(C.Surface);
                    ComboFrame(jChild);
                end
            end
        end
    catch
    end
    % Time / frequency panels above the tools: rounded frames, same insets as the etched frames
    try
        jTopRight = jSplitV.getRightComponent();
        jTop = jTopRight.getLayout().getLayoutComponent(java.awt.BorderLayout.NORTH);
        for i = 0:jTop.getComponentCount()-1
            jChild = jTop.getComponent(i);
            jBorder = jChild.getBorder();
            if isa(jBorder, 'javax.swing.border.TitledBorder') && isempty(char(jBorder.getTitle()))
                jChild.setBorder(FrameKeepInsets(jChild, jBorder, C.Border, 8));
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
% Light pass over a panel: backgrounds, scroll pane frames, tree rows, tabbed panes, split panes.
% Only look-and-feel defaults are replaced: borders and colors set by Brainstorm are kept.
function Panel(jRoot)
    if isempty(jRoot) || ~IsEnabled()
        return;
    end
    HasJarStyle();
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


% Component placed inside a card (an ancestor flagged by MainWindow, at most 8 levels up)
function isCard = InCard(jComp)
    isCard = 0;
    jPar = jComp.getParent();
    for k = 1:8
        if isempty(jPar)
            return;
        end
        if isa(jPar, 'javax.swing.JComponent') && ~isempty(jPar.getClientProperty('BstThemeCard'))
            isCard = 1;
            return;
        end
        jPar = jPar.getParent();
    end
end


% Text field that is the editor of a spinner or a combo box (the frame belongs to its parent)
function isEd = IsEditor(jComp)
    isEd = ~isempty(javax.swing.SwingUtilities.getAncestorOfClass(java.lang.Class.forName('javax.swing.JSpinner'), jComp)) || ...
           ~isempty(javax.swing.SwingUtilities.getAncestorOfClass(java.lang.Class.forName('javax.swing.JComboBox'), jComp));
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
            if InCard(jComp)
                % Inside a card (database explorer): the card is the frame. The frame of the scroll pane is
                % replaced by an empty border with the same insets (no double line, no layout change)
                jBorder = jComp.getBorder();
                if ~isempty(jBorder) && ~strcmp(char(jBorder.getClass().getName()), 'javax.swing.border.EmptyBorder')
                    jIns = jBorder.getBorderInsets(jComp);
                    jComp.setBorder(javax.swing.BorderFactory.createEmptyBorder(jIns.top, jIns.left, jIns.bottom, jIns.right));
                end
                jComp.setOpaque(0);
                jComp.getViewport().setOpaque(1);
            elseif IsDefault(jComp.getBorder())
                % Rounded frame (lists, text areas, tables): antialiased with brainstorm.jar
                jComp.setBorder(LineBorder(C.Border, 6));
            end
            Canvas(jComp);
            Canvas(jComp.getViewport());
            Flat(jComp.getVerticalScrollBar());
            Flat(jComp.getHorizontalScrollBar());
        elseif isa(jComp, 'javax.swing.JTree')
            % Airier rows (connector lines kept as Brainstorm draws them)
            if (jComp.getRowHeight() > 0) && (jComp.getRowHeight() < px(22))
                jComp.setRowHeight(px(22));
            end
        elseif isa(jComp, 'javax.swing.JRadioButton') || isa(jComp, 'javax.swing.JCheckBox')
            LabelGap(jComp);
            Canvas(jComp);
            WhiteCheck(jComp);
        elseif isa(jComp, 'javax.swing.JSlider')
            % Room for the thumb at its minimum position, so it does not touch the label on its left
            if isempty(jComp.getBorder()) || IsDefault(jComp.getBorder())
                jComp.setBorder(EmptyBorder(0, 4, 0, 0));
            end
            Canvas(jComp);
        elseif isa(jComp, 'javax.swing.JTabbedPane')
            TabbedPane(jComp);
        elseif isa(jComp, 'javax.swing.JSplitPane')
            SplitPane(jComp);
        elseif isa(jComp, 'javax.swing.JPanel') || isa(jComp, 'javax.swing.JToolBar') || isa(jComp, 'javax.swing.JRootPane') || isa(jComp, 'javax.swing.JLayeredPane')
            Canvas(jComp);
        elseif isa(jComp, 'javax.swing.JComboBox')
            Canvas(jComp);
            ComboFrame(jComp);
        elseif isa(jComp, 'javax.swing.JTextField') && ~IsAqua() && IsDefault(jComp.getBorder()) && ~IsEditor(jComp)
            % Text fields created directly in Java (not with gui_component): same rounded frame, same size
            jComp.setBorder(FrameKeepInsets(jComp, jComp.getBorder(), C.BorderStrong, 6));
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
