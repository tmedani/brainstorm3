function varargout = bst_web_main(varargin)
% BST_WEB_MAIN: Main window of Brainstorm for the interface in a web browser: time, frequencies, tabs of the tools.
%
% USAGE:  bst_web_main('Create')      : Create the panels, same as gui_brainstorm.m and gui_initialize.m
%         bst_web_main('ShowTabMenu') : Menu of the button "+" of the tabs
%
% The database explorer and the process tabs have their own code in the browser: they are not created here.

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
%
% Authors: Takfarinas Medani, 2026

eval(macro_method);
end


%% ===== CREATE =====
function Create() %#ok<DEFNU>
    global GlobalData;
    % Main window: contains the panels, it is not displayed as a window in the browser
    jFrame = javax.swing.JFrame('Brainstorm');
    jFrame.Visible = true;
    jPanelTime = gui_component('Panel');
    jPanelFreq = gui_component('Panel');
    jPanelFreq.setVisible(0);
    jTabTools  = javax.swing.JTabbedPane();
    [jPanelProcess, jTabProcess, sControls] = CreateProcessPanel();
    jFrame.add(jPanelTime);
    jFrame.add(jPanelFreq);
    jFrame.add(jTabTools);
    jFrame.add(jPanelProcess);
    % The last tab is always the button "+", see gui_show.m
    jTabTools.addTab(' ', [], gui_component('Panel'));
    java_setcb(jTabTools, 'StateChangedCallback', @ToolsPanelChanged_Callback);

    % Same structure as gui_brainstorm('CreateWindow')
    sControls.jBstFrame              = jFrame;
    sControls.jSplitH                = javax.swing.JSplitPane();
    sControls.jSplitV                = javax.swing.JSplitPane();
    sControls.jComboBoxProtocols     = [];
    sControls.jToolButtonSubject     = javax.swing.JToggleButton();
    sControls.jToolButtonStudiesSubj = javax.swing.JToggleButton();
    sControls.jToolButtonStudiesCond = javax.swing.JToggleButton();
    sControls.jToolSearchDatabase    = javax.swing.JButton();
    GlobalData.Program.GUI.mainWindow = sControls;
    GlobalData.Program.GUI.nodelists  = repmat(db_template('nodelist'), 0);
    GlobalData.Program.GUI.panelContainers = [...
        struct('name', 'process',    'jHandle', jTabProcess), ...
        struct('name', 'timewindow', 'jHandle', jPanelTime), ...
        struct('name', 'freq',       'jHandle', jPanelFreq), ...
        struct('name', 'tools',      'jHandle', jTabTools)];
    % From now on: same as with the interface
    GlobalData.Program.GuiLevel  = 1;
    GlobalData.Program.ScreenDef = struct('screenInsets', java.awt.Insets(0,0,0,0), 'javaPos', java.awt.Rectangle(0,0,1600,900), 'matlabPos', [0 0 1600 900], 'zoomFactor', 1);
    % Same panels as gui_initialize.m
    gui_show('panel_time',    'BrainstormPanel', 'timewindow');
    gui_show('panel_freq',    'BrainstormPanel', 'freq');
    gui_show('panel_record',  'BrainstormTab',   'tools');
    gui_show('panel_filter',  'BrainstormTab',   'tools');
    gui_show('panel_surface', 'BrainstormTab',   'tools');
    gui_show('panel_scout',   'BrainstormTab',   'tools');
    gui_show('panel_process1', 'BrainstormTab',  'process');
    gui_show('panel_process2', 'BrainstormTab',  'process');
    gui_brainstorm('SetSelectedTab', 'Record', 0);
    panel_time('UpdatePanel');
    panel_surface('UpdatePanel');
    panel_scout('UpdatePanel');
    bst_web_panel('SetRoot', 'time',  jPanelTime);
    bst_web_panel('SetRoot', 'freq',  jPanelFreq);
    bst_web_panel('SetRoot', 'tools', jTabTools);
    bst_web_panel('SetRoot', 'process', jPanelProcess);
end


%% ===== PROCESS PANEL =====
% Files to process: same controls and same functions as in gui_brainstorm('CreateWindow')
function [jPanel, jTabs, s] = CreateProcessPanel()
    import org.brainstorm.icon.*;
    TYPES  = {'data', 'results', 'timefreq', 'matrix'};
    NAMES  = {'Recordings', 'Sources', 'Timefreq', 'Matrix'};
    TITLES = {'Process recordings', 'Process sources', 'Process time-freq', 'Process user matrix'};
    ICONS  = {IconLoader.ICON_DATA_LIST, IconLoader.ICON_RESULTS_LIST, IconLoader.ICON_TIMEFREQ_LIST, IconLoader.ICON_MATRIX_LIST};
    s = struct();
    jPanel = gui_component('Panel');
    % Type of files: A = Process1 and first list of Process2, B = second list of Process2
    for list = 'AB'
        jToolbar = gui_component('Toolbar', jPanel);
        jToolbar.setOrientation(javax.swing.JToolBar.VERTICAL);
        jGroup = java_create('javax.swing.ButtonGroup');
        for i = 1:length(TYPES)
            s.(['jButton' NAMES{i} list]) = gui_component('toolbartoggle', jToolbar, [], '', {ICONS{i}, jGroup}, TITLES{i}, @(h,ev)bst_call(@ProcessDataType_Callback, list));
        end
        s.(['jButton' NAMES{1} list]).setSelected(1);
        s.(['jToolbar' list]) = jToolbar;
    end
    s.jToolbarA.addSeparator();
    gui_component('toolbarbutton', s.jToolbarA, [], '', IconLoader.ICON_RUN, 'Start', @(h,ev)bst_call(@ProcessRun_Callback));
    s.jToolbarA.addSeparator();
    s.jButtonReload = gui_component('toolbarbutton', s.jToolbarA, [], '', IconLoader.ICON_RELOAD, 'Reload last pipeline', @(h,ev)bst_call(@bst_report, 'Recall', 'current'));
    jPanel.add(s.jToolbarA, java.awt.BorderLayout.WEST);
    jPanel.add(s.jToolbarB, java.awt.BorderLayout.EAST);
    % Process1, Process2, Guidelines
    jTabs = java_create('javax.swing.JTabbedPane', 'I', javax.swing.JTabbedPane.BOTTOM);
    java_setcb(jTabs, 'StateChangedCallback', @ProcessPanelChanged_Callback);
    jPanel.add(jTabs, java.awt.BorderLayout.CENTER);
    % Filter
    s.jToolbarFilter = gui_component('Toolbar', jPanel, java.awt.BorderLayout.SOUTH);
    s.jTextFilter    = gui_component('Text', s.jToolbarFilter, [], '');
    java_setcb(s.jTextFilter, 'ActionPerformedCallback', @(h,ev)ValidateTextFilter(), 'FocusLostCallback', @(h,ev)ValidateTextFilter());
    NodelistOptions = bst_get('NodelistOptions');
    s.jTextFilter.setText(NodelistOptions.String);
    s.jButtonFilterReset = gui_component('ToolbarButton', s.jToolbarFilter, [], '', IconLoader.ICON_DELETE, 'Remove the filter', @(h,ev)SetFilter('Reset'));
    gui_component('ToolbarButton', s.jToolbarFilter, [], 'Filter', IconLoader.ICON_MENU_LEFT, 'Edit the filter properties', @(h,ev)ShowFilterMenu(ev.getSource()));
    UpdateFilter(s);
end

function ProcessPanelChanged_Callback(varargin)
    ctrl  = bst_get('BstControls');
    jTabs = bst_get('PanelContainer', 'process');
    if isempty(ctrl) || isempty(jTabs) || (jTabs.getSelectedIndex() < 0)
        return;
    end
    panelTitle = jTabs.getTitleAt(jTabs.getSelectedIndex());
    ctrl.jToolbarB.setVisible(strcmpi(panelTitle, 'Process2'));
    ctrl.jToolbarA.setVisible(~strcmpi(panelTitle, 'Guidelines'));
    ctrl.jToolbarFilter.setVisible(~strcmpi(panelTitle, 'Guidelines'));
end

function ProcessDataType_Callback(list)
    bst_progress('start', 'File selection', 'Updating file count...');
    if (list == 'A')
        panel_nodelist('UpdatePanel', {'Process1', 'Process2A'}, 1);
    else
        panel_nodelist('UpdatePanel', 'Process2B', 1);
    end
    bst_progress('stop');
end

function ProcessRun_Callback()
    panel_scout('SaveModifications');
    ValidateTextFilter();
    jTabs    = bst_get('PanelContainer', 'process');
    selPanel = jTabs.getTitleAt(jTabs.getSelectedIndex());
    feval(['panel_' lower(selPanel)], 'RunProcess');
end

function ValidateTextFilter()
    ctrl = bst_get('BstControls');
    SetFilter('String', char(ctrl.jTextFilter.getText()));
end

function SetFilter(varargin)
    gui_brainstorm('SetFilterOption', varargin{:});
    UpdateFilter(bst_get('BstControls'));
end

% The empty field says what it does, the button to remove the filter is displayed only when there is a filter
function UpdateFilter(ctrl)
    TARGETS = struct('FileName', 'file paths', 'Comment', 'names', 'Parent', 'parent names');
    NodelistOptions = bst_get('NodelistOptions');
    if strcmp(NodelistOptions.Action, 'Exclude')
        strAction = {'Exclude files', 'The files with this text are not processed. Search in: '};
    else
        strAction = {'Filter files', 'Only the files with this text are processed. Search in: '};
    end
    target = TARGETS.(NodelistOptions.Target);
    ctrl.jTextFilter.setPlaceholder([strAction{1} ' (' target ')']);
    ctrl.jTextFilter.setToolTipText([strAction{2} target]);
    ctrl.jButtonFilterReset.setVisible(~isempty(NodelistOptions.String));
end

function ShowFilterMenu(jButton)
    import org.brainstorm.icon.*;
    ITEMS = {'Target', 'FileName', 'Search file paths'; 'Target', 'Comment', 'Search names'; 'Target', 'Parent', 'Search parent names'; ...
             'Action', 'Select',   'Select files';      'Action', 'Exclude', 'Exclude files'};
    NodelistOptions = bst_get('NodelistOptions');
    jPopup = java_create('javax.swing.JPopupMenu');
    for i = 1:size(ITEMS, 1)
        if (i == 4)
            jPopup.addSeparator();
        end
        if (i == 1) || (i == 4)
            jGroup = java_create('javax.swing.ButtonGroup');
        end
        jRadio = gui_component('RadioMenuItem', jPopup, [], ITEMS{i,3}, jGroup, [], @(h,ev)SetFilter(ITEMS{i,1}, ITEMS{i,2}));
        jRadio.setSelected(strcmp(NodelistOptions.(ITEMS{i,1}), ITEMS{i,2}));
    end
    jPopup.addSeparator();
    gui_component('MenuItem', jPopup, [], 'Reset filters', IconLoader.ICON_RESET, [], @(h,ev)SetFilter('Reset'));
    bst_web_panel('Popup', jPopup, jButton);
end


%% ===== TOOLS PANEL CHANGED =====
% Same as in gui_brainstorm.m
function ToolsPanelChanged_Callback(varargin)
    jTabTools = bst_get('PanelContainer', 'tools');
    iSel = jTabTools.getSelectedIndex();
    if isempty(iSel) || (iSel < 0)
        return;
    end
    panelTitle = jTabTools.getTitleAt(iSel);
    panel_scout('FocusChangedCallback',  strcmpi(panelTitle, 'Scout'));
    panel_filter('FocusChangedCallback', strcmpi(panelTitle, 'Filter'));
end


%% ===== MENU TO ADD OR REMOVE TABS =====
% Same as in gui_brainstorm.m
function ShowTabMenu() %#ok<DEFNU>
    global GlobalData;
    jPopup = javax.swing.JPopupMenu();
    panelList   = {'Record', 'Filter', 'Surface', 'Scout', 'Cluster', 'Coordinates', 'Dipinfo', 'iEEG', 'Command', 'Spikes'};
    panelRemove = {};
    for iPanel = 1:length(GlobalData.Program.GUI.panels)
        iFound = find(strcmpi(panelList, get(GlobalData.Program.GUI.panels(iPanel), 'name')));
        if ~isempty(iFound)
            panelRemove{end+1} = panelList{iFound}; %#ok<AGROW>
            panelList(iFound) = [];
        end
    end
    for iPanel = 1:length(panelList)
        gui_component('MenuItem', jPopup, [], ['Add: ' panelList{iPanel}], [], [], @(h,ev)gui_brainstorm('ShowToolTab', panelList{iPanel}));
    end
    if ~isempty(panelList) && ~isempty(panelRemove)
        jPopup.addSeparator();
    end
    for iPanel = 1:length(panelRemove)
        gui_component('MenuItem', jPopup, [], ['Close: ' panelRemove{iPanel}], [], [], @(h,ev)gui_hide(panelRemove{iPanel}));
    end
    bst_web_panel('Popup', jPopup);
end
