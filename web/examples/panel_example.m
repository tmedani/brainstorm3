function varargout = panel_example(varargin)
% PANEL_EXAMPLE: Example of a tab for the developers, explained in web/DEVELOP.md
%
% It contains the usual types of controls, and it is linked with the figures of Brainstorm.
% The same code runs in the web interface and in the Java interface.
%
% USAGE:  addpath(fullfile(bst_get('BrainstormHomeDir'), 'web', 'examples'));
%         gui_brainstorm('ShowToolTab', 'Example')         : Opens the tab
%         panel_example('UpdatePanel')                     : Reads the current figure again
%         panel_example('CurrentFigureChanged_Callback')   : Another figure is selected
%         panel_example('CurrentTimeChangedCallback')      : The current time changed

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


%% ===== CREATE PANEL =====
function bstPanelNew = CreatePanel() %#ok<DEFNU>
    panelName = 'Example';
    % Java classes. In the web interface, they are the Matlab classes of the folder web/nojava
    import java.awt.*;
    import javax.swing.*;
    import org.brainstorm.icon.*;

    % ===== TOOLBAR =====
    jPanelNew = gui_component('Panel');
    jToolbar  = gui_component('Toolbar', jPanelNew, BorderLayout.NORTH);
    TB_DIM    = java_scaled('dimension', 25, 25);
    gui_component('ToolbarButton', jToolbar, [], [], {IconLoader.ICON_TS_DISPLAY, TB_DIM}, 'Plot the selected channels', @(h,ev)bst_call(@PlotChannels));
    gui_component('ToolbarButton', jToolbar, [], [], {IconLoader.ICON_PROPERTIES, TB_DIM}, 'Options of the plot', @(h,ev)bst_call(@EditOptions));
    jToolbar.addSeparator();
    jButtonTime = gui_component('ToolbarToggle', jToolbar, [], [], {IconLoader.ICON_TS_SYNCRO, TB_DIM}, 'Display the current time', @(h,ev)bst_call(@CurrentTimeChangedCallback));
    jButtonTime.setSelected(1);

    % ===== CONTROLS =====
    % Position: 'br' new line, 'p' new paragraph, 'tab' next column, 'hfill' all the width, 'vfill' all the height
    jPanelMain = gui_river([5 5], [5 8 8 5]);
    % Text
    gui_component('label', jPanelMain, '', 'Title:');
    jTextTitle = gui_component('text', jPanelMain, 'tab hfill', 'Example', [], 'Title of the plot');
    java_setcb(jTextTitle, 'ActionPerformedCallback', @(h,ev)bst_call(@TitleChanged_Callback), ...   % Key Enter
                           'FocusLostCallback',       @(h,ev)bst_call(@TitleChanged_Callback));      % Click on another control
    % Number: gui_validate_text checks the limits
    gui_component('label', jPanelMain, 'br', 'Gain:');
    jTextGain = gui_component('texttime', jPanelMain, 'tab', '', [], 'The signals are multiplied by this number');
    gui_validate_text(jTextGain, [], [], {0.1, 100, 10}, 'scalar', 1, 1, @(h,ev)bst_call(@Log, 'Gain'));
    % List of values
    gui_component('label', jPanelMain, 'br', 'Color:');
    jComboColor = gui_component('combobox', jPanelMain, 'tab hfill', [], {{'Automatic', 'Black', 'Blue'}}, 'Color of the signals', @(h,ev)bst_call(@Log, 'Color'));
    % Check box
    jCheckAbs = gui_component('checkbox', jPanelMain, 'br', 'Absolute values', [], 'Plot the absolute values of the signals', @(h,ev)bst_call(@Log, 'Absolute values'));
    % Radio buttons: only one of the group is selected
    jGroup = ButtonGroup();
    jRadioAll  = gui_component('radio', jPanelMain, 'br', 'All the channels', jGroup, 'Plot one line per channel', @(h,ev)bst_call(@Log, 'All'));
    jRadioMean = gui_component('radio', jPanelMain, [], 'Average', jGroup, 'Plot the average of the channels', @(h,ev)bst_call(@Log, 'Average'));
    jRadioAll.setSelected(1);
    % Slider
    gui_component('label', jPanelMain, 'br', 'Width:');
    jSliderWidth = JSlider(1, 5, 1);
    jSliderWidth.setToolTipText('Width of the lines');
    java_setcb(jSliderWidth, 'MouseReleasedCallback', @(h,ev)bst_call(@SliderWidth_Callback), ...
                             'KeyPressedCallback',    @(h,ev)bst_call(@SliderWidth_Callback));
    jPanelMain.add('tab hfill', jSliderWidth);
    jLabelWidth = gui_component('label', jPanelMain, [], '1');
    % List
    gui_component('label', jPanelMain, 'p', 'Channels of the current figure:');
    jListChannels = java_create('javax.swing.JList');
    jListChannels.setToolTipText('Click: select in all the figures. Right-click: menu');
    java_setcb(jListChannels, 'ValueChangedCallback', @(h,ev)bst_call(@ListChanged_Callback, ev), ...
                              'MouseClickedCallback', @(h,ev)bst_call(@ListClicked_Callback, ev));
    jScrollList = java_create('javax.swing.JScrollPane');
    jScrollList.getViewport().setView(jListChannels);
    jScrollList.setPreferredSize(java_scaled('dimension', 60, 90));
    jPanelMain.add('br hfill', jScrollList);
    % Information
    jLabelTime = gui_component('label', jPanelMain, 'br hfill', ' ');
    jLabelLog  = gui_component('label', jPanelMain, 'br hfill', ' ');
    jLabelLog.setForeground(Color(.4, .4, .4));
    jPanelNew.add(jPanelMain, BorderLayout.CENTER);

    % The controls that the other functions need. They read them with bst_get('PanelControls', 'Example')
    bstPanelNew = BstPanel(panelName, jPanelNew, struct(...
        'jButtonTime',   jButtonTime, ...
        'jTextTitle',    jTextTitle, ...
        'jTextGain',     jTextGain, ...
        'jComboColor',   jComboColor, ...
        'jCheckAbs',     jCheckAbs, ...
        'jRadioMean',    jRadioMean, ...
        'jSliderWidth',  jSliderWidth, ...
        'jLabelWidth',   jLabelWidth, ...
        'jListChannels', jListChannels, ...
        'jLabelTime',    jLabelTime, ...
        'jLabelLog',     jLabelLog));
end


%% =================================================================================
%  === CONTROLS ====================================================================
%  =================================================================================
%% ===== LAST ACTION =====
function Log(name)
    ctrl = bst_get('PanelControls', 'Example');
    if ~isempty(ctrl)
        ctrl.jLabelLog.setText(['Last action: ' name]);
    end
end

%% ===== TITLE =====
function TitleChanged_Callback()
    s = GetPanelContents();
    if ~isempty(s)
        Log(['Title "' s.Title '"']);
    end
end

%% ===== SLIDER =====
function SliderWidth_Callback()
    s = GetPanelContents();
    if ~isempty(s)
        ctrl = bst_get('PanelControls', 'Example');
        ctrl.jLabelWidth.setText(num2str(s.LineWidth));
        Log('Width');
    end
end

%% ===== LIST: SELECTION =====
function ListChanged_Callback(ev)
    % The user is still moving the mouse
    if ev.getValueIsAdjusting()
        return;
    end
    s = GetPanelContents();
    if ~isempty(s)
        % Selects the channels in all the figures
        bst_figures('SetSelectedRows', s.Channels);
        Log(sprintf('%d channels', length(s.Channels)));
    end
end

%% ===== LIST: MOUSE =====
function ListClicked_Callback(ev)
    import org.brainstorm.icon.*;
    ctrl = bst_get('PanelControls', 'Example');
    % Double-click
    if (ev.getClickCount() == 2)
        PlotChannels();
    % Right-click: context menu
    elseif (ev.getButton() > 1)
        jPopup = java_create('javax.swing.JPopupMenu');
        gui_component('MenuItem', jPopup, [], 'Plot', IconLoader.ICON_TS_DISPLAY, [], @(h,ev)bst_call(@PlotChannels));
        jPopup.addSeparator();
        jMenuSelect = gui_component('Menu', jPopup, [], 'Select', IconLoader.ICON_CHANNEL);
        gui_component('MenuItem', jMenuSelect, [], 'All',  [], [], @(h,ev)bst_call(@SelectChannels, 1));
        gui_component('MenuItem', jMenuSelect, [], 'None', [], [], @(h,ev)bst_call(@SelectChannels, 0));
        gui_brainstorm('ShowPopup', jPopup, ctrl.jListChannels, ev.getX(), ev.getY());
    end
end

function SelectChannels(isAll)
    ctrl = bst_get('PanelControls', 'Example');
    nChannels = ctrl.jListChannels.getModel().getSize();
    if isAll && (nChannels > 0)
        ctrl.jListChannels.setSelectionInterval(0, nChannels - 1);
    else
        ctrl.jListChannels.clearSelection();
    end
end


%% =================================================================================
%  === LINKS WITH BRAINSTORM  ======================================================
%  =================================================================================
%% ===== READ THE CONTROLS =====
% Java counts from 0, and its texts must be converted with char()
function s = GetPanelContents()
    s = [];
    ctrl = bst_get('PanelControls', 'Example');
    if isempty(ctrl)
        return;
    end
    s.Title     = char(ctrl.jTextTitle.getText());
    s.Gain      = str2double(char(ctrl.jTextGain.getText()));
    s.iColor    = ctrl.jComboColor.getSelectedIndex() + 1;
    s.isAbs     = ctrl.jCheckAbs.isSelected();
    s.isMean    = ctrl.jRadioMean.isSelected();
    s.LineWidth = double(ctrl.jSliderWidth.getValue());
    s.Channels  = {};
    iSelected = double(ctrl.jListChannels.getSelectedIndices());
    for i = 1:length(iSelected)
        s.Channels{i} = char(ctrl.jListChannels.getModel().getElementAt(iSelected(i)));
    end
end

%% ===== UPDATE PANEL =====
function UpdatePanel()
    global GlobalData;
    ctrl = bst_get('PanelControls', 'Example');
    if isempty(ctrl)
        return;
    end
    % Channels of the current figure of time series
    names = {};
    [hFig, iFig, iDS] = bst_figures('GetCurrentFigure', '2D');
    if ~isempty(hFig) && ~isempty(iDS) && ~isempty(GlobalData.DataSet(iDS).Channel)
        names = {GlobalData.DataSet(iDS).Channel(GlobalData.DataSet(iDS).Figure(iFig).SelectedChannels).Name};
    end
    listModel = java_create('javax.swing.DefaultListModel');
    for i = 1:length(names)
        listModel.addElement(names{i});
    end
    % Without this, the change of the list would select other channels in the figures
    callback = java_getcb(ctrl.jListChannels, 'ValueChangedCallback');
    java_setcb(ctrl.jListChannels, 'ValueChangedCallback', []);
    ctrl.jListChannels.setModel(listModel);
    java_setcb(ctrl.jListChannels, 'ValueChangedCallback', callback);
    CurrentTimeChangedCallback();
end

%% ===== FIGURE CHANGED =====
function CurrentFigureChanged_Callback(varargin) %#ok<DEFNU>
    UpdatePanel();
end

%% ===== TIME CHANGED =====
function CurrentTimeChangedCallback()
    global GlobalData;
    ctrl = bst_get('PanelControls', 'Example');
    if isempty(ctrl)
        return;
    end
    if ctrl.jButtonTime.isSelected() && ~isempty(GlobalData.UserTimeWindow.CurrentTime)
        ctrl.jLabelTime.setText(sprintf('Current time: %1.1f ms', GlobalData.UserTimeWindow.CurrentTime * 1000));
    else
        ctrl.jLabelTime.setText(' ');
    end
end

%% ===== PLOT =====
function PlotChannels()
    global GlobalData;
    [hFig, iFig, iDS] = bst_figures('GetCurrentFigure', '2D'); %#ok<ASGLU>
    s = GetPanelContents();
    if isempty(hFig) || isempty(iDS) || isempty(s) || isempty(s.Channels)
        bst_error('Open a figure of recordings, and select channels in the list.', 'Example', 0);
        return;
    end
    view_example(GlobalData.DataSet(iDS).DataFile, s);
    Log('Plot');
end

%% ===== OPTIONS =====
function EditOptions()
    % Opens the window, and waits for the button OK. Empty: the user canceled
    s = gui_show_dialog('Options of the plot', @panel_example_options, 1, [], view_example('GetOptions'));
    if ~isempty(s)
        view_example('SetOptions', s);
        Log(sprintf('Options: grid=%d', s.isGrid));
    end
end
