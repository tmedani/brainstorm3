function varargout = panel_example_options(varargin)
% PANEL_EXAMPLE_OPTIONS: Example of a window with the buttons OK and Cancel, explained in web/DEVELOP.md
%
% USAGE:  s = gui_show_dialog('Title', @panel_example_options, 1, [], s)   : Empty if the user canceled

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
function [bstPanelNew, panelName] = CreatePanel(s) %#ok<DEFNU>
    panelName = 'ExampleOptions';
    jPanelNew = gui_river([5 8], [10 15 10 15]);
    % Controls, with the previous values
    jCheckGrid = gui_component('checkbox', jPanelNew, '', 'Display the grid');
    jCheckGrid.setSelected(s.isGrid);
    gui_component('label', jPanelNew, 'br', 'Unit of the time:');
    jComboUnit = gui_component('combobox', jPanelNew, 'tab hfill', [], {{'s', 'ms'}});
    jComboUnit.setSelectedItem(s.TimeUnit);
    % Buttons
    gui_component('button', jPanelNew, 'p right', 'Cancel', [], [], @(h,ev)gui_hide(panelName));
    gui_component('button', jPanelNew, [], 'OK', [], [], @ButtonOk_Callback);
    % gui_show_dialog waits until this mutex is released, or until the window is closed
    bst_mutex('create', panelName);
    bstPanelNew = BstPanel(panelName, jPanelNew, struct('jCheckGrid', jCheckGrid, 'jComboUnit', jComboUnit));

    function ButtonOk_Callback(varargin)
        bst_mutex('release', panelName);
        gui_release_dialog(panelName);
    end
end


%% ===== RESULT =====
% Called by gui_show_dialog after the button OK
function s = GetPanelContents() %#ok<DEFNU>
    ctrl = bst_get('PanelControls', 'ExampleOptions');
    s.isGrid   = ctrl.jCheckGrid.isSelected();
    s.TimeUnit = char(ctrl.jComboUnit.getSelectedItem());
end
