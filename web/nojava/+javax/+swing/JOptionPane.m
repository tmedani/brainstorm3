classdef JOptionPane < handle
% JOPTIONPANE: Dialog boxes with controls (the simple messages are in bst_web_ask.m).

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

properties (Constant)
    PLAIN_MESSAGE       = -1;
    ERROR_MESSAGE       = 0;
    INFORMATION_MESSAGE = 1;
    WARNING_MESSAGE     = 2;
    QUESTION_MESSAGE    = 3;
    DEFAULT_OPTION      = -1;
    YES_NO_OPTION       = 0;
    YES_NO_CANCEL_OPTION = 1;
    OK_CANCEL_OPTION    = 2;
    YES_OPTION          = 0;
    OK_OPTION           = 0;
    NO_OPTION           = 1;
    CANCEL_OPTION       = 2;
    CLOSED_OPTION       = -1;
end
properties
    Message = '';
    Result  = -1;
end
methods
    function this = JOptionPane(message, varargin)
        if (nargin >= 1)
            this.Message = message;
        end
    end
    % Buttons: {name, value; ...}
    function jDialog = createDialog(this, jParent, title, buttons) %#ok<INUSL>
        if (nargin < 4)
            buttons = {'OK', 0};
        end
        jDialog = javax.swing.JDialog(title, true);
        jPanel  = gui_river([5,5], [10,10,10,10]);
        items   = this.Message;
        if isa(items, 'java.lang.ObjectArray')
            items = items.Items;
        elseif ~iscell(items)
            items = {items};
        end
        for i = 1:length(items)
            if isa(items{i}, 'java.lang.String')
                items{i} = char(items{i});
            end
            if ischar(items{i})
                gui_component('label', jPanel, 'br', items{i});
            else
                jPanel.add('br hfill', items{i});
            end
        end
        jButtons = gui_river([5,5], [0,10,10,10]);
        for i = 1:size(buttons, 1)
            if (i == 1)
                pos = 'right';
            else
                pos = '';
            end
            gui_component('button', jButtons, pos, buttons{i,1}, [], [], @(h,ev)Close(buttons{i,2}));
        end
        jContent = jDialog.getContentPane();
        jContent.add(jPanel,   java.awt.BorderLayout.CENTER);
        jContent.add(jButtons, java.awt.BorderLayout.SOUTH);

        function Close(value)
            this.Result = value;
            jDialog.dispose();
        end
    end
end
methods (Static)
    function res = showConfirmDialog(jParent, message, title, optionType, varargin)
        switch (optionType)
            case 0,    buttons = {'Yes', 0; 'No', 1};
            case 1,    buttons = {'Yes', 0; 'No', 1; 'Cancel', 2};
            case 2,    buttons = {'OK', 0; 'Cancel', 2};
            otherwise, buttons = {'OK', 0};
        end
        jOption = javax.swing.JOptionPane(message);
        jDialog = jOption.createDialog(jParent, title, buttons);
        jDialog.setVisible(1);
        res = jOption.Result;
    end
    function showMessageDialog(jParent, message, title, varargin)
        javax.swing.JOptionPane.showConfirmDialog(jParent, message, title, -1);
    end
end
end
