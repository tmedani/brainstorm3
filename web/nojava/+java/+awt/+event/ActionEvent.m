classdef ActionEvent < handle
% ACTIONEVENT: Stand-in for java.awt.event.ActionEvent when MATLAB runs without Java (web interface).
% Event of any type.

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
    SHIFT_MASK = 1;
    CTRL_MASK  = 2;
    ALT_MASK   = 8;
    BUTTON1    = 1;
    BUTTON2    = 2;
    BUTTON3    = 3;
    SELECTED   = 1;
    DESELECTED = 2;
end
properties
    Source     = [];
    X          = 0;
    Y          = 0;
    Button     = 1;
    ClickCount = 1;
    Modifiers  = 0;
    KeyCode    = 0;
    KeyChar    = char(0);
    IsMoving   = false;
    StateChange = 1;
    URL        = '';
    FirstRow   = 0;
    LastRow    = 0;
    Column     = 0;
    VK_ENTER   = 10;
    VK_ESCAPE  = 27;
    VK_DELETE  = 127;
    VK_BACK_SPACE = 8;
    VK_SPACE   = 32;
    VK_TAB     = 9;
    VK_LEFT    = 37;
    VK_UP      = 38;
    VK_RIGHT   = 39;
    VK_DOWN    = 40;
    VK_PAGE_UP   = 33;
    VK_PAGE_DOWN = 34;
    VK_F1      = 112;
    VK_F2      = 113;
    VK_F3      = 114;
    VK_F5      = 116;
end
methods
    function this = ActionEvent(source, sEvent)
        if (nargin >= 1)
            this.Source = source;
        end
        if (nargin >= 2) && ~isempty(sEvent)
            names = fieldnames(sEvent);
            for i = 1:length(names)
                this.(names{i}) = sEvent.(names{i});
            end
        end
    end
    function value = getSource(this),            value = this.Source;      end
    function value = getX(this),                 value = this.X;           end
    function value = getY(this),                 value = this.Y;           end
    function value = getPoint(this),             value = java.awt.Point(this.X, this.Y); end
    function value = getButton(this),            value = this.Button;      end
    function value = getClickCount(this),        value = this.ClickCount;  end
    function value = getModifiers(this),         value = this.Modifiers;   end
    function value = getKeyCode(this),           value = this.KeyCode;     end
    function value = getKeyChar(this),           value = this.KeyChar;     end
    function value = getStateChange(this),       value = this.StateChange; end
    function value = getValueIsAdjusting(this),  value = this.IsMoving;    end
    function value = getURL(this),               value = this.URL;         end
    function value = getFirstRow(this),          value = this.FirstRow;    end
    function value = getLastRow(this),           value = this.LastRow;     end
    function value = getColumn(this),            value = this.Column;      end
    function value = isControlDown(this),        value = logical(bitand(this.Modifiers, 2)); end
    function value = isShiftDown(this),          value = logical(bitand(this.Modifiers, 1)); end
    function value = isAltDown(this),            value = logical(bitand(this.Modifiers, 8)); end
    function value = isPopupTrigger(this),       value = (this.Button == 3); end
    function consume(this),                      end %#ok<MANU>
end
end
