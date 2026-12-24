classdef AbstractButton < javax.swing.JComponent
% ABSTRACTBUTTON: Stand-in for javax.swing.AbstractButton when MATLAB runs without Java (web interface).
% Button or menu item.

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

properties
    Group = [];     % javax.swing.ButtonGroup
end
methods
    function this = AbstractButton(varargin)
        for i = 1:nargin
            if ischar(varargin{i})
                this.Text = varargin{i};
            elseif isa(varargin{i}, 'javax.swing.ImageIcon')
                this.Icon = varargin{i};
            elseif islogical(varargin{i}) || isnumeric(varargin{i})
                this.Selected = logical(varargin{i});
            end
        end
    end
    function setSelected(this, value)
        if ~isempty(this.Group)
            % Same as in Java: the selected button of a group is unselected only when another one is selected
            if ~value && this.Selected && ~this.Group.IsClearing
                % The page already displays it unselected
                this.touch();
                return;
            elseif value
                this.Group.unselect(this);
            end
        end
        setSelected@javax.swing.JComponent(this, value);
    end
    function setLabel(this, value)
        this.setText(value);
    end
    function doClick(this, varargin)
        % Same as in Java: nothing if the button is disabled. The state changes first, and then the callback reads it
        if ~this.Enabled
            return;
        end
        if isa(this, 'javax.swing.JToggleButton') || isa(this, 'javax.swing.JCheckBox') || isa(this, 'javax.swing.JCheckBoxMenuItem') || ...
                isa(this, 'javax.swing.JRadioButton') || isa(this, 'javax.swing.JRadioButtonMenuItem')
            this.setSelected(~this.Selected);
        end
        this.fire('ActionPerformedCallback');
    end
    function setActionCommand(this, varargin), end %#ok<*MANU,*INUSD>
    function setMnemonic(this, varargin),      end
end
end
