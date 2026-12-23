classdef ButtonGroup < handle
% BUTTONGROUP: Stand-in for javax.swing.ButtonGroup when MATLAB runs without Java (web interface).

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
    Buttons    = {};
    IsClearing = false;
end
methods
    function add(this, jButton)
        this.Buttons{end+1} = jButton;
        jButton.Group = this;
    end
    function unselect(this, jButton)
        this.IsClearing = true;
        for i = 1:length(this.Buttons)
            if (this.Buttons{i} ~= jButton) && this.Buttons{i}.Selected
                this.Buttons{i}.setSelected(false);
            end
        end
        this.IsClearing = false;
    end
    function clearSelection(this)
        this.IsClearing = true;
        for i = 1:length(this.Buttons)
            this.Buttons{i}.setSelected(false);
        end
        this.IsClearing = false;
    end
end
end
