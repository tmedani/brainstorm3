classdef Border < handle
% BORDER: Stand-in for javax.swing.border.Border when MATLAB runs without Java (web interface).
% Border of a panel.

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
    Type       = 'empty';   % 'empty', 'titled', 'line'
    Title      = '';
    TitleColor = [];
    Insets     = [0 0 0 0]; % top, left, bottom, right
    Color      = [];
    Owner      = [];        % Component with this border
end
properties (Constant)
    RAISED  = 0;
    LOWERED = 1;
end
methods
    function changed(this)
        if ~isempty(this.Owner) && isvalid(this.Owner)
            this.Owner.touch();
        end
    end
    function setTitle(this, value)
        this.Title = char(value);
        this.changed();
    end
    function value = getTitle(this)
        value = this.Title;
    end
    function setTitleColor(this, value)
        this.TitleColor = value;
        this.changed();
    end
    function setTitleFont(this, varargin), end %#ok<*MANU,*INUSD>
end
end
