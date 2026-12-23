classdef JSplitPane < javax.swing.JComponent
% JSPLITPANE: Stand-in for javax.swing.JSplitPane when MATLAB runs without Java (web interface).
% Two panels, with a separator that can be moved.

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
    Orientation = 1;
    Weight      = 0.5;
end
properties (Constant)
    VERTICAL_SPLIT   = 0;
    HORIZONTAL_SPLIT = 1;
end
methods
    function this = JSplitPane(orientation, jLeft, jRight)
        if (nargin >= 1)
            this.Orientation = orientation;
        end
        if (nargin >= 3)
            this.add(jLeft);
            this.add(jRight);
        end
    end
    function setResizeWeight(this, value)
        this.Weight = value;
        this.touch();
    end
    function value = getDividerLocation(this)
        value = this.Weight;
    end
    function setDividerLocation(this, varargin), end %#ok<*MANU,*INUSD>
    function setDividerSize(this, varargin),     end
    function setContinuousLayout(this, varargin), end
end
end
