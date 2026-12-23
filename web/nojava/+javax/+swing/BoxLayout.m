classdef BoxLayout < handle
% BOXLAYOUT: Stand-in for javax.swing.BoxLayout when MATLAB runs without Java (web interface).
% Components in one line or in one column.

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
    Axis = 0;
end
properties (Constant)
    X_AXIS    = 0;
    Y_AXIS    = 1;
    LINE_AXIS = 2;
    PAGE_AXIS = 3;
end
methods
    function this = BoxLayout(jPanel, axis) %#ok<INUSL>
        if (nargin >= 2)
            this.Axis = axis;
        end
    end
end
end
