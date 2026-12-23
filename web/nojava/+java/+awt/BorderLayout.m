classdef BorderLayout < handle
% BORDERLAYOUT: Stand-in for java.awt.BorderLayout when MATLAB runs without Java (web interface).
% One component in the center and one on each side.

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
    CENTER = 'Center';
    NORTH  = 'North';
    SOUTH  = 'South';
    EAST   = 'East';
    WEST   = 'West';
end
properties
    Gaps = [0 0];
end
methods
    function this = BorderLayout(h, v)
        if (nargin >= 2)
            this.Gaps = [h v];
        end
    end
end
end
