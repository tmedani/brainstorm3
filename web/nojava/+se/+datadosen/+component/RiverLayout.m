classdef RiverLayout < handle
% RIVERLAYOUT: Stand-in for se.datadosen.component.RiverLayout when MATLAB runs without Java (web interface).
% Components one after the other, see gui_component.m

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
    Hgap   = 10;
    Vgap   = 5;
    Insets = [];
end
methods
    function setHgap(this, value)
        this.Hgap = value;
    end
    function setVgap(this, value)
        this.Vgap = value;
    end
    function setExtraInsets(this, value)
        this.Insets = value;
    end
end
end
