classdef GridBagConstraints
% GRIDBAGCONSTRAINTS: Stand-in for java.awt.GridBagConstraints when MATLAB runs without Java (web interface).
% Position in a grid. This is a value: each component keeps its own copy.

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
    NONE       = 0;
    BOTH       = 1;
    HORIZONTAL = 2;
    VERTICAL   = 3;
    CENTER     = 10;
    NORTH      = 11;
    EAST       = 13;
    SOUTH      = 15;
    WEST       = 17;
    RELATIVE   = -1;
    REMAINDER  = 0;
end
properties
    gridx      = -1;
    gridy      = -1;
    gridwidth  = 1;
    gridheight = 1;
    weightx    = 0;
    weighty    = 0;
    anchor     = 10;
    fill       = 0;
    insets     = [];
    ipadx      = 0;
    ipady      = 0;
end
end
