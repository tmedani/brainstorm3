classdef Color
% COLOR: Stand-in for java.awt.Color when MATLAB runs without Java (web interface).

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
    RGB = [0 0 0];   % Values between 0 and 1
end
properties (Constant)
    white     = java.awt.Color(1, 1, 1);
    black     = java.awt.Color(0, 0, 0);
    red       = java.awt.Color(1, 0, 0);
    yellow    = java.awt.Color(1, 1, 0);
    gray      = java.awt.Color(.5, .5, .5);
    lightGray = java.awt.Color(.75, .75, .75);
end
methods
    function this = Color(r, g, b, varargin)
        if (nargin >= 3)
            this.RGB = double([r, g, b]);
        elseif (nargin == 1)
            this.RGB = double(reshape(r, 1, []));
        end
    end
    function value = getRed(this)
        value = round(255 * this.RGB(1));
    end
    function value = getGreen(this)
        value = round(255 * this.RGB(2));
    end
    function value = getBlue(this)
        value = round(255 * this.RGB(3));
    end
end
end
