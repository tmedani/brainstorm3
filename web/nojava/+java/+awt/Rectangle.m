classdef Rectangle < handle
% RECTANGLE: Stand-in for java.awt.Rectangle when MATLAB runs without Java (web interface).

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
    x      = 0;
    y      = 0;
    width  = 0;
    height = 0;
end
methods
    function this = Rectangle(x, y, width, height)
        if (nargin >= 4)
            this.x      = double(x);
            this.y      = double(y);
            this.width  = double(width);
            this.height = double(height);
        end
    end
    function value = getX(this)
        value = this.x;
    end
    function value = getY(this)
        value = this.y;
    end
    function value = getWidth(this)
        value = this.width;
    end
    function value = getHeight(this)
        value = this.height;
    end
end
end
