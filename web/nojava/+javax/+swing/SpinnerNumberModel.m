classdef SpinnerNumberModel < handle
% SPINNERNUMBERMODEL: Stand-in for javax.swing.SpinnerNumberModel when MATLAB runs without Java (web interface).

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
    Value     = 0;
    Minimum   = -Inf;
    Maximum   = Inf;
    Step      = 1;
    Callbacks = struct();
end
methods
    function this = SpinnerNumberModel(value, minimum, maximum, step)
        if (nargin == 4)
            this.Value   = double(value);
            this.Minimum = double(minimum);
            this.Maximum = double(maximum);
            this.Step    = double(step);
        end
    end
    function value = getValue(this)
        value = this.Value;
    end
    function setValue(this, value)
        this.Value = double(value);
    end
end
end
