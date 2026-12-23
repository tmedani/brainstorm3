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
    Owner     = [];         % javax.swing.JSpinner
end
methods
    function this = SpinnerNumberModel(value, minimum, maximum, step)
        if (nargin == 4)
            this.Value   = double(value);
            if ~isempty(minimum), this.Minimum = double(minimum); end
            if ~isempty(maximum), this.Maximum = double(maximum); end
            this.Step    = double(step);
        end
    end
    function value = getValue(this)
        value = this.Value;
    end
    function setValue(this, value)
        value = double(value);
        if isequal(this.Value, value)
            return;
        end
        this.Value = value;
        if ~isempty(this.Owner)
            this.Owner.touch();
            this.Owner.fire('StateChangedCallback');
        end
    end
    function value = getMinimum(this)
        value = this.Minimum;
    end
    function value = getMaximum(this)
        value = this.Maximum;
    end
    function value = getStepSize(this)
        value = this.Step;
    end
    function setMinimum(this, value)
        this.Minimum = double(value);
        if ~isempty(this.Owner), this.Owner.touch(); end
    end
    function setMaximum(this, value)
        this.Maximum = double(value);
        if ~isempty(this.Owner), this.Owner.touch(); end
    end
    function setStepSize(this, value)
        this.Step = double(value);
        if ~isempty(this.Owner), this.Owner.touch(); end
    end
end
end
