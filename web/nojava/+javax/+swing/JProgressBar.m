classdef JProgressBar < javax.swing.JComponent
% JPROGRESSBAR: Stand-in for javax.swing.JProgressBar when MATLAB runs without Java (web interface).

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
    Minimum       = 0;
    Maximum       = 100;
    Value         = 0;
    Indeterminate = false;
end
methods
    function this = JProgressBar(varargin)
        if (nargin >= 2)
            this.Minimum = varargin{1};
            this.Maximum = varargin{2};
        end
    end
    function setValue(this, value)
        this.Value = double(value);
        this.touch();
    end
    function value = getValue(this)
        value = this.Value;
    end
    function setMinimum(this, value)
        this.Minimum = double(value);
        this.touch();
    end
    function setMaximum(this, value)
        this.Maximum = double(value);
        this.touch();
    end
    function setIndeterminate(this, value)
        this.Indeterminate = logical(value);
        this.touch();
    end
    function value = isIndeterminate(this)
        value = this.Indeterminate;
    end
    function setStringPainted(this, varargin), end %#ok<*MANU,*INUSD>
end
end
