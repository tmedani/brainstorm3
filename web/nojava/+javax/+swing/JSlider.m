classdef JSlider < javax.swing.JComponent
% JSLIDER: Stand-in for javax.swing.JSlider when MATLAB runs without Java (web interface).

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
    Minimum     = 0;
    Maximum     = 100;
    Value       = 50;
    Orientation = 0;
    Inverted    = false;
    MajorTick   = 0;
    MinorTick   = 0;
    IsTicks     = false;
    IsLabels    = false;
    IsMoving    = false;    % The user has not released the mouse yet
end
methods
    function this = JSlider(varargin)
        % JSlider(orientation), JSlider(min, max), JSlider(min, max, value), JSlider(orientation, min, max, value)
        switch (nargin)
            case 1,  this.Orientation = varargin{1};
            case 2
                [this.Minimum, this.Maximum] = deal(varargin{:});
                this.Value = floor((this.Minimum + this.Maximum) / 2);
            case 3,  [this.Minimum, this.Maximum, this.Value] = deal(varargin{:});
            case 4,  [this.Orientation, this.Minimum, this.Maximum, this.Value] = deal(varargin{:});
        end
        this.Value = max(this.Minimum, min(this.Maximum, this.Value));
    end
    % The callbacks of the model are the ones of the slider
    function model = getModel(this)
        model = this;
    end
    function value = getValue(this)
        value = this.Value;
    end
    function setValue(this, value)
        value = max(this.Minimum, min(this.Maximum, round(double(value))));
        if (this.Value ~= value)
            this.Value = value;
            this.touch();
            this.fire('StateChangedCallback');
        end
    end
    function value = getMinimum(this)
        value = this.Minimum;
    end
    function value = getMaximum(this)
        value = this.Maximum;
    end
    function setMinimum(this, value)
        this.Minimum = double(value);
        this.touch();
        this.setValue(this.Value);
    end
    function setMaximum(this, value)
        this.Maximum = double(value);
        this.touch();
        this.setValue(this.Value);
    end
    function setOrientation(this, value)
        this.Orientation = value;
        this.touch();
    end
    function setInverted(this, value)
        this.Inverted = logical(value);
        this.touch();
    end
    function setMajorTickSpacing(this, value)
        this.MajorTick = value;
        this.touch();
    end
    function setMinorTickSpacing(this, value)
        this.MinorTick = value;
        this.touch();
    end
    function setPaintTicks(this, value)
        this.IsTicks = logical(value);
        this.touch();
    end
    function setPaintLabels(this, value)
        this.IsLabels = logical(value);
        this.touch();
    end
    function value = getValueIsAdjusting(this)
        value = this.IsMoving;
    end
    function setLabelTable(this, varargin), end %#ok<*MANU,*INUSD>
    function setSnapToTicks(this, varargin), end
    function setPaintTrack(this, varargin), end
end
end
