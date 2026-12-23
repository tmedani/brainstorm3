classdef JSpinner < javax.swing.JComponent
% JSPINNER: Stand-in for javax.swing.JSpinner when MATLAB runs without Java (web interface).
% Number with two arrows.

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
    Model = [];   % javax.swing.SpinnerNumberModel
    Editor = [];  % The callbacks of the text are executed when the value is changed in the browser
end
methods
    function this = JSpinner(model)
        if (nargin < 1)
            model = javax.swing.SpinnerNumberModel();
        end
        this.setModel(model);
    end
    function setModel(this, model)
        this.Model  = model;
        model.Owner = this;
        this.touch();
    end
    function model = getModel(this)
        model = this.Model;
    end
    function value = getValue(this)
        value = this.Model.Value;
    end
    function setValue(this, value)
        this.Model.setValue(value);
    end
    function editor = getEditor(this)
        editor = this;
    end
    function list = getComponents(this)
        if isempty(this.Editor)
            this.Editor = javax.swing.JFormattedTextField();
        end
        list = this.Editor;
    end
    function format = getFormat(this)
        format = this;
    end
    function setGroupingSize(this, varargin), end %#ok<*MANU,*INUSD>
end
end
