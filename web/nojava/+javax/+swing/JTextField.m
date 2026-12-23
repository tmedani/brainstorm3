classdef JTextField < javax.swing.JComponent
% JTEXTFIELD: Stand-in for javax.swing.JTextField when MATLAB runs without Java (web interface).
% Text on one line.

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
    Editable = true;
    Columns  = 0;
    Placeholder = '';
end
methods
    function this = JTextField(varargin)
        for i = 1:nargin
            if ischar(varargin{i})
                this.Text = varargin{i};
            elseif isnumeric(varargin{i}) && ~isempty(varargin{i})
                this.Columns = varargin{i};
            end
        end
    end
    function setEditable(this, value)
        this.Editable = logical(value);
        this.touch();
    end
    function value = isEditable(this)
        value = this.Editable;
    end
    function setColumns(this, value)
        this.Columns = value;
        this.touch();
    end
    % Not in Java: text displayed in the empty field
    function setPlaceholder(this, value)
        this.Placeholder = char(value);
        this.touch();
    end
    function setCaretPosition(this, varargin), end %#ok<*MANU,*INUSD>
    function selectAll(this),                  end
end
end
