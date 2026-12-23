classdef JTextArea < javax.swing.JTextField
% JTEXTAREA: Stand-in for javax.swing.JTextArea when MATLAB runs without Java (web interface).
% Text on several lines.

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
    Rows = 0;
end
methods
    function this = JTextArea(varargin)
        if (nargin >= 1) && ischar(varargin{1})
            this.Text = varargin{1};
            varargin(1) = [];
        end
        if (length(varargin) >= 2)
            this.Rows    = varargin{1};
            this.Columns = varargin{2};
        end
    end
    function setRows(this, value)
        this.Rows = value;
        this.touch();
    end
    function setLineWrap(this, varargin),      end %#ok<*MANU,*INUSD>
    function setWrapStyleWord(this, varargin), end
    function setTabSize(this, varargin),       end
end
end
