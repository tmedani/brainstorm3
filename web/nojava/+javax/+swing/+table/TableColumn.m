classdef TableColumn < handle
% TABLECOLUMN: Stand-in for javax.swing.table.TableColumn when MATLAB runs without Java (web interface).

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
    Owner    = [];          % javax.swing.JTable
    Title    = '';
    Width    = 75;
    Renderer = [];
    Editor   = [];
end
methods
    function this = TableColumn(owner, title)
        this.Owner = owner;
        this.Title = title;
    end
    function setPreferredWidth(this, value)
        this.Width = value;
        this.Owner.touch();
    end
    function setHeaderValue(this, value)
        this.Title = char(value);
        this.Owner.touch();
    end
    function value = getHeaderValue(this)
        value = this.Title;
    end
    function setCellRenderer(this, value)
        this.Renderer = value;
        this.Owner.touch();
    end
    function setCellEditor(this, value)
        this.Editor = value;
        this.Owner.touch();
    end
    function setMinWidth(this, varargin),  end %#ok<*MANU,*INUSD>
    function setMaxWidth(this, varargin),  end
    function setResizable(this, varargin), end
end
end
