classdef ListSelectionModel < handle
% LISTSELECTIONMODEL: Stand-in for javax.swing.ListSelectionModel when MATLAB runs without Java (web interface).
% Lines selected in a table.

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

properties (Constant)
    SINGLE_SELECTION            = 0;
    SINGLE_INTERVAL_SELECTION   = 1;
    MULTIPLE_INTERVAL_SELECTION = 2;
end
properties
    Callbacks = struct();
    Owner     = [];         % javax.swing.JTable
end
methods
    function clearSelection(this)
        this.Owner.setSelectedRows([]);
    end
    function setSelectionInterval(this, i1, i2)
        this.Owner.setSelectedRows(i1:i2);
    end
    function addSelectionInterval(this, i1, i2)
        this.Owner.setSelectedRows([this.Owner.iSelected, i1:i2]);
    end
    function setValueIsAdjusting(this, varargin), end %#ok<*MANU,*INUSD>
end
end
