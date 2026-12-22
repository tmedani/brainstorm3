classdef JTabbedPane < javax.swing.JComponent
% JTABBEDPANE: Stand-in for javax.swing.JTabbedPane when MATLAB runs without Java (web interface).
%
% Used only for the list of searches of the database explorer.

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
    Titles   = {};
    iCurrent = -1;
end
methods
    function n = getTabCount(this)
        n = length(this.Titles);
    end
    function i = getSelectedIndex(this)
        i = this.iCurrent;
    end
    function setSelectedIndex(this, i)
        this.iCurrent = i;
    end
    function i = indexOfTab(this, title)
        i = find(strcmp(this.Titles, char(title)), 1) - 1;
        if isempty(i)
            i = -1;
        end
    end
    function addTab(this, title, varargin)
        this.Titles{end+1} = char(title);
        if (this.iCurrent < 0)
            this.iCurrent = 0;
        end
    end
    function removeTabAt(this, i)
        this.Titles(i+1) = [];
        this.iCurrent = min(this.iCurrent, length(this.Titles) - 1);
    end
end
end
