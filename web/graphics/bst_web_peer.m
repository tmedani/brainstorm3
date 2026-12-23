classdef bst_web_peer
% BST_WEB_PEER: Functions of the Java button, for a button created with uicontrol.m in the interface in a web browser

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
    H;      % Handle of the control
end
methods
    function this = bst_web_peer(h)
        this.H = h;
    end
    function setSelected(this, value)
        names = {'Min', 'Max'};
        set(this.H, 'Value', get(this.H, names{1 + logical(value)}));
    end
    function value = isSelected(this)
        value = isequal(get(this.H, 'Value'), get(this.H, 'Max'));
    end
    function setEnabled(this, value)
        names = {'off', 'on'};
        set(this.H, 'Enable', names{1 + logical(value)});
    end
end
end
