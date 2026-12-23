function gui_popup(jPopup, jParent, x, y)
% GUI_POPUP: Replaces toolbox/gui/gui_popup.m for the interface in a web browser: open a menu at the position of the mouse.
%
% USAGE:  gui_popup(jPopup, jParent=[], x=[], y=[])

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

if (nargin < 2)
    jParent = [];
end
if (nargin >= 4) && ~isempty(x) && ~isempty(y)
    bst_web_panel('Popup', jPopup, jParent, x, y);
else
    bst_web_panel('Popup', jPopup, jParent);
end
end
