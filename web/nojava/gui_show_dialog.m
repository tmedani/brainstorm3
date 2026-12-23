function panelContents = gui_show_dialog(panelTitle, varargin) %#ok<INUSD>
% GUI_SHOW_DIALOG: Windows that are not in the web interface yet: display a message, then same as "Cancel".
%
% USAGE:  panelContents = gui_show_dialog(panelTitle, fcnPanel, ...)
%
% This folder is in the path only for the web interface: on the desktop, this is toolbox/gui/gui_show_dialog.m.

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

panelContents = [];
bst_web('NotAvailable', ['"' panelTitle '"']);
end
