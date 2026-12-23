function selectedPath = bst_uigetdir(currentPath, wndTitle)
% BST_UIGETDIR: Select a folder, for Brainstorm in a web browser: the window is in the page.
%
% USAGE:  selectedPath = bst_uigetdir(currentPath, wndTitle)    : Returns 0 if the user cancels
%
% The original function asks in the command window when there is no Java interface: here, nobody can answer.
% This folder is in the path only for the web interface.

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
    wndTitle = '';
end
selectedPath = uigetdir(currentPath, wndTitle);
