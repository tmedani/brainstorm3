function bst_web_tabs(hGroup)
% BST_WEB_TABS: Place the titles and the panels of a group of tabs, see uitab.m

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

tabs = getappdata(hGroup, 'WebTabs');
if isempty(tabs)
    return;
end
groupPos = bst_web_axes('Pixels', bst_web_handles(hGroup));
height   = 24;
top      = groupPos(4) - height;
% The width of the titles follows their text. All of them are visible
width = zeros(1, size(tabs, 1));
for i = 1:length(width)
    width(i) = 20 + 6.6 * length(get(tabs(i,1), 'String'));
end
width = floor(width * min(1, groupPos(3) / sum(width)));
left  = [0, cumsum(width)];
for i = 1:length(width)
    set(tabs(i,1), 'Units', 'pixels', 'Position', [left(i) + 1, top + 1, width(i), height]);
    set(tabs(i,2), 'Units', 'pixels', 'Position', [3, 3, max(1, groupPos(3) - 4), max(1, top - 4)]);
end
end
