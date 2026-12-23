function hPanel = uitab(hGroup, varargin)
% UITAB: Virtual tab: a button on the top of the group, and a panel.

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

HEIGHT = 26;
WIDTH  = 130;
title  = '';
iTitle = find(cellfun(@(c)ischar(c) && strcmpi(c, 'Title'), varargin), 1);
if ~isempty(iTitle)
    title = varargin{iTitle + 1};
    varargin(iTitle + (0:1)) = [];
end
tabs = getappdata(hGroup, 'WebTabs');
n    = size(tabs, 1);
hPanel  = uipanel('Parent', hGroup, 'Units', 'normalized', 'Position', [0 0 1 .94], varargin{:});
hButton = uicontrol('Parent', hGroup, 'Style', 'togglebutton', 'String', title, 'Units', 'pixels', 'Position', [5 + n*(WIDTH+4), 0, WIDTH, HEIGHT], 'Callback', @(h,ev)Select(hGroup, h));
set(hButton, 'Units', 'normalized');
pos = get(hButton, 'Position');
set(hButton, 'Position', [pos(1), .945, pos(3), .05]);
setappdata(hGroup, 'WebTabs', [tabs; hButton, hPanel]);
if (n == 0)
    Select(hGroup, hButton);
else
    set(hPanel, 'Visible', 'off');
end
end

function Select(hGroup, hButton)
    tabs = getappdata(hGroup, 'WebTabs');
    for i = 1:size(tabs, 1)
        isSelected = (tabs(i,1) == hButton);
        set(tabs(i,1), 'Value', double(isSelected));
        set(tabs(i,2), 'Visible', isSelected);
    end
end
