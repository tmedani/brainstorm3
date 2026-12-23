function h = annotation(varargin)
% ANNOTATION: Virtual function annotation(hFig, 'textbox', position, ...): only the boxes with a text.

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

args = varargin;
hFig = [];
if isnumeric(args{1})
    hFig = args{1};
    args(1) = [];
end
if isempty(hFig)
    hFig = gcf();
end
h = [];
if ~strcmpi(args{1}, 'textbox')
    return;
end
pos = [.3 .3 .1 .1];
args(1) = [];
if ~isempty(args) && isnumeric(args{1})
    pos = args{1};
    args(1) = [];
end
str = '';
for i = 1:2:length(args)
    switch lower(args{i})
        case 'string',    str = args{i+1};
        case 'position',  pos = args{i+1};
    end
end
h = uicontrol(hFig, 'Style', 'text', 'Units', 'normalized', 'Position', pos, 'String', str, 'HorizontalAlignment', 'left', ...
    'BackgroundColor', get(hFig, 'Color'), 'FontSize', 10);
end
