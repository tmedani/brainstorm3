function h = colorbar(varargin)
% COLORBAR: Color bar beside the axes, in a figure of the web interface
%
% USAGE:  h = colorbar()
%         h = colorbar(hAxes, Property, Value, ...)  : "Position", and the properties of the axes
%
% The bar is another axes object with an image: the colors and the limits are those of the axes at the time of the call.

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
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
else
    hAxes = gca();
end
% Place: "manual", "eastoutside"...
if mod(length(args), 2)
    args(1) = [];
end
hFig = ancestor(hAxes, 'figure');
units = get(hAxes, 'Units');
set(hAxes, 'Units', 'normalized');
pos = get(hAxes, 'Position');
% Same proportions as in MATLAB: the axes give their right side to the bar
if ~any(strcmpi(args(1:2:end), 'Position'))
    set(hAxes, 'Position', [pos(1), pos(2), pos(3) * .87, pos(4)]);
    args = [{'Position', [pos(1) + pos(3) * .91, pos(2), pos(3) * .05, pos(4)]}, args];
end
set(hAxes, 'Units', units);
clim = get(hAxes, 'CLim');
map  = get(hAxes, 'Colormap');
n    = size(map, 1);
hCurrent = get(hFig, 'CurrentAxes');
h = axes('Parent', hFig, 'Units', 'normalized', 'Tag', 'Colorbar', 'Colormap', map);
image('Parent', h, 'XData', [0 1], 'YData', clim(1) + ([1 n] - .5) / n * diff(clim), 'CData', (1:n)', 'CDataMapping', 'direct');
set(h, 'XLim', [0 1], 'YLim', clim, 'YDir', 'normal', 'XTick', [], 'YAxisLocation', 'right', 'Box', 'on', args{:});
set(hFig, 'CurrentAxes', hCurrent);
end
