function h = bar(varargin)
% BAR: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
hAxes = [];
if isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
end
if (length(args) >= 2) && isnumeric(args{2})
    [x, y] = deal(double(args{1}(:)'), double(args{2}(:)'));
    args(1:2) = [];
else
    y = double(args{1}(:)');
    x = 1:length(y);
    args(1) = [];
end
width = .8;
if ~isempty(args) && isnumeric(args{1})
    width = args{1};
    args(1) = [];
end
% Styles of the bars
isStyle = cellfun(@(c)ischar(c) && ismember(lower(c), {'hist', 'histc', 'grouped', 'stacked'}), args);
args(isStyle) = [];
% Color: bar(x, y, 'r')
if mod(length(args), 2) && ischar(args{1})
    args = [{'FaceColor'}, args];
end
iWidth = find(cellfun(@(c)ischar(c) && strcmpi(c, 'BarWidth'), args), 1);
if ~isempty(iWidth)
    width = args{iWidth + 1};
    args(iWidth + (0:1)) = [];
end
if isempty(hAxes)
    hAxes = gca();
end
bst_web_newplot(hAxes, '2D');
step = 1;
if (length(x) > 1)
    step = min(diff(sort(x)));
end
half = width * step / 2;
% Too many bars: no black lines around them, same as MATLAB
edgeColor = [0 0 0];
if (length(x) > 150)
    edgeColor = 'none';
end
h = patch('Parent', hAxes, 'FaceColor', [0 .447 .741], 'EdgeColor', edgeColor, ...
    'Vertices', [reshape([x-half; x+half; x+half; x-half], [], 1), reshape([0*y; 0*y; y; y], [], 1)], ...
    'Faces', reshape(1:4*length(x), 4, [])', args{:});
% Limits and marks of the axes, same as MATLAB
obj = bst_web_handles(h);
obj.P.barlimits = [min(x), max(x)] + [-1 1] * (half + .8 * step);
if (length(x) <= 15) && all(x == round(x)) && all(diff(x) > 0) && strcmp(get(hAxes, 'NextPlot'), 'replace')
    set(hAxes, 'XTick', x);
end
