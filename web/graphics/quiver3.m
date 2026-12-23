function h = quiver3(varargin)
% QUIVER3: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
data = cellfun(@(c)double(c(:)), args(1:6), 'UniformOutput', 0);
args(1:6) = [];
scale = 1;
if ~isempty(args) && isnumeric(args{1})
    scale = args{1};
    args(1) = [];
end
% Style of the lines: 'c', '--r', ... The word 'filled' and the markers are ignored
if ~isempty(args) && ischar(args{1}) && ~isempty(regexp(args{1}, '^[-:.rgbcmykw+o*xsd^v<>ph]{1,4}$', 'once'))
    style = {};
    iColor = find(ismember(args{1}, 'rgbcmykw'), 1);
    if ~isempty(iColor)
        style = {'Color', args{1}(iColor)};
    end
    lineStyle = regexp(args{1}, '--|-\.|-|:', 'match', 'once');
    if ~isempty(lineStyle)
        style = [style, {'LineStyle', lineStyle}];
    end
    args = [style, args(2:end)];
end
if ~isempty(args) && ischar(args{1}) && strcmpi(args{1}, 'filled')
    args(1) = [];
end
iParent = find(cellfun(@(c)ischar(c) && strcmpi(c, 'parent'), args), 1);
if ~isempty(iParent)
    hAxes = args{iParent + 1};
    args(iParent + (0:1)) = [];
end
if isempty(hAxes)
    hAxes = gca();
end
% Other properties of the arrows
isLine = true(1, length(args));
for i = 1:2:length(args)-1
    if ismember(lower(args{i}), {'maxheadsize', 'autoscale', 'autoscalefactor', 'showarrowhead'})
        isLine(i + (0:1)) = false;
    end
end
args = args(isLine);
P = [data{1:3}];
V = [data{4:6}];
if (size(P, 1) == 1)
    P = repmat(P, size(V, 1), 1);
end
% Longest arrow: average distance between the points
if (scale ~= 0)
    len = sqrt(sum(V.^2, 2));
    box = max(P, [], 1) - min(P, [], 1);
    if (max(len) > 0) && any(box > 0)
        V = V * scale * max(box) / max(1, size(P, 1)^(1/3)) / max(len);
    end
end
% Head of the arrows
side = cross(V, repmat([0 0 1], size(V, 1), 1), 2);
isNull = (sum(side.^2, 2) < 1e-12 * sum(V.^2, 2));
side(isNull,:) = cross(V(isNull,:), repmat([0 1 0], nnz(isNull), 1), 2);
side = bsxfun(@rdivide, side, max(sqrt(sum(side.^2, 2)), eps));
side = bsxfun(@times, side, .1 * sqrt(sum(V.^2, 2)));
E = P + V;
B = P + .75 * V;
gap = nan(size(P));
points = permute(cat(3, P, E, B + side, E, B - side, gap), [3 1 2]);
points = reshape(points, [], 3);
h = line(points(:,1), points(:,2), points(:,3), 'Parent', hAxes, args{:});
