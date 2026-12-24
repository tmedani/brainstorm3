function hAxes = subplot(varargin)
% SUBPLOT: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
if strcmpi(args{1}, 'Position')
    % subplot('Position', pos, ...)
    hAxes = axes(args{:});
    return;
elseif (length(args) >= 3)
    [m, n, p] = deal(args{1:3});
    args = args(4:end);
elseif isscalar(args{1}) && (args{1} > 1e5)
    hAxes = axes(args{1});
    return;
else
    m = floor(args{1} / 100);
    n = mod(floor(args{1} / 10), 10);
    p = mod(args{1}, 10);
    args = args(2:end);
end
iParent = find(cellfun(@(c)ischar(c) && strcmpi(c, 'parent'), args), 1);
hFig = [];
if ~isempty(iParent)
    hFig = args{iParent + 1};
    args(iParent + (0:1)) = [];
end
if isempty(hFig)
    hFig = gcf();
end
% Same position: same axes
tag = sprintf('%d,%d,%s', m, n, mat2str(p));
% Move existing axes
hAxes = [];
if ~isempty(args) && isnumeric(args{1})
    hAxes = args{1};
    args(1) = [];
end
for h = allchild(hFig)'
    if isempty(hAxes) && isequal(getappdata(h, 'WebSubplot'), tag)
        hAxes = axes(h);
        return;
    end
end
row = floor((p - 1) / n);
col = mod(p - 1, n);
% Same positions as MATLAB
w  = .775 / (n - .24);
ht = .815 / (m - .28);
x1 = .13 + min(col) * w;
x2 = .13 + (max(col) + .76) * w;
y1 = .11 + (m - 1 - max(row)) * ht;
y2 = .11 + (m - 1 - min(row) + .72) * ht;
pos = [x1, y1, x2 - x1, y2 - y1];
if ~isempty(hAxes)
    set(hAxes, 'Units', 'normalized', 'Position', pos, args{:});
    axes(hAxes);
else
    hAxes = axes('Parent', hFig, 'Position', pos, args{:});
end
setappdata(hAxes, 'WebSubplot', tag);
% Size of the axes with the space around them, for the automatic size of the texts
setappdata(hAxes, 'WebOuterRatio', [(max(col) - min(col) + 1) / n, (max(row) - min(row) + 1) / m] ./ pos(3:4));
