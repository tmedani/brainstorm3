function h = viscircles(varargin)
% VISCIRCLES: Virtual function viscircles(axes, centers, radii, ...): draws circles.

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
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
end
if isempty(hAxes)
    hAxes = gca();
end
[centers, radii] = deal(args{1:2});
args(1:2) = [];
iWhite = find(cellfun(@(c)ischar(c) && any(strcmpi(c, {'EnhanceVisibility'})), args), 1);
args(iWhite + (0:~isempty(iWhite))) = [];
radii = radii(:) .* ones(size(centers, 1), 1);
t = linspace(0, 2*pi, 61);
x = [bsxfun(@plus, centers(:,1), radii * cos(t)), NaN(size(centers, 1), 1)]';
y = [bsxfun(@plus, centers(:,2), radii * sin(t)), NaN(size(centers, 1), 1)]';
h = line(x(:)', y(:)', 'Parent', hAxes, 'Color', [1 0 0], 'LineWidth', 2, args{:});
end
