function h = histogram(varargin)
% HISTOGRAM: Virtual histogram: bars of a patch object, with the properties of the histogram objects.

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
bst_web_newplot(hAxes, '2D');
data = double(args{1}(:)');
args(1) = [];
P = struct('data', data(isfinite(data)), 'numbins', [], 'binlimits', [], 'binwidth', [], 'binedges', [], 'values', [], 'normalization', 'count');
if ~isempty(args) && isnumeric(args{1})
    if isscalar(args{1})
        P.numbins = args{1};
    else
        P.binedges = args{1}(:)';
    end
    args(1) = [];
end
% Properties of the histogram, properties of the bars
isBin = false(1, length(args));
for i = 1:2:length(args)
    name = lower(args{i});
    if isfield(P, name)
        isBin(i + (0:1)) = true;
        P.(name) = args{i+1};
        if strcmp(name, 'binwidth')
            P.numbins = [];
        end
    end
end
objAxes = bst_web_handles(hAxes);
order   = objAxes.P.colororder;
color   = order(mod(objAxes.P.nextseriesindex - 1, size(order, 1)) + 1, :);
objAxes.P.nextseriesindex = objAxes.P.nextseriesindex + 1;
h = patch('Parent', hAxes, 'FaceColor', color, 'FaceAlpha', .6, 'EdgeColor', [0 0 0], args{~isBin});
obj = bst_web_handles(h);
for name = fieldnames(P)'
    obj.P.(name{1}) = P.(name{1});
end
bst_web_histogram(obj);
end
