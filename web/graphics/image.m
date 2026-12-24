function h = image(varargin)
% IMAGE: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
hParent = [];
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hParent = args{1};
    args(1) = [];
end
nData = find(cellfun(@(c)ischar(c) || isstruct(c), [args, {''}]), 1) - 1;
props = {};
if (nData == 1)
    props = {'CData', args{1}};
elseif (nData == 3)
    props = {'XData', args{1}, 'YData', args{2}, 'CData', args{3}};
end
% image(C): new plot, the previous content is deleted. image('CData', C): the image is added
isNew = false;
if (nData > 0)
    iParent = find(cellfun(@(c)ischar(c) && strcmpi(c, 'parent'), args(nData+1:end)), 1);
    if ~isempty(iParent)
        hParent = args{nData + iParent + 1};
        args(nData + iParent + (0:1)) = [];
    elseif isempty(hParent)
        hParent = gca();
    end
    if strcmp(get(hParent, 'Type'), 'axes')
        isNew = strcmpi(get(hParent, 'NextPlot'), 'replace');
        bst_web_newplot(hParent, 'image');
    end
end
h = bst_web_create('image', [props, args(nData+1:end)], hParent);
obj = bst_web_handles(h);
% Default position: one unit per pixel
names = {'xdata', 'ydata'};
for i = 1:2
    if ~any(strcmp(names{i}, obj.Changed))
        set(h, names{i}, [1, max(1, size(obj.P.cdata, 3 - i))]);
    end
end
% image(C): the axes show the whole image, the first row at the top
hAxes = ancestor(h, 'axes');
if (nData > 0) && ~isempty(hAxes) && ~strcmp(get(hAxes, 'NextPlot'), 'add')
    set(hAxes, 'YDir', 'reverse');
end
if isNew
    set(hAxes, 'XLim', bst_web_axes('DataLimits', bst_web_handles(hAxes), 'x'), 'YLim', bst_web_axes('DataLimits', bst_web_handles(hAxes), 'y'));
end
