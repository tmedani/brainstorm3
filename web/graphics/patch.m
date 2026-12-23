function h = patch(varargin)
% PATCH: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

% patch(x, y, color), patch(x, y, z, color)
[args, hParent] = deal(varargin, []);
if (nargin >= 3) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hParent = args{1};
    args(1) = [];
end
nData = find(cellfun(@(c)ischar(c) || isstruct(c), [args, {''}]), 1) - 1;
if (nData == 0)
    h = bst_web_create('patch', args, hParent);
    return;
end
% The color can be a character: patch(x, y, 'r')
if (nData == 2) || ((nData == 3) && (mod(length(args) - nData, 2) == 1))
    nData = nData + 1;
end
names = {'XData', 'YData', 'ZData'};
props = cell(2, nData - 1);
for i = 1:nData-1
    props(:,i) = {names{i}; args{i}};
end
% The named options have the priority over the color: patch(x, y, z, c, 'FaceColor', 'none')
color = args{nData};
if ischar(color) || (isnumeric(color) && isequal(size(color), [1 3]))
    propsColor = {'FaceColor', color};
else
    propsColor = {'CData', color, 'FaceColor', 'flat'};
end
h = bst_web_create('patch', [props(:)', propsColor, args(nData+1:end)], hParent);
