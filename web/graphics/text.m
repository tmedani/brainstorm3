function h = text(varargin)
% TEXT: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

% text(x, y, string), text(x, y, z, string)
[args, hParent] = deal(varargin, []);
nData = find(cellfun(@(c)ischar(c) || iscell(c) || isstruct(c) || isstring(c), [args, {''}]), 1) - 1;
if (nData == 0)
    h = bst_web_create('text', args);
    return;
end
isParent = (nData == 4) || ((nData == 3) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1}));
if isParent
    hParent = args{1};
    args(1) = [];
    nData = nData - 1;
end
pos   = cellfun(@(c)double(c(:)), args(1:nData), 'UniformOutput', 0);
pos   = [pos{:}];
str   = args{nData + 1};
props = args(nData+2:end);
n = size(pos, 1);
if (n == 1)
    h = bst_web_create('text', [{'Position', pos, 'String', str}, props], hParent);
    return;
end
if ischar(str)
    str = cellstr(str);
end
h = zeros(n, 1);
for i = 1:n
    h(i) = bst_web_create('text', [{'Position', pos(i,:), 'String', str{min(i, numel(str))}}, props], hParent);
end
