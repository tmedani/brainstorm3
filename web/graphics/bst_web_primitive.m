function [h, args] = bst_web_primitive(objType, args, names)
% BST_WEB_PRIMITIVE: Create a line or a surface, with the coordinates in the first arguments: line(x, y, z, ...)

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

hParent = [];
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hParent = args{1};
    args(1) = [];
end
nData = find(cellfun(@(c)ischar(c) || isstruct(c) || isstring(c), [args, {''}]), 1) - 1;
props = cell(2, nData);
for i = 1:nData
    props(:,i) = {names{i}; args{i}};
end
args = args(nData+1:end);
% Matrices: one line for each column
isMatrix = cellfun(@(c)(min(size(c)) > 1), props(2,:));
if strcmp(objType, 'line') && any(isMatrix)
    n = size(props{2, find(isMatrix,1)}, 2);
    % Same number of values in all the matrices, but in the other direction
    for k = find(isMatrix)
        if (size(props{2,k}, 2) ~= n) && (size(props{2,k}, 1) == n)
            props{2,k} = props{2,k}.';
        end
    end
    h = zeros(n, 1);
    for i = 1:n
        column = props;
        for k = 1:nData
            if isMatrix(k)
                column{2,k} = props{2,k}(:,i);
            end
        end
        h(i) = bst_web_create(objType, [column(:)', args], hParent);
    end
    return;
end
h = bst_web_create(objType, [props(:)', args], hParent);
end
