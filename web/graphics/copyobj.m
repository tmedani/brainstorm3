function hNew = copyobj(h, hParent)
% COPYOBJ: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

if (nargin < 2)
    hParent = get(h(1), 'Parent');
end
hNew = zeros(size(h));
for i = 1:numel(h)
    hNew(i) = Copy(h(i), hParent(min(i, numel(hParent))));
end
end

function hNew = Copy(h, hParent)
    obj    = bst_web_handles(h);
    objNew = bst_web_handles('New', obj.Type, hParent);
    objNew.P   = obj.P;
    objNew.App = obj.App;
    objNew.Changed = fieldnames(obj.P)';
    hNew = objNew.H;
    % The last child is the first created
    hOld   = obj.Children(end:-1:1);
    hChild = zeros(size(hOld));
    for i = 1:length(hOld)
        hChild(i) = Copy(hOld(i), hNew);
    end
    % Handles saved in the properties
    for name = {'title', 'xlabel', 'ylabel', 'zlabel', 'currentaxes', 'legend'}
        if isfield(objNew.P, name{1}) && isnumeric(objNew.P.(name{1})) && isscalar(objNew.P.(name{1}))
            objNew.P.(name{1}) = hChild(hOld == objNew.P.(name{1}));
        end
    end
end
