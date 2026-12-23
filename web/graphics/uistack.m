function uistack(h, option, step)
% UISTACK: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
    option = 'up';
end
if (nargin < 3)
    step = 1;
end
for i = 1:numel(h)
    objParent = bst_web_handles(get(h(i), 'Parent'));
    list = objParent.Children;
    iPos = find(list == h(i));
    list(iPos) = [];
    switch lower(option)
        case 'top',     iPos = 1;
        case 'bottom',  iPos = length(list) + 1;
        case 'up',      iPos = max(1, iPos - step);
        case 'down',    iPos = min(length(list) + 1, iPos + step);
    end
    bst_web_setprop(objParent, 'children', [list(1:iPos-1), h(i), list(iPos:end)]);
end
