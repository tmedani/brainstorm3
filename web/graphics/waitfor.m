function waitfor(h, name, value)
% WAITFOR: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

if ~isnumeric(h)
    switch (nargin)
        case 1, builtin('waitfor', h);
        case 2, builtin('waitfor', h, name);
        case 3, builtin('waitfor', h, name, value);
    end
    return;
end
if isempty(h) || ~any(ishandle(h))
    return;
end
switch (nargin)
    case 1
        isDone = @()~any(ishandle(h));
    case 2
        first  = get(h, name);
        isDone = @()~any(ishandle(h)) || ~isequal(get(h, name), first);
    case 3
        isDone = @()~any(ishandle(h)) || isequal(get(h, name), value);
end
% The user continues to work in the browser
bst_web('Wait', isDone);
