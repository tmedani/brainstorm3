function status = close(h, option)
% CLOSE: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

status = 1;
if (nargin < 1)
    h = gcbf();
    if isempty(h)
        h = gcf();
    end
elseif ischar(h) && strcmpi(h, 'all')
    h = allchild(0);
end
isForce = (nargin >= 2) && strcmpi(option, 'force');
for i = 1:numel(h)
    if ~ishandle(h(i))
        error('BstWeb:InvalidHandle', 'Invalid figure handle.');
    end
    fcn = get(h(i), 'CloseRequestFcn');
    if isForce || isempty(fcn) || isequal(fcn, 'closereq')
        delete(h(i));
    else
        bst_web_callback(h(i), 'closerequestfcn');
    end
end
