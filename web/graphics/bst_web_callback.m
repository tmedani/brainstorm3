function isCalled = bst_web_callback(h, name, event)
% BST_WEB_CALLBACK: Run one of the callbacks of a graphics object.
%
% USAGE:  isCalled = bst_web_callback(h, name, event=[])
%
% INPUT:
%    - name : Property that contains the callback, in lower case (example: 'windowbuttondownfcn')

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

isCalled = false;
obj = bst_web_handles(h);
if isempty(obj) || ~isfield(obj.P, name) || isempty(obj.P.(name))
    return;
end
if (nargin < 3)
    event = [];
end
fcn = obj.P.(name);
% Current callback: gcbo, gcbf
sCur = bst_web_handles('Current');
bst_web_handles('Current', 'callbackobject', h);
bst_web_handles('Current', 'callbackfigure', ancestor(h, 'figure'));
restore = onCleanup(@()Restore(sCur));
isCalled = true;
if iscell(fcn)
    feval(fcn{1}, h, event, fcn{2:end});
elseif ischar(fcn)
    evalin('base', fcn);
else
    fcn(h, event);
end
end

function Restore(sCur)
    bst_web_handles('Current', 'callbackobject', sCur.callbackobject);
    bst_web_handles('Current', 'callbackfigure', sCur.callbackfigure);
end
