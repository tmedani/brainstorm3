function hAxes = newplot(hAxes)
% NEWPLOT: Virtual function newplot(axes): prepares the axes for a new plot, depending on their property NextPlot.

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

if (nargin < 1) || isempty(hAxes)
    hAxes = gca();
end
obj = bst_web_handles(hAxes);
switch lower(obj.P.nextplot)
    case 'add'
        return;
    case 'replacechildren'
        cla(hAxes);
        obj.P.nextseriesindex = 1;
        return;
end
cla(hAxes);
% Same as "cla reset": all the properties take their default value, except the position
if ~isempty(obj.P.legend) && ishandle(obj.P.legend)
    delete(obj.P.legend);
end
P = bst_web_defaults('axes');
P.position = obj.P.position;
P.units    = obj.P.units;
for name = fieldnames(P)'
    if ~isequaln(P.(name{1}), obj.P.(name{1})) && ~any(strcmp(name{1}, obj.Changed))
        obj.Changed{end+1} = name{1};
    end
end
% The labels are created again when they are needed
for name = {'title', 'xlabel', 'ylabel', 'zlabel'}
    if ~isempty(obj.P.(name{1})) && ishandle(obj.P.(name{1}))
        delete(obj.P.(name{1}));
    end
end
obj.P = P;
bst_web_handles('Dirty', obj);
end
