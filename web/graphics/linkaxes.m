function linkaxes(handles, option)
% LINKAXES: Virtual function linkaxes(handles, 'xy'): same limits in several axes.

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
    option = 'xy';
end
handles = handles(:)';
handles = handles(ishandle(handles));
for h = handles
    setappdata(h, 'WebLink', []);
end
if strcmpi(option, 'off') || (length(handles) < 2)
    return;
end
% Limits: from the smallest to the largest value of all the axes
for dim = lower(option)
    name = [dim, 'lim'];
    lim  = cell2mat(reshape(get(handles, name), [], 1));
    set(handles, name, [min(lim(:,1)), max(lim(:,2))]);
end
for h = handles
    setappdata(h, 'WebLink', struct('handles', handles(handles ~= h), 'option', lower(option)));
end
end
