function value = get(h, name)
% GET: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
    if (nargin < 2)
        value = builtin('get', h);
    elseif isjava(h)
        value = bst_web_javaprop(h, name);
    else
        value = builtin('get', h, name);
    end
    return;
end
if isempty(h)
    value = [];
    return;
end
% Several properties
if (nargin >= 2) && iscell(name)
    value = cell(numel(h), numel(name));
    for i = 1:numel(h)
        for j = 1:numel(name)
            value{i,j} = get(h(i), name{j});
        end
    end
    return;
end
% Several objects
if (numel(h) > 1)
    value = cell(numel(h), 1);
    for i = 1:numel(h)
        if (nargin < 2)
            value{i} = get(h(i));
        else
            value{i} = get(h(i), name);
        end
    end
    if (nargin < 2)
        value = [value{:}]';
    end
    return;
end
obj = bst_web_handles(h);
if isempty(obj)
    error('BstWeb:InvalidHandle', 'Invalid or deleted object.');
end
if (nargin >= 2)
    if (obj.H == 0) && strcmpi(name, 'currentfigure')
        sCur  = bst_web_handles('Current');
        value = sCur.figure;
    elseif (obj.H == 0) && strcmpi(name, 'callbackobject')
        sCur  = bst_web_handles('Current');
        value = sCur.callbackobject;
    else
        value = bst_web_getprop(obj, lower(char(name)));
    end
else
    value = struct();
    names = fieldnames(obj.P);
    for i = 1:length(names)
        value.(names{i}) = bst_web_getprop(obj, names{i});
    end
end
