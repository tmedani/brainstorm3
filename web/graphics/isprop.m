function res = isprop(obj, name)
% ISPROP: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

if isnumeric(obj)
    res = false(size(obj));
    names = {name};
    if iscell(name) || isstring(name)
        names = cellstr(name);
        res   = false(size(names));
    end
    for i = 1:numel(res)
        objWeb = bst_web_handles(obj(min(i, numel(obj))));
        if ~isempty(objWeb)
            res(i) = ~isempty(regexpi(names{min(i, numel(names))}, '^(type|parent|children)$')) || isfield(objWeb.P, lower(names{min(i, numel(names))}));
        end
    end
elseif isobject(obj)
    res = ismember(name, properties(obj));
else
    res = false;
end
