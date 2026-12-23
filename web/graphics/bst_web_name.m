function name = bst_web_name(P, name)
% BST_WEB_NAME: Name of a graphics property, in lower case. As in MATLAB, the end of the name can be missing.
%
% USAGE:  name = bst_web_name(P, name)
%
% INPUT:
%    - P    : Structure with all the properties of the object
%    - name : Name of the property. If it is not known: returned without change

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

name = lower(name);
if ~isfield(P, name)
    names = fieldnames(P);
    iName = find(strncmp(name, names, length(name)));
    if ~isempty(iName)
        % Shortest name: "Pos" is Position
        [tmp, iMin] = min(cellfun(@length, names(iName))); %#ok<ASGLU>
        name = names{iName(iMin)};
    end
end
