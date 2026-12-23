function value = bst_web_javaprop(jObj, name, value)
% BST_WEB_JAVAPROP: get and set for the Java controls: callbacks, or methods getName/setName.
%
% USAGE:  value = bst_web_javaprop(jObj, name)
%                 bst_web_javaprop(jObj, name, value)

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

if (length(name) > 8) && strcmpi(name(end-7:end), 'Callback')
    if (nargin < 3)
        value = java_getcb(jObj, name);
    else
        java_setcb(jObj, name, value);
    end
elseif (nargin < 3)
    value = jObj.(['get' upper(name(1)) name(2:end)])();
else
    for i = 1:numel(jObj)
        jObj(i).(['set' upper(name(1)) name(2:end)])(value);
    end
end
end
