function delete(varargin)
% DELETE: Same as the function of MATLAB. The graphics objects of the interface in a web browser are numbers (see bst_web_object.m)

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

if (nargin == 0) || ~isnumeric(varargin{1})
    builtin('delete', varargin{:});
    return;
end
h = varargin{1};
for i = 1:numel(h)
    obj = bst_web_handles(h(i));
    if isempty(obj)
        error('BstWeb:InvalidHandle', 'Invalid or deleted object.');
    end
    if obj.IsDeleting || (obj.H == 0)
        continue;
    end
    bst_web_handles('Delete', obj);
end
