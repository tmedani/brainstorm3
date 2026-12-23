function varargout = view(varargin)
% VIEW: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

if (nargin >= 1) && isnumeric(varargin{1}) && isscalar(varargin{1}) && (varargin{1} > 1e5)
    h = varargin{1};
    varargin(1) = [];
else
    h = gca();
end
if isempty(varargin)
    value = get(h, 'View');
    if (nargout >= 2)
        varargout = {value(1), value(2)};
    else
        varargout{1} = viewmtx(value(1), value(2));
    end
elseif (length(varargin) == 2)
    set(h, 'View', [varargin{:}]);
else
    set(h, 'View', varargin{1});
end
