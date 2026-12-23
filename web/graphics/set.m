function varargout = set(h, varargin)
% SET: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
    if isjava(h)
        for i = 1:2:length(varargin)
            bst_web_javaprop(h, varargin{i}, varargin{i+1});
        end
        return;
    end
    [varargout{1:nargout}] = builtin('set', h, varargin{:});
    return;
end
if (nargin == 1)
    varargout{1} = get(h);
    return;
end
% set(h, {names}, {values})
if (nargin == 3) && iscell(varargin{1})
    names  = varargin{1};
    values = varargin{2};
    for iObj = 1:numel(h)
        for iProp = 1:length(names)
            set(h(iObj), names{iProp}, values{min(iObj, size(values, 1)), iProp});
        end
    end
    return;
end
for iObj = 1:numel(h)
    obj = bst_web_handles(h(iObj));
    if isempty(obj)
        error('BstWeb:InvalidHandle', 'Invalid or deleted object.');
    end
    i = 1;
    while (i <= length(varargin))
        if isstruct(varargin{i})
            names = fieldnames(varargin{i});
            for iProp = 1:length(names)
                bst_web_setprop(obj, lower(names{iProp}), varargin{i}.(names{iProp}));
            end
            i = i + 1;
        elseif (i < length(varargin))
            bst_web_setprop(obj, lower(char(varargin{i})), varargin{i+1});
            i = i + 2;
        else
            error('BstWeb:InvalidArguments', 'Invalid parameter/value pair arguments.');
        end
    end
end
