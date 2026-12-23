function [h, args] = bst_web_axesarg(args)
% BST_WEB_AXESARG: Get the axes in the first argument of a function. Default: current axes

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

h = [];
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    h = args{1};
    args(1) = [];
    if strcmp(get(h, 'Type'), 'figure')
        h = get(h, 'CurrentAxes');
    end
end
if isempty(h)
    h = gca();
end
