function h = area(varargin)
% AREA: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

args = varargin;
hAxes = [];
if isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
end
if isempty(hAxes)
    hAxes = gca();
end
bst_web_newplot(hAxes, '2D');
if (length(args) > 1) && isnumeric(args{2})
    x = double(args{1}(:)');
    args(1) = [];
else
    x = 1:numel(args{1});
end
y = double(args{1}(:)');
h = patch([x(1), x, x(end)], [0, y, 0], [0 .447 .741], 'Parent', hAxes, args{2:end});
