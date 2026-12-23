function h = camlight(varargin)
% CAMLIGHT: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

% camlight(h, 'headlight'), camlight(az, el, style)
args  = varargin;
h     = [];
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    if strcmp(get(args{1}, 'Type'), 'light')
        h = args{1};
        args(1) = [];
        hAxes = ancestor(h, 'axes');
    else
        hAxes = args{1};
        args(1) = [];
    end
elseif ~isempty(args) && isempty(args{1})
    % No light in this figure: nothing to do
    return;
else
    hAxes = gca();
end
[az, el] = deal(30, 30);
style = '';
if (length(args) >= 2) && isnumeric(args{1})
    [az, el] = deal(args{1}, args{2});
    args(1:2) = [];
end
for i = 1:length(args)
    switch lower(args{i})
        case 'headlight',            [az, el] = deal(0, 0);
        case 'left',                 [az, el] = deal(-30, 30);
        case 'right',                [az, el] = deal(30, 30);
        case {'local', 'infinite'},  style = lower(args{i});
    end
end
if isempty(h)
    h = light('Parent', hAxes);
    if isempty(style)
        style = 'local';
    end
end
% Rotate the camera
sCamera = bst_web_axes('Camera', bst_web_handles(hAxes));
delta = sCamera.position - sCamera.target;
up    = sCamera.upvector / norm(sCamera.upvector);
right = cross(up, delta);
right = right / norm(right);
up    = cross(delta / norm(delta), right);
delta = Rotate(delta, right, -el * pi / 180);
delta = Rotate(delta, up, az * pi / 180);
if ~isempty(style)
    set(h, 'Style', style);
end
if strcmp(get(h, 'Style'), 'infinite')
    set(h, 'Position', delta);
else
    set(h, 'Position', sCamera.target + delta);
end
end

function v = Rotate(v, axis, angle)
    v = v * cos(angle) + cross(axis, v) * sin(angle) + axis * dot(axis, v) * (1 - cos(angle));
end
