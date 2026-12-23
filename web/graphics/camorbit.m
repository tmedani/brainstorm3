function camorbit(varargin)
% CAMORBIT: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

% camorbit(hAxes, dtheta, dphi, coordsys='data', direction='z')
[h, args] = bst_web_axesarg(varargin);
isCamera = (length(args) >= 3) && ischar(args{3}) && strncmpi(args{3}, 'camera', 3);
sCamera  = bst_web_axes('Camera', bst_web_handles(h));
delta    = sCamera.position - sCamera.target;
up       = sCamera.upvector / norm(sCamera.upvector);
right    = cross(up, delta);
right    = right / norm(right);
dtheta   = -args{1} * pi / 180;
dphi     = -args{2} * pi / 180;
if isCamera
    % Around the axes of the screen
    front = delta / norm(delta);
    axisH = cross(front, right);
    delta = Rotate(delta, axisH, dtheta);
    right = Rotate(right, axisH, dtheta);
    up    = Rotate(delta / norm(delta), right, -pi/2);
    delta = Rotate(delta, right, dphi);
    up    = Rotate(up, right, dphi);
else
    axisH = [0 0 1];
    if (length(args) >= 4)
        if ischar(args{4})
            axisH = double('xyz' == lower(args{4}));
        else
            axisH = args{4} / norm(args{4});
        end
    end
    delta = Rotate(Rotate(delta, right, dphi), axisH, dtheta);
    up    = Rotate(Rotate(up,    right, dphi), axisH, dtheta);
end
set(h, 'CameraPosition', sCamera.target + delta, 'CameraUpVector', up);
end

function v = Rotate(v, axis, angle)
    v = v * cos(angle) + cross(axis, v) * sin(angle) + axis * dot(axis, v) * (1 - cos(angle));
end
