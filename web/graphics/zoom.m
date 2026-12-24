function varargout = zoom(varargin)
% ZOOM: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
args = varargin;
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    h = args{1};
    args(1) = [];
end
% z = zoom(hFig): object used by some functions of Brainstorm to define the type of zoom
if isempty(args)
    if isempty(h)
        h = gcf();
    end
    if ~isappdata(h, 'WebZoom')
        setappdata(h, 'WebZoom', bst_web_zoom(h));
    end
    varargout{1} = getappdata(h, 'WebZoom');
    return;
end
if isempty(h)
    h = gca();
elseif strcmp(get(h, 'Type'), 'figure')
    h = get(h, 'CurrentAxes');
end
if ischar(args{1})
    if strcmpi(args{1}, 'out')
        zoomInit = getappdata(h, 'WebZoomInit');
        if isempty(zoomInit)
            return;
        % 3D: center and position of the camera also
        elseif isfield(zoomInit, 'angle')
            if isempty(zoomInit.camera)
                % View from the top (2D figures): the vertical direction does not change
                sCamera = bst_web_axes('Camera', bst_web_handles(h));
                set(h, 'CameraTargetMode', 'auto', 'CameraPositionMode', 'auto');
                if (sCamera.direction(3) < .9999)
                    set(h, 'CameraUpVectorMode', 'auto');
                end
            else
                set(h, 'CameraTarget', zoomInit.camera{1}, 'CameraPosition', zoomInit.camera{2}, 'CameraUpVector', zoomInit.camera{3});
            end
            set(h, 'CameraViewAngle', zoomInit.angle);
        else
            set(h, 'XLim', zoomInit.xlim, 'YLim', zoomInit.ylim);
        end
    % The current zoom becomes the initial one
    elseif strcmpi(args{1}, 'reset')
        if bst_web_axes('Is3D', bst_web_handles(h))
            setappdata(h, 'WebZoomInit', struct('angle', get(h, 'CameraViewAngle'), 'camera', {get(h, {'CameraTarget', 'CameraPosition', 'CameraUpVector'})}));
        else
            setappdata(h, 'WebZoomInit', struct('xlim', get(h, 'XLim'), 'ylim', get(h, 'YLim')));
        end
    end
    return;
end
factor = args{1};
if bst_web_axes('Is3D', bst_web_handles(h))
    if ~isappdata(h, 'WebZoomInit')
        setappdata(h, 'WebZoomInit', struct('angle', get(h, 'CameraViewAngle'), 'camera', {{}}));
    end
    camzoom(h, factor);
else
    xl = get(h, 'XLim');
    yl = get(h, 'YLim');
    if ~isappdata(h, 'WebZoomInit')
        setappdata(h, 'WebZoomInit', struct('xlim', xl, 'ylim', yl));
    end
    motion = 'both';
    hFig = ancestor(h, 'figure');
    if isappdata(hFig, 'WebZoom')
        hZoom  = getappdata(hFig, 'WebZoom');
        motion = hZoom.Motion;
    end
    % The pixels stay square, for example in a connectivity matrix
    if strcmp(get(h, 'DataAspectRatioMode'), 'manual')
        motion = 'both';
    end
    if ~strcmp(motion, 'vertical')
        set(h, 'XLim', Zoom(h, 'x', xl, factor));
    end
    if ~strcmp(motion, 'horizontal')
        set(h, 'YLim', Zoom(h, 'y', yl, factor));
    end
end
end


%% ===== NEW LIMITS =====
% Zoom from the middle. Same as in MATLAB: when the zoom starts inside, the limits do not go beyond the first ones and the data
function newLim = Zoom(h, dim, lim, factor)
    newLim   = mean(lim) + [-.5 .5] * diff(lim) / factor;
    zoomInit = getappdata(h, 'WebZoomInit');
    if ~isfield(zoomInit, 'xlim')
        return;
    end
    data    = bst_web_axes('DataLimits', bst_web_handles(h), dim);
    limInit = zoomInit.([dim 'lim']);
    bounds  = [min(limInit(1), data(1)), max(limInit(2), data(2))];
    margin  = 1e-9 * diff(bounds);
    if (lim(1) >= bounds(1) - margin) && (lim(2) <= bounds(2) + margin) && (lim(1) < data(2)) && (lim(2) > data(1))
        newLim = [max(newLim(1), bounds(1)), min(newLim(2), bounds(2))];
    end
end
