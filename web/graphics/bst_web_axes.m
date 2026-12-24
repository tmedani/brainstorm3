function varargout = bst_web_axes(action, obj, varargin)
% BST_WEB_AXES: Geometry of the axes: limits, ticks, camera, position of the mouse.
%
% USAGE:  pos     = bst_web_axes('Pixels', obj)            : Position in the figure [x y width height], in pixels
%         pos     = bst_web_axes('ParentPixels', obj)      : Same for the parent
%         box     = bst_web_axes('PlotBox', obj)           : Position of the area of the plot, in pixels. Smaller than the axes with "axis equal"
%         lim     = bst_web_axes('Limits', obj, 'x')       : Automatic limits
%         lim     = bst_web_axes('DataLimits', obj, 'x')   : Same, without any margin
%         lim     = bst_web_axes('ColorLimits', obj)
%         ticks   = bst_web_axes('Ticks', obj, 'x')
%         labels  = bst_web_axes('TickLabels', obj, 'x')
%         labels  = bst_web_axes('TickLabelList', obj, 'x')
%         n       = bst_web_axes('Exponent', obj, 'x')     : The labels are divided by 10^n
%         sCamera = bst_web_axes('Camera', obj)            : position, target, upvector, viewangle, view, direction, half
%                   bst_web_axes('SetView', obj, value)    : [azimuth, elevation] or [x y z]
%         point   = bst_web_axes('CurrentPoint', obj)
%         xy      = bst_web_axes('Project', obj, points)   : Position of some points in the figure, in pixels
%         extent  = bst_web_axes('TextExtent', objText)
%         pos     = bst_web_axes('TextUnits', objText, newUnits)
%         is3D    = bst_web_axes('Is3D', obj)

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

switch (action)
    case 'Pixels',        varargout{1} = GetPixels(obj);
    case 'ParentPixels',  varargout{1} = GetParentPixels(obj);
    case 'PlotBox',       varargout{1} = GetPlotBox(obj);
    case 'Limits',        varargout{1} = GetBoxLimits(obj, varargin{1});
    case 'DataLimits',    varargout{1} = GetLimits(obj, varargin{1}, true);
    case 'ColorLimits',   varargout{1} = GetColorLimits(obj);
    case 'Ticks',         varargout{1} = GetTicks(obj, varargin{1});
    case 'Camera',        varargout{1} = GetCamera(obj);
    case 'SetView',       SetView(obj, varargin{1});
    case 'TickLabels',    varargout{1} = GetTickLabels(obj, varargin{1});
    case 'TickLabelList', varargout{1} = GetTickLabelList(obj, varargin{1});
    case 'Exponent',      varargout{1} = GetExponent(obj, varargin{1});
    case 'CurrentPoint',  varargout{1} = GetCurrentPoint(obj);
    case 'Project',       varargout{1} = Project(obj, varargin{1});
    case 'TextExtent',    varargout{1} = GetTextExtent(obj);
    case 'TextUnits',     varargout{1} = ConvertText(obj, varargin{1});
    case 'TightInset',    varargout{1} = GetTightInset(obj);
    case 'Is3D',          varargout{1} = Is3D(obj);
end
end

%% ===== POSITION IN PIXELS =====
function pos = GetParentPixels(obj)
    objParent = bst_web_handles(obj.Parent);
    switch (objParent.Type)
        case 'root',    pos = objParent.P.screensize;
        case 'figure',  pos = [1, 1, objParent.P.position(3:4)];
        case 'hggroup', pos = GetParentPixels(objParent);
        otherwise,      pos = GetPixels(objParent);
    end
end

function pos = GetPixels(obj)
    parentPos = GetParentPixels(obj);
    charHeight = 12;
    if isfield(obj.P, 'fontsize')
        charHeight = obj.P.fontsize;
    end
    pos = bst_web_units(obj.P.position, obj.P.units, 'pixels', parentPos, charHeight);
    % In a panel
    objParent = bst_web_handles(obj.Parent);
    if ~strcmp(objParent.Type, 'figure')
        pos(1:2) = pos(1:2) + parentPos(1:2) - 1;
    end
end

% With "axis equal" or "axis image", the plot is smaller than the axes
function box = GetPlotBox(obj)
    box = GetPixels(obj);
    if strcmp(obj.P.dataaspectratiomode, 'manual') && ~Is3D(obj)
        xl = bst_web_getprop(obj, 'xlim');
        yl = bst_web_getprop(obj, 'ylim');
        size0 = [diff(xl), diff(yl)] ./ obj.P.dataaspectratio(1:2);
        size1 = size0 * min(box(3:4) ./ size0);
        box = [box(1:2) + (box(3:4) - size1) / 2, size1];
    end
end

function res = Is3D(obj)
    if strcmp(obj.P.camerapositionmode, 'manual') || (strcmp(obj.P.cameraupvectormode, 'manual') && ~isequal(obj.P.cameraupvector, [0 1 0]))
        res = true;
    else
        res = (mod(obj.P.view(2), 180) ~= 90) || (obj.P.view(1) ~= 0);
    end
end


%% ===== LIMITS =====
function lim = GetLimits(obj, dim, isExact)
    lim = [Inf, -Inf];
    histLim = [];
    if (nargin < 3)
        isExact = false;
    end
    AddObjects(obj.Children);
    if any(isinf(lim))
        lim = [0 1];
        return;
    end
    if (lim(1) == lim(2))
        lim = lim + [-1, 1] * max(1, abs(lim(1))) * .5;
    end
    % Limits on the ticks
    isLog = strcmp(obj.P.([dim 'scale']), 'log');
    if (dim == 'x') && ~isempty(histLim)
        % A histogram has a margin of 5 %. The curves inside do not change it
        isInside = (lim(1) >= histLim(1) - 1e-9 * diff(histLim)) && (lim(2) <= histLim(2) + 1e-9 * diff(histLim));
        lim = [min(lim(1), histLim(1)), max(lim(2), histLim(2))];
        isExact = isExact || isInside;
    end
    if ~isExact && ~isLog && ~Is3D(obj)
        lim = GetLooseLimits(lim, GetStep(lim, GetMaxSteps(obj, dim), true));
    elseif isLog
        lim(1) = max(lim(1), realmin);
        % From a power of 10 to another, if there are several
        if (length(GetPowers(lim)) > 1)
            lim = 10 .^ [floor(log10(lim(1)) + 1e-9), ceil(log10(lim(2)) - 1e-9)];
        end
    end

    function AddObjects(handles)
        for h = handles
            objChild = bst_web_handles(h);
            if isempty(objChild) || strcmp(objChild.P.visible, 'off')
                continue;
            end
            values = [];
            switch (objChild.Type)
                case {'line', 'surface'}
                    values = objChild.P.([dim 'data']);
                    if strcmp(objChild.Type, 'surface') && ismember(dim, 'xy')
                        isExact = true;
                    end
                case 'patch'
                    iDim = find('xyz' == dim);
                    if (iDim <= size(objChild.P.vertices, 2))
                        values = objChild.P.vertices(:, iDim);
                    end
                    if (dim == 'x') && isfield(objChild.P, 'binedges')
                        edges   = objChild.P.binedges([1 end]);
                        edges   = edges + [-.05 .05] * diff(edges);
                        histLim = [min([histLim, edges]), max([histLim, edges])];
                    elseif (dim == 'x') && isfield(objChild.P, 'barlimits')
                        % Bars: exact limits
                        histLim = [min([histLim, objChild.P.barlimits]), max([histLim, objChild.P.barlimits])];
                        isExact = true;
                    end
                case 'image'
                    isExact = true;
                    if (dim == 'x')
                        values = GetImageLimits(objChild.P.xdata, size(objChild.P.cdata, 2));
                    elseif (dim == 'y')
                        values = GetImageLimits(objChild.P.ydata, size(objChild.P.cdata, 1));
                    end
                case 'rectangle'
                    iDim = find('xy' == dim);
                    if ~isempty(iDim)
                        values = objChild.P.position(iDim) + [0, objChild.P.position(iDim + 2)];
                    end
                case 'hggroup'
                    AddObjects(objChild.Children);
            end
            if ~isempty(values)
                values = double(values(isfinite(values)));
                if ~isempty(values)
                    lim = [min(lim(1), min(values(:))), max(lim(2), max(values(:)))];
                end
            end
        end
    end
end

% With "axis equal", the box of the axes has a fixed shape: the automatic limits become larger
function lim = GetBoxLimits(obj, dim)
    lim = GetLimits(obj, dim);
    if ~strcmp(obj.P.dataaspectratiomode, 'manual') || ~strcmp(obj.P.plotboxaspectratiomode, 'manual')
        return;
    end
    scale = 0;
    for i = 1:3
        name = ['x' + i - 1, 'lim'];
        if strcmp(obj.P.([name 'mode']), 'manual')
            limDim = obj.P.(name);
        else
            limDim = GetLimits(obj, name(1), true);
        end
        scale = max(scale, diff(limDim) / obj.P.dataaspectratio(i) / obj.P.plotboxaspectratio(i));
    end
    iDim = dim - 'x' + 1;
    lim  = mean(GetLimits(obj, dim, true)) + [-.5 .5] * scale * obj.P.dataaspectratio(iDim) * obj.P.plotboxaspectratio(iDim);
end

% The first and the last pixels are centered on the limits
function lim = GetImageLimits(data, n)
    lim = double([data(1), data(end)]);
    if (n > 1)
        half = (lim(2) - lim(1)) / (n - 1) / 2;
    else
        half = .5;
    end
    lim = lim + [-half, half];
end

function lim = GetColorLimits(obj)
    lim = [Inf, -Inf];
    AddObjects(obj.Children);
    if any(isinf(lim))
        lim = [0 1];
    elseif (lim(1) == lim(2))
        lim = lim + [-1 1];
    end

    function AddObjects(handles)
        for h = handles
            objChild = bst_web_handles(h);
            switch (objChild.Type)
                case 'surface',  values = objChild.P.cdata;   isRgb = false;
                case 'image',    values = objChild.P.cdata;   isRgb = (size(values, 3) == 3);
                case 'patch',    values = objChild.P.facevertexcdata;   isRgb = (size(values, 2) == 3);
                case 'hggroup',  AddObjects(objChild.Children); continue;
                otherwise,       continue;
            end
            % Same as in MATLAB: not the RGB colors, except the ones of the surfaces (MRI slices)
            values = double(values(isfinite(values)));
            if ~isempty(values) && ~isRgb
                lim = [min(lim(1), min(values(:))), max(lim(2), max(values(:)))];
            end
        end
    end
end


%% ===== TICKS =====
% Distance between the marks: the smallest of 1, 2, 5, 10, 20... for this number of steps between the first and the last marks.
% Same choices as MATLAB R2024a in 93 % of 2040 measurements (limits, size of the axes and of the font).
%    - isLoose : The limits may move to the next mark
function step = GetStep(lim, nMax, isLoose)
    range = lim(2) - lim(1);
    scale = 10 ^ floor(log10(range / 12));
    for step = [1 2 5 10 20 50 100] * scale
        limStep = lim;
        if (nargin >= 3) && isLoose
            limStep = GetLooseLimits(lim, step);
        end
        n = floor(limStep(2) / step + 1e-9) - ceil(limStep(1) / step - 1e-9);
        isFive = any(abs(step / scale - [5 50]) < 1e-6);
        if (n > min(nMax, 10 + isFive) + 1e-6) || (isFive && (diff(limStep) / step > 11.9))
            continue;
        end
        % 0, 0.5, 1, 1.5 is better than 0, 0.2, ..., 1.4 : there is a mark on both limits
        isTwo = any(abs(step / scale - [2 20]) < 1e-6);
        if isTwo && IsOnMarks(lim, 2.5 * step) && ~IsOnMarks(lim, step)
            continue;
        end
        return;
    end
end

function res = IsOnMarks(lim, step)
    res = all(abs(lim / step - round(lim / step)) < 1e-6);
end

% Each limit moves to the next mark, if it is not too far
function lim = GetLooseLimits(lim, step)
    loose = [floor(lim(1)/step + 1e-9), ceil(lim(2)/step - 1e-9)] * step;
    isFar = abs(loose - lim) > .25 * (lim(2) - lim(1));
    lim(~isFar) = loose(~isFar);
end

% Number of steps: depends on the size of the axes and of the font
function n = GetMaxSteps(obj, dim)
    pos  = GetPixels(obj);
    font = GetFontPixels(obj) / (10 * 96/72);
    if (dim == 'x')
        n = (pos(3) / font - 10) / 49;
    else
        n = (pos(4) / font + 40) / 37;
    end
    n = max(n, 3);
end

function ticks = GetTicks(obj, dim)
    lim = bst_web_getprop(obj, [dim 'lim']);
    pos = GetPixels(obj);
    nPixels = pos(3 + (dim ~= 'x'));
    if IsPowers(obj, dim, lim)
        % Powers of 10: all, or one of 2, 5, 10...
        p = GetPowers(lim);
        steps = [1 2 5] .* 10 .^ (0:2)';
        step  = min(steps(steps >= max(1, (p(end) - p(1) + 1) / max(2, min(11, nPixels / 44)))));
        ticks = 10 .^ (step * (ceil(p(1)/step) : floor(p(end)/step)));
        return;
    end
    step = GetStep(lim, GetMaxSteps(obj, dim));
    ticks = (ceil(lim(1)/step - 1e-9) : floor(lim(2)/step + 1e-9)) * step;
    % No "-0"
    ticks(ticks == 0) = 0;
end

% Logarithmic scale, with more than a factor 10 between the limits
function res = IsPowers(obj, dim, lim)
    res = strcmp(obj.P.([dim 'scale']), 'log') && (lim(2) / max(lim(1), realmin) >= 10 - 1e-9);
end

function p = GetPowers(lim)
    p = ceil(log10(max(lim(1), realmin)) - 1e-9) : floor(log10(lim(2)) + 1e-9);
end

% Exponent written one time beside the axes, as in MATLAB: 0 for the numbers between 0.01 and 10000
function n = GetExponent(obj, dim)
    n = 0;
    if strcmp(obj.P.([dim 'ticklabelmode']), 'manual') || strcmp(obj.P.([dim 'scale']), 'log')
        return;
    end
    % Selected with set(get(hAxes,'XAxis'), 'Exponent', n)
    if isfield(obj.P, [dim 'exponentvalue'])
        n = obj.P.([dim 'exponentvalue']);
        return;
    end
    lim = abs(bst_web_getprop(obj, [dim 'lim']));
    v   = mean(lim);
    if (v < 1) && any(lim == 0)
        v = max(lim);
    end
    if (v > 0) && isfinite(v)
        n = floor(log10(v) + 1e-9);
        if (n > -3) && (n < 4)
            n = 0;
        end
    end
end

function labels = GetTickLabels(obj, dim)
    ticks = bst_web_getprop(obj, [dim 'tick']);
    if IsPowers(obj, dim, bst_web_getprop(obj, [dim 'lim']))
        format = '10^{%g}';
        ticks  = log10(ticks);
    else
        format = '%g';
        ticks  = ticks / 10 ^ GetExponent(obj, dim);
    end
    if isfield(obj.P, [dim 'exponentvalue']) && (length(ticks) > 1)
        % 20000 and 0.00001: all the digits. The zeros at the end are not displayed
        nDecimals = max(0, 1 - floor(log10(min(diff(ticks))) + 1e-9));
        format    = sprintf('%%.%df', nDecimals);
    end
    labels = arrayfun(@(v)sprintf(format, v), ticks(:), 'UniformOutput', 0);
    if (format(2) == '.') && (nDecimals > 0)
        labels = regexprep(labels, '\.?0+$', '');
    end
end

% One text for each mark. The texts of MATLAB can also be a matrix of characters, or 'a|b|c'
function labels = GetTickLabelList(obj, dim)
    labels = bst_web_getprop(obj, [dim 'ticklabel']);
    if isempty(labels)
        labels = {};
    elseif ischar(labels) && (size(labels, 1) == 1) && any(labels == '|')
        labels = strsplit(labels, '|')';
    elseif ischar(labels)
        labels = cellstr(labels);
    end
end

% Space needed for the labels of the ticks
function inset = GetTightInset(obj)
    pos = GetPixels(obj);
    em  = GetFontPixels(obj);
    left   = 0;
    bottom = 0;
    if ~isempty(bst_web_getprop(obj, 'ytick'))
        labels = GetTickLabelList(obj, 'y');
        left = .6 * em * max([0; cellfun(@length, labels(:))]) + 4;
    end
    if ~isempty(bst_web_getprop(obj, 'xtick')) && ~isempty(bst_web_getprop(obj, 'xticklabel'))
        bottom = 1.4 * em;
    end
    if ~isempty(obj.P.ylabel) && ~isempty(get(obj.P.ylabel, 'String'))
        left = left + 1.4 * em;
    end
    if ~isempty(obj.P.xlabel) && ~isempty(get(obj.P.xlabel, 'String'))
        bottom = bottom + 1.4 * em;
    end
    top = 0;
    if ~isempty(obj.P.title) && ~isempty(get(obj.P.title, 'String'))
        top = 1.6 * em;
    end
    inset = [left, bottom, 0, top];
    if strcmp(obj.P.units, 'normalized')
        parentPos = GetParentPixels(obj);
        inset = inset ./ parentPos([3 4 3 4]);
    end
end

function em = GetFontPixels(obj)
    em = bst_web_getprop(obj, 'fontsize');
    switch (obj.P.fontunits)
        case 'points'
            em = em * 96/72;
        case 'normalized'
            pos = GetParentPixels(obj);
            em = em * pos(4);
    end
end


%% ===== CAMERA =====
% Same convention as MATLAB, with an orthographic projection and the same scale for the three axes
function sCamera = GetCamera(obj)
    P = obj.P;
    lim = [bst_web_getprop(obj, 'xlim'); bst_web_getprop(obj, 'ylim'); bst_web_getprop(obj, 'zlim')];
    center = mean(lim, 2)';
    radius = norm(diff(lim, 1, 2)) / 2;
    % Direction of the camera: always known, even if it was never modified
    az = P.view(1) * pi / 180;
    el = P.view(2) * pi / 180;
    direction = [sin(az) * cos(el), -cos(az) * cos(el), sin(el)];
    % Target
    if strcmp(P.cameratargetmode, 'manual')
        sCamera.target = P.cameratarget;
    else
        sCamera.target = center;
    end
    % Position
    if strcmp(P.camerapositionmode, 'manual')
        sCamera.position = P.cameraposition;
        direction = sCamera.position - sCamera.target;
        direction = direction / norm(direction);
    else
        sCamera.position = sCamera.target + direction * 10 * radius;
    end
    % Vertical direction
    if strcmp(P.cameraupvectormode, 'manual')
        sCamera.upvector = P.cameraupvector;
    elseif (abs(direction(3)) > .99999)
        sCamera.upvector = [-sin(az), cos(az), 0] * sign(direction(3));
    else
        sCamera.upvector = [0 0 1];
    end
    % Size of the content on the screen: half of the projection of the box of the axes
    right = cross(sCamera.upvector, direction);
    right = right / norm(right);
    up    = cross(direction, right);
    fcnSize = @(ranges)[abs(right) * ranges, abs(up) * ranges] / 2;
    isFree  = strcmp(P.dataaspectratiomode, 'auto') && strcmp(P.plotboxaspectratiomode, 'auto');
    isAuto  = strcmp(P.cameraviewanglemode, 'auto');
    dist    = norm(sCamera.position - sCamera.target);
    % Angle: same values as MATLAB, the content of the axes is always visible (6.6086 from the top, 10.3396 for the default 3D view)
    if ~isAuto
        sCamera.viewangle = P.cameraviewangle;
    elseif isFree
        sCamera.viewangle = 2 * atan(max(fcnSize([1; 1; 1])) / (5 * sqrt(3))) * 180 / pi;
    else
        box = GetPlotBox(obj);
        fit = fcnSize(diff(lim, 1, 2));
        sCamera.viewangle = 2 * atan(max(fit ./ box(3:4)) * min(box(3:4)) / dist) * 180 / pi;
    end
    % Azimuth and elevation
    sCamera.view = [atan2(direction(1), -direction(2)), asin(max(-1, min(1, direction(3))))] * 180 / pi;
    if (abs(direction(3)) > .99999)
        sCamera.view(1) = atan2(-sCamera.upvector(1), sCamera.upvector(2)) * 180 / pi * sign(direction(3));
    end
    sCamera.direction = direction;
    sCamera.half = norm(sCamera.position - sCamera.target) * tan(sCamera.viewangle / 2 * pi / 180);
    % "Stretch to fill" of MATLAB: when nothing is fixed, the content uses all the space of the axes
    sCamera.stretch = [1 1];
    if isFree && isAuto
        sCamera.stretch = max(fcnSize(diff(lim, 1, 2)) / sCamera.half, 1e-6);
    end
end

function SetView(obj, value)
    value = double(value(:)');
    isCartesian = (length(value) == 3);
    if isCartesian
        value = [atan2(value(1), -value(2)), atan2(value(3), norm(value(1:2)))] * 180 / pi;
    elseif isscalar(value)
        if (value == 2)
            value = [0 90];
        else
            value = [-37.5 30];
        end
    end
    % The target and the angle of the camera do not change
    obj.P.view = value;
    obj.P.camerapositionmode = 'auto';
    obj.P.cameraupvectormode = 'auto';
    for name = {'view', 'camerapositionmode', 'cameraupvectormode'}
        if ~any(strcmp(name{1}, obj.Changed))
            obj.Changed{end+1} = name{1};
        end
    end
    if ~obj.IsDirty
        bst_web_handles('Dirty', obj);
    end
end

function [right, up, sCamera] = GetScreenAxes(obj)
    sCamera = GetCamera(obj);
    right = cross(sCamera.upvector, sCamera.direction);
    right = right / norm(right);
    up = cross(sCamera.direction, right);
end


%% ===== PROJECTION =====
% Pixels for one unit of the data, in the directions "right" and "up" of the screen
function scale = GetScale(box, sCamera)
    if isequal(sCamera.stretch, [1 1])
        scale = min(box(3:4)) / 2 / sCamera.half * [1 1];
    else
        scale = box(3:4) / 2 / sCamera.half ./ sCamera.stretch;
    end
end

function xy = Project(obj, points)
    points = double(points);
    if (size(points, 2) == 2)
        points(:,3) = 0;
    end
    box = GetPlotBox(obj);
    if Is3D(obj)
        [right, up, sCamera] = GetScreenAxes(obj);
        scale = GetScale(box, sCamera);
        delta = bsxfun(@minus, points, sCamera.target);
        xy = [box(1) + box(3)/2 + delta * right' * scale(1), box(2) + box(4)/2 + delta * up' * scale(2)];
    else
        xy = [box(1) + box(3) * GetFraction(obj, 'x', points(:,1)), box(2) + box(4) * GetFraction(obj, 'y', points(:,2))];
    end
end

function f = GetFraction(obj, dim, value)
    lim = bst_web_getprop(obj, [dim 'lim']);
    if strcmp(obj.P.([dim 'scale']), 'log')
        lim   = log10(max(lim, realmin));
        value = log10(value);
    end
    f = (value - lim(1)) / (lim(2) - lim(1));
    if strcmp(obj.P.([dim 'dir']), 'reverse')
        f = 1 - f;
    end
end

function value = GetValue(obj, dim, f)
    lim = bst_web_getprop(obj, [dim 'lim']);
    isLog = strcmp(obj.P.([dim 'scale']), 'log');
    if isLog
        lim = log10(max(lim, realmin));
    end
    if strcmp(obj.P.([dim 'dir']), 'reverse')
        f = 1 - f;
    end
    value = lim(1) + f * (lim(2) - lim(1));
    if isLog
        value = 10 .^ value;
    end
end


%% ===== POSITION OF THE MOUSE =====
% Two points: on the front side and on the back side of the axes
function point = GetCurrentPoint(obj)
    objFig = bst_web_handles(ancestor(obj.H, 'figure'));
    % Middle of the pixel, same as in MATLAB
    mouse  = objFig.P.currentpoint + .5;
    box    = GetPlotBox(obj);
    if Is3D(obj)
        [right, up, sCamera] = GetScreenAxes(obj);
        delta = (mouse - box(1:2) - box(3:4) / 2) ./ GetScale(box, sCamera);
        middle = sCamera.target + delta(1) * right + delta(2) * up;
        depth  = norm(sCamera.position - sCamera.target);
        point  = [middle + depth * sCamera.direction; middle - depth * sCamera.direction];
    else
        f = (mouse - box(1:2)) ./ box(3:4);
        x = GetValue(obj, 'x', f(1));
        y = GetValue(obj, 'y', f(2));
        point = [x y 1; x y -1];
    end
end


%% ===== TEXTS =====
% The browser draws the texts: this is only an estimation
function extent = GetTextExtent(obj)
    objAxes = bst_web_handles(ancestor(obj.H, 'axes'));
    em = GetFontPixels(obj);
    str = obj.P.string;
    if ~iscell(str)
        str = {str};
    end
    size0 = [max([0; cellfun(@length, str(:))]) * .55 * em, length(str) * 1.25 * em];
    if isequal(objAxes.P.xlabel, obj.H) && ~any(obj.P.position)
        % Automatic position: under the axes
        pos = GetPixels(objAxes);
        pos = [pos(3) / 2, -4];
        if ~isempty(bst_web_getprop(objAxes, 'xtick'))
            pos(2) = pos(2) - 1.4 * GetFontPixels(objAxes);
        end
        obj.P.verticalalignment = 'top';
    else
        pos = ConvertText(obj, 'pixels');
        pos = pos(1:2);
    end
    switch (obj.P.horizontalalignment)
        case 'center',  pos(1) = pos(1) - size0(1) / 2;
        case 'right',   pos(1) = pos(1) - size0(1);
    end
    switch (obj.P.verticalalignment)
        case {'middle'},      pos(2) = pos(2) - size0(2) / 2;
        case {'top', 'cap'},  pos(2) = pos(2) - size0(2);
    end
    box = GetPlotBox(objAxes);
    switch (obj.P.units)
        case 'normalized'
            extent = [pos ./ box(3:4), size0 ./ box(3:4)];
        case 'data'
            if Is3D(objAxes)
                sCamera = GetCamera(objAxes);
                extent = [obj.P.position(1:2), size0 ./ GetScale(box, sCamera)];
            else
                xl = bst_web_getprop(objAxes, 'xlim');
                yl = bst_web_getprop(objAxes, 'ylim');
                scale = [diff(xl), diff(yl)] ./ box(3:4);
                extent = [xl(1) + pos(1) * scale(1), yl(1) + pos(2) * scale(2), size0 .* scale];
            end
        otherwise
            extent = [pos, size0];
    end
end

% Position of a text, relative to the axes
function pos = ConvertText(obj, newUnits)
    objAxes = bst_web_handles(ancestor(obj.H, 'axes'));
    box = GetPlotBox(objAxes);
    pos = obj.P.position;
    % To pixels
    switch (obj.P.units)
        case 'data'
            xy  = Project(objAxes, pos);
            pos = [xy - box(1:2), 0];
        case 'normalized'
            pos = [pos(1:2) .* box(3:4), 0];
        case 'points'
            pos = [pos(1:2) * 96/72, 0];
    end
    switch (newUnits)
        case 'data'
            f = pos(1:2) ./ box(3:4);
            pos = [GetValue(objAxes, 'x', f(1)), GetValue(objAxes, 'y', f(2)), 0];
        case 'normalized'
            pos = [pos(1:2) ./ box(3:4), 0];
        case 'points'
            pos = [pos(1:2) * 72/96, 0];
    end
end
