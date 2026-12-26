function varargout = bst_web_draw(varargin)
% BST_WEB_DRAW: Send the figures and the panels to the web browser, and run the callbacks of the mouse and of the keyboard.
%
% USAGE:  bst_web_draw('Flush')                : Send what changed since the last time
%         [s, bin] = bst_web_draw('GetAll')    : All the figures and all the panels, for a new page
%         bst_web_draw('Event', p)             : Mouse, keyboard, size or closing of a figure
%         [s, bin] = bst_web_draw('Collect')   : Changes since the last time, without sending them (used by the tests)
%
% The figures are created by the display functions of Brainstorm, with the graphics functions of web/graphics.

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

eval(macro_method);
end


%% ===== FLUSH =====
% The functions of Brainstorm call drawnow() very often: with isWait, not more than 10 times per second.
% Everything is sent at the end of each command.
function Flush(isWait) %#ok<DEFNU>
    persistent tLast;
    if (nargin >= 1) && isWait && ~isempty(tLast) && (toc(tLast) < 0.1)
        return;
    end
    [s, bin] = Collect();
    tLast = tic;
    if ~isempty(s)
        bst_web('SendBinary', 'draw', s, bin);
    end
end


%% ===== COLLECT CHANGES =====
function [s, bin] = Collect()
    bin = {};
    objs    = bst_web_handles('TakeDirty');
    deleted = bst_web_handles('TakeDeleted');
    objects = {};
    hAxes   = [];
    for i = 1:length(objs)
        obj = objs{i};
        obj.IsDirty = false;
        if obj.IsDeleting || (obj.H == 0)
            continue;
        end
        % The figures are sent when they become visible: wait
        objFig = GetFigure(obj);
        if isempty(objFig) || (~objFig.IsSent && ~strcmp(objFig.P.visible, 'on'))
            bst_web_handles('Dirty', obj);
            continue;
        end
        % The figure must be the first
        if ~objFig.IsSent && (objFig ~= obj)
            [objects{end+1}, bin] = GetObject(objFig, objFig.Changed, bin); %#ok<AGROW>
            objFig.Changed = {};
            objFig.IsSent  = true;
        end
        if ~obj.IsSent || ~isempty(obj.Changed)
            [objects{end+1}, bin] = GetObject(obj, obj.Changed, bin); %#ok<AGROW>
            obj.Changed = {};
            obj.IsSent  = true;
        end
        % Axes to update
        if ismember(obj.Type, {'figure', 'uipanel', 'uibuttongroup'})
            hAxes = [hAxes, GetAllAxes(obj)]; %#ok<AGROW>
        else
            hAxes(end+1) = GetAxes(obj); %#ok<AGROW>
        end
    end
    % Limits, ticks and camera
    axesList = {};
    for h = unique(hAxes)
        obj = bst_web_handles(h);
        if isempty(obj) || ~strcmp(obj.Type, 'axes') || ~obj.IsSent
            continue;
        end
        calc = GetCalc(obj);
        if ~isequaln(calc, obj.Calc)
            obj.Calc = calc;
            axesList{end+1} = calc; %#ok<AGROW>
        end
    end
    ui = bst_web_panel('Collect');
    hCurrent = GetCurrentFigure();
    isNewCurrent = ~isequal(hCurrent, CurrentFigure());
    if isempty(objects) && isempty(axesList) && isempty(deleted) && isempty(ui) && ~isNewCurrent
        s = [];
        return;
    end
    number = Number() + 1;
    Number(number);
    s = struct('number', number, 'objects', {objects}, 'axes', {axesList}, 'deleted', {num2cell(deleted)});
    if ~isempty(ui)
        s.ui = ui;
    end
    if isNewCurrent
        CurrentFigure(hCurrent);
        s.current = hCurrent;
    end
end


% Figure in front of the others, as the browser knows it
function h = CurrentFigure(h)
    persistent hSave;
    if (nargin >= 1)
        hSave = h;
    elseif isempty(hSave)
        hSave = 0;
    end
    h = hSave;
end

function h = GetCurrentFigure()
    sCurrent = bst_web_handles('Current');
    h = sCurrent.figure;
    obj = [];
    if ~isempty(h)
        obj = bst_web_handles(h);
    end
    if isempty(obj) || ~obj.IsSent
        h = 0;
    end
end


% Each message has a number: a new page ignores the messages that are older than its copy
function n = Number(n)
    persistent nSave;
    if (nargin >= 1)
        nSave = n;
    elseif isempty(nSave)
        nSave = 0;
    end
    n = nSave;
end


%% ===== GET ALL =====
function [s, bin] = GetAll() %#ok<DEFNU>
    bin = {};
    objects  = {};
    axesList = {};
    objRoot = bst_web_handles(0);
    for h = objRoot.Children(end:-1:1)
        obj = bst_web_handles(h);
        if obj.IsSent
            AddObject(obj);
        end
    end
    s = struct('number', Number(), 'objects', {objects}, 'axes', {axesList}, 'deleted', {{}}, 'current', GetCurrentFigure(), 'ui', bst_web_panel('GetAll'));

    function AddObject(obj)
        % Properties that are not the default ones
        P0 = bst_web_defaults(obj.Type);
        names = fieldnames(obj.P)';
        isNew = cellfun(@(c)~isfield(P0, c) || ~isequaln(obj.P.(c), P0.(c)), names);
        [objects{end+1}, bin] = GetObject(obj, names(isNew), bin);
        if strcmp(obj.Type, 'axes') && ~isempty(obj.Calc)
            axesList{end+1} = obj.Calc;
        end
        for hChild = obj.Children(end:-1:1)
            objChild = bst_web_handles(hChild);
            if objChild.IsSent
                AddObject(objChild);
            end
        end
    end
end


%% ===== PARENTS =====
function obj = GetFigure(obj)
    while ~isempty(obj) && ~strcmp(obj.Type, 'figure')
        if (obj.H == 0)
            obj = [];
            return;
        end
        obj = bst_web_handles(obj.Parent);
    end
end

% Axes of a figure or of a panel, also in the panels inside
function hAxes = GetAllAxes(obj)
    hAxes = [];
    for h = obj.Children
        objChild = bst_web_handles(h);
        if strcmp(objChild.Type, 'axes')
            hAxes(end+1) = h; %#ok<AGROW>
        elseif ismember(objChild.Type, {'uipanel', 'uibuttongroup'})
            hAxes = [hAxes, GetAllAxes(objChild)]; %#ok<AGROW>
        end
    end
end

function h = GetAxes(obj)
    while ~isempty(obj) && (obj.H ~= 0)
        if strcmp(obj.Type, 'axes')
            h = obj.H;
            return;
        end
        obj = bst_web_handles(obj.Parent);
    end
    h = 0;
end


%% ===== GET OBJECT =====
function [s, bin] = GetObject(obj, names, bin)
    s = struct('h', obj.H, 'type', strrep(obj.Type, 'uibuttongroup', 'uipanel'), 'parent', obj.Parent);
    set = struct();
    for i = 1:length(names)
        name = names{i};
        switch (name)
            case 'parent'
                continue;
            case 'children'
                s.children = num2cell(obj.Children);
                continue;
            case 'javapeer'
                % Panel with Java controls
                s.panel = bst_web_panel('Attach', obj.P.javapeer);
                continue;
            case {'userdata', 'createfcn', 'deletefcn', 'closerequestfcn', 'tag', 'uicontextmenu', 'currentobject', 'currentaxes', 'currentpoint', 'javaframe'}
                if ~strcmp(name, 'tag')
                    continue;
                end
        end
        value = obj.P.(name);
        % Callbacks: the browser only needs to know if there is one
        if isa(value, 'function_handle') || (iscell(value) && ~isempty(value) && isa(value{1}, 'function_handle')) || ...
           ((length(name) > 3) && strcmp(name(end-2:end), 'fcn')) || strcmp(name, 'callback')
            set.(name) = ~isempty(value);
        elseif isnumeric(value) || islogical(value)
            [set.(name), bin] = GetArray(obj, name, value, bin);
        elseif ischar(value) || iscell(value)
            set.(name) = value;
        end
    end
    s.set = set;
end

function [desc, bin] = GetArray(obj, name, value, bin)
    persistent lastValue lastDesc lastBin iLastBin;
    isMatrix = ismember(name, {'vertices', 'faces', 'facevertexcdata', 'facevertexalphadata', 'cdata', 'alphadata', 'colormap', 'vertexnormals', 'xdata', 'ydata', 'zdata'});
    if ~isMatrix && (numel(value) <= 16) && all(isfinite(value(:)))
        desc = double(value);
        return;
    elseif isempty(value)
        desc = {};
        return;
    end
    switch (name)
        case 'faces'
            % 0 = no vertex
            value(isnan(value)) = 0;
            value = uint32(value);
        case {'cdata', 'facevertexcdata'}
            isRgb = (size(value, 3) == 3) || (strcmp(name, 'facevertexcdata') && (size(value, 2) == 3));
            if isRgb && isfloat(value)
                % Three values between 0 and 1. No color: NaN
                if any(isnan(value(:)))
                    value = single(value);
                else
                    value = uint8(255 * value);
                end
            elseif isa(value, 'double') || islogical(value)
                value = single(value);
            end
        case {'xdata', 'ydata', 'zdata'}
            % The time of a long recording needs all its digits
            if strcmp(obj.Type, 'line') && strcmp(name, 'xdata')
                value = double(value);
            else
                value = single(value);
            end
        otherwise
            value = single(value);
    end
    if ~ismember(class(value), {'single', 'double', 'uint8', 'uint16', 'uint32', 'int8', 'int16', 'int32'})
        value = double(value);
    end
    % Same value everywhere: only one number (Z of the lines)
    if strcmp(name, 'zdata') && strcmp(obj.Type, 'line') && all(value == value(1))
        desc = double(value(1));
        return;
    end
    % Same array as for the previous line: sent only once (time of all the signals)
    if strcmp(name, 'xdata')
        if ~isempty(bin) && ~isempty(lastBin) && (length(bin) >= iLastBin) && isequal(value, lastValue) && isequal(bin{iLastBin}, lastBin)
            desc = lastDesc;
            return;
        end
        lastValue = value;
        [desc, bin] = AddArray(bin, value);
        lastDesc = desc;
        iLastBin = length(bin);
        lastBin  = bin{end};
        return;
    end
    [desc, bin] = AddArray(bin, value);
end


%% ===== ADD ARRAY =====
% Large arrays are sent in binary after the JSON
% USAGE:  [desc, bin] = bst_web_draw('AddArray', bin, values)
function [desc, bin] = AddArray(bin, values) %#ok<DEFNU>
    % 'length' is much faster than @length: a graph has thousands of lines
    offset = sum(cellfun('length', bin));
    desc = struct('binary', struct('type', class(values), 'size', size(values), 'offset', offset));
    bytes = typecast(values(:)', 'uint8');
    % Each array starts at a multiple of 8 bytes
    bin{end+1} = [bytes, zeros(1, mod(-length(bytes), 8), 'uint8')];
end


%% ===== LIMITS, TICKS, CAMERA =====
function s = GetCalc(obj)
    s = struct('h', obj.H);
    s.xlim = bst_web_getprop(obj, 'xlim');
    s.ylim = bst_web_getprop(obj, 'ylim');
    s.clim = double(bst_web_getprop(obj, 'clim'));
    s.is3D = bst_web_axes('Is3D', obj);
    s.fontsize = bst_web_getprop(obj, 'fontsize');
    if s.is3D
        s.zlim   = bst_web_getprop(obj, 'zlim');
        sCamera  = bst_web_axes('Camera', obj);
        s.camera = struct('position', sCamera.position, 'target', sCamera.target, 'up', sCamera.upvector, 'half', sCamera.half, 'stretch', sCamera.stretch);
        [s.drag, s.isWheel] = GetDrag(obj);
    elseif strcmp(obj.P.visible, 'on')
        s.xtick      = num2cell(bst_web_getprop(obj, 'xtick'));
        s.ytick      = num2cell(bst_web_getprop(obj, 'ytick'));
        s.xticklabel = bst_web_axes('TickLabelList', obj, 'x');
        s.yticklabel = bst_web_axes('TickLabelList', obj, 'y');
        % Written one time beside the axes: x10^n
        s.xexponent  = bst_web_axes('Exponent', obj, 'x');
        s.yexponent  = bst_web_axes('Exponent', obj, 'y');
    end
end


% The browser moves the camera without waiting for MATLAB, only where figure_3d.m does the same with the mouse.
% OUTPUT:
%    - drag    : Left button in the 3D view: 'rotate', 'pan', 'none', or 'matlab' (another function uses the mouse)
%    - isWheel : The mouse wheel is a zoom
function [drag, isWheel] = GetDrag(obj)
    objFig = GetFigure(obj);
    % Manual registration, sphere of the head model: only the right button has another meaning
    isView  = IsFunction(objFig.P.windowbuttondownfcn, 'FigureClickCallback') || IsFunction(objFig.P.windowbuttondownfcn, 'AlignButtonDown_Callback');
    isMove  = IsFunction(objFig.P.windowbuttonmotionfcn, 'FigureMouseMoveCallback') || IsFunction(objFig.P.windowbuttonmotionfcn, 'AlignButtonMotion_Callback');
    isWheel = isView && IsFunction(objFig.P.windowscrollwheelfcn, 'FigureMouseWheelCallback');
    if ~strcmp(obj.P.tag, 'Axes3D') || ~isView || ~isMove
        drag = 'matlab';
        return;
    end
    drag = 'rotate';
    if isfield(objFig.App, 'FigureId') && isfield(objFig.App.FigureId, 'SubType')
        switch (objFig.App.FigureId.SubType)
            case {'2DLayout', '2DElectrodes'},  drag = 'pan';
            case {'2DDisc', '2DSensorCap'},     drag = 'none';
        end
    end
end

function res = IsFunction(fcn, name)
    if iscell(fcn) && ~isempty(fcn)
        fcn = fcn{1};
    end
    res = isa(fcn, 'function_handle') && ~isempty(strfind(func2str(fcn), name));
end


%% ===== EVENT =====
% INPUT:
%    - p.id   : Handle of the figure
%    - p.type : 'down', 'move', 'up', 'wheel', 'key', 'keyup', 'control', 'camera', 'legend', 'resize', 'place', 'close'
%    - p.x, p.y : Position of the mouse in the figure, in pixels, from the bottom-left corner
function Event(p) %#ok<DEFNU>
    hFig   = p.id;
    objFig = bst_web_handles(hFig);
    if isempty(objFig) || ~strcmp(objFig.Type, 'figure')
        % The figure was just closed
        return;
    end
    % Position of the mouse, modifiers
    if isfield(p, 'x')
        objFig.P.currentpoint = [p.x, p.y];
        SetPointer(objFig, p);
    end
    if isfield(p, 'modifiers')
        objFig.P.currentmodifier = reshape(ToCell(p.modifiers), 1, []);
    end
    switch (p.type)
        case 'down'
            bst_web_handles('Current', 'figure', hFig);
            % Type of selection
            isDouble = (p.clicks > 1) && (p.button == 1);
            if isDouble
                objFig.P.selectiontype = 'open';
            elseif (p.button == 3) || ((p.button == 1) && ismember('control', objFig.P.currentmodifier))
                objFig.P.selectiontype = 'alt';
            elseif (p.button == 2) || ismember('shift', objFig.P.currentmodifier)
                objFig.P.selectiontype = 'extend';
            else
                objFig.P.selectiontype = 'normal';
            end
            SetCurrentObject(objFig, p);
            Call(hFig, 'windowbuttondownfcn', struct('EventName', 'WindowMousePress', 'Source', hFig));
            % Callback of the object, or of its first parent that has one
            if ishandle(hFig)
                CallObject(objFig, p);
            end
        case 'move'
            Call(hFig, 'windowbuttonmotionfcn', struct('EventName', 'WindowMouseMotion', 'Source', hFig));
        case 'up'
            Call(hFig, 'windowbuttonupfcn', struct('EventName', 'WindowMouseRelease', 'Source', hFig));
        case 'wheel'
            % Axes under the mouse
            if isfield(p, 'axes') && ishandle(p.axes)
                objFig.P.currentaxes = p.axes;
            end
            Call(hFig, 'windowscrollwheelfcn', struct('VerticalScrollCount', p.count, 'VerticalScrollAmount', 3, 'EventName', 'WindowScrollWheel', 'Source', hFig));
        case {'key', 'keyup'}
            bst_web_handles('Current', 'figure', hFig);
            objFig.P.currentcharacter = p.character;
            ev = struct('Key', p.key, 'Character', p.character, 'Modifier', {objFig.P.currentmodifier}, 'EventName', 'KeyPress', 'Source', hFig);
            if strcmp(p.type, 'key')
                Call(hFig, 'windowkeypressfcn', ev);
                Call(hFig, 'keypressfcn', ev);
            else
                ev.EventName = 'KeyRelease';
                Call(hFig, 'windowkeyreleasefcn', ev);
                Call(hFig, 'keyreleasefcn', ev);
            end
        case 'control'
            % Button, check box, text of a figure
            obj = bst_web_handles(p.object);
            if isempty(obj)
                return;
            end
            bst_web_handles('Current', 'figure', hFig);
            % Button of the toolbar
            if ismember(obj.Type, {'uitoggletool', 'uipushtool'})
                ClickTool(obj);
                return;
            end
            % Group of buttons: the selected button cannot be unselected
            objGroup = bst_web_handles(obj.Parent);
            isGroup = ~isempty(objGroup) && isfield(objGroup.P, 'selectedobject') && ismember(obj.P.style, {'togglebutton', 'radiobutton'});
            if isGroup && isequal(obj.P.value, obj.P.max)
                return;
            end
            if isfield(p, 'value')
                if ismember(obj.P.style, {'edit', 'text'})
                    set(p.object, 'String', p.value);
                elseif isGroup
                    set(p.object, 'Value', obj.P.max);
                else
                    % With "set": all the pages receive the new value
                    set(p.object, 'Value', double(p.value));
                end
            end
            if isGroup
                Call(objGroup.H, 'selectionchangefcn',  struct('EventName', 'SelectionChanged', 'Source', objGroup.H, 'NewValue', p.object));
                Call(objGroup.H, 'selectionchangedfcn', struct('EventName', 'SelectionChanged', 'Source', objGroup.H, 'NewValue', p.object));
            end
            Call(p.object, 'callback', struct('EventName', 'Action', 'Source', p.object));
        case 'camera'
            % 3D view changed in the browser
            obj = bst_web_handles(p.axes);
            if ~isempty(obj)
                % Initial zoom, for zoom(hAxes, 'out')
                if ~isappdata(p.axes, 'WebZoomInit')
                    setappdata(p.axes, 'WebZoomInit', struct('angle', get(p.axes, 'CameraViewAngle'), 'camera', {{}}));
                end
                SetCamera(obj, p.camera);
            end
        case 'legend'
            obj = bst_web_handles(p.object);
            if ~isempty(obj) && strcmp(obj.Type, 'legend') && (p.item <= length(obj.P.plotchildren))
                Call(p.object, 'itemhitfcn', struct('Peer', obj.P.plotchildren(p.item), 'EventName', 'ItemHit', 'Source', p.object));
            end
        case 'resize'
            newSize = max(20, round([p.width, p.height]));
            % Also the first time, when the size is the expected one: same as MATLAB when a figure is displayed
            if ~isequal(newSize, objFig.P.position(3:4)) || ~isequal(newSize, objFig.LastSize)
                objFig.LastSize = newSize;
                objFig.P.position(3:4) = newSize;
                objFig.Changed = union(objFig.Changed, {'position'});
                % Tabs: the height of the titles is constant
                for h = allchild(hFig)'
                    if isappdata(h, 'WebTabs')
                        bst_web_tabs(h);
                    end
                end
                Call(hFig, 'sizechangedfcn', struct('EventName', 'SizeChanged', 'Source', hFig));
                Call(hFig, 'resizefcn', struct('EventName', 'SizeChanged', 'Source', hFig));
                if ~objFig.IsDirty && ~objFig.IsDeleting
                    bst_web_handles('Dirty', objFig);
                end
            end
        case 'place'
            % The user moved the figure. The size is given by 'resize'
            objFig.P.position(1:2) = [p.left, p.bottom];
        case 'close'
            close(hFig);
    end
end

% Button of the toolbar of a figure: the state changes before the callbacks
function ClickTool(obj)
    if ~strcmp(obj.P.enable, 'on')
        return;
    end
    if strcmp(obj.Type, 'uitoggletool')
        if strcmp(obj.P.state, 'on')
            set(obj.H, 'State', 'off');
            Call(obj.H, 'offcallback', struct('EventName', 'Off', 'Source', obj.H));
        else
            set(obj.H, 'State', 'on');
            Call(obj.H, 'oncallback', struct('EventName', 'On', 'Source', obj.H));
        end
    end
    Call(obj.H, 'clickedcallback', struct('EventName', 'Action', 'Source', obj.H));
end

% Same as with MATLAB: an error in a callback does not stop the interface
function Call(h, name, ev)
    if ~ishandle(h)
        return;
    end
    try
        bst_web_callback(h, name, ev);
    catch
        bst_error();
    end
end

% Position on the screen: some functions compute the movement of the mouse with this value
function SetPointer(objFig, p)
    objRoot = bst_web_handles(0);
    objRoot.P.pointerlocation = objFig.P.position(1:2) + [p.x, p.y];
end

function SetCurrentObject(objFig, p)
    % Axes under the mouse
    if isfield(p, 'axes') && ~isempty(p.axes) && ishandle(p.axes)
        objFig.P.currentaxes = p.axes;
    end
    h = objFig.H;
    if isfield(p, 'object') && ~isempty(p.object) && ishandle(p.object)
        h = p.object;
    end
    objFig.P.currentobject = h;
end

function CallObject(objFig, p)
    obj = bst_web_handles(objFig.P.currentobject);
    ev  = struct('EventName', 'Hit', 'Source', objFig.P.currentobject, 'Button', p.button, 'IntersectionPoint', [NaN NaN NaN]);
    while ~isempty(obj) && (obj.H ~= 0)
        if strcmp(obj.P.hittest, 'on') && ~isempty(obj.P.buttondownfcn)
            Call(obj.H, 'buttondownfcn', ev);
            return;
        end
        obj = bst_web_handles(obj.Parent);
    end
end

function SetCamera(obj, camera)
    % Only what changed: the other parameters still follow the limits of the axes, same as with the functions of MATLAB
    sCamera = bst_web_axes('Camera', obj);
    names   = {'cameraposition', 'cameratarget', 'cameraupvector', 'cameraviewangle'};
    values  = {camera.position, camera.target, camera.up, 2 * atan(camera.half / norm(camera.position - camera.target)) * 180 / pi};
    current = {sCamera.position, sCamera.target, sCamera.upvector, sCamera.viewangle};
    for i = 1:length(names)
        value = reshape(double(values{i}), 1, []);
        if any(abs(value - current{i}) > 1e-7 * norm(current{i}))
            obj.P.(names{i}) = value;
            obj.P.([names{i} 'mode']) = 'manual';
        end
    end
    % The light follows the camera
    camlight(findobj(obj.H, '-depth', 1, 'Tag', 'FrontLight'), 'headlight');
    % The browser that sent this has the right camera already, the others do not
    obj.Changed = union(obj.Changed, names);
    if ~obj.IsDirty
        bst_web_handles('Dirty', obj);
    end
end

function c = ToCell(c)
    if isempty(c)
        c = {};
    elseif ischar(c)
        c = {c};
    end
end
