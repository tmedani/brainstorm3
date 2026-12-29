function bst_web_setprop(obj, name, value)
% BST_WEB_SETPROP: Change one property of a graphics object, see set.m
%
% USAGE:  bst_web_setprop(obj, name, value) : name must be in lower case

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

if ~isfield(obj.P, name)
    name = bst_web_name(obj.P, name);
end
% ===== FORMAT OF THE VALUE =====
if islogical(value) && isscalar(value) && isfield(obj.P, name) && ischar(obj.P.(name)) && any(strcmp(obj.P.(name), {'on', 'off'}))
    if value
        value = 'on';
    else
        value = 'off';
    end
elseif ischar(value)
    if (length(name) >= 5) && ~isempty(strfind(name, 'color')) && ~strcmp(name, 'colormap')
        value = GetColor(value);
    elseif isfield(obj.P, name) && ischar(obj.P.(name)) && ~any(strcmp(name, {'string', 'tag', 'name', 'title', 'displayname', 'tooltip', 'tooltipstring', 'label', 'text', 'fontname', 'marker', 'linestyle', 'filename', 'icon'}))
        value = lower(value);
    end
end

% ===== SPECIAL PROPERTIES =====
switch (name)
    case 'cdata'
        % Button: name of an icon instead of its pixels, see java_geticon.m
        if ischar(value)
            name = 'icon';
        end
    case 'exponent'
        % Of the axis given by the last get(hAxes,'XAxis')
        if strcmp(obj.Type, 'axes') && isfield(obj.P, 'lastruler')
            obj.P.([obj.P.lastruler 'exponentvalue']) = value;
            SetChanged(obj, [obj.P.lastruler 'lim']);
            return;
        end
    case 'selectedobject'
        if ~isempty(value)
            bst_web_setprop(bst_web_handles(value), 'value', 1);
        end
        return;
    case 'parent'
        if isequal(value, obj.Parent)
            return;
        end
        objOld = bst_web_handles(obj.Parent);
        objNew = bst_web_handles(value);
        if isempty(objNew)
            error('BstWeb:InvalidHandle', 'Invalid parent.');
        end
        objOld.Children(objOld.Children == obj.H) = [];
        objNew.Children = [obj.H, objNew.Children];
        obj.Parent = value;
        SetChanged(obj, 'parent');
        return;
    case 'children'
        % Change the order
        obj.Children = [value(:)', setdiff(obj.Children, value(:)', 'stable')];
        SetChanged(obj, 'children');
        return;
    case 'type'
        error('BstWeb:ReadOnly', 'This property is read-only.');
    case 'units'
        if isfield(obj.P, 'position') && ~strcmp(value, obj.P.units)
            switch (obj.Type)
                case {'axes', 'uipanel', 'uibuttongroup', 'uicontrol', 'hgjavacomponent', 'legend'}
                    if isfield(obj.P, 'fontsize')
                        fontSize = obj.P.fontsize;
                    else
                        fontSize = 12;
                    end
                    obj.P.position = bst_web_units(obj.P.position, obj.P.units, value, bst_web_axes('ParentPixels', obj), fontSize);
                    SetChanged(obj, 'position');
                case 'text'
                    obj.P.position = bst_web_axes('TextUnits', obj, value);
                    SetChanged(obj, 'position');
            end
        end
    case 'fontunits'
        obj.P.fontsize = bst_web_getprop(obj, 'fontsize');
        if isfield(obj.P, 'fontsizemode')
            obj.P.fontsizemode = 'manual';
            SetChanged(obj, 'fontsizemode');
        end
        if strcmp(value, 'pixels') && strcmp(obj.P.fontunits, 'points')
            obj.P.fontsize = obj.P.fontsize * 96/72;
        elseif strcmp(value, 'points') && strcmp(obj.P.fontunits, 'pixels')
            obj.P.fontsize = obj.P.fontsize * 72/96;
        end
        SetChanged(obj, 'fontsize');
    case 'fontsize'
        if isfield(obj.P, 'fontsizemode')
            obj.P.fontsizemode = 'manual';
            SetChanged(obj, 'fontsizemode');
        end
end

switch (obj.Type)
    case 'uicontrol'
        % Group of buttons: unselect the others
        if strcmp(name, 'value') && any(strcmp(obj.P.style, {'togglebutton', 'radiobutton'})) && isequal(value, obj.P.max)
            objGroup = bst_web_handles(obj.Parent);
            if ~isempty(objGroup) && isfield(objGroup.P, 'selectedobject')
                objGroup.P.selectedobject = obj.H;
                for h = setdiff(objGroup.Children, obj.H)
                    objOther = bst_web_handles(h);
                    if strcmp(objOther.Type, 'uicontrol') && isequal(objOther.P.value, objOther.P.max)
                        objOther.P.value = objOther.P.min;
                        SetChanged(objOther, 'value');
                    end
                end
            end
        end
    case 'axes'
        switch (name)
            case {'xlim', 'ylim', 'zlim', 'clim', 'alim', 'xtick', 'ytick', 'ztick', 'xticklabel', 'yticklabel', 'zticklabel', ...
                  'cameraposition', 'cameratarget', 'cameraupvector', 'cameraviewangle', 'dataaspectratio', 'plotboxaspectratio'}
                if any(strcmp(name, {'xlim', 'ylim', 'zlim', 'clim'}))
                    value = double(value);
                    if (numel(value) ~= 2) || any(isnan(value)) || (value(2) <= value(1))
                        error('BstWeb:InvalidLimits', 'Value must be a 1x2 vector of numeric type in which the second element is larger than the first.');
                    end
                    % One side is automatic
                    if any(isinf(value)) && (name(1) ~= 'c')
                        lim = bst_web_axes('Limits', obj, name(1));
                        value(isinf(value)) = lim(isinf(value));
                    end
                    value = value(:)';
                elseif any(strcmp(name, {'xticklabel', 'yticklabel', 'zticklabel'}))
                    value = GetLabels(value);
                elseif strcmp(name(1:3), 'cam') || (any(strcmp(name, {'xtick', 'ytick', 'ztick'})) && ~isempty(value))
                    value = double(value(:)');
                end
                obj.P.([name 'mode']) = 'manual';
                SetChanged(obj, [name 'mode']);
            case {'xlimmode', 'ylimmode', 'zlimmode', 'climmode'}
                % Keep the current limits
                if strcmp(value, 'manual') && strcmp(obj.P.(name), 'auto')
                    obj.P.(name(1:end-4)) = bst_web_getprop(obj, name(1:end-4));
                    SetChanged(obj, name(1:end-4));
                end
            case 'visible'
                % The title and the labels are hidden with the axes
                for label = {'title', 'xlabel', 'ylabel', 'zlabel'}
                    if ~isempty(obj.P.(label{1})) && ishandle(obj.P.(label{1}))
                        set(obj.P.(label{1}), 'Visible', value);
                    end
                end
            case 'view'
                bst_web_axes('SetView', obj, value);
                return;
            case 'colororderindex'
                obj.P.nextseriesindex = value;
                return;
            case 'colororder'
                obj.P.colororder = value;
                UpdateLineColors(obj, obj.Children);
                return;
            case {'title', 'xlabel', 'ylabel', 'zlabel'}
                if ischar(value) || iscell(value)
                    set(bst_web_getprop(obj, name), 'String', value);
                    return;
                end
        end
    case 'figure'
        switch (name)
            case {'position', 'innerposition', 'outerposition'}
                % The size of the figures is decided by the browser
                if obj.IsSent
                    return;
                end
                name = 'position';
                if ~strcmp(obj.P.units, 'pixels')
                    value = bst_web_units(value, obj.P.units, 'pixels', bst_web_getprop(bst_web_handles(0), 'screensize'), 12);
                end
            case 'visible'
                % A figure is sent to the browser the first time that it is visible
                if strcmp(value, 'on') && strcmp(obj.P.visible, 'off')
                    bst_web_handles('Current', 'figure', obj.H);
                end
            case 'currentcharacter'
                obj.P.currentcharacter = value;
                return;
        end
    case 'root'
        obj.P.(name) = value;
        if strcmp(name, 'currentfigure')
            bst_web_handles('Current', 'figure', value);
        end
        return;
    case 'patch'
        if isfield(obj.P, 'binedges') && any(strcmp(name, {'data', 'numbins', 'binlimits', 'binwidth', 'binedges', 'normalization'}))
            obj.P.(name) = value;
            bst_web_histogram(obj, name);
            return;
        end
        switch (name)
            case {'xdata', 'ydata', 'zdata'}
                SetPatchData(obj, name, value);
                return;
            case 'cdata'
                name = 'facevertexcdata';
                if (ndims(value) == 2) && (size(value,1) == size(obj.P.faces,2)) && (numel(value) == size(obj.P.vertices,1))
                    value = value(:);
                end
        end
    case 'text'
        switch (name)
            case 'position'
                value = double(value(:)');
                if (length(value) == 2)
                    value(3) = 0;
                end
            case 'string'
                value = GetText(value);
        end
    case {'line', 'light'}
        if any(strcmp(name, {'xdata', 'ydata', 'zdata'}))
            value = value(:)';
        elseif strcmp(obj.Type, 'line') && strcmp(name, 'color')
            obj.P.colormode = 'manual';
        elseif strcmp(name, 'colormode')
            obj.P.colormode = value;
            UpdateLineColors(bst_web_handles(ancestor(obj.H, 'axes')), obj.H);
            return;
        end
    case 'uicontrol'
        if strcmp(name, 'string')
            value = GetText(value);
        end
end

% ===== SAVE =====
% Same value: nothing to send
if isfield(obj.P, name) && isequaln(obj.P.(name), value) && strcmp(class(obj.P.(name)), class(value))
    return;
end
obj.P.(name) = value;
if strcmp(obj.Type, 'patch')
    % Normals
    obj.Calc = [];
end
SetChanged(obj, name);
% Other axes with the same limits: see linkaxes.m
if strcmp(obj.Type, 'axes') && any(strcmp(name, {'xlim', 'ylim'})) && isappdata(obj.H, 'WebLink')
    sLink = getappdata(obj.H, 'WebLink');
    if ~isempty(sLink) && any(sLink.option == name(1))
        for h = sLink.handles(ishandle(sLink.handles))
            bst_web_setprop(bst_web_handles(h), name, value);
        end
    end
end
end


%% ===== SET CHANGED =====
function SetChanged(obj, name)
    if ~any(strcmp(name, obj.Changed))
        obj.Changed{end+1} = name;
    end
    if ~obj.IsDirty
        bst_web_handles('Dirty', obj);
    end
end



%% ===== COLORS =====
% The lines without their own color follow the list of colors of the axes
function UpdateLineColors(objAxes, handles)
    order = objAxes.P.colororder;
    for h = handles
        obj = bst_web_handles(h);
        if strcmp(obj.Type, 'hggroup')
            UpdateLineColors(objAxes, obj.Children);
        elseif strcmp(obj.Type, 'line') && strcmp(obj.P.colormode, 'auto') && ~isempty(order)
            color = order(mod(obj.P.seriesindex - 1, size(order, 1)) + 1, :);
            if ~isequal(color, obj.P.color)
                obj.P.color = color;
                SetChanged(obj, 'color');
            end
        end
    end
end

function value = GetColor(value)
    switch lower(value)
        case {'r', 'red'},      value = [1 0 0];
        case {'g', 'green'},    value = [0 1 0];
        case {'b', 'blue'},     value = [0 0 1];
        case {'c', 'cyan'},     value = [0 1 1];
        case {'m', 'magenta'},  value = [1 0 1];
        case {'y', 'yellow'},   value = [1 1 0];
        case {'k', 'black'},    value = [0 0 0];
        case {'w', 'white'},    value = [1 1 1];
        case 'factory',         value = [.94 .94 .94];
        otherwise
            if ~isempty(value) && (value(1) == '#') && (length(value) == 7)
                value = [hex2dec(value(2:3)), hex2dec(value(4:5)), hex2dec(value(6:7))] / 255;
            else
                value = lower(value);
            end
    end
end


%% ===== TEXTS =====
% Several lines: cell array
function value = GetText(value)
    if isnumeric(value)
        value = num2str(value);
    elseif isstring(value)
        value = cellstr(value);
        if isscalar(value)
            value = value{1};
        end
    end
    if ischar(value) && (size(value, 1) > 1)
        value = cellstr(value);
    end
end

function value = GetLabels(value)
    % Same as in MATLAB: a matrix of characters is not converted (Brainstorm computes the margins from these texts)
    if iscell(value) && isempty(value)
        value = {};
    elseif isempty(value)
        value = '';
    elseif isnumeric(value)
        value = char(cellfun(@(c)sprintf('%g', c), num2cell(value(:)), 'UniformOutput', 0));
    elseif ~ischar(value)
        value = cellstr(value);
        value = value(:);
    end
end


%% ===== PATCH: COORDINATES OF THE FACES =====
function SetPatchData(obj, name, value)
    iDim = find('xyz' == name(1));
    value = double(value);
    if isvector(value)
        value = value(:);
    end
    [nVert, nFaces] = size(value);
    vertices = obj.P.vertices;
    if (size(vertices, 1) ~= numel(value))
        vertices = zeros(numel(value), max(3, size(vertices, 2)));
        bst_web_setprop(obj, 'faces', reshape(1:numel(value), nVert, nFaces)');
    end
    vertices(:,iDim) = value(:);
    bst_web_setprop(obj, 'vertices', vertices);
end
