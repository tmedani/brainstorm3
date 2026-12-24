function value = bst_web_getprop(obj, name)
% BST_WEB_GETPROP: Value of one property of a graphics object, see get.m
%
% USAGE:  value = bst_web_getprop(obj, name) : name must be in lower case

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

% ===== PROPERTIES OF ALL THE OBJECTS =====
switch (name)
    case 'type'
        value = obj.Type;
        return;
    case 'parent'
        value = obj.Parent;
        return;
    case 'children'
        value = bst_web_visible(obj.Children)';
        return;
    case 'beingdeleted'
        value = 'off';
        if obj.IsDeleting
            value = 'on';
        end
        return;
end

% ===== COMPUTED PROPERTIES =====
switch (obj.Type)
    case 'axes'
        switch (name)
            case {'xlim', 'ylim', 'zlim'}
                if strcmp(obj.P.([name 'mode']), 'auto')
                    value = bst_web_axes('Limits', obj, name(1));
                    return;
                end
            case 'clim'
                if strcmp(obj.P.climmode, 'auto')
                    value = bst_web_axes('ColorLimits', obj);
                    return;
                end
            case {'xtick', 'ytick', 'ztick'}
                if strcmp(obj.P.([name 'mode']), 'auto')
                    value = bst_web_axes('Ticks', obj, name(1));
                    return;
                end
            case {'xticklabel', 'yticklabel', 'zticklabel'}
                if strcmp(obj.P.([name 'mode']), 'auto')
                    value = bst_web_axes('TickLabels', obj, name(1));
                    return;
                end
            case 'currentpoint'
                value = bst_web_axes('CurrentPoint', obj);
                return;
            case 'colororderindex'
                value = mod(obj.P.nextseriesindex - 1, size(obj.P.colororder, 1)) + 1;
                return;
            case {'xaxis', 'yaxis', 'zaxis'}
                % No separate object: Brainstorm uses it only for set(get(hAxes,'XAxis'), 'Exponent', 0), see bst_web_setprop.m
                obj.P.lastruler = name(1);
                value = obj.H;
                return;
            case {'cameraposition', 'cameratarget', 'cameraupvector', 'cameraviewangle', 'view'}
                sCamera = bst_web_axes('Camera', obj);
                value = sCamera.(strrep(name, 'camera', ''));
                return;
            case {'title', 'xlabel', 'ylabel', 'zlabel'}
                % Created when needed
                if isempty(obj.P.(name))
                    objText = bst_web_handles('New', 'text', obj.H);
                    objText.P = bst_web_defaults('text');
                    objText.P.handlevisibility = 'off';
                    objText.P.horizontalalignment = 'center';
                    objText.P.color = obj.P.xcolor;
                    if strcmp(name, 'title')
                        objText.P.fontweight = 'bold';
                    else
                        objText.P.visible = obj.P.visible;
                    end
                    objText.P.fontunits = obj.P.fontunits;
                    objText.Changed = {'color', 'fontunits', 'fontweight', 'horizontalalignment', 'visible'};
                    bst_web_setprop(obj, name, objText.H);
                end
                value = obj.P.(name);
                return;
            case 'fontsize'
                % Automatic: smaller texts in the small axes, sizes measured in MATLAB R2024a
                if strcmp(obj.P.fontsizemode, 'auto') && strcmp(obj.P.fontunits, 'points')
                    pos   = bst_web_axes('Pixels', obj);
                    ratio = [1/.775, 1/.815];
                    if isappdata(obj.H, 'WebOuterRatio')
                        ratio = getappdata(obj.H, 'WebOuterRatio');
                    end
                    outer = pos(3:4) .* ratio + 1e-6;
                    value = 8 + .5 * min(sum(outer(1) >= [131 179 228 276] / .775), sum(outer(2) >= [105 144 182 221] / .815));
                    return;
                end
            case 'tightinset'
                value = bst_web_axes('TightInset', obj);
                return;
            case 'colormap'
                if isempty(obj.P.colormap)
                    value = bst_web_getprop(bst_web_handles(ancestor(obj.H, 'figure')), 'colormap');
                    return;
                end
        end
    case 'figure'
        switch (name)
            case 'currentaxes'
                value = obj.P.currentaxes;
                if isempty(value) || isempty(bst_web_handles(value))
                    value = [];
                    for h = obj.Children
                        objChild = bst_web_handles(h);
                        if strcmp(objChild.Type, 'axes') && strcmp(objChild.P.handlevisibility, 'on')
                            value = h;
                            break;
                        end
                    end
                end
                return;
            case {'innerposition', 'outerposition'}
                name = 'position';
            case 'number'
                value = obj.H;
                return;
        end
        if strcmp(name, 'position') && ~strcmp(obj.P.units, 'pixels')
            value = bst_web_units(obj.P.position, 'pixels', obj.P.units, bst_web_getprop(bst_web_handles(0), 'screensize'), 12);
            return;
        end
    case 'text'
        if strcmp(name, 'extent')
            value = bst_web_axes('TextExtent', obj);
            return;
        % Title and labels: 10 % larger than the texts of the axes
        elseif strcmp(name, 'fontsize') && strcmp(obj.P.fontsizemode, 'auto') && ~isempty(obj.Parent)
            objAxes = bst_web_handles(obj.Parent);
            if ~isempty(objAxes) && strcmp(objAxes.Type, 'axes') && any(cellfun(@(c)isequal(objAxes.P.(c), obj.H), {'title', 'xlabel', 'ylabel', 'zlabel'}))
                value = 1.1 * bst_web_getprop(objAxes, 'fontsize');
                return;
            end
        end
    case 'uicontrol'
        if strcmp(name, 'extent')
            nChar = max([1, cellfun(@length, cellstr(char(obj.P.string)))']);
            value = [0, 0, nChar * obj.P.fontsize * .75 + 4, obj.P.fontsize * 1.8];
            return;
        end
    case 'line'
        % The transparency is not returned
        if strcmp(name, 'color') && (numel(obj.P.color) == 4)
            value = obj.P.color(1:3);
            return;
        end
    case 'patch'
        switch (name)
            case {'xdata', 'ydata', 'zdata'}
                iDim = find('xyz' == name(1));
                value = [];
                if (iDim <= size(obj.P.vertices, 2))
                    faces  = double(obj.P.faces');
                    value  = nan(size(faces));
                    isOk   = ~isnan(faces);
                    coord  = obj.P.vertices(:,iDim);
                    value(isOk) = coord(faces(isOk));
                end
                return;
            case 'cdata'
                value = obj.P.facevertexcdata;
                return;
            case 'vertexnormals'
                value = obj.P.vertexnormals;
                if isempty(value)
                    if ~isfield(obj.Calc, 'normals') || isempty(obj.Calc.normals)
                        obj.Calc.normals = GetNormals(double(obj.P.vertices), double(obj.P.faces));
                    end
                    value = obj.Calc.normals;
                end
                return;
        end
end

% ===== STORED PROPERTIES =====
if isfield(obj.P, name)
    value = obj.P.(name);
else
    name = bst_web_name(obj.P, name);
    if isfield(obj.P, name)
        value = bst_web_getprop(obj, name);
    elseif ismember(name, {'type', 'parent', 'children'})
        value = bst_web_getprop(obj, name);
    elseif strcmpi(name, 'javapeer') && strcmp(obj.Type, 'uicontrol')
        value = bst_web_peer(obj.H);
    elseif (obj.H == 0)
        value = builtin('get', 0, name);
    else
        error('BstWeb:UnknownProperty', 'Unknown property "%s" (%s).', name, obj.Type);
    end
end
end


%% ===== NORMALS OF THE VERTICES =====
% Same values as MATLAB: opposite of the sum of the unit normals of the faces
function normals = GetNormals(V, F)
    normals = [];
    if (size(V,2) ~= 3) || (size(F,2) ~= 3) || isempty(F)
        return;
    end
    n = cross(V(F(:,2),:) - V(F(:,1),:), V(F(:,3),:) - V(F(:,1),:), 2);
    n = bsxfun(@rdivide, n, max(sqrt(sum(n.^2, 2)), realmin));
    normals = zeros(size(V));
    for i = 1:3
        normals(:,i) = -accumarray(F(:), repmat(n(:,i), 3, 1), [size(V,1), 1]);
    end
    normals = single(normals);
end
