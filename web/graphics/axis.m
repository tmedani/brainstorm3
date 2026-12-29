function varargout = axis(varargin)
% AXIS: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
if (nargin >= 1) && isnumeric(varargin{1}) && all(varargin{1}(:) > 1e5) && all(ishandle(varargin{1}(:)))
    h = varargin{1};
    varargin(1) = [];
end
if isempty(h)
    h = gca();
end
if isempty(varargin)
    varargout{1} = [get(h, 'XLim'), get(h, 'YLim')];
    if bst_web_axes('Is3D', bst_web_handles(h))
        varargout{1} = [varargout{1}, get(h, 'ZLim')];
    end
    return;
end
for iAxes = 1:numel(h)
    hAxes = h(iAxes);
    obj   = bst_web_handles(hAxes);
    for i = 1:length(varargin)
        if isnumeric(varargin{i})
            lim = varargin{i};
            set(hAxes, 'XLim', lim(1:2), 'YLim', lim(3:4));
            if (length(lim) >= 6)
                set(hAxes, 'ZLim', lim(5:6));
            end
            continue;
        end
        switch lower(varargin{i})
            case {'on', 'off'}
                set(hAxes, 'Visible', lower(varargin{i}));
                % Same as MATLAB: the title stays visible. A title that does not exist yet is visible when it is created:
                % get(hAxes,'Title') would create one text object for each axes
                if ~isempty(obj.P.title)
                    set(obj.P.title, 'Visible', 'on');
                end
            case 'xy'
                set(hAxes, 'YDir', 'normal');
            case 'ij'
                set(hAxes, 'YDir', 'reverse');
            case {'auto', 'normal'}
                set(hAxes, 'XLimMode', 'auto', 'YLimMode', 'auto', 'ZLimMode', 'auto');
                if strcmpi(varargin{i}, 'normal')
                    set(hAxes, 'DataAspectRatio', [1 1 1], 'DataAspectRatioMode', 'auto', 'PlotBoxAspectRatioMode', 'auto');
                end
            case 'manual'
                set(hAxes, 'XLimMode', 'manual', 'YLimMode', 'manual', 'ZLimMode', 'manual');
            case {'tight', 'image'}
                % Exact limits of the data
                for dim = 'xyz'
                    % Nothing in the axes yet: the limits stay automatic
                    if isempty(obj.Children)
                        break;
                    end
                    lim = bst_web_axes('DataLimits', obj, dim);
                    if (lim(2) > lim(1))
                        set(hAxes, [dim 'Lim'], lim);
                    end
                end
                if strcmpi(varargin{i}, 'image')
                    set(hAxes, 'DataAspectRatio', [1 1 1], 'PlotBoxAspectRatioMode', 'auto');
                end
            case 'equal'
                % Same as in the function of MATLAB: the box has the shape of the axes
                box = bst_web_axes('Pixels', obj);
                size0 = [diff(get(hAxes, 'XLim')), diff(get(hAxes, 'YLim')), diff(get(hAxes, 'ZLim'))];
                ratio = [box(3:4), size0(3) * min(box(3:4)) / min(size0(1:2))];
                set(hAxes, 'DataAspectRatio', [1 1 1], 'PlotBoxAspectRatio', ratio / min(ratio));
            case 'vis3d'
                set(hAxes, 'DataAspectRatio', get(hAxes, 'DataAspectRatio'), 'PlotBoxAspectRatio', get(hAxes, 'PlotBoxAspectRatio'), 'CameraViewAngle', get(hAxes, 'CameraViewAngle'));
            case {'square', 'fill'}
            otherwise
                error('BstWeb:NotAvailable', ['axis ' varargin{i} ' is not available in the browser yet.']);
        end
    end
end
