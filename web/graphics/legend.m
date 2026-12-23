function varargout = legend(varargin)
% LEGEND: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

args  = varargin;
hAxes = [];
plots = [];
if ~isempty(args) && isnumeric(args{1})
    h = args{1}(:);
    args(1) = [];
    h = h(ishandle(h));
    if ~isempty(h) && strcmp(get(h(1), 'Type'), 'axes')
        hAxes = h(1);
    elseif ~isempty(h) && strcmp(get(h(1), 'Type'), 'figure')
        hAxes = get(h(1), 'CurrentAxes');
    elseif ~isempty(h)
        plots = h;
        hAxes = ancestor(h(1), 'axes');
    end
end
if isempty(hAxes)
    hAxes = gca();
end
hLegend = get(hAxes, 'Legend');
if ~isempty(hLegend) && ~ishandle(hLegend)
    hLegend = [];
end
% legend('off'), legend('boxoff')...
if (length(args) == 1) && ischar(args{1}) && ismember(lower(args{1}), {'off', 'hide', 'show', 'boxoff', 'boxon', 'toggle'})
    if ~isempty(hLegend)
        switch lower(args{1})
            case 'off'
                delete(hLegend);
                set(hAxes, 'Legend', []);
            case 'hide',    set(hLegend, 'Visible', 'off');
            case 'show',    set(hLegend, 'Visible', 'on');
            case 'boxoff',  set(hLegend, 'Box', 'off');
            case 'boxon',   set(hLegend, 'Box', 'on');
        end
    end
    return;
end
% Names of the lines
str = {};
if ~isempty(args) && (iscell(args{1}) || isstring(args{1}))
    str = cellstr(args{1});
    args(1) = [];
else
    props = {'Location', 'Orientation', 'Interpreter', 'Position', 'Units', 'FontSize', 'FontUnits', 'TextColor', 'Color', 'EdgeColor', 'Box', 'Tag', 'AutoUpdate', 'Parent', 'FontWeight', 'FontName', 'NumColumns', 'LineWidth'};
    while ~isempty(args) && ischar(args{1}) && ~any(strcmpi(args{1}, props))
        str{end+1} = args{1}; %#ok<AGROW>
        args(1) = [];
    end
end
if isempty(plots)
    plots = findobj(hAxes, 'Type', 'line', '-or', 'Type', 'patch', '-or', 'Type', 'hggroup');
    plots = plots(end:-1:1);
end
if isempty(str)
    str = get(plots, 'DisplayName');
    if ischar(str)
        str = {str};
    end
end
n = min(numel(plots), numel(str));
if isempty(hLegend)
    hLegend = bst_web_create('legend', {'Tag', 'legend'}, get(hAxes, 'Parent'));
    setappdata(hLegend, 'WebAxes', hAxes);
    set(hAxes, 'Legend', hLegend);
end
set(hLegend, 'String', reshape(str(1:n), 1, []), 'PlotChildren', reshape(plots(1:n), 1, []), args{:});
if (nargout >= 1)
    varargout{1} = hLegend;
end
