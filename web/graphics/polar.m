function h = polar(varargin)
% POLAR: Plot in polar coordinates in a figure of the web interface, as in MATLAB
%
% USAGE:  h = polar(theta, rho)
%         h = polar(theta, rho, style)
%         h = polar(hAxes, ...)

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
if isscalar(args{1}) && (length(args) > 2) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
else
    hAxes = gca();
end
theta = double(args{1}(:)');
rho   = double(args{2}(:)');
style = '-';
if (length(args) > 2)
    style = args{3};
end
isHold = strcmp(get(hAxes, 'NextPlot'), 'add');
newplot(hAxes);
if ~isHold
    DrawGrid(hAxes, max(abs(rho(isfinite(rho)))));
end
% plot(): the axes are ready
set(hAxes, 'NextPlot', 'add');
set(hAxes, 'ColorOrderIndex', 1);
h = plot(hAxes, rho .* cos(theta), rho .* sin(theta), style);
if ~isHold
    set(hAxes, 'NextPlot', 'replace');
end
end


%% ===== CIRCLES AND ANGLES =====
function DrawGrid(hAxes, maxRho)
    if isempty(maxRho) || (maxRho == 0)
        maxRho = 1;
    end
    % Same steps as for the axes of a normal plot, 5 circles maximum
    step  = 10 ^ floor(log10(maxRho));
    steps = step * [.1 .2 .5 1 2 5];
    step  = steps(find(ceil(maxRho ./ steps - 1e-9) <= 5, 1));
    rMax  = step * ceil(maxRho / step - 1e-9);
    % Same colors and width as in MATLAB
    grid  = {'LineStyle', '-', 'LineWidth', 1, 'Color', [.851 .851 .851], 'HandleVisibility', 'off'};
    font  = {'FontSize', get(hAxes, 'FontSize'), 'Color', [0 0 0]};
    a     = linspace(0, 2*pi, 101);
    % Background
    colorAxes = get(hAxes, 'Color');
    if ischar(colorAxes)
        colorAxes = 'none';
    end
    patch('Parent', hAxes, 'XData', rMax * cos(a), 'YData', rMax * sin(a), 'FaceColor', colorAxes, 'EdgeColor', [.1294 .1294 .1294], 'HandleVisibility', 'off');
    % Circles, with the values between the angles 60 and 90
    for r = step : step : rMax * (1 + 1e-9)
        line(r * cos(a), r * sin(a), 'Parent', hAxes, grid{:});
        text((r + step/20) * cosd(82), (r + step/20) * sind(82), ['  ' num2str(r)], 'Parent', hAxes, 'VerticalAlignment', 'bottom', 'HandleVisibility', 'off', font{:});
    end
    % Angles
    for angle = 30:30:180
        p = rMax * [cosd(angle), sind(angle)];
        line([-1 1] * p(1), [-1 1] * p(2), 'Parent', hAxes, grid{:});
        text(1.1 * p(1), 1.1 * p(2), num2str(angle), 'Parent', hAxes, 'HorizontalAlignment', 'center', 'HandleVisibility', 'off', font{:});
        text(-1.1 * p(1), -1.1 * p(2), num2str(mod(angle + 180, 360)), 'Parent', hAxes, 'HorizontalAlignment', 'center', 'HandleVisibility', 'off', font{:});
    end
    set(hAxes, 'XLim', [-1 1] * rMax, 'YLim', [-1.15 1.15] * rMax, 'DataAspectRatio', [1 1 1], 'Visible', 'off');
    set([get(hAxes, 'Title'), get(hAxes, 'XLabel'), get(hAxes, 'YLabel')], 'Visible', 'on');
end
