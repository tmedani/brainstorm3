function test_components()
% TEST_COMPONENTS: Lists, buttons, arrows, pictures and database explorer of the web interface.
%
% Brainstorm must be started without Java, see test_sync.m. No browser. Nothing is changed in the database.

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


% ===== LISTS: THE SELECTION STAYS ON THE SAME ELEMENTS =====
model = javax.swing.DefaultListModel();
jList = javax.swing.JList(model);
for name = {'a', 'b', 'c', 'd'}
    model.addElement(name{1});
end
jList.setSelectedIndices([1 3]);
model.remove(0);
Check(isequal(jList.getSelectedIndices(), [0; 2]), 'element removed before the selection');
model.remove(0);
Check(isequal(jList.getSelectedIndices(), 1) && strcmp(jList.getSelectedValue(), 'd'), 'selected element removed: the next one is not selected');
model.add(0, 'new');
Check(strcmp(jList.getSelectedValue(), 'd'), 'element added before the selection');
model.removeAllElements();
Check(jList.isSelectionEmpty() && (jList.getSelectedIndex() == -1), 'empty list');

% ===== LIST WITH A TEXT WRITTEN BY THE USER: same events as in Java =====
jCombo = javax.swing.JComboBox({'S1', 'S2'});
jCombo.setEditable(true);
nState = 0;
value  = '';
java_setcb(jCombo, 'ActionPerformedCallback', @(h,ev)SetValue(char(ev.getSource().getSelectedItem())), 'ItemStateChangedCallback', @(h,ev)CountState());
Select('New name');
Check(strcmp(value, 'New name') && (nState == 1) && (jCombo.getSelectedIndex() == -1), 'text that is not in the list');
Select('New name');
Check(nState == 1, 'the same text again');
Select('S2');
Check(strcmp(value, 'S2') && (nState == 2) && (jCombo.getSelectedIndex() == 1), 'text of the list');
Select('');
Check(isempty(value) && (nState == 3) && (jCombo.getSelectedIndex() == -1) && isempty(jCombo.getSelectedItem()), 'empty text');
jCombo.setEditable(false);
Select('S1');
Select('Other');
Check(strcmp(value, 'S1'), 'list that is not editable');

% ===== QUESTION WITH TEXT AND CONTROLS: gui_select_condition.m =====
message = javaArray('java.lang.Object', 2);
message(1) = java.lang.String('Select a condition');
message(2) = jCombo;
jOption = javax.swing.JOptionPane(message);
jDialog = jOption.createDialog([], 'Title');
Check(isa(jDialog, 'javax.swing.JDialog'), 'question with text and controls');
jDialog.dispose();

% ===== BUTTONS: CLICK FROM THE CODE =====
jCheck = javax.swing.JCheckBox('Option');
jCheck.doClick();
Check(jCheck.isSelected(), 'check box selected');
jCheck.doClick();
Check(~jCheck.isSelected(), 'check box unselected');
jCheck.setEnabled(false);
jCheck.doClick();
Check(~jCheck.isSelected(), 'disabled check box');
group  = javax.swing.ButtonGroup();
jRadio = {javax.swing.JRadioButton('1'), javax.swing.JRadioButton('2')};
group.add(jRadio{1});
group.add(jRadio{2});
jRadio{1}.setSelected(true);
jRadio{2}.doClick();
Check(~jRadio{1}.isSelected() && jRadio{2}.isSelected(), 'group of buttons');
jRadio{2}.doClick();
Check(jRadio{2}.isSelected(), 'the selected button of a group stays selected');

% ===== ARROWS =====
hFig = figure('Visible', 'off');
hAxes = axes('Parent', hFig);
[x, y, z] = deal((1:3)', zeros(3,1), zeros(3,1));
h = quiver3(x, y, z, y, x, z, 2, 'c', 'Parent', hAxes);
Check(isequal(get(h, 'Color'), [0 1 1]), 'color of the arrows');
h = quiver3(x, y, z, y, x, z, 0, '--r', 'LineWidth', 2, 'Parent', hAxes);
Check(isequal(get(h, 'Color'), [1 0 0]) && strcmp(get(h, 'LineStyle'), '--') && (get(h, 'LineWidth') == 2), 'style of the arrows');
h = quiver3(x, y, z, y, x, z, 'Color', [0 .5 0], 'Parent', hAxes);
Check(isequal(get(h, 'Color'), [0 .5 0]), 'properties of the arrows');

% ===== MARKS OF THE AXES: values measured in MATLAB R2024a =====
hFig2 = figure('Visible', 'off', 'Position', [100 100 800 600]);
hAxes = axes('Parent', hFig2);
% Limits, exponent, first label, last label
marks = {[0 1e-12], -12, '0', '1';  [-5e-7 5e-7], -7, '-5', '5';  [9e-6 1.02e-5], -6, '9', '10.2';  [0 .0006], -4, '0', '6';  [-.001 .001], -3, '-1', '1'; ...
         [0 .01], 0, '0', '0.01';  [0 .5], 0, '0', '0.5';  [-1000 1000], 0, '-1000', '1000';  [0 12000], 0, '0', '12000';  [-10000 10000], 4, '-1', '1'; ...
         [0 100000], 4, '0', '10';  [0 600000], 5, '0', '6';  [-1e6 1e6], 6, '-1', '1'};
for i = 1:size(marks, 1)
    set(hAxes, 'YLim', marks{i,1});
    labels = get(hAxes, 'YTickLabel');
    Check(isequal(bst_web_axes('Exponent', bst_web_handles(hAxes), 'y'), marks{i,2}) && strcmp(labels{1}, marks{i,3}) && strcmp(labels{end}, marks{i,4}), ['marks between ' mat2str(marks{i,1})]);
end
set(hAxes, 'YLim', [-1 1] * 3e-6);
Check(~any(strcmp(get(hAxes, 'YTickLabel'), '-0')), 'zero without sign');
marks = {[.5 3], '0.5', '3', 6;  [1 1000], '10^{0}', '10^{3}', 4;  [1e-30 1e-10], '10^{-30}', '10^{-10}', 11;  [20 300], '10^{2}', '10^{2}', 1;  [1 1e12], '10^{0}', '10^{12}', 7};
for i = 1:size(marks, 1)
    set(hAxes, 'YScale', 'log', 'YLim', marks{i,1});
    labels = get(hAxes, 'YTickLabel');
    Check((length(labels) == marks{i,4}) && strcmp(labels{1}, marks{i,2}) && strcmp(labels{end}, marks{i,3}), ['logarithmic marks between ' mat2str(marks{i,1})]);
end
set(hAxes, 'YScale', 'linear');
% Limits of a histogram: 5 % on each side, also with a curve inside
h = histogram(hAxes, [-3 -2 -2 1 5 9 9 10], 5, 'BinLimits', [-4 10]);
Check(max(abs(get(hAxes, 'XLim') - [-4.7 10.7])) < 1e-6, 'limits of a histogram');
hold(hAxes, 'on');
plot(hAxes, [-4.7 10.7], [0 1]);
Check(max(abs(get(hAxes, 'XLim') - [-4.7 10.7])) < 1e-6, 'limits of a histogram with a curve');
delete(hFig2);

% ===== MOUSE MODES: used by SPM =====
hFig2 = figure('Visible', 'off');
pan(hFig2, 'off');
rotate3d(hFig2, 'off');
hMode = datacursormode(hFig2);
set(hMode, 'UpdateFcn', @(varargin)'text');
Check(isempty(hMode.getCursorInfo()) && strcmp(hMode.Enable, 'off'), 'mouse modes');
rotate3d(hFig2, 'on');
hMode = rotate3d(hFig2);
Check(strcmp(hMode.Enable, 'on') && isequal(hMode.FigureHandle, hFig2), 'state of a mouse mode');
delete(hFig2);

% ===== CIRCULAR HISTOGRAM: phase locking of the spikes =====
hFig2 = figure('Visible', 'off');
Check(~ishold(), 'hold: figure without axes');
hAxes = axes('Parent', hFig2, 'Tag', 'Phase');
Check(~ishold(), 'hold off');
hold(hAxes, 'on');
Check(ishold() && ishold(hAxes), 'hold on');
hold(hAxes, 'off');
Check(~ishold(hAxes), 'hold off again');
hPlot = circ_plot([.1 .2 .3 1 1.2 3]', 'hist', [], 8, true, true, 'linewidth', 2, 'color', 'r', 'Parent', hAxes);
Check(strcmp(get(hPlot, 'Type'), 'line') && strcmp(get(hAxes, 'Tag'), 'Phase') && (length(findall(hAxes, 'Type', 'text')) >= 12), 'circular histogram');
delete(hFig2);

% ===== COLOR BAR =====
hFig2 = figure('Visible', 'off');
hAxes = axes('Parent', hFig2, 'Position', [.1 .2 .55 .55], 'CLim', [-3 3]);
h = colorbar(hAxes, 'manual', 'Position', [.85 .2 .05 .55]);
ylabel(h, 'Power');
Check(isequal(get(h, 'YLim'), [-3 3]) && isequal(get(hFig2, 'CurrentAxes'), hAxes) && (get(h, 'Position') * [1;0;0;0] == .85), 'color bar');
delete(hFig2);

% ===== FIBERS: new colors =====
hFig2 = figure('Visible', 'off');
axes('Parent', hFig2);
[tmp, hFib] = figure_3d('PlotFibers', hFig2, rand(3, 10, 3), [1 0 0; 0 1 0; 0 0 1]); %#ok<ASGLU>
hFib = figure_3d('ColorFibers', hFib, [1 1 0]);
Check(isequal(get(hFib(2), 'CData'), repmat(cat(3, 1, 1, 0), 2, 10)), 'color of the fibers');
hFib = figure_3d('ColorFibers', hFib, [1 0 0; 0 1 0; 0 0 1]);
Check(isequal(get(hFib(3), 'CData'), repmat(cat(3, 0, 0, 1), 2, 10)), 'one color for each fiber');
delete(hFig2);

% ===== MARKS, LIMITS, BARS: values measured in MATLAB R2024a =====
hFig2 = figure('Visible', 'off');
hAxes = axes('Units', 'pixels', 'Position', [100 100 300 300]);
% Dimension, size of the axes, limits, distance between the marks
marks = {'x', 756, [0 200], 20;  'x', 663, [1 60], 5;  'x', 663, [0 6], 1;  'x', 434, [0 6], 1;  'x', 200, [0 6], 2;  'x', 663, [0 1], .1;  'x', 434, [0 1], .2;  'x', 900, [0 1.5], .5; ...
    'x', 663, [0 2.2], .5;  'x', 663, [0 2.1], .2;  'x', 663, [0 5.5], .5;  'x', 663, [-.2 .998], .2;  'x', 756, [-17.3 12.9], 5;  'x', 663, [1000 1010], 1;  'x', 300, [0 250], 50;  ...
    'y', 434, [0 200], 20;  'y', 300, [0 200], 50;  'y', 200, [0 200], 50;  'y', 486, [-1 1], .2;  'y', 200, [-1 1], .5;  'y', 434, [-200 -20], 20;  'y', 120, [0 9.7], 2;  'y', 434, [0 3], .5;  'y', 434, [.3 .9], .1};
for i = 1:size(marks, 1)
    [dim, nPixels, lim, step] = marks{i,:};
    set(hAxes, 'Position', [100, 100, 300 + (nPixels - 300) * [dim == 'x', dim == 'y']], 'XLim', [0 1], 'YLim', [0 1]);
    set(hAxes, [dim 'Lim'], lim);
    Check(abs(min(diff(get(hAxes, [dim 'Tick']))) - step) < 1e-9 * step, sprintf('marks: %s %d %s', dim, nPixels, mat2str(lim)));
end
% Automatic limits: on the next mark, if it is not too far
limits = {434, [-5.1 5.1], [-6 6];  200, [-5.1 5.1], [-5.1 5.1];  300, [0 3.3], [0 4];  600, [0 3.3], [0 3.5];  600, [-.66 .66], [-.8 .8];  600, [0 257], [0 300];  600, [1.5 47], [0 50];  200, [1.5 47], [0 47];  200, [0 63], [0 63]; ...
    600, [0 63], [0 70];  200, [-123 877], [-123 1000];  600, [-123 877], [-200 1000]};
for i = 1:size(limits, 1)
    cla(hAxes);
    set(hAxes, 'Position', [100 100 limits{i,1} 300], 'XLimMode', 'auto', 'YLimMode', 'auto');
    line(limits{i,2}, [0 1], 'Parent', hAxes);
    Check(max(abs(get(hAxes, 'XLim') - limits{i,3})) < 1e-9, sprintf('limits: %d %s', limits{i,1:2}));
end
cla(hAxes);
hBar = bar(hAxes, 1:5, [1 4 2 5 3]);
Check(max(abs(get(hAxes, 'XLim') - [-.2 6.2])) < 1e-9 && isequal(get(hAxes, 'XTick'), 1:5) && isequal(get(hBar, 'EdgeColor'), [0 0 0]), 'bars');
delete(hFig2);
hFig2 = figure('Visible', 'off');
hBar  = bar((1:257) + .5, rand(1, 257));
hold on;
plot([0 257], [0 1]);
Check(max(abs(get(gca, 'XLim') - [0 258.7])) < 1e-9 && strcmp(get(hBar, 'EdgeColor'), 'none'), 'many bars and a line');
clf(hFig2);
subplot(3, 3, 1); pos1 = get(gca, 'Position');
subplot(2, 2, 2); pos2 = get(gca, 'Position');
Check(max(abs([pos1 - [.13 .7093 .2134 .2157], pos2 - [.5703 .5838 .3347 .3412]])) < 1e-4, 'position of the subplots');
clf(hFig2);
% Zoom out: the limits do not go beyond the first ones and the data. First zoom, other limits, second zoom, result in MATLAB
zooms = {1.5, [0 8], .6, [0 10], [0 10.5];  .5, [], 1, [0 10], [0 10.5];  2, [5 10], .7, [3.9286 10], [3.9286 10.5];  2, [6 13], .5, [2.5 16.5], [2.5 16.5]};
for i = 1:2 * size(zooms, 1)
    clf(hFig2);
    isImage = (i > size(zooms, 1));
    [factor1, lim, factor2, res1, res2] = zooms{i - isImage * size(zooms, 1), :};
    hAxes = axes('Parent', hFig2);
    if isImage
        imagesc(rand(5, 10), 'Parent', hAxes);
        res1 = res2;
    else
        line([0 10], [0 1], 'Parent', hAxes);
    end
    set(hAxes, 'XLim', [0 10], 'YLim', [0 1]);
    hZoom = zoom(hFig2);
    hZoom.Motion = 'horizontal';
    zoom(hAxes, factor1);
    if ~isempty(lim)
        set(hAxes, 'XLim', lim);
    end
    zoom(hAxes, factor2);
    Check(max(abs(get(hAxes, 'XLim') - res1)) < 1e-3 && isequal(get(hAxes, 'YLim'), [0 1]), sprintf('zoom out: case %d', i));
end
rmappdata(hFig2, 'WebZoom');
clf(hFig2);
% Rotation of the camera: direction and vertical direction in MATLAB, from the top, from an oblique view
turns = {[0 90], {18 0}, [0 0 1], [-.3090 .9511 0];  [0 90], {18 7 'camera'}, [.3067 .1219 .9440], [-.0377 .9925 -.1159];  [30 20], {18 0}, [.6983 -.6288 .3420], [-.2542 .2289 .9397];  [30 20], {18 7 'camera'}, [.6883 -.5787 .4374], [-.2568 .3695 .8930]; ...
    [30 20], {18 0 'data' 'x'}, [.4698 -.8797 .0738], [-.1710 -.0087 .9852];  [180 0], {-18 -7 'camera'}, [.3067 .9440 -.1219], [.0377 .1159 .9925]};
hAxes = axes('Parent', hFig2);
plot3(hAxes, [0 1 2], [0 1 3], [0 2 1]);
axis(hAxes, 'equal');
axis(hAxes, 'vis3d');
for i = 1:size(turns, 1)
    view(hAxes, turns{i,1});
    camorbit(hAxes, turns{i,2}{:});
    pos = get(hAxes, 'CameraPosition') - get(hAxes, 'CameraTarget');
    pos = pos / norm(pos);
    up  = get(hAxes, 'CameraUpVector');
    up  = up - dot(up, pos) * pos;
    Check(max(abs([pos, up / norm(up)] - [turns{i,3:4}])) < 1e-3, sprintf('camorbit: case %d', i));
end
clf(hFig2);
% Texts of the marks: the function "get" returns the same form as MATLAB
hAxes  = axes('Parent', hFig2, 'XLim', [0 5]);
labels = {[], '';  {}, {};  '', '';  ['ab ';'c  '], ['ab ';'c  '];  'x|yy|z', 'x|yy|z';  {'a','b'}, {'a';'b'};  [1 2.5 3], ['1  ';'2.5';'3  '];  {'a',''}, {'a';''};  'abc', 'abc'};
for i = 1:size(labels, 1)
    set(hAxes, 'XTickLabel', labels{i,1});
    Check(isequal(get(hAxes, 'XTickLabel'), labels{i,2}) && strcmp(class(get(hAxes, 'XTickLabel')), class(labels{i,2})), sprintf('texts of the marks: case %d', i));
end
set(hAxes, 'XTick', (1:4)');
Check(isequal(get(hAxes, 'XTick'), 1:4), 'marks in a column');
set(hAxes, 'XTickLabel', 'x|yy|z');
Check(isequal(bst_web_axes('TickLabelList', bst_web_handles(hAxes), 'x'), {'x';'yy';'z'}), 'texts of the marks for the page');
clf(hFig2);
% Automatic marks: limits, height of the axes in pixels, distance between the marks in MATLAB
marks = {[-11.19 11.19], 360, 2;  [2.6377 4.8536], 300, .2;  [-1.0651 1.0651], 360, .2;  [.5574 1.6515], 420, .1;  [-7.523 7.523], 180, 2;  [-4.919 4.919], 240, 1;  [14.5169 23.5928], 240, 1};
for i = 1:size(marks, 1)
    hAxes = axes('Parent', hFig2, 'Units', 'pixels', 'Position', [100 20 300 marks{i,2}], 'FontUnits', 'points', 'FontSize', 9, 'YLim', marks{i,1});
    step  = diff(get(hAxes, 'YTick'));
    Check(abs(step(1) - marks{i,3}) < 1e-9, sprintf('distance between the marks: %g instead of %g', step(1), marks{i,3}));
end
clf(hFig2);
% The transparency of a line is not returned with its color
hLine = line([0 1], [0 1], 'Color', [.5 .5 .5 .2], 'Parent', axes('Parent', hFig2));
Check(isequal(get(hLine, 'Color'), [.5 .5 .5]), 'color of a transparent line');
clf(hFig2);
% Tabs of a figure: constant height of the titles, the tab uses all the place under them
hFigTab = figure('Position', [100 100 640 480]);
hTabs = uitabgroup(hFigTab);
hTab1 = uitab(hTabs, 'Title', 'First tab');
hTab2 = uitab(hTabs, 'Title', 'Partial directed coherence');
for sizeFig = [640 1000; 480 800]
    bst_web_draw('Event', struct('id', hFigTab, 'type', 'resize', 'width', sizeFig(1), 'height', sizeFig(2)));
    pos  = getpixelposition(hTab2);
    posB = cell2mat(get(findobj(hFigTab, 'Style', 'togglebutton'), 'Position'));
    Check(isequal(pos, [3, 3, sizeFig(1)-4, sizeFig(2)-28]), sprintf('position of a tab: %s', mat2str(pos)));
    Check(all(posB(:,4) == 24) && all(posB(:,2) + posB(:,4) <= sizeFig(2) + 1) && (min(posB(:,2)) >= pos(2) + pos(4)) && (max(posB(:,1) + posB(:,3)) <= 400), 'titles of the tabs');
end
delete(hFigTab);
% The browser confirms the size of a new figure: ResizeFcn is always called once, also when the size was already set
hFigSize = figure('Position', [100 100 560 420], 'Visible', 'off', 'ResizeFcn', @(h,ev)setappdata(h, 'n', [getappdata(h, 'n'), 1]));
set(hFigSize, 'Position', [100 100 640 480], 'Visible', 'on');
p = struct('id', hFigSize, 'type', 'resize', 'width', 640, 'height', 480);
bst_web_draw('Event', p);
Check(length(getappdata(hFigSize, 'n')) == 1, 'ResizeFcn is called when the figure is displayed');
bst_web_draw('Event', p);
Check(length(getappdata(hFigSize, 'n')) == 1, 'ResizeFcn is not called again for the same size');
p.width = 700;
bst_web_draw('Event', p);
Check(length(getappdata(hFigSize, 'n')) == 2, 'ResizeFcn is called for a new size');
delete(hFigSize);
% Properties of the axes after a plot function, only when the axes are new or replaced: values in MATLAB
% Function, {frame, layer, view, grid, limits} for the axes to replace, and with "hold on"
plots = {@(a)plot(a, 1:3),              {'on',  'bottom', [0 90], 'off', 'auto'},      [0 90]; ...
         @(a)plot(1:3, 'Parent', a),    {'on',  'bottom', [0 90], 'off', 'auto'},      [0 90]; ...
         @(a)bar(a, 1:3),               {'on',  'bottom', [0 90], 'off', 'auto'},      [0 90]; ...
         @(a)histogram(a, 1:9),         {'on',  'bottom', [0 90], 'off', 'auto'},      [0 90]; ...
         @(a)area(a, 1:3),              {'on',  'bottom', [0 90], 'off', 'auto'},      [0 90]; ...
         @(a)fill(a, [0 1 1], [0 0 1], 'r'), {'on', 'bottom', [0 90], 'off', 'auto'},  [0 90]; ...
         @(a)imagesc(rand(3), 'Parent', a),  {'on', 'top', [0 90], 'off', 'manual'},   [0 90]; ...
         @(a)image('CData', rand(3), 'Parent', a), {'off', 'bottom', [0 90], 'off', 'auto'}, [0 90]; ...
         @(a)plot3(a, 1:3, 1:3, 1:3),   {'off', 'bottom', [-37.5 30], 'off', 'auto'},  [0 90]; ...
         @(a)surf(magic(3), 'Parent', a),    {'off', 'bottom', [-37.5 30], 'on', 'auto'}, [0 90]; ...
         @(a)surf('Parent', a, 'ZData', magic(3), 'CData', magic(3)), {'off', 'bottom', [0 90], 'off', 'auto'}, [0 90]};
for i = 1:size(plots, 1)
    hAxes = axes('Parent', hFig2, 'Box', 'off');
    plots{i,1}(hAxes);
    res = {get(hAxes, 'Box'), get(hAxes, 'Layer'), round(get(hAxes, 'View'), 6), get(hAxes, 'XGrid'), get(hAxes, 'XLimMode')};
    Check(isequal(res, plots{i,2}), sprintf('axes after %s: box %s, layer %s, view [%g %g], grid %s, limits %s', func2str(plots{i,1}), res{:}));
    hAxes = axes('Parent', hFig2, 'Box', 'off', 'NextPlot', 'add', 'Tag', 'Test');
    plots{i,1}(hAxes);
    res = {get(hAxes, 'Box'), get(hAxes, 'Layer'), round(get(hAxes, 'View'), 6), get(hAxes, 'XGrid'), get(hAxes, 'XLimMode'), get(hAxes, 'Tag')};
    Check(isequal(res, {'off', 'bottom', plots{i,3}, 'off', 'auto', 'Test'}), sprintf('axes with "hold on" after %s', func2str(plots{i,1})));
end
hAxes = axes('Parent', hFig2);
imagesc(rand(3), 'Parent', hAxes);
imagesc(rand(3), 'Parent', hAxes);
Check(length(get(hAxes, 'Children')) == 1, 'a new image replaces the previous one');
clf(hFig2);
% Data of the surfaces, with the axes before or after the values
[X, Y] = meshgrid(1:3, 1:3);
surfs = {@(a)surf(a, magic(3)),                       {1:3, (1:3)', magic(3), magic(3)}; ...
         @(a)surf(a, magic(3), eye(3)),               {1:3, (1:3)', magic(3), eye(3)}; ...
         @(a)surf(magic(3), eye(3), 'Parent', a),     {1:3, (1:3)', magic(3), eye(3)}; ...
         @(a)surf(a, 2*X, 3*Y, magic(3)),             {2*X, 3*Y, magic(3), magic(3)}; ...
         @(a)surf(a, 2*X, 3*Y, magic(3), eye(3)),     {2*X, 3*Y, magic(3), eye(3)}; ...
         @(a)surf(2*X, 3*Y, magic(3), eye(3), 'Parent', a), {2*X, 3*Y, magic(3), eye(3)}};
for i = 1:size(surfs, 1)
    hAxes = axes('Parent', hFig2);
    hSurf = surfs{i,1}(hAxes);
    Check(isequal(get(hSurf, {'XData', 'YData', 'ZData', 'CData'}), surfs{i,2}), ['data of ' func2str(surfs{i,1})]);
end
clf(hFig2);
% Time axis: never with an exponent. Labels of MATLAB
expo = {[0 20000], '0 5000 10000 15000 20000'; [0 5e-4], '0 0.0001 0.0002 0.0003 0.0004 0.0005'; [0 2e-5], '0 0.000005 0.00001 0.000015 0.00002'; [-.1 .3], '-0.1 -0.05 0 0.05 0.1 0.15 0.2 0.25 0.3'};
for i = 1:size(expo, 1)
    hAxes = axes('Parent', hFig2, 'Units', 'pixels', 'Position', [83 53 496 391], 'XLim', expo{i,1}, 'YLim', [0 20000]);
    set(get(hAxes, 'XAxis'), 'Exponent', 0);
    Check(strcmp(strjoin(cellstr(get(hAxes, 'XTickLabel'))', ' '), expo{i,2}), ['time labels without exponent: ' strjoin(cellstr(get(hAxes, 'XTickLabel'))', ' ')]);
    Check(bst_web_axes('Exponent', bst_web_handles(hAxes), 'x') == 0 && bst_web_axes('Exponent', bst_web_handles(hAxes), 'y') == 4, 'the exponent of the other axis does not change');
end
% Polar plot: positions of the points
hAxes = axes('Parent', hFig2);
hLine = polar(hAxes, [0 pi/2 pi], [1 2 3]);
Check(max(abs([get(hLine, 'XData') - [1 0 -3], get(hLine, 'YData') - [0 2 0]])) < 1e-12, 'positions of a polar plot');
clf(hFig2);
% Automatic limits of the colors: the surfaces with RGB colors count, not the images and the patches (as in MATLAB)
rgb = cat(3, [.2 .3; .3 .4], [.2 .3; .3 .4], [.2 .3; .3 .6]);
clims = {@(a)image(rgb, 'Parent', a), [0 1];  @(a)surface(zeros(2), 'CData', rgb, 'Parent', a), [.2 .6];  @(a)image(magic(4), 'Parent', a), [1 16];  @(a)surface(zeros(3), 'CData', nan(3), 'Parent', a), [0 1]; ...
    @(a)patch('Vertices', [0 0 0;1 0 0;1 1 0], 'Faces', 1:3, 'FaceVertexCData', rand(3), 'FaceColor', 'interp', 'Parent', a), [0 1];  @(a)patch([0 1 1 0], [0 0 1 1], [3 4 5 6], 'Parent', a), [3 6]};
for i = 1:size(clims, 1)
    hAxes = axes('Parent', hFig2);
    clims{i,1}(hAxes);
    Check(max(abs(get(hAxes, 'CLim') - clims{i,2})) < 1e-9, sprintf('automatic limits of the colors: case %d, %s', i, mat2str(get(hAxes, 'CLim'))));
    delete(hAxes);
end
% "axis off": the axes and their labels are hidden, not the title
hAxes = axes('Parent', hFig2);
hTitle = title(hAxes, 'Title');
hLabel = xlabel(hAxes, 'Label');
axis(hAxes, 'off');
Check(strcmp(get(hAxes, 'Visible'), 'off') && strcmp(get(hTitle, 'Visible'), 'on') && strcmp(get(hLabel, 'Visible'), 'off'), 'axis off');
axis(hAxes, 'on');
Check(strcmp(get(hAxes, 'Visible'), 'on') && strcmp(get(hLabel, 'Visible'), 'on'), 'axis on');
set(hAxes, 'Visible', 'off');
Check(strcmp(get(hTitle, 'Visible'), 'off') && strcmp(get(hLabel, 'Visible'), 'off'), 'axes hidden with their title');
clf(hFig2);
% Automatic size of the texts: small axes have a smaller font, the labels are 10 % larger
oldPos = get(hFig2, 'Position');
set(hFig2, 'Position', [200 200 900 800]);
fonts = [100 700 8; 105 700 8; 140 700 8.5; 200 700 9; 700 104 8; 700 105 8.5; 700 144 9; 700 182 9.5; 275 221 9.5; 276 221 10; 800 700 10];
for i = 1:size(fonts, 1)
    hAxes = axes('Parent', hFig2, 'Units', 'pixels', 'Position', [50 50 fonts(i,1:2)]);
    hLabel = xlabel(hAxes, 'Label');
    Check((get(hAxes, 'FontSize') == fonts(i,3)) && (abs(get(hLabel, 'FontSize') - 1.1 * fonts(i,3)) < 1e-9), sprintf('font size of the axes: %g', get(hAxes, 'FontSize')));
end
% Subplots: the space around the axes counts too
set(hFig2, 'Position', [200 200 640 480]);
fonts = [1 1 10; 1 2 9.5; 1 3 8.5; 2 1 9.5; 2 2 9.5; 3 3 8.5];
for i = 1:size(fonts, 1)
    clf(hFig2);
    hAxes = subplot(fonts(i,1), fonts(i,2), 1, 'Parent', hFig2);
    Check(get(hAxes, 'FontSize') == fonts(i,3), sprintf('font size of the axes: subplot(%d,%d,1), %g', fonts(i,1:2), get(hAxes, 'FontSize')));
end
hAxes  = axes('Parent', hFig2);
hLabel = xlabel(hAxes, 'Label');
hText  = text(.5, .5, 'Text', 'Parent', hAxes);
set(hAxes, 'FontSize', 12);
Check((abs(get(hLabel, 'FontSize') - 13.2) < 1e-9) && (get(hText, 'FontSize') == 10) && strcmp(get(hAxes, 'FontSizeMode'), 'manual'), 'font size of the labels');
set(hLabel, 'FontSize', 9);
Check(get(hLabel, 'FontSize') == 9, 'font size of one label');
set(hFig2, 'Position', oldPos);
clf(hFig2);
% Size in pixels, in another unit, inside a panel
set(hFig2, 'Position', [200 200 600 400]);
hPanel = uipanel('Parent', hFig2, 'Units', 'pixels', 'Position', [101 51 300 200], 'BorderType', 'none');
hAxes  = axes('Parent', hPanel, 'Units', 'normalized', 'Position', [.1 .1 .5 .5]);
Check(isequal(getpixelposition(hFig2), [200 200 600 400]) && isequal(getpixelposition(hPanel), [101 51 300 200]), 'getpixelposition');
Check(max(abs(getpixelposition(hAxes) - [31 21 150 100])) < 1e-9 && max(abs(getpixelposition(hAxes, true) - [131 71 150 100])) < 1e-9, 'getpixelposition in a panel');
set(hFig2, 'Position', oldPos);
clf(hFig2);
% Position of the mouse in the axes: middle of the pixel. Figure and axes, values in MATLAB with real clicks
oldPos = get(hFig2, 'Position');
set(hFig2, 'Position', [200 200 600 400]);
hAxes = axes('Parent', hFig2, 'Units', 'pixels', 'Position', [101 51 400 300], 'XLim', [0 400], 'YLim', [0 300]);
objFig2 = bst_web_handles(hFig2);
points = [101 340, .5 289.5;  301 200, 200.5 149.5;  500 51, 399.5 .5];
for i = 1:size(points, 1)
    objFig2.P.currentpoint = points(i,1:2);
    pos = get(hAxes, 'CurrentPoint');
    Check(max(abs(pos(1,1:2) - points(i,3:4))) < 1e-6, sprintf('position of the mouse in the axes: [%g %g]', pos(1,1:2)));
end
set(hFig2, 'Position', oldPos);
clf(hFig2);
% 2D layout: the vertical direction is X. Double click after a movement and a zoom: same direction
hAxes = axes('Parent', hFig2);
line([0 1], [0 1], 'Parent', hAxes);
set(hAxes, 'CameraPosition', [.5 .5 7], 'CameraTarget', [.5 .5 0], 'CameraUpVector', [1 0 0]);
angle = get(hAxes, 'CameraViewAngle');
set(hAxes, 'CameraPosition', [.6 .6 7], 'CameraTarget', [.6 .6 0]);
zoom(hAxes, 1.2);
Check(abs(get(hAxes, 'CameraViewAngle') - angle / 1.2) < .1, 'zoom in a view from the top');
zoom(hAxes, 'out');
Check(isequal(get(hAxes, 'CameraUpVector'), [1 0 0]) && abs(get(hAxes, 'CameraViewAngle') - angle) < 1e-6, 'zoom out: same vertical direction');
clf(hFig2);
% Movie player: "axis image" before the image exists
hAxes = axes('Units', 'normalized', 'Position', [0 0 1 1]);
axis image equal;
image('CData', zeros(30, 40, 3, 'uint8'), 'Parent', hAxes);
xl = get(hAxes, 'XLim');  yl = get(hAxes, 'YLim');
Check(xl(1) <= .5 && xl(2) >= 40.5 && yl(1) <= .5 && yl(2) >= 30.5, 'axis image, then the image');
clf(hFig2);
% Names of the tabs: the size follows the text
hGroup = uitabgroup(hFig2);
uitab(hGroup, 'Title', 'A');
uitab(hGroup, 'Title', 'A very long name of a tab');
hTab = findobj(hGroup, 'Style', 'togglebutton');
pos  = sortrows(cell2mat(get(hTab, 'Position')));
Check(pos(2,3) > 2 * pos(1,3) && (pos(2,1) >= pos(1,1) + pos(1,3)) && (pos(2,1) + pos(2,3) <= 1 + max(getpixelposition(hFig2) .* [0 0 1 0])), 'names of the tabs');
delete(hFig2);

% ===== AXES AT A POSITION, FORMATTED TEXT =====
hFig2 = figure('Visible', 'off');
hAxes = subplot('Position', [.1 .2 .3 .4]);
Check(isequal(get(hAxes, 'Position'), [.1 .2 .3 .4]) && isequal(get(hAxes, 'Parent'), hFig2), 'subplot at a position');
h = uihtml(hFig2, 'HTMLSource', '<p>Order: <B>12</B>');
set(h, 'Position', [10 20 100 50]);
Check(isequal(get(h, 'Position'), [10 20 100 50]) && ~isempty(strfind(char(get(h, 'JavaPeer').getText()), '<B>12</B>')), 'formatted text in a figure');
delete(hFig2);

% ===== HISTOGRAM IN ONE OF THE AXES: process_detectbad_mad =====
hFig2 = figure();
hAxes = subplot(2, 1, 1);
subplot(2, 1, 2);
histogram(hAxes, (1:20) .^ 2, 'BinWidth', 40, 'FaceColor', 'b');
hLine = line(hAxes, [250 250], ylim, 'Color', 'black', 'LineStyle', '--');
legend(hAxes, 'Range');
Check(isequal(get(hLine, 'Parent'), hAxes) && isequal(get(hLine, 'XData'), [250 250]), 'line in one of the axes');
delete(hFig2);

% ===== MOVIE: the functions of MATLAB for the videos wait for the events of drawnow =====
MovieFile = [tempname, '.avi'];
hWriter = VideoWriter(MovieFile);
open(hWriter);
hFig2 = figure('Visible', 'off', 'Position', [100 100 300 200]);
for i = 1:3
    writeVideo(hWriter, getframe(hFig2));
end
close(hWriter);
delete(hFig2);
hReader = VideoReader(MovieFile);
img = readFrame(hReader);
Check(isequal(size(img), [200 300 3]), 'movie');
delete(hReader);
delete(MovieFile);

% ===== PICTURES =====
img = print(hFig, '-RGBImage', '-r300');
Check(~isempty(img), 'picture');
try
    print(hFig, '-RGBImage', '-rabc');
    isError = false;
catch
    isError = true;
end
Check(isError, 'resolution not understood');
close(hFig);

% ===== EXPLORER =====
ctrl  = bst_get('PanelControls', 'Protocols');
jTree = ctrl.jTreeProtocols;
panel_protocols('UpdateTree');
Check(~jTree.isLoading, 'tree complete');
jTree.setLoading(true);
Check(jTree.isLoading, 'tree not complete');
jTree.setLoading(false);
panel_protocols('UpdateTree');

% ===== MESSAGES: NEVER ONE IN THE MIDDLE OF ANOTHER ONE =====
t = FakeSocket();
t.fcnDrawnow = @()bst_web('Write', struct('id', 2, 'bytes', 0), {});
bst_web('Connection', t);
cleanup = onCleanup(@()bst_web('Connection', []));
% Large arrays: one call of write() for each of them
data = 7 * ones(1, 2^20, 'uint8');
bst_web('Write', struct('id', 1, 'bytes', 2^21), {data, data});
iData = find(t.bytes == 7);
Check((length(iData) == 2^21) && all(diff(iData) == 1), 'the binary data is not cut');
lines = regexp(char(t.bytes(t.bytes ~= 7)), char(10), 'split');
Check(isequal(cellfun(@(c)jsondecode(c).id, lines(1:end-1)), [1 2 2]), 'the other messages are after it');
Check(~bst_web('IsWriting'), 'end of the messages');
% Error in the middle of a message: the connection is closed, and the next message is not blocked
t.fcnDrawnow = @()error('Test:Write', 'Error of the connection');
identifier = '';
try
    bst_web('Write', struct('id', 4, 'bytes', 2000), {data});
catch ME
    identifier = ME.identifier;
end
Check(strcmp(identifier, 'Test:Write'), 'the error is not hidden');
Check(~bst_web('IsWriting') && isempty(bst_web('Connection')), 'connection closed after an incomplete message');
t = FakeSocket();
bst_web('Connection', t);
% drawnow in the middle of a message: nothing is sent
t.fcnDrawnow = @()bst_web_flush();
jTree.isChanged = true;
bst_web('Write', struct('id', 3, 'bytes', 2000), {data});
Check(jTree.isChanged, 'the explorer is sent later');
% Short command: the explorer is sent only at the end, a folder must not close and open again in the page
t.fcnDrawnow = [];
t.bytes = uint8([]);
bst_web_tree('SendSnapshot', 1);
jTree.isChanged = true;
bst_web_flush();
Check(jTree.isChanged && isempty(t.bytes), 'nothing during the first second');
pause(1.1);
bst_web_flush();
Check(~jTree.isChanged && ~isempty(t.bytes), 'long command: the explorer is sent');
clear cleanup;
% ===== ZOOM OUT IN 3D: same as MATLAB R2024a =====
hFig  = figure('Visible', 'on');
hAxes = axes('Parent', hFig);
patch('Parent', hAxes, 'Vertices', [0 0 0; 1 0 0; 0 1 0; 0 0 1], 'Faces', [1 2 3; 1 2 4; 1 3 4; 2 3 4]);
view(hAxes, 30, 20);
axis(hAxes, 'vis3d');
old = [get(hAxes, 'CameraTarget'), get(hAxes, 'CameraPosition'), get(hAxes, 'CameraViewAngle')];
camera = @()[get(hAxes, 'CameraTarget'), get(hAxes, 'CameraPosition'), get(hAxes, 'CameraViewAngle')];
set(hAxes, 'CameraTarget', [.2 .1 0], 'CameraPosition', get(hAxes, 'CameraPosition') + [.2 .1 0]);
zoom(hAxes, 'out');
Check(isequal(get(hAxes, 'CameraTarget'), [.2 .1 0]), 'zoom out without zoom: nothing changes');
zoom(hAxes, 1.5);
zoom(hAxes, 'out');
Check(max(abs(camera() - old)) < 1e-6, 'zoom out: center, position and angle of the first view');
set(hAxes, 'CameraTarget', [.2 .1 0]);
zoom(hAxes, 'reset');
set(hAxes, 'CameraTarget', [.4 .1 0]);
zoom(hAxes, 'out');
Check(isequal(get(hAxes, 'CameraTarget'), [.2 .1 0]), 'zoom reset, zoom out: saved view');
close(hFig);
% Horizontal zoom: the pixels stay square with "axis image"
hFig  = figure('Visible', 'on');
hAxes = axes('Parent', hFig);
imagesc(rand(10), 'Parent', hAxes);
gui_zoom(hFig, 'horizontal', 2);
Check(isequal([get(hAxes, 'XLim'), get(hAxes, 'YLim')], [3 8 .5 10.5]), 'horizontal zoom');
zoom(hAxes, 'out');
axis(hAxes, 'image');
gui_zoom(hFig, 'horizontal', 2);
Check(isequal([get(hAxes, 'XLim'), get(hAxes, 'YLim')], [3 8 3 8]), 'horizontal zoom, square pixels');
close(hFig);
disp('test_components: OK');

    % The callbacks wait in a list: they run at the end of the action of the user
    function Select(str)
        jCombo.setSelectedItem(str);
        bst_web_panel('RunQueue');
    end
    function SetValue(str)
        value = str;
    end
    function CountState()
        nState = nState + 1;
    end
end


function Check(isOk, name)
    if ~isOk
        error(['Not correct: ' name]);
    end
end
