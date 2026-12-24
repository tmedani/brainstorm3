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
end


function Check(isOk, name)
    if ~isOk
        error(['Not correct: ' name]);
    end
end
