function test_controls(action)
% TEST_CONTROLS: Windows and values for tests/e2e/controls.test.js. Called in the panel "Command" of the page.
%
% USAGE:  test_controls('projectors') : Window "Select active projectors", with two categories of projectors
%         test_controls('projfile')   : Displays "PROJ", the status of the categories and components of the channel file
%         test_controls('dipoles')    : Tab "Dipoles", with its sliders enabled
%         test_controls('sliders')    : Displays "SLIDERS" and the values of the sliders
%         test_controls('figure')     : Figure with a check box and a text
%         test_controls('values')     : Displays "FIGURE", the values of the check box and of the text, and the number of calls
%         test_controls('contrast')   : Displays "CONTRAST" and the contrast of the colormap of the surfaces
%         test_controls('digitize')   : Creates the panels of the digitizer, displays "DIGITIZE" and their names

% Authors: Takfarinas Medani, 2026

global GlobalData EditSspPanel Digitize;
sStudy = bst_get('StudyWithCondition', 'Subject01/Sim');
switch (action)
    case 'projectors'
        view_timeseries(sStudy.Data(1).FileName, 'EEG');
        iDS = bst_memory('GetDataSetData', sStudy.Data(1).FileName);
        n   = length(GlobalData.DataSet(iDS).Channel);
        sProj = repmat(db_template('projector'), 1, 2);
        for i = 1:2
            sProj(i).Comment    = sprintf('Category %d', i);
            sProj(i).Components = eye(n, 3);
            sProj(i).CompMask   = [1 0 0];
            sProj(i).SingVal    = [3 2 1];
            sProj(i).Status     = 1;
            sProj(i).Method     = 'SSP_pca';
        end
        EditSspPanel = struct('iDS', iDS, 'ChannelFile', GlobalData.DataSet(iDS).ChannelFile, 'Projector', sProj, 'InitProjector', sProj, 'isRaw', 0, 'isSave', 1, 'hFigTs', [], 'hFigTopo', []);
        gui_show('panel_ssp_selection', 'JavaWindow', 'Select active projectors', [], 0, 1, 0);
        panel_ssp_selection('UpdateCat');
        panel_ssp_selection('UpdateComp');
    case 'projfile'
        ChannelMat = load(file_fullpath(sStudy.Channel(1).FileName));
        fprintf('PROJ');
        if isfield(ChannelMat, 'Projector')
            for i = 1:length(ChannelMat.Projector)
                fprintf(' %d:%s', ChannelMat.Projector(i).Status, sprintf('%d', ChannelMat.Projector(i).CompMask));
            end
        end
        fprintf(' END\n');
    case 'dipoles'
        gui_show('panel_dipoles', 'BrainstormTab', 'tools');
        ctrl = bst_get('PanelControls', 'Dipoles');
        for jSlider = {ctrl.jSliderConfVol, ctrl.jSliderGoodness}
            java_setcb(jSlider{1}, 'MouseReleasedCallback', [], 'KeyPressedCallback', []);
            jSlider{1}.setEnabled(1);
            jSlider{1}.setValue(50);
        end
        gui_brainstorm('SetSelectedTab', 'Dipoles');
    case 'sliders'
        ctrl = bst_get('PanelControls', 'Dipoles');
        fprintf('SLIDERS %d %d END\n', ctrl.jSliderConfVol.getValue(), ctrl.jSliderGoodness.getValue());
    case 'figure'
        hFig = figure('Name', 'Test controls', 'Position', [100 100 400 200]);
        uicontrol(hFig, 'Style', 'checkbox', 'String', 'Test option', 'Value', 0, 'Position', [20 20 150 20], 'Tag', 'TestCheck', 'Callback', @Count);
        uicontrol(hFig, 'Style', 'edit', 'String', '1', 'Tooltip', 'Test text', 'Position', [20 60 100 25], 'Tag', 'TestEdit', 'Callback', @Count);
    case 'values'
        hCheck = findobj(0, 'Tag', 'TestCheck');
        hEdit  = findobj(0, 'Tag', 'TestEdit');
        fprintf('FIGURE %d %s %d %d END\n', get(hCheck, 'Value'), get(hEdit, 'String'), GetCount(hCheck), GetCount(hEdit));
    case 'contrast'
        sColormap = bst_colormaps('GetColormap', 'anatomy');
        fprintf('CONTRAST %d END\n', round(100 * sColormap.Contrast));
    case 'digitize'
        old = Digitize;
        Digitize = struct('Type', 'Digitize', 'Options', bst_get('DigitizeOptions'));
        [tmp, name1] = panel_digitize('CreatePanel'); %#ok<ASGLU>
        [tmp, name2] = panel_digitize_2024('CreatePanel'); %#ok<ASGLU>
        Digitize = old;
        fprintf('DIGITIZE %s %s END\n', name1, name2);
end
end

function Count(h, ev) %#ok<INUSD>
    % Long enough for a second key before the answer
    if strcmp(get(h, 'Style'), 'edit')
        pause(1);
    end
    setappdata(h, 'Count', GetCount(h) + 1);
end
function n = GetCount(h)
    n = getappdata(h, 'Count');
    if isempty(n)
        n = 0;
    end
end
