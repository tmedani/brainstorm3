function test_figure(action, name)
% TEST_FIGURE: Figures for tests/e2e/mouse.test.js. Called in the panel "Command" of the page.
%
% USAGE:  test_figure('open', name)  : Close all the figures, open this one. Displays "FIGURE <name>"
%         test_figure('point', index), test_figure('link'): see below
%         test_figure('state')       : Displays "STATE {...}": limits, colors, camera, time... of the current figure

% Authors: Takfarinas Medani, 2026

    global GlobalData;
    switch (action)
        case 'open'
            bst_memory('UnloadAll', 'Forced');
            Open(name);
            fprintf('FIGURE %s\n', name);
        case 'point'
            % Position of a signal in the figure (from the left, from the top, between 0 and 1): name = index of the line
            hFig  = bst_figures('GetCurrentFigure');
            hAxes = findobj(hFig, 'Tag', 'AxesGraph');
            hLine = findobj(hAxes, 'Tag', 'DataLine');
            x = get(hLine(name), 'XData');
            y = get(hLine(name), 'YData');
            i = round(length(x) / 2);
            pos = get(hAxes, 'Position');
            siz = get(hFig, 'Position');
            xl  = get(hAxes, 'XLim');
            yl  = get(hAxes, 'YLim');
            fprintf('POINT %s\n', jsonencode([(pos(1) + pos(3) * (x(i) - xl(1)) / diff(xl)) / siz(3), 1 - (pos(2) + pos(4) * (y(i) - yl(1)) / diff(yl)) / siz(4)]));
        case 'link'
            % Connectivity graph: click on a line between two sensors. The line and the names have the same size again after it
            hFig  = bst_figures('GetCurrentFigure');
            hLine = getappdata(hFig, 'MeasureLinks');
            hLine = hLine(find(strcmpi(get(hLine, 'Visible'), 'on'), 1));
            index = get(hLine, 'UserData');
            nodes = getappdata(hFig, 'AllNodes');
            label = nodes(index(4)).TextLabel;
            GetSizes = @(){get(hLine, 'LineWidth'), get(label, 'FontSize'), get(label, 'FontWeight')};
            before = GetSizes();
            GlobalData.FigConnect.Figure = hFig;
            setappdata(hFig, 'clickAction', 'SingleClick');
            fcn = get(hLine, 'ButtonDownFcn');
            fcn(hLine, []);
            during = GetSizes();
            setappdata(hFig, 'hasMoved', 0);
            fcn = get(hFig, 'WindowButtonUpFcn');
            fcn(hFig, []);
            assert(isequal(during, {2 * before{1}, before{2} + 2, 'bold'}) && isequal(GetSizes(), before), 'Click on a link');
            fprintf('LINK ok\n');
        case 'state'
            fprintf('STATE %s\n', jsonencode(GetState(GlobalData)));
    end
end


function Open(name)
    sStudy  = bst_get('StudyWithCondition', 'Subject01/Sim');
    Data    = sStudy.Data(1).FileName;
    Results = sStudy.Result(~cellfun(@isempty, strfind({sStudy.Result.FileName}, 'link|')));
    sSubject = bst_get('Subject', 0);
    Mri      = sSubject.Anatomy(1).FileName;
    Cortex   = sSubject.Surface(sSubject.iCortex).FileName;
    switch (name)
        case 'butterfly',   panel_record('SetDisplayMode', view_timeseries(Data, 'EEG'), 'butterfly');
        case 'column',      panel_record('SetDisplayMode', view_timeseries(Data, 'EEG'), 'column');
        case 'sources',     view_surface_data([], Results(1).FileName);
        case 'surface',     view_surface(Cortex);
        case 'mri3d',       view_mri_3d(Mri, [], [], 'NewFigure');
        case 'mriviewer',   view_mri(Mri, Results(1).FileName);
        case 'topo3d',      view_topography(Data, 'EEG', '3DSensorCap');
        case 'topo2d',      view_topography(Data, 'EEG', '2DSensorCap');
        case 'topodisc',    view_topography(Data, 'EEG', '2DDisc');
        case 'layout',      view_topography(Data, 'EEG', '2DLayout');
        case 'channels',    view_channels(sStudy.Channel(1).FileName, 'EEG', 1, 1);
        case 'timefreq',    view_timefreq(GetFile('process_timefreq', Data), 'SingleSensor');
        case 'spectrum',    view_spectrum(GetFile('process_psd', Data), 'Spectrum');
        case 'topospectrum', view_topography(GetFile('process_psd', Data), 'EEG', '2DSensorCap');
        case 'connect',     view_connect(GetFile('process_corr1n', Data), 'GraphFull');
        case 'connectimage', view_connect(GetFile('process_corr1n', Data), 'Image');
        case 'pac',         view_pac(GetFile('process_pac', Data));
        case 'erpimage',    view_erpimage(Data, 'erpimage', 'EEG');
        case 'noisecov',    view_noisecov(sStudy.NoiseCov(1).FileName);
        case 'histogram',   view_histogram({Data});
        case 'scouts'
            view_surface_data([], Results(1).FileName);
            panel_scout('CreateScout', 100:130);
            panel_scout('CreateScout', 5000:5040);
            panel_scout('PlotScouts', 1:2);
            panel_scout('UpdatePanel');
            panel_scout('SetSelectedScouts', 1:2);
            panel_scout('ViewTimeSeries');
        otherwise,          error('Unknown figure: %s', name);
    end
end

% File computed one time
function fileName = GetFile(process, DataFile)
    sStudy = bst_get('StudyWithCondition', 'Subject01/Sim');
    keys = struct('process_timefreq', 'morlet', 'process_psd', 'psd', 'process_corr1n', 'connectn', 'process_pac', 'pac');
    iFile = find(~cellfun(@isempty, strfind({sStudy.Timefreq.FileName}, keys.(process))), 1);
    if ~isempty(iFile)
        fileName = sStudy.Timefreq(iFile).FileName;
        return;
    end
    sInput = bst_process('GetInputStruct', DataFile);
    switch (process)
        case 'process_timefreq'
            opt = {'sensortypes', 'Cz, Pz', 'edit', struct('Comment', 'Power', 'TimeBands', [], 'Freqs', 4:2:40, 'MorletFc', 1, 'MorletFwhmTc', 3, ...
                'ClusterFuncTime', 'none', 'Measure', 'power', 'Output', 'all', 'SaveKernel', 0), 'normalize', 'none'};
        case 'process_psd'
            opt = {'timewindow', [], 'win_length', 0.2, 'win_overlap', 50, 'sensortypes', 'EEG', 'edit', struct('Comment', 'Power', 'TimeBands', [], 'Freqs', [], ...
                'ClusterFuncTime', 'none', 'Measure', 'power', 'Output', 'all', 'SaveKernel', 0)};
        case 'process_corr1n'
            opt = {'timewindow', [], 'dest_sensors', 'EEG', 'includebad', 1, 'scalarprod', 0, 'outputmode', 1};
        case 'process_pac'
            opt = {'timewindow', [], 'target_data', 'Cz, Pz', 'nesting', [4, 8], 'nested', [30, 80], 'numfreqs', 0, 'parallel', 0, 'ismex', 0, 'max_block_size', 1, 'avgoutput', 0, 'savemax', 0, 'sinput', 0};
    end
    sFile = bst_process('CallProcess', process, sInput, [], opt{:});
    if isempty(sFile)
        [tmp, msg] = bst_report('GetLastError'); %#ok<ASGLU>
        error('%s: %s', process, msg);
    end
    fileName = sFile(1).FileName;
end


function s = GetState(GlobalData)
    [hFig, iFig, iDS] = bst_figures('GetCurrentFigure');
    if isempty(hFig)
        hFig = get(0, 'CurrentFigure');
    end
    s = struct('type', '', 'nFigures', length(findobj(0, '-depth', 1, 'Type', 'figure')), 'time', GlobalData.UserTimeWindow.CurrentTime, 'freq', GlobalData.UserFrequencies.iCurrentFreq, ...
        'channels', length(GlobalData.DataViewer.SelectedRows), 'names', '', 'size', get(hFig, 'Position'));
    if ~isempty(iDS)
        s.type = GlobalData.DataSet(iDS).Figure(iFig).Id.Type;
    end
    if ~isempty(GlobalData.DataViewer.SelectedRows)
        s.names = sprintf('%s,', GlobalData.DataViewer.SelectedRows{:});
        s.names(end) = [];
    end
    s.selection = getappdata(hFig, 'GraphSelection');
    hAxes = findobj(hFig, 'Type', 'axes');
    s.axes = {};
    for i = 1:length(hAxes)
        h = hAxes(i);
        s.axes{end+1} = struct('tag', get(h, 'Tag'), 'xlim', get(h, 'XLim'), 'ylim', get(h, 'YLim'), 'clim', get(h, 'CLim'), 'position', get(h, 'CameraPosition'), ...
            'target', get(h, 'CameraTarget'), 'up', get(h, 'CameraUpVector'), 'angle', get(h, 'CameraViewAngle'));
    end
    hCross = findobj(hFig, 'Type', 'line', '-regexp', 'Tag', '^crosshair|^lineCross|Cross');
    s.cross = arrayfun(@(h)[get(h, 'XData'), get(h, 'YData')], hCross, 'UniformOutput', 0);
    colorType = getappdata(hFig, 'Colormap');
    if ~isempty(colorType) && ~isempty(colorType.Type)
        sColormap = bst_colormaps('GetColormap', colorType.Type);
        s.contrast = [sColormap.Contrast, sColormap.Brightness];
    end
end
