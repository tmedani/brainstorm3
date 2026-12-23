function varargout = bst_web_figure( varargin )
% BST_WEB_FIGURE: Figures of the web interface: gives the data, the browser does the drawing.
%
% USAGE:  bst_web_figure('ViewTimeseries', iDS, DataFile, Modality, RowNames, isNewFigure, id=0)        : See view_timeseries.m
%         bst_web_figure('ViewSurfaceData', iDS, SurfaceFile, OverlayFile, Modality, isNewFigure, id=0) : See view_surface_data.m
%         bst_web_figure('ViewSurface', SurfaceFile, SurfAlpha, SurfColor, isNewFigure)                 : See view_surface.m
%         bst_web_figure('Close', id)
%         bst_web_figure('CloseAll')
%  isUsed = bst_web_figure('IsUsed', iDS)                          : 1 if a figure shows the data of this dataset
%         bst_web_figure('SendChanges')
%              sFigs = bst_web_figure('GetAll')
%     [result, bin] = bst_web_figure('GetTimeseries', id)             : Recordings of a figure
%     [result, bin] = bst_web_figure('GetMap', id, iFirst, iLast)     : Source maps for some time samples
%            result = bst_web_figure('SetPage', id, startTime)        : Other page of a continuous file
%     [result, bin] = bst_web_figure('GetSurface', SurfaceFile)
%     [result, bin] = bst_web_figure('GetSmooth', SurfaceFile, smoothValue)
%     [result, bin] = bst_web_figure('GetColormap', ColormapType)
%
% The values come from bst_memory.m, as for the figures of the desktop. The figures are only a
% description here: the data are loaded again if Brainstorm unloaded them.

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


%% ===== LIST OF FIGURES =====
% USAGE:  Figs = List()
%         List(Figs)
function Figs = List(Figs)
    persistent FigsSave;
    if (nargin >= 1)
        FigsSave = Figs;
    elseif isempty(FigsSave)
        FigsSave = {};
    end
    Figs = FigsSave;
end


%% ===== GET FIGURE =====
function [sFig, i] = GetFigure(id)
    Figs = List();
    i = find(cellfun(@(c)isequal(c.id, id), Figs), 1);
    if isempty(i)
        error('BstWeb:NoFigure', 'This figure does not exist anymore.');
    end
    sFig = Figs{i};
end


%% ===== GET ALL =====
function Figs = GetAll() %#ok<DEFNU>
    Figs = List();
end


%% ===== ADD FIGURE =====
% If the same figure is already open: bring it to the front
% id>0: replace this figure
function sFig = AddFigure(sFig, isNewFigure, id)
    global GlobalData;
    persistent iLast;
    if isempty(iLast)
        iLast = 0;
    end
    Figs = List();
    iOld = [];
    if (nargin >= 3) && (id > 0)
        iOld = find(cellfun(@(c)isequal(c.id, id), Figs), 1);
    elseif ~isNewFigure
        iOld = find(cellfun(@(c)isequal({c.kind, c.file, c.surfaceFile, c.modality, c.rowNames}, {sFig.kind, sFig.file, sFig.surfaceFile, sFig.modality, sFig.rowNames}), Figs), 1);
    end
    if ~isempty(iOld)
        sFig.id   = Figs{iOld}.id;
        sFig.view = Figs{iOld}.view;
        Figs{iOld} = sFig;
    else
        iLast = iLast + 1;
        sFig.id = iLast;
        Figs{end+1} = sFig;
    end
    List(Figs);
    bst_web('Send', 'figure', struct('figure', sFig, 'time', GlobalData.UserTimeWindow.CurrentTime, 'isFront', (nargin < 3) || (id == 0)));
    bst_progress('stop');
end


%% ===== CLOSE =====
function Close(id) %#ok<DEFNU>
    global GlobalData;
    Figs = List();
    Figs(cellfun(@(c)isequal(c.id, id), Figs)) = [];
    List(Figs);
    % The other pages show the same figures
    bst_web('Send', 'figure.closed', struct('id', id));
    % Same as on the desktop: unload the files that are not displayed anymore
    if isempty(Figs)
        bst_memory('UnloadAll', 'Forced');
    else
        iUnused = find(~arrayfun(@(i)IsUsed(i), 1:length(GlobalData.DataSet)));
        if ~isempty(iUnused)
            bst_memory('UnloadDataSets', iUnused);
        end
    end
end

function CloseAll() %#ok<DEFNU>
    if ~isempty(List())
        List({});
        bst_web('Send', 'figures.closed', struct());
    end
end


%% ===== IS USED =====
% The figures are not in GlobalData.DataSet: Brainstorm must not unload the files that they display
function isUsed = IsUsed(iDS)
    global GlobalData;
    DataFile = GlobalData.DataSet(iDS).DataFile;
    files    = {GlobalData.DataSet(iDS).Results.FileName};
    if ~isempty(DataFile)
        files{end+1} = DataFile;
    end
    isUsed = ~isempty(files) && any(cellfun(@(c)any(file_compare(files, c.file)) || (~isempty(c.dataFile) && any(file_compare(files, c.dataFile))), List()));
end


%% ===== DISPLAY OPTIONS =====
function SetView(id, options) %#ok<DEFNU>
    [sFig, i] = GetFigure(id);
    sFig.view = options;
    Figs = List();
    Figs{i} = sFig;
    List(Figs);
end


%% ===== UPDATE FIGURE =====
function UpdateFigure(sFig)
    [tmp, i] = GetFigure(sFig.id); %#ok<ASGLU>
    Figs = List();
    Figs{i} = sFig;
    List(Figs);
end


%% ===== UPDATE PAGE =====
% All the figures of a continuous file show the same page
function UpdatePage(page) %#ok<DEFNU>
    Figs = List();
    for i = 1:length(Figs)
        if Figs{i}.isRaw
            Figs{i}.timeStart = page(1);
            Figs{i}.timeStop  = page(2);
        end
    end
    List(Figs);
end


%% ===== SEND CHANGES =====
% The colormaps can be modified from many menus
function SendChanges() %#ok<DEFNU>
    global GlobalData;
    persistent Colormaps;
    if ~isfield(GlobalData, 'Colormaps')
        return;
    end
    if ~isempty(Colormaps) && ~isequal(Colormaps, GlobalData.Colormaps)
        bst_web('Send', 'colormaps', struct());
    end
    Colormaps = GlobalData.Colormaps;
end


%% ===== DEFAULT DESCRIPTION =====
function sFig = GetTemplate(kind, iDS)
    global GlobalData;
    sFig = struct(...
        'id',          0, ...
        'kind',        kind, ...
        'title',       '', ...
        'file',        '', ...
        'dataFile',    '', ...
        'surfaceFile', '', ...
        'modality',    '', ...
        'rowNames',    {{}}, ...
        'isStatic',    true, ...
        'isRaw',       false, ...
        'nTime',       0, ...
        'timeStart',   0, ...
        'timeStop',    0, ...
        'fullStart',   0, ...
        'fullStop',    0, ...
        'factor',      1, ...
        'units',       '', ...
        'view',        [], ...
        'context',     bst_web_tree('GetContext'));
    if ~isempty(iDS) && ~isempty(GlobalData.DataSet(iDS).Measures.Time)
        sFig = SetTime(sFig, GlobalData.DataSet(iDS).Measures);
        sFig.isRaw = isequal(GlobalData.DataSet(iDS).Measures.DataType, 'raw');
        sFig = SetFullTime(sFig);
    end
end

% Continuous files: time of the whole file
function sFig = SetFullTime(sFig)
    global GlobalData;
    if sFig.isRaw && ~isempty(GlobalData.FullTimeWindow.Epochs)
        Time = GlobalData.FullTimeWindow.Epochs(GlobalData.FullTimeWindow.CurrentEpoch).Time;
        sFig.fullStart = Time(1);
        sFig.fullStop  = Time(end);
    end
end

function sFig = SetTime(sFig, sFile)
    sFig.nTime     = sFile.NumberOfSamples;
    sFig.isStatic  = (sFile.NumberOfSamples <= 2);
    sFig.timeStart = sFile.Time(1);
    sFig.timeStop  = sFile.Time(end);
    sFig.fullStart = sFig.timeStart;
    sFig.fullStop  = sFig.timeStop;
end


%% ===== FIGURE NAME =====
% Same rules as bst_figures('UpdateFigureName')
function figName = GetFigureName(StudyFile, SubjectFile, DataFile, ResultsFile)
    figName = '';
    sSubject = bst_get('Subject', SubjectFile);
    if ~isempty(sSubject)
        figName = sSubject.Name;
    end
    if isempty(StudyFile)
        return;
    end
    [sStudy, iStudy] = bst_get('Study', StudyFile);
    if isempty(sStudy)
        return;
    end
    if ~isempty(sStudy.Condition)
        figName = [figName, sprintf('/%s', sStudy.Condition{:})];
    elseif (iStudy == -2)
        figName = [figName, 'Inter-subject'];
    end
    if ~isempty(DataFile) && (length(sStudy.Data) >= 2)
        iData = find(file_compare({sStudy.Data.FileName}, DataFile), 1);
        if ~isempty(iData)
            figName = [figName, '/' sStudy.Data(iData).Comment];
        end
    end
    if ~isempty(ResultsFile) && (length(sStudy.Result) >= 2)
        iResult = find(file_compare({sStudy.Result.FileName}, ResultsFile), 1);
        if ~isempty(iResult)
            figName = [figName, '/' sStudy.Result(iResult).Comment];
        end
    end
end


%% ===== VIEW TIME SERIES =====
function ViewTimeseries(iDS, DataFile, Modality, RowNames, isNewFigure, id) %#ok<DEFNU>
    global GlobalData;
    if (nargin < 6)
        id = 0;
    end
    if (GlobalData.DataSet(iDS).Measures.NumberOfSamples < 1)
        bst_error('This file does not contain any recordings.', 'View time series', 0);
        return;
    end
    sFig = GetTemplate('timeseries', iDS);
    sFig.file     = file_short(DataFile);
    sFig.dataFile = sFig.file;
    sFig.modality = Modality;
    sFig.rowNames = RowNames(:)';
    % Check that there is something to display
    [iChannels, errMsg] = GetChannels(iDS, Modality, RowNames);
    if isempty(iChannels)
        if isempty(errMsg)
            errMsg = ['There are no "' Modality '" channels in this file.'];
        end
        bst_error(errMsg, 'View time series', 0);
        return;
    end
    figName = GetFigureName(GlobalData.DataSet(iDS).StudyFile, GlobalData.DataSet(iDS).SubjectFile, DataFile, '');
    sFig.title = [Modality '/All: ' figName];
    AddFigure(sFig, isNewFigure, id);
end


%% ===== GET CHANNELS =====
% Same selection as bst_figures('GetChannelsForFigure') and view_timeseries.m
function [iChannels, errMsg] = GetChannels(iDS, Modality, RowNames)
    global GlobalData;
    errMsg = [];
    Channel     = GlobalData.DataSet(iDS).Channel;
    ChannelFlag = GlobalData.DataSet(iDS).Measures.ChannelFlag;
    if strcmpi(Modality, 'stat')
        [tmp, dispMod] = channel_get_modalities(Channel); %#ok<ASGLU>
        if ~isempty(dispMod)
            Modality = dispMod{1};
        end
    end
    iChannels = good_channel(Channel, ChannelFlag, Modality);
    if isempty(iChannels) && ~isempty(good_channel(Channel, [], Modality))
        errMsg = ['Nothing to display: All the "' Modality '" channels are marked as bad.'];
    end
    % Only some channels
    if ~isempty(RowNames)
        allNames  = cellfun(@(c)strrep(c, ' ', ''), {Channel(iChannels).Name}, 'UniformOutput', 0);
        RowNames  = cellfun(@(c)strrep(c, ' ', ''), RowNames, 'UniformOutput', 0);
        isSelect  = ismember(lower(allNames), lower(RowNames));
        if any(isSelect)
            iChannels = iChannels(isSelect);
        end
    end
end


%% ===== GET TIME SERIES =====
function [result, bin] = GetTimeseries(id) %#ok<DEFNU>
    global GlobalData;
    [sFig, i] = GetFigure(id);
    iDS = LoadData(sFig.file, sFig);
    iChannels = GetChannels(iDS, sFig.modality, sFig.rowNames);
    if isempty(iChannels)
        error('All the channels of this figure are marked as bad.');
    end
    % The page of a continuous file may have changed
    sFig = SetTime(sFig, GlobalData.DataSet(iDS).Measures);
    sFig = SetFullTime(sFig);
    F = bst_memory('GetRecordingsValues', iDS, iChannels, 1:sFig.nTime);
    % Same as in figure_timeseries.m
    notValid = ~isfinite(F);
    if any(notValid(:))
        disp('BST> Error: The recordings contain NaN or +/-Inf values, replacing them with zeros. Please check your data files.');
        F(notValid) = 0;
    end
    % Units: same function as on the desktop
    % (without a copy of the recordings, they can be long)
    maxAbs = max(max(F(:)), -min(F(:)));
    [valScaled, sFig.factor, sFig.units] = bst_getunits(maxAbs, sFig.modality, sFig.file, GlobalData.DataSet(iDS).Measures.DisplayUnits); %#ok<ASGLU>
    Figs = List();
    Figs{i} = sFig;
    List(Figs);
    % Result
    result.figure   = sFig;
    result.channels = {GlobalData.DataSet(iDS).Channel(iChannels).Name};
    result.isGFP    = logical(bst_get('DisplayGFP')) && ~strcmpi(GlobalData.DataSet(iDS).Measures.DataType, 'stat') && (length(iChannels) > 1);
    F = F * sFig.factor;
    [result.values, bin] = bst_web('AddArray', {}, single(F));
end


%% ===== LOAD RECORDINGS =====
% The continuous files are loaded at the page of the figure
function iDS = LoadData(DataFile, sFig)
    global GlobalData;
    if ~file_exist(file_fullpath(DataFile))
        error('BstWeb:FileRemoved', ['This file does not exist anymore: ' DataFile]);
    end
    iDS = bst_memory('GetDataSetData', DataFile);
    if isempty(iDS)
        iDS = bst_memory('LoadDataFile', DataFile);
        if isempty(iDS)
            error(['Could not load file: ' DataFile]);
        end
    end
    iDS = iDS(1);
    CheckPage(iDS, sFig);
    if isempty(GlobalData.DataSet(iDS).Measures.F)
        bst_memory('LoadRecordingsMatrix', iDS);
    end
end

function CheckPage(iDS, sFig)
    global GlobalData;
    if sFig.isRaw && (abs(GlobalData.DataSet(iDS).Measures.Time(1) - sFig.timeStart) > 1e-6)
        ChangePage(iDS, sFig.timeStart);
    end
end


%% ===== SET PAGE =====
% Continuous files: same rules as panel_record('ReloadRecordings')
function result = SetPage(id, startTime) %#ok<DEFNU>
    global GlobalData;
    sFig = GetFigure(id);
    iDS  = LoadData(sFig.dataFile, sFig);
    ChangePage(iDS, startTime);
    page = GlobalData.DataSet(iDS).Measures.Time;
    UpdatePage(page);
    result = struct('timeStart', page(1), 'timeStop', page(2));
end

function ChangePage(iDS, startTime)
    global GlobalData;
    Time = GlobalData.FullTimeWindow.Epochs(GlobalData.FullTimeWindow.CurrentEpoch).Time;
    nPage  = min(GlobalData.DataSet(iDS).Measures.NumberOfSamples, length(Time));
    iStart = bst_closest(startTime, Time);
    iStart = max(1, min(iStart, length(Time) - nPage + 1));
    newWindow = Time([iStart, iStart + nPage - 1]);
    if ~isequal(newWindow, GlobalData.DataSet(iDS).Measures.Time)
        GlobalData.UserTimeWindow.Time            = newWindow;
        GlobalData.UserTimeWindow.NumberOfSamples = nPage;
        GlobalData.UserTimeWindow.CurrentTime     = bst_saturate(GlobalData.UserTimeWindow.CurrentTime, newWindow);
        GlobalData.DataSet(iDS).Measures.Time            = newWindow;
        GlobalData.DataSet(iDS).Measures.NumberOfSamples = nPage;
        for iRes = 1:length(GlobalData.DataSet(iDS).Results)
            if ~isempty(GlobalData.DataSet(iDS).Results(iRes).ImagingKernel)
                GlobalData.DataSet(iDS).Results(iRes).Time            = newWindow;
                GlobalData.DataSet(iDS).Results(iRes).NumberOfSamples = nPage;
            end
        end
        bst_memory('LoadRecordingsMatrix', iDS);
    end
end


%% ===== VIEW SURFACE DATA =====
function ViewSurfaceData(iDS, SurfaceFile, OverlayFile, Modality, isNewFigure, id) %#ok<DEFNU>
    global GlobalData;
    if (nargin < 6)
        id = 0;
    end
    % Only the sources on a surface for the moment
    iResult = [];
    if ismember(file_gettype(OverlayFile), {'results', 'link'})
        iResult = bst_memory('GetResultInDataSet', iDS, OverlayFile);
    end
    if isempty(iResult) || ~strcmpi(GlobalData.DataSet(iDS).Results(iResult).HeadModelType, 'surface') || strcmpi(file_gettype(SurfaceFile), 'subjectimage')
        bst_web('NotAvailable', 'This type of map');
        return;
    end
    sRes  = GlobalData.DataSet(iDS).Results(iResult);
    sSurf = bst_memory('LoadSurface', SurfaceFile);
    % LoadSurface may have unloaded the data
    [iDS, iResult] = LoadResults(OverlayFile);
    % Number of values
    nVertices = size(sSurf.Vertices, 1);
    iAtlas    = ~isempty(sRes.Atlas) && ~isempty(sRes.Atlas.Scouts);
    nValues   = size(bst_memory('GetResultsValues', iDS, iResult, [], 1), 1);
    if iAtlas && (nValues ~= length(sRes.Atlas.Scouts))
        bst_error(sprintf('Number of sources (%d) is different from number of scouts (%d).\n\nPlease compute the sources again.', nValues, length(sRes.Atlas.Scouts)), 'Data mismatch', 0);
        return;
    elseif ~iAtlas && (nValues ~= nVertices)
        bst_error(sprintf('Number of sources (%d) is different from number of vertices (%d).\n\nPlease compute the sources again.', nValues, nVertices), 'Data mismatch', 0);
        return;
    end
    % Description
    sFig = GetTemplate('surface', []);
    sFig = SetTime(sFig, GlobalData.DataSet(iDS).Results(iResult));
    sFig.isRaw       = isequal(GlobalData.DataSet(iDS).Measures.DataType, 'raw');
    sFig             = SetFullTime(sFig);
    sFig.file        = OverlayFile;
    sFig.dataFile    = file_short(GlobalData.DataSet(iDS).DataFile);
    sFig.surfaceFile = file_short(SurfaceFile);
    sFig.modality    = Modality;
    figName = GetFigureName(GlobalData.DataSet(iDS).StudyFile, GlobalData.DataSet(iDS).SubjectFile, GlobalData.DataSet(iDS).DataFile, OverlayFile);
    if isempty(Modality)
        sFig.title = ['3D: ' figName];
    else
        sFig.title = [Modality '/3D: ' figName];
    end
    sFig = AddSurfaceOptions(sFig, sSurf);
    % Default display of the cortex: same as in view_surface_data.m
    if strcmpi(sSurf.Name, 'Cortex')
        sDefault = bst_get('DefaultSurfaceDisplay');
        sFig.showSulci = logical(sDefault.SurfShowSulci);
        sFig.smooth    = sDefault.SurfSmoothValue;
    end
    % Colormap and units: same rules as in panel_surface.m
    if ~isempty(sRes.ColormapType)
        sFig.colormapType = sRes.ColormapType;
    else
        sFig.colormapType = 'source';
    end
    sFig = SetMaximum(sFig, iDS, iResult);
    AddFigure(sFig, isNewFigure, id);
end

% Limits of the map: same rules as in panel_surface('UpdateSurfaceData') and bst_colormaps('ConfigureColorbar')
function sFig = SetMaximum(sFig, iDS, iResult)
    global GlobalData;
    sRes = GlobalData.DataSet(iDS).Results(iResult);
    if strcmpi(sFig.colormapType, 'time')
        sFig.dataMinMax = double(sRes.Time([1,end]));
        if (sFig.dataMinMax(1) == sFig.dataMinMax(2))
            sFig.dataMinMax(2) = sFig.dataMinMax(2) + 0.001;
        end
        if (max(abs(sFig.dataMinMax)) > 2)
            sFig.factor = 1;
            sFig.units  = 's';
        else
            sFig.factor = 1000;
            sFig.units  = 'ms';
        end
        return;
    end
    sFig.dataMinMax = double(full(bst_memory('GetResultsMaximum', iDS, iResult)));
    if strcmpi(sFig.colormapType, 'percent')
        sFig.factor = 1;
        sFig.units  = '%';
        return;
    end
    if ~isempty(strfind(lower(sFig.file), 'sloreta')) || ~isempty(strfind(lower(sRes.Function), 'sloreta'))
        DataType = 'sloreta';
    else
        DataType = 'source';
    end
    [valScaled, sFig.factor, sFig.units] = bst_getunits(max(abs(sFig.dataMinMax)), DataType, '', sRes.DisplayUnits); %#ok<ASGLU>
end


%% ===== VIEW SURFACE =====
function ViewSurface(SurfaceFile, SurfAlpha, SurfColor, isNewFigure) %#ok<DEFNU>
    sSurf = bst_memory('LoadSurface', SurfaceFile);
    if isempty(sSurf) || isempty(sSurf.Faces)
        bst_error(['Could not load surface: ' SurfaceFile], 'View surface', 0);
        return;
    end
    sFig = GetTemplate('surface', []);
    sFig.file        = file_short(SurfaceFile);
    sFig.surfaceFile = sFig.file;
    sSubject = bst_get('SurfaceFile', SurfaceFile);
    if ~isempty(sSubject)
        sFig.title = ['3D: ' sSubject.Name];
    else
        sFig.title = '3D: ';
    end
    sFig = AddSurfaceOptions(sFig, sSurf);
    if ~isempty(SurfAlpha)
        sFig.surfAlpha = SurfAlpha;
    end
    if ~isempty(SurfColor)
        sFig.anatomyColor = [0.75 * SurfColor; SurfColor];
    end
    AddFigure(sFig, isNewFigure);
end


%% ===== SURFACE OPTIONS =====
function sFig = AddSurfaceOptions(sFig, sSurf)
    sDefault = bst_get('DefaultSurfaceDisplay');
    sTess    = db_template('TessInfo');
    sFig.surfaceType   = sSurf.Name;
    sFig.nVertices     = size(sSurf.Vertices, 1);
    sFig.nFaces        = size(sSurf.Faces, 1);
    sFig.surfAlpha     = sTess.SurfAlpha;
    sFig.anatomyColor  = sTess.AnatomyColor([1,end],:);
    if ~isempty(sSurf.Color)
        sFig.anatomyColor = [0.75 * sSurf.Color(1,:); sSurf.Color(1,:)];
    end
    sFig.showSulci     = logical(sTess.SurfShowSulci);
    sFig.smooth        = sTess.SurfSmoothValue;
    sFig.dataThreshold = sDefault.DataThreshold;
    sFig.dataAlpha     = sDefault.DataAlpha;
    sFig.dataMinMax    = [];
    sFig.colormapType  = '';
    % Orientation of the standard views: see figure_3d('SetStandardView')
    R = eye(3);
    sSubject = bst_get('SurfaceFile', sSurf.FileName);
    if ~isempty(sSubject) && ~isempty(sSubject.Anatomy) && ~isempty(sSubject.iAnatomy)
        try
            sMri = load(file_fullpath(sSubject.Anatomy(sSubject.iAnatomy).FileName), 'NCS', 'SCS', 'Comment');
            Transf = cs_convert(sMri, 'scs', 'mni');
            if ~isempty(Transf)
                R = [0 1 0; -1 0 0; 0 0 1] * Transf(1:3,1:3);
            end
        catch
            disp(['BST> Could not read the orientation of the MRI for surface: ' sSurf.FileName]);
        end
    end
    sFig.viewRotation = R;
end


%% ===== LOAD SOURCES =====
function [iDS, iResult] = LoadResults(ResultsFile)
    global GlobalData;
    % Name of the files on the disk: a link contains two file names
    if strcmpi(file_gettype(ResultsFile), 'link')
        [KernelFile, DataFile] = file_resolve_link(ResultsFile);
        files = {KernelFile, DataFile};
    else
        files = {file_fullpath(ResultsFile)};
    end
    if ~all(cellfun(@(c)file_exist(c), files))
        error('BstWeb:FileRemoved', ['This file does not exist anymore: ' ResultsFile]);
    end
    [iDS, iResult] = bst_memory('GetDataSetResult', ResultsFile);
    if isempty(iResult)
        [iDS, iResult] = bst_memory('LoadResultsFile', ResultsFile);
        if isempty(iResult)
            error(['Could not load file: ' ResultsFile]);
        end
    end
    if isempty(GlobalData.DataSet(iDS).Results(iResult).ImageGridAmp) && isempty(GlobalData.DataSet(iDS).Results(iResult).ImagingKernel)
        bst_memory('LoadResultsMatrix', iDS, iResult);
    end
    if ~isempty(GlobalData.DataSet(iDS).Results(iResult).ImagingKernel) && isempty(GlobalData.DataSet(iDS).Measures.F)
        bst_memory('LoadRecordingsMatrix', iDS);
    end
end


%% ===== GET MAP =====
function [result, bin] = GetMap(id, iFirst, iLast) %#ok<DEFNU>
    global GlobalData;
    sFig = GetFigure(id);
    [iDS, iResult] = LoadResults(sFig.file);
    CheckPage(iDS, sFig);
    % With a kernel, the maximum depends on the recordings: page of the continuous file, bad channels
    if ~isempty(GlobalData.DataSet(iDS).Results(iResult).ImagingKernel)
        sFig = SetMaximum(sFig, iDS, iResult);
        UpdateFigure(sFig);
    end
    nTime  = GlobalData.DataSet(iDS).Results(iResult).NumberOfSamples;
    iFirst = max(1, min(round(iFirst), nTime));
    iLast  = max(iFirst, min(round(iLast), nTime));
    Values = bst_memory('GetResultsValues', iDS, iResult, [], iFirst:iLast);
    % One value for each scout: copy it to all the vertices of the scout
    sAtlas = GlobalData.DataSet(iDS).Results(iResult).Atlas;
    ValuesScout = [];
    if ~isempty(sAtlas) && ~isempty(sAtlas.Scouts)
        ValuesScout = Values;
        % NaN: these vertices are not in a scout, they do not change the limits of the colormap
        Values = nan(sFig.nVertices, size(ValuesScout, 2), 'single');
        for i = 1:length(sAtlas.Scouts)
            Values(sAtlas.Scouts(i).Vertices, :) = repmat(single(full(ValuesScout(i,:))), length(sAtlas.Scouts(i).Vertices), 1);
        end
    end
    result = struct('first', iFirst, 'last', iLast, 'dataMinMax', sFig.dataMinMax, 'factor', sFig.factor, 'units', sFig.units);
    [result.values, bin] = bst_web('AddArray', {}, single(full(Values)));
    % The limits of the colormap depend on all the scouts, even if another scout covers them
    if ~isempty(ValuesScout)
        [result.scouts, bin] = bst_web('AddArray', bin, single(full(ValuesScout)));
    end
end


%% ===== GET SURFACE =====
function [result, bin] = GetSurface(SurfaceFile) %#ok<DEFNU>
    sSurf = bst_memory('LoadSurface', SurfaceFile);
    if isempty(sSurf)
        error(['Could not load surface: ' SurfaceFile]);
    end
    if isequal(size(sSurf.SulciMap(:)), [size(sSurf.Vertices,1), 1])
        SulciMap = sSurf.SulciMap(:);
    else
        SulciMap = zeros(size(sSurf.Vertices,1), 1);
    end
    result = struct('file', SurfaceFile);
    [result.vertices, bin] = bst_web('AddArray', {},  single(sSurf.Vertices'));
    [result.faces,    bin] = bst_web('AddArray', bin, uint32(sSurf.Faces' - 1));
    [result.sulci,    bin] = bst_web('AddArray', bin, uint8(SulciMap > 0));
    % Hemisphere of each vertex: 0=unknown, 1=left, 2=right
    hemi = zeros(size(sSurf.Vertices,1), 1);
    [rH, lH, isConnected] = tess_hemisplit(sSurf);
    if ~isConnected
        hemi(lH) = 1;
        hemi(rH) = 2;
    end
    [result.hemisphere, bin] = bst_web('AddArray', bin, uint8(hemi));
end


%% ===== SMOOTH SURFACE =====
% Same as figure_3d('SmoothSurface')
function [result, bin] = GetSmooth(SurfaceFile, smoothValue) %#ok<DEFNU>
    sSurf = bst_memory('LoadSurface', SurfaceFile);
    Vertices = sSurf.Vertices;
    if (smoothValue > 0) && ~all(Vertices(:,3) == Vertices(1,3))
        iVertices = [];
        iAtlas = find(strcmpi('Structures', {sSurf.Atlas.Name}));
        if ~isempty(iAtlas)
            iScouts = ismember({sSurf.Atlas(iAtlas).Scouts.Label}, {'lh', '01_Lhemi L', 'Cortex L', 'rh', '01_Rhemi R', 'Cortex R', 'Cortex', 'Cerebellum L','LCer','Cerebellum R','RCer', 'Cerebellum'});
            iVertices = [sSurf.Atlas(iAtlas).Scouts(iScouts).Vertices];
        end
        if isempty(iVertices)
            iVertices = 1:length(Vertices);
        end
        nIterations = ceil(300 * smoothValue * length(iVertices) / 100000);
        Vertices(iVertices,:) = tess_smooth(Vertices(iVertices,:), smoothValue, nIterations, sSurf.VertConn(iVertices,iVertices), 1);
    end
    result = struct('file', SurfaceFile, 'smooth', smoothValue);
    [result.vertices, bin] = bst_web('AddArray', {}, single(Vertices'));
end


%% ===== GET COLORMAP =====
function [result, bin] = GetColormap(ColormapType) %#ok<DEFNU>
    sColormap = bst_colormaps('GetColormap', ColormapType);
    result = struct(...
        'type',             ColormapType, ...
        'name',             sColormap.Name, ...
        'isAbsoluteValues', logical(sColormap.isAbsoluteValues), ...
        'isRealMin',        logical(sColormap.isRealMin), ...
        'maxMode',          sColormap.MaxMode, ...
        'minValue',         sColormap.MinValue, ...
        'maxValue',         sColormap.MaxValue, ...
        'displayColorbar',  logical(sColormap.DisplayColorbar));
    [result.colors, bin] = bst_web('AddArray', {}, single(sColormap.CMap'));
end
