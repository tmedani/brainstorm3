function varargout = bst_web_link( varargin )
% BST_WEB_LINK: Links between the figures of the web interface: same rules as the figures of the desktop.
%
% USAGE:  bst_web_link('SendChanges')               : Current time, page and selected channels, if they changed
%     s = bst_web_link('GetState')
%         bst_web_link('SetSelectedRows', names)     : Channels selected in all the figures
%         bst_web_link('SetBad', id, names, mode)    : mode={'bad','only','good'}, see FigureKeyPressedCallback in figure_timeseries.m
%         bst_web_link('ViewSelected', id, names)    : New figure with the selected channels
%         bst_web_link('ViewRelated', id, target)    : target={'recordings','results'}
%         bst_web_link('Navigate', id, action)       : Next or previous file: same actions as in bst_navigator.m
%         bst_web_link('SetOptions', id, options)    : Keep the display options of a figure
%
% The time, the page and the selected channels are the ones of Brainstorm (GlobalData), as for the
% figures of the desktop: all the functions of Brainstorm can read and change them.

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


%% ===== GET STATE =====
% State shared by all the figures
function s = GetState()
    global GlobalData;
    s = struct('time', [], 'page', [], 'channels', {{}});
    if ~isempty(GlobalData.UserTimeWindow.CurrentTime)
        s.time = GlobalData.UserTimeWindow.CurrentTime;
    end
    iDS = bst_memory('GetRawDataSet');
    if ~isempty(iDS)
        s.page = GlobalData.DataSet(iDS(1)).Measures.Time([1, end]);
    end
    if ~isempty(GlobalData.DataViewer.SelectedRows)
        s.channels = reshape(cellstr(GlobalData.DataViewer.SelectedRows), 1, []);
    end
end


%% ===== SEND CHANGES =====
function SendChanges() %#ok<DEFNU>
    persistent sLast;
    s = GetState();
    if isequal(s, sLast)
        return;
    end
    if ~isempty(s.page)
        bst_web_figure('UpdatePage', s.page);
    end
    sLast = s;
    bst_web('Send', 'sync', s);
end


%% ===== SELECTED CHANNELS =====
function SetSelectedRows(names) %#ok<DEFNU>
    bst_figures('SetSelectedRows', names);
end


%% ===== GOOD AND BAD CHANNELS =====
function SetBad(id, names, mode) %#ok<DEFNU>
    global GlobalData;
    CheckReadOnly();
    [sFig, iDS] = GetRecordings(id);
    iChannels = bst_web_figure('GetChannels', iDS, sFig.modality, sFig.rowNames);
    allNames  = cellfun(@(c)strrep(c, ' ', ''), {GlobalData.DataSet(iDS).Channel(iChannels).Name}, 'UniformOutput', 0);
    names     = cellfun(@(c)strrep(c, ' ', ''), names, 'UniformOutput', 0);
    iSelect   = iChannels(ismember(lower(allNames), lower(names)));
    ChannelFlag = GlobalData.DataSet(iDS).Measures.ChannelFlag;
    if strcmpi(mode, 'good')
        ChannelFlag = ones(size(ChannelFlag));
    else
        % Nothing selected, or nothing left to display
        if isempty(iSelect) || (length(iSelect) == length(iChannels))
            return;
        end
        if strcmpi(mode, 'only')
            ChannelFlag(iChannels) = -1;
            ChannelFlag(iSelect)   = 1;
        else
            ChannelFlag(iSelect) = -1;
        end
    end
    panel_channel_editor('UpdateChannelFlag', GlobalData.DataSet(iDS).DataFile, ChannelFlag);
    if ~strcmpi(mode, 'good')
        bst_figures('SetSelectedRows', []);
    end
    bst_web('Send', 'data', struct('file', sFig.dataFile));
end

function CheckReadOnly()
    if bst_get('ReadOnly')
        error('BstWeb:ReadOnly', 'This protocol is open in read-only mode: it cannot be modified.');
    end
end


%% ===== RECORDINGS OF A FIGURE =====
function [sFig, iDS] = GetRecordings(id)
    sFig = bst_web_figure('GetFigure', id);
    if isempty(sFig.dataFile)
        error('There are no recordings associated with this figure.');
    end
    iDS = bst_web_figure('LoadData', sFig.dataFile, sFig);
end


%% ===== VIEW SELECTED CHANNELS =====
% Same as DisplayDataSelectedChannels in figure_timeseries.m
function ViewSelected(id, names) %#ok<DEFNU>
    sFig = bst_web_figure('GetFigure', id);
    bst_figures('SetSelectedRows', []);
    if ~isempty(sFig.dataFile) && ~isempty(names)
        view_timeseries(sFig.dataFile, sFig.modality, names);
    end
end


%% ===== VIEW RELATED FILE =====
function ViewRelated(id, target) %#ok<DEFNU>
    sFig = bst_web_figure('GetFigure', id);
    if isempty(sFig.dataFile)
        return;
    end
    switch lower(target)
        case 'recordings'
            view_timeseries(sFig.dataFile, sFig.modality);
        case 'results'
            % Same as ViewResults in bst_figures.m
            [sStudy, iStudy, iResults] = bst_get('ResultsForDataFile', sFig.dataFile); %#ok<ASGLU>
            if isempty(iResults)
                java_dialog('warning', 'No sources computed for this file.', 'View sources');
                return;
            end
            files = {sStudy.Result(iResults).FileName};
            if ~isempty(sFig.modality)
                files = files(~cellfun(@(c)isempty(strfind(c, ['_' sFig.modality '_'])), files)); %#ok<STREMP>
                if isempty(files)
                    java_dialog('warning', ['No sources computed for modality "' sFig.modality '".'], 'View sources');
                    return;
                end
            end
            view_surface_data([], files{1}, sFig.modality);
        otherwise
            error(['Unknown target: ' target]);
    end
end


%% ===== NAVIGATE =====
% Next or previous file for all the figures that show the same recordings.
% Same rules as DbNavigation in bst_navigator.m
function Navigate(id, action) %#ok<DEFNU>
    global GlobalData;
    sFig = bst_web_figure('GetFigure', id);
    oldFile = sFig.dataFile;
    if isempty(oldFile) || sFig.isRaw
        return;
    end
    newFile = GetNextFile(oldFile, lower(action));
    if isempty(newFile)
        return;
    end
    bst_progress('start', 'Database navigator', 'Switching to the next file...');
    [sOldStudy, iOldStudy] = bst_get('DataFile', oldFile); %#ok<ASGLU>
    [sNewStudy, iNewStudy, iNewData] = bst_get('DataFile', newFile);
    sSubject = bst_get('Subject', sNewStudy.BrainStormSubject);
    % New file of each figure, before any change
    Figs = bst_web_figure('GetAll');
    Figs = Figs(cellfun(@(c)file_compare(c.dataFile, oldFile), Figs));
    newFiles    = cell(1, length(Figs));
    newSurfaces = cell(1, length(Figs));
    for i = 1:length(Figs)
        if strcmpi(Figs{i}.kind, 'timeseries')
            newFiles{i} = newFile;
        else
            newFiles{i} = GetNextResults(Figs{i}.file, oldFile, iOldStudy, newFile, sNewStudy, iNewStudy);
            % Same type of surface for another subject
            field = ['i' Figs{i}.surfaceType];
            if isfield(sSubject, field) && ~isempty(sSubject.(field))
                newSurfaces{i} = sSubject.Surface(sSubject.(field)).FileName;
            else
                newSurfaces{i} = Figs{i}.surfaceFile;
            end
        end
    end
    panel_protocols('SelectNode', [], sNewStudy.Data(iNewData).FileName);
    % The new file may have another time definition: load it alone, then come back to the same time
    curTime = GlobalData.UserTimeWindow.CurrentTime;
    iOldDS = bst_memory('GetDataSetData', oldFile);
    if ~isempty(iOldDS)
        bst_memory('UnloadDataSets', iOldDS);
    end
    for i = 1:length(Figs)
        if isempty(newFiles{i})
            bst_web_figure('Close', Figs{i}.id);
        elseif strcmpi(Figs{i}.kind, 'timeseries')
            iDS = bst_memory('LoadDataFile', newFiles{i});
            if isempty(iDS)
                break;
            end
            bst_web_figure('ViewTimeseries', iDS(1), newFiles{i}, Figs{i}.modality, Figs{i}.rowNames, 0, Figs{i}.id);
        else
            iDS = bst_memory('LoadResultsFile', newFiles{i});
            if isempty(iDS)
                break;
            end
            bst_web_figure('ViewSurfaceData', iDS(1), newSurfaces{i}, newFiles{i}, Figs{i}.modality, 0, Figs{i}.id);
        end
    end
    TimeWindow = GlobalData.UserTimeWindow.Time;
    if ~isempty(curTime) && ~isempty(TimeWindow) && (curTime >= TimeWindow(1)) && (curTime <= TimeWindow(2))
        panel_time('SetCurrentTime', curTime);
    end
    bst_progress('stop');
end


%% ===== GET NEXT FILE =====
function newFile = GetNextFile(DataFile, action)
    newFile = '';
    if ~isempty(strfind(action, 'next')) %#ok<STREMP>
        move = 1;
    else
        move = -1;
    end
    [sStudy, iStudy, iData] = bst_get('DataFile', DataFile); %#ok<ASGLU>
    if isempty(iData)
        return;
    end
    [sSubject, iSubject] = bst_get('Subject', sStudy.BrainStormSubject);
    switch regexprep(action, 'next|previous', '')
        case 'data'
            % Trials of the same group first
            groups = cellfun(@str_remove_parenth, {sStudy.Data.Comment}, 'UniformOutput', 0);
            groups(cellfun(@isempty, groups)) = {''};
            isGroup = strcmp(groups, groups{iData});
            if (move == 1)
                iNew = iData + find(isGroup(iData+1:end), 1, 'first');
            else
                iNew = find(isGroup(1:iData-1), 1, 'last');
            end
            if isempty(iNew)
                iNew = iData + move;
            end
            if (iNew < 1) || (iNew > length(sStudy.Data))
                return;
            end
            sNew = sStudy.Data(iNew);
        case 'condition'
            conditions = bst_get('ConditionsForSubject', sStudy.BrainStormSubject);
            iNew = find(strcmp(conditions, sStudy.Condition{1}), 1) + move;
            if isempty(iNew) || (iNew < 1) || (iNew > length(conditions))
                return;
            end
            sNew = GetFirstFile(bst_fullfile(sSubject.Name, conditions{iNew}));
        case 'subject'
            ProtocolSubjects = bst_get('ProtocolSubjects');
            iNew = iSubject + move;
            if (iNew < 1) || (iNew > length(ProtocolSubjects.Subject))
                return;
            end
            sNew = GetFirstFile(bst_fullfile(ProtocolSubjects.Subject(iNew).Name, sStudy.Condition{:}));
        otherwise
            error(['Invalid action: ' action]);
    end
    % Cannot switch to a continuous file
    if ~isempty(sNew) && ~strcmpi(sNew.DataType, 'raw')
        newFile = sNew.FileName;
    end
end

function sData = GetFirstFile(conditionPath)
    sData  = [];
    sStudy = bst_get('StudyWithCondition', conditionPath);
    if ~isempty(sStudy) && ~isempty(sStudy(1).Data)
        sData = sStudy(1).Data(1);
    end
end

% Sources at the same position in the list of the new file
function newFile = GetNextResults(ResultsFile, oldFile, iOldStudy, DataFile, sNewStudy, iNewStudy)
    newFile = '';
    [sOldStudy, tmp, iOld] = bst_get('ResultsForDataFile', oldFile, iOldStudy); %#ok<ASGLU>
    [tmp, tmp, iNew] = bst_get('ResultsForDataFile', DataFile, iNewStudy); %#ok<ASGLU>
    if isempty(iOld)
        return;
    end
    k = find(file_compare({sOldStudy.Result(iOld).FileName}, ResultsFile), 1);
    if ~isempty(k) && (k <= length(iNew))
        newFile = sNewStudy.Result(iNew(k)).FileName;
    end
end


%% ===== SET OPTIONS =====
% The page keeps its options here: they are still there after a reload of the page.
% The last values are the default ones for the next figures, as in panel_surface.m and figure_timeseries.m
function SetOptions(id, options) %#ok<DEFNU>
    sFig = bst_web_figure('GetFigure', id);
    bst_web_figure('SetView', id, options);
    if strcmpi(sFig.kind, 'timeseries')
        if options.isColumn
            bst_set('TSDisplayMode', 'column');
        else
            bst_set('TSDisplayMode', 'butterfly');
        end
        bst_set('FlipYAxis', double(options.isFlipY));
    else
        sDefault = bst_get('DefaultSurfaceDisplay');
        if ~isempty(sFig.dataMinMax)
            sDefault.DataThreshold = options.threshold;
            sDefault.DataAlpha     = options.dataAlpha;
        end
        if strcmpi(sFig.surfaceType, 'Cortex')
            sDefault.SurfShowSulci   = double(options.isSulci);
            sDefault.SurfSmoothValue = options.smooth;
        end
        bst_set('DefaultSurfaceDisplay', sDefault);
    end
end
