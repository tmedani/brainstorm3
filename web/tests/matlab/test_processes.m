function test_processes(OutFile, names, FileB)
% TEST_PROCESSES: Runs the processes used by the tutorials on simulated data, and saves all the results.
%
% USAGE:  test_processes(OutFile)              : All the processes
%         test_processes(OutFile, names)       : Only some of them (cell-array)
%         test_processes('compare', FileA, FileB)
%
% DESCRIPTION:
%     Run it one time in the desktop version and one time in the web version, then compare the two files:
%     the results must be the same. No download. SPM12 is needed for "epileptogenicity".
%     In server mode (brainstorm server), the desktop version uses another formula for the normals of the surfaces (tess_normals.m):
%     the positions after "headpoints_refine" and "channel_project" differ by less than 0.1 mm.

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

if strcmp(OutFile, 'compare')
    Compare(names, FileB);
    return;
end
if (nargin < 2)
    names = {};
end
global GlobalData;
Results = struct();
sData = CreateData();
steps = GetSteps();
% Files saved by the previous steps
v = sData;
for iStep = 1:size(steps, 1)
    name = steps{iStep, 1};
    if ~isempty(names) && ~ismember(name, names)
        continue;
    end
    t = tic;
    % The ICA functions of EEGLAB select an old random generator
    rng('default');
    rng(1);
    bst_report('Start');
    msg = '';
    sOut = [];
    try
        sOut = steps{iStep, 2}(v);
    catch e
        msg = getReport(e, 'extended', 'hyperlinks', 'off');
    end
    reports = GlobalData.ProcessReports.Reports;
    if ~isempty(reports)
        for i = find(strcmpi(reports(:,1), 'error'))'
            msg = [msg, ' ', reports{i,4}]; %#ok<AGROW>
        end
    end
    % Kept for the next steps
    if (size(steps, 2) > 2) && ~isempty(steps{iStep, 3})
        v.(steps{iStep, 3}) = sOut;
    end
    Results.(name) = struct('error', strtrim(msg), 'files', {ReadFiles(sOut)}, 'time', toc(t));
    nFiles = length(Results.(name).files);
    if any(cellfun(@IsEmpty, Results.(name).files))
        msg = [msg, ' The file does not contain any value.']; %#ok<AGROW>
        Results.(name).error = strtrim(msg);
    end
    % The tuning curves are only displayed
    if isempty(msg) && ((nFiles > 0) || strcmp(name, 'tuning_curves'))
        fprintf('PROCESS %-28s ok   %3d file(s) %6.1f s\n', name, nFiles, toc(t));
    else
        fprintf('PROCESS %-28s FAIL %3d file(s) %6.1f s : %s\n', name, nFiles, toc(t), strrep(strtrim(msg), newline, ' | '));
    end
end
save(OutFile, 'Results', '-v7.3');
end


%% ===== CONTENT OF THE FILES =====
function files = ReadFiles(sOut)
    files = {};
    if isstruct(sOut) && isfield(sOut, 'FileName')
        for i = 1:length(sOut)
            FileName = sOut(i).FileName;
            if strncmp(FileName, 'link|', 5)
                FileMat = in_bst_results(FileName, 1);
            else
                FileMat = load(file_fullpath(FileName));
            end
            % Raw file: read all the values
            if isfield(FileMat, 'F') && isstruct(FileMat.F)
                ChannelMat = in_bst_channel(sOut(i).ChannelFile);
                FileMat.Values = in_fread(FileMat.F, ChannelMat, 1, []);
                FileMat.Events = rmfield(FileMat.F.events, intersect({'reactTimes', 'notes', 'hed'}, fieldnames(FileMat.F.events)));
                FileMat = rmfield(FileMat, 'F');
            end
            % The names of the files and the dates are not the same
            FileMat = rmfield(FileMat, intersect({'History', 'DataFile', 'HeadModelFile', 'SurfaceFile', 'ParentFiles', 'Options', 'Filename'}, fieldnames(FileMat)));
            if ~isempty(sOut(i).ChannelFile) && exist(file_fullpath(sOut(i).ChannelFile), 'file')
                ChannelMat = in_bst_channel(sOut(i).ChannelFile);
                FileMat.Channel   = ChannelMat.Channel;
                FileMat.Projector = ChannelMat.Projector;
                FileMat.HeadPoints = ChannelMat.HeadPoints;
            end
            files{i} = FileMat; %#ok<AGROW>
        end
    elseif ~isempty(sOut)
        files = {sOut};
    end
end


%% ===== FILE WITHOUT VALUES =====
function res = IsEmpty(FileMat)
    names = {'TF', 'ImageGridAmp', 'ImagingKernel', 'F', 'Values', 'Value', 'tmap', 'Vertices', 'Cube', 'Dipole', 'Gain', 'NoiseCov'};
    names = names(isfield(FileMat, names));
    res = false;
    for i = 1:length(names)
        val = FileMat.(names{i});
        res = isempty(val) || (isnumeric(val) && all(isnan(val(:)) | (val(:) == 0)));
        if ~res
            return;
        end
    end
end


%% ===== COMPARE TWO FILES =====
function Compare(FileA, FileB)
    % Objects of SPM
    old = warning('off', 'all');
    cleanup = onCleanup(@()warning(old));
    A = load(FileA); A = A.Results;
    B = load(FileB); B = B.Results;
    names = union(fieldnames(A), fieldnames(B), 'stable')';
    nDiff = 0;
    for name = names
        if ~isfield(A, name{1}) || ~isfield(B, name{1})
            fprintf('COMPARE %-20s DIFFERENT: only in one file\n', name{1});
            nDiff = nDiff + 1;
            continue;
        end
        a = A.(name{1});
        b = B.(name{1});
        if ~strcmp(a.error, b.error)
            fprintf('COMPARE %-20s DIFFERENT messages: "%s" / "%s"\n', name{1}, a.error, b.error);
            nDiff = nDiff + 1;
            continue;
        end
        % Two empty files are equal, but this is not a correct result
        isEmpty = cellfun(@IsEmpty, a.files);
        if any(isEmpty)
            fprintf('COMPARE %-20s WITHOUT VALUES: %d of %d files\n', name{1}, nnz(isEmpty), length(isEmpty));
            nDiff = nDiff + 1;
            continue;
        end
        [d, where] = Difference(a.files, b.files, '');
        if (d > 1e-6) && strcmp(name{1}, 'ica_infomax')
            fprintf('COMPARE %-20s random start: %g\n', name{1}, d);
        elseif (d > 1e-6)
            fprintf('COMPARE %-20s DIFFERENT: %g in %s\n', name{1}, d, where);
            nDiff = nDiff + 1;
        elseif (d > 0)
            fprintf('COMPARE %-20s same values, relative difference %.1g in %s\n', name{1}, d, where);
        else
            fprintf('COMPARE %-20s equal (%d files)\n', name{1}, length(a.files));
        end
    end
    fprintf('COMPARE: %d processes, %d different\n', length(names), nDiff);
end

% Maximum relative difference, Inf if the type or the size is not the same
function [d, where] = Difference(a, b, name)
    d = 0;
    where = name;
    if isstruct(a) && isstruct(b)
        if ~isequal(size(a), size(b)) || ~isequal(sort(fieldnames(a)), sort(fieldnames(b)))
            d = Inf;
            return;
        end
        for i = 1:numel(a)
            % SPM: names of the temporary folders
            for f = setdiff(fieldnames(a), {'SPM'}, 'stable')'
                Add(a(i).(f{1}), b(i).(f{1}), [name '.' f{1}]);
            end
        end
    elseif iscell(a) && iscell(b)
        if ~isequal(size(a), size(b))
            d = Inf;
            return;
        end
        for i = 1:numel(a)
            Add(a{i}, b{i}, sprintf('%s{%d}', name, i));
        end
    elseif (isnumeric(a) || islogical(a)) && (isnumeric(b) || islogical(b))
        a = double(full(a));
        b = double(full(b));
        if ~isequal(size(a), size(b)) || ~isequal(isnan(a), isnan(b)) || ~isequal(a(isinf(a)), b(isinf(b)))
            d = Inf;
        elseif any(isfinite(a(:)))
            e = max(abs(a(isfinite(a)) - b(isfinite(b))));
            if (e > 0)
                d = e / max(abs(a(isfinite(a))));
            end
        end
    elseif ischar(a) && ischar(b)
        % Dates and names of files
        clean = @(c)regexprep(cellstr(c), {'\d{6}_\d{4}|\d\d-\w{3}-\d{4}|\d\d:\d\d:\d\d', '\S*[/\\]run_\w+'}, '');
        if ~isequal(clean(a), clean(b))
            d = Inf;
        end
    elseif ~isequal(a, b)
        d = Inf;
    end

    function Add(x, y, n)
        [dNew, whereNew] = Difference(x, y, n);
        if (dNew > d)
            d = dNew;
            where = whereNew;
        end
    end
end


%% ===== SIMULATED DATA =====
function v = CreateData()
    ProtocolName = 'WebProcesses';
    if ~isempty(bst_get('Protocol', ProtocolName))
        gui_brainstorm('DeleteProtocol', ProtocolName);
    end
    gui_brainstorm('CreateProtocol', ProtocolName, 1, 0);
    [tmp, iSubject] = db_add_subject('Subject01', [], 1, 0); %#ok<ASGLU>
    ChannelMat = in_bst_channel(fullfile(bst_get('BrainstormHomeDir'), 'defaults', 'eeg', 'ICBM152', 'channel_10-10_65.mat'));
    nEeg = length(ChannelMat.Channel);
    % Two more channels: eyes and heart
    for name = {'EOG', 'ECG'}
        ChannelMat.Channel(end+1) = ChannelMat.Channel(1);
        ChannelMat.Channel(end).Name = name{1};
        ChannelMat.Channel(end).Type = name{1};
        ChannelMat.Channel(end).Loc  = [];
    end
    % Head points: the sensors, and some points of the face
    loc = [ChannelMat.Channel(1:nEeg).Loc];
    extra = loc(:, 1:20) * .98;
    ChannelMat.HeadPoints.Loc   = extra;
    ChannelMat.HeadPoints.Label = repmat({'EXTRA'}, 1, 20);
    ChannelMat.HeadPoints.Type  = repmat({'EXTRA'}, 1, 20);
    n = length(ChannelMat.Channel);
    rng(3);
    DataMat = db_template('datamat');
    DataMat.ChannelFlag = ones(n, 1);
    DataMat.DataType    = 'recordings';
    DataMat.Device      = 'sim';
    DataMat.nAvg        = 1;
    topo = randn(nEeg, 1);
    % Two conditions, 8 trials
    v = struct();
    for c = {'A', 'B'}
        iStudy = db_add_condition('Subject01', ['Cond' c{1}]);
        db_set_channel(iStudy, ChannelMat, 2, 0);
        DataMat.Time = (-50:249) / 250;
        files = {};
        for i = 1:8
            F = randn(n, 300) * 1e-6;
            F(1:nEeg, :) = F(1:nEeg, :) + topo * exp(-((DataMat.Time - .15) / .05) .^ 2) * 2e-6 * (1 + strcmp(c{1}, 'A')) + topo * sin(2*pi*10*DataMat.Time + randn) * 5e-7;
            DataMat.F       = F;
            DataMat.Comment = sprintf('Cond%s (#%d)', c{1}, i);
            files{i} = db_add(iStudy, DataMat); %#ok<AGROW>
        end
        v.(c{1}) = files;
        % Sources
        NoiseCovMat = db_template('noisecovmat');
        NoiseCovMat.NoiseCov = eye(n) * 1e-12;
        NoiseCovMat.Comment  = 'Noise covariance';
        NoiseCovMat.nSamples = 600 * ones(n);
        import_noisecov(iStudy, NoiseCovMat, 1);
        bst_process('CallProcess', 'process_headmodel', files{1}, [], 'sourcespace', 1, 'eeg', 2);
        sKernel = bst_process('CallProcess', 'process_inverse_2018', files, [], 'output', 1, 'inverse', struct(...
            'Comment', 'MN: EEG', 'InverseMethod', 'minnorm', 'InverseMeasure', 'amplitude', 'SourceOrient', {{'fixed'}}, ...
            'Loose', 0.2, 'UseDepth', 1, 'WeightExp', 0.5, 'WeightLimit', 10, 'NoiseMethod', 'reg', 'NoiseReg', 0.1, ...
            'SnrMethod', 'fixed', 'SnrRms', 1e-6, 'SnrFixed', 3, 'ComputeKernel', 1, 'DataTypes', {{'EEG'}}));
        v.(['Src' c{1}]) = {sKernel.FileName};
    end
    % Continuous file, 60 s, with some events: blinks, stimulations, spikes
    fs = 500;
    DataMat.Time    = (0 : 60*fs-1) / fs;
    F = cumsum(randn(n, length(DataMat.Time)), 2);
    F = (F - movmean(F, fs, 2)) * 1e-6;
    blink = zeros(1, length(DataMat.Time));
    blink(1200:2100:end) = 1;
    blink = conv(blink, exp(-((-100:100) / 30) .^ 2), 'same');
    heart = zeros(1, length(DataMat.Time));
    heart(200:430:end) = 1;
    heart = conv(heart, exp(-((-30:30) / 5) .^ 2) - .4 * exp(-((-30:30) / 10) .^ 2), 'same');
    F(1:nEeg, :) = F(1:nEeg, :) + randn(nEeg, 1) * blink * 3e-5 + randn(nEeg, 1) * heart * 1e-5;
    F(end-1, :)  = F(end-1, :) + blink * 3e-4;
    F(end, :)    = F(end, :) + heart * 1e-3;
    DataMat.F       = F;
    DataMat.Comment = 'Continuous';
    iTrial = 1000 + (0:26) * 1000;
    events = {'Stim On 1', DataMat.Time(iTrial(1:3:end)); 'Stim On 2', DataMat.Time(iTrial(2:3:end)); 'Stim On 3', DataMat.Time(iTrial(3:3:end)); ...
              ['Spikes Channel ' ChannelMat.Channel(5).Name], sort(randperm(length(DataMat.Time) - 600, 600) + 300) / fs; ...
              ['Spikes Channel ' ChannelMat.Channel(9).Name], sort(randperm(length(DataMat.Time) - 600, 400) + 300) / fs};
    for i = 1:size(events, 1)
        sEvent = db_template('event');
        sEvent.label    = events{i,1};
        sEvent.color    = [0 1 0];
        sEvent.epochs   = ones(1, length(events{i,2}));
        sEvent.times    = events{i,2};
        sEvent.select   = 1;
        DataMat.Events(i) = sEvent;
    end
    RawFile = fullfile(bst_get('BrainstormUserDir'), 'processes.bst');
    export_data(DataMat, ChannelMat, RawFile, 'BST-BIN');
    v.Raw   = import_raw({RawFile}, 'BST-BIN', iSubject, db_template('ImportOptions'));
    v.Names = {ChannelMat.Channel.Name};
    v.Seeg  = CreateSeeg();
end

% Two files: baseline, and seizure with a fast activity on 4 contacts after 0 s
function files = CreateSeeg()
    sSubject   = bst_get('Subject', 0);
    sCortex    = in_tess_bst(sSubject.Surface(sSubject.iCortex).FileName);
    iVert      = round(linspace(500, size(sCortex.Vertices, 1) - 500, 20));
    ChannelMat = db_template('channelmat');
    ChannelMat.Comment = 'SEEG';
    ChannelMat.Channel = repmat(db_template('channeldesc'), 1, 20);
    for i = 1:20
        ChannelMat.Channel(i).Name   = sprintf('%s%d', char('A' + (i > 10)), mod(i-1, 10) + 1);
        ChannelMat.Channel(i).Group  = char('A' + (i > 10));
        ChannelMat.Channel(i).Type   = 'SEEG';
        ChannelMat.Channel(i).Loc    = sCortex.Vertices(iVert(i), :)';
        ChannelMat.Channel(i).Weight = 1;
    end
    iStudy = db_add_condition('Subject01', 'Seizure');
    db_set_channel(iStudy, ChannelMat, 2, 0);
    DataMat = db_template('datamat');
    DataMat.ChannelFlag = ones(20, 1);
    DataMat.DataType    = 'recordings';
    DataMat.Device      = 'sim';
    DataMat.nAvg        = 1;
    fs = 500;
    DataMat.Time    = (0 : 10*fs) / fs;
    DataMat.F       = randn(20, length(DataMat.Time)) * 1e-5;
    DataMat.Comment = 'Baseline';
    files{1} = db_add(iStudy, DataMat);
    DataMat.Time    = (-5*fs : 10*fs) / fs;
    DataMat.F       = randn(20, length(DataMat.Time)) * 1e-5;
    DataMat.F(3:6,:) = DataMat.F(3:6,:) + repmat((DataMat.Time > 0) .* sin(2*pi*85*DataMat.Time) * 8e-5, 4, 1);
    DataMat.Comment = 'Seizure';
    files{2} = db_add(iStudy, DataMat);
end


%% ===== SURFACES =====
% Cortex => pial surface with a high resolution
function sOut = ProjectSources(FileName)
    sSubject = bst_get('Subject', 0);
    iSurface = find(strcmp({sSubject.Surface.Comment}, 'mid_15002V'), 1);
    OutputFiles = bst_project_sources({FileName}, sSubject.Surface(iSurface).FileName, 0, 0);
    sOut = bst_process('GetInputStruct', OutputFiles);
end

% The surfaces of the head of the default anatomy, after a process
function s = GetSurfaces(varargin)
    sSubject = bst_get('Subject', 0);
    s = struct('Comment', {}, 'Vertices', {}, 'Faces', {});
    for i = 1:length(sSubject.Surface)
        if ismember(sSubject.Surface(i).SurfaceType, {'Scalp', 'OuterSkull', 'InnerSkull'})
            sSurf = in_tess_bst(sSubject.Surface(i).FileName);
            s(end+1) = struct('Comment', sSurf.Comment, 'Vertices', sSurf.Vertices, 'Faces', sSurf.Faces); %#ok<AGROW>
        end
    end
end


%% ===== PROCESSES =====
% {Name, function, name of the results for the next steps}
function s = GetSteps()
    P = @(varargin)bst_process('CallProcess', varargin{:});
    bands = {'delta', '2, 4', 'mean'; 'theta', '5, 7', 'mean'; 'alpha', '8, 12', 'mean'; 'beta', '15, 29', 'mean'; 'gamma1', '30, 59', 'mean'};
    hilbert = struct('Comment', 'Complex', 'TimeBands', [], 'Freqs', {bands}, 'ClusterFuncTime', 'none', 'Measure', 'none', 'Output', 'all', 'SaveKernel', 0);
    scouts = {'Desikan-Killiany', {'precentral L', 'precentral R', 'cuneus L'}};
    s = { ...
    % ===== RAW FILES =====
    'evt_groupname',     @(v)P('process_evt_groupname', v.Raw, [], 'combine', 'Stim12=Stim On 1,Stim On 2', 'dt', 0, 'delete', 0), ''; ...
    'evt_merge',         @(v)P('process_evt_merge', v.Raw, [], 'evtnames', 'Stim On 1, Stim On 2, Stim On 3', 'newname', 'AllStim', 'delete', 0), ''; ...
    'evt_timeoffset',    @(v)P('process_evt_timeoffset', v.Raw, [], 'info', [], 'eventname', 'AllStim', 'offset', 0.0345), ''; ...
    'evt_extended',      @(v)P('process_evt_extended', v.Raw, [], 'eventname', 'AllStim', 'timewindow', [-.1 .2]), ''; ...
    'evt_simple',        @(v)P('process_evt_simple', v.Raw, [], 'eventname', 'AllStim', 'method', 1), ''; ...
    'evt_detect_ecg',    @(v)P('process_evt_detect_ecg', v.Raw, [], 'channelname', 'ECG', 'timewindow', [], 'eventname', 'cardiac'), ''; ...
    'evt_detect_eog',    @(v)P('process_evt_detect_eog', v.Raw, [], 'channelname', 'EOG', 'timewindow', [], 'eventname', 'blink'), ''; ...
    'evt_remove_simult', @(v)P('process_evt_remove_simult', v.Raw, [], 'remove', 'cardiac', 'target', 'blink', 'dt', 0.25, 'rename', 0), ''; ...
    'evt_threshold',     @(v)P('process_evt_detect_threshold', v.Raw, [], 'eventname', 'large', 'channelname', 'EOG', 'timewindow', [], 'thresholdMAX', 200, 'units', 2, 'bandpass', [0.3, 20], 'isAbsolute', 1, 'isDCremove', 0), ''; ...
    'evt_detect_analog', @(v)P('process_evt_detect_analog', v.Raw, [], 'eventname', 'analog', 'channelname', 'ECG', 'timewindow', [], 'threshold', 2, 'blanking', .1, 'highpass', 0, 'lowpass', 0, 'refevent', '', 'isfalling', 0, 'ispullup', 0, 'isclassify', 0), ''; ...
    'ssp_ecg',           @(v)P('process_ssp_ecg', v.Raw, [], 'eventname', 'cardiac', 'sensortypes', 'EEG', 'usessp', 1, 'select', 1), ''; ...
    'ssp_eog',           @(v)P('process_ssp_eog', v.Raw, [], 'eventname', 'blink', 'sensortypes', 'EEG', 'usessp', 1, 'select', 1), ''; ...
    'ssp_apply',         @(v)P('process_ssp_apply', v.Raw, []), ''; ...
    'eegref',            @(v)P('process_eegref', v.Raw, [], 'eegref', 'AVERAGE', 'sensortypes', 'EEG'), ''; ...
    'ica_jade',          @(v)P('process_ica', v.Raw, [], 'timewindow', [0, 40], 'eventname', '', 'eventtime', [], 'sensortypes', 'EEG', 'ignorebad', 1, 'bandpass', [1, 0], 'resample', 0, 'usessp', 0, 'method', 'jade', 'nicacomp', 10, 'icasort', 'EOG, ECG', 'saveerp', 0, 'select', 1), ''; ...
    'channel_settype',   @(v)P('process_channel_settype', v.Raw, [], 'sensortypes', v.Names{2}, 'newtype', 'Misc'), ''; ...
    'channel_setbad',    @(v)P('process_channel_setbad', v.Raw, [], 'sensortypes', v.Names{4}), ''; ...
    'headpoints_remove', @(v)P('process_headpoints_remove', v.Raw, [], 'zlimit', 0), ''; ...
    'notch',             @(v)P('process_notch', v.Raw, [], 'freqlist', [60 120], 'sensortypes', 'EEG', 'read_all', 1), 'RawN'; ...
    'bandpass',          @(v)P('process_bandpass', v.RawN, [], 'sensortypes', 'EEG', 'highpass', .5, 'lowpass', 40, 'tranband', 0, 'attenuation', 'strict', 'ver', '2019', 'mirror', 0, 'read_all', 1), 'RawF'; ...
    'raw_resample',      @(v)P('process_resample', v.RawF, [], 'freq', 250, 'read_all', 1), ''; ...
    'raw_psd',           @(v)P('process_psd', v.RawF, [], 'timewindow', [], 'win_length', 4, 'win_overlap', 50, 'units', 'physical', 'sensortypes', 'EEG', 'win_std', 0, 'edit', struct('Comment', 'Power', 'TimeBands', [], 'Freqs', [], 'ClusterFuncTime', 'none', 'Measure', 'power', 'Output', 'all', 'SaveKernel', 0)), 'Psd'; ...
    'import_epochs',     @(v)P('process_import_data_event', v.Raw, [], 'subjectname', 'Subject01', 'condition', '', 'eventname', 'Stim On 1, Stim On 2, Stim On 3', 'timewindow', [], 'epochtime', [-0.5, 0.5], 'split', 0, 'createcond', 0, 'ignoreshort', 1, 'usectfcomp', 1, 'usessp', 1, 'freq', [], 'baseline', []), 'Ep'; ...
    'import_time',       @(v)P('process_import_data_time', v.Raw, [], 'subjectname', 'Subject01', 'condition', 'Blocks', 'timewindow', [0 20], 'split', 5, 'ignoreshort', 1, 'usectfcomp', 1, 'usessp', 1, 'freq', [], 'baseline', []), 'Blocks'; ...
    'noisecov',          @(v)P('process_noisecov', v.Raw, [], 'baseline', [0 10], 'sensortypes', 'EEG', 'target', 1, 'dcoffset', 1, 'identity', 0, 'copycond', 0, 'copysubj', 0, 'replacefile', 1), ''; ...
    % ===== EPHYS =====
    'tuning_curves',     @(v)P('process_tuning_curves', v.Raw, [], 'eventsel', {'Stim On 1', 'Stim On 2', 'Stim On 3'}, 'spikesel', {['Spikes Channel ' v.Names{5}], ['Spikes Channel ' v.Names{9}]}, 'timewindow', [0.05, 0.12]), ''; ...
    'noise_correlation', @(v)P('process_noise_correlation', v.Ep, [], 'timewindow', [0, 0.3]), ''; ...
    'spike_field',       @(v)P('process_spike_field_coherence', v.Ep, [], 'timewindow', [-0.15, 0.15], 'sensortypes', 'EEG', 'parallel', 0), ''; ...
    'spike_average',     @(v)P('process_spike_triggered_average', v.Ep, [], 'timewindow', [-0.15, 0.15], 'parallel', 0), ''; ...
    'spiking_phase',     @(v)P('process_spiking_phase_locking', v.Ep, [], 'sensortypes', v.Names{6}, 'bandpass', [20 40], 'phaseBin', 30), ''; ...
    'rasterplot',        @(v)P('process_rasterplot_per_neuron', v.Ep, []), ''; ...
    % ===== TRIALS =====
    'detectbad',         @(v)P('process_detectbad', v.Ep, [], 'timewindow', [], 'eeg', [0 5000], 'rejectmode', 2), ''; ...
    'average',           @(v)P('process_average', [v.A v.B], [], 'avgtype', 3, 'avg_func', 1, 'weighted', 0, 'keepevents', 0), 'Avg'; ...
    'average_stat',      @(v)P('process_average', v.A, [], 'avgtype', 1, 'avg_func', 7, 'weighted', 0, 'keepevents', 0), ''; ...
    'average_ab',        @(v)P('process_average_ab', v.A, v.B, 'weighted', 1), ''; ...
    'diff_mean',         @(v)P('process_diff_mean', v.A, v.B, 'avg_func', 1, 'weighted', 0), ''; ...
    'diff_ab',           @(v)P('process_diff_ab', v.A, v.B, 'source_abs', 0), ''; ...
    'average_time',      @(v)P('process_average_time', v.A(1:2), [], 'timewindow', [0 .2], 'avg_func', 'mean', 'overwrite', 0, 'source_abs', 0), ''; ...
    'absolute',          @(v)P('process_absolute', v.A(1), [], 'overwrite', 0), ''; ...
    'scale',             @(v)P('process_scale', v.A(1), [], 'factor', 3, 'sensortypes', '', 'overwrite', 0), ''; ...
    'resample',          @(v)P('process_resample', v.A(1:2), [], 'freq', 100, 'overwrite', 0), ''; ...
    'timeoffset',        @(v)P('process_timeoffset', v.A(1:2), [], 'offset', -0.0042, 'overwrite', 0), ''; ...
    'cutstim',           @(v)P('process_cutstim', v.A(1), [], 'timewindow', [0, 0.02], 'sensortypes', 'EEG', 'overwrite', 0), ''; ...
    'extract_time',      @(v)P('process_extract_time', v.A(1:2), [], 'timewindow', [0 .3], 'overwrite', 0), ''; ...
    'baseline_norm',     @(v)P('process_baseline_norm', v.A(1:2), [], 'baseline', [-.2 -.01], 'sensortypes', 'EEG', 'method', 'zscore', 'overwrite', 0), ''; ...
    'stdtime',           @(v)P('process_stdtime', v.A(1:2), [], 'method', 'spline', 'overwrite', 0), ''; ...
    'montage_apply',     @(v)P('process_montage_apply', v.A(1), [], 'montage', 'Average reference', 'createchan', 1), ''; ...
    'matlab_eval',       @(v)P('process_matlab_eval', v.A(1), [], 'matlab', 'Data = Data .^ 2;', 'sensortypes', 'EEG', 'overwrite', 0), ''; ...
    'add_tag',           @(v)P('process_add_tag', v.B(1), [], 'tag', 'tested', 'output', 1), ''; ...
    'duplicate',         @(v)P('process_duplicate', v.B(2), [], 'target', 1, 'tag', '_copy'), ''; ...
    'movefile',          @(v)P('process_movefile', P('process_duplicate', v.B(3), [], 'target', 1, 'tag', '_move'), [], 'subjectname', 'Subject01', 'folder', 'Moved'), ''; ...
    'select_search',     @(v)P('process_select_search', [], [], 'search', '(([type EQUALS "Data"] AND [name CONTAINS "CondA"]))'), ''; ...
    'select_files_data', @(v)P('process_select_files_data', [], [], 'subjectname', 'Subject01', 'condition', 'CondB', 'tag', 'CondB', 'includebad', 0, 'includeintra', 0, 'includecommon', 0), ''; ...
    % ===== STATISTICS =====
    'test_chi2',         @(v)P('process_test_parametric1', v.A, [], 'timewindow', [], 'sensortypes', 'EEG', 'isabs', 0, 'avgtime', 0, 'avgrow', 0, 'Comment', '', 'test_type', 'chi2_onesample', 'tail', 'two'), ''; ...
    'test_param2p',      @(v)P('process_test_parametric2p', v.A, v.B, 'timewindow', [], 'sensortypes', '', 'isabs', 0, 'avgtime', 0, 'avgrow', 0, 'Comment', '', 'test_type', 'ttest_paired', 'tail', 'two'), 'Stat'; ...
    'test_param2',       @(v)P('process_test_parametric2', v.A, v.B, 'timewindow', [], 'sensortypes', '', 'isabs', 0, 'avgtime', 0, 'avgrow', 0, 'Comment', '', 'test_type', 'ttest_unequal', 'tail', 'two'), ''; ...
    'test_perm2p',       @(v)P('process_test_permutation2p', v.A, v.B, 'timewindow', [], 'sensortypes', '', 'isabs', 0, 'avgtime', 0, 'avgrow', 0, 'iszerobad', 0, 'Comment', '', 'test_type', 'ttest_paired', 'randomizations', 200, 'tail', 'two'), ''; ...
    'test_perm2',        @(v)P('process_test_permutation2', v.A, v.B, 'timewindow', [], 'sensortypes', '', 'isabs', 0, 'avgtime', 0, 'avgrow', 0, 'iszerobad', 0, 'Comment', '', 'test_type', 'ttest_unequal', 'randomizations', 200, 'tail', 'two'), ''; ...
    'extract_cluster',   @(v)P('process_extract_pthresh', v.Stat, [], 'pthresh', 0.05, 'durthresh', 0, 'correction', 3, 'control1', 1, 'control2', 1, 'control3', 1), ''; ...
    % ===== SOURCES =====
    'src_average',       @(v)P('process_average', v.SrcA, [], 'avgtype', 1, 'avg_func', 1, 'weighted', 0, 'scalenormalized', 0), 'SrcAvg'; ...
    'src_absolute',      @(v)P('process_absolute', v.SrcAvg, [], 'overwrite', 0), ''; ...
    'src_average_time',  @(v)P('process_average_time', v.SrcA(1:2), [], 'timewindow', [], 'avg_func', 'mean', 'overwrite', 0, 'source_abs', 1), 'SrcT'; ...
    'src_smooth',        @(v)P('process_ssmooth', v.SrcT, [], 'fwhm', 5, 'method', 'geodesic_edge', 'overwrite', 0), ''; ...
    'src_smooth_stat',   @(v)P('process_ssmooth_surfstat', v.SrcT, [], 'fwhm', 3, 'overwrite', 0), ''; ...
    'inverse_dspm',      @(v)P('process_inverse_2018', v.A(1), [], 'output', 2, 'inverse', struct('Comment', 'dSPM', 'InverseMethod', 'minnorm', 'InverseMeasure', 'dspm2018', 'SourceOrient', {{'free'}}, 'Loose', 0.2, 'UseDepth', 1, 'WeightExp', 0.5, 'WeightLimit', 10, 'NoiseMethod', 'diag', 'NoiseReg', 0.1, 'SnrMethod', 'fixed', 'SnrRms', 1e-6, 'SnrFixed', 3, 'ComputeKernel', 1, 'DataTypes', {{'EEG'}})), 'SrcD'; ...
    'src_flat',          @(v)P('process_source_flat', v.SrcD, [], 'method', 'norm'), ''; ...
    'src_zscore',        @(v)P('process_baseline_norm', v.SrcAvg, [], 'baseline', [-.2 -.01], 'source_abs', 0, 'method', 'zscore', 'overwrite', 0), ''; ...
    'src_project',       @(v)ProjectSources(v.SrcAvg.FileName), ''; ...
    'extract_scout',     @(v)P('process_extract_scout', v.SrcA(1:3), [], 'timewindow', [], 'scouts', scouts, 'flatten', 0, 'scoutfunc', 'mean', 'pcaedit', struct('Method', 'pcaa', 'Baseline', [], 'DataTimeWindow', [], 'RemoveDcOffset', 'file'), 'isflip', 1, 'isnorm', 0, 'concatenate', 1, 'save', 1, 'addrowcomment', 1, 'addfilecomment', 1), 'Scouts'; ...
    'extract_scout_pca', @(v)P('process_extract_scout', v.SrcA(1:3), [], 'timewindow', [], 'scouts', scouts, 'flatten', 0, 'scoutfunc', 'pca', 'pcaedit', struct('Method', 'pcaa', 'Baseline', [-.2 0], 'DataTimeWindow', [0 .3], 'RemoveDcOffset', 'file'), 'isflip', 1, 'isnorm', 0, 'concatenate', 0, 'save', 1, 'addrowcomment', 1, 'addfilecomment', 1), ''; ...
    'src_downsample',    @(v)P('process_source_atlas', v.SrcAvg, [], 'atlas', 'Desikan-Killiany', 'isnorm', 0), ''; ...
    'src_test',          @(v)P('process_test_parametric2p', v.SrcA(1:4), v.SrcB(1:4), 'timewindow', [.1 .2], 'scoutsel', scouts, 'scoutfunc', 1, 'isnorm', 0, 'avgtime', 0, 'Comment', '', 'test_type', 'ttest_paired', 'tail', 'two'), ''; ...
    % ===== TIME-FREQUENCY =====
    'morlet',            @(v)P('process_timefreq', v.A(1:3), [], 'sensortypes', 'EEG', 'edit', struct('Comment', 'Avg,Power,5-40Hz', 'TimeBands', [], 'Freqs', 5:5:40, 'MorletFc', 1, 'MorletFwhmTc', 3, 'ClusterFuncTime', 'none', 'Measure', 'power', 'Output', 'average', 'RemoveEvoked', 0, 'SaveKernel', 0), 'normalize2020', 0, 'normalize', 'none'), 'Tf'; ...
    'hilbert',           @(v)P('process_hilbert', v.A(1:2), [], 'sensortypes', 'EEG', 'edit', struct('Comment', 'Magnitude', 'TimeBands', [], 'Freqs', {bands}, 'ClusterFuncTime', 'none', 'Measure', 'magnitude', 'Output', 'all', 'RemoveEvoked', 0, 'SaveKernel', 0), 'normalize2020', 0, 'normalize', 'none', 'mirror', 0), ''; ...
    'fft',               @(v)P('process_fft', v.A(1:2), [], 'timewindow', [], 'units', 'physical', 'sensortypes', 'EEG', 'avgoutput', 0), ''; ...
    'tf_norm',           @(v)P('process_baseline_norm', v.Tf, [], 'baseline', [-.15 -.02], 'method', 'ersd', 'overwrite', 0), 'TfN'; ...
    'tf_bands',          @(v)P('process_tf_bands', v.TfN, [], 'isfreqbands', 1, 'freqbands', {'low', '5, 15', 'mean'; 'high', '20, 40', 'mean'}, 'istimebands', 0, 'timebands', '', 'overwrite', 0), ''; ...
    'tf_extract_time',   @(v)P('process_extract_time', v.TfN, [], 'timewindow', [0 .5], 'overwrite', 0), ''; ...
    'select_timefreq',   @(v)P('process_select_files_timefreq', [], [], 'subjectname', 'Subject01', 'condition', '', 'tag', 'Power', 'includebad', 0, 'includeintra', 1, 'includecommon', 0), ''; ...
    'fooof',             @(v)P('process_fooof', v.Psd, [], 'implementation', 'matlab', 'freqrange', [1 40], 'powerline', '-5', 'method', 'leastsquare', 'peakwidth', [0.5 12], 'maxpeaks', 3, 'minpeakheight', 0.3, 'proxthresh', 2, 'apermode', 'fixed', 'guessweight', 'none', 'sorttype', 'param', 'sortparam', 'frequency', 'sortbands', bands), ''; ...
    % ===== CONNECTIVITY =====
    'simulate_ar',       @(v)P('process_simulate_ar_spectra', [], [], 'subjectname', 'Subject01', 'condition', 'Simulation', 'samples', 12000, 'srate', 120, 'interactions', ['1, 1 / 10, 25 / 0.3, 0.5' 10 '2, 2 / 10, 25 / 0.7, 0.3' 10 '3, 3 / 10, 25 / 0.2, 0.2' 10 '1, 3 / 25 / 0.6'], 'display', []), 'Ar'; ...
    'corr1n',            @(v)P('process_corr1n', v.Ar, [], 'timewindow', [], 'scalarprod', 0, 'outputmode', 1), ''; ...
    'cohere1n',          @(v)P('process_cohere1n', v.Ar, [], 'timewindow', [], 'removeevoked', 0, 'cohmeasure', 'mscohere', 'tfmeasure', 'stft', 'tfedit', struct('Comment', 'Complex', 'TimeBands', [], 'Freqs', [], 'StftWinLen', 1, 'StftWinOvr', 50, 'StftFrqMax', 60, 'ClusterFuncTime', 'none', 'Measure', 'none', 'Output', 'all', 'SaveKernel', 0), 'timeres', 'none', 'avgwinlength', 1, 'avgwinoverlap', 50, 'outputmode', 'input'), ''; ...
    'granger1n',         @(v)P('process_granger1n', v.Ar, [], 'timewindow', [], 'removeevoked', 0, 'grangermethod', 'bst', 'grangerorder', 6, 'outputmode', 1), ''; ...
    'spgranger1n',       @(v)P('process_spgranger1n', v.Ar, [], 'timewindow', [], 'removeevoked', 0, 'grangermethod', 'bst', 'grangerorder', 6, 'maxfreqres', 1, 'maxfreq', 60, 'outputmode', 1), ''; ...
    'henv1n',            @(v)P('process_henv1n', v.Ar, [], 'timewindow', [], 'removeevoked', 0, 'cohmeasure', 'oenv', 'tfmeasure', 'hilbert', 'tfedit', hilbert, 'timeres', 'windowed', 'avgwinlength', 5, 'avgwinoverlap', 50, 'parallel', 0, 'outputmode', 'input'), ''; ...
    'plv1n',             @(v)P('process_plv1n', v.Ar, [], 'timewindow', [], 'plvmethod', 'ciplv', 'plvmeasure', 2, 'tfmeasure', 'hilbert', 'tfedit', hilbert, 'timeres', 'none', 'avgwinlength', 1, 'avgwinoverlap', 50, 'outputmode', 'input'), ''; ...
    'pte1n',             @(v)P('process_pte1n', v.Ar, [], 'timewindow', [], 'freqbands', bands, 'mirror', 0, 'normalized', 0, 'outputmode', 1), ''; ...
    'pac',               @(v)P('process_pac', v.Blocks(1), [], 'timewindow', [], 'sensortypes', v.Names{6}, 'nesting', [2 12], 'nested', [40 100], 'numfreqs', 0, 'parallel', 0, 'ismex', 0, 'max_block_size', 1, 'avgoutput', 0, 'savemax', 0), ''; ...
    'canoltymap',        @(v)P('process_canoltymap', v.Blocks(1), [], 'timewindow', [], 'sensortypes', 'EEG', 'epochtime', [-0.5, 0.5], 'lowfreq', 11, 'max_block_size', 100, 'save_erp', 1), ''; ...
    % ===== SIMULATIONS, EPILEPSY =====
    'simulate_matrix',   @(v)P('process_simulate_matrix', [], [], 'subjectname', 'Subject01', 'condition', 'Simulation', 'samples', 1000, 'srate', 1000, 'matlab', 'Data(1,:) = sin(2*pi*10*t); Data(2,:) = cos(2*pi*20*t);'), ''; ...
    'epileptogenicity',  @(v)P('process_epileptogenicity', v.Seeg(1), v.Seeg(2), 'sensortypes', 'SEEG', 'freqband', [60 120], 'latency', '0:2:4', 'timeconstant', 2, 'timeresolution', .2, 'thdelay', .05, 'type', 'surface'), ''; ...
    % ===== HEAD =====
    'generate_head',     @(v)GetSurfaces(P('process_generate_head', [], [], 'subjectname', 'Subject01', 'nvertices', 5000, 'erodefactor', 0, 'fillfactor', 2)), ''; ...
    'generate_bem',      @(v)GetSurfaces(P('process_generate_bem', [], [], 'subjectname', 'Subject01', 'nscalp', 642, 'nouter', 482, 'ninner', 482, 'thickness', 4)), ''; ...
    % ===== OTHER NORMALS IN SERVER MODE =====
    'headpoints_refine', @(v)P('process_headpoints_refine', v.Raw, []), ''; ...
    'channel_project',   @(v)P('process_channel_project', v.Raw, []), ''; ...
    % ===== RANDOM =====
    % The start of Infomax depends on the clock: never the same result
    'ica_infomax',       @(v)P('process_ica', v.Raw, [], 'timewindow', [0, 6], 'eventname', '', 'eventtime', [], 'sensortypes', 'EEG', 'ignorebad', 1, 'bandpass', [1, 0], 'resample', 100, 'usessp', 0, 'method', 'infomax', 'nicacomp', 3, 'icasort', '', 'saveerp', 0, 'select', []), ''; ...
    };
end
